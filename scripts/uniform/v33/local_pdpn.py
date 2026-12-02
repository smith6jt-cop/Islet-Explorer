"""Normalize native PDPN to nearby tissue and measure persistent linear signal."""

import cv2 as cv
import numpy as np


def normalize_and_measure(pdpn, tissue):
    height, width = pdpn.shape
    step = 64
    # Tile centres have known acquisition coordinates. Estimate the median and
    # upper background spread on tissue including values three-tile margin.
    grid_height, grid_width = (height + step - 1) // step, (width + step - 1) // step
    smoothed = cv.GaussianBlur(pdpn, (0, 0), 1.5)
    samples = smoothed[::4, ::4]
    eligible = tissue[::4, ::4]
    median, spread = np.zeros((2, grid_height, grid_width), "float32")
    for row in range(grid_height):
        for column in range(grid_width):
            y, x = row * 16 + 8, column * 16 + 8
            box = np.s_[max(0, y - 48) : y + 48, max(0, x - 48) : x + 48]
            values = samples[box][eligible[box]]
            if len(values) < 32:
                continue
            q50, q85 = np.percentile(values, [50, 85])
            median[row, column] = q50
            spread[row, column] = max(15, q85 - q50)
    missing = (spread == 0).astype("uint8")
    if missing.any() and not missing.all():
        median = cv.inpaint(median, missing, 3, cv.INPAINT_NS)
        spread = cv.inpaint(spread, missing, 3, cv.INPAINT_NS)

    def interpolate(values):
        return cv.resize(
            values,
            (grid_width * step, grid_height * step),
            interpolation=cv.INTER_LINEAR,
        )[:height, :width]

    normalized = (smoothed.astype("float32") - interpolate(median)) / np.maximum(
        15, interpolate(spread)
    )
    # Work at half_scale scale for orientation support. Native pixel intensities set
    # the outline; the directional opening rejects isolated peaks.
    half_scale = cv.resize(
        np.clip(normalized, 0, 32),
        ((width + 1) // 2, (height + 1) // 2),
        interpolation=cv.INTER_AREA,
    )
    smooth = cv.GaussianBlur(half_scale, (0, 0), 1)
    responses = []
    for length in (13, 25):
        best = np.zeros_like(half_scale)
        for angle in np.arange(12) * np.pi / 12:
            line = np.zeros((length, length), "uint8")
            radius = length // 2
            dx, dy = np.rint(radius * np.array([np.cos(angle), np.sin(angle)])).astype(
                int
            )
            cv.line(line, (radius - dx, radius - dy), (radius + dx, radius + dy), 1, 1)
            best = np.maximum(best, cv.morphologyEx(smooth, cv.MORPH_OPEN, line))
        responses.append(
            cv.resize(best, (width, height), interpolation=cv.INTER_LINEAR)
        )
    return normalized, *responses


def elongated(mask, min_length, aspect, connectivity=8):
    """Select components by length and aspect ratio from their second moments."""
    count, labels, stats, _ = cv.connectedComponentsWithStats(
        mask.astype("uint8"), connectivity=connectivity
    )
    y, x = np.nonzero(mask)
    foreground_ids = labels[y, x]
    area = stats[:, 4].clip(1)

    def average(values):
        return np.bincount(foreground_ids, weights=values, minlength=count) / area

    dx = x - average(x)[foreground_ids]
    dy = y - average(y)[foreground_ids]
    xx, yy, xy = average(dx * dx), average(dy * dy), average(dx * dy)
    delta = np.hypot(xx - yy, 2 * xy)
    major = 0.5 * (xx + yy + delta)
    minor = np.maximum(0.5 * (xx + yy - delta), 1 / 12)
    keep = (
        (4 * np.sqrt(major) >= min_length) & (major >= minor * aspect**2) & (area >= 20)
    )
    keep[0] = False
    return keep[labels]


def directional_contrast(normalized):
    height, width = normalized.shape
    half_scale = cv.resize(
        np.clip(normalized, 0, 36),
        ((width + 1) // 2, (height + 1) // 2),
        interpolation=cv.INTER_AREA,
    )
    half_scale = cv.GaussianBlur(half_scale, (0, 0), 1.1)
    # Compare an axial three-point mean to tissue on both flanks. Processing
    # strips bounds memory without introducing seams between tiles.
    padding = 24
    padded = np.pad(half_scale, padding, mode="edge")
    response = np.zeros_like(half_scale)
    for start in range(0, len(half_scale), 256):
        stop = min(len(half_scale), start + 256)

        def shift(dy, dx, top=start, bottom=stop):
            return padded[
                padding + top + dy : padding + bottom + dy,
                padding + dx : padding + dx + half_scale.shape[1],
            ]

        center = shift(0, 0)
        best = np.zeros_like(center)
        for angle in np.arange(12) * np.pi / 12:
            x, y = np.cos(angle), np.sin(angle)
            near_x, near_y = np.rint(4 * np.array([x, y])).astype(int)
            offset_x, offset_y = np.rint(8 * np.array([x, y])).astype(int)
            axial = np.minimum(
                center,
                np.minimum(
                    (center + shift(near_y, near_x) + shift(-near_y, -near_x)) / 3,
                    (center + shift(offset_y, offset_x) + shift(-offset_y, -offset_x))
                    / 3,
                ),
            )
            for side in (4, 8, 15):
                offset_x, offset_y = np.rint(side * np.array([-y, x])).astype(int)
                left, right = shift(offset_y, offset_x), shift(-offset_y, -offset_x)
                flank = 0.7 * np.maximum(left, right) + 0.3 * np.minimum(left, right)
                best = np.maximum(best, axial - flank)
        response[start:stop] = best
    return cv.resize(response, (width, height), interpolation=cv.INTER_LINEAR)


def classify_local(pdpn, baseline, tissue, allowed, pitch, level, settings):
    """Reclassify PDPN on a background-normalized plane, then check raw fragment means."""
    z, short, long = normalize_and_measure(pdpn, tissue)
    ridge = directional_contrast(z)
    low, high = settings["weak_contrast"], settings["strong_contrast"]
    length = settings["track_length_um"] / pitch
    weak = (ridge >= low) & (short >= 1.1) & (long >= 0.55)
    strong = (ridge >= high) & (short >= 1.5)
    lines = elongated(weak, length, 2) | elongated(strong, length * 0.85, 2)
    near = (
        cv.dilate(
            lines.astype("uint8"), cv.getStructuringElement(cv.MORPH_ELLIPSE, (15, 15))
        )
        > 0
    )
    # A compact prior fragment must touch a coherent track. Some short oblique
    # sections already have sufficient evidence from their native geometry.
    n, ids = cv.connectedComponents(baseline.astype("uint8"), connectivity=4)
    supported = near | elongated(baseline, 24, 2.35)
    retain = np.zeros(n, bool)
    retain[np.unique(ids[baseline & supported])] = True
    retain[0] = False
    kept = retain[ids]
    del ids, supported, weak, strong, lines, short, long
    support = near & allowed & (ridge >= low * 0.65) & (z >= 1.3)
    del near, ridge
    mask = kept.copy()
    for fraction in (1.45, 1.05, 0.8, 0.58, 0.38, 0.2):
        proposal = mask | (support & (pdpn >= level * fraction))
        n, labels, stats, _ = cv.connectedComponentsWithStats(
            proposal.astype("uint8"), connectivity=4
        )
        area = stats[:, cv.CC_STAT_AREA]
        sums = np.bincount(labels[proposal], weights=pdpn[proposal], minlength=n)
        valid = (area * pitch**2 >= 4) & (sums >= level * area)
        valid[0] = False
        mask |= valid[labels]
        del labels
    # Newly called isolated objects must themselves be elongated. This avoids
    # admitting a bright round speck only because a track passes nearby.
    n, labels = cv.connectedComponents(mask.astype("uint8"), connectivity=4)
    has_prior = np.zeros(n, bool)
    has_prior[np.unique(labels[kept])] = True
    has_prior[0] = False
    independent = elongated(
        mask & ~has_prior[labels], settings["new_fragment_length_um"] / pitch, 2.2
    )
    final_ids = np.unique(labels[independent])
    has_prior[final_ids] = True
    has_prior[0] = False
    result = has_prior[labels]
    normalized = np.uint8(np.clip(z, 0, 10) * 25.5)
    return result, normalized
