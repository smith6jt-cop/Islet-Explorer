"""Follow PDPN ridges between supported lymphatic segments."""

import math

import cv2 as cv
import numpy as np


def ridge_evidence(filtered, level):
    """Pair opposing flanks across the ridge and check continuity along its length."""
    evidence = np.zeros(filtered.shape, "float32")
    intensity = np.zeros_like(evidence)
    occupied = np.zeros_like(evidence)
    stride, halo = 384, 24
    for y in range(0, filtered.shape[0], stride):
        for x in range(0, filtered.shape[1], stride):
            roi = np.s_[y : y + stride, x : x + stride]
            top, left = max(0, y - halo), max(0, x - halo)
            tile = filtered[top : y + stride + halo, left : x + stride + halo].astype(
                "float32"
            )
            fine = cv.GaussianBlur(tile, (0, 0), 1.1, borderType=cv.BORDER_REPLICATE)
            stain = np.pad(np.log1p(fine), 16, mode="edge")
            dense = cv.blur(
                (fine > level * 0.32).astype("float32"),
                (37, 37),
                borderType=cv.BORDER_REPLICATE,
            )
            strength = np.zeros_like(stain)
            for nx, ny in ((1, 0), (0, 1), (1, 1), (1, -1)):
                length = math.hypot(nx, ny)
                forward = (round(3 * nx / length), round(-3 * ny / length))
                axial = np.minimum(
                    stain,
                    (
                        np.roll(stain, forward, (0, 1))
                        + np.roll(stain, tuple(-v for v in forward), (0, 1))
                    )
                    * 0.5,
                )
                for width in (4, 8, 13):
                    side = (round(width * ny / length), round(width * nx / length))
                    flank = np.maximum(
                        np.roll(stain, side, (0, 1)),
                        np.roll(stain, tuple(-v for v in side), (0, 1)),
                    )
                    strength = np.maximum(strength, axial - flank)
            h, w = filtered[roi].shape
            cut = np.s_[y - top : y - top + h, x - left : x - left + w]
            evidence[roi] = strength[16:-16, 16:-16][cut]
            occupied[roi] = dense[cut]
            intensity[roi] = fine[cut]
    return intensity, evidence, occupied


def independent_anchors(filtered, allowed, features, pitch, level, settings):
    intensity, contrast, occupied = features
    strong = (
        allowed
        & (filtered >= level * settings["core_fraction"])
        & (intensity >= level * settings["core_fraction"])
        & (contrast >= settings["core_log_contrast"])
        & (occupied <= settings["max_occupancy"])
    )
    n, ids, stats, _ = cv.connectedComponentsWithStats(
        strong.astype("uint8"), connectivity=4
    )
    # Measure second moments on each component's foreground pixels. Centering
    # the moments removes dependence on absolute slide coordinates.
    y, x = np.nonzero(strong)
    labels = ids[y, x]
    sizes = np.maximum(stats[:, cv.CC_STAT_AREA], 1)

    def average(values):
        return np.bincount(labels, weights=values, minlength=n) / sizes

    xx, yy = x.astype("float64"), y.astype("float64")
    dx, dy = xx - average(xx)[labels], yy - average(yy)[labels]
    vx, vy, xy = average(dx * dx), average(dy * dy), average(dx * dy)
    delta = np.hypot(vx - vy, 2 * xy)
    major = (vx + vy + delta) * 0.5
    minor = np.maximum((vx + vy - delta) * 0.5, 1 / 12)
    keep = (
        (sizes * pitch**2 >= 4)
        & (average(filtered[y, x]) >= level * settings["core_mean_fraction"])
        & (4 * np.sqrt(major) * pitch >= settings["core_length_um"])
        & (major >= settings["core_aspect"] ** 2 * minor)
    )
    keep[0] = False
    return keep[ids]


def grow_tracks(filtered, baseline, allowed, pitch, level, settings, features):
    intensity, contrast, occupied = features
    cores = independent_anchors(filtered, allowed, features, pitch, level, settings)
    anchors = baseline | cores
    distance = cv.distanceTransform((~anchors).astype("uint8"), cv.DIST_L2, 5)
    candidates = (
        (intensity >= level * 0.18)
        & (filtered >= level * 0.11)
        & (contrast >= 0.45)
        & (occupied <= settings["growth_max_occupancy"])
        & (distance <= settings["radius_um"] / pitch)
    )
    link = cv.morphologyEx(
        (anchors | candidates).astype("uint8"),
        cv.MORPH_CLOSE,
        cv.getStructuringElement(cv.MORPH_ELLIPSE, (7, 7)),
    )
    n, ids = cv.connectedComponents(link, connectivity=8)
    anchored = np.zeros(n, bool)
    anchored[np.unique(ids[anchors])] = True
    extended = np.zeros(n, bool)
    extended[np.unique(ids[candidates & (distance >= 4 / pitch)])] = True
    keep = anchored & extended
    keep[0] = False
    reached = allowed & candidates & keep[ids]
    del ids, link
    mask = anchors.copy()
    for fraction in settings["pixel_floors"]:
        proposed = mask | (reached & (filtered >= level * fraction))
        n, ids, stats, _ = cv.connectedComponentsWithStats(
            proposed.astype("uint8"), connectivity=4
        )
        sizes = stats[:, cv.CC_STAT_AREA]
        mean = np.bincount(
            ids[proposed], weights=filtered[proposed], minlength=n
        ) / np.maximum(sizes, 1)
        valid = (mean >= level) & (sizes * pitch**2 >= 4)
        valid[0] = False
        mask |= valid[ids]
    # Jointly qualifying old and new cores can share bright central pixels.
    # Recheck their union and preserve the original component if a merge fails.
    n, ids, stats, _ = cv.connectedComponentsWithStats(
        mask.astype("uint8"), connectivity=4
    )
    sizes = stats[:, cv.CC_STAT_AREA]
    means = np.bincount(ids[mask], weights=filtered[mask], minlength=n) / np.maximum(
        sizes, 1
    )
    keep = (means >= level) & (sizes * pitch**2 >= 4)
    keep[0] = False
    return baseline | keep[ids]
