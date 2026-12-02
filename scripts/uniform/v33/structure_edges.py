"""Recover bright continuations of marker-positive structures."""

import cv2 as cv
import numpy as np


def connected_to(seed, support):
    """Return supported pixels belonging to a component that touches a seed."""
    count, labels = cv.connectedComponents(
        (seed | support).astype("uint8"), connectivity=8
    )
    reached = np.zeros(count, bool)
    reached[np.unique(labels[seed])] = True
    reached[0] = False
    return support & reached[labels]


def disk(radius):
    return cv.getStructuringElement(cv.MORPH_ELLIPSE, (2 * radius + 1,) * 2)


def bright_edges(seed, signal, tissue, pitch, minimum):
    """Reclaim short, high-contrast continuations of an existing marker object."""
    radius = max(2, round(4.5 / pitch))
    near = cv.dilate(seed.astype("uint8"), disk(radius)) > 0
    log_signal = np.log1p(signal)
    background = cv.GaussianBlur(
        log_signal, (0, 0), 3 / pitch, borderType=cv.BORDER_REPLICATE
    )
    support = near & tissue & (signal >= minimum) & (log_signal >= background + 0.48)
    return connected_to(seed, support)


def bright_cd31_tips(proposal, seed, score, pitch):
    """Keep a bright extension when it contains a core above the donor positive reference."""
    strong = proposal & ~seed & (score >= 0.96)
    count, labels, stats, _ = cv.connectedComponentsWithStats(
        strong.astype("uint8"), connectivity=8
    )
    core = np.zeros(count, bool)
    core[np.unique(labels[strong & (score >= 1.05)])] = True
    accepted = core & (stats[:, cv.CC_STAT_AREA] * pitch**2 >= 1.6)
    accepted[0] = False
    return accepted[labels]
