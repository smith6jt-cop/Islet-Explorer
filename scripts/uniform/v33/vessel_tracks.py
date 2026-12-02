"""Fit a PDPN outline to connected, locally contrasted stain at native resolution."""
import cv2 as cv
import numpy as np

from local_pdpn import elongated
from pdpn_extension import ridge_evidence
from structure_edges import connected_to, disk


def fit_pdpn_tracks(filtered, baseline, allowed, pitch, level, allow_new=True):
    """Return retained pixels and proposed growth; the caller gates each final component."""
    signal, contrast, _ = ridge_evidence(filtered, level)
    peak = cv.dilate(signal, disk(max(2, round(1.9 / pitch))))
    # An archived classifier polygon can span dark gaps between bright ridges.
    # Remove only pixels separated from even a weak local PDPN response.
    stain = (filtered >= level * 0.18) & (signal >= level * 0.32) & (signal >= peak * 0.20)
    close = cv.dilate(stain.astype('uint8'), disk(max(1, round(0.8 / pitch)))) > 0
    retained = baseline & close
    core = allowed & (signal >= level * 0.76) & (filtered >= level * 0.65) & (contrast >= 0.83) & (signal >= peak * 0.47)
    cores = elongated(core, 7 / pitch, 2.3)
    background = cv.GaussianBlur(cv.morphologyEx(signal, cv.MORPH_OPEN, disk(round(4.5 / pitch))), (0, 0), 2)
    excess = signal - background
    ratio = excess / (np.maximum(background, level * 0.065) + 1)
    band = allowed & (signal >= level * 0.44) & (excess >= level * 0.24) & (ratio >= 1.15)
    lines = elongated(band, 7 / pitch, 2)
    vicinity = cv.dilate((lines | cores).astype('uint8'), disk(max(1, round(1.6 / pitch)))) > 0
    support = vicinity & allowed & (filtered >= level * 0.14) & (signal >= level * 0.25) & (excess >= level * 0.14) & (ratio > 0.9) & (contrast >= 0.25) & ((signal >= peak * 0.37) | ((signal >= peak * 0.16) & (contrast >= 0.85) & (ratio >= 1.6)))
    seeds = cores | (lines & (filtered >= level) & (contrast >= 0.85))
    anchors = retained | seeds if allow_new else retained
    proposed = connected_to(anchors, support)
    return retained, proposed

def keep_supported_tracks(fitted, baseline, pitch):
    """Require a new standalone object to be elongated after all pixel and mean gates."""
    count, labels = cv.connectedComponents(fitted.astype("uint8"), connectivity=4)
    linked = np.zeros(count, bool)
    linked[np.unique(labels[fitted & baseline])] = True
    linked[0] = False
    attached = linked[labels]
    return attached | elongated(fitted & ~attached, 8 / pitch, 3, connectivity=4)
