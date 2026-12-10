"""Slc17a7 QC cut relative to the excitatory cells' level (no plotting / GMM deps)."""

from __future__ import annotations

import numpy as np

SLC17A7_RULES = ("fixed", "relative", "ratio")


def mode_foot(x, lo: float = 1.0, step: float = 0.05, k: float = 3.0) -> float:
    """Count at the left foot of the largest mode of log10(x + 1): peak - k*sigma, sigma from the
    mode's right half width (HWHM / 1.1774). Same rule as hcr-spot-unmixing's ``tasic.mode_foot``;
    for Slc17a7 the largest mode is the excitatory cells."""
    v = np.log10(np.asarray(x, float) + 1)
    v = v[v >= lo]
    if len(v) < 100:
        return float(np.quantile(np.asarray(x, float), 0.75)) if np.size(x) else 0.0
    edges = np.arange(lo, v.max() + 2 * step, step)
    centres = edges[:-1] + step / 2
    hist = np.convolve(np.histogram(v, edges)[0].astype(float), np.ones(5) / 5, mode="same")
    peak = int(np.argmax(hist))
    half = peak + int(np.argmax(hist[peak:] < hist[peak] / 2))
    return float(10 ** (centres[peak] - k * (centres[half] - centres[peak]) / 1.1774) - 1)


def relative_slc17a7_cut(slc17a7, fraction: float = 0.5) -> dict:
    """``fraction`` x the median Slc17a7 of excitatory cells (above the excitatory mode's foot),
    over all cells. Large Pvalb / Sst somata collect tens of neighbouring Slc17a7 spots, so a
    fixed count cut removes them; one relative to the excitatory level does not."""
    slc17a7 = np.asarray(slc17a7, float)
    foot = mode_foot(slc17a7)
    excitatory = slc17a7 > foot
    median = float(np.median(slc17a7[excitatory])) if excitatory.any() else float("nan")
    return {"cut": fraction * median, "excitatory_median": median, "mode_foot": foot,
            "n_excitatory": int(excitatory.sum()), "fraction": fraction}


