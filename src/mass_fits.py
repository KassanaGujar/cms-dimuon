"""Mass measurements with the physics line shapes, for calibrated pairs."""

import numpy as np

from src.calibrate import MIN_ANGULAR_PT, angular_pt
from src.fit import PDG, binned_chi2_fit
from src.lineshape import PeakShape, z_shape


def histogram(mass, window, n_bins):
    counts, edges = np.histogram(mass, n_bins, window)
    return 0.5 * (edges[1:] + edges[:-1]), counts.astype(float), edges[1] - edges[0]


def background(m, middle, half, level, slope, curve):
    t = (m - middle) / half
    return level * np.exp(slope * t + curve * t**2)


def fit_z_mass(mass, window=(70.0, 110.0), n_bins=160, lumi_power=1.3, curved=True, name="Z"):
    """Z mass with the width fixed to the PDG value.

    Signal: Z/gamma* with interference (x) radiation (x) two resolution Gaussians.
    Background: exponential, with an optional quadratic term in the exponent.
    """
    shape = z_shape(lumi_power)
    x, y, w = histogram(mass, window, n_bins)
    total, middle, half = y.sum() * w, 0.5 * sum(window), 0.5 * (window[1] - window[0])

    def model(m, n_sig, mz, sigma, ratio, wide, level, slope, curve=0.0):
        signal = shape.pdf(m, mz, [(1 - wide, sigma), (wide, ratio * sigma)])
        return total * (n_sig * signal + background(m, middle, half, level, slope, curve))

    names = ["n_signal", "mass", "rel_sigma", "wide_ratio", "wide_fraction", "bkg_level", "bkg_slope"]
    p0 = [0.95, 91.0, 0.0115, 2.0, 0.2, 0.002, -0.5]
    low, high = [0, 88, 0.004, 1.2, 0, 0, -10], [2, 94, 0.03, 6, 0.9, 0.1, 10]
    if curved:
        names, p0, low, high = names + ["bkg_curve"], p0 + [0.0], low + [-5], high + [5]
    result = binned_chi2_fit(name, x, y, w, model, p0, (low, high), names)
    p = result.values
    result.components = {
        "signal": lambda m: total * p[0] * shape.pdf(m, p[1], [(1 - p[4], p[2]), (p[4], p[3] * p[2])]),
        "background": lambda m: total * background(m, middle, half, *p[5:], *([] if curved else [0.0])),
    }
    return result


def upsilon_plateau(pairs, min_pt=MIN_ANGULAR_PT):
    """Same trigger-plateau requirement as the J/psi calibration sample."""
    return angular_pt(pairs, PDG["Upsilon(1S)"]["mass"]) > min_pt


def fit_upsilon_masses(mass, window=(8.6, 11.4), n_bins=112, curved=True, name="Upsilon"):
    """Three radiative peaks sharing one relative resolution, on an exponential."""
    states = ("1S", "2S", "3S")
    shapes = [PeakShape(PDG[f"Upsilon({s})"]["mass"]) for s in states]
    x, y, w = histogram(mass, window, n_bins)
    total, middle, half = y.sum() * w, 0.5 * sum(window), 0.5 * (window[1] - window[0])

    def model(m, n1, n2, n3, m1, m2, m3, sigma, ratio, wide, level, slope, curve=0.0):
        res = [(1 - wide, sigma), (wide, ratio * sigma)]
        signal = sum(n * s.pdf(m, c, res) for n, s, c in zip((n1, n2, n3), shapes, (m1, m2, m3)))
        return total * (signal + background(m, middle, half, level, slope, curve))

    names = ["n_1S", "n_2S", "n_3S", "mass_1S", "mass_2S", "mass_3S",
             "rel_sigma", "wide_ratio", "wide_fraction", "bkg_level", "bkg_slope"]
    p0 = [0.2, 0.08, 0.06, 9.455, 10.018, 10.35, 0.0075, 2.0, 0.3, 0.23, -0.2]
    low = [0, 0, 0, 9.35, 9.9, 10.25, 0.003, 1.2, 0, 0, -10]
    high = [1, 1, 1, 9.55, 10.12, 10.45, 0.03, 5, 0.9, 1, 10]
    if curved:
        names, p0, low, high = names + ["bkg_curve"], p0 + [0.0], low + [-5], high + [5]
    result = binned_chi2_fit(name, x, y, w, model, p0, (low, high), names)
    p = result.values
    res = [(1 - p[8], p[6]), (p[8], p[7] * p[6])]
    result.components = {
        s: (lambda m, n=p[i], sh=shapes[i], c=p[3 + i]: total * n * sh.pdf(m, c, res))
        for i, s in enumerate(states)}
    result.components["background"] = lambda m: total * background(
        m, middle, half, *p[9:], *([] if curved else [0.0]))
    return result
