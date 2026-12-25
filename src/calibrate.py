"""Muon momentum calibration from the data itself.

Correction applied to each muon (q = charge, r = |eta| region):

    pt' = pt * (1 + A_r + e_r / pt)        charge-even: field/material/scale
    1/pt'' = 1/pt' + q * M(eta, phi)       charge-odd: tracker misalignment

* A and e come from the J/psi mass only.
* M comes from the *difference* between Z peaks binned in the mu+ and in the
  mu- direction. A common shift of the Z cancels in that difference, so the
  absolute Z mass is never used.
The Upsilon and Z masses are therefore independent tests of the result.

Why the binning uses angles: grouping pairs by *measured* pt sorts them by their
own measurement error (on a falling spectrum, high-pt bins collect upward
fluctuations), which moves the peak by about n * sigma^2, as large as the effect
being measured. For a known parent mass the opening angle alone gives
    sqrt(pt1 pt2) = m / sqrt(2 (cosh d_eta - cos d_phi)),
and CMS measures angles far better than momenta, so that is what is binned.
"""

from dataclasses import dataclass

import numpy as np
from scipy.optimize import curve_fit

from src.fit import PDG
from src.lineshape import PeakShape, z_shape
from src.skim import MUON_MASS, pair_mass

ETA_EDGES = np.array([0.0, 0.4, 0.8, 1.2, 1.6, 2.1, 2.4001])
N_REGIONS = len(ETA_EDGES) - 1
ODD_ETA_EDGES = np.array([-2.4001, -1.6, -0.8, 0.0, 0.8, 1.6, 2.4001])
N_ODD_ETA = len(ODD_ETA_EDGES) - 1
N_PHI = 12
MIN_PAIRS = 4000
# Very weak priors: they only matter where the data cannot determine a term, and
# keep the fit solvable there. All are far larger than the fitted corrections.
PRIOR_SCALE, PRIOR_LOSS, PRIOR_ODD = 0.02, 0.1, 1e-3  # relative, GeV, 1/GeV
# Below this the dimuon trigger threshold keeps mostly upward fluctuations, which
# hides the scale offset (the J/psi shift only reaches a plateau above ~14 GeV).
MIN_ANGULAR_PT = 14.0


@dataclass
class Calibration:
    scale: np.ndarray        # A_r
    loss: np.ndarray         # e_r in GeV
    covariance: np.ndarray   # of (A_0..A_n, e_0..e_n)
    harmonics: np.ndarray    # M: (eta bin, [1, cos phi, sin phi, cos 2phi, sin 2phi]) in 1/GeV
    harmonic_errors: np.ndarray = None

    @classmethod
    def identity(cls):
        n = N_REGIONS
        return cls(np.zeros(n), np.zeros(n), np.zeros((2 * n, 2 * n)), np.zeros((N_ODD_ETA, 5)))

    def correct(self, pt, eta, phi, charge):
        region = eta_region(eta)
        pt = np.asarray(pt, dtype=float)
        corrected = pt * (1 + self.scale[region]) + self.loss[region]
        odd = np.sum(self.harmonics[odd_eta_bin(eta)] * phi_basis(phi), axis=-1)
        return corrected / (1 + charge * odd * corrected)

    def corrected_mass(self, pairs):
        return pair_mass(pairs,
                         self.correct(pairs["pt_plus"], pairs["eta_plus"], pairs["phi_plus"], +1),
                         self.correct(pairs["pt_minus"], pairs["eta_minus"], pairs["phi_minus"], -1))

    def scale_uncertainty(self, pairs):
        """Relative mass uncertainty from the statistical errors on A and e."""
        gradient = np.zeros(2 * N_REGIONS)
        n = len(pairs["pt_plus"])
        for side in ("plus", "minus"):
            region = eta_region(pairs[f"eta_{side}"])
            gradient[:N_REGIONS] += 0.5 * np.bincount(region, minlength=N_REGIONS) / n
            gradient[N_REGIONS:] += 0.5 * np.bincount(
                region, 1 / pairs[f"pt_{side}"].astype(float), N_REGIONS) / n
        return float(np.sqrt(gradient @ self.covariance @ gradient))


def eta_region(eta):
    return np.clip(np.digitize(np.abs(eta), ETA_EDGES) - 1, 0, N_REGIONS - 1)


def odd_eta_bin(eta):
    return np.clip(np.digitize(eta, ODD_ETA_EDGES) - 1, 0, N_ODD_ETA - 1)


def phi_basis(phi):
    phi = np.asarray(phi, dtype=float)
    return np.stack([np.ones_like(phi), np.cos(phi), np.sin(phi),
                     np.cos(2 * phi), np.sin(2 * phi)], axis=-1)


def angular_pt(pairs, mass):
    """sqrt(pt1 pt2) implied by the opening angle for a parent of known mass."""
    d_eta = pairs["eta_plus"].astype(float) - pairs["eta_minus"]
    d_phi = pairs["phi_plus"].astype(float) - pairs["phi_minus"]
    # Subtracting 4 m_mu^2 accounts for the muon mass (exact for equal momenta).
    return np.sqrt((mass**2 - 4 * MUON_MASS**2)
                   / np.maximum(2 * (np.cosh(d_eta) - np.cos(d_phi)), 1e-9))


def fit_peak(mass, shape, window, sigma0, n_bins=100):
    """Peak position relative to the PDG mass: (shift, error, sigma, chi2/ndf) or None.

    Model: radiative line shape with two resolution Gaussians (the second twice
    as wide, free fraction) on an exponential background.
    """
    counts, edges = np.histogram(mass, n_bins, window)
    centers, width = 0.5 * (edges[1:] + edges[:-1]), edges[1] - edges[0]
    middle, total = shape.reference, counts.sum()
    if total < MIN_PAIRS:
        return None

    def model(m, n_sig, shift, sigma, wide, n_bkg, slope):
        signal = shape.pdf(m, middle * (1 + shift), [(1 - wide, sigma), (wide, 2 * sigma)])
        t = (m - middle) / (window[1] - window[0])
        return total * width * (n_sig * signal + n_bkg * np.exp(slope * t) / (window[1] - window[0]))

    bounds = ([0, -0.03, 0.2 * sigma0, 0, 0, -20], [2, 0.03, 5 * sigma0, 0.8, 2, 20])
    try:
        values, cov = curve_fit(model, centers, counts, p0=[0.6, -0.001, sigma0, 0.2, 0.4, -0.5],
                                sigma=np.sqrt(np.maximum(counts, 1)), absolute_sigma=True,
                                bounds=bounds, x_scale=[1, 1e-3, sigma0, 1, 1, 1], max_nfev=300)
    except RuntimeError:
        return None
    chi2 = np.sum((counts - model(centers, *values)) ** 2 / np.maximum(counts, 1))
    return values[1], np.sqrt(cov[1, 1]), values[2], chi2 / (n_bins - len(values))


def fit_scale(jpsi, model="scale+loss", window=(2.85, 3.35), n_pt=4, min_pt=MIN_ANGULAR_PT, radiation=True):
    """Solve for A_r and e_r from J/psi peaks in (region+, region-, angular pt) cells.

    To first order dm/m = (dpt1/pt1 + dpt2/pt2) / 2, so each cell's shift is a
    linear equation in the unknowns and the whole system is weighted least squares.
    """
    target = PDG["J/psi"]["mass"]
    shape = PeakShape(target, radiation=radiation, n_grid=4096)
    mass = pair_mass(jpsi)
    ra, rb = eta_region(jpsi["eta_plus"]), eta_region(jpsi["eta_minus"])
    low, high = np.minimum(ra, rb), np.maximum(ra, rb)
    pt_hat = angular_pt(jpsi, target)
    inverse = {"plus": 1 / jpsi["pt_plus"].astype(float), "minus": 1 / jpsi["pt_minus"].astype(float)}
    in_window = (mass > window[0]) & (mass < window[1]) & (pt_hat > min_pt)
    rows, shifts, errors, cells = [], [], [], []
    for i in range(N_REGIONS):
        for j in range(i, N_REGIONS):
            pair = np.flatnonzero(in_window & (low == i) & (high == j))
            if len(pair) < 2 * MIN_PAIRS:
                continue
            n_here = min(n_pt, len(pair) // (2 * MIN_PAIRS))
            edges = np.quantile(pt_hat[pair], np.linspace(0, 1, n_here + 1))
            edges[-1] += 1
            which = np.digitize(pt_hat[pair], edges) - 1
            for k in range(n_here):
                cell = pair[which == k]
                fitted = fit_peak(mass[cell], shape, window, 0.006 + 0.0015 * (i + j) / 2)
                if fitted is None or not 0 < fitted[1] < 0.005:
                    continue
                row = np.zeros(2 * N_REGIONS)
                for region, inv in ((ra, inverse["plus"]), (rb, inverse["minus"])):
                    row[:N_REGIONS] += 0.5 * np.bincount(region[cell], minlength=N_REGIONS) / len(cell)
                    row[N_REGIONS:] += 0.5 * np.bincount(region[cell], inv[cell], N_REGIONS) / len(cell)
                rows.append(row)
                shifts.append(fitted[0])
                errors.append(fitted[1])
                cells.append((i, j, float(np.mean(pt_hat[cell])), *map(float, fitted)))
    rows, shifts, errors = np.array(rows), np.array(shifts), np.array(errors)
    # The correction must undo the observed shift.
    free = {"scale+loss": np.arange(2 * N_REGIONS), "scale": np.arange(N_REGIONS),
            "loss": np.arange(N_REGIONS, 2 * N_REGIONS)}[model]
    design = rows[:, free] / errors[:, None]
    prior = np.repeat([PRIOR_SCALE, PRIOR_LOSS], N_REGIONS)[free]
    cov = np.linalg.inv(design.T @ design + np.diag(prior**-2.0))
    solution = cov @ design.T @ (-shifts / errors)
    chi2 = float(np.sum((design @ solution + shifts / errors) ** 2))
    # Cells scatter a little more than their errors allow, so widen the errors (PDG recipe).
    cov = cov * max(1.0, chi2 / (len(shifts) - len(free)))
    full, full_cov = np.zeros(2 * N_REGIONS), np.zeros((2 * N_REGIONS,) * 2)
    full[free] = solution
    full_cov[np.ix_(free, free)] = cov
    calibration = Calibration(full[:N_REGIONS], full[N_REGIONS:], full_cov, np.zeros((N_ODD_ETA, 5)))
    return calibration, {"chi2": chi2, "ndf": len(shifts) - len(free), "cells": cells}


def z_phi_shifts(z, mass, shape, n_phi=N_PHI):
    """Z peak shift when the mu+ (or the mu-) points into each (eta, phi) cell.

    Returns phi bin centres and {side: array(eta bin, phi bin, [shift, error])},
    plus the list of pairs in each cell for fit_alignment.
    """
    edges = np.linspace(-np.pi, np.pi, n_phi + 1)
    in_window = (mass > 80) & (mass < 100)
    out, members = {}, {}
    for side in ("plus", "minus"):
        eta = odd_eta_bin(z[f"eta_{side}"])
        phi = np.clip(np.digitize(z[f"phi_{side}"], edges) - 1, 0, n_phi - 1)
        cell = np.where(in_window, eta * n_phi + phi, -1)
        order = np.argsort(cell, kind="stable")
        starts = np.searchsorted(cell[order], np.arange(N_ODD_ETA * n_phi + 1))
        table = np.full((N_ODD_ETA, n_phi, 2), np.nan)
        for c in range(N_ODD_ETA * n_phi):
            chosen = order[starts[c]:starts[c + 1]]
            members[side, c] = chosen
            fitted = fit_peak(mass[chosen], shape, (80, 100), 0.013, n_bins=60)
            if fitted is not None and 0 < fitted[1] < 0.01:
                table[divmod(c, n_phi)] = fitted[:2]
        out[side] = table
    return 0.5 * (edges[1:] + edges[:-1]), out, members


def alignment_response(z):
    """d(relative mass) / d(M parameters) for each pair, shape (pairs, eta bins * 5).

    dpt/pt = -q M pt, and dm/m is half the sum over the two muons. Both muons
    matter: Z muons are nearly back to back, so a sin(phi) misalignment shifts
    the partner's momentum in the direction that doubles the effect.
    """
    response = np.zeros((len(z["pt_plus"]), N_ODD_ETA, 5), dtype=np.float32)
    rows = np.arange(len(response))
    for side, charge in (("plus", 1), ("minus", -1)):
        basis = phi_basis(z[f"phi_{side}"]) * z[f"pt_{side}"].astype(float)[:, None]
        response[rows, odd_eta_bin(z[f"eta_{side}"])] += -0.5 * charge * basis
    return response.reshape(len(response), -1)


def fit_alignment(z, calibration, iterations=2):
    """Solve for M(eta, phi) from shift(mu+ in cell) - shift(mu- in cell).

    One combination is invisible to this method: a constant M everywhere shifts
    both samples equally. Left free it drifts to large values and distorts the
    mass at second order, so the average constant term is fixed to zero. The
    other 29 combinations are all determined by the data.
    """
    mass_window = calibration.corrected_mass(z)
    near = (mass_window > 78) & (mass_window < 102)
    z = {c: v[near] for c, v in z.items()}
    shape, response = z_shape(n_grid=2048), alignment_response(z)
    uniform = np.tile([1.0, 0, 0, 0, 0], N_ODD_ETA) / N_ODD_ETA
    fix_uniform = np.outer(uniform, uniform) / 1e-8**2
    for _ in range(iterations):
        _, shifts, members = z_phi_shifts(z, calibration.corrected_mass(z), shape)
        plus, minus = shifts["plus"].reshape(-1, 2), shifts["minus"].reshape(-1, 2)
        rows, targets = [], []
        for c in np.flatnonzero(np.isfinite(plus[:, 0]) & np.isfinite(minus[:, 0])):
            error = np.hypot(plus[c, 1], minus[c, 1])
            effect = (response[members["plus", c]].mean(axis=0, dtype=float)
                      - response[members["minus", c]].mean(axis=0, dtype=float))
            rows.append(effect / error)
            targets.append(-(plus[c, 0] - minus[c, 0]) / error)
        rows, targets = np.array(rows), np.array(targets)
        normal = rows.T @ rows + np.eye(rows.shape[1]) / PRIOR_ODD**2 + fix_uniform
        update = np.linalg.solve(normal, rows.T @ targets).reshape(N_ODD_ETA, 5)
        calibration = Calibration(calibration.scale, calibration.loss, calibration.covariance,
                                  calibration.harmonics + update,
                                  np.sqrt(np.diag(np.linalg.inv(normal))).reshape(N_ODD_ETA, 5))
    return calibration


def calibrate(skim, **options):
    calibration, info = fit_scale(skim["jpsi"], **options)
    return fit_alignment(skim["z"], calibration), info
