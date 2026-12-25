"""Closure on toy data: inject a known miscalibration and check it is recovered."""

import numpy as np
import pytest

from src import calibrate
from src.calibrate import Calibration, angular_pt, fit_peak
from src.lineshape import PeakShape, z_shape
from src.skim import MUON_MASS, pair_mass

JPSI = 3.0969


def decay(parent_mass, pt, eta, phi, rng):
    """Isotropic two-body decays of moving parents, as a dict of muon columns."""
    n = len(pt)
    p_star = np.sqrt(parent_mass**2 / 4 - MUON_MASS**2)
    cos, azimuth = rng.uniform(-1, 1, n), rng.uniform(-np.pi, np.pi, n)
    sin = np.sqrt(1 - cos**2)
    star = p_star * np.stack([sin * np.cos(azimuth), sin * np.sin(azimuth), cos])
    parent = np.stack([pt * np.cos(phi), pt * np.sin(phi), pt * np.sinh(eta)])
    energy = np.sqrt((parent**2).sum(0) + parent_mass**2)
    along = (parent * star).sum(0)
    out = {}
    for name, sign in (("plus", 1), ("minus", -1)):
        e_star = parent_mass / 2
        p = sign * star + parent * (sign * along / (energy + parent_mass) + e_star) / parent_mass
        out[f"pt_{name}"] = np.hypot(p[0], p[1])
        out[f"eta_{name}"] = np.arcsinh(p[2] / out[f"pt_{name}"])
        out[f"phi_{name}"] = np.arctan2(p[1], p[0])
    return out


def smear(pairs, sigma, rng):
    n = len(pairs["pt_plus"])
    return {c: v * np.exp(rng.normal(0, sigma, n)) if c.startswith("pt") else v for c, v in pairs.items()}


def select(pairs, keep):
    return {c: v[keep] for c, v in pairs.items()}


def accepted(pairs):
    return (np.abs(pairs["eta_plus"]) < 2.4) & (np.abs(pairs["eta_minus"]) < 2.4)


@pytest.fixture(scope="module")
def jpsi():
    rng = np.random.default_rng(11)
    n = 700_000
    pt = 30 * rng.random(n) ** (-1 / 4)  # falling spectrum
    pairs = decay(JPSI, pt, rng.uniform(-2.3, 2.3, n), rng.uniform(-np.pi, np.pi, n), rng)
    return select(pairs, accepted(pairs) & (pairs["pt_plus"] > 3) & (pairs["pt_minus"] > 3))


def test_decay_reproduces_the_parent_mass(jpsi):
    assert np.allclose(pair_mass(jpsi), JPSI, atol=1e-6)


def test_angular_pt_equals_true_pt(jpsi):
    ratio = angular_pt(jpsi, JPSI) / np.sqrt(jpsi["pt_plus"] * jpsi["pt_minus"])
    assert np.quantile(np.abs(ratio - 1), 0.95) < 0.01  # muon mass matters only for lopsided pairs


def test_injected_scale_is_recovered(jpsi):
    injected = np.array([-0.0008, -0.0008, -0.001, -0.002, -0.0027, -0.0035])
    data = smear(jpsi, 0.010, np.random.default_rng(3))
    for side in ("plus", "minus"):
        data[f"pt_{side}"] = data[f"pt_{side}"] * (1 + injected[calibrate.eta_region(data[f"eta_{side}"])])
    found, info = calibrate.fit_scale(data, radiation=False)
    errors = np.sqrt(np.diag(found.covariance))[:6]
    assert info["ndf"] > 5
    assert np.all(np.abs(found.scale + injected) < 4 * errors + 2e-5)


def test_binning_in_measured_pt_is_biased_but_angular_pt_is_not(jpsi):
    """The reason for angular_pt: no miscalibration here, only resolution."""
    data = smear(jpsi, 0.02, np.random.default_rng(5))
    mass, shape = pair_mass(data), PeakShape(JPSI, radiation=False)
    measured = np.sqrt(data["pt_plus"] * data["pt_minus"])
    shift = {}
    for name, pt in (("measured", measured), ("angular", angular_pt(data, JPSI))):
        shift[name] = fit_peak(mass[(pt > 25) & (pt < 60)], shape, (2.85, 3.35), 0.014)
    assert shift["measured"][0] > 5 * shift["measured"][1]
    assert abs(shift["angular"][0]) < 4 * shift["angular"][1] + 2e-5


def test_injected_misalignment_is_recovered():
    rng = np.random.default_rng(13)
    n = 500_000
    z = decay(91.1879, rng.exponential(12, n), rng.uniform(-1.8, 1.8, n), rng.uniform(-np.pi, np.pi, n), rng)
    # Replace the fixed mass by the Z line shape by rescaling both momenta.
    grid = np.linspace(60, 122, 20_000)
    density = z_shape().pdf(grid, 91.1879, [(1, 1e-4)])
    cdf = np.cumsum(density) / density.sum()
    factor = np.interp(rng.random(n), cdf, grid) / 91.1879
    z = {c: v * factor if c.startswith("pt") else v for c, v in z.items()}
    z = smear(select(z, accepted(z)), 0.015, rng)
    injected = Calibration.identity()
    injected.harmonics[:, 2] = 8e-5  # sin(phi) term, 1/GeV
    z["pt_plus"] = injected.correct(z["pt_plus"], z["eta_plus"], z["phi_plus"], +1)
    z["pt_minus"] = injected.correct(z["pt_minus"], z["eta_minus"], z["phi_minus"], -1)
    found = calibrate.fit_alignment(z, Calibration.identity())
    # |eta| < 1.6, where the toy has muons. The constant term's mean is fixed at 0.
    residual = found.harmonics[1:5] + injected.harmonics[1:5]
    assert np.all(np.abs(residual) < 4 * found.harmonic_errors[1:5] + 2e-6)
    assert np.all(found.harmonics[1:5, 2] < -6e-5)
