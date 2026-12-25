"""The line shapes against properties that can be derived independently."""

import numpy as np
import pytest

from src.lineshape import PeakShape, drell_yan, fsr_beta, fsr_cdf, z_shape


@pytest.mark.parametrize("mass", [3.0969, 9.4604, 91.1879])
def test_radiator_is_a_probability_distribution(mass):
    u = np.linspace(0, 1, 10_001)
    cdf = fsr_cdf(u, fsr_beta(mass))
    assert cdf[0] == 0 and np.isclose(cdf[-1], 1)
    assert np.all(np.diff(cdf) > 0)


def test_shape_without_radiation_is_a_gaussian():
    m = np.linspace(9.0, 9.9, 2000)
    pdf = PeakShape(9.4604, radiation=False).pdf(m, 9.5, [(1.0, 0.007)])
    x = np.log(m / 9.5)
    expected = np.exp(-0.5 * (x / 0.007) ** 2) / (0.007 * np.sqrt(2 * np.pi)) / m
    assert np.allclose(pdf, expected, atol=2e-3 * expected.max())


def test_shape_is_normalised():
    m = np.linspace(48, 180, 40_000)
    resolution = [(0.8, 0.012), (0.2, 0.024)]
    area = np.trapezoid(z_shape(radiation=False).pdf(m, 91.1879, resolution), m)
    assert np.isclose(area, 1, atol=1e-3)
    # With radiation, only pairs that radiated below 48 GeV are missing.
    lost = 1 - fsr_cdf(1 - (48 / 91.1879) ** 2, fsr_beta(91.1879))
    radiated = np.trapezoid(z_shape().pdf(m, 91.1879, resolution), m)
    assert np.isclose(radiated, 1 - lost, atol=2e-3)


def test_radiation_only_moves_mass_down():
    m = np.linspace(85, 97, 6000)
    on = z_shape().pdf(m, 91.1879, [(1, 0.012)])
    off = z_shape(radiation=False).pdf(m, 91.1879, [(1, 0.012)])
    assert m[on.argmax()] < m[off.argmax()]


def test_radiation_matches_direct_sampling():
    """FFT convolution against a Monte Carlo that inverts the radiator CDF."""
    rng = np.random.default_rng(7)
    beta = fsr_beta(9.4604)
    grid = np.concatenate([[0], np.logspace(-300 * beta, 0, 200_001)])
    u = np.interp(rng.random(2_000_000), fsr_cdf(grid, beta), grid)
    sampled = 9.4604 * np.sqrt(1 - u) * np.exp(rng.normal(0, 0.007, len(u)))
    counts, edges = np.histogram(sampled, 40, (8.8, 9.7))
    centers = 0.5 * (edges[1:] + edges[:-1])
    fine = centers[:, None] + np.linspace(-0.5, 0.5, 21) * (edges[1] - edges[0])
    expected = len(u) * (edges[1] - edges[0]) * PeakShape(9.4604).pdf(fine, 9.4604, [(1, 0.007)]).mean(axis=1)
    chi2 = np.sum((counts - expected) ** 2 / expected)
    assert chi2 / 40 < 2


def test_z_rate_peaks_at_the_z():
    m = np.linspace(80, 100, 20_001)
    assert abs(m[drell_yan(m, 91.1879).argmax()] - 91.1879) < 0.1
