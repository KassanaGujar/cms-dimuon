"""Sanity checks for the kinematics, each one a fact you can verify by hand.

Run with:  python -m pytest
"""

import numpy as np

from src.kinematics import invariant_mass, to_cartesian

MUON_MASS = 0.1056583755  # GeV


def test_particle_at_rest_has_energy_equal_to_mass():
    energy, px, py, pz = to_cartesian(0.0, 0.0, 0.0, MUON_MASS)
    assert np.isclose(energy, MUON_MASS)
    assert px == py == pz == 0.0


def test_eta_zero_means_no_momentum_along_beam():
    # eta = 0 is theta = 90 degrees: the muon flies perpendicular to the beam.
    energy, px, py, pz = to_cartesian(10.0, 0.0, 0.0, 0.0)
    assert np.isclose(pz, 0.0)
    assert np.isclose(px, 10.0)
    assert np.isclose(energy, 10.0)  # massless: E = |p|


def test_back_to_back_pair_mass_is_twice_the_energy():
    # Two massless particles with equal and opposite momenta: total momentum is
    # zero, so m = E1 + E2 = 2 * 45 GeV.
    mass = invariant_mass((45.0, 0.0, 0.0, 0.0), (45.0, 0.0, np.pi, 0.0))
    assert np.isclose(mass, 90.0)


def test_mass_does_not_depend_on_rotation_in_phi():
    a = (20.0, 0.5, 0.3, MUON_MASS)
    b = (15.0, -1.1, 2.0, MUON_MASS)
    rotated_a = (20.0, 0.5, 0.3 + 1.0, MUON_MASS)
    rotated_b = (15.0, -1.1, 2.0 + 1.0, MUON_MASS)
    assert np.isclose(invariant_mass(a, b), invariant_mass(rotated_a, rotated_b))


def test_mass_does_not_depend_on_boost_along_beam():
    # A boost along z shifts every rapidity by the same amount. For massless
    # particles rapidity equals pseudorapidity, so shifting both etas by the
    # same constant must leave the pair mass unchanged.
    a = (30.0, 0.2, 0.0, 0.0)
    b = (25.0, -0.7, 2.5, 0.0)
    boosted_a = (30.0, 0.2 + 1.5, 0.0, 0.0)
    boosted_b = (25.0, -0.7 + 1.5, 2.5, 0.0)
    assert np.isclose(invariant_mass(a, b), invariant_mass(boosted_a, boosted_b))


def test_pair_mass_never_below_sum_of_rest_masses():
    rng = np.random.default_rng(1)
    n = 10_000
    a = (rng.uniform(3, 50, n), rng.uniform(-2.4, 2.4, n), rng.uniform(-np.pi, np.pi, n), np.full(n, MUON_MASS))
    b = (rng.uniform(3, 50, n), rng.uniform(-2.4, 2.4, n), rng.uniform(-np.pi, np.pi, n), np.full(n, MUON_MASS))
    assert np.all(invariant_mass(a, b) >= 2 * MUON_MASS - 1e-9)
