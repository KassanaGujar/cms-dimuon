"""Four-vectors and invariant mass, written out explicitly.

Natural units throughout (c = 1): energies, momenta and masses are all in GeV.

CMS coordinates: z along the beam, x towards the centre of the LHC ring,
y upwards. A track is described by
    pt  - transverse momentum, the momentum component in the x-y plane
    eta - pseudorapidity, eta = -ln(tan(theta / 2)), theta = angle to the beam
    phi - azimuthal angle in the x-y plane
    m   - the particle's rest mass (the muon mass, 0.1057 GeV)
See DERIVATIONS.md for where each formula below comes from.
"""

import numpy as np


def to_cartesian(pt, eta, phi, mass):
    """Convert (pt, eta, phi, m) to the four-momentum (E, px, py, pz).

    px, py : project pt onto the x and y axes with the azimuthal angle phi.
    pz     : pz = pt * sinh(eta), because pt = p sin(theta), pz = p cos(theta)
             and cot(theta) = sinh(eta) for eta = -ln(tan(theta/2)).
    |p|    : |p| = pt * cosh(eta), from |p|^2 = pt^2 + pz^2 and
             cosh^2 - sinh^2 = 1.
    E      : E^2 = |p|^2 + m^2, the energy-momentum relation.

    Inputs are converted to float64 first. The data are stored as float32, and
    near threshold the mass is a small difference of large numbers
    (E^2 - |p|^2), where float32 rounding would add visible noise.
    """
    pt = np.asarray(pt, dtype=np.float64)
    eta = np.asarray(eta, dtype=np.float64)
    phi = np.asarray(phi, dtype=np.float64)
    mass = np.asarray(mass, dtype=np.float64)

    px = pt * np.cos(phi)
    py = pt * np.sin(phi)
    pz = pt * np.sinh(eta)
    p = pt * np.cosh(eta)
    energy = np.sqrt(p**2 + mass**2)
    return energy, px, py, pz


def invariant_mass(muon1, muon2):
    """Invariant mass of a pair of particles.

    muon1, muon2 : tuples (pt, eta, phi, m) of equal-length arrays.

    The pair's four-momentum is the sum of the two four-momenta, and its
    invariant mass is the Minkowski "length" of that sum:
        m^2 = (E1 + E2)^2 - |p1 + p2|^2
    This quantity is the same in every reference frame, so it equals the rest
    mass of a parent particle that decayed into the pair.
    """
    e1, px1, py1, pz1 = to_cartesian(*muon1)
    e2, px2, py2, pz2 = to_cartesian(*muon2)

    energy = e1 + e2
    px = px1 + px2
    py = py1 + py2
    pz = pz1 + pz2

    mass_squared = energy**2 - (px**2 + py**2 + pz**2)
    # Rounding can make m^2 a tiny bit negative for nearly collinear pairs.
    return np.sqrt(np.clip(mass_squared, 0.0, None))
