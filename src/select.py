"""Event selection: events with exactly two muons of opposite charge.

A neutral particle that decays to mu+ mu- conserves charge, so its two muons
always have opposite charge. Keeping only such pairs throws away most
same-sign pairs, which come mostly from random combinations (for example
two unrelated muons from b-hadron decays) and cannot come from a single
neutral resonance.

Requiring *exactly* two muons keeps things simple: there is exactly one pair
per event, so no choice has to be made about which muons to pair up.
"""

import awkward as ak
import numpy as np

# Boundary between the CMS muon barrel and endcap regions, in |eta|.
BARREL_MAX_ABS_ETA = 1.2


def select_dimuons(events):
    """Return the two muons of each selected event as NumPy arrays.

    events : an awkward chunk from `load.iterate_events`.

    Returns (muon1, muon2), each a tuple (pt, eta, phi, mass) of flat NumPy
    arrays with one entry per selected event.
    """
    two_muons = events.nMuon == 2
    opposite_charge = ak.sum(events.Muon_charge, axis=1) == 0  # +1 + (-1) = 0
    selected = events[two_muons & opposite_charge]

    def muon(index):
        return tuple(
            ak.to_numpy(selected[branch][:, index])
            for branch in ("Muon_pt", "Muon_eta", "Muon_phi", "Muon_mass")
        )

    return muon(0), muon(1)


def detector_region(eta1, eta2):
    """Label each pair by where its two muons hit the detector.

    Returns an array of strings:
      "barrel-barrel" - both muons have |eta| < 1.2
      "endcap-endcap" - both muons have |eta| >= 1.2
      "mixed"         - one of each
    """
    in_barrel1 = np.abs(eta1) < BARREL_MAX_ABS_ETA
    in_barrel2 = np.abs(eta2) < BARREL_MAX_ABS_ETA
    return np.where(
        in_barrel1 & in_barrel2,
        "barrel-barrel",
        np.where(~in_barrel1 & ~in_barrel2, "endcap-endcap", "mixed"),
    )
