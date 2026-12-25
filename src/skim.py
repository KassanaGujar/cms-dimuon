"""Skim: keep only the pairs near the J/psi, Upsilon and Z, with full kinematics.

The histograms in results/ only store masses, but calibrating the muon momentum
needs each muon's pt, eta and phi. Rereading 2 GB for every calibration
iteration would be slow, so this module makes one pass over the data and caches
the pairs in three mass windows as compact float32 arrays.

Pairs are ordered by charge, (mu+, mu-), rather than by pt. A magnetic-field or
energy-loss error shifts both charges the same way, while a misaligned tracker
shifts them in opposite directions, so the charge has to be kept.
"""

from pathlib import Path

import awkward as ak
import numpy as np

from src import load
from src.kinematics import invariant_mass

# Wider than any fit window, so pairs can migrate in when momenta are corrected.
WINDOWS = {"jpsi": (2.6, 3.6), "upsilon": (8.2, 11.8), "z": (58.0, 122.0)}
COLUMNS = ("pt_plus", "eta_plus", "phi_plus", "pt_minus", "eta_minus", "phi_minus")
MUON_MASS = 0.1056583755  # GeV, PDG


def charge_ordered_pairs(events):
    """Return a dict of COLUMNS for events with exactly one mu+ and one mu-."""
    keep = (events.nMuon == 2) & (ak.sum(events.Muon_charge, axis=1) == 0)
    selected = events[keep]
    order = ak.argsort(selected.Muon_charge, axis=1, ascending=False)  # +1 first
    out = {}
    for name in ("pt", "eta", "phi"):
        values = selected[f"Muon_{name}"][order]
        out[f"{name}_plus"] = ak.to_numpy(values[:, 0]).astype(np.float32)
        out[f"{name}_minus"] = ak.to_numpy(values[:, 1]).astype(np.float32)
    return out


def pair_mass(pairs, pt_plus=None, pt_minus=None):
    """Invariant mass of skimmed pairs, optionally with corrected momenta."""
    pt_plus = pairs["pt_plus"] if pt_plus is None else pt_plus
    pt_minus = pairs["pt_minus"] if pt_minus is None else pt_minus
    return invariant_mass(
        (pt_plus, pairs["eta_plus"], pairs["phi_plus"], MUON_MASS),
        (pt_minus, pairs["eta_minus"], pairs["phi_minus"], MUON_MASS),
    )


def build_skim(path_or_url, max_events=None):
    """One pass over the data; returns {window: {column: array}}."""
    parts = {w: {c: [] for c in COLUMNS} for w in WINDOWS}
    n_events = 0
    for chunk in load.iterate_events(path_or_url, max_events=max_events):
        n_events += len(chunk)
        pairs = charge_ordered_pairs(chunk)
        mass = pair_mass(pairs)
        for window, (low, high) in WINDOWS.items():
            inside = (mass > low) & (mass < high)
            for column in COLUMNS:
                parts[window][column].append(pairs[column][inside])
        print(f"\r  skimmed {n_events / 1e6:.0f} M events", end="", flush=True)
    print()
    return {w: {c: np.concatenate(v) for c, v in cols.items()} for w, cols in parts.items()}


def load_or_build(path_or_url, cache_dir, max_events=None):
    """Read the cached skim if there is one, otherwise build and cache it."""
    tag = "full" if max_events is None else str(max_events)
    cache = Path(cache_dir) / f"skim_{tag}.npz"
    if cache.exists():
        with np.load(cache) as f:
            return {w: {c: f[f"{w}/{c}"] for c in COLUMNS} for w in WINDOWS}
    skim = build_skim(path_or_url, max_events)
    cache.parent.mkdir(parents=True, exist_ok=True)
    np.savez(cache, **{f"{w}/{c}": a for w, cols in skim.items() for c, a in cols.items()})
    return skim
