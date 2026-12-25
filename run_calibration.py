"""Calibrate the muon momentum with the data, then measure the Z and Upsilon masses.

    python run_calibration.py                 # full dataset (downloads 2.2 GB once)
    python run_calibration.py --workers 3     # use fewer processes

Reads the data once (cached as data/skim_full.npz), then runs the baseline
measurement and every systematic variation in parallel. Writes
results/calibration.json and the calibration plots.
"""

import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from src import calibrate, calibration_plots, load, mass_fits, skim
from src.fit import PDG
from src.lineshape import z_shape

PARTICLES = ("Upsilon(1S)", "Upsilon(2S)", "Upsilon(3S)", "Z")

# name: (options for the J/psi scale fit, Z fit options, Upsilon fit options).
# Each entry changes one choice; its shift from the baseline is that uncertainty.
VARIATIONS = {
    "baseline":                    ({}, {}, {}),
    "J/psi plateau cut 16 GeV":    ({"min_pt": 16.0}, {}, {}),
    "scale only, no energy loss":  ({"model": "scale"}, {}, {}),
    "J/psi window 2.90-3.30":      ({"window": (2.90, 3.30)}, {}, {}),
    "narrower fit window":         ({}, {"window": (80.0, 100.0), "n_bins": 80},
                                    {"window": (9.0, 11.0), "n_bins": 80}),
    "simpler background":          ({}, {"curved": False}, {"curved": False}),
    "parton luminosity power 1.0": ({}, {"lumi_power": 1.0}, None),
    "parton luminosity power 1.6": ({}, {"lumi_power": 1.6}, None),
}
# Variations of the same choice: only the larger one counts in the total.
GROUPS = [["J/psi plateau cut 16 GeV"], ["scale only, no energy loss"], ["J/psi window 2.90-3.30"],
          ["narrower fit window"], ["simpler background"],
          ["parton luminosity power 1.0", "parton luminosity power 1.6"]]

_skim = None


def start_worker(source, data_dir):
    global _skim
    _skim = skim.load_or_build(source, data_dir)


def measure(calibration, z_options, upsilon_options):
    """Masses as {particle: (value, statistical error)}, plus the fits."""
    masses, fits = {}, {}
    if z_options is not None:
        fits["z"] = mass_fits.fit_z_mass(calibration.corrected_mass(_skim["z"]), **z_options)
        masses["Z"] = fits["z"].param("mass")
    if upsilon_options is not None:
        ups = _skim["upsilon"]
        mass = calibration.corrected_mass(ups)[mass_fits.upsilon_plateau(ups)]
        fits["upsilon"] = mass_fits.fit_upsilon_masses(mass, **upsilon_options)
        for state in ("1S", "2S", "3S"):
            masses[f"Upsilon({state})"] = fits["upsilon"].param(f"mass_{state}")
    return {k: (float(v), float(e)) for k, (v, e) in masses.items()}, fits


def run_variation(name):
    """Scale-only calibration, so variations need not repeat the alignment fit."""
    scale_options, z_options, upsilon_options = VARIATIONS[name]
    calibration, info = calibrate.fit_scale(_skim["jpsi"], **scale_options)
    masses, _ = measure(calibration, z_options, upsilon_options)
    return name, {"masses": masses, "jpsi_chi2": info["chi2"], "jpsi_ndf": info["ndf"]}


def run_alignment(_):
    """Full calibration, with before/after inputs for the plots."""
    identity = calibrate.Calibration.identity()
    calibration, info = calibrate.calibrate(_skim)
    shape = z_shape(n_grid=2048)
    after = calibrate.z_phi_shifts(_skim["z"], calibration.corrected_mass(_skim["z"]), shape)[:2]
    raw, raw_fits = measure(identity, {}, {})
    final, fits = measure(calibration, {}, {})
    uncertainty = {"Z": calibration.scale_uncertainty(_skim["z"])}
    keep = mass_fits.upsilon_plateau(_skim["upsilon"])
    on_plateau = {c: a[keep] for c, a in _skim["upsilon"].items()}
    for state in ("1S", "2S", "3S"):
        uncertainty[f"Upsilon({state})"] = calibration.scale_uncertainty(on_plateau)
    strip = lambda f: {**f.as_dict(), "centers": f.centers, "counts": f.counts,
                       "curve": f.model(f.centers, *f.values),
                       "background": f.components["background"](f.centers)}
    return {"calibration": calibration, "cells": info["cells"],
            "phi_after": after, "raw": raw, "final": final, "scale_uncertainty": uncertainty,
            "fits": {k: strip(f) for k, f in fits.items()},
            "raw_fits": {k: strip(f) for k, f in raw_fits.items()}}


def run_phi_before(_):
    """Uncorrected Z shift against muon direction, for the plot."""
    mass = calibrate.Calibration.identity().corrected_mass(_skim["z"])
    return calibrate.z_phi_shifts(_skim["z"], mass, z_shape(n_grid=2048))[:2]


def run_threshold_scan(_):
    """J/psi shift against angular pt with no plateau cut, for the plot."""
    _, info = calibrate.fit_scale(_skim["jpsi"], min_pt=0.0, n_pt=10)
    return info["cells"]


def error_budget(variations, scale_uncertainty):
    base = variations["baseline"]["masses"]
    budget = {}
    for particle in PARTICLES:
        terms = {"calibration statistics": scale_uncertainty[particle] * base[particle][0]}
        for group in GROUPS:
            shifts = [variations[n]["masses"][particle][0] - base[particle][0]
                      for n in group if particle in variations[n]["masses"]]
            if shifts:
                label = group[0] if len(group) == 1 else "parton luminosity power 1.0-1.6"
                terms[label] = max(shifts, key=abs)
        budget[particle] = {**terms, "total": float(np.sqrt(sum(v**2 for v in terms.values())))}
    return budget


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--data-dir", default="data")
    parser.add_argument("--output", default="results")
    parser.add_argument("--workers", type=int, default=5)
    args = parser.parse_args()
    out = Path(args.output)
    out.mkdir(parents=True, exist_ok=True)
    source = load.resolve_source("local", args.data_dir)
    skim.load_or_build(source, args.data_dir)  # build the cache once, before the workers start

    with ProcessPoolExecutor(args.workers, initializer=start_worker,
                             initargs=(source, args.data_dir)) as pool:
        full = pool.submit(run_alignment, None)  # slowest job first
        phi_before = pool.submit(run_phi_before, None)
        scan = pool.submit(run_threshold_scan, None)
        variations = dict(pool.map(run_variation, VARIATIONS))
        full, scan, phi_before = full.result(), scan.result(), phi_before.result()

    budget = error_budget(variations, full["scale_uncertainty"])
    summary = {}
    print(f"\n{'':<12}{'raw - PDG':>11}{'calibrated - PDG':>18}{'stat':>7}{'syst':>7}   [MeV]")
    for particle in PARTICLES:
        pdg = PDG[particle]["mass"]
        (raw, _), (mass, stat) = full["raw"][particle], full["final"][particle]
        syst = budget[particle]["total"]
        summary[particle] = {"pdg": pdg, "raw": raw, "calibrated": mass, "stat": stat, "syst": syst,
                             "pull": (mass - pdg) / np.hypot(stat, syst)}
        print(f"{particle:<12}{1e3 * (raw - pdg):>11.1f}{1e3 * (mass - pdg):>18.1f}{1e3 * stat:>7.1f}{1e3 * syst:>7.1f}")
    for key, f in full["fits"].items():
        print(f"{key} fit chi2/ndf = {f['chi2']:.0f}/{f['ndf']}")

    c = full["calibration"]
    fit_info = lambda fits: {k: {n: f[n] for n in ("parameters", "chi2", "ndf")} for k, f in fits.items()}
    with open(out / "calibration.json", "w") as f:
        json.dump({"summary": summary, "error_budget_GeV": budget, "variations": variations,
                   "scale_A": c.scale.tolist(),
                   "scale_A_error": np.sqrt(np.diag(c.covariance))[:len(c.scale)].tolist(),
                   "abs_eta_edges": calibrate.ETA_EDGES.tolist(),
                   "alignment_harmonics_per_GeV": c.harmonics.tolist(),
                   "alignment_errors_per_GeV": c.harmonic_errors.tolist(),
                   "fits_before": fit_info(full["raw_fits"]), "fits_after": fit_info(full["fits"])},
                  f, indent=2)
    calibration_plots.threshold(scan, out / "calibration_jpsi_plateau.png")
    calibration_plots.alignment(phi_before, full["phi_after"], out / "calibration_alignment.png")
    calibration_plots.closure(summary, out / "calibration_closure.png")
    calibration_plots.z_fit(full["fits"]["z"], summary["Z"], out / "calibration_z_fit.png")
    print(f"Wrote calibration.json and plots to {out}/")


if __name__ == "__main__":
    main()
