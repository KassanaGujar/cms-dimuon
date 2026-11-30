"""Dimuon resonance analysis of CMS 2012 open data, start to finish.

    python run_analysis.py --max-events 1000000     # quick test on a subset
    python run_analysis.py --source local           # full file, downloaded once
    python run_analysis.py --refit                  # redo fits/plots from saved histograms

Steps:
  1. read the file in chunks                      (src/load.py)
  2. keep events with two opposite-charge muons   (src/select.py)
  3. compute each pair's invariant mass           (src/kinematics.py)
  4. fill histograms, chunk by chunk
  5. fit the Z, J/psi and Upsilon peaks           (src/fit.py)
  6. draw plots and write results/                (src/plot.py)
"""

import argparse
import csv
import json
import time
from pathlib import Path

import numpy as np

from src import fit, kinematics, load, plot
from src import select as selection

# Histogram binnings, in GeV. The full spectrum uses log-spaced bins so every
# decade of mass gets the same number of bins; the fit windows use equal bins.
BINNINGS = {
    "full":          np.logspace(np.log10(0.25), np.log10(300.0), 2001),
    "jpsi":          np.linspace(2.8, 3.4, 121),     # 5 MeV bins
    "upsilon":       np.linspace(8.5, 11.5, 121),    # 25 MeV bins
    "z":             np.linspace(70.0, 110.0, 81),   # 0.5 GeV bins
    "z_barrel":      np.linspace(70.0, 110.0, 81),   # both muons |eta| < 1.2
    "z_endcap":      np.linspace(70.0, 110.0, 81),   # both muons |eta| >= 1.2
}


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--max-events", type=int, default=None,
                        help="process only the first N events (default: all)")
    parser.add_argument("--source", choices=["https", "xrootd", "local"], default="https",
                        help="stream over HTTPS or XRootD, or download once and read "
                             "locally (default: https)")
    parser.add_argument("--data-dir", default="data",
                        help="where --source local caches the file (default: data/)")
    parser.add_argument("--output", default="results", help="output directory")
    parser.add_argument("--refit", action="store_true",
                        help="skip reading the data; reuse results/histograms.npz")
    return parser.parse_args()


def fill_histograms(source, max_events):
    """Run over the data once and return the filled histograms.

    Only histogram counts are kept between chunks, so memory use stays flat no
    matter how many events are processed.
    """
    counts = {name: np.zeros(len(edges) - 1, dtype=np.int64) for name, edges in BINNINGS.items()}
    n_read = n_selected = 0
    start = time.time()

    for chunk in load.iterate_events(source, max_events=max_events):
        muon1, muon2 = selection.select_dimuons(chunk)
        mass = kinematics.invariant_mass(muon1, muon2)
        region = selection.detector_region(muon1[1], muon2[1])  # index 1 = eta

        for name in ("full", "jpsi", "upsilon", "z"):
            counts[name] += np.histogram(mass, BINNINGS[name])[0]
        counts["z_barrel"] += np.histogram(mass[region == "barrel-barrel"], BINNINGS["z_barrel"])[0]
        counts["z_endcap"] += np.histogram(mass[region == "endcap-endcap"], BINNINGS["z_endcap"])[0]

        n_read += len(chunk)
        n_selected += len(mass)
        rate = n_read / (time.time() - start)
        print(f"  {n_read:>11,} events read, {n_selected:>11,} selected  ({rate:,.0f} events/s)")

    return counts, n_read, n_selected


def run_fits(counts):
    """Fit each peak; a fit that fails is reported and skipped, not fatal."""
    jobs = {
        "z": lambda: fit.fit_z(counts["z"], BINNINGS["z"]),
        # Same model in other windows, to see how much the mass depends on the
        # window choice (see the docstring of fit.fit_z).
        "z_wide": lambda: fit.fit_z(counts["z"], BINNINGS["z"], low=70.0, high=110.0,
                                    name="Z (70-110 GeV)"),
        "z_narrow": lambda: fit.fit_z(counts["z"], BINNINGS["z"], low=86.0, high=96.0,
                                      name="Z (86-96 GeV)"),
        "jpsi": lambda: fit.fit_jpsi(counts["jpsi"], BINNINGS["jpsi"]),
        "upsilon": lambda: fit.fit_upsilon(counts["upsilon"], BINNINGS["upsilon"]),
        "z_barrel": lambda: fit.fit_z(counts["z_barrel"], BINNINGS["z_barrel"],
                                      fix_width=True, name="Z barrel-barrel"),
        "z_endcap": lambda: fit.fit_z(counts["z_endcap"], BINNINGS["z_endcap"],
                                      fix_width=True, name="Z endcap-endcap"),
    }
    results = {}
    for name, job in jobs.items():
        try:
            results[name] = job()
        except (RuntimeError, ValueError) as error:
            print(f"  Fit '{name}' failed: {error}")
    return results


def mass_table(results):
    """One row per particle: fitted mass vs PDG."""
    rows = []
    if "jpsi" in results:
        rows.append(fit.compare_to_pdg("J/psi", *results["jpsi"].param("mass")))
    if "upsilon" in results:
        for state in ("1S", "2S", "3S"):
            rows.append(fit.compare_to_pdg(f"Upsilon({state})", *results["upsilon"].param(f"mass_{state}")))
    if "z" in results:
        rows.append(fit.compare_to_pdg("Z", *results["z"].param("mass")))
    return rows


def make_plots(counts, results, out, n_read):
    plot.plot_full_spectrum(counts["full"], BINNINGS["full"], out / "dimuon_spectrum.png", n_read)

    def mev(result, name):
        value, error = result.param(name)
        return f"{1000 * value:.1f} $\\pm$ {1000 * error:.1f} MeV"

    for key, filename, window in (("z", "fit_z.png", "84-98 GeV"),
                                  ("z_wide", "fit_z_wide_window.png", "70-110 GeV")):
        if key not in results:
            continue
        r = results[key]
        plot.plot_fit(r, out / filename,
                      f"Z $\\to \\mu^+\\mu^-$: Voigtian + exponential, fit window {window}",
                      summary_lines=[f"$m_Z$ = {r.param('mass')[0]:.3f} $\\pm$ {r.param('mass')[1]:.3f} GeV",
                                     f"$\\Gamma_Z$ = {r.param('width')[0]:.2f} $\\pm$ {r.param('width')[1]:.2f} GeV",
                                     f"$\\sigma$ = {r.param('sigma')[0]:.2f} $\\pm$ {r.param('sigma')[1]:.2f} GeV"])
    if "jpsi" in results:
        r = results["jpsi"]
        plot.plot_fit(r, out / "fit_jpsi.png", r"J/$\psi \to \mu^+\mu^-$: (Crystal Ball + Gaussian) + quadratic",
                      summary_lines=[f"$m$ = {mev(r, 'mass')}", f"$\\sigma$ = {mev(r, 'sigma')}"])
    if "upsilon" in results:
        r = results["upsilon"]
        plot.plot_fit(r, out / "fit_upsilon.png", r"$\Upsilon$(1S,2S,3S): 3 double Gaussians + cubic",
                      summary_lines=[f"$m_{{{s}}}$ = {mev(r, 'mass_' + s)}" for s in ("1S", "2S", "3S")]
                      + [f"$\\sigma_{{1S}}$ = {mev(r, 'sigma_1S')}"])
    regions = {label: results[key] for key, label in
               (("z_barrel", "barrel-barrel"), ("z_endcap", "endcap-endcap")) if key in results}
    if len(regions) == 2:
        plot.plot_resolution_comparison(regions, out / "z_resolution_barrel_vs_endcap.png")


def write_results(results, table, out, meta):
    with open(out / "results.json", "w") as f:
        json.dump({"meta": meta,
                   "fits": {k: r.as_dict() for k, r in results.items()},
                   "pdg_comparison": table}, f, indent=2)
    if table:
        with open(out / "results.csv", "w", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=list(table[0]))
            writer.writeheader()
            writer.writerows(table)


def print_summary(results, table):
    print("\nFit quality:")
    for r in results.values():
        print(f"  {r.name:<18} chi2/ndf = {r.chi2:8.1f} / {r.ndf:<4d} = {r.chi2 / r.ndf:.2f}")
    print("\nMass comparison with PDG:")
    print(f"  {'particle':<12} {'fitted [GeV]':>22} {'PDG [GeV]':>11} {'diff [MeV]':>11} {'diff [%]':>9} {'pull':>7}")
    for row in table:
        print(f"  {row['particle']:<12} {row['fitted_mass']:>12.5f} +- {row['fitted_error']:.5f}"
              f" {row['pdg_mass']:>11.5f} {1000 * row['difference']:>11.2f}"
              f" {row['relative_difference_percent']:>9.3f} {row['pull_sigma']:>7.1f}")
    print()
    for key in ("z_wide", "z_narrow"):
        if "z" in results and key in results:
            shift = results[key].param("mass")[0] - results["z"].param("mass")[0]
            print(f"  Z mass shift, {results[key].name} vs 84-98 GeV window: {1000 * shift:+.0f} MeV")
    for key in ("z", "z_barrel", "z_endcap"):
        if key in results:
            s, e = results[key].param("sigma")
            print(f"  {results[key].name:<18} resolution sigma = {s:.3f} +- {e:.3f} GeV")


def main():
    args = parse_args()
    out = Path(args.output)
    out.mkdir(parents=True, exist_ok=True)
    histogram_file = out / "histograms.npz"

    if args.refit:
        saved = np.load(histogram_file)
        counts = {name: saved[name] for name in BINNINGS}
        n_read, n_selected = int(saved["n_read"]), int(saved["n_selected"])
        print(f"Loaded histograms from {histogram_file} ({n_read:,} events)")
    else:
        source = load.resolve_source(args.source, args.data_dir)
        print(f"Reading {source}")
        counts, n_read, n_selected = fill_histograms(source, args.max_events)
        np.savez_compressed(histogram_file, n_read=n_read, n_selected=n_selected, **counts)

    results = run_fits(counts)
    table = mass_table(results)
    make_plots(counts, results, out, n_read)
    meta = {
        "dataset": "CMS DoubleMuParked 2012 (Run2012B+C), NanoAOD reduced on muons",
        "doi": "10.7483/OPENDATA.CMS.LVG5.QT81",
        "events_read": n_read,
        "events_selected": n_selected,
        "selection": "exactly 2 muons, opposite charge",
    }
    write_results(results, table, out, meta)
    print_summary(results, table)
    print(f"\nWrote plots and results to {out}/")


if __name__ == "__main__":
    main()
