# Dimuon resonances in CMS Open Data (2012, √s = 8 TeV)

## Abstract
This project selects events with exactly two opposite-charge muons from
61.5 million proton–proton collisions recorded by the CMS detector in 2012,
and computes each pair's invariant mass. The 24.1 million selected pairs show
every known resonance that decays to two muons, from the η (0.55 GeV) to the
Z boson (91 GeV). Fits to the J/ψ, Υ(1S, 2S, 3S) and Z peaks measure their
masses and the detector's mass resolution, and the masses are compared with
the Particle Data Group (PDG) values.

![Dimuon spectrum](results/dimuon_spectrum.png)

The broad bump around 20–40 GeV isn't a particle. It comes from the trigger
and the muon momentum thresholds, which remove low-momentum pairs.

## Results (full dataset)

| Particle | Fitted mass [GeV] | PDG 2026 [GeV] | Difference | Difference [%] |
|---|---|---|---|---|
| J/ψ | 3.09357 ± 0.00003 | 3.096900 | −3.3 MeV | −0.11 |
| Υ(1S) | 9.44726 ± 0.00030 | 9.46040 | −13.1 MeV | −0.14 |
| Υ(2S) | 10.01035 ± 0.00060 | 10.02340 | −13.1 MeV | −0.13 |
| Υ(3S) | 10.34198 ± 0.00080 | 10.35510 | −13.1 MeV | −0.13 |
| Z | 90.817 ± 0.002 (stat) ± ~0.11 (window) | 91.1879 | −371 MeV | −0.41 |

Uncertainties are statistical only, except the Z window variation
(−108 MeV for a 70–110 GeV window, +39 MeV for 86–96 GeV).

| Fit | Model | χ²/ndf | Resolution |
|---|---|---|---|
| J/ψ | (Crystal Ball + Gaussian) + quadratic | 726 / 110 | σ = 24.4 MeV core, 45.7 MeV wide (56% core) |
| Υ | 3 × double Gaussian + cubic | 273 / 107 | σ(1S) = 70.3 MeV core, ×2.0 wide (46% core) |
| Z, 84–98 GeV | Voigtian + exponential | 2130 / 22 | σ = 1.17 GeV, Γ = 3.14 ± 0.05 GeV (PDG 2.50) |
| Z barrel–barrel (both muons \|η\| < 1.2) | Voigtian, Γ fixed to PDG | 1353 / 23 | **σ = 1.128 ± 0.004 GeV** |
| Z endcap–endcap (both muons \|η\| ≥ 1.2) | Voigtian, Γ fixed to PDG | 187 / 23 | **σ = 1.811 ± 0.007 GeV** |

Fit plots: [J/ψ](results/fit_jpsi.png), [Υ](results/fit_upsilon.png),
[Z](results/fit_z.png), [Z, wide window](results/fit_z_wide_window.png),
[barrel vs endcap](results/z_resolution_barrel_vs_endcap.png). All numbers are in
[results/results.json](results/results.json) and [results/results.csv](results/results.csv).

![Upsilon fit](results/fit_upsilon.png)
![Z fit](results/fit_z.png)
![J/psi fit](results/fit_jpsi.png)
![Barrel vs endcap](results/z_resolution_barrel_vs_endcap.png)

## What the results say
- **All masses come out slightly low.** J/ψ and the three Υ states agree on an
  offset of about −0.1%. That's what a muon momentum scale that's slightly too
  low would do: a scale factor (1 + ε) on every momentum shifts every mass by
  the same factor. This file has no muon momentum calibration applied.
- **The Z is low by more (−0.4%), and its fitted width is too large.** On top
  of the scale offset, the Z peak in pp collisions isn't a symmetric
  Breit–Wigner. Final-state radiation adds a low-mass tail, the falling
  quark–antiquark collision rate tilts the peak towards low mass, and the
  pairs mix two detector resolutions. A single Voigtian can't follow all of
  this, which is why the fitted mass moves with the window and Γ absorbs part
  of the resolution.
- **The endcap resolution is 1.6× worse than the barrel** (1.81 vs 1.13 GeV at
  the Z). Endcap muons are more forward, pass through more material, and
  bend less in the solenoid's field.
- **Large χ²/ndf at full statistics.** At 1 million events these models gave
  χ²/ndf ≈ 1–1.3. With 61 million events the statistical errors are 8× smaller,
  so small shape effects the models leave out become visible. The masses barely
  moved between the two samples, but χ²/ndf shows the models are approximations.

## Limitations
- No efficiency or acceptance corrections: yields are raw counts.
- No systematic uncertainties, except the Z window variation. In particular,
  no momentum-scale correction, which dominates the mass offsets.
- Simple empirical signal and background shapes; no simulation.
- Open data only: one derived NanoAOD file, Run2012B+C DoubleMuParked.

## How to run
```
python -m venv .venv
.venv\Scripts\activate          # Linux/macOS: source .venv/bin/activate
pip install -r requirements.txt
python run_analysis.py --max-events 1000000   # quick test, streams over HTTPS
python run_analysis.py --source local         # full file: downloads 2.2 GB once (checksum-verified)
python run_analysis.py --refit                # redo fits and plots from results/histograms.npz
python -m pytest                              # kinematics sanity checks
```
`--source xrootd` streams via XRootD (needs `pip install xrootd fsspec-xrootd`,
Linux/macOS only). On a local disk the full run takes about 70 s; streaming
over HTTPS is limited by the portal to roughly 1 MB/s.

## Code layout
| File | What it does |
|---|---|
| `src/load.py` | chunked reading (`TTree.iterate`), verified download |
| `src/kinematics.py` | (pt, η, φ, m) → (E, px, py, pz), invariant mass, written out explicitly |
| `src/select.py` | exactly-two opposite-charge muons; barrel/endcap labels |
| `src/fit.py` | signal shapes, binned χ² fits, PDG comparison |
| `src/plot.py` | spectrum and fit plots |
| `run_analysis.py` | runs everything |
| `DERIVATIONS.md` | the physics, as steps to rederive by hand |

## Data and citation
CMS Collaboration (2012 data); Wunsch, Stefan (2019). *DoubleMuParked dataset
from 2012 in NanoAOD format reduced on muons.* CERN Open Data Portal.
[doi:10.7483/OPENDATA.CMS.LVG5.QT81](https://doi.org/10.7483/OPENDATA.CMS.LVG5.QT81)
(record 12341).

Reference masses: Particle Data Group, *Review of Particle Physics*, 2026 edition,
[pdglive.lbl.gov](https://pdglive.lbl.gov) (checked 29 Nov 2026).
