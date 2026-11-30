"""Plots: the full dimuon spectrum and one figure per fit."""

import matplotlib

matplotlib.use("Agg")  # write files only, no window
import matplotlib.pyplot as plt
import numpy as np

from src.fit import PDG

DATA_LABEL = "CMS Open Data 2012, $\\sqrt{s}$ = 8 TeV"


def plot_full_spectrum(counts, edges, path, n_events):
    """Log-log dimuon mass spectrum with each known resonance labelled."""
    fig, ax = plt.subplots(figsize=(10, 6))
    # Divide by bin width: log-spaced bins get wider with mass, so raw counts
    # would make the high-mass side look artificially high.
    density = counts / np.diff(edges)
    ax.stairs(density, edges, color="black", linewidth=0.8)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(edges[0], edges[-1])
    ax.set_ylim(top=density.max() * 8)  # headroom for the peak labels
    ax.set_xlabel(r"Dimuon invariant mass $m_{\mu\mu}$ [GeV]")
    ax.set_ylabel("Events / GeV")
    ax.set_title(f"Opposite-sign dimuon mass spectrum ({n_events:,} events read)", fontsize=11)
    ax.text(0.99, 0.98, DATA_LABEL, transform=ax.transAxes, ha="right", va="top")

    centers = np.sqrt(edges[:-1] * edges[1:])  # geometric centre of a log bin
    for key in ("eta", "rho/omega", "phi", "J/psi", "psi(2S)", "Upsilon(1S)", "Z"):
        mass = PDG[key]["mass"]
        label = PDG[key]["label"]
        if key == "Upsilon(1S)":
            label = r"$\Upsilon$(1S,2S,3S)"
        # Place the label just above the tallest bin near the nominal mass.
        near = np.abs(np.log(centers / mass)) < 0.03
        height = density[near].max() if np.any(near & (density > 0)) else 1.0
        ax.annotate(label, xy=(mass, height * 1.3), ha="center", va="bottom", fontsize=10)

    ax.grid(True, which="major", alpha=0.3)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def plot_fit(result, path, title, xlabel=r"$m_{\mu\mu}$ [GeV]", summary_lines=()):
    """Data with the fitted model on top, plus a pull panel underneath.

    pull = (data - fit) / sqrt(data). If the model describes the data, pulls
    scatter around 0 with a spread of about 1 and show no pattern.
    """
    fig, (ax, ax_pull) = plt.subplots(
        2, 1, figsize=(8, 6.5), sharex=True, gridspec_kw={"height_ratios": [3, 1]}
    )
    x, y = result.centers, result.counts
    y_err = np.sqrt(np.maximum(y, 1.0))
    fine_x = np.linspace(x[0], x[-1], 1000)

    ax.errorbar(x, y, yerr=y_err, fmt="o", color="black", markersize=2.5,
                elinewidth=0.8, label="Data")
    ax.plot(fine_x, result.model(fine_x, *result.values), color="tab:red",
            linewidth=1.8, label="Total fit")
    styles = {"background": dict(color="tab:blue", linestyle="--")}
    for name, component in result.components.items():
        style = styles.get(name, dict(linestyle=":"))
        ax.plot(fine_x, component(fine_x), linewidth=1.3, label=name.capitalize()
                if name in ("signal", "background") else f"$\\Upsilon$({name})", **style)

    ax.set_ylabel(f"Events / {result.bin_width * 1000:.0f} MeV")
    ax.set_title(title)
    ax.set_ylim(bottom=0)
    text = "\n".join([*summary_lines, f"$\\chi^2$/ndf = {result.chi2:.1f} / {result.ndf}"])
    ax.text(0.02, 0.97, text, transform=ax.transAxes, va="top", fontsize=9,
            bbox=dict(facecolor="white", edgecolor="0.8"))
    ax.text(0.98, 0.97, DATA_LABEL, transform=ax.transAxes, ha="right", va="top", fontsize=8)
    ax.legend(loc="center right", fontsize=9)

    pulls = (y - result.model(x, *result.values)) / y_err
    ax_pull.axhline(0, color="tab:red", linewidth=1)
    ax_pull.bar(x, pulls, width=result.bin_width, color="0.5")
    ax_pull.set_ylim(-5, 5)
    ax_pull.set_ylabel("Pull")
    ax_pull.set_xlabel(xlabel)

    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def plot_resolution_comparison(results, path):
    """Overlay the Z peak for different detector regions, each normalised to
    unit area, so a narrower peak (better resolution) stands out directly."""
    fig, ax = plt.subplots(figsize=(8, 5.5))
    colors = {"barrel-barrel": "tab:blue", "endcap-endcap": "tab:orange"}
    for region, result in results.items():
        area = result.counts.sum() * result.bin_width
        sigma, sigma_err = result.param("sigma")
        color = colors.get(region, "tab:gray")
        ax.errorbar(result.centers, result.counts / area,
                    yerr=np.sqrt(np.maximum(result.counts, 1)) / area,
                    fmt="o", markersize=2.5, color=color, elinewidth=0.6,
                    label=f"{region}: $\\sigma$ = {sigma:.2f} $\\pm$ {sigma_err:.2f} GeV")
        fine_x = np.linspace(result.centers[0], result.centers[-1], 800)
        ax.plot(fine_x, result.model(fine_x, *result.values) / area, color=color)
    ax.set_xlabel(r"$m_{\mu\mu}$ [GeV]")
    ax.set_ylabel("Normalised to unit area [1/GeV]")
    ax.set_title(r"Z peak: barrel vs endcap muons ($\Gamma_Z$ fixed to PDG)")
    ax.text(0.98, 0.97, DATA_LABEL, transform=ax.transAxes, ha="right", va="top", fontsize=8)
    ax.legend(loc="upper left", fontsize=9)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)
