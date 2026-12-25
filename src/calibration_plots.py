"""Figures for the momentum calibration."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from src.calibrate import MIN_ANGULAR_PT
from src.plot import DATA_LABEL

BLUE, ORANGE, INK, MUTED = "#257de0", "#f47230", "#191919", "#666666"


def _finish(fig, axes, path):
    for ax in np.atleast_1d(axes):
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(axis="y", color="#e6e5e0", linewidth=0.8)
        ax.set_axisbelow(True)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def threshold(cells, path):
    """J/psi shift against angle-based pt, showing the trigger-threshold bias."""
    fig, ax = plt.subplots(figsize=(8, 4.8))
    for region, label, color, marker in ((0, r"both muons $|\eta|$ < 0.4", BLUE, "o"),
                                         (4, r"both muons 1.6 < $|\eta|$ < 2.1", ORANGE, "s")):
        x, y, e = np.array([(c[2], 1e3 * c[3], 1e3 * c[4]) for c in cells if c[0] == c[1] == region]).T
        ax.errorbar(x, y, e, fmt=marker, color=color, markersize=6, linewidth=1.5, label=label)
    ax.axvspan(ax.get_xlim()[0], MIN_ANGULAR_PT, color="#f0efea", zorder=0)
    ax.axvline(MIN_ANGULAR_PT, color=MUTED, linewidth=1)
    ax.text(MIN_ANGULAR_PT + 0.3, 0.6, "used for calibration", color=INK, fontsize=9)
    ax.text(MIN_ANGULAR_PT - 0.3, 0.6, "trigger threshold", color=INK, fontsize=9, ha="right")
    ax.axhline(0, color=INK, linewidth=0.8)
    ax.set_xlabel(r"$p_T$ from the opening angle [GeV]")
    ax.set_ylabel(r"J/$\psi$ mass shift from PDG [per mille]")
    ax.set_title("Near the trigger threshold, selection hides the momentum offset", loc="left", fontsize=11)
    ax.legend(frameon=False, loc="lower left")
    ax.margins(x=0.02)
    _finish(fig, ax, path)


def alignment(before, after, path):
    """Z shift against muon phi for each charge, before and after correction."""
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.6), sharey=True)
    for ax, (phi, shifts), title in zip(axes, (before, after), ("Before calibration", "After calibration")):
        for side, label, color, marker in (("plus", r"binned in $\mu^+$ direction", BLUE, "o"),
                                           ("minus", r"binned in $\mu^-$ direction", ORANGE, "s")):
            value, error = shifts[side][1:5, :, 0], shifts[side][1:5, :, 1]  # |eta| < 1.6
            weight = 1 / error**2
            mean = np.nansum(value * weight, axis=0) / np.nansum(weight, axis=0)
            ax.errorbar(phi, 1e3 * mean, 1e3 / np.sqrt(np.nansum(weight, axis=0)), fmt=marker + "-",
                        color=color, markersize=6, linewidth=2, label=label)
        ax.axhline(0, color=INK, linewidth=0.8)
        ax.set_xlabel(r"muon azimuth $\phi$ [rad]")
        ax.set_title(title, loc="left", fontsize=11)
    axes[0].set_ylabel("Z mass shift from PDG [per mille]")
    axes[1].legend(frameon=False, loc="lower center")
    _finish(fig, axes, path)


def closure(summary, path):
    """Mass offsets before and after, for resonances not used to set the scale."""
    names = list(summary)
    fig, ax = plt.subplots(figsize=(8, 4.2))
    y = np.arange(len(names))[::-1]
    per_mille = lambda key: np.array([1e3 * (summary[n][key] / summary[n]["pdg"] - 1) for n in names])
    error = np.array([1e3 * np.hypot(summary[n]["stat"], summary[n]["syst"]) / summary[n]["pdg"] for n in names])
    ax.plot(per_mille("raw"), y + 0.12, "s", color=ORANGE, markersize=8, label="before calibration")
    ax.errorbar(per_mille("calibrated"), y - 0.12, xerr=error, fmt="o", color=BLUE, markersize=8,
                linewidth=2, label="after calibration (stat + syst)")
    ax.axvline(0, color=INK, linewidth=0.8)
    ax.set_yticks(y, [n.replace("Upsilon", r"$\Upsilon$") for n in names])
    ax.set_ylim(-0.6, len(names) - 0.4)
    ax.set_xlabel("measured mass - PDG mass [per mille]")
    ax.set_title(r"Scale set by the J/$\psi$ alone, tested on heavier particles", loc="left", fontsize=11)
    ax.legend(frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=2)
    _finish(fig, ax, path)


def z_fit(fit, summary, path):
    fig, (ax, pull_ax) = plt.subplots(2, 1, figsize=(8, 6.4), sharex=True, height_ratios=[3, 1])
    x, y = fit["centers"], fit["counts"]
    ax.errorbar(x, y, np.sqrt(y), fmt="o", color=INK, markersize=2.5, linewidth=0.8, label="Data")
    ax.plot(x, fit["curve"], color=BLUE, linewidth=2, label=r"Z/$\gamma^*$ + radiation + resolution")
    ax.plot(x, fit["background"], color=ORANGE, linewidth=2, linestyle="--", label="Background")
    ax.set_yscale("log")
    ax.set_ylabel(f"Events / {1000 * (x[1] - x[0]):.0f} MeV")
    ax.set_title("Calibrated Z peak", loc="left", fontsize=11)
    ax.legend(frameon=False, loc="upper right")
    ax.text(0.02, 0.96, f"$m_Z$ = {summary['calibrated']:.3f} $\\pm$ {summary['stat']:.3f} (stat) $\\pm$ "
            f"{summary['syst']:.3f} (syst) GeV\n$\\chi^2$/ndf = {fit['chi2']:.0f} / {fit['ndf']}\n{DATA_LABEL}",
            transform=ax.transAxes, va="top", fontsize=9, color=INK)
    ax.set_ylim(top=y.max() * 6)
    pull_ax.bar(x, (y - fit["curve"]) / np.sqrt(y), width=x[1] - x[0], color=MUTED)
    pull_ax.set_ylim(-5, 5)
    pull_ax.set_ylabel("Pull")
    pull_ax.set_xlabel(r"$m_{\mu\mu}$ [GeV]")
    _finish(fig, (ax, pull_ax), path)
