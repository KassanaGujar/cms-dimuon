"""Fit models and binned chi-square fits for the dimuon peaks.

Every model returns the *expected number of events in a bin*:
    expected(x) = bin_width * [ N_signal * signal_pdf(x) + background_density(x) ]
where signal_pdf integrates to 1 (so N_signal is a number of events) and
background_density is in events per GeV. Evaluating at the bin centre is a
good approximation because every bin is much narrower than the peaks.

The fit minimises
    chi^2 = sum over bins of ((observed - expected) / sigma)^2,
with sigma = sqrt(observed), the Poisson uncertainty on a bin count.
scipy.optimize.curve_fit does the minimisation and returns the covariance
matrix, whose diagonal gives the parameter uncertainties.
"""

from dataclasses import dataclass, field

import numpy as np
from scipy.optimize import curve_fit
from scipy.special import erf, voigt_profile

# Reference masses and widths in GeV, from the Particle Data Group,
# Review of Particle Physics, 2026 edition (pdglive.lbl.gov, checked 2026-11-29).
PDG = {
    "eta":         {"label": r"$\eta$",            "mass": 0.547862, "error": 0.000017},
    "rho/omega":   {"label": r"$\rho,\omega$",     "mass": 0.78266,  "error": 0.00013},
    "phi":         {"label": r"$\phi$",            "mass": 1.019460, "error": 0.000016},
    "J/psi":       {"label": r"J/$\psi$",          "mass": 3.096900, "error": 0.000006},
    "psi(2S)":     {"label": r"$\psi$(2S)",        "mass": 3.686097, "error": 0.000010},
    "Upsilon(1S)": {"label": r"$\Upsilon$(1S)",    "mass": 9.46040,  "error": 0.00010},
    "Upsilon(2S)": {"label": r"$\Upsilon$(2S)",    "mass": 10.02340, "error": 0.00050},
    "Upsilon(3S)": {"label": r"$\Upsilon$(3S)",    "mass": 10.35510, "error": 0.00050},
    "Z":           {"label": "Z",                  "mass": 91.1879,  "error": 0.0020},
}
PDG_Z_WIDTH = 2.4955  # GeV, +- 0.0023


# ----------------------------------------------------------------------------
# Signal shapes (each one is a probability density that integrates to 1)
# ----------------------------------------------------------------------------

def gaussian(x, mean, sigma):
    """Normal distribution: the shape of a peak smeared by detector resolution
    when the particle's natural width is negligible (J/psi, Upsilon)."""
    return np.exp(-0.5 * ((x - mean) / sigma) ** 2) / (sigma * np.sqrt(2 * np.pi))


def voigtian(x, mass, sigma, width):
    """Breit-Wigner (natural line shape, full width `width`) convolved with a
    Gaussian (detector resolution `sigma`).

    The convolution integral has no elementary closed form; scipy's
    voigt_profile evaluates it numerically (via the Faddeeva function). Its
    Lorentzian parameter is the half width at half maximum, i.e. width / 2.
    """
    return voigt_profile(x - mass, sigma, width / 2)


def crystal_ball(x, mean, sigma, alpha, n):
    """Gaussian core with a power-law tail on the low-mass side.

    The tail models muons that radiated a photon (final-state radiation) or
    were mismeasured, which pushes the reconstructed mass below the peak.
    alpha : where the tail starts, in units of sigma below the mean
    n     : how slowly the tail falls (power-law exponent)
    The normalisation makes the function integrate to 1.
    """
    t = (x - mean) / sigma
    a = abs(alpha)
    tail_A = (n / a) ** n * np.exp(-0.5 * a**2)
    tail_B = n / a - a
    norm_tail = n / a / (n - 1) * np.exp(-0.5 * a**2)
    norm_core = np.sqrt(np.pi / 2) * (1 + erf(a / np.sqrt(2)))
    norm = 1.0 / (sigma * (norm_tail + norm_core))

    core = np.exp(-0.5 * t**2)
    # Clamp the base so the unused branch of np.where never takes a bad power.
    tail = tail_A * np.maximum(tail_B - t, 1e-12) ** (-n)
    return norm * np.where(t > -a, core, tail)


# ----------------------------------------------------------------------------
# Generic binned fit
# ----------------------------------------------------------------------------

@dataclass
class FitResult:
    """Everything needed to report and draw one fit."""
    name: str
    param_names: list
    values: np.ndarray
    errors: np.ndarray
    chi2: float
    ndf: int
    centers: np.ndarray       # bin centres inside the fit window
    counts: np.ndarray        # observed counts in those bins
    bin_width: float
    model: callable           # expected counts per bin, model(x, *values)
    components: dict = field(default_factory=dict)  # name -> f(x), for plots

    def param(self, name):
        i = self.param_names.index(name)
        return self.values[i], self.errors[i]

    def as_dict(self):
        return {
            "name": self.name,
            "parameters": {
                n: {"value": float(v), "error": float(e)}
                for n, v, e in zip(self.param_names, self.values, self.errors)
            },
            "chi2": float(self.chi2),
            "ndf": int(self.ndf),
            "chi2_per_ndf": float(self.chi2 / self.ndf),
        }


def fit_window(counts, edges, low, high):
    """Cut a histogram down to the bins whose centres lie in [low, high]."""
    centers = 0.5 * (edges[:-1] + edges[1:])
    inside = (centers >= low) & (centers <= high)
    widths = np.diff(edges)[inside]
    if not np.allclose(widths, widths[0]):
        raise ValueError("Fit windows must use equal-width bins")
    return centers[inside], counts[inside].astype(float), widths[0]


def binned_chi2_fit(name, centers, counts, bin_width, model, p0, bounds, names):
    """Least-squares (chi-square) fit of `model` to histogram counts."""
    # Poisson uncertainty sqrt(N); use 1 for empty bins so they still count.
    sigma = np.sqrt(np.maximum(counts, 1.0))
    values, covariance = curve_fit(
        model, centers, counts, p0=p0, sigma=sigma,
        absolute_sigma=True, bounds=bounds, maxfev=50_000,
    )
    errors = np.sqrt(np.diag(covariance))
    residuals = (counts - model(centers, *values)) / sigma
    chi2 = float(np.sum(residuals**2))
    ndf = len(counts) - len(values)
    return FitResult(name, list(names), values, errors, chi2, ndf,
                     centers, counts, bin_width, model)


# ----------------------------------------------------------------------------
# The three physics fits
# ----------------------------------------------------------------------------

def fit_z(counts, edges, low=84.0, high=98.0, fix_width=False, name="Z"):
    """Z boson: Voigtian signal + falling exponential background.

    The Z is a short-lived particle with a natural width (~2.5 GeV) comparable
    to the detector resolution (~1-2 GeV), so both shapes matter: Breit-Wigner
    for the physics, Gaussian for the detector.

    The default window (84-98 GeV) stays close to the peak on purpose. Below
    it the data have a final-state-radiation tail (a muon radiated a photon,
    so the pair mass came out low) that a symmetric Voigtian can't describe;
    including it pulls the fitted mass down and inflates the width.
    run_analysis.py also fits the wide 70-110 GeV window to show this.

    fix_width=True fixes Gamma to the PDG value, so the fitted sigma measures
    only the detector resolution (used for the barrel vs endcap comparison).
    """
    x, y, w = fit_window(counts, edges, low, high)
    x0 = 90.0  # reference point for the exponential, keeps parameters uncorrelated

    def background(x, b0, slope):
        return b0 * np.exp(-slope * (x - x0))

    if fix_width:
        def model(x, n_sig, mass, sigma, b0, slope):
            return w * (n_sig * voigtian(x, mass, sigma, PDG_Z_WIDTH) + background(x, b0, slope))
        names = ["n_signal", "mass", "sigma", "bkg_norm", "bkg_slope"]
        p0 = [y.sum() * 0.95, 91.0, 1.5, y.min() / w, 0.05]
        bounds = ([0, 85, 0.1, 0, -1], [np.inf, 97, 10, np.inf, 1])
    else:
        def model(x, n_sig, mass, sigma, width, b0, slope):
            return w * (n_sig * voigtian(x, mass, sigma, width) + background(x, b0, slope))
        names = ["n_signal", "mass", "sigma", "width", "bkg_norm", "bkg_slope"]
        p0 = [y.sum() * 0.95, 91.0, 1.5, 2.5, y.min() / w, 0.05]
        bounds = ([0, 85, 0.1, 0.1, 0, -1], [np.inf, 97, 10, 10, np.inf, 1])

    result = binned_chi2_fit(name, x, y, w, model, p0, bounds, names)
    p = dict(zip(names, result.values))
    width = p.get("width", PDG_Z_WIDTH)
    result.components = {
        "signal": lambda x: w * p["n_signal"] * voigtian(x, p["mass"], p["sigma"], width),
        "background": lambda x: w * background(x, p["bkg_norm"], p["bkg_slope"]),
    }
    return result


def fit_jpsi(counts, edges, low=2.8, high=3.4):
    """J/psi: (Crystal Ball + wide Gaussian) signal + quadratic background.

    The J/psi natural width (93 keV) is far below the detector resolution
    (~20-50 MeV), so the peak shape is pure detector response:
      * a Crystal Ball (Gaussian core + low-mass radiative tail) for the
        well-measured pairs, mostly muons in the central barrel;
      * a second, wider Gaussian at the same mass for the worse-measured
        pairs, mostly muons in the endcaps.
    A single Crystal Ball cannot describe both at once (try it: the pulls show
    a narrow core poking out above broad wings).

    `sigma` reported for the J/psi is that of the core; `sigma_wide` and
    `frac_core` describe the second component.
    """
    x, y, w = fit_window(counts, edges, low, high)
    x0 = 3.1

    def background(x, c0, c1, c2):
        t = x - x0
        return c0 + c1 * t + c2 * t**2

    def signal_pdf(x, mean, sigma, sigma_wide, frac_core, alpha, n):
        return (frac_core * crystal_ball(x, mean, sigma, alpha, n)
                + (1 - frac_core) * gaussian(x, mean, sigma_wide))

    def model(x, n_sig, mean, sigma, sigma_wide, frac_core, alpha, n, c0, c1, c2):
        return w * (n_sig * signal_pdf(x, mean, sigma, sigma_wide, frac_core, alpha, n)
                    + background(x, c0, c1, c2))

    names = ["n_signal", "mass", "sigma", "sigma_wide", "frac_core", "alpha", "n",
             "bkg_c0", "bkg_c1", "bkg_c2"]
    edge_level = 0.5 * (y[:5].mean() + y[-5:].mean()) / w
    p0 = [(y.sum() - edge_level * w * len(y)), 3.097, 0.025, 0.05, 0.6, 1.5, 3.0,
          edge_level, 0.0, 0.0]
    bounds = ([0, 3.0, 0.005, 0.01, 0.05, 0.3, 1.05, -np.inf, -np.inf, -np.inf],
              [np.inf, 3.2, 0.1, 0.3, 0.98, 10.0, 100.0, np.inf, np.inf, np.inf])

    result = binned_chi2_fit("J/psi", x, y, w, model, p0, bounds, names)
    p = dict(zip(names, result.values))
    result.components = {
        "signal": lambda x: w * p["n_signal"] * signal_pdf(
            x, p["mass"], p["sigma"], p["sigma_wide"], p["frac_core"], p["alpha"], p["n"]),
        "background": lambda x: w * background(x, p["bkg_c0"], p["bkg_c1"], p["bkg_c2"]),
    }
    return result


def fit_upsilon(counts, edges, low=8.5, high=11.5):
    """Upsilon(1S, 2S, 3S): three double-Gaussian peaks + cubic background.

    The three masses float independently. Their shapes are tied together:
      * Resolution scales with mass: the relative momentum resolution is about
        the same for all three states, so sigma_i = sigma_1S * m_i / m_1S.
      * Each peak is the sum of a narrow Gaussian (fraction `frac_core`, mostly
        barrel muons) and a wider one (`wide_ratio` times wider, mostly endcap
        muons), the same two-population idea as the J/psi fit. With the full
        dataset a single Gaussian per peak leaves a clear pattern in the pulls.
    `frac_core` and `wide_ratio` are shared by all three states, so the small
    3S peak gets no shape freedom of its own.
    """
    x, y, w = fit_window(counts, edges, low, high)
    x0 = 10.0

    def background(x, c0, c1, c2, c3):
        t = x - x0
        return c0 + c1 * t + c2 * t**2 + c3 * t**3

    def peak_pdf(x, mass, sigma, wide_ratio, frac_core):
        return (frac_core * gaussian(x, mass, sigma)
                + (1 - frac_core) * gaussian(x, mass, wide_ratio * sigma))

    def model(x, n1, n2, n3, m1, m2, m3, sigma1, wide_ratio, frac_core, c0, c1, c2, c3):
        signal = sum(
            n * peak_pdf(x, m, sigma1 * m / m1, wide_ratio, frac_core)
            for n, m in ((n1, m1), (n2, m2), (n3, m3))
        )
        return w * (signal + background(x, c0, c1, c2, c3))

    names = ["n_1S", "n_2S", "n_3S", "mass_1S", "mass_2S", "mass_3S",
             "sigma_1S", "wide_ratio", "frac_core",
             "bkg_c0", "bkg_c1", "bkg_c2", "bkg_c3"]
    edge_level = 0.5 * (y[:5].mean() + y[-5:].mean()) / w
    n_total = max(y.sum() - edge_level * w * len(y), 10.0)
    p0 = [0.6 * n_total, 0.25 * n_total, 0.15 * n_total,
          9.46, 10.02, 10.36, 0.07, 2.0, 0.6, edge_level, 0.0, 0.0, 0.0]
    bounds = ([0, 0, 0, 9.3, 9.9, 10.25, 0.02, 1.0, 0.05, -np.inf, -np.inf, -np.inf, -np.inf],
              [np.inf, np.inf, np.inf, 9.6, 10.15, 10.5, 0.3, 5.0, 0.98,
               np.inf, np.inf, np.inf, np.inf])

    result = binned_chi2_fit("Upsilon", x, y, w, model, p0, bounds, names)
    p = dict(zip(names, result.values))

    def peak(n, m):
        sigma = p["sigma_1S"] * p[m] / p["mass_1S"]
        return lambda x: w * p[n] * peak_pdf(x, p[m], sigma, p["wide_ratio"], p["frac_core"])

    result.components = {
        "1S": peak("n_1S", "mass_1S"),
        "2S": peak("n_2S", "mass_2S"),
        "3S": peak("n_3S", "mass_3S"),
        "background": lambda x: w * background(x, p["bkg_c0"], p["bkg_c1"],
                                               p["bkg_c2"], p["bkg_c3"]),
    }
    return result


# ----------------------------------------------------------------------------
# Comparison with the PDG
# ----------------------------------------------------------------------------

def compare_to_pdg(particle, fitted_mass, fitted_error):
    """How far a fitted mass is from the PDG value, in GeV, % and sigmas.

    The "pull" divides the difference by the combined statistical uncertainty.
    It ignores systematic uncertainties (e.g. the muon momentum scale), so a
    pull well above a few sigma here usually means a detector-calibration
    effect, not new physics.
    """
    pdg_mass = PDG[particle]["mass"]
    pdg_error = PDG[particle]["error"]
    difference = fitted_mass - pdg_mass
    combined_error = np.hypot(fitted_error, pdg_error)
    return {
        "particle": particle,
        "fitted_mass": float(fitted_mass),
        "fitted_error": float(fitted_error),
        "pdg_mass": pdg_mass,
        "pdg_error": pdg_error,
        "difference": float(difference),
        "relative_difference_percent": float(100 * difference / pdg_mass),
        "pull_sigma": float(difference / combined_error),
    }
