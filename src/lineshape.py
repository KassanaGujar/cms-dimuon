"""Physics line shapes: natural shape (x) photon radiation (x) detector resolution.

The Crystal Ball and Voigtian in fit.py describe the peaks empirically. Here the
same peaks are built from their causes, so the fitted mass is the particle's
mass rather than the position of a peak that radiation has already shifted.

Everything is done in x = ln(m). A photon that takes a fraction of the pair's
energy multiplies m by a factor, and the momentum resolution is a roughly
constant *relative* error, so both are plain convolutions in x, computed by FFT.
"""

import numpy as np

ALPHA_QED = 1 / 137.035999
MUON_MASS = 0.1056583755
Z_WIDTH = 2.4955
SIN2_THETA_W = 0.2315


def fsr_beta(mass):
    """Strength of final-state radiation: (2 alpha/pi) (ln(m^2/m_mu^2) - 1)."""
    return 2 * ALPHA_QED / np.pi * (np.log(mass**2 / MUON_MASS**2) - 1)


def fsr_cdf(u, beta):
    """P(1 - m'^2/m^2 < u): O(alpha) radiator with soft photons exponentiated.

    Density: (1 + 3 beta/4) beta u^(beta-1) - beta (1 - u/2), for 0 < u < 1.
    It integrates to exactly 1. The integrable spike at u = 0 is why the
    convolution uses differences of this CDF and never evaluates the density.
    """
    u = np.clip(u, 0.0, 1.0)
    return (1 + 0.75 * beta) * u**beta - beta * (u - u**2 / 4)


def drell_yan(mass, z_mass, width=Z_WIDTH, lumi_power=1.3):
    """qq -> Z/gamma* -> mu mu rate dN/dm (arbitrary units), up-quark couplings.

    Includes the photon term, Z-photon interference and an s-dependent width.
    The falling quark-antiquark luminosity is dL/dtau ~ tau^-lumi_power; the
    power is approximate, so it is varied as a systematic.
    """
    s = mass**2
    kappa = 1 / (4 * SIN2_THETA_W * (1 - SIN2_THETA_W))
    v_mu, a_mu = -0.5 + 2 * SIN2_THETA_W, -0.5
    v_q, a_q, q = 0.5 - 4 / 3 * SIN2_THETA_W, 0.5, 2 / 3
    chi = kappa * s / (s - z_mass**2 + 1j * s * width / z_mass)
    rate = (q**2 - 2 * q * v_q * v_mu * chi.real
            + (v_q**2 + a_q**2) * (v_mu**2 + a_mu**2) * np.abs(chi) ** 2) / s
    return 2 * mass * rate * s ** (-lumi_power)


class PeakShape:
    """Radiation-smeared line shape at a reference mass, on a grid in ln(m).

    A trial mass is applied by sliding the shape along x, so a fit only redoes
    the (cheap) resolution step.
    """

    def __init__(self, reference_mass, natural=None, half_range=0.7, n_grid=8192, radiation=True):
        self.reference = reference_mass
        self.x = np.linspace(-half_range, half_range, n_grid, endpoint=False)
        self.dx = self.x[1] - self.x[0]
        if natural is None:  # J/psi, Upsilon: natural width negligible
            density = np.zeros(n_grid)
            density[n_grid // 2] = 1 / self.dx  # x = 0
        else:
            m = reference_mass * np.exp(self.x)
            density = natural(m) * m  # dN/dx = m dN/dm
            density = density * (np.abs(self.x) < 0.45)  # keep edges from wrapping round
            density = density / (density.sum() * self.dx)
        transform = np.fft.rfft(density)
        if radiation:
            loss = np.arange(n_grid) * self.dx  # y = -ln(m'/m) >= 0
            u = lambda y: 1 - np.exp(-2 * np.clip(y, 0, None))
            beta = fsr_beta(reference_mass)
            kernel = fsr_cdf(u(loss + self.dx / 2), beta) - fsr_cdf(u(loss - self.dx / 2), beta)
            kernel[n_grid // 2:] = 0
            transform = transform * np.conj(np.fft.rfft(kernel))  # conj: shift to lower x
        self.transform = transform
        self.freq = 2 * np.pi * np.fft.rfftfreq(n_grid, self.dx)

    def pdf(self, mass, center, components):
        """dN/dm at `mass`; components = [(fraction, relative sigma), ...]."""
        smear = sum(f * np.exp(-0.5 * (self.freq * s) ** 2) for f, s in components)
        density = np.fft.irfft(self.transform * smear, len(self.x))
        x = np.log(np.asarray(mass) / center)
        return np.interp(x, self.x, density) / mass


def z_shape(lumi_power=1.3, z_mass=91.1879, width=Z_WIDTH, **grid):
    return PeakShape(z_mass, lambda m: drell_yan(m, z_mass, width, lumi_power), **grid)
