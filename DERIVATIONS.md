# Derivations to redo by hand

Each section lists the steps in order and the result you should end up with,
but leaves the algebra out. Lines marked **▢ Fill in** are where the work goes.
**✓ Check** gives something to test your result against, or the line of code
that uses it.

---

## 1. Natural units

1. Write down the dimensions of ħ and c in SI units.
   **▢ Fill in:** [ħ] = ___ , [c] = ___
2. Set ħ = c = 1. Show that this leaves only **one** independent unit, and
   pick it to be the energy (GeV).
   **▢ Fill in:** what are the units of mass, momentum, length and time in
   this system?
3. Turn E² = (pc)² + (mc²)² into its natural-units form.
   **✓ Check:** you should get E² = p² + m², which is the formula in
   `to_cartesian()` in `src/kinematics.py`.
4. Put a number on it: show that 1 GeV⁻¹ of length ≈ 0.197 fm and 1 GeV⁻¹ of
   time ≈ 6.6 × 10⁻²⁵ s.
   **▢ Fill in:** use ħc ≈ 197.3 MeV·fm and ħ ≈ 6.58 × 10⁻²² MeV·s.

Why it matters here: every number in the code (pt, masses, widths) is in
GeV, and "the width Γ is 2.5 GeV" only means a lifetime once you put ħ back
in (Section 5).

---

## 2. The four-momentum and why invariant mass is frame-independent

1. Define the four-momentum p^μ = (E, px, py, pz) and the Minkowski "dot
   product" p·q = E_p E_q − **p**·**q**.
2. Write down a Lorentz boost along z with velocity β (γ = 1/√(1−β²)) acting
   on (E, pz).
   **▢ Fill in:** E′ = ___ , pz′ = ___ (px and py don't change).
3. Show that p·p = E² − |**p**|² is the same before and after the boost.
   **▢ Fill in:** expand E′² − pz′² and use γ²(1 − β²) = 1.
4. Argue that it's also unchanged by rotations (the |**p**|² part is the
   squared length of a 3-vector).
5. Evaluate p·p in the particle's rest frame to show p·p = m².
6. **Two particles.** Four-momentum is conserved in a decay X → μ⁺μ⁻:
   p_X = p₁ + p₂. Square both sides.
   **▢ Fill in:** show m_X² = (E₁ + E₂)² − |**p**₁ + **p**₂|².
7. Expand it.
   **▢ Fill in:** show m² = m₁² + m₂² + 2(E₁E₂ − **p**₁·**p**₂).
8. Limit check: for muons much faster than their mass (E ≫ m), show
   m² ≈ 2 E₁ E₂ (1 − cos θ₁₂), where θ₁₂ is the opening angle.

**✓ Check:** `invariant_mass()` in `src/kinematics.py` computes step 6
literally, and `tests/test_kinematics.py` checks two of its consequences: a
back-to-back pair has m = E₁ + E₂, and a boost along z leaves m unchanged.

**The point:** the muons fly off with whatever momentum the parent had in the
lab, which is different every event. Their invariant mass doesn't care: it
always equals the parent's rest mass. So histogramming m over millions of
events piles up every X → μμ decay at the same value: a peak.

---

## 3. From (pt, η, φ, m) to (E, px, py, pz)

CMS coordinates: z along the beam, the x–y plane is transverse to it.
θ = polar angle from the z axis, φ = azimuthal angle in the x–y plane.

1. Write **p** in spherical coordinates (|**p**|, θ, φ).
   **▢ Fill in:** px, py, pz in terms of |**p**|, θ, φ.
2. Define the transverse momentum pt = |**p**| sin θ. Rewrite px and py in
   terms of pt and φ.
3. **Pseudorapidity.** Definition: η = −ln tan(θ/2).
   - **▢ Fill in:** η at θ = 90°, θ → 0 and θ = 180°.
   - **▢ Fill in:** invert it to get θ(η).
4. Prove the two identities the code uses:
   **▢ Fill in:** show sinh η = cot θ and cosh η = 1/sin θ.
   (Hint: write tan(θ/2) = t and use sin θ = 2t/(1+t²), cos θ = (1−t²)/(1+t²).)
5. Use them to get
   **▢ Fill in:** pz = pt sinh η and |**p**| = pt cosh η.
6. E = √(|**p**|² + m²).

**✓ Check:** these are the five lines in `to_cartesian()`.

**Why η and not θ?** Two reasons worth writing down:
- For a massless particle η equals the *rapidity*
  y = ½ ln((E + pz)/(E − pz)). **▢ Fill in:** prove this, using E = |**p**|.
- Rapidity differences are unchanged by boosts along z: a boost just adds a
  constant to every y. **▢ Fill in:** show this using Section 2's boost.
  At the LHC the colliding quarks/gluons carry unknown fractions of the
  proton momenta, so each collision is boosted along z by an unknown amount.
  Shapes in η stay put, which makes η the natural angular variable.
  (`test_mass_does_not_depend_on_boost_along_beam` uses this.)

**Detector geometry:** |η| < 1.2 is the barrel muon system, 1.2 < |η| < 2.4
the endcaps. **▢ Fill in:** what values of θ do these correspond to?

---

## 4. Why a resonance is a peak, and what its width means

1. An unstable state with mean lifetime τ: its survival probability falls as
   e^(−t/τ), so its amplitude goes as ψ(t) ∝ e^(−iMt) e^(−t/2τ) for t ≥ 0
   (note the factor ½: probability = |ψ|²).
2. Define Γ = 1/τ (natural units). Fourier-transform ψ(t) from time to
   energy.
   **▢ Fill in:** show the amplitude is ∝ 1 / (E − M + iΓ/2).
3. Take |amplitude|².
   **▢ Fill in:** show the probability ∝ 1 / ((E − M)² + Γ²/4).
   This is the (non-relativistic) **Breit–Wigner**, or Cauchy/Lorentzian,
   distribution.
4. **▢ Fill in:** show its full width at half maximum is exactly Γ.
5. Normalise it to integrate to 1.
   **▢ Fill in:** the normalisation constant is ___ (expect Γ/2π).
6. **Lifetime ↔ width:** restore ħ: τ = ħ/Γ.
   **▢ Fill in:** compute τ for
   - the Z (Γ = 2.4955 GeV): expect ~2.6 × 10⁻²⁵ s
   - the J/ψ (Γ = 92.6 keV): expect ~7 × 10⁻²¹ s
   - the Υ(1S) (Γ = 54 keV)
   Compare the Z with the time light takes to cross a proton (~10⁻²⁴ s).
7. *Optional extension:* the relativistic Breit–Wigner,
   ∝ 1 / ((s − M²)² + M²Γ²) with s = m². Show it reduces to step 3 near the
   peak (s − M² ≈ 2M(m − M)).

**The point:** a peak's centre measures the mass; its intrinsic width
measures the lifetime. The Z decays so fast (it has many decay channels,
including to quarks and neutrinos) that its peak is GeVs wide. The J/ψ and
Υ are long-lived by comparison (their strong decays are suppressed), so
their intrinsic widths are tens of keV, invisible next to the detector
resolution.

---

## 5. Detector smearing and the Voigtian

1. The detector measures each muon's momentum with some error, so the
   measured mass is m_meas = m_true + δ, with δ roughly Gaussian of width σ.
2. The probability of measuring m is the sum over every true mass m′ that
   could have produced it:
   **▢ Fill in:** write P(m) as an integral of BW(m′) × Gauss(m − m′).
   That integral is a **convolution**, BW ⊗ Gauss, and its result is the
   **Voigt profile** (Voigtian).
3. Limits, to build intuition:
   **▢ Fill in:** what does the Voigtian become when σ ≪ Γ? When Γ ≪ σ?
4. Which limit applies where?
   - Z: Γ ≈ 2.5 GeV, σ ≈ 1–2 GeV → neither; you need the full Voigtian.
   - J/ψ, Υ: Γ ~ 0.1 MeV, σ ~ 20–100 MeV → Γ ≪ σ, the peak is just the
     detector resolution: a Gaussian (plus tails, below).
5. **Resolution scales with mass.** Muon momentum resolution is roughly a
   fixed *fraction* of p (σ_p/p ~ 1–2% in this momentum range). Using
   Section 2, step 8:
   **▢ Fill in:** show σ_m/m ≈ ½ √((σ_p1/p1)² + (σ_p2/p2)²), so σ_m ∝ m
   for fixed relative momentum resolution.
   This is why the Υ fit ties σ_2S and σ_3S to σ_1S × m/m_1S.
6. There's no closed form for the Voigtian; `scipy.special.voigt_profile`
   evaluates it numerically. Note it takes the Lorentzian **half** width
   Γ/2, which is why `voigtian()` passes `width / 2`.

**Tails (why a Crystal Ball):** if a muon radiates a photon (final-state
radiation, FSR) the photon's energy goes missing and m comes out *low*. So
real peaks have an extra tail on the low side. The Crystal Ball function is
a Gaussian whose left side switches, at (mean − α σ), to a power law
∝ (B − t)^(−n). **▢ Fill in:** fix A and B by requiring the function and its
first derivative to be continuous at t = −α. (Check against `crystal_ball()`
in `src/fit.py`.)

---

## 6. Fitting and what each parameter means

**Chi-square.** For bins i with observed count Nᵢ and model prediction μᵢ(θ):
χ²(θ) = Σᵢ (Nᵢ − μᵢ(θ))² / σᵢ², with σᵢ = √Nᵢ (Poisson).
1. **▢ Fill in:** why is √N the uncertainty on a bin count? (Poisson
   variance = mean.)
2. **▢ Fill in:** why does minimising χ² give the maximum-likelihood
   parameters when each Nᵢ is Gaussian-distributed?
3. Near the minimum χ² is a parabola in each parameter. A 1σ uncertainty is
   where χ² rises by 1 from its minimum; the covariance matrix is 2 × the
   inverse of the matrix of second derivatives (the Hessian).
4. **Goodness of fit:** ndf = (number of bins) − (number of fitted
   parameters). If the model is right, χ²/ndf ≈ 1 with spread ≈ √(2/ndf).
   **▢ Fill in:** for ndf = 100, what range of χ²/ndf is "fine"?

**Model = expected events per bin** = bin width × [N_signal × pdf(m) + background(m)].

| Fit | Parameter | Meaning |
|---|---|---|
| all | `n_signal` (or `n_1S` …) | number of signal events (the pdf integrates to 1) |
| all | `mass` | peak position: the resonance mass (plus any detector scale offset) |
| Z | `width` (Γ) | the Breit–Wigner FWHM: the natural width, 1/lifetime |
| Z, J/ψ, Υ | `sigma` | Gaussian detector resolution |
| J/ψ | `alpha`, `n` | where the Crystal Ball radiative tail starts (in σ) and how slowly it falls |
| J/ψ | `sigma_wide`, `frac_core` | width and share of the second, wider component (worse-measured, mostly endcap, muons) |
| Υ | `wide_ratio`, `frac_core` | each Υ peak is a narrow + a wider Gaussian: width ratio and narrow share, shared by all three states |
| Z | `bkg_norm`, `bkg_slope` | exponential background b₀ e^(−k(m − 90)): mostly Drell–Yan γ* → μμ, falling with mass |
| J/ψ, Υ | `bkg_c0`, `bkg_c1`, (`bkg_c2`) | polynomial background: random μ⁺μ⁻ pairs (e.g. from b-hadron decays) and Drell–Yan |

**Why measure relative to a reference point** (e.g. `x - 90` in the
exponential)? **▢ Fill in:** what happens to the correlation between b₀ and
k if you write b₀ e^(−k m) instead, and why does that make the fit harder?

---

## 7. Interpreting the comparison with the PDG

The pull = (m_fit − m_PDG) / √(σ_fit² + σ_PDG²) only includes **statistical**
uncertainties. With millions of events the statistical errors get tiny, so
even small systematic effects show up as many-σ pulls. To think through:

1. **Momentum scale.** If every muon momentum is mismeasured by a factor
   (1 + ε), **▢ Fill in:** show the pair mass shifts by the same factor
   (1 + ε). So a pure scale error shifts every peak by the same *percentage*.
   Compare the % offsets in the results table across J/ψ, Υ and Z: are they
   the same? (This NanoAOD file has no muon momentum calibration applied.)
2. **FSR** drags the Z peak low and makes it lopsided, so a symmetric
   Voigtian fit settles below the true peak, and more so the wider the
   window. That's why the Z fit uses a window close to the peak and the
   README quotes how much the mass moves when the window changes.
3. **The Z lineshape is not a pure Breit–Wigner** in pp collisions: the rate
   of quark–antiquark collisions falls steeply with mass, which tilts the
   peak towards lower masses, and the Z interferes with γ* → μμ.
   **▢ Fill in:** sketch BW(m) × (a falling function of m). Which way does
   the maximum move?

---

# Momentum calibration: steps to rederive by hand

**A. How a momentum error moves the mass.** Neglecting the muon mass,
m² = 2 pT₁ pT₂ (cosh Δη − cos Δφ). Take the logarithm and differentiate at fixed
angles to get dm/m = ½ (dpT₁/pT₁ + dpT₂/pT₂). *Check:* a 0.1% scale error on both
muons moves the Z by 91 MeV.

**B. pT without measuring pT.** Solve the same formula for √(pT₁pT₂) with m set
to the J/ψ mass. Only angles are left on the right-hand side.

**C. Why binning in measured pT is biased.** Let the true spectrum in ln pT fall
as e^(−n ln pT) and smear ln pT by a Gaussian of width σ. Show that, at fixed
*measured* pT, the average error is +nσ². With n = 4 and σ = 1% that is 0.04%,
half of the barrel offset being measured.

**D. Charge-even and charge-odd errors.** The tracker measures curvature,
κ = q/pT. A wrong magnetic field multiplies κ, so both charges get the same
relative error, independent of pT. A displaced detector layer *adds* a constant M to κ, so
dpT/pT = −q M pT: opposite for the two charges and growing with pT. *Check:* with
M = 7×10⁻⁵ /GeV, the effect is 0.3% at 45 GeV but 0.1% at 15 GeV, which is why the
Z shows it and the J/ψ hardly does.

**E. Why the back-to-back partner matters.** For a sin φ misalignment, put μ⁺ at φ
and μ⁻ at φ + π. The charge flips and so does the sine, so both errors have the
same sign and add.

**F. The invisible mode.** Put M = constant into dm/m from step A. The two muons
contribute −½M pT₊ and +½M pT₋, which cancel on average. The Z mass cannot see it.

**G. Radiation.** The chance of losing less than a fraction u of m² to photons is
roughly u^β with β = (2α/π)(ln(m²/m_μ²) − 1). Work out β for the J/ψ (0.027) and the
Z (0.058): radiation matters about twice as much at the Z.
