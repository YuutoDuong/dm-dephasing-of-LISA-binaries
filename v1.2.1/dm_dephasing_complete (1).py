"""
dm_dephasing_complete.py   (version 1.2.1)
========================================================================
Detection is not attribution: can LISA tell accretion apart from
dynamical friction when a black-hole binary sits inside a
self-interacting scalar dark-matter cloud?

Everything is in this one file: the physics, the noise curve, the
Fisher analysis, the checks against Boudon et al., the physical-amplitude
analysis, the revision checks added in v1.2.0, every CSV, and
Figures 1-8 of the paper. No local imports are needed.

Sources for the physics
  Boudon, Brax, Valageas & Wong, "Gravitational waves from binary black
  holes in a self-interacting scalar dark matter cloud",
  PRD 109, 043504 (2024), arXiv:2305.18540
    Eqs. 2.7-2.8   accretion rates mdot_max (subsonic) and mdot_BHL
    Eqs. 2.10-2.11 friction force and its UV cutoff
    Eqs. 3.13-3.16 binary equations of motion, Coulomb logarithm
    Eqs. 3.26-3.33 orbital decay and eccentricity evolution
    Eq. 4.16  vacuum SPA phase, leading + 1PN
    Eq. 4.18  halo self-gravity            ~ x^(-11/3)   (-3 PN)
    Eq. 4.19  accretion, high-f regime     ~ x^(-16/3)   (-5.5 PN, prop. rho0)
                         low-f regime      ~ x^(-13/3)   (-4 PN,  prop. rho_a)
    Eq. 4.20  dynamical friction           ~ x^(-16/3) * [1 + log(f) ...]
    Eqs. 5.5-5.8  regime thresholds f_acc,i and f_df^-, f_df^+
    Eq. 5.3   phase-only Fisher matrix
    Table IV  LISA detection thresholds (reproduced in Part C)
  Boudon, Brax & Valageas, "Supersonic friction of a black hole traversing
  a self-interacting scalar dark matter cloud", PRD 108, 103517 (2023),
  arXiv:2307.15391
  Robson, Cornish & Liu, CQG 36, 105011 (2019), arXiv:1803.01944,
    Eqs. 1, 10, 11, 14: analytic LISA sensitivity, 4-yr galactic confusion
  Cutler & Vallisneri, PRD 76, 104018 (2007): parameter bias from an
    unmodelled waveform term (Part F)
  TaylorF2 phase through 3.5PN (e.g. Buonanno et al., PRD 80, 084043
    (2009)); spin terms beta and sigma as in Poisson & Will, PRD 52, 848
    (1995) and Berti, Buonanno & Will, PRD 71, 084025 (2005) (Part F)

Layout
  Part A  Physics and noise
     1. LISA noise
     2. Binary: masses, LISA band, regime thresholds
     3. Phase model, including the full two-regime accretion term
     4. Fisher matrix and stable inversion
  Part B  Shape degeneracy
     5. Per-system analysis: thresholds, joint fit, r_AB
     6. Sweeps in primary mass and in friction-window placement
  Part C  Checks against the literature
     7. Sanity checks (noise floor, vacuum phase, Eq. 4.21/4.23, MBBH)
     8. All six LISA thresholds of Boudon et al. Table IV
  Part D  Physical amplitudes
     9. Consistency test: is friction seen at its predicted size?
    10. Domain of validity of the linearized model
    11. Mass-ratio window where friction is measurable (v1.1.0 criterion)
    12. Optional exact-likelihood MCMC check (emcee)
  Part F  Revision checks (new in v1.2.0)
     F1  closed-form templates rebuilt from Boudon's force laws
     F2  the r^(16/3), r^(19/3) bracket terms are t_c, Phi_c shifts
     F3  benchmark diagnostics: ln Lambda, Fisher validity, biases,
         source-model validity, cloud self-consistency
     F4  exact profile likelihood for the friction test
     F5  Mass-ratio window with the full criteria
     F6  microphysics scan over the allowed range of y
     F7  attributability maps in the (q, c_s) plane
     F8  accretion drag vs friction in fluid-like media
     F9  3.5PN TaylorF2 and spin robustness
     F10 Bayes factor; optional MCMC with physical priors
     F11 MBBH conventions behind the Table IV mismatch
  Part E  Output
    13. CSV files
    14. Figures 1-5
    15. Figures 6-8
    16. main()

How to run
  Google Colab : paste the whole file into one cell and run it. Figures
                 appear under the cell and are saved in the file pane.
  Terminal     : python3 dm_dephasing_complete.py
  Requirements : numpy, matplotlib; scipy for Part F4; emcee only if
                 RUN_MCMC = True (Colab: !pip install emcee).
  Run time     : Parts A-E take seconds. Part F takes a few minutes; set
                 RUN_REVISION = False to skip it. RUN_MCMC adds a few
                 minutes more.

Changes since v1.2.0 (review of manuscript v3.2)
  * FIG6_PANEL_B: "validity" (default) draws Figure 6(b) of manuscript v3.2,
    rho_test/rho_valid along q; "bias" draws the v1.2.0 panel of
    modelling-error biases. Figure 6(a) is unchanged.
  * analyse_system(): regime flag df_active is nu < 0.16 only, the
    condition for a non-empty friction window (Boudon et al. Eq. 3.19).
    The old "or m1/m2 > 2.6" contradicted it. The flag is not used in any
    result.
  * validate(): the Eq. 4.23 accretion check is also evaluated at q = 1e3,
    where that large-q estimate applies (agreement 1.22, against 3.6 at q = 2).
  * Every CSV number of v1.1.0 / v1.2.0 is unchanged.
  * New companion script robustness_checks.py (same folder): independent
    tests of the paper's claims (sound-speed range, exact likelihood,
    modelling-error biases, resummed phase, 3.5PN and spins).

Changes since v1.1.0
  * Part F: revision checks, CSV files revision_*.csv, Figures 7-8.
  * Figure 6(b) shows the modelling-error biases of the friction test
    along q; Figure 6(a) is unchanged.
  * Figure 3 shows the joint ellipse in units of the single-channel errors,
    with an inset. File names follow the paper's numbering
    (fig3_ellipse.png, fig4_rAB_vs_mass.png). In-figure titles removed;
    spelling "marginalized" throughout; serif fonts.
  * Docstring: arXiv:2305.18540 is PRD 109, 043504; both authors listed.
  * Figures are saved at 300 dpi. Figure 5's axis label no longer quotes an
    equation number; Figure 7 has typeset legend labels.
  * Comments and banners refer to the paper's sections and to the equation
    numbers of Boudon et al., which do not change when the paper is edited.
  * Parts A-D are unchanged: every number of the v1.1.0 CSV files is
    reproduced exactly.

Changes in v1.1.0 (since v1.0.0)
  * validate(): the MBBH check uses the large-y regime (both holes
    accreting supersonically), as in Boudon et al. Table IV.
  * psi_acc_full(): Eq. 4.19 in full, so the primary's accretion is kept
    in whichever regime it occupies at each frequency.
  * New: Table IV comparison, consistency test, validity domain,
    mass-ratio window scan, exact-likelihood MCMC, Figure 6.
  * run_mcmc() seeds NumPy's global random state, which emcee copies.

Authors: Duong Ngoc Khoa, Aaryan Chaulagain
Code archive: none at present. The Zenodo record of v1.0.0
              (10.5281/zenodo.22817942) was deleted on 2026-09-17; archive
              the version the paper uses and put its DOI here and in the
              paper's bibliography.
Repository: https://github.com/YuutoDuong/dm-dephasing-of-LISA-binaries
========================================================================
"""

import csv
import time

import numpy as np

# ----------------------------------------------------------------------
# Run settings
# ----------------------------------------------------------------------
RUN_MCMC = False        # Parts D.12 and F10. Slow; needs emcee installed.
MCMC_WALKERS = 32       # paper: 32 walkers
MCMC_STEPS = 6000       # paper: 6000 steps per walker
MCMC_BURN = 1500        # paper: 1500 steps discarded
SHOW_FIGURES = True     # show the PNGs inline when running in a notebook
RUN_REVISION = True     # Part F (v1.2.0 revision checks); a few minutes
MAP_RES = 32            # grid points per axis of the (q, c_s) maps, Part F7
PROFILE_STARTS = 3      # optimizer starts per exact profile likelihood, Part F4
FIG6_PANEL_B = "validity"   # "validity": manuscript v3.2 Fig. 6(b); "bias": v1.2.0 panel

# np.trapz was renamed np.trapezoid in NumPy 2.0; support both.
_trapz = np.trapezoid if hasattr(np, "trapezoid") else np.trapz


def _in_notebook():
    """True inside Colab or Jupyter, False in a terminal."""
    try:
        from IPython import get_ipython
        ip = get_ipython()
        return ip is not None and getattr(ip, "kernel", None) is not None
    except Exception:
        return False


IN_NOTEBOOK = _in_notebook()

# ======================================================================
# PART A.  PHYSICS AND NOISE
# ======================================================================

# Physical constants (SI)
G = 6.67430e-11            # m^3 kg^-1 s^-2
c = 2.99792458e8           # m s^-1
Msun = 1.98892e30          # kg
GCM3 = 1.0e3               # 1 g/cm^3 in kg/m^3
YR = 3.15576e7             # s
FSTAR = 0.66               # critical-flux constant, Sec. II of Boudon et al.

# ----------------------------------------------------------------------
# 1. LISA noise: Robson, Cornish & Liu (2019)
# ----------------------------------------------------------------------
L_ARM = 2.5e9              # m
F_STAR = 19.09e-3          # Hz, transfer frequency c / (2 pi L)

# 4-yr galactic confusion fit, RCL Table 1
_CONF = dict(A=9.0e-45, alpha=0.138, beta=-221.0, kappa=521.0,
             gamma=1680.0, fk=0.00113)


def P_oms(f):
    """Optical-metrology single-link noise, RCL Eq. 10 [m^2/Hz]."""
    return (1.5e-11) ** 2 * (1.0 + (2.0e-3 / f) ** 4)


def P_acc(f):
    """Single test-mass acceleration noise, RCL Eq. 11 [m^2 s^-4/Hz]."""
    return (3.0e-15) ** 2 * (1.0 + (0.4e-3 / f) ** 2) \
        * (1.0 + (f / 8.0e-3) ** 4)


def S_conf(f):
    """Galactic confusion noise, RCL Eq. 14, 4-yr mission [1/Hz]."""
    p = _CONF
    return p['A'] * f ** (-7.0 / 3.0) \
        * np.exp(-f ** p['alpha'] + p['beta'] * f * np.sin(p['kappa'] * f)) \
        * (1.0 + np.tanh(p['gamma'] * (p['fk'] - f)))


def Sn_LISA(f):
    """Sky-averaged LISA sensitivity, RCL Eq. 1 plus confusion [1/Hz]."""
    inst = (10.0 / (3.0 * L_ARM ** 2)) \
        * (P_oms(f) + 4.0 * P_acc(f) / (2.0 * np.pi * f) ** 4) \
        * (1.0 + 0.6 * (f / F_STAR) ** 2)
    return inst + S_conf(f)


# ----------------------------------------------------------------------
# 2. Binary system
# ----------------------------------------------------------------------
class Binary:
    """Masses in solar masses on input, SI inside. Convention m1 >= m2."""

    def __init__(self, m1_Msun, m2_Msun):
        if m2_Msun > m1_Msun:
            m1_Msun, m2_Msun = m2_Msun, m1_Msun
        self.m1 = m1_Msun * Msun
        self.m2 = m2_Msun * Msun
        self.m = self.m1 + self.m2
        self.mu = self.m1 * self.m2 / self.m
        self.nu = self.mu / self.m
        self.Mc = self.nu ** 0.6 * self.m

    # characteristic frequencies
    def f_isco(self):
        return c ** 3 / (6.0 ** 1.5 * np.pi * G * self.m)

    def f_gamma(self):
        """Cut where v^2 = 0.137 c^2 (Boudon Sec. IV.B.5)."""
        return 0.137 ** 1.5 * c ** 3 / (np.pi * G * self.m)

    def f_obs(self, Tobs=4.0 * YR):
        """GW frequency a time Tobs before merger (Boudon Sec. VI.A)."""
        return 4.149e-5 * (self.Mc / (1e6 * Msun)) ** (-5.0 / 8.0) \
            * (Tobs / YR) ** (-3.0 / 8.0)

    def lisa_band(self):
        """Boudon Table I: fmin = max(2e-5, f_obs), fmax = min(1, f_gamma)."""
        return max(2.0e-5, self.f_obs()), min(1.0, self.f_gamma())

    # regime thresholds, Eqs. 5.5-5.8 solved for f
    def f_acc(self, i, y):
        """Accretion threshold for hole i (1 or 2): supersonic above it."""
        mi = self.m1 if i == 1 else self.m2
        return c ** 3 * mi ** 3 \
            / (3.0 * np.pi * FSTAR * G * self.m * self.mu ** 3 * y)

    def f_df_minus(self, y):
        """Lower dynamical-friction threshold for the lighter hole."""
        return c ** 3 * self.m2 ** 3 \
            / (np.pi * G * self.m * self.mu ** 3 * y ** 1.5)

    def _log_fdf_plus_y1(self):
        """log of f_df^+ at y = 1. Done in log space because mu^15
        overflows float64 for supermassive systems."""
        return (3.0 + 3.0 * np.log(c) + 5.0 * np.log(self.m)
                + 15.0 * np.log(self.mu) - np.log(5832.0 * np.pi * G)
                - 21.0 * np.log(self.m2))

    def f_df_plus(self, y):
        """Upper dynamical-friction threshold for the lighter hole."""
        return np.exp(self._log_fdf_plus_y1() - 1.5 * np.log(y))

    def y_for_fdf_plus(self, f_plus):
        """Invert f_df_plus(y) = f_plus for the density ratio y = rho_a/rho0."""
        return np.exp((2.0 / 3.0) * (self._log_fdf_plus_y1() - np.log(f_plus)))


# ----------------------------------------------------------------------
# 3. Phase model (Psi in radians, x = pi G Mc f / c^3)
# ----------------------------------------------------------------------
def x_of_f(f, b):
    return np.pi * G * b.Mc * f / c ** 3


def psi_vacuum(f, b):
    """Eq. 4.16: leading + 1PN SPA phase."""
    x = x_of_f(f, b)
    onePN = (20.0 / 9.0) * (743.0 / 336.0 + 2.75 * b.nu) \
        * (np.pi * G * b.m * f / c ** 3) ** (2.0 / 3.0)
    return (3.0 / 128.0) * x ** (-5.0 / 3.0) * (1.0 + onePN)


def _dm_prefac(b, rho0_gcm3):
    """Common factor rho0 G^3 Mc^2 / c^6 (dimensionless)."""
    return rho0_gcm3 * GCM3 * G ** 3 * b.Mc ** 2 / c ** 6


def psi_halo(f, b, rho0_gcm3):
    """Eq. 4.18: cloud self-gravity, -3PN, x^(-11/3)."""
    return (25.0 * np.pi / 924.0) * _dm_prefac(b, rho0_gcm3) \
        * x_of_f(f, b) ** (-11.0 / 3.0)


def _acc_mass_factor(b, include=(1, 2)):
    """Sum over included holes of (m_i^3 / mu^2 m)(3 + 2 m_i^2 / (m mu))."""
    tot = 0.0
    for i in include:
        mi = b.m1 if i == 1 else b.m2
        tot += mi ** 3 / (b.mu ** 2 * b.m) * (3.0 + 2.0 * mi ** 2 / (b.m * b.mu))
    return tot


def psi_acc_high(f, b, rho0_gcm3, include=(1, 2)):
    """Eq. 4.19, high-f branch (f > f_acc,i): -5.5PN, x^(-16/3), prop. rho0."""
    return -(25.0 * np.pi / 38912.0) * _dm_prefac(b, rho0_gcm3) \
        * _acc_mass_factor(b, include) * x_of_f(f, b) ** (-16.0 / 3.0)


def psi_acc_low(f, b, rhoa_gcm3, include=(1, 2)):
    """Eq. 4.19, low-f branch (f < f_acc,i): -4PN, x^(-13/3), prop. rho_a.
    The bracket is set to 1, its limit for f << f_acc (Eq. 5.10)."""
    mfac = sum((3.0 + 2.0 * (b.m1 if i == 1 else b.m2) ** 2 / (b.m * b.mu))
               for i in include)
    return -(75.0 * np.pi * FSTAR / 26624.0) * b.nu ** 0.4 \
        * _dm_prefac(b, rhoa_gcm3) * mfac * x_of_f(f, b) ** (-13.0 / 3.0)


def psi_acc_full(f, b, rho0_gcm3, y):
    """Eq. 4.19 in full. Each hole uses the high-f branch above its own
    threshold f_acc,i and the low-f branch (density rho_a = y rho0, bracket
    kept) below it. The two branches join continuously at f_acc,i."""
    x = x_of_f(f, b)
    out = np.zeros_like(f, dtype=float)
    for mi, i in ((b.m1, 1), (b.m2, 2)):
        fa = b.f_acc(i, y)
        k = 3.0 + 2.0 * mi ** 2 / (b.m * b.mu)
        hi = f > fa
        out[hi] += -(25.0 * np.pi / 38912.0) * _dm_prefac(b, rho0_gcm3) \
            * mi ** 3 / (b.mu ** 2 * b.m) * k * x[hi] ** (-16.0 / 3.0)
        lo = ~hi
        r = f[lo] / fa
        bracket = 1.0 - r ** (13.0 / 3.0) + (13.0 / 19.0) * r ** (16.0 / 3.0)
        out[lo] += -(75.0 * np.pi * FSTAR / 26624.0) * b.nu ** 0.4 \
            * _dm_prefac(b, y * rho0_gcm3) * k * x[lo] ** (-13.0 / 3.0) * bracket
    return out


def psi_df(f, b, rho0_gcm3, f_plus):
    """Eq. 4.20, main window f_df^- < f < f_df^+ (lighter hole only):
    -5.5PN carrier x^(-16/3) times the Coulomb-log bracket."""
    x = x_of_f(f, b)
    r = f / f_plus
    bracket = 1.0 + (304.0 / 105.0) * np.log(r) \
        - (361.0 / 105.0) * r ** (16.0 / 3.0) \
        + (256.0 / 105.0) * r ** (19.0 / 3.0)
    mass2 = b.m2 ** 3 / (b.mu ** 2 * b.m)
    return (875.0 * np.pi / 11829248.0) * _dm_prefac(b, rho0_gcm3) \
        * mass2 * x ** (-16.0 / 3.0) * bracket


# ----------------------------------------------------------------------
# 4. Fisher machinery (Eq. 5.3: phase only, amplitude decorrelated)
# ----------------------------------------------------------------------
def make_fgrid(fmin, fmax, n=6000):
    return np.logspace(np.log10(fmin), np.log10(fmax), n)


def fisher(derivs, fgrid, snr):
    """Gamma_ij = SNR^2 * int w dPsi_i dPsi_j / int w,  w = f^(-7/3) / Sn."""
    w = fgrid ** (-7.0 / 3.0) / Sn_LISA(fgrid)
    norm = _trapz(w, fgrid)
    n = len(derivs)
    Gam = np.empty((n, n))
    for i in range(n):
        for j in range(i, n):
            Gam[i, j] = Gam[j, i] = \
                snr ** 2 * _trapz(w * derivs[i] * derivs[j], fgrid) / norm
    return Gam


def invert_fisher(Gam):
    """Invert through the unit-diagonal Fisher C = D^-1 Gam D^-1, which keeps
    the condition number manageable. Returns (covariance, sigmas,
    correlation matrix, condition number of C)."""
    d = np.sqrt(np.diag(Gam))
    D = np.outer(d, d)
    C = Gam / D
    cond = np.linalg.cond(C)
    Sigma = np.linalg.inv(C) / D
    sig = np.sqrt(np.diag(Sigma))
    corr = Sigma / np.outer(sig, sig)
    return Sigma, sig, corr, cond


def binary_param_derivs(b, fgrid):
    """d/dt_c and d/dPhi_c analytically; d/dln m1 and d/dln m2 of the
    vacuum phase by central differences."""
    d_tc = 2.0 * np.pi * fgrid
    d_phic = -np.ones_like(fgrid)
    eps = 1e-6
    out = []
    for which in ('m1', 'm2'):
        m1, m2 = b.m1 / Msun, b.m2 / Msun
        bp = Binary(m1 * (1 + eps), m2) if which == 'm1' else Binary(m1, m2 * (1 + eps))
        bm = Binary(m1 * (1 - eps), m2) if which == 'm1' else Binary(m1, m2 * (1 - eps))
        out.append((psi_vacuum(fgrid, bp) - psi_vacuum(fgrid, bm)) / (2 * eps))
    return d_tc, d_phic, out[0], out[1]


# ======================================================================
# PART B.  SHAPE DEGENERACY
# ======================================================================

# ----------------------------------------------------------------------
# 5. Per-system analysis
# ----------------------------------------------------------------------
def analyse_system(name, m1, m2, snr, fdfplus_over_fmax=10.0, verbose=True):
    """Single-mechanism thresholds and the joint accretion + friction fit.
    The two density amplitudes rho_A (accretion) and rho_B (friction) are
    free and independent here, which asks only whether the SHAPES differ."""
    b = Binary(m1, m2)
    fmin, fmax = b.lisa_band()
    fgrid = make_fgrid(fmin, fmax)

    # fiducial self-interaction: place the friction window around the band
    f_plus = fdfplus_over_fmax * fmax
    y = b.y_for_fdf_plus(f_plus)
    f_minus = b.f_df_minus(y)
    facc1, facc2 = b.f_acc(1, y), b.f_acc(2, y)

    # holes in the high-f accretion regime across the whole band
    acc_include = tuple(i for i, fa in ((1, facc1), (2, facc2)) if fa < fmin)
    regime_ok = dict(df_window=(f_minus < fmin and f_plus > fmax),
                     acc_high_1=(facc1 < fmin), acc_high_2=(facc2 < fmin),
                     df_active=bool(b.nu < 0.16))

    # templates dPsi/drho at rho = 1 g/cm^3 (the signal is linear in rho)
    tA = psi_acc_high(fgrid, b, 1.0, include=acc_include if acc_include else (2,))
    tB = psi_df(fgrid, b, 1.0, f_plus)
    tH = psi_halo(fgrid, b, 1.0)
    tL = psi_acc_low(fgrid, b, 1.0)

    base = list(binary_param_derivs(b, fgrid))

    # (a) single-mechanism detection thresholds
    single = {}
    for lab, t in (('acc', tA), ('df', tB), ('halo', tH), ('acc_low', tL)):
        _, sig, _, _ = invert_fisher(fisher(base + [t], fgrid, snr))
        single[lab] = sig[4]

    # (b) joint accretion + dynamical friction: the attribution question
    Sigma6, sig6, corr6, cond6 = invert_fisher(fisher(base + [tA, tB], fgrid, snr))
    rAB = corr6[4, 5]

    # (c) same, without marginalising over the binary parameters
    _, _, corr2, _ = invert_fisher(fisher([tA, tB], fgrid, snr))

    # (d) all four mechanism shapes together (marginalised)
    labels4 = ['halo(-3PN)', 'acc_low(-4PN)', 'acc_high(-5.5PN)', 'df(-5.5PN+log)']
    try:
        _, _, corrM, _ = invert_fisher(fisher(base + [tH, tL, tA, tB], fgrid, snr))
        mech_corr = corrM[4:, 4:]
    except np.linalg.LinAlgError:
        mech_corr = None

    res = dict(name=name, m1=m1, m2=m2, snr=snr, fmin=fmin, fmax=fmax,
               y=y, cs_over_c=1.0 / np.sqrt(y), f_plus=f_plus, f_minus=f_minus,
               facc1=facc1, facc2=facc2, acc_include=acc_include,
               regime_ok=regime_ok, sigma_single=single,
               sigma_joint_A=sig6[4], sigma_joint_B=sig6[5],
               rAB=rAB, rAB_nomarg=corr2[0, 1],
               degr_A=sig6[4] / single['acc'], degr_B=sig6[5] / single['df'],
               cond6=cond6, mech_corr=mech_corr, mech_labels=labels4,
               binary=b, fgrid=fgrid, templates=dict(A=tA, B=tB, H=tH, L=tL),
               Sigma6=Sigma6)
    if verbose:
        print_report(res)
    return res


def print_report(r):
    b = r['binary']
    print(f"\n{'=' * 72}\n  {r['name']}:  m1 = {r['m1']:.3g} Msun,  "
          f"m2 = {r['m2']:.3g} Msun,  SNR = {r['snr']:.3g}\n{'=' * 72}")
    print(f"  band            : [{r['fmin']:.3e}, {r['fmax']:.3e}] Hz   "
          f"(f_obs 4yr = {b.f_obs():.3e}, f_gamma = {b.f_gamma():.3e})")
    print(f"  fiducial y      : {r['y']:.3e}   (c_s/c = {r['cs_over_c']:.3e})")
    print(f"  DF window       : [{r['f_minus']:.3e}, {r['f_plus']:.3e}] Hz"
          f"   covers band: {r['regime_ok']['df_window']}")
    print(f"  f_acc(BH1,BH2)  : {r['facc1']:.3e}, {r['facc2']:.3e} Hz"
          f"   high-f accretion BHs included: {r['acc_include']}")
    print("\n  -- single-mechanism 1-sigma thresholds "
          "(marginalised over tc, phic, ln m1, ln m2) --")
    for k, v in r['sigma_single'].items():
        print(f"     sigma(rho0) [{k:8s}] = {v:.3e} g/cm^3")
    print("\n  -- JOINT accretion + dynamical friction --")
    print(f"     sigma(rho_A)  joint  = {r['sigma_joint_A']:.3e} g/cm^3"
          f"   (x {r['degr_A']:.1f} degradation)")
    print(f"     sigma(rho_B)  joint  = {r['sigma_joint_B']:.3e} g/cm^3"
          f"   (x {r['degr_B']:.1f} degradation)")
    print(f"     r_AB (marginalised)  = {r['rAB']:+.6f}")
    print(f"     r_AB (DM-only)       = {r['rAB_nomarg']:+.6f}")
    print(f"     cond(norm. Fisher)   = {r['cond6']:.3e}")
    if r['mech_corr'] is not None:
        print("\n  -- 4-mechanism correlation matrix (marginalised) --")
        print("     " + "  ".join(f"{l:>16s}" for l in r['mech_labels']))
        for lab, row in zip(r['mech_labels'], r['mech_corr']):
            print(f"     {lab:>16s} " + " ".join(f"{v:+16.3f}" for v in row))


# ----------------------------------------------------------------------
# 6. Parameter sweeps
# ----------------------------------------------------------------------
def sweep_mass(q=1e4, snr=30.0, n=16):
    """r_AB and thresholds versus primary mass at fixed mass ratio."""
    rows = []
    for m1 in np.logspace(4, 7, n):
        b = Binary(m1, m1 / q)
        fmin, fmax = b.lisa_band()
        if fmax <= fmin * 1.5:
            continue
        r = analyse_system(f"m1={m1:.2e}", m1, m1 / q, snr, verbose=False)
        rows.append((m1, r['rAB'], r['rAB_nomarg'],
                     r['sigma_single']['acc'], r['degr_A'], r['cond6']))
    return np.array(rows)


def sweep_fdfplus(name, m1, m2, snr, n=15):
    """r_AB versus where the friction threshold f_df^+ sits relative to the
    band. This sets how much the Coulomb log varies across the band."""
    rows = []
    for R in np.logspace(0.05, 3.0, n):     # f_df^+/fmax from ~1.1 to 1000
        r = analyse_system(name, m1, m2, snr, fdfplus_over_fmax=R, verbose=False)
        rows.append((R, r['rAB'], r['rAB_nomarg'], r['degr_A']))
    return np.array(rows)


# ======================================================================
# PART C.  CHECKS AGAINST THE LITERATURE
# ======================================================================

# ----------------------------------------------------------------------
# 7. Sanity checks
# ----------------------------------------------------------------------
def validate():
    print("\n" + "#" * 72 + "\n#  VALIDATION\n" + "#" * 72)

    # (1) noise floor: RCL sky-averaged minimum is about 1e-20 near 5-10 mHz
    fg = np.logspace(-5, 0, 2000)
    s = np.sqrt(Sn_LISA(fg))
    imin = np.argmin(s)
    print(f"  [noise] min sqrt(Sn) = {s[imin]:.3e} Hz^-1/2 "
          f"at f = {fg[imin]:.3e} Hz  (RCL sky-averaged floor ~1.2e-20)")

    # (2) vacuum phase: leading term ~ x^(-5/3), 1PN a small correction
    b = Binary(1e6, 5e5)
    f0 = 1e-3
    lead = 3.0 / 128.0 * x_of_f(f0, b) ** (-5 / 3)
    print(f"  [vacuum] Mc = {b.Mc/Msun:.4g} Msun; Psi_lead = {lead:.4e}, "
          f"Psi_1PN/Psi_lead - 1 = {psi_vacuum(f0, b)/lead - 1:.3e}")

    # (3) ratio checks, Boudon Eqs. 4.21 and 4.23, at f = 1 Hz, rho0 = 1 g/cm^3
    bb = Binary(2.0, 1.0)
    f0 = 1.0
    vac = 3 / 128 * x_of_f(f0, bb) ** (-5 / 3)
    print(f"  [4.21]  Psi_halo/Psi_gw = {psi_halo(f0, bb, 1.0) / vac:.2e}  "
          f"(paper ~2e-8, mass-independent)")
    ratio_acc = abs(psi_acc_high(f0, bb, 1.0, include=(1,))) / vac
    est_423 = 0.1 * 2.0 ** 4 * 2.0 ** (-5.0 / 3.0)
    print(f"  [4.23]  |Psi_acc,>|/Psi_gw = {ratio_acc:.2e}  "
          f"(paper order-of-magnitude estimate {est_423:.2e})")
    # Eq. 4.23 is a q >> 1 estimate, 0.1 q^4 (m1/Msun)^(-5/3) (f/1 Hz)^(-11/3):
    # test it where it applies.
    bq = Binary(1.0e3, 1.0)
    vac_q = 3 / 128 * x_of_f(f0, bq) ** (-5 / 3)
    ratio_q = abs(psi_acc_high(f0, bq, 1.0, include=(1,))) / vac_q
    est_q = 0.1 * 1.0e3 ** 4 * 1.0e3 ** (-5.0 / 3.0)
    print(f"  [4.23]  q = 1e3: |Psi_acc,>|/Psi_gw = {ratio_q:.3e}  "
          f"(estimate {est_q:.3e}, ratio {ratio_q / est_q:.2f})")

    # (4) MBBH threshold vs Boudon Table IV (rho0* ~ 8e-13 g/cm^3, SNR 3e4).
    #     Their value is for large y, where BOTH holes accrete supersonically
    #     across the band, so both enter the high-f template.
    bm = Binary(1e6, 5e5)
    flo, fhi = bm.lisa_band()
    fg = make_fgrid(flo, fhi)
    Gam = fisher(list(binary_param_derivs(bm, fg))
                 + [psi_acc_high(fg, bm, 1.0, include=(1, 2))], fg, 3e4)
    _, sg, _, _ = invert_fisher(Gam)
    print(f"  [Table IV] MBBH rho0* (large y, both holes supersonic) = "
          f"{sg[4]:.2e} g/cm^3  (Boudon et al.: ~8e-13)")
    return sg[4]


# ----------------------------------------------------------------------
# 8. Boudon et al. Table IV, all six LISA entries
# ----------------------------------------------------------------------
# Large y: both holes accrete supersonically across the band and the signal
# measures rho0. Small y: the primary is subsonic across the band and the
# signal measures rho_a = y rho0. Inside each regime the threshold does not
# depend on y, so any y deep in the regime gives the same answer.
TABLE4_PUBLISHED = {  # system: (rho0* large y, rho_a* small y), g/cm^3
    "MBBH": (8e-13, 5e-9), "IMRI": (3e-20, 2e-8), "EMRI": (1e-22, 1e-8)}
TABLE4_SYSTEMS = {"MBBH": (1e6, 5e5, 3e4), "IMRI": (1e4, 10.0, 64.0),
                  "EMRI": (1e5, 10.0, 22.0)}


def table4_threshold(m1, m2, snr, y):
    """1-sigma threshold on rho0 for halo + full accretion at density ratio y."""
    b = Binary(m1, m2)
    fmin, fmax = b.lisa_band()
    f = make_fgrid(fmin, fmax)
    T = psi_halo(f, b, 1.0) + psi_acc_full(f, b, 1.0, y)
    _, s, _, _ = invert_fisher(fisher(list(binary_param_derivs(b, f)) + [T], f, snr))
    return s[4]


def compare_table4(verbose=True):
    rows = []
    for name, (m1, m2, snr) in TABLE4_SYSTEMS.items():
        b = Binary(m1, m2)
        fmin, fmax = b.lisa_band()
        y_hi = 1e16                       # both thresholds below fmin
        assert b.f_acc(1, y_hi) < fmin and b.f_acc(2, y_hi) < fmin
        r0 = table4_threshold(m1, m2, snr, y_hi)
        y_lo = 10.0                       # primary threshold above fmax, y >= 1
        assert b.f_acc(1, y_lo) > fmax
        ra = y_lo * table4_threshold(m1, m2, snr, y_lo)
        rows += [(name, "large y", "rho0*", r0, TABLE4_PUBLISHED[name][0]),
                 (name, "small y", "rho_a*", ra, TABLE4_PUBLISHED[name][1])]
    if verbose:
        print("  system  regime   quantity   this work   Boudon+24   ratio")
        for n, reg, q, ours, pub in rows:
            print(f"  {n:6s}  {reg:7s}  {q:7s}   {ours:.2e}   {pub:.0e}    {ours/pub:.2f}")
    return rows


# ======================================================================
# PART D.  PHYSICAL AMPLITUDES
# ======================================================================

# ----------------------------------------------------------------------
# 9. Consistency test for dynamical friction
# ----------------------------------------------------------------------
# In the Boudon et al. model every channel is fixed by the same cloud
# (rho0, y) and the masses, so the model predicts the ratio between
# channels. We test that prediction for friction:
#     Psi_DM = rho0 * [ T_rest(f) + lam * T_df(f) ],   model: lam = 1
#     T_rest = halo gravity + full accretion on both holes (Eq. 4.19)
#     T_df   = dynamical friction on the lighter hole (Eq. 4.20)
# rho0_detect : 1-sigma threshold for the full model signal
# rho0_test   : density where sigma(lam) = 1, i.e. friction is measured at
#               its predicted size at 1 sigma. sigma(lam) scales as 1/rho0,
#               so rho0_test equals sigma(lam) evaluated at rho0 = 1.
def analyse_physical(name, m1, m2, snr, fdfplus_over_fmax=10.0, verbose=True):
    b = Binary(m1, m2)
    fmin, fmax = b.lisa_band()
    f = make_fgrid(fmin, fmax)
    f_plus = fdfplus_over_fmax * fmax
    y = b.y_for_fdf_plus(f_plus)

    T_halo = psi_halo(f, b, 1.0)
    T_acc = psi_acc_full(f, b, 1.0, y)
    T_df = psi_df(f, b, 1.0, f_plus)
    T_rest = T_halo + T_acc
    base = list(binary_param_derivs(b, f))

    # (1) detecting the full model signal: one DM parameter, rho0
    _, s5, _, _ = invert_fisher(fisher(base + [T_rest + T_df], f, snr))
    rho0_detect = s5[4]

    # (2) consistency test at rho0 = 1: dPsi/drho0 = T_rest + T_df,
    #     dPsi/dlam = rho0 * T_df
    _, s6, c6, cond = invert_fisher(fisher(base + [T_rest + T_df, T_df], f, snr))
    rho0_test = s6[5]

    res = dict(name=name, m1=m1, m2=m2, snr=snr, y=y, f_acc1=b.f_acc(1, y),
               fmin=fmin, fmax=fmax,
               df_over_rest_fmin=abs(T_df[0] / T_rest[0]),
               df_over_rest_fmax=abs(T_df[-1] / T_rest[-1]),
               halo_over_acc_fmin=abs(T_halo[0] / T_acc[0]),
               rho0_detect=rho0_detect, rho0_test=rho0_test,
               ratio=rho0_test / rho0_detect, r_rho0_lam=c6[4, 5], cond=cond,
               window_covers_band=bool(b.f_df_minus(y) < fmin and b.nu < 0.16))
    if verbose:
        print(f"\n--- {name}  (y = {y:.3e}, f_acc,1 = {res['f_acc1']:.3e} Hz, "
              f"band [{fmin:.2e}, {fmax:.2e}] Hz)")
        print(f"  |T_df / T_rest|     at fmin {res['df_over_rest_fmin']:.2e}, "
              f"at fmax {res['df_over_rest_fmax']:.2e}")
        print(f"  |T_halo / T_acc|    at fmin {res['halo_over_acc_fmin']:.2e}")
        print(f"  rho0 to detect the environment : {rho0_detect:.2e} g/cm^3")
        print(f"  rho0 to see friction (sig_lam=1): {rho0_test:.2e} g/cm^3")
        print(f"  ratio test/detect               : {res['ratio']:.2e}")
        print(f"  corr(rho0, lam) = {res['r_rho0_lam']:+.6f}   cond = {cond:.1e}")
    return res


# ----------------------------------------------------------------------
# 10. Domain of validity of the linearized model
# ----------------------------------------------------------------------
# The model assumes the environment changes the frequency drift by a small
# fraction delta. Since dPsi/df = 2 pi t(f), d^2Psi/df^2 = 2 pi / fdot, so
#     delta(f) = -Psi_env''(f) / Psi_gw''(f).
# delta is linear in rho0, so rho_valid(eps) = eps / max_f |delta(rho0 = 1)|.
def _f2_second_deriv(psi, lnf):
    """f^2 d^2psi/df^2 on a log-spaced grid."""
    d1 = np.gradient(psi, lnf)
    return np.gradient(d1, lnf) - d1


def rho_valid(m1, m2, eps=0.1, fdfplus_over_fmax=10.0, n=20000):
    b = Binary(m1, m2)
    fmin, fmax = b.lisa_band()
    f = np.logspace(np.log10(fmin), np.log10(fmax), n)
    lnf = np.log(f)
    fp = fdfplus_over_fmax * fmax
    y = b.y_for_fdf_plus(fp)
    T = psi_halo(f, b, 1.0) + psi_acc_full(f, b, 1.0, y) + psi_df(f, b, 1.0, fp)
    delta1 = np.abs(_f2_second_deriv(T, lnf) / _f2_second_deriv(psi_vacuum(f, b), lnf))
    return eps / delta1[20:-20].max()     # drop np.gradient edge points


# ----------------------------------------------------------------------
# 11. Mass-ratio window where friction is measurable
# ----------------------------------------------------------------------
# At fixed (m1, SNR, window placement R), scan q and report:
#   the lowest q at which the friction window covers the band,
#   the largest q with rho_test < rho_valid(|delta| = 0.1),
#   the largest q with rho_test < 10 rho_valid (|delta| = 1).
WINDOW_CASES = [(1e5, 30, 10), (1e5, 10, 10), (1e5, 100, 10), (1e5, 30, 3),
                (1e5, 30, 100), (1e4, 30, 10), (1e6, 30, 10)]


def scan_window(m1, snr, R, qgrid=np.arange(6, 61, 1.0)):
    q_win, q01, q1 = None, None, None
    for q in qgrid:
        m2 = m1 / q
        b = Binary(m1, m2)
        fmin, fmax = b.lisa_band()
        if fmax <= 1.5 * fmin:
            continue
        r = analyse_physical("q", m1, m2, snr, fdfplus_over_fmax=R, verbose=False)
        if not r['window_covers_band']:
            continue
        q_win = q if q_win is None else q_win
        v = rho_valid(m1, m2, fdfplus_over_fmax=R, n=8000)
        if r['rho0_test'] < v:
            q01 = q
        if r['rho0_test'] < 10 * v:
            q1 = q
    return q_win, q01, q1


# ----------------------------------------------------------------------
# 12. Exact-likelihood MCMC check (optional)
# ----------------------------------------------------------------------
# For h = A f^(-7/6) exp(i Psi) with fixed amplitude, the noise-free
# log-likelihood is exactly
#     ln L(theta) = -SNR^2 [1 - <cos(Psi(theta) - Psi(theta_0))>_w],
#     <g>_w = int w g df / int w df,   w = f^(-7/3) / Sn(f).
# Expanding cos to second order gives the Fisher matrix back, so any gap
# between the chain and Fisher measures what linearization throws away.
# theta = (t_c, Phi_c, ln m1, ln m2, rho_A, rho_B), injected at
# rho_A = rho_B = 0 as in the Fisher analysis. Flat priors; negative
# densities allowed, as in Fisher. emcee samples in coordinates whitened by
# the Fisher covariance so the near-perfect correlation does not stall it.
def run_mcmc(name, m1, m2, snr, n_grid=4000, nwalkers=MCMC_WALKERS,
             nsteps=MCMC_STEPS, burn=MCMC_BURN, seed=1):
    import emcee

    r = analyse_system(name, m1, m2, snr, verbose=False)
    b0 = Binary(m1, m2)
    fmin, fmax = b0.lisa_band()
    f = make_fgrid(fmin, fmax, n_grid)
    w = f ** (-7.0 / 3.0) / Sn_LISA(f)
    dw = np.zeros_like(f)                 # trapezoid weights, as in fisher()
    dw[1:] += 0.5 * np.diff(f)
    dw[:-1] += 0.5 * np.diff(f)
    W = w * dw / np.sum(w * dw)
    f_plus = r['f_plus']
    inc = r['acc_include'] if r['acc_include'] else (2,)

    def psi(theta):
        tc, phic, lm1, lm2, rA, rB = theta
        b = Binary(np.exp(lm1) / Msun, np.exp(lm2) / Msun)
        return (2 * np.pi * f * tc - phic + psi_vacuum(f, b)
                + psi_acc_high(f, b, rA, include=inc) + psi_df(f, b, rB, f_plus))

    theta0 = np.array([0.0, 0.0, np.log(b0.m1), np.log(b0.m2), 0.0, 0.0])
    psi0 = psi(theta0)

    def lnlike(theta):
        if theta[3] > theta[2]:           # keep the m1 >= m2 labelling
            return -np.inf
        return -snr ** 2 * (1.0 - np.sum(W * np.cos(psi(theta) - psi0)))

    # Fisher on the same grid, for whitening and for the comparison
    base = list(binary_param_derivs(b0, f))
    tA = psi_acc_high(f, b0, 1.0, include=inc)
    tB = psi_df(f, b0, 1.0, f_plus)
    Sigma, sig, corr, _ = invert_fisher(fisher(base + [tA, tB], f, snr))
    lam, V = np.linalg.eigh(corr)         # theta = theta0 + L z, Sigma = L L^T
    L = np.diag(sig) @ V @ np.diag(np.sqrt(np.clip(lam, 0, None)))

    rng = np.random.default_rng(seed)
    p0 = 0.1 * rng.standard_normal((nwalkers, 6))
    # emcee copies NumPy's global random state when the sampler is built,
    # so seed it too; otherwise every run gives slightly different numbers.
    np.random.seed(seed)
    sampler = emcee.EnsembleSampler(nwalkers, 6, lambda z: lnlike(theta0 + L @ z))
    sampler.run_mcmc(p0, nsteps, progress=False)
    z = sampler.get_chain(discard=burn, flat=True)
    th = theta0 + z @ L.T

    sig_mc = th.std(axis=0)
    r_mc = np.corrcoef(th[:, 4], th[:, 5])[0, 1]
    try:
        tau = sampler.get_autocorr_time(discard=burn, quiet=True)
    except Exception:
        tau = np.full(6, np.nan)
    out = dict(name=name, sig_fisher=sig, sig_mcmc=sig_mc,
               r_fisher=corr[4, 5], r_mcmc=r_mc, z_std=z.std(axis=0),
               acc=np.mean(sampler.acceptance_fraction),
               tau_max=np.nanmax(tau), n_eff=len(z) / np.nanmax(tau))
    labels = ["t_c", "Phi_c", "ln m1", "ln m2", "rho_A", "rho_B"]
    print(f"\n=== {name}  (grid {n_grid}, {nwalkers}x{nsteps} steps, burn {burn})")
    print(f"  acceptance {out['acc']:.2f}, max autocorr time {out['tau_max']:.0f}, "
          f"effective samples ~{out['n_eff']:.0f}")
    print("  param    sigma_Fisher   sigma_MCMC   ratio")
    for i, lab in enumerate(labels):
        print(f"  {lab:6s}   {sig[i]:.3e}    {sig_mc[i]:.3e}   {sig_mc[i]/sig[i]:.3f}")
    print(f"  r_AB: Fisher {corr[4, 5]:+.6f}   MCMC {r_mc:+.6f}")
    print(f"  whitened-coordinate std (1 if Fisher exact): {np.round(out['z_std'], 3)}")
    return out


# ======================================================================
# PART F.  REVISION CHECKS (new in v1.2.0)
# ======================================================================
# Each block answers one referee-level question about Parts B-D.
#   F0  helpers
#   F1  the closed-form templates follow from Boudon's force laws
#   F2  the r^(16/3) and r^(19/3) terms of the friction phase are t_c and Phi_c shifts
#   F3  one configuration: thresholds, Fisher validity, modelling-error
#       biases, resummed phase, source-model validity, cloud consistency
#   F4  exact profile likelihood for the friction test
#   F5  Mass-ratio window with the full criteria
#   F6  microphysics scan over the whole allowed range of y
#   F7  attributability map in the (q, c_s) plane
#   F8  accretion drag and friction differ only through ln Lambda
#   F9  vacuum-waveform robustness: 3.5PN TaylorF2 and aligned spins
#   F10 Bayes factor; optional MCMC with physical priors
#   F11 MBBH conventions behind the Table IV mismatch
PC = 3.0857e16             # m
AU = 1.495978707e11        # m

# ----------------------------------------------------------------------
# F0. Helpers
# ----------------------------------------------------------------------
def v_rel(f, b):
    """Relative orbital speed v = (pi G m f)^(1/3) at GW frequency f."""
    return (np.pi * G * b.m * f) ** (1.0 / 3.0)


def separation(f, b):
    return G * b.m / v_rel(f, b) ** 2


def fdot_over_f_gw(f, b):
    """Leading-order (quadrupole) chirp, (df/dt)/f."""
    return (96.0 / 5.0) * b.nu * (c ** 3 / (G * b.m)) * (v_rel(f, b) / c) ** 8


def psi_newt(f, b):
    """Leading-order SPA phase (3/128) x^(-5/3): the chirp the DM templates are built on."""
    return (3.0 / 128.0) * x_of_f(f, b) ** (-5.0 / 3.0)


def psi_newt_f2d2(f, b):
    """f^2 d^2 psi_newt/df^2 = (40/9) psi_newt."""
    return (40.0 / 9.0) * psi_newt(f, b)


def _cumtrapz(yv, xv):
    out = np.zeros_like(yv)
    out[1:] = np.cumsum(0.5 * (yv[1:] + yv[:-1]) * np.diff(xv))
    return out


def _trap_weights(f):
    """Normalized trapezoid weights W_k for <g>_w = int w g df / int w df."""
    w = f ** (-7.0 / 3.0) / Sn_LISA(f)
    dw = np.zeros_like(f)
    dw[1:] += 0.5 * np.diff(f)
    dw[:-1] += 0.5 * np.diff(f)
    return w * dw / np.sum(w * dw)


def f2_d2(fun, f, h=1.0e-3):
    """f^2 d^2 fun/df^2 from central differences in ln f, evaluated pointwise."""
    p, m0, mm = fun(f * np.exp(h)), fun(f), fun(f * np.exp(-h))
    return (p - 2.0 * m0 + mm) / h ** 2 - (p - mm) / (2.0 * h)


def phase_from_delta(f, b, delta):
    """Phase with Psi'' = -delta Psi_N'' (energy balance, first order in delta),
    up to a + b f, which t_c and Phi_c absorb."""
    return _cumtrapz(_cumtrapz(-delta * psi_newt_f2d2(f, b) / f ** 2, f), f)


def second_order_phase(f, b, delta):
    """Psi_exact - Psi_linear of the adiabatic energy-balance model at fixed masses.
    Exact: Psi'' = Psi_N''/(1 + delta). Linear: Psi_N''(1 - delta). The difference
    has second derivative Psi_N'' delta^2/(1 + delta)."""
    d2 = psi_newt_f2d2(f, b) / f ** 2 * delta ** 2 / (1.0 + delta)
    return _cumtrapz(_cumtrapz(d2, f), f)


def coulomb_log(f, b, y):
    """ln(r_IR/r_UV) for the lighter hole, Boudon et al. Eq. (3.16);
    equal to (1/6) ln(f_df^+/f). Evaluated in logs to avoid overflow."""
    cs = c / np.sqrt(y)
    return 0.5 * (1.0 + np.log(cs) + 2.0 * np.log(b.m) + 5.0 * np.log(b.mu)
                  - np.log(18.0) - np.log(v_rel(f, b)) - 7.0 * np.log(b.m2))


def psi_acc_model(f, b, rho0_gcm3, y, static_primary=False):
    """Eq. 4.19 in full (as psi_acc_full). With static_primary=True the primary
    accretes at the quasi-spherical rate mdot_max at every frequency, because a
    BHL wake cannot form around a hole whose BHL radius exceeds its own orbit
    (r_a1/r_1 = 2 m1 m^2/m2^3 >= 8 for any binary)."""
    if not static_primary:
        return psi_acc_full(f, b, rho0_gcm3, y)
    x = x_of_f(f, b)
    k1 = 3.0 + 2.0 * b.m1 ** 2 / (b.m * b.mu)
    out = -(75.0 * np.pi * FSTAR / 26624.0) * b.nu ** 0.4 \
        * _dm_prefac(b, y * rho0_gcm3) * k1 * x ** (-13.0 / 3.0)
    fa = b.f_acc(2, y)
    k2 = 3.0 + 2.0 * b.m2 ** 2 / (b.m * b.mu)
    hi = f > fa
    out[hi] += -(25.0 * np.pi / 38912.0) * _dm_prefac(b, rho0_gcm3) \
        * b.m2 ** 3 / (b.mu ** 2 * b.m) * k2 * x[hi] ** (-16.0 / 3.0)
    lo = ~hi
    r = f[lo] / fa
    bracket = 1.0 - r ** (13.0 / 3.0) + (13.0 / 19.0) * r ** (16.0 / 3.0)
    out[lo] += -(75.0 * np.pi * FSTAR / 26624.0) * b.nu ** 0.4 \
        * _dm_prefac(b, y * rho0_gcm3) * k2 * x[lo] ** (-13.0 / 3.0) * bracket
    return out


def model_templates(b, y, static_primary=False):
    """T_rest(f) (halo + accretion on both holes) and T_df(f) at rho0 = 1 g/cm^3
    for density ratio y; the friction window follows from y (Boudon et al. Eq. 4.9)."""
    fp = b.f_df_plus(y)

    def T_rest(ff):
        return psi_halo(ff, b, 1.0) + psi_acc_model(ff, b, 1.0, y, static_primary)

    def T_df(ff):
        return psi_df(ff, b, 1.0, fp)
    return T_rest, T_df


def delta_N(f, b, fun):
    """delta(f) = -Psi_DM''/Psi_N'' for a dark-matter phase function fun(f)."""
    return -f2_d2(fun, f) / psi_newt_f2d2(f, b)


def window_covers_band(b, y):
    fmin, fmax = b.lisa_band()
    return bool(b.nu < 0.16 and b.f_df_minus(y) < fmin and b.f_df_plus(y) > fmax)


def mdot_holes(f, b, rho0_gcm3, y, static_primary=False):
    """Accretion rates [kg/s] of both holes (Boudon Eqs. 2.7-2.8) and flags for
    the supersonic (BHL) branch."""
    rho0 = rho0_gcm3 * GCM3
    cs2 = c ** 2 / y
    vacc = (cs2 * c / (3.0 * FSTAR)) ** (1.0 / 3.0)
    v = v_rel(f, b)
    out = []
    for i, mi in ((1, b.m1), (2, b.m2)):
        vi = v * b.mu / mi
        sup = vi > vacc
        if i == 1 and static_primary:
            sup = np.zeros_like(f, dtype=bool)
        mdot = np.where(sup, 4.0 * np.pi * rho0 * G ** 2 * mi ** 2 / vi ** 3,
                        12.0 * np.pi * FSTAR * rho0 * G ** 2 * mi ** 2 / (cs2 * c))
        out.append((mdot, sup))
    return out


def ecc_pumping_ratio(f, b, rho0_gcm3, y, lam=1.0, static_primary=False):
    """(de/dt)/e from the cloud (Boudon Eqs. 3.28, 3.32: supersonic accretion and
    friction) over |(de/dt)/e| from GW emission (Eq. 3.33), lowest order in e.
    Above 1 the cloud pumps eccentricity faster than GWs damp it, so the
    circular-orbit templates of the source model no longer apply."""
    rho0 = rho0_gcm3 * GCM3
    v = v_rel(f, b)
    acc = np.zeros_like(f)
    for (mdot, sup), mi in zip(mdot_holes(f, b, rho0_gcm3, y, static_primary), (b.m1, b.m2)):
        acc += np.where(sup, 1.5 * mdot * (2.0 / mi - 1.0 / b.m), 0.0)
    cs = c / np.sqrt(y)
    active = (v * b.mu / b.m2 > cs) & (f < b.f_df_plus(y)) & (b.nu < 0.16)
    df = np.where(active, lam * 8.0 * np.pi * G ** 2 * rho0 * b.m2 ** 3
                  * (coulomb_log(f, b, y) + 1.0 / 6.0) / (b.mu ** 2 * v ** 3), 0.0)
    gw = (304.0 / 15.0) * b.nu * v ** 8 / (G * b.m * c ** 5)
    return (acc + df) / gw


def mass_growth(f, b, rho0_gcm3, y, static_primary=False):
    """Fractional mass each hole accretes while the binary sweeps the band."""
    out = []
    for (mdot, _), mi in zip(mdot_holes(f, b, rho0_gcm3, y, static_primary), (b.m1, b.m2)):
        out.append(_trapz(mdot / mi / (fdot_over_f_gw(f, b) * f), f))
    return tuple(out)


def cloud_diagnostics(b, y, rho0_gcm3, f_ref):
    """Self-consistency of the cloud and of the BHL picture (Boudon Sec. II):
    soliton radius and mass, sonic radius r_sg = r_s(m) y and the time c_s needs
    to cross it, and the BHL radius of the primary against its own orbit."""
    rho0 = rho0_gcm3 * GCM3
    a = separation(f_ref, b)
    cs = c / np.sqrt(y)
    R_sol = np.pi * c / np.sqrt(4.0 * np.pi * G * y * rho0)
    M_sol = 4.0 / np.pi * rho0 * R_sol ** 3
    r_sg = 2.0 * G * b.m / c ** 2 * y
    v = v_rel(f_ref, b)
    v1 = v * b.mu / b.m1
    r1 = a * b.m2 / b.m
    ra1 = 2.0 * G * b.m1 / v1 ** 2
    vacc = (cs ** 2 * c / (3.0 * FSTAR)) ** (1.0 / 3.0)
    return dict(cs_over_c=cs / c, a=a, R_sol_over_a=R_sol / a, M_sol_over_m=M_sol / b.m,
                M_sol_Msun=M_sol / Msun, R_sol_AU=R_sol / AU,
                r_sg_over_a=r_sg / a, t_sg_s=r_sg / cs,
                primary_supersonic=bool(v1 > vacc),
                r1_over_rs1=r1 / (2.0 * G * b.m1 / c ** 2), ra1_over_r1=ra1 / r1,
                wake_time_over_period=(ra1 / v1) / (2.0 / f_ref),
                mach2_fref=(v * b.mu / b.m2) / cs)


# ----------------------------------------------------------------------
# F1. The closed-form templates follow from Boudon's force laws
# ----------------------------------------------------------------------
def check_templates_from_force_laws(n=40000, verbose=True):
    """Rebuild Eqs. (12)-(13) by energy balance from the accretion rates (Boudon
    Eqs. 2.7-2.8, 3.26-3.28) and the friction force (Eqs. 2.10, 3.13, 3.16, 3.29),
    and compare with the closed forms. Returns the largest residual relative to
    the template's range, after removing a + b f (absorbed by t_c and Phi_c)."""
    def resid(num, ref, f):
        A = np.vstack([np.ones_like(f), f]).T
        co, *_ = np.linalg.lstsq(A, num - ref, rcond=None)
        return np.abs(num - ref - A @ co).max() / np.ptp(ref)

    rows = []
    for name, m1, m2 in (("IMRI", 1e4, 10.0), ("EMRI", 1e5, 10.0),
                         ("q=15", 1e5, 1e5 / 15), ("MBBH", 1e6, 5e5)):
        b = Binary(m1, m2)
        fmin, fmax = b.lisa_band()
        f = np.logspace(np.log10(fmin), np.log10(fmax), n)
        fg = fdot_over_f_gw(f, b)
        # (df/dt)/f = sum_i mdot_i (3/m_i - 1/m): mass growth + accretion drag
        d = sum(md * (3.0 / mi - 1.0 / b.m) for (md, _), mi in
                zip(mdot_holes(f, b, 1.0, 1e16), (b.m1, b.m2))) / fg
        r_hi = resid(phase_from_delta(f, b, d), psi_acc_high(f, b, 1.0, include=(1, 2)), f)
        d = sum(12.0 * np.pi * FSTAR * GCM3 * G ** 2 * mi ** 2 / c ** 3
                * (3.0 / mi - 1.0 / b.m) for mi in (b.m1, b.m2)) / fg   # y = 1
        r_lo = resid(phase_from_delta(f, b, d), psi_acc_low(f, b, 1.0), f)
        if b.nu < 0.16:
            fp = 10.0 * fmax
            y = b.y_for_fdf_plus(fp)
            v2 = v_rel(f, b) * b.mu / b.m2
            f2 = 8.0 * np.pi * G ** 2 * b.m2 ** 2 * GCM3 / (3.0 * v2 ** 3) * coulomb_log(f, b, y)
            d = 3.0 * (b.m1 * f2 / (b.m2 * b.m)) / fg          # (df/dt)/f = 3 F_df
            r_df = resid(phase_from_delta(f, b, d), psi_df(f, b, 1.0, fp), f)
        else:
            r_df = np.nan
        rows.append((name, r_hi, r_lo, r_df))
    if verbose:
        print("  system   accretion (high f)   accretion (low f)   friction"
              "    [max residual / template range]")
        for name, a1, a2, a3 in rows:
            s3 = "   n/a  " if np.isnan(a3) else f"{a3:.1e}"
            print(f"  {name:6s}        {a1:.1e}              {a2:.1e}         {s3}")
    return rows


# ----------------------------------------------------------------------
# F2. The r^(16/3) and r^(19/3) terms of the friction phase (Boudon et al.
#     Eq. 4.20) are t_c and Phi_c shifts
# ----------------------------------------------------------------------
def check_bracket_terms(verbose=True):
    """x^(-16/3) r^(16/3) is constant and x^(-16/3) r^(19/3) is linear in f, so
    dropping both must leave every marginalized result unchanged."""
    rows = []
    for name, m1, m2, snr in (("IMRI", 1e4, 10.0, 64.0), ("EMRI", 1e5, 10.0, 22.0)):
        b = Binary(m1, m2)
        fmin, fmax = b.lisa_band()
        f = make_fgrid(fmin, fmax)
        fp = 10.0 * fmax
        y = b.y_for_fdf_plus(fp)
        inc = tuple(i for i, fa in ((1, b.f_acc(1, y)), (2, b.f_acc(2, y))) if fa < fmin) or (2,)
        tA = psi_acc_high(f, b, 1.0, include=inc)
        tB = psi_df(f, b, 1.0, fp)
        tB_log = (875.0 * np.pi / 11829248.0) * _dm_prefac(b, 1.0) * b.m2 ** 3 \
            / (b.mu ** 2 * b.m) * x_of_f(f, b) ** (-16.0 / 3.0) \
            * (1.0 + (304.0 / 105.0) * np.log(f / fp))
        base = list(binary_param_derivs(b, f))
        _, s1, c1, _ = invert_fisher(fisher(base + [tA, tB], f, snr))
        _, s2, c2, _ = invert_fisher(fisher(base + [tA, tB_log], f, snr))
        rows.append((name, c1[4, 5], c2[4, 5], s1[5], s2[5]))
        if verbose:
            print(f"  {name}: r_AB full bracket {c1[4, 5]:+.8f}, log term only {c2[4, 5]:+.8f};"
                  f"  sigma(rho_B) {s1[5]:.6e} vs {s2[5]:.6e}")
    return rows


# ----------------------------------------------------------------------
# F3. One configuration, with every diagnostic the paper's Secs. 4.8-4.10 need
# ----------------------------------------------------------------------
def _exact_phase_total(f, m1, m2, rho0, lam, y, static_primary=False):
    """Vacuum (1PN) + linear DM phase + second-order (resummed) correction."""
    b = Binary(m1, m2)
    Tr, Td = model_templates(b, y, static_primary)

    def dm_fun(ff):
        return rho0 * (Tr(ff) + lam * Td(ff))
    return psi_vacuum(f, b) + dm_fun(f) + second_order_phase(f, b, delta_N(f, b, dm_fun))


def _exact_fisher(f, m1, m2, rho0, lam, y, snr, static_primary=False, eps=1e-6, h=1e-4):
    def P(a1, a2, r, l):
        return _exact_phase_total(f, a1, a2, r, l, y, static_primary)
    der = [2.0 * np.pi * f, -np.ones_like(f),
           (P(m1 * (1 + eps), m2, rho0, lam) - P(m1 * (1 - eps), m2, rho0, lam)) / (2 * eps),
           (P(m1, m2 * (1 + eps), rho0, lam) - P(m1, m2 * (1 - eps), rho0, lam)) / (2 * eps),
           (P(m1, m2, rho0 * (1 + h), lam) - P(m1, m2, rho0 * (1 - h), lam)) / (2 * h * rho0),
           (P(m1, m2, rho0, lam + h) - P(m1, m2, rho0, lam - h)) / (2 * h)]
    return fisher(der, f, snr)


def _bias_in_sigma(der, dpsi, f, snr):
    """Cutler & Vallisneri (2007) bias from an unmodelled phase dpsi:
    Delta theta = Sigma . snr^2 <d_i Psi, dpsi>_w, in units of each sigma."""
    Sig, sig, _, _ = invert_fisher(fisher(der, f, snr))
    W = _trap_weights(f)
    bv = np.array([snr ** 2 * np.sum(W * d * dpsi) for d in der])
    return (Sig @ bv) / sig


def fisher_validity(f, snr, others, t_lam):
    """phi_NL: fraction of the Fisher information on lambda contributed by
    frequencies where the non-absorbable part D of the friction phase exceeds
    1 rad at sigma(lambda) = 1 (D = linear prediction of the residual a
    no-friction fit leaves). If phi_NL is not small, the quadratic approximation
    overestimates the information on friction; F4 checks this against the
    exact likelihood."""
    W = _trap_weights(f)
    sw = np.sqrt(W)
    A = np.column_stack([o * sw for o in others])
    A = A / np.linalg.norm(A, axis=0)
    coef, *_ = np.linalg.lstsq(A, t_lam * sw, rcond=None)
    D = t_lam - (A @ coef) / sw
    info = W * D ** 2
    return float(np.sum(info[np.abs(D) > 1.0]) / np.sum(info)), float(np.abs(D).max())


def analyse_configuration(m1, m2, snr, y, n=12000, static_primary=False,
                          exact=True, kappa=1.0):
    """Thresholds, validity and biases for one binary, SNR and density ratio y.
    exact=True also iterates the resummed-phase Fisher to sigma(lambda) = 1."""
    b = Binary(m1, m2)
    fmin, fmax = b.lisa_band()
    f = np.logspace(np.log10(fmin), np.log10(fmax), n)
    Tr, Td = model_templates(b, y, static_primary)
    tr, td = Tr(f), Td(f)
    base = list(binary_param_derivs(b, f))
    _, s5, _, _ = invert_fisher(fisher(base + [tr + td], f, snr))
    rho_det = s5[4]
    _, s6, c6, cond = invert_fisher(fisher(base + [tr + td, td], f, snr))
    rho_test = s6[5]
    d1 = delta_N(f, b, lambda ff: Tr(ff) + Td(ff))       # delta per unit density
    dmax1 = np.abs(d1).max()
    phi_nl, Dmax = fisher_validity(f, snr, base + [tr + td], rho_test * td)
    der = base + [tr + td, rho_test * td]
    bias2 = _bias_in_sigma(der, second_order_phase(f, b, rho_test * d1), f, snr)[5]
    d_rest = rho_test * delta_N(f, b, Tr)
    dpsi_pn = phase_from_delta(f, b, kappa * (v_rel(f, b) / c) ** 2 * d_rest)
    bias_pn = _bias_in_sigma(der, dpsi_pn, f, snr)[5]
    out = dict(m1=m1, m2=m2, q=m1 / m2, snr=snr, y=y, fmin=fmin, fmax=fmax,
               R=b.f_df_plus(y) / fmax, window_covers_band=window_covers_band(b, y),
               lnL_fmax=float(coulomb_log(fmax, b, y)), lnL_fmin=float(coulomb_log(fmin, b, y)),
               rho_det=rho_det, rho_test=rho_test, corr_rho_lam=c6[4, 5], cond=cond,
               rho_valid01=0.1 / dmax1, rho_valid1=1.0 / dmax1,
               dmax_at_test=rho_test * dmax1, share_fmin=abs(td[0] / tr[0]),
               phi_nl=phi_nl, Dmax=Dmax, fisher_valid=bool(phi_nl < 0.1),
               bias_d2=bias2, bias_pn=bias_pn,
               rho_test_exact=np.nan, exact_converged=False, dmax_at_test_exact=np.nan)
    rho_ref = rho_test
    if exact and out["dmax_at_test"] < 3.0:
        rho = rho_test
        try:
            for _ in range(40):
                _, se, _, _ = invert_fisher(_exact_fisher(f, m1, m2, rho, 1.0, y, snr,
                                                          static_primary))
                if not np.isfinite(se[5]):
                    break
                if abs(se[5] - 1.0) < 1e-3:
                    out.update(rho_test_exact=rho, exact_converged=True,
                               dmax_at_test_exact=rho * dmax1)
                    rho_ref = rho
                    break
                rho *= se[5]
        except np.linalg.LinAlgError:
            pass
    out["ecc_ratio_at_test"] = float(ecc_pumping_ratio(f, b, rho_ref, y, 1.0, static_primary).max())
    dm1, dm2 = mass_growth(f, b, rho_ref, y, static_primary)
    out.update(dm1_over_m1=dm1, dm2_over_m2=dm2)
    for lab, rho in (("det", rho_det), ("test", rho_ref)):
        cd = cloud_diagnostics(b, y, rho, fmin)
        for key in ("M_sol_over_m", "R_sol_over_a", "M_sol_Msun", "R_sol_AU"):
            out[f"{key}_{lab}"] = cd[key]
    cd = cloud_diagnostics(b, y, rho_ref, fmin)
    for key in ("cs_over_c", "r_sg_over_a", "t_sg_s", "primary_supersonic",
                "r1_over_rs1", "ra1_over_r1", "wake_time_over_period"):
        out[key] = cd[key]
    out["mach2_fmin"] = cd["mach2_fref"]
    dref = out["dmax_at_test_exact"] if out["exact_converged"] else out["dmax_at_test"]
    inside = dref < 1.0 and out["ecc_ratio_at_test"] < 1.0 and max(dm1, dm2) < 0.1
    cloud_ok = out["M_sol_over_m_test"] > 1.0 and out["R_sol_over_a_test"] > 10.0
    common = (out["window_covers_band"] and out["fisher_valid"] and inside and cloud_ok
              and abs(bias_pn) < 1.0)
    out.update(inside_model_domain=bool(inside), cloud_self_consistent=bool(cloud_ok),
               attributable_linear=bool(common and abs(bias2) < 1.0),
               attributable_resummed=bool(common))
    return out


def configuration_for_R(m1, m2, snr, R, **kw):
    b = Binary(m1, m2)
    return analyse_configuration(m1, m2, snr, b.y_for_fdf_plus(R * b.lisa_band()[1]), **kw)


BENCHMARKS = [("IMRI, f_df+ = 10 f_max", 1e4, 10.0, 64.0, 10.0, False),
              ("EMRI, f_df+ = 10 f_max", 1e5, 10.0, 22.0, 10.0, False),
              ("EMRI, static primary", 1e5, 10.0, 22.0, 10.0, True),
              ("q = 15, m1 = 1e5, f_df+ = 10 f_max", 1e5, 1e5 / 15, 30.0, 10.0, False),
              ("q = 20, m1 = 1e4, f_df+ = 10 f_max", 1e4, 1e4 / 20, 30.0, 10.0, False),
              ("IMRI, f_df+ = 1e13 f_max (c_s = 0.05c)", 1e4, 10.0, 64.0, 1e13, False)]


def benchmark_diagnostics(verbose=True):
    rows = []
    for name, m1, m2, snr, R, st in BENCHMARKS:
        r = configuration_for_R(m1, m2, snr, R, static_primary=st)
        r["name"] = name
        rows.append(r)
    if verbose:
        for r in rows:
            print(f"\n  {r['name']}  (y = {r['y']:.2e}, c_s/c = {r['cs_over_c']:.1e})")
            print(f"    ln Lambda over band     : {r['lnL_fmax']:.2f} (f_max) to {r['lnL_fmin']:.2f} (f_min)")
            print(f"    rho_det, rho_test       : {r['rho_det']:.2e}, {r['rho_test']:.2e} g/cm^3;"
                  f" resummed rho_test {r['rho_test_exact']:.2e}")
            print(f"    friction share at f_min : {r['share_fmin']:.1e};  max|delta| at rho_test "
                  f"{r['dmax_at_test']:.2e}")
            print(f"    Fisher validity phi_NL  : {r['phi_nl']:.2f} (max|D| = {r['Dmax']:.1f} rad)")
            print(f"    bias on lambda          : O(delta^2) {r['bias_d2']:+.2e} sigma, "
                  f"1PN of dominant channel {r['bias_pn']:+.2e} sigma")
            print(f"    source-model validity   : e-pumping/GW {r['ecc_ratio_at_test']:.1e}, "
                  f"dm1/m1 {r['dm1_over_m1']:.1e}")
            print(f"    cloud at rho_det        : M_sol/m {r['M_sol_over_m_det']:.1e}, "
                  f"R_sol/a {r['R_sol_over_a_det']:.1e}")
            print(f"    cloud at rho_test       : M_sol/m {r['M_sol_over_m_test']:.1e}, "
                  f"R_sol/a {r['R_sol_over_a_test']:.1e}  (M_sol = {r['M_sol_Msun_test']:.1e} Msun,"
                  f" R_sol = {r['R_sol_AU_test']:.1e} AU)")
            print(f"    sonic radius            : r_sg/a {r['r_sg_over_a']:.1e}, crossing time "
                  f"{r['t_sg_s']:.1e} s")
            print(f"    primary                 : {'supersonic' if r['primary_supersonic'] else 'subsonic'}"
                  f" branch; BHL radius / own orbit {r['ra1_over_r1']:.1e}; orbit / horizon "
                  f"{r['r1_over_rs1']:.1e}")
            print(f"    attributable            : linear templates {r['attributable_linear']}, "
                  f"resummed phase {r['attributable_resummed']}")
    return rows


# ----------------------------------------------------------------------
# F4. Exact profile likelihood for the friction test
# ----------------------------------------------------------------------
def profile_no_friction(m1, m2, snr, y, rho_inj, n=4000, starts=None, seed=0):
    """Data: noise-free signal with lambda = 1 at rho_inj. Model: lambda = 0.
    Returns min over (t_c, Phi_c, ln m1, ln m2, rho0) of -ln L, with ln L the
    exact phase-only likelihood of the paper (Sec. "Beyond the Fisher
    approximation"); twice this is the likelihood-ratio
    statistic for friction. The Fisher prediction is (rho_inj/rho_test)^2/2."""
    from scipy.optimize import minimize
    starts = PROFILE_STARTS if starts is None else starts
    b0 = Binary(m1, m2)
    fmin, fmax = b0.lisa_band()
    f = make_fgrid(fmin, fmax, n)
    W = _trap_weights(f)

    def psi(th):
        tc, phic, lm1, lm2, rho, lam = th
        b = Binary(np.exp(lm1) / Msun, np.exp(lm2) / Msun)
        Tr, Td = model_templates(b, y)
        return 2 * np.pi * f * tc - phic + psi_vacuum(f, b) + rho * (Tr(f) + lam * Td(f))

    th0 = np.array([0.0, 0.0, np.log(b0.m1), np.log(b0.m2), rho_inj, 1.0])
    p_inj = psi(th0)

    def nll(th5):
        return snr ** 2 * (1.0 - np.sum(W * np.cos(psi(np.r_[th5, 0.0]) - p_inj)))
    Tr, Td = model_templates(b0, y)
    der = list(binary_param_derivs(b0, f)) + [Tr(f)]
    G5 = fisher(der, f, snr)
    bvec = np.array([snr ** 2 * np.sum(W * d * rho_inj * Td(f)) for d in der])
    start = th0[:5] + np.linalg.solve(G5, bvec)
    _, s5, _, _ = invert_fisher(G5)
    best, zbest = np.inf, np.zeros(5)
    for k in range(starts):
        z0 = np.zeros(5) if k == 0 else np.random.default_rng(seed + k).normal(0, 0.5, 5)

        def obj(z):
            return nll(start + s5 * z)
        r = minimize(obj, z0, method="Nelder-Mead",
                     options=dict(maxiter=6000, xatol=1e-6, fatol=1e-6))
        r = minimize(obj, r.x, method="Powell",
                     options=dict(maxiter=20000, xtol=1e-7, ftol=1e-9))
        if r.fun < best:
            best, zbest = r.fun, r.x
    # residual of the best no-friction fit, on a fine grid
    f_fine = make_fgrid(fmin, fmax, 64000)
    W_fine = _trap_weights(f_fine)
    f_save = f
    f = f_fine
    res = psi(np.r_[start + s5 * zbest, 0.0]) - psi(th0)
    f = f_save
    wrapped = np.angle(np.exp(1j * res) / np.sum(W_fine * np.exp(1j * res)))
    return dict(nll=best, max_residual=float(np.abs(res - np.sum(W_fine * res)).max()),
                snr2_fraction_wrapped_gt1=float(np.sum(W_fine[np.abs(wrapped) > 1.0])))


EXACT_CASES = [("q = 11, m1 = 1e5, SNR 30, f_df+ = 10 f_max", 1e5, 1e5 / 11, 30.0, 10.0),
               ("q = 15, m1 = 1e5, SNR 30, f_df+ = 10 f_max", 1e5, 1e5 / 15, 30.0, 10.0),
               ("q = 20, m1 = 1e4, SNR 30, f_df+ = 10 f_max", 1e4, 1e4 / 20, 30.0, 10.0),
               ("IMRI, SNR 64, f_df+ = 1e13 f_max", 1e4, 10.0, 64.0, 1e13)]


def exact_likelihood_checks(s_values=(1.0, 2.0, 4.0), verbose=True):
    rows = []
    for name, m1, m2, snr, R in EXACT_CASES:
        r = configuration_for_R(m1, m2, snr, R, exact=False)
        prof = [profile_no_friction(m1, m2, snr, r["y"], s * r["rho_test"]) for s in s_values]
        rows.append(dict(name=name, phi_nl=r["phi_nl"], Dmax=r["Dmax"], rho_test=r["rho_test"],
                         s=list(s_values), exact=[p["nll"] for p in prof],
                         max_residual=[p["max_residual"] for p in prof],
                         frac_wrapped=[p["snr2_fraction_wrapped_gt1"] for p in prof],
                         fisher=[0.5 * s ** 2 for s in s_values]))
        if verbose:
            print(f"  {name}: phi_NL = {r['phi_nl']:.2f}")
            for s, p in zip(s_values, prof):
                print(f"     rho0 = {s:g} rho_test: -ln L(no friction) exact {p['nll']:.2f} vs Fisher "
                      f"{0.5 * s ** 2:.2f};  best no-friction fit leaves max |residual| "
                      f"{p['max_residual']:.1f} rad, rho^2 fraction with |residual| > 1 rad "
                      f"{p['snr2_fraction_wrapped_gt1']:.1e}")
    return rows


# ----------------------------------------------------------------------
# F5. Mass-ratio window with the full criteria
# ----------------------------------------------------------------------
def _qrange(qs, mask):
    qs = np.asarray(qs)[np.asarray(mask, dtype=bool)]
    if len(qs) == 0:
        return "none"
    return f"{qs.min():.0f}-{qs.max():.0f}" if qs.min() != qs.max() else f"{qs.min():.0f}"


def scan_window_v2(m1, snr, R, qgrid=np.arange(6, 61, 1.0)):
    rows = []
    for q in qgrid:
        b = Binary(m1, m1 / q)
        fmin, fmax = b.lisa_band()
        if fmax <= 1.5 * fmin:
            continue
        y = b.y_for_fdf_plus(R * fmax)
        if not window_covers_band(b, y):
            continue
        r = analyse_configuration(m1, m1 / q, snr, y, n=8000, exact=False)
        rows.append(r)
    return rows


def table8_v2(verbose=True):
    out = []
    for (m1, snr, R) in WINDOW_CASES:
        rows = scan_window_v2(m1, snr, R)
        qs = [r["q"] for r in rows]
        summ = dict(m1=m1, snr=snr, R=R, rows=rows,
                    q_open=min(qs) if qs else None,
                    paper=_qrange(qs, [r["rho_test"] < r["rho_valid01"] for r in rows]),
                    fisher_valid=_qrange(qs, [r["fisher_valid"] for r in rows]),
                    linear=_qrange(qs, [r["attributable_linear"] for r in rows]),
                    resummed=_qrange(qs, [r["attributable_resummed"] for r in rows]))
        out.append(summ)
    if verbose:
        print("     m1    SNR  f_df+/fmax | opens | paper |d|<0.1 | Fisher valid | "
              "attributable (linear) | attributable (resummed)")
        for s in out:
            qo = "none" if s["q_open"] is None else f"{s['q_open']:.0f}"
            print(f"   {s['m1']:6.0e}  {s['snr']:4.0f}  {s['R']:6.0f}    | {qo:>5s} | "
                  f"{s['paper']:>12s} | {s['fisher_valid']:>12s} | {s['linear']:>21s} | "
                  f"{s['resummed']:>23s}")
    return out


# ----------------------------------------------------------------------
# F6. Microphysics scan over the whole allowed range of y
# ----------------------------------------------------------------------
def y_range_window(b):
    """y for which the friction window covers the band: f_df^-(y) < f_min
    (secondary supersonic at f_min) and f_df^+(y) > f_max; and y >= 1."""
    fmin, fmax = b.lisa_band()
    y_lo = (c ** 3 * b.m2 ** 3 / (np.pi * G * b.m * b.mu ** 3 * fmin)) ** (2.0 / 3.0)
    return max(y_lo, 1.0), b.y_for_fdf_plus(fmax)


MICRO_CASES = [("IMRI 1e4+10, SNR 64", 1e4, 10.0, 64.0),
               ("EMRI 1e5+10, SNR 22", 1e5, 10.0, 22.0),
               ("q = 15, m1 = 1e5, SNR 30", 1e5, 1e5 / 15, 30.0)]
MICRO_LABELS = {"IMRI 1e4+10, SNR 64": r"IMRI, $10^4+10\,M_\odot$, $\varrho=64$",
                "EMRI 1e5+10, SNR 22": r"EMRI, $10^5+10\,M_\odot$, $\varrho=22$",
                "q = 15, m1 = 1e5, SNR 30": r"$q=15$, $m_1=10^5\,M_\odot$, $\varrho=30$"}


def scan_microphysics(n_y=20, verbose=True):
    allrows = []
    for name, m1, m2, snr in MICRO_CASES:
        b = Binary(m1, m2)
        y_lo, y_hi = y_range_window(b)
        rows = []
        for y in np.logspace(np.log10(y_lo) + 0.02, np.log10(y_hi) - 0.02, n_y)[::-1]:
            r = analyse_configuration(m1, m2, snr, y, n=8000, exact=False)
            r["name"] = name
            rows.append(r)
        allrows += rows
        if verbose:
            print(f"\n  {name}: window covers the band for y = {y_lo:.2e} ... {y_hi:.2e}")
            print("     c_s/c    lnL(fmin)  rho_test/rho_det  share(fmin)  phi_NL  "
                  "bias d^2  bias 1PN  M_sol/m  attributable (lin / resummed)")
            for r in rows:
                print(f"    {r['cs_over_c']:8.1e}   {r['lnL_fmin']:5.2f}      {r['rho_test'] / r['rho_det']:8.1e}"
                      f"       {r['share_fmin']:8.1e}    {r['phi_nl']:4.2f}   {r['bias_d2']:+8.1e} "
                      f"{r['bias_pn']:+8.1e}  {r['M_sol_over_m_test']:7.0e}     "
                      f"{'Y' if r['attributable_linear'] else '.'} / "
                      f"{'Y' if r['attributable_resummed'] else '.'}")
    return allrows


# ----------------------------------------------------------------------
# F7. Attributability map in the (q, c_s) plane
# ----------------------------------------------------------------------
def attributability_map(m1, snr=30.0, nq=None, ncs=None):
    nq = MAP_RES if nq is None else nq
    ncs = MAP_RES if ncs is None else ncs
    qs = np.logspace(np.log10(3.0), 4.0, nq)
    css = np.logspace(-8.0, np.log10(0.3), ncs)
    cat = np.zeros((ncs, nq), dtype=int)       # 0 no friction in band, 1 not attributable,
    rho_t = np.full((ncs, nq), np.nan)         # 2 resummed phase only, 3 linear templates
    lnl = np.full((ncs, nq), np.nan)
    for j, q in enumerate(qs):
        b = Binary(m1, m1 / q)
        fmin, fmax = b.lisa_band()
        if fmax <= 1.5 * fmin:
            continue
        for i, cs in enumerate(css):
            y = 1.0 / cs ** 2
            if not window_covers_band(b, y):
                continue
            r = analyse_configuration(m1, m1 / q, snr, y, n=6000, exact=False)
            cat[i, j] = 3 if r["attributable_linear"] else (2 if r["attributable_resummed"] else 1)
            rho_t[i, j] = r["rho_test"]
            lnl[i, j] = r["lnL_fmin"]
    return dict(m1=m1, snr=snr, q=qs, cs=css, cat=cat, rho_test=rho_t, lnL=lnl)


# ----------------------------------------------------------------------
# F8. Accretion drag and friction differ only through ln Lambda
# ----------------------------------------------------------------------
def attribution_penalty(base, tA, tB, f):
    """sigma_joint/sigma_single of amplitude B, = 1/sqrt(1 - r_AB^2), from weighted
    projections; stable even when the Fisher matrix is singular."""
    sw = np.sqrt(_trap_weights(f))

    def resid(cols, t):
        A = np.column_stack([cc * sw for cc in cols])
        A = A / np.linalg.norm(A, axis=0)
        coef, *_ = np.linalg.lstsq(A, t * sw, rcond=None)
        return np.linalg.norm(t * sw - A @ coef)
    return resid(base, tB) / max(resid(base + [tA], tB), 1e-300)


def generic_degeneracy(m1=1e5, m2=10.0, gammas=(0.0, 1.0, 1.5, 2.0, 7.0 / 3.0),
                       n=8000, verbose=True):
    """Secondary moving supersonically through a fluid-like medium rho ~ r^-gamma.
    BHL accretion (mass growth + drag): (df/dt)/f = mdot2 (3/m2 - 1/m),
    mdot2 = 4 pi rho G^2 m2^2 / v2^3. Friction F = 4 pi rho G^2 m2^2 lnL / v2^2:
    (df/dt)/f = 3 m1 f2/(m2 m), f2 = F/v2 (the notation of Boudon et al. Eqs. 3.13,
    3.29). Both scale as rho(a)/v^3, so the two templates differ only through the
    frequency dependence of ln Lambda. The penalty is a ratio of projections and
    does not depend on the normalization of either template."""
    b = Binary(m1, m2)
    fmin, fmax = b.lisa_band()
    f = np.logspace(np.log10(fmin), np.log10(fmax), n)
    base = list(binary_param_derivs(b, f))
    a = separation(f, b)
    v2 = v_rel(f, b) * b.mu / b.m2
    fg = fdot_over_f_gw(f, b)
    presc = {"b_max = separation": np.log(a * v2 ** 2 / (G * b.m2)),
             "b_max = fixed (1e3 a_max)": np.log(1.0e3 * a.max() * v2 ** 2 / (G * b.m2))}
    rows = []
    for gam in gammas:
        rho = (a / a.max()) ** (-gam)
        tA = phase_from_delta(f, b, 4.0 * np.pi * rho * G ** 2 * b.m2 ** 2 / v2 ** 3
                              * (3.0 / b.m2 - 1.0 / b.m) / fg)
        for lab, lnL in presc.items():
            f2 = 4.0 * np.pi * G ** 2 * b.m2 ** 2 * rho * lnL / v2 ** 3
            tB = phase_from_delta(f, b, 3.0 * (b.m1 * f2 / (b.m2 * b.m)) / fg)
            rows.append((gam, lab, attribution_penalty(base, tA, tB, f)))
    tA = psi_acc_high(f, b, 1.0, include=(2,))
    tB = psi_df(f, b, 1.0, 10.0 * fmax)
    rows.append((0.0, "SI scalar cloud (Boudon Eq. 4.20)", attribution_penalty(base, tA, tB, f)))
    if verbose:
        print("  slope gamma   ln Lambda prescription           attribution penalty")
        for gam, lab, pen in rows:
            s = f"{pen:10.1f}" if pen < 1e5 else "  singular"
            print(f"     {gam:4.2f}       {lab:30s}  {s}")
    return rows


# ----------------------------------------------------------------------
# F9. Vacuum-waveform robustness: 3.5PN TaylorF2 and aligned spins
# ----------------------------------------------------------------------
EULER_GAMMA = 0.5772156649015329


def psi_taylorf2(f, b, beta=0.0, sigma=0.0, order=7):
    """TaylorF2 phase (non-spinning through 3.5PN, e.g. Buonanno et al. 2009),
    with spin-orbit beta (1.5PN) and spin-spin sigma (2PN) as in Poisson & Will
    1995 and Berti, Buonanno & Will 2005. order=2 reproduces psi_vacuum exactly."""
    v = (np.pi * G * b.m * f / c ** 3) ** (1.0 / 3.0)
    nu = b.nu
    phi = [1.0, 0.0,
           3715.0 / 756.0 + 55.0 * nu / 9.0,
           -16.0 * np.pi + 4.0 * beta,
           15293365.0 / 508032.0 + 27145.0 * nu / 504.0 + 3085.0 * nu ** 2 / 72.0 - 10.0 * sigma,
           np.pi * (38645.0 / 756.0 - 65.0 * nu / 9.0) * (1.0 + 3.0 * np.log(v * np.sqrt(6.0))),
           (11583231236531.0 / 4694215680.0 - 640.0 * np.pi ** 2 / 3.0 - 6848.0 * EULER_GAMMA / 21.0
            - 6848.0 / 21.0 * np.log(4.0 * v)
            + (-15737765635.0 / 3048192.0 + 2255.0 * np.pi ** 2 / 12.0) * nu
            + 76055.0 * nu ** 2 / 1728.0 - 127825.0 * nu ** 3 / 1296.0),
           np.pi * (77096675.0 / 254016.0 + 378515.0 * nu / 1512.0 - 74045.0 * nu ** 2 / 756.0)]
    return 3.0 / (128.0 * nu * v ** 5) * sum(phi[k] * v ** k for k in range(order + 1))


def _vacuum_derivs(b, f, model):
    """(t_c, Phi_c, ln m1, ln m2 [, beta, sigma]) derivatives and Gaussian prior
    precisions (|beta| < 9.4, |sigma| < 2.5 as in Berti et al. 2005)."""
    if model == "1PN":
        return list(binary_param_derivs(b, f)), [0.0] * 4
    eps = 1e-6
    m1, m2 = b.m1 / Msun, b.m2 / Msun
    out = [2.0 * np.pi * f, -np.ones_like(f)]
    for which in ("m1", "m2"):
        bp = Binary(m1 * (1 + eps), m2) if which == "m1" else Binary(m1, m2 * (1 + eps))
        bm = Binary(m1 * (1 - eps), m2) if which == "m1" else Binary(m1, m2 * (1 - eps))
        out.append((psi_taylorf2(f, bp) - psi_taylorf2(f, bm)) / (2 * eps))
    prior = [0.0] * 4
    if model == "3.5PN+spin":
        v = (np.pi * G * b.m * f / c ** 3) ** (1.0 / 3.0)
        pref = 3.0 / (128.0 * b.nu * v ** 5)
        out += [pref * 4.0 * v ** 3, pref * (-10.0) * v ** 4]
        prior += [1.0 / 9.4 ** 2, 1.0 / 2.5 ** 2]
    return out, prior


def _fisher_prior(derivs, prior, f, snr):
    Gam = fisher(derivs, f, snr)
    for i, p in enumerate(prior):
        Gam[i, i] += p
    return Gam


def pn_robustness(verbose=True):
    rows = []
    cases = [("IMRI, f_df+ = 10 f_max", 1e4, 10.0, 64.0, 10.0),
             ("EMRI, f_df+ = 10 f_max", 1e5, 10.0, 22.0, 10.0),
             ("q = 15, m1 = 1e5, f_df+ = 10 f_max", 1e5, 1e5 / 15, 30.0, 10.0),
             ("q = 20, m1 = 1e4, f_df+ = 10 f_max", 1e4, 1e4 / 20, 30.0, 10.0),
             ("IMRI, f_df+ = 1e13 f_max", 1e4, 10.0, 64.0, 1e13)]
    for name, m1, m2, snr, R in cases:
        b = Binary(m1, m2)
        fmin, fmax = b.lisa_band()
        f = make_fgrid(fmin, fmax)
        y = b.y_for_fdf_plus(R * fmax)
        inc = tuple(i for i, fa in ((1, b.f_acc(1, y)), (2, b.f_acc(2, y))) if fa < fmin) or (2,)
        tA = psi_acc_high(f, b, 1.0, include=inc)
        Tr, Td = model_templates(b, y)
        tr, td = Tr(f), Td(f)
        for model in ("1PN", "3.5PN", "3.5PN+spin"):
            base, prior = _vacuum_derivs(b, f, model)
            k = len(base)
            _, _, cAB, _ = invert_fisher(_fisher_prior(base + [tA, td], prior + [0, 0], f, snr))
            _, s6, _, _ = invert_fisher(_fisher_prior(base + [tr + td, td], prior + [0, 0], f, snr))
            rows.append((name, model, cAB[k, k + 1], s6[k + 1]))
    if verbose:
        print("  configuration                          vacuum model    r_AB         rho_test")
        for name, model, r, rt in rows:
            print(f"  {name:38s} {model:12s}  {r:+.6f}    {rt:.3e}")
    return rows


# ----------------------------------------------------------------------
# F10. Bayes factor; optional MCMC with physical priors
# ----------------------------------------------------------------------
def lnB_friction(s, lam_max=3.0):
    """Laplace approximation to ln B (friction vs none) for lambda_true = 1
    measured with sigma(lambda) = 1/s and a uniform prior on [0, lam_max].
    Valid only where the Fisher approximation is (phi_NL small)."""
    from math import erf, sqrt, pi, log
    Phi = lambda z: 0.5 * (1.0 + erf(z / sqrt(2.0)))
    sig = 1.0 / s
    return 0.5 * s ** 2 + log(sqrt(2.0 * pi) * sig / lam_max
                             * (Phi((lam_max - 1.0) / sig) - Phi(-1.0 / sig)))


def s_for_lnB(target=5.0, lam_max=3.0):
    lo, hi = 0.5, 20.0
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if lnB_friction(mid, lam_max) < target else (lo, mid)
    return 0.5 * (lo + hi)


def run_mcmc_physical(name, m1, m2, snr, y, s_inj=2.0, lam_max=3.0, n_grid=4000,
                      nwalkers=32, nsteps=4000, burn=1000, seed=2, verbose=True):
    """Exact phase-only likelihood for the consistency-test model, injected at
    rho0 = s_inj rho_test with lambda = 1; priors rho0 > 0 and 0 <= lambda <= lam_max."""
    import emcee
    b0 = Binary(m1, m2)
    fmin, fmax = b0.lisa_band()
    f = make_fgrid(fmin, fmax, n_grid)
    W = _trap_weights(f)
    Tr, Td = model_templates(b0, y)
    base = list(binary_param_derivs(b0, f))
    _, s6, _, _ = invert_fisher(fisher(base + [Tr(f) + Td(f), Td(f)], f, snr))
    rho_inj = s_inj * s6[5]

    def psi(th):
        tc, phic, lm1, lm2, rho, lam = th
        b = Binary(np.exp(lm1) / Msun, np.exp(lm2) / Msun)
        trb, tdb = model_templates(b, y)
        return 2 * np.pi * f * tc - phic + psi_vacuum(f, b) + rho * (trb(f) + lam * tdb(f))

    theta0 = np.array([0.0, 0.0, np.log(b0.m1), np.log(b0.m2), rho_inj, 1.0])
    psi0 = psi(theta0)

    def lnpost(th):
        if th[3] > th[2] or th[4] <= 0 or not (0.0 <= th[5] <= lam_max):
            return -np.inf
        return -snr ** 2 * (1.0 - np.sum(W * np.cos(psi(th) - psi0)))
    _, sig, corr, _ = invert_fisher(fisher(base + [Tr(f) + Td(f), rho_inj * Td(f)], f, snr))
    ev, V = np.linalg.eigh(corr)
    L = np.diag(sig) @ V @ np.diag(np.sqrt(np.clip(ev, 0, None)))
    rng = np.random.default_rng(seed)
    p0 = 0.1 * rng.standard_normal((nwalkers, 6))
    np.random.seed(seed)
    sampler = emcee.EnsembleSampler(nwalkers, 6, lambda z: lnpost(theta0 + L @ z))
    sampler.run_mcmc(p0, nsteps, progress=False)
    th = theta0 + sampler.get_chain(discard=burn, flat=True) @ L.T
    out = dict(name=name, s_inj=s_inj, sig_lam_fisher=sig[5], lam_mean=th[:, 5].mean(),
               lam_std=th[:, 5].std(), prior_std=lam_max / np.sqrt(12.0),
               acc=float(np.mean(sampler.acceptance_fraction)))
    if verbose:
        print(f"  {name}: inject rho0 = {s_inj:g} rho_test;  sigma(lambda): Fisher {sig[5]:.3f}, "
              f"MCMC {out['lam_std']:.3f} (prior alone {out['prior_std']:.3f}); "
              f"mean {out['lam_mean']:.2f}; acceptance {out['acc']:.2f}")
    return out


# ----------------------------------------------------------------------
# F11. MBBH conventions behind the Table IV mismatch
# ----------------------------------------------------------------------
def mbbh_conventions(verbose=True):
    m1, m2, snr = 1e6, 5e5, 3e4
    b = Binary(m1, m2)

    def thr(fmin=None, fmax=None, Tobs=4.0, noconf=False):
        lo = max(2e-5, b.f_obs(Tobs * YR)) if fmin is None else fmin
        hi = min(1.0, b.f_gamma()) if fmax is None else fmax
        f = make_fgrid(lo, hi)
        T = psi_halo(f, b, 1.0) + psi_acc_full(f, b, 1.0, 1e16)
        derivs = list(binary_param_derivs(b, f)) + [T]
        if noconf:
            w = f ** (-7.0 / 3.0) / (Sn_LISA(f) - S_conf(f))
            norm = _trapz(w, f)
            Gam = np.array([[snr ** 2 * _trapz(w * di * dj, f) / norm for dj in derivs]
                            for di in derivs])
        else:
            Gam = fisher(derivs, f, snr)
        return invert_fisher(Gam)[1][4]
    rows = [("paper (4 yr, f_max = f_gamma, with confusion)", thr()),
            ("f_max = f_ISCO", thr(fmax=b.f_isco())),
            ("no galactic confusion", thr(noconf=True)),
            ("T_obs = 2 yr", thr(Tobs=2.0)),
            ("T_obs = 1 yr", thr(Tobs=1.0))]
    if verbose:
        for lab, v in rows:
            print(f"  {lab:46s}: rho0* = {v:.2e} g/cm^3  (ratio to Boudon et al. {v / 8e-13:.2f})")
    return rows


# ----------------------------------------------------------------------
# F12. Driver and CSV output for Part F
# ----------------------------------------------------------------------
def _write_rows(path, rows, keys):
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(keys)
        for r in rows:
            w.writerow([r.get(k, "") for k in keys])


CONFIG_KEYS = ["name", "m1", "m2", "q", "snr", "y", "R", "cs_over_c", "window_covers_band",
               "lnL_fmax", "lnL_fmin", "rho_det", "rho_test", "rho_test_exact", "rho_valid01",
               "rho_valid1", "dmax_at_test", "share_fmin", "phi_nl", "Dmax", "fisher_valid",
               "bias_d2", "bias_pn", "ecc_ratio_at_test", "dm1_over_m1", "dm2_over_m2",
               "M_sol_over_m_det", "R_sol_over_a_det", "M_sol_over_m_test", "R_sol_over_a_test",
               "M_sol_Msun_test", "R_sol_AU_test", "r_sg_over_a", "t_sg_s", "primary_supersonic",
               "ra1_over_r1", "r1_over_rs1", "mach2_fmin", "inside_model_domain",
               "cloud_self_consistent", "attributable_linear", "attributable_resummed"]


def run_revision_checks():
    rev = {}
    _banner("F1. TEMPLATES REBUILT FROM BOUDON'S FORCE LAWS (paper Appendix D)")
    rev["templates"] = check_templates_from_force_laws()
    _banner("F2. r^(16/3), r^(19/3) TERMS OF THE FRICTION PHASE ARE t_c, Phi_c SHIFTS")
    rev["bracket"] = check_bracket_terms()
    _banner("F3. BENCHMARK DIAGNOSTICS (ln Lambda, validity, biases, cloud)")
    rev["bench"] = benchmark_diagnostics()
    _banner("F4. EXACT PROFILE LIKELIHOOD FOR THE FRICTION TEST")
    rev["exact"] = exact_likelihood_checks()
    _banner("F5. MASS-RATIO WINDOW (paper Table 9)")
    rev["table8"] = table8_v2()
    _banner("F6. MICROPHYSICS SCAN OVER THE ALLOWED RANGE OF y")
    rev["micro"] = scan_microphysics()
    _banner("F7. ATTRIBUTABILITY MAPS IN THE (q, c_s) PLANE")
    rev["maps"] = [attributability_map(1e4), attributability_map(1e5)]
    for mp in rev["maps"]:
        n3 = int(np.sum(mp["cat"] == 3))
        n2 = int(np.sum(mp["cat"] == 2))
        print(f"  m1 = {mp['m1']:.0e}: {n3} grid cells attributable with linear templates, "
              f"{n2} more with the resummed phase")
    _banner("F8. ACCRETION DRAG VS FRICTION IN FLUID-LIKE MEDIA")
    rev["generic"] = generic_degeneracy()
    _banner("F9. VACUUM WAVEFORM: 1PN vs 3.5PN TaylorF2 vs 3.5PN + SPINS")
    rev["pn"] = pn_robustness()
    _banner("F10. BAYES FACTOR FOR FRICTION (Laplace; Fisher-valid cases only)")
    for lm in (3.0, 10.0):
        print(f"  ln B = 5 needs lambda/sigma(lambda) = {s_for_lnB(5.0, lm):.2f} "
              f"(uniform prior on [0, {lm:g}])")
    rev["mcmc_phys"] = None
    if RUN_MCMC:
        try:
            out = []
            for name, m1, m2, snr, R in (EXACT_CASES[1], EXACT_CASES[3]):
                b = Binary(m1, m2)
                y = b.y_for_fdf_plus(R * b.lisa_band()[1])
                out.append(run_mcmc_physical(name, m1, m2, snr, y, s_inj=2.0))
            rev["mcmc_phys"] = out
        except ImportError:
            print("  emcee is not installed; skipping the physical-prior MCMC.")
    _banner("F11. MBBH CONVENTIONS (note to the Table IV comparison)")
    rev["mbbh"] = mbbh_conventions()
    # CSV output
    _write_rows("revision_benchmarks.csv", rev["bench"], CONFIG_KEYS)
    _write_rows("revision_microphysics_scan.csv", rev["micro"], CONFIG_KEYS)
    rows8 = []
    for s in rev["table8"]:
        for r in s["rows"]:
            rr = dict(r)
            rr["name"] = f"m1={s['m1']:.0e},SNR={s['snr']:g},R={s['R']:g}"
            rows8.append(rr)
    _write_rows("revision_window_scan.csv", rows8, CONFIG_KEYS)
    with open("revision_table8_summary.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["m1_Msun", "SNR", "fdfplus_over_fmax", "q_window_opens", "q_paper_delta0.1",
                    "q_fisher_valid", "q_attributable_linear", "q_attributable_resummed"])
        for s in rev["table8"]:
            w.writerow([s["m1"], s["snr"], s["R"], s["q_open"], s["paper"], s["fisher_valid"],
                        s["linear"], s["resummed"]])
    with open("revision_exact_likelihood.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["case", "phi_NL", "max_D_rad", "rho_test", "s", "minus_lnL_exact",
                    "minus_lnL_fisher", "max_residual_rad", "snr2_fraction_residual_gt_1rad"])
        for r in rev["exact"]:
            for s, e, fp, mr, fr in zip(r["s"], r["exact"], r["fisher"], r["max_residual"],
                                        r["frac_wrapped"]):
                w.writerow([r["name"], r["phi_nl"], r["Dmax"], r["rho_test"], s, e, fp, mr, fr])
    with open("revision_templates_check.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["system", "acc_high_residual", "acc_low_residual", "friction_residual"])
        w.writerows(rev["templates"])
    with open("revision_generic_degeneracy.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["density_slope", "lnLambda_prescription", "attribution_penalty"])
        w.writerows(rev["generic"])
    with open("revision_pn_robustness.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["configuration", "vacuum_model", "r_AB", "rho_test"])
        w.writerows(rev["pn"])
    with open("revision_mbbh_conventions.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["convention", "rho0_star_gcm3", "ratio_to_Boudon"])
        w.writerows([(lab, v, v / 8e-13) for lab, v in rev["mbbh"]])
    if rev["mcmc_phys"]:
        _write_rows("revision_mcmc_physical.csv", rev["mcmc_phys"],
                    ["name", "s_inj", "sig_lam_fisher", "lam_mean", "lam_std", "prior_std", "acc"])
    for k, mp in enumerate(rev["maps"]):
        np.savez(f"revision_map_m1_{mp['m1']:.0e}.npz", **{kk: vv for kk, vv in mp.items()})
    print("\n  Part F CSV written: revision_*.csv, revision_map_*.npz")
    return rev


# ======================================================================
# PART E.  OUTPUT
# ======================================================================

# ----------------------------------------------------------------------
# 13. CSV files
# ----------------------------------------------------------------------
def write_csvs(results, ms, fs, phys, table4, window, mcmc=None):
    with open("results_systems.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["system", "m1_Msun", "m2_Msun", "SNR", "fmin_Hz", "fmax_Hz",
                    "y", "sigma_rho_acc_single", "sigma_rho_df_single",
                    "sigma_rho_halo_single", "sigma_rho_accLow_single",
                    "sigma_rho_acc_joint", "sigma_rho_df_joint", "r_AB_marg",
                    "r_AB_DMonly", "degradation_A", "degradation_B", "cond_number"])
        for r in results:
            w.writerow([r['name'], r['m1'], r['m2'], r['snr'], r['fmin'], r['fmax'],
                        r['y'], r['sigma_single']['acc'], r['sigma_single']['df'],
                        r['sigma_single']['halo'], r['sigma_single']['acc_low'],
                        r['sigma_joint_A'], r['sigma_joint_B'], r['rAB'],
                        r['rAB_nomarg'], r['degr_A'], r['degr_B'], r['cond6']])
    np.savetxt("sweep_mass.csv", ms, delimiter=",",
               header="m1_Msun,r_AB_marg,r_AB_DMonly,sigma_rho_acc,degradation,cond")
    np.savetxt("sweep_fdfplus.csv", fs, delimiter=",",
               header="fdfplus_over_fmax,r_AB_marg,r_AB_DMonly,degradation")

    with open("results_physical.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["system", "m1_Msun", "m2_Msun", "SNR", "y", "df_over_rest_fmin",
                    "rho0_detect", "rho0_test", "test_over_detect", "corr_rho0_lam",
                    "rho_valid_delta0.1", "test_over_valid", "window_covers_band", "cond"])
        for r in phys:
            w.writerow([r['name'], r['m1'], r['m2'], r['snr'], r['y'],
                        r['df_over_rest_fmin'], r['rho0_detect'], r['rho0_test'],
                        r['ratio'], r['r_rho0_lam'], r['rho_valid'],
                        r['rho0_test'] / r['rho_valid'], r['window_covers_band'],
                        r['cond']])

    with open("table4_comparison.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["system", "regime", "quantity", "this_work_gcm3",
                    "boudon2024_gcm3", "ratio"])
        for n, reg, q, ours, pub in table4:
            w.writerow([n, reg, q, ours, pub, ours / pub])

    with open("window_scan.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["m1_Msun", "SNR", "fdfplus_over_fmax", "q_window_opens",
                    "q_max_delta0.1", "q_max_delta1"])
        for (m1, snr, R), (qw, q01, q1) in window:
            w.writerow([m1, snr, R, qw, q01, q1])

    names = ["results_systems.csv", "sweep_mass.csv", "sweep_fdfplus.csv",
             "results_physical.csv", "table4_comparison.csv", "window_scan.csv"]
    if mcmc:
        with open("mcmc_check.csv", "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["system", "param", "sigma_fisher", "sigma_mcmc", "ratio"])
            labels = ["t_c", "Phi_c", "ln_m1", "ln_m2", "rho_A", "rho_B"]
            for o in mcmc:
                for i, lab in enumerate(labels):
                    w.writerow([o['name'], lab, o['sig_fisher'][i], o['sig_mcmc'][i],
                                o['sig_mcmc'][i] / o['sig_fisher'][i]])
                w.writerow([o['name'], "r_AB", o['r_fisher'], o['r_mcmc'],
                            o['r_mcmc'] / o['r_fisher']])
        names.append("mcmc_check.csv")
    print("\nCSV written: " + ", ".join(names))


# ----------------------------------------------------------------------
# 14. Figures 1-5
# ----------------------------------------------------------------------
def _setup_matplotlib():
    import matplotlib
    if not IN_NOTEBOOK:
        matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size": 11, "axes.grid": True, "grid.alpha": 0.3,
                         "figure.dpi": 150, "savefig.dpi": 300, "savefig.bbox": "tight",
                         "font.family": "serif", "mathtext.fontset": "cm"})
    return plt


def _panel(ax, label, right=False, bold=True):
    ax.text(0.985 if right else 0.015, 0.985, label, transform=ax.transAxes,
            ha="right" if right else "left", va="top", fontsize=12 if bold else 10.5,
            fontweight="bold" if bold else "normal")


def _no_minor_labels(ax):
    from matplotlib.ticker import NullFormatter
    ax.xaxis.set_minor_formatter(NullFormatter())


def make_figures_1to5(ms, fs, emri):
    plt = _setup_matplotlib()

    # Fig 1: LISA sensitivity and the observation bands
    fg = np.logspace(-5, 0, 3000)
    fig, ax = plt.subplots(figsize=(7, 5))
    ax.loglog(fg, np.sqrt(Sn_LISA(fg)), "k-", lw=1.8,
              label="Robson et al. (2019)\n(instrument + 4-yr galactic confusion)")
    for (nm, m1, m2, col) in [("IMRI $10^4+10\\,M_\\odot$", 1e4, 10, "tab:blue"),
                              ("EMRI $10^5+10\\,M_\\odot$", 1e5, 10, "tab:red"),
                              ("MBBH $10^6+5{\\times}10^5\\,M_\\odot$", 1e6, 5e5, "tab:green")]:
        b = Binary(m1, m2)
        lo, hi = b.lisa_band()
        ax.axvspan(lo, hi, alpha=0.12, color=col)
        ax.plot([lo, hi], [np.sqrt(Sn_LISA(lo)), np.sqrt(Sn_LISA(hi))],
                "o", ms=5, color=col, label=f"{nm} band")
    ax.set_xlabel("frequency  $f$  [Hz]")
    ax.set_ylabel(r"$\sqrt{S_n(f)}$  [Hz$^{-1/2}$]")
    ax.legend(fontsize=8.5, loc="upper right")
    fig.savefig("fig1_noise_bands.png")
    plt.close(fig)

    # Fig 2: template shapes (the physical origin of the degeneracy)
    b = Binary(1e5, 10.0)
    fmin, fmax = b.lisa_band()
    f = np.logspace(np.log10(fmin), np.log10(fmax), 500)
    f_plus = 10.0 * fmax
    tH = np.abs(psi_halo(f, b, 1.0))
    tL = np.abs(psi_acc_low(f, b, 1.0))
    tA = np.abs(psi_acc_high(f, b, 1.0, include=(1, 2)))
    tB = np.abs(psi_df(f, b, 1.0, f_plus))
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.6))
    for t, lab, sty in [(tH, "halo gravity  $\\propto f^{-11/3}$  ($-3$PN)", "-"),
                        (tL, "accretion (low $f$)  $\\propto f^{-13/3}$  ($-4$PN)", "-"),
                        (tA, "accretion (high $f$)  $\\propto f^{-16/3}$  ($-5.5$PN)", "-"),
                        (tB, "dynamical friction  $\\propto f^{-16/3}[1+\\ln]$  ($-5.5$PN)", "--")]:
        ax1.loglog(f, t / t[0], sty, lw=2, label=lab)
    ax1.set_xlabel("$f$  [Hz]")
    ax1.set_ylabel(r"$|\partial\Psi/\partial\rho|$  (normalized at $f_{\min}$)")
    ax1.legend(fontsize=8.2, loc="lower left")
    _panel(ax1, "(a)", right=True)
    _no_minor_labels(ax1)
    ratio = (tB / tB[0]) / (tA / tA[0])
    ax2.semilogx(f, ratio, "k-", lw=2)
    ax2.set_xlabel("$f$  [Hz]")
    ax2.set_ylabel("friction template / accretion template\n(both normalized at $f_{\\min}$)")
    _panel(ax2, "(b)", right=True)
    _no_minor_labels(ax2)
    fig.tight_layout()
    fig.savefig("fig2_templates.png")
    plt.close(fig)
    print(f"  Fig. 2: the friction/accretion shape ratio drifts by "
          f"{100 * (ratio.max() / ratio.min() - 1):.0f}% across the EMRI band")

    # Fig 3: joint 1-sigma ellipse in units of the single-channel errors (paper Fig. 3)
    S = emri["Sigma6"][4:, 4:]
    sa, sb = emri["sigma_single"]["acc"], emri["sigma_single"]["df"]
    Sn = S / np.outer([sa, sb], [sa, sb])
    vals, vecs = np.linalg.eigh(Sn)
    th = np.linspace(0, 2 * np.pi, 2000)
    ell = vecs @ (np.sqrt(np.maximum(vals, 0.0))[:, None] * np.stack([np.cos(th), np.sin(th)]))
    fig, ax = plt.subplots(figsize=(6.2, 6.0))
    ax.plot(ell[0], ell[1], "-", color="tab:blue", lw=2, label=r"joint $1\sigma$ (both channels free)")
    ax.plot(np.cos(th), np.sin(th), "-", color="tab:red", lw=1.6, label=r"single-channel $1\sigma$")
    lim = 1.08 * np.abs(ell).max()
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)
    ax.set_aspect("equal")
    ax.axhline(0, color="k", lw=0.5)
    ax.axvline(0, color="k", lw=0.5)
    ax.set_xlabel(r"$\rho_A/\sigma_{\rm single}(\rho_A)$   (accretion)")
    ax.set_ylabel(r"$\rho_B/\sigma_{\rm single}(\rho_B)$   (dynamical friction)")
    ax.legend(fontsize=9, loc="lower left")
    ins = ax.inset_axes([0.60, 0.60, 0.37, 0.37])
    ins.plot(ell[0], ell[1], "-", color="tab:blue", lw=2)
    ins.plot(np.cos(th), np.sin(th), "-", color="tab:red", lw=1.6)
    ins.set_xlim(-2.5, 2.5)
    ins.set_ylim(-2.5, 2.5)
    ins.set_aspect("equal")
    ins.tick_params(labelsize=7)
    ins.grid(alpha=0.3)
    fig.savefig("fig3_ellipse.png")
    plt.close(fig)
    print(f"  Fig. 3: semi-axes of the joint ellipse = {np.sqrt(vals.max()):.1f} and "
          f"{np.sqrt(vals.min()):.2f} single-channel sigmas")

    # Fig 4: r_AB and attribution penalty versus primary mass (paper Fig. 4)
    fig, ax = plt.subplots(figsize=(7, 5))
    l1, = ax.semilogx(ms[:, 0], 1.0 - np.abs(ms[:, 1]), "o-", color="tab:red",
                      label=r"$1-|r_{AB}|$, marginalized over $t_c,\Phi_c,\ln m_1,\ln m_2$")
    l2, = ax.semilogx(ms[:, 0], 1.0 - np.abs(ms[:, 2]), "s--", color="tab:blue",
                      label=r"$1-|r_{AB}|$, dark-matter parameters only")
    ax.set_yscale("log")
    ax.set_xlabel(r"primary mass  $m_1$  [$M_\odot$]   (mass ratio $q=10^4$)")
    ax.set_ylabel(r"$1-|r_{AB}|$")
    ax2 = ax.twinx()
    l3, = ax2.semilogx(ms[:, 0], ms[:, 4], "^:", color="tab:gray", alpha=0.8,
                       label=r"attribution penalty $(1-r_{AB}^2)^{-1/2}$ (right axis)")
    ax2.set_ylabel(r"$\sigma_{\rm joint}/\sigma_{\rm single}=(1-r_{AB}^2)^{-1/2}$",
                   color="tab:gray")
    ax2.tick_params(axis="y", colors="tab:gray")
    ax2.grid(False)
    ax.legend(handles=[l1, l2, l3], fontsize=8.5, loc="upper left")
    fig.savefig("fig4_rAB_vs_mass.png")
    plt.close(fig)

    # Fig 5: r_AB versus friction-threshold placement, EMRI
    fig, ax = plt.subplots(figsize=(7, 5))
    ax.loglog(fs[:, 0], 1.0 - np.abs(fs[:, 1]), "o-", color="tab:red",
              label=r"$1-|r_{AB}|$ (marginalized)")
    ax.loglog(fs[:, 0], 1.0 - np.abs(fs[:, 2]), "s--", color="tab:blue",
              label=r"$1-|r_{AB}|$ (dark-matter parameters only)")
    ax.set_xlabel(r"friction-window edge  $f_{\rm df}^{+}/f_{\max}$   (sets $y=\rho_a/\rho_0$)")
    ax.set_ylabel(r"$1-|r_{AB}|$")
    ax.legend(fontsize=9)
    fig.savefig("fig5_rAB_vs_threshold.png")
    plt.close(fig)

    return ["fig1_noise_bands.png", "fig2_templates.png", "fig3_ellipse.png",
            "fig4_rAB_vs_mass.png", "fig5_rAB_vs_threshold.png"]


# ----------------------------------------------------------------------
# 15. Figure 6: detection, model validity and the friction test
# ----------------------------------------------------------------------
# (a) For three binaries: the detection threshold, the density at which the
#     linearized model stops applying (|delta| = 0.1), and the density at
#     which friction is measured at its predicted size (rho_test, Fisher).
# (b) Modelling-error biases of the friction test along q (f_df+ = 10 f_max,
#     SNR 30): the O(delta^2) terms the linear phase drops, and an unmodelled
#     1PN correction to the dominant channel. Hollow markers: the Fisher
#     approximation fails there (phi_NL > 0.1; see Part F.4).
C_DET, C_VALID, C_TEST = "#1baf7a", "#2a78d6", "#eb6834"   # checked for CVD
INK, MUTED = "#0b0b0b", "#52514e"


def _tex(x):
    m, e = f"{x:.0e}".split("e")
    return rf"${m}\times10^{{{int(e)}}}$"


def make_figure6(rev=None):
    plt = _setup_matplotlib()

    rows = [("IMRI, $q=10^3$\n$\\varrho=64$", 1e4, 10., 64.),
            ("EMRI, $q=10^4$\n$\\varrho=22$", 1e5, 10., 22.),
            ("$q=15$, $m_1=10^5\\,M_\\odot$\n$\\varrho=30$", 1e5, 1e5 / 15, 30.)]
    bench = []
    for name, m1, m2, snr in rows:
        r = analyse_physical(name, m1, m2, snr, verbose=False)
        bench.append((name, r["rho0_detect"], rho_valid(m1, m2), r["rho0_test"]))

    scans = {}
    if FIG6_PANEL_B == "bias":
        if rev is not None:
            for s in rev["table8"]:
                if s["snr"] == 30 and s["R"] == 10 and s["m1"] in (1e4, 1e5):
                    scans[s["m1"]] = s["rows"]
        for m1 in (1e4, 1e5):
            if m1 not in scans:
                scans[m1] = scan_window_v2(m1, 30.0, 10.0)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.5, 5.2),
                                   gridspec_kw={"width_ratios": [1.15, 1]})

    # (a) density ladder
    for k, (name, det, val, tst) in enumerate(bench):
        yk = 2 - k
        ax1.plot([det, val], [yk, yk], color=C_VALID, lw=6, alpha=0.25,
                 solid_capstyle="butt")
        if tst > val:
            ax1.plot([val, tst], [yk, yk], color=MUTED, lw=1.5, ls=(0, (3, 3)))
        ax1.plot(det, yk, "o", ms=9, color=C_DET, mec="white", mew=1.5, zorder=3)
        ax1.plot(val, yk, "s", ms=9, color=C_VALID, mec="white", mew=1.5, zorder=3)
        ax1.plot(tst, yk, "D", ms=7.5, color=C_TEST, mec="white", mew=1.5, zorder=4)
        close = tst < val * 10
        ax1.annotate(f"detect\n{_tex(det)}", (det, yk), xytext=(0, -14),
                     textcoords="offset points", ha="center", va="top",
                     fontsize=8.5, color=INK)
        ax1.annotate(f"model breaks\n{_tex(val)}", (val, yk),
                     xytext=(0, 14 if close else -14), textcoords="offset points",
                     ha="center", va="bottom" if close else "top",
                     fontsize=8.5, color=INK)
        ax1.annotate(f"friction seen\n{_tex(tst)}", (tst, yk),
                     xytext=(14, -14) if close else (0, -14),
                     textcoords="offset points", ha="left" if close else "center",
                     va="top", fontsize=8.5, color=INK)
        if tst > val:
            ax1.annotate(f"friction needs {_tex(tst / val)} more\nthan the model allows",
                         (np.sqrt(val * tst), yk), xytext=(0, 8),
                         textcoords="offset points", ha="center", va="bottom",
                         fontsize=8.5, color=MUTED)
    ax1.set_xscale("log")
    ax1.set_xlim(1e-24, 1e-1)
    ax1.set_ylim(-0.75, 2.75)
    ax1.set_yticks([2, 1, 0])
    ax1.set_yticklabels([row[0] for row in bench], fontsize=9.5)
    ax1.grid(axis="y", visible=False)
    ax1.set_xlabel(r"bulk density $\rho_0$  [g cm$^{-3}$]")
    _panel(ax1, "(a)")

    if FIG6_PANEL_B == "validity":
        # (b) rho_test / rho_valid along q at m1 = 1e5, SNR 30 (manuscript v3.2)
        qs, ratio, ok = [], [], []
        for q in np.concatenate([np.arange(9, 40, 1.0), np.logspace(np.log10(40), 5, 16)]):
            m2 = 1e5 / q
            r = analyse_physical("q", 1e5, m2, 30., verbose=False)
            qs.append(q)
            ratio.append(r["rho0_test"] / rho_valid(1e5, m2))
            ok.append(r["window_covers_band"])
        qs, ratio, ok = map(np.array, (qs, ratio, ok))
        q_edge = qs[ok].min()
        ax2.axvspan(8.5, q_edge - 0.5, color="0.85", alpha=0.7, lw=0)
        ax2.fill_between([q_edge - 0.5, 1.1e5], 1e-2, 1, color=C_TEST, alpha=0.12, lw=0)
        ax2.text(1.2e3, 0.3, "friction measurable inside model validity",
                 ha="center", va="center", fontsize=8.5, color=INK)
        ax2.axhline(1, color=C_VALID, lw=2)
        ax2.text(1e5, 1.4, r"model validity limit, $|\delta|=0.1$", ha="right",
                 va="bottom", fontsize=8.5, color=INK)
        ax2.axhline(10, color=C_VALID, lw=1.2, ls=(0, (4, 3)))
        ax2.text(1e5, 14, r"$|\delta|=1$", ha="right", va="bottom", fontsize=8.5, color=INK)
        ax2.plot(qs[ok], ratio[ok], color=C_TEST, lw=2)
        ax2.plot(qs[ok][::3], ratio[ok][::3], "D", color=C_TEST, ms=5, mec="white")
        ax2.set_xscale("log")
        ax2.set_yscale("log")
        ax2.set_xlim(8.5, 1.1e5)
        ax2.set_ylim(1e-2, 1e15)
        ax2.set_xlabel(r"mass ratio $q=m_1/m_2$   ($m_1=10^5\,M_\odot$, $\varrho=30$)")
        ax2.set_ylabel(r"$\rho_{\rm test}\,/\,\rho_{\rm valid}$")
        _panel(ax2, "(b)")
        meas = ok & (ratio < 1)
        print(f"  window opens at q = {q_edge:.0f} | measurable (ratio < 1) for "
              f"q = {qs[meas].min():.0f}-{qs[meas].max():.0f}")
    else:
        # (b) modelling-error biases of the friction test (v1.2.0)
        cols = {1e4: C_VALID, 1e5: C_TEST}
        for m1 in (1e4, 1e5):
            rr = scans[m1]
            q = np.array([r["q"] for r in rr])
            b2 = np.abs(np.array([r["bias_d2"] for r in rr]))
            bp = np.abs(np.array([r["bias_pn"] for r in rr]))
            ok = np.array([r["fisher_valid"] for r in rr], dtype=bool)
            tag = f"$m_1=10^{int(round(np.log10(m1)))}\\,M_\\odot$"
            ax2.plot(q, b2, "-", color=cols[m1], lw=2, label=tag + r": $O(\delta^2)$ terms")
            ax2.plot(q, bp, "--", color=cols[m1], lw=1.4, label=tag + r": 1PN term, $\kappa=1$")
            ax2.plot(q[ok], b2[ok], "o", color=cols[m1], ms=4.5)
            ax2.plot(q[~ok], b2[~ok], "o", mfc="white", mec=cols[m1], ms=4.5)
        ax2.axhline(1.0, color=INK, lw=1.2)
        ax2.set_yscale("log")
        ax2.set_xlabel(r"mass ratio $q=m_1/m_2$   ($\varrho=30$, $f_{\rm df}^+=10f_{\max}$)")
        ax2.set_ylabel(r"bias on $\lambda$ at $\rho_{\rm test}$,  $|\Delta\lambda|/\sigma(\lambda)$")
        ax2.legend(fontsize=8, loc="lower right")
        _panel(ax2, "(b)")
        ax2.text(0.015, 0.90, "filled: Fisher valid ($\\phi_{\\rm NL}<0.1$)\nhollow: Fisher fails",
                 transform=ax2.transAxes, ha="left", va="top", fontsize=8, color=MUTED)

    fig.tight_layout()
    fig.savefig("fig6_friction_visibility.png")
    plt.close(fig)
    for name, det, val, tst in bench:
        plain = (name.replace("\n", " ").replace("\\,", " ").replace("$", "")
                 .replace("\\varrho", "SNR").replace("\\", ""))
        print(f"  {plain:28s} | det {det:.2e}  valid {val:.2e}  test {tst:.2e}")
    return "fig6_friction_visibility.png"


def make_revision_figures(rev):
    from matplotlib.colors import ListedColormap, BoundaryNorm
    from matplotlib.patches import Patch
    from matplotlib.lines import Line2D
    plt = _setup_matplotlib()
    out = []

    # Fig 7: microphysics scan
    cols = ["#2a78d6", "#eb6834", "#1baf7a"]
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.5, 5.0))
    for (name, m1, m2, snr), col in zip(MICRO_CASES, cols):
        rr = [r for r in rev["micro"] if r["name"] == name]
        cs = np.array([r["cs_over_c"] for r in rr])
        sh = np.array([r["share_fmin"] for r in rr])
        b2 = np.abs(np.array([r["bias_d2"] for r in rr]))
        bp = np.abs(np.array([r["bias_pn"] for r in rr]))
        att = np.array([r["attributable_resummed"] for r in rr], dtype=bool)
        ok = np.array([r["fisher_valid"] for r in rr], dtype=bool)
        inside = np.array([r["dmax_at_test"] < 1.0 for r in rr], dtype=bool)
        ax1.loglog(cs, sh, "-", color=col, lw=1.6, label=MICRO_LABELS.get(name, name))
        ax1.loglog(cs[att], sh[att], "o", color=col, ms=6)
        ax1.loglog(cs[~att], sh[~att], "o", mfc="white", mec=col, ms=4)
        b = Binary(m1, m2)
        ax1.axvline(1.0 / np.sqrt(b.y_for_fdf_plus(10.0 * b.lisa_band()[1])), color=col,
                    ls=":", lw=1.2)
        # biases only where rho_test lies inside the source model's domain (max|delta| < 1)
        if inside.any():
            ax2.loglog(cs[inside], b2[inside], "-", color=col, lw=1.6)
            ax2.loglog(cs[inside], bp[inside], "--", color=col, lw=1.2)
            sel = inside & ok
            ax2.loglog(cs[sel], b2[sel], "o", color=col, ms=4.5)
            sel = inside & ~ok
            ax2.loglog(cs[sel], b2[sel], "o", mfc="white", mec=col, ms=4.5)
    ax2.axhline(1.0, color=INK, lw=1.2)
    lo, hi = ax2.get_ylim()
    ax2.set_ylim(lo, 8.0 * hi)                 # headroom for the panel label
    ax2.text(0.015, 0.03, "only configurations with max$|\\delta|<1$ at $\\rho_{\\rm test}$\n"
             "filled: Fisher valid; hollow: Fisher fails",
             transform=ax2.transAxes, ha="left", va="bottom", fontsize=8, color=MUTED)
    ax1.set_xlabel(r"sound speed of the cloud  $c_s/c$")
    ax1.set_ylabel(r"friction share $|T_{\rm df}/T_{\rm rest}|$ at $f_{\min}$")
    ax1.legend(fontsize=8.5, loc="lower right")
    _panel(ax1, "(a)")
    ax2.set_xlabel(r"sound speed of the cloud  $c_s/c$")
    ax2.set_ylabel(r"bias on $\lambda$ at $\rho_{\rm test}$,  $|\Delta\lambda|/\sigma(\lambda)$")
    ax2.legend(handles=[Line2D([], [], color=INK, ls="-", label=r"$O(\delta^2)$ terms"),
                        Line2D([], [], color=INK, ls="--", label=r"1PN term, $\kappa=1$")],
               fontsize=8.5, loc="upper right")
    _panel(ax2, "(b)")
    fig.tight_layout()
    fig.savefig("fig7_microphysics_scan.png")
    plt.close(fig)
    out.append("fig7_microphysics_scan.png")

    # Fig 8: attributability maps
    cmap = ListedColormap(["#f2f2f2", "#c6dbef", "#6baed6", "#08519c"])
    norm = BoundaryNorm([-0.5, 0.5, 1.5, 2.5, 3.5], cmap.N)
    fig, axes = plt.subplots(1, 2, figsize=(12.5, 5.0), sharey=True)
    for ax, mp in zip(axes, rev["maps"]):
        ax.pcolormesh(mp["q"], mp["cs"], mp["cat"], cmap=cmap, norm=norm, shading="nearest")
        lnl = np.ma.masked_invalid(mp["lnL"])
        if np.isfinite(mp["lnL"]).sum() > 3:
            ax.contour(mp["q"], mp["cs"], lnl, levels=[3.0], colors=INK,
                       linestyles="--", linewidths=1.0)
        cs10 = []
        for q in mp["q"]:
            b = Binary(mp["m1"], mp["m1"] / q)
            fmin, fmax = b.lisa_band()
            cs10.append(1.0 / np.sqrt(b.y_for_fdf_plus(10.0 * fmax)) if fmax > 1.5 * fmin else np.nan)
        ax.plot(mp["q"], cs10, ":", color=INK, lw=1.4)
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_ylim(1e-8, 0.3)
        ax.set_xlim(mp["q"][0] / 1.1, mp["q"][-1] * 1.1)
        ax.set_xlabel(r"mass ratio $q=m_1/m_2$")
        ax.grid(False)
        ax.text(0.985, 0.985, f"$m_1=10^{int(round(np.log10(mp['m1'])))}\\,M_\\odot$,  "
                f"$\\varrho=30$", transform=ax.transAxes, ha="right", va="top", fontsize=10.5,
                bbox=dict(facecolor="white", edgecolor="none", alpha=0.85, pad=2))
    axes[0].set_ylabel(r"sound speed of the cloud  $c_s/c$")
    handles = [Patch(color="#f2f2f2", label="friction window misses the band"),
               Patch(color="#c6dbef", label="friction in band, not attributable"),
               Patch(color="#6baed6", label="attributable with the resummed phase only"),
               Patch(color="#08519c", label="attributable with linear templates"),
               Line2D([], [], color=INK, ls="--", label=r"$\ln\Lambda(f_{\min})=3$"),
               Line2D([], [], color=INK, ls=":", label=r"$f_{\rm df}^+=10f_{\max}$ (fiducial)")]
    axes[0].legend(handles=handles, fontsize=7.5, loc="lower left", framealpha=0.95)
    fig.tight_layout()
    fig.savefig("fig8_attributability_map.png")
    plt.close(fig)
    out.append("fig8_attributability_map.png")
    return out


def show_figures(paths):
    if not (IN_NOTEBOOK and SHOW_FIGURES):
        return
    from IPython.display import Image, display
    for p in paths:
        display(Image(p))


# ----------------------------------------------------------------------
# 16. Main
# ----------------------------------------------------------------------
def _banner(text):
    print("\n" + "#" * 72 + f"\n#  {text}\n" + "#" * 72)


def main():
    t0 = time.time()

    # Part C first: if these fail, nothing downstream should be trusted
    validate()
    _banner("BOUDON et al. (2024) TABLE IV, LISA ROWS")
    table4 = compare_table4()

    # Part B: shape degeneracy
    systems = [("LISA-IMRI", 1.0e4, 10.0, 64.0), ("LISA-EMRI", 1.0e5, 10.0, 22.0)]
    results = [analyse_system(*s) for s in systems]

    _banner("SWEEP 1: r_AB vs primary mass (q = 1e4, SNR = 30)")
    ms = sweep_mass()
    for m1, rab, rab0, sig, deg, cond in ms:
        print(f"   m1 = {m1:9.3e}  r_AB = {rab:+.6f}  "
              f"(DM-only {rab0:+.6f})   degr x{deg:6.1f}   cond {cond:.2e}")

    _banner("SWEEP 2: r_AB vs friction-threshold placement f_df^+/fmax (EMRI)")
    fs = sweep_fdfplus("LISA-EMRI", 1e5, 10.0, 22.0)
    for R, rab, rab0, deg in fs:
        print(f"   f_df^+/fmax = {R:8.2f}   r_AB = {rab:+.6f}   "
              f"(DM-only {rab0:+.6f})   degr x{deg:6.1f}")

    # Part D: physical amplitudes
    _banner("CONSISTENCY TEST FOR DYNAMICAL FRICTION (model predicts lam = 1)")
    phys = [analyse_physical("LISA-IMRI", 1e4, 10.0, 64.0),
            analyse_physical("LISA-EMRI", 1e5, 10.0, 22.0),
            analyse_physical("q=15, m1=1e5", 1e5, 1e5 / 15, 30.0)]

    _banner("DOMAIN OF VALIDITY (|delta| = 0.1)")
    for r in phys:
        r['rho_valid'] = rho_valid(r['m1'], r['m2'])
        print(f"  {r['name']:14s}: rho_valid = {r['rho_valid']:.2e} g/cm^3   "
              f"rho_test/rho_valid = {r['rho0_test'] / r['rho_valid']:.1e}")

    _banner("MASS RATIOS WHERE FRICTION IS MEASURABLE INSIDE VALIDITY (v1.1.0 criterion)")
    print("     m1     SNR     R  | window opens | |d|<0.1 up to | |d|<1 up to")
    window = []
    show = lambda v: "none" if v is None else f"{v:.0f}"
    for m1, snr, R in WINDOW_CASES:
        qw, q01, q1 = scan_window(m1, snr, R)
        window.append(((m1, snr, R), (qw, q01, q1)))
        print(f"   {m1:6.0e}  {snr:4.0f}  {R:4.0f}  | {show(qw):>12s} | "
              f"{show(q01):>13s} | {show(q1):>11s}")

    mcmc = None
    if RUN_MCMC:
        _banner("EXACT-LIKELIHOOD MCMC CHECK")
        try:
            mcmc = [run_mcmc("LISA-IMRI", 1e4, 10.0, 64.0),
                    run_mcmc("LISA-EMRI", 1e5, 10.0, 22.0)]
        except ImportError:
            print("  emcee is not installed. Run  pip install emcee  "
                  "(Colab: !pip install emcee) and try again.")

    write_csvs(results, ms, fs, phys, table4, window, mcmc)

    # Part F: revision checks (v1.2.0)
    rev = run_revision_checks() if RUN_REVISION else None

    _banner("FIGURES")
    figs = make_figures_1to5(ms, fs, results[1])
    figs.append(make_figure6(rev))
    if rev is not None:
        figs += make_revision_figures(rev)
    print("  figures written: " + ", ".join(figs))
    print(f"\nTotal run time: {time.time() - t0:.0f} s")
    show_figures(figs)


if __name__ == "__main__":
    main()
