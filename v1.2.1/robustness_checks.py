"""
robustness_checks.py
====================================================================
Independent checks of "Detection Is Not Attribution" (manuscript v3.2); its
results are Sections 4.9 and 4.10 and Figure 7 of manuscript v3.3.

Imports the main pipeline (dm_dephasing_complete.py, v1.1.0 or later;
Parts A-E are identical in every version) and re-tests the paper's claims
with methods the paper does not use.

Usage
    python3 robustness_checks.py [path/to/dm_dephasing_complete.py] [--skip-exact]

    The default path is dm_dephasing_complete.py next to this file.
    Requirements: numpy; scipy for R9 (exact profile likelihood).
    Run time: one to two minutes in total (R9 included; skip it with --skip-exact).

Checks (each prints a banner and, where useful, writes robustness_R*.csv)
    R1  joint friction error versus the friction-window placement
    R2  information-weighted bandwidth; what sets the mass-sweep optimum
    R3  accretion/vacuum ratio against Boudon et al. Eq. (4.23) at large q
    R4  the whole physical range of the sound speed, IMRI and EMRI
    R5  consistency test with dark-matter-inclusive mass derivatives
    R6  vacuum waveform: 1PN, 3.5PN TaylorF2, 3.5PN + spins (beta, sigma)
    R7  bias on lambda from the O(delta^2) truncation and from a 1PN proxy
    R8  resummed (non-linearized) phase: rho_test and the remaining bias
    R9  exact (non-Gaussian) profile likelihood versus the Fisher prediction
    R10 numerical convergence and the exact RCL acceleration-noise term
    R11 all attribution criteria along the IMRI sound speed
    R12 the same across the moderate-q windows (m1 = 1e4, SNR 30; m1 = 1e5, SNR 100)

Conventions follow the paper: rho in g/cm^3, Fisher matrices from Eq. (16),
rho_test = density at which sigma(lambda) = 1 in Eq. (26), rho_valid from
Eq. (28) with |delta| = 0.1.
====================================================================
"""
import csv
import importlib.util
import os
import sys
import time

import numpy as np

# ----------------------------------------------------------------------
# Load the main pipeline
# ----------------------------------------------------------------------
_args = [a for a in sys.argv[1:] if not a.startswith("--")]
SKIP_EXACT = "--skip-exact" in sys.argv
_here = os.path.dirname(os.path.abspath(__file__))
_path = _args[0] if _args else os.path.join(_here, "dm_dephasing_complete.py")
_spec = importlib.util.spec_from_file_location("dm", _path)
dm = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(dm)

G, c, Msun = dm.G, dm.c, dm.Msun
AU = 1.495978707e11
EULER = 0.5772156649015329


def banner(text):
    print("\n" + "=" * 78 + "\n" + text + "\n" + "=" * 78)


def write_csv(name, header, rows):
    with open(name, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(header)
        w.writerows(rows)


# ----------------------------------------------------------------------
# Shared helpers
# ----------------------------------------------------------------------
def cumtrapz0(g, f):
    """Cumulative trapezoid integral starting at 0."""
    return np.concatenate([[0.0], np.cumsum(0.5 * (g[1:] + g[:-1]) * np.diff(f))])


def d2(psi, f):
    """d^2 psi / df^2 on a (non-uniform) grid."""
    return np.gradient(np.gradient(psi, f), f)


def psi_dm_linear(f, b, y, rho0, lam):
    """Paper Eq. (26): rho0 [T_rest + lam T_df] with the thresholds of the
    trial masses at fixed microphysics y."""
    fp = b.f_df_plus(y)
    return rho0 * (dm.psi_halo(f, b, 1.0) + dm.psi_acc_full(f, b, 1.0, y)
                   + lam * dm.psi_df(f, b, 1.0, fp))


def psi_dm_resummed(f, b, y, rho0, lam, vac=None):
    """Same physics, without linearizing 1/fdot in the density:
    Psi'' = Psi_vac'' / (1 + delta), delta = -Psi_lin''/Psi_vac''.
    Written as linear + correction so that only the O(delta^2) piece is
    integrated numerically (constants are absorbed by t_c and Phi_c)."""
    lin = psi_dm_linear(f, b, y, rho0, lam)
    v2 = d2(dm.psi_vacuum(f, b) if vac is None else vac, f)
    delta = -d2(lin, f) / v2
    corr2 = v2 * delta ** 2 / (1.0 + delta)
    return lin + cumtrapz0(cumtrapz0(corr2, f), f)


def physical_fisher(m1, m2, snr, R, rho_star, resum=False, n=6000, eps=1e-6,
                    full_mass_derivs=True, vacuum=None, extra=None, prior=None):
    """Fisher matrix over (t_c, Phi_c, ln m1, ln m2, [extra...], rho0, lam) at
    rho0 = rho_star, lam = 1. Returns (sigma, corr, f, derivs)."""
    b0 = dm.Binary(m1, m2)
    fmin, fmax = b0.lisa_band()
    f = dm.make_fgrid(fmin, fmax, n)
    y = b0.y_for_fdf_plus(R * fmax)
    vac = vacuum or dm.psi_vacuum
    M1, M2 = b0.m1 / Msun, b0.m2 / Msun

    def total(MM1, MM2, rho0, lam):
        b = dm.Binary(MM1, MM2)
        pv = vac(f, b)
        dmp = (psi_dm_resummed(f, b, y, rho0, lam, vac=pv) if resum
               else psi_dm_linear(f, b, y, rho0, lam))
        return pv + (dmp if full_mass_derivs else 0.0 * dmp)

    d_m1 = (total(M1 * (1 + eps), M2, rho_star, 1.0) - total(M1 * (1 - eps), M2, rho_star, 1.0)) / (2 * eps)
    d_m2 = (total(M1, M2 * (1 + eps), rho_star, 1.0) - total(M1, M2 * (1 - eps), rho_star, 1.0)) / (2 * eps)
    if resum:
        b = dm.Binary(M1, M2)
        pv = vac(f, b)
        h = 1e-4
        d_rho = (psi_dm_resummed(f, b, y, rho_star * (1 + h), 1.0, pv)
                 - psi_dm_resummed(f, b, y, rho_star * (1 - h), 1.0, pv)) / (2 * h * rho_star)
        d_lam = (psi_dm_resummed(f, b, y, rho_star, 1 + 1e-3, pv)
                 - psi_dm_resummed(f, b, y, rho_star, 1 - 1e-3, pv)) / 2e-3
    else:
        T_rest = dm.psi_halo(f, b0, 1.0) + dm.psi_acc_full(f, b0, 1.0, y)
        T_df = dm.psi_df(f, b0, 1.0, b0.f_df_plus(y))
        d_rho, d_lam = T_rest + T_df, rho_star * T_df
    derivs = [2 * np.pi * f, -np.ones_like(f), d_m1, d_m2] + list(extra(f, b0) if extra else []) \
        + [d_rho, d_lam]
    Gam = dm.fisher(derivs, f, snr)
    if prior:
        for k, width in prior.items():
            Gam[k, k] += 1.0 / width ** 2
    _, sig, corr, _ = dm.invert_fisher(Gam)
    return sig, corr, f, derivs


def rho_test_solve(m1, m2, snr, R, lo=-14.0, hi=2.0, **kw):
    """Density at which sigma(lambda) = 1, by bisection in log10(rho0)."""
    for _ in range(50):
        mid = 0.5 * (lo + hi)
        sig, _, _, _ = physical_fisher(m1, m2, snr, R, 10 ** mid, **kw)
        if sig[-1] > 1.0:
            lo = mid
        else:
            hi = mid
    return 10 ** (0.5 * (lo + hi))


# 3.5PN TaylorF2 (non-spinning) with spin-orbit beta (1.5PN) and spin-spin sigma (2PN)
def psi_taylorf2_35(f, b, beta=0.0, sigma=0.0):
    eta = b.nu
    v = (np.pi * G * b.m * f / c ** 3) ** (1.0 / 3.0)
    p2 = 3715.0 / 756.0 + 55.0 * eta / 9.0
    p3 = -16.0 * np.pi + 4.0 * beta
    p4 = 15293365.0 / 508032.0 + 27145.0 * eta / 504.0 + 3085.0 * eta ** 2 / 72.0 - 10.0 * sigma
    p5 = np.pi * (38645.0 / 756.0 - 65.0 * eta / 9.0) * (1.0 + 3.0 * np.log(v * np.sqrt(6.0)))
    p6 = (11583231236531.0 / 4694215680.0 - 640.0 * np.pi ** 2 / 3.0 - 6848.0 * EULER / 21.0
          + eta * (-15737765635.0 / 3048192.0 + 2255.0 * np.pi ** 2 / 12.0)
          + 76055.0 * eta ** 2 / 1728.0 - 127825.0 * eta ** 3 / 1296.0
          - 6848.0 / 21.0 * np.log(4.0 * v))
    p7 = np.pi * (77096675.0 / 254016.0 + 378515.0 * eta / 1512.0 - 74045.0 * eta ** 2 / 756.0)
    return 3.0 / (128.0 * eta * v ** 5) * (1 + p2 * v ** 2 + p3 * v ** 3 + p4 * v ** 4
                                            + p5 * v ** 5 + p6 * v ** 6 + p7 * v ** 7)


def spin_derivs(f, b):
    v = (np.pi * G * b.m * f / c ** 3) ** (1.0 / 3.0)
    pre = 3.0 / (128.0 * b.nu * v ** 5)
    return [pre * 4.0 * v ** 3, pre * (-10.0) * v ** 4]


SPIN_PRIOR = {4: 8.5, 5: 5.0}      # |beta| ~ 8.5, |sigma| ~ 5 (Poisson & Will 1995)


# ======================================================================
def R1_joint_invariance():
    banner("R1. Joint friction error versus f_df^+ placement (shape analysis)")
    print("  The friction template is K x^(-16/3)[(1 - c ln f+) + c ln f] + (t_c, Phi_c"
          " terms),\n  c = 304/105. With rho_A free, the (1 - c ln f+) part is absorbed, so"
          " sigma_joint(rho_B)\n  cannot depend on f+ (or y). The penalty grows with f+ only"
          " because sigma_single falls.")
    rows = []
    for name, m1, m2, snr in [("EMRI", 1e5, 10., 22.), ("IMRI", 1e4, 10., 64.)]:
        print(f"  {name}:  f+/fmax   sigma_single(rho_B)   sigma_joint(rho_B)   penalty")
        for R in [1.12, 3., 10., 100., 1e3, 1e6]:
            r = dm.analyse_system(name, m1, m2, snr, fdfplus_over_fmax=R, verbose=False)
            print(f"        {R:8.3g}     {r['sigma_single']['df']:.4e}          "
                  f"{r['sigma_joint_B']:.4e}       {r['degr_B']:6.1f}")
            rows.append([name, R, r['sigma_single']['df'], r['sigma_joint_B'], r['degr_B'], r['rAB']])
    write_csv("robustness_R1_joint_invariance.csv",
              ["system", "fdfplus_over_fmax", "sigma_single_B", "sigma_joint_B", "penalty", "r_AB"], rows)


def R2_information_bandwidth():
    banner("R2. Information-weighted bandwidth along the q = 1e4 mass sweep")
    print("  std(ln f) under the weight that sets r_AB, f^(-7/3) T^2 / S_n with T ~ x^(-16/3),"
          "\n  compared with the nominal band. The optimum of 1-|r_AB| follows the former.")
    ms = dm.sweep_mass()
    rows = []
    print("     m1 [Msun]    decades   std(ln f)   1-|r_AB|")
    for k, m1 in enumerate(np.logspace(4, 7, 16)):
        b = dm.Binary(m1, m1 / 1e4)
        lo, hi = b.lisa_band()
        f = np.logspace(np.log10(lo), np.log10(hi), 6000)
        w = f ** (-7.0 / 3.0 - 32.0 / 3.0) / dm.Sn_LISA(f)
        lnf = np.log(f)
        mu = dm._trapz(w * lnf, f) / dm._trapz(w, f)
        sd = np.sqrt(dm._trapz(w * (lnf - mu) ** 2, f) / dm._trapz(w, f))
        one_minus = 1 - abs(ms[k, 1]) if k < len(ms) else np.nan
        print(f"   {m1:10.3e}    {np.log10(hi / lo):5.2f}     {sd:6.3f}     {one_minus:.3e}")
        rows.append([m1, np.log10(hi / lo), sd, one_minus])
    write_csv("robustness_R2_bandwidth.csv", ["m1_Msun", "nominal_decades", "std_lnf_weighted",
                                               "one_minus_abs_rAB"], rows)


def R3_large_q_accretion():
    banner("R3. Accretion/vacuum phase ratio vs Boudon Eq. (4.23) (a q >> 1 estimate)")
    print("     q      code ratio     0.1 q^4 (m1/Msun)^(-5/3)    code/estimate   (f = 1 Hz, rho0 = 1)")
    for m1, m2 in [(2., 1.), (10., 1.), (100., 1.), (1000., 1.)]:
        b = dm.Binary(m1, m2)
        vac = 3 / 128 * dm.x_of_f(1.0, b) ** (-5 / 3)
        ratio = abs(dm.psi_acc_high(1.0, b, 1.0, include=(1,))) / vac
        est = 0.1 * (m1 / m2) ** 4 * m1 ** (-5 / 3)
        print(f"   {m1/m2:5.0f}    {ratio:.3e}        {est:.3e}                 {ratio/est:5.2f}")


def soliton(rho0_gcm3, y):
    rho_a = y * rho0_gcm3 * 1e3
    R_sol = np.pi * c / np.sqrt(4 * np.pi * G * rho_a)
    return R_sol, (4 / np.pi) * rho0_gcm3 * 1e3 * R_sol ** 3


def R4_sound_speed_scan():
    banner("R4. Whole physical range of the sound speed (y = c^2/c_s^2 >= 1)")
    print("  The paper scans f+/fmax in [1.1, 1e3] only (c_s/c ~ 3e-6 - 3e-5 for the IMRI).")
    rows = []
    for name, m1, m2, snr in [("IMRI", 1e4, 10., 64.), ("EMRI", 1e5, 10., 22.)]:
        b = dm.Binary(m1, m2)
        fmin, fmax = b.lisa_band()
        a_min = (G * b.m / (np.pi * fmin) ** 2) ** (1 / 3)
        R_y1 = b.f_df_plus(1.0) / fmax
        print(f"  {name}:   f+/fmax     y        c_s/c   window  rho_det   rho_test  rho_valid"
              f"  test/valid  R_sol/a   M_sol/m")
        for R in np.logspace(1, np.log10(R_y1), 25):
            rr = dm.analyse_physical(name, m1, m2, snr, fdfplus_over_fmax=R, verbose=False)
            v = dm.rho_valid(m1, m2, fdfplus_over_fmax=R, n=8000)
            Rs, Ms = soliton(rr['rho0_test'], rr['y'])
            cover = rr['window_covers_band']
            print(f"        {R:9.2e} {rr['y']:9.2e}  {rr['y']**-0.5:8.2e}  {str(cover):5s}  "
                  f"{rr['rho0_detect']:.2e}  {rr['rho0_test']:.2e}  {v:.2e}  {rr['rho0_test']/v:9.2e}"
                  f"  {Rs/a_min:8.1e}  {Ms/b.m:8.1e}")
            rows.append([name, R, rr['y'], rr['y'] ** -0.5, cover, rr['rho0_detect'],
                         rr['rho0_test'], v, rr['rho0_test'] / v, Rs / a_min, Ms / b.m])
    write_csv("robustness_R4_sound_speed.csv",
              ["system", "fdfplus_over_fmax", "y", "cs_over_c", "window_covers_band", "rho_det",
               "rho_test", "rho_valid", "test_over_valid", "Rsol_over_a", "Msol_over_m"], rows)
    plot_R4(rows)


def plot_R4(rows, cs_all_criteria=0.048):
    """Thresholds versus sound speed. The shaded IMRI band marks where every
    criterion of R6-R9 holds (exact likelihood, |bias| < 1 sigma, spins);
    its lower edge, c_s ~ 0.045-0.048 c, comes from the R7/R8 scan."""
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except Exception:
        return
    plt.rcParams.update({"font.family": "serif", "font.size": 10.5, "mathtext.fontset": "dejavuserif"})
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.3), sharey=True)
    labels = {"IMRI": r"(a) IMRI $10^4+10\,M_\odot$, $\varrho=64$",
              "EMRI": r"(b) EMRI $10^5+10\,M_\odot$, $\varrho=22$"}
    for ax, name in zip(axes, ("IMRI", "EMRI")):
        rr = [r for r in rows if r[0] == name]
        cs = np.array([r[3] for r in rr])
        cov = np.array([bool(r[4]) for r in rr])
        det, tst, val = (np.array([r[k] for r in rr]) for k in (5, 6, 7))
        ax.loglog(cs, det, "o-", color="#1baf7a", ms=3.5, lw=1.6, label=r"$\rho_{\rm det}$ (detect)")
        ax.loglog(cs, val, "s-", color="#2a78d6", ms=3.5, lw=1.6,
                  label=r"$\rho_{\rm valid}$ ($|\delta|=0.1$)")
        ax.loglog(cs, tst, "D-", color="#eb6834", ms=3.5, lw=1.6,
                  label=r"$\rho_{\rm test}$ (friction at $1\sigma$)")
        edge = cs[cov].max()
        ax.axvspan(edge, 1.0, color="0.85", alpha=0.7, lw=0)
        ax.text(np.sqrt(edge), 3e-21, "window does not\ncover the band", ha="center",
                fontsize=8.5, color="#52514e")
        if name == "IMRI":
            ax.axvspan(cs_all_criteria, edge, color="#eb6834", alpha=0.15, lw=0)
            ax.text(np.sqrt(cs_all_criteria * edge), 1e-4, "friction\nattributable", ha="center",
                    fontsize=8.5, color="#0b0b0b")
        ax.axvspan(cs.min(), cs[0] * (1e3 / 10.0) ** (1.0 / 3.0), color="#2a78d6", alpha=0.06, lw=0)
        ax.set_xlabel(r"sound speed $c_s/c = y^{-1/2}$")
        ax.text(0.02, 0.97, labels[name], transform=ax.transAxes, ha="left", va="top")
        ax.set_xlim(cs.min(), 1.0)
        ax.grid(alpha=0.3)
    axes[0].set_ylabel(r"bulk density $\rho_0$  [g cm$^{-3}$]")
    axes[0].set_ylim(1e-23, 1e-1)
    axes[1].legend(fontsize=8.5, loc="center left")
    fig.tight_layout()
    fig.savefig("robustness_fig_sound_speed.png", dpi=200, bbox_inches="tight")
    plt.close(fig)
    print("  figure written: robustness_fig_sound_speed.png (faint blue band: range scanned in the paper)")


CASES = [("m1=1e5 q=15 SNR30", 1e5, 1e5 / 15, 30., 10.),
         ("m1=1e5 q=15 SNR100", 1e5, 1e5 / 15, 100., 10.),
         ("m1=1e4 q=12 SNR30", 1e4, 1e4 / 12, 30., 10.),
         ("m1=1e4 q=20 SNR30", 1e4, 1e4 / 20, 30., 10.),
         ("m1=1e4 q=30 SNR30", 1e4, 1e4 / 30, 30., 10.),
         ("m1=1e4 q=39 SNR30", 1e4, 1e4 / 39, 30., 10.),
         ("IMRI c_s=7.8e-3c", 1e4, 10., 64., 3.14e10),
         ("IMRI c_s=3.9e-2c", 1e4, 10., 64., 4.05e12),
         ("EMRI c_s=0.13c", 1e5, 10., 22., 1.58e20)]


def R5_mass_derivatives():
    banner("R5. rho_test with dark-matter-inclusive mass derivatives")
    print("  case                  rho_test (paper)   rho_test (full derivs)   ratio")
    for lab, m1, m2, snr, R in CASES[:6]:
        rp = dm.analyse_physical(lab, m1, m2, snr, fdfplus_over_fmax=R, verbose=False)['rho0_test']
        rf = rho_test_solve(m1, m2, snr, R, full_mass_derivs=True)
        print(f"  {lab:20s}  {rp:.3e}          {rf:.3e}               {rf/rp:5.3f}")


def R6_vacuum_models():
    banner("R6. Vacuum waveform: 1PN (paper) vs 3.5PN vs 3.5PN + spins (beta, sigma)")
    rows = []
    print("  case                  model         rho_test    rho_valid   test/valid")
    for lab, m1, m2, snr, R in CASES:
        v = dm.rho_valid(m1, m2, fdfplus_over_fmax=R, n=8000)
        for model in ("1PN", "3.5PN", "3.5PN+spin"):
            kw = dict(full_mass_derivs=False)
            if model != "1PN":
                kw["vacuum"] = psi_taylorf2_35
            if model == "3.5PN+spin":
                kw["extra"] = spin_derivs
                kw["prior"] = SPIN_PRIOR
            rt = rho_test_solve(m1, m2, snr, R, **kw)
            print(f"  {lab:20s}  {model:11s}  {rt:.3e}   {v:.3e}   {rt/v:8.3f}")
            rows.append([lab, model, rt, v, rt / v])
    write_csv("robustness_R6_vacuum_models.csv", ["case", "vacuum_model", "rho_test", "rho_valid",
                                                   "test_over_valid"], rows)


def _bias_on_lambda(m1, m2, snr, R, rho_star, dpsi_fun, resum=False, n=20000):
    sig, corr, f, derivs = physical_fisher(m1, m2, snr, R, rho_star, resum=resum, n=n,
                                           full_mass_derivs=True)
    Gam = dm.fisher(derivs, f, snr)
    D = np.sqrt(np.outer(np.diag(Gam), np.diag(Gam)))
    Sig = np.linalg.inv(Gam / D) / D
    w = f ** (-7.0 / 3.0) / dm.Sn_LISA(f)
    norm = dm._trapz(w, f)
    dpsi = dpsi_fun(f)
    bvec = np.array([snr ** 2 * dm._trapz(w * d * dpsi, f) / norm for d in derivs])
    return (Sig @ bvec)[-1] / np.sqrt(Sig[-1, -1])


def R7_R8_biases():
    banner("R7/R8. Bias on lambda at rho_test (units of sigma(lambda)) and the resummed phase")
    print("  O(delta^2): the terms the linearized phase drops, Psi_2'' = Psi_vac'' delta^2.")
    print("  1PN proxy : kappa v^2 Psi_DM with kappa = 1 (the DM terms are Newtonian-order).")
    print("  case                 max|delta|  bias O(d^2)  bias 1PN | rho_test lin -> resummed"
          "  bias 1PN (resummed)")
    rows = []
    for lab, m1, m2, snr, R in CASES:
        b = dm.Binary(m1, m2)
        fmin, fmax = b.lisa_band()
        y = b.y_for_fdf_plus(R * fmax)
        rt = rho_test_solve(m1, m2, snr, R, full_mass_derivs=True)

        def dmlin(f, rho=rt):
            return psi_dm_linear(f, b, y, rho, 1.0)

        def trunc(f):
            v2 = d2(dm.psi_vacuum(f, b), f)
            delta = -d2(dmlin(f), f) / v2
            return cumtrapz0(cumtrapz0(v2 * delta ** 2, f), f)

        def pn_proxy(f, rho=rt):
            return (np.pi * G * b.m * f / c ** 3) ** (2.0 / 3.0) * dmlin(f, rho)

        f = np.logspace(np.log10(fmin), np.log10(fmax), 20000)
        delta_max = np.max(np.abs(-d2(dmlin(f), f) / d2(dm.psi_vacuum(f, b), f))[20:-20])
        b2 = _bias_on_lambda(m1, m2, snr, R, rt, trunc)
        bp = _bias_on_lambda(m1, m2, snr, R, rt, pn_proxy)
        rr = rho_test_solve(m1, m2, snr, R, resum=True, full_mass_derivs=True)
        bpr = _bias_on_lambda(m1, m2, snr, R, rr, lambda ff: pn_proxy(ff, rr), resum=True,
                              n=12000)
        print(f"  {lab:20s}  {delta_max:8.3f}   {b2:+9.2f}  {bp:+8.2f} | {rt:.3e} -> {rr:.3e}"
              f"      {bpr:+8.2f}")
        rows.append([lab, delta_max, b2, bp, rt, rr, bpr])
    write_csv("robustness_R7_R8_biases.csv", ["case", "max_abs_delta", "bias_Od2_linear",
                                               "bias_1PNproxy_linear", "rho_test_linear",
                                               "rho_test_resummed", "bias_1PNproxy_resummed"], rows)


def R9_exact_profile(s_values=(1.0, 2.0, 4.0), starts=6, seed=7):
    banner("R9. Exact profile likelihood vs Fisher for the friction test")
    from scipy.optimize import minimize
    rng = np.random.default_rng(seed)
    print("  Inject rho0 = s rho_test, lam = 1; fit lam = 0 over (t_c, Phi_c, ln m1, ln m2, rho0)"
          "\n  with the exact likelihood; Fisher predicts -Delta lnL = s^2/2.")
    rows = []
    cases = [CASES[0], CASES[1], CASES[3], CASES[5], CASES[7]]
    for lab, m1, m2, snr, R in cases:
        b0 = dm.Binary(m1, m2)
        fmin, fmax = b0.lisa_band()
        f = dm.make_fgrid(fmin, fmax, 4000)
        y = b0.y_for_fdf_plus(R * fmax)
        w = f ** (-7.0 / 3.0) / dm.Sn_LISA(f)
        dw = np.zeros_like(f)
        dw[1:] += 0.5 * np.diff(f)
        dw[:-1] += 0.5 * np.diff(f)
        W = w * dw / np.sum(w * dw)

        def psi(tc, lm1, lm2, rho0, lam):
            b = dm.Binary(np.exp(lm1) / Msun, np.exp(lm2) / Msun)
            return 2 * np.pi * f * tc + dm.psi_vacuum(f, b) + psi_dm_linear(f, b, y, rho0, lam)

        rt = dm.analyse_physical(lab, m1, m2, snr, fdfplus_over_fmax=R, verbose=False)['rho0_test']
        lm1, lm2 = np.log(b0.m1), np.log(b0.m2)
        for s in s_values:
            rho_inj = s * rt
            psi0 = psi(0.0, lm1, lm2, rho_inj, 1.0)
            # Fisher at the injection (DM-inclusive derivatives), params tc, phic, lm1, lm2, rho0, lam
            p0 = np.array([0.0, lm1, lm2, rho_inj, 1.0])
            steps = [1e-3, 1e-6, 1e-6, 1e-4 * rho_inj, 1e-4]
            d = []
            for k in range(5):
                pp, pm = p0.copy(), p0.copy()
                pp[k] += steps[k]
                pm[k] -= steps[k]
                d.append((psi(*pp) - psi(*pm)) / (2 * steps[k]))
            d.insert(1, -np.ones_like(f))
            Gam = snr ** 2 * np.array([[np.sum(W * a * bb) for bb in d] for a in d])
            idx = [0, 1, 2, 3, 4]
            Gnn, Gnl = Gam[np.ix_(idx, idx)], Gam[idx, 5]
            fis = 0.5 * (Gam[5, 5] - Gnl @ np.linalg.solve(Gnn, Gnl))
            shift = np.linalg.solve(Gnn, Gnl)
            Cn = np.linalg.inv(Gnn)[np.ix_([0, 2, 3, 4], [0, 2, 3, 4])]
            ev, V = np.linalg.eigh(Cn)
            L = V @ np.diag(np.sqrt(np.clip(ev, 1e-300, None)))
            base = np.array([0.0, lm1, lm2, rho_inj])
            lin = base + shift[[0, 2, 3, 4]]

            def nll(z):
                p = lin + L @ z
                if p[2] > p[1]:
                    return 1e30
                ov = np.abs(np.sum(W * np.exp(1j * (psi(p[0], p[1], p[2], p[3], 0.0) - psi0))))
                return snr ** 2 * (1.0 - ov)

            best = np.inf
            for z0 in [np.zeros(4), np.linalg.solve(L, base - lin)] + \
                    [rng.normal(0, 1.5, 4) for _ in range(starts)]:
                res = minimize(nll, z0, method="Nelder-Mead",
                               options=dict(maxiter=20000, maxfev=20000, xatol=1e-7, fatol=1e-10))
                res = minimize(nll, res.x, method="Powell",
                               options=dict(maxiter=20000, xtol=1e-8, ftol=1e-12))
                best = min(best, res.fun)
            print(f"  {lab:20s}  s={s:3.1f}   Fisher {fis:7.3f}   exact {best:7.3f}   "
                  f"exact/Fisher {best/fis:5.2f}")
            rows.append([lab, s, fis, best, best / fis])
    write_csv("robustness_R9_exact_profile.csv",
              ["case", "s", "minus_dlnL_fisher", "minus_dlnL_exact", "ratio"], rows)


def _criteria_row(m1, m2, snr, R):
    """rho_test/rho_valid (1PN and 3.5PN+spin), max|delta|, O(delta^2) bias
    with the linear template, 1PN-proxy bias with the resummed template."""
    b = dm.Binary(m1, m2)
    fmin, fmax = b.lisa_band()
    y = b.y_for_fdf_plus(R * fmax)
    v = dm.rho_valid(m1, m2, fdfplus_over_fmax=R, n=8000)
    rt = rho_test_solve(m1, m2, snr, R, full_mass_derivs=True)
    rs = rho_test_solve(m1, m2, snr, R, full_mass_derivs=False, vacuum=psi_taylorf2_35,
                        extra=spin_derivs, prior=SPIN_PRIOR)

    def dmlin(f, rho=rt):
        return psi_dm_linear(f, b, y, rho, 1.0)

    def trunc(f):
        v2 = d2(dm.psi_vacuum(f, b), f)
        delta = -d2(dmlin(f), f) / v2
        return cumtrapz0(cumtrapz0(v2 * delta ** 2, f), f)

    f = np.logspace(np.log10(fmin), np.log10(fmax), 20000)
    dmax = np.max(np.abs(-d2(dmlin(f), f) / d2(dm.psi_vacuum(f, b), f))[20:-20])
    b2 = _bias_on_lambda(m1, m2, snr, R, rt, trunc)
    rr = rho_test_solve(m1, m2, snr, R, resum=True, full_mass_derivs=True)
    bpr = _bias_on_lambda(m1, m2, snr, R, rr,
                          lambda ff: (np.pi * G * b.m * ff / c ** 3) ** (2.0 / 3.0)
                          * psi_dm_linear(ff, b, y, rr, 1.0), resum=True, n=12000)
    return y, rt, rt / v, rs / v, dmax, b2, bpr


def R11_R12_attribution_criteria():
    banner("R11/R12. All criteria along the IMRI sound speed and across the q windows")
    print("  test/valid with 1PN and with 3.5PN+spins; bias O(d^2) with the linear template;"
          "\n  bias 1PN-proxy with the resummed template (units of sigma(lambda)).")
    print("  case                         y          rho_test   t/v(1PN)  t/v(spin)  max|d|"
          "   bias O(d^2)  bias 1PN(res)")
    rows = []
    cases = [(f"IMRI f+/fmax={R:.2e}", 1e4, 10., 64., R) for R in (3.56e11, 1.63e12, 7.43e12, 3.39e13)]
    cases += [(f"m1=1e4 q={q} SNR30", 1e4, 1e4 / q, 30., 10.) for q in (22, 24, 26, 28)]
    cases += [(f"m1=1e5 q={q} SNR100", 1e5, 1e5 / q, 100., 10.) for q in (11, 13, 15, 17, 18, 20, 22)]
    for lab, m1, m2, snr, R in cases:
        y, rt, tv, tvs, dmax, b2, bpr = _criteria_row(m1, m2, snr, R)
        print(f"  {lab:26s}  {y:9.2e}  {rt:.3e}  {tv:8.3f}  {tvs:8.3f}  {dmax:7.3f}  {b2:+10.2f}"
              f"  {bpr:+10.2f}   (c_s/c = {y**-0.5:.3f})")
        rows.append([lab, y, y ** -0.5, rt, tv, tvs, dmax, b2, bpr])
    write_csv("robustness_R11_R12_criteria.csv",
              ["case", "y", "cs_over_c", "rho_test", "test_over_valid_1PN", "test_over_valid_spin",
               "max_abs_delta", "bias_Od2_linear", "bias_1PNproxy_resummed"], rows)


def R10_numerics():
    banner("R10. Numerical convergence and the RCL acceleration-noise term")
    old = dm.make_fgrid
    for n in (3000, 6000, 24000):
        dm.make_fgrid = lambda a, bb, nn=n: np.logspace(np.log10(a), np.log10(bb), nn)
        r = dm.analyse_system("EMRI", 1e5, 10., 22., verbose=False)
        p = dm.analyse_physical("EMRI", 1e5, 10., 22., verbose=False)
        print(f"  grid n={n:6d}: EMRI r_AB={r['rAB']:+.7f}  sigma_single(acc)="
              f"{r['sigma_single']['acc']:.4e}  rho_test={p['rho0_test']:.4e}")
    dm.make_fgrid = old
    Sn_old = dm.Sn_LISA

    def Sn_rcl13(f):
        inst = (10.0 / (3.0 * dm.L_ARM ** 2)) \
            * (dm.P_oms(f) + 2.0 * (1.0 + np.cos(f / dm.F_STAR) ** 2) * dm.P_acc(f)
               / (2.0 * np.pi * f) ** 4) * (1.0 + 0.6 * (f / dm.F_STAR) ** 2)
        return inst + dm.S_conf(f)

    for lab, fn in (("4 P_acc (paper Eq. 21)", Sn_old), ("2(1+cos^2) P_acc (RCL Eq. 13)", Sn_rcl13)):
        dm.Sn_LISA = fn
        ri = dm.analyse_system("IMRI", 1e4, 10., 64., verbose=False)
        re = dm.analyse_system("EMRI", 1e5, 10., 22., verbose=False)
        rows = dm.compare_table4(verbose=False)
        print(f"  {lab:30s}: r_AB IMRI {ri['rAB']:+.6f}, EMRI {re['rAB']:+.6f};"
              f"  MBBH rho0* {rows[0][3]:.3e}")
    dm.Sn_LISA = Sn_old


def main():
    t0 = time.time()
    print(f"Main pipeline: {_path}")
    R1_joint_invariance()
    R2_information_bandwidth()
    R3_large_q_accretion()
    R4_sound_speed_scan()
    R5_mass_derivatives()
    R6_vacuum_models()
    R7_R8_biases()
    if SKIP_EXACT:
        print("\n(R9 skipped: --skip-exact)")
    else:
        R9_exact_profile()
    R10_numerics()
    R11_R12_attribution_criteria()
    print(f"\nTotal run time: {time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
