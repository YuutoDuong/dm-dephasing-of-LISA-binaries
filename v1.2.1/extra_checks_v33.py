"""
extra_checks_v33.py
====================================================================
Numbers quoted in manuscript v3.3 that robustness_checks.py does not
print:

  (1) the attribution penalty of the shape analysis (rho_A, rho_B free) with
      a 3.5PN TaylorF2 phase and free spins (beta, sigma; Gaussian priors of
      width 8.5 and 5), quoted in Sections 4.10 and 5.3 (82 -> 112 for the
      IMRI, 64 -> 82 for the EMRI), with its condition number;
  (2) the sound speed c_s/c = y^(-1/2) fixed by the fiducial window
      f_df^+ = 10 f_max at the edges of the moderate mass-ratio windows
      (last column of Table 10);
  (3) the exact-likelihood test of Section 4.10 across the moderate
      mass-ratio windows at s = 2 (exact/Fisher about 0.2 for every q from
      11 to 17 at m1 = 1e5 Msun, SNR 30), and the best-fit shifts showing
      that the no-friction fit moves ln m1 and ln m2 in opposite senses.

Usage
    python3 extra_checks_v33.py [--skip-exact]
    (needs robustness_checks.py and dm_dephasing_complete.py next to it;
     about half a minute in total; --skip-exact skips (3) and takes a few
     seconds)
====================================================================
"""
import importlib.util
import os
import sys

import numpy as np

SKIP_EXACT = "--skip-exact" in sys.argv
_here = os.path.dirname(os.path.abspath(__file__))
sys.argv = [sys.argv[0]]          # robustness_checks reads sys.argv at import
_spec = importlib.util.spec_from_file_location("rc", os.path.join(_here, "robustness_checks.py"))
rc = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(rc)
dm = rc.dm


def mass_derivs(b, f, vac):
    """d Psi_vac / d ln m_i by central differences, for any vacuum model."""
    eps, out = 1e-6, []
    M1, M2 = b.m1 / dm.Msun, b.m2 / dm.Msun
    for which in ("m1", "m2"):
        bp = dm.Binary(M1 * (1 + eps), M2) if which == "m1" else dm.Binary(M1, M2 * (1 + eps))
        bm = dm.Binary(M1 * (1 - eps), M2) if which == "m1" else dm.Binary(M1, M2 * (1 - eps))
        out.append((vac(f, bp) - vac(f, bm)) / (2 * eps))
    return out


def shape_penalty():
    print("(1) Shape analysis: r_AB and attribution penalty for three vacuum models")
    for name, m1, m2, snr in [("IMRI", 1e4, 10.0, 64.0), ("EMRI", 1e5, 10.0, 22.0)]:
        r = dm.analyse_system(name, m1, m2, snr, verbose=False)
        b, f = r["binary"], r["fgrid"]
        tA, tB = r["templates"]["A"], r["templates"]["B"]
        for label, vac, spins in (("1PN", dm.psi_vacuum, False),
                                  ("3.5PN", rc.psi_taylorf2_35, False),
                                  ("3.5PN+spin", rc.psi_taylorf2_35, True)):
            base = [2 * np.pi * f, -np.ones_like(f)] + mass_derivs(b, f, vac)
            extra = list(rc.spin_derivs(f, b)) if spins else []
            gam = dm.fisher(base + extra + [tA, tB], f, snr)
            if spins:
                for k, width in rc.SPIN_PRIOR.items():
                    gam[k, k] += 1.0 / width ** 2
            _, sig, corr, cond = dm.invert_fisher(gam)
            ia = len(base) + len(extra)
            rab = corr[ia, ia + 1]
            print(f"  {name:5s} {label:11s} r_AB = {rab:+.7f}   penalty = {1 / np.sqrt(1 - rab ** 2):6.1f}"
                  f"   cond(C) = {cond:.1e}")


def window_sound_speeds():
    print("\n(2) c_s/c at the edges of the moderate mass-ratio windows (f_df^+ = 10 f_max)")
    for m1, qs in ((1e4, (12, 20, 23, 30, 39)), (1e5, (11, 16, 17, 20, 22))):
        for q in qs:
            b = dm.Binary(m1, m1 / q)
            _, fmax = b.lisa_band()
            y = b.y_for_fdf_plus(10.0 * fmax)
            print(f"  m1 = {m1:.0e}  q = {q:3d}   y = {y:.3e}   c_s/c = {y ** -0.5:.4f}")


def exact_vs_fisher(m1, m2, snr, s, R=10.0, starts=8, rng=None, verbose=False):
    """-Delta lnL of the best no-friction fit (lam = 0) to an injection at
    rho0 = s rho_test, lam = 1: exact likelihood (Eq. 29) against its Fisher
    prediction. Same method as R9 of robustness_checks.py."""
    from scipy.optimize import minimize
    rng = rng if rng is not None else np.random.default_rng(11)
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
        b = dm.Binary(np.exp(lm1) / dm.Msun, np.exp(lm2) / dm.Msun)
        return 2 * np.pi * f * tc + dm.psi_vacuum(f, b) + rc.psi_dm_linear(f, b, y, rho0, lam)

    rt = dm.analyse_physical("x", m1, m2, snr, fdfplus_over_fmax=R, verbose=False)["rho0_test"]
    lm1, lm2 = np.log(b0.m1), np.log(b0.m2)
    rho_inj = s * rt
    psi0 = psi(0.0, lm1, lm2, rho_inj, 1.0)
    p0 = np.array([0.0, lm1, lm2, rho_inj, 1.0])
    steps = [1e-3, 1e-6, 1e-6, 1e-4 * rho_inj, 1e-4]
    d = []
    for k in range(5):
        pp, pm = p0.copy(), p0.copy()
        pp[k] += steps[k]
        pm[k] -= steps[k]
        d.append((psi(*pp) - psi(*pm)) / (2 * steps[k]))
    d.insert(1, -np.ones_like(f))
    gam = snr ** 2 * np.array([[np.sum(W * a * bb) for bb in d] for a in d])
    idx = [0, 1, 2, 3, 4]
    gnn, gnl = gam[np.ix_(idx, idx)], gam[idx, 5]
    fis = 0.5 * (gam[5, 5] - gnl @ np.linalg.solve(gnn, gnl))
    shift = np.linalg.solve(gnn, gnl)
    cn = np.linalg.inv(gnn)[np.ix_([0, 2, 3, 4], [0, 2, 3, 4])]
    ev, vec = np.linalg.eigh(cn)
    L = vec @ np.diag(np.sqrt(np.clip(ev, 1e-300, None)))
    base = np.array([0.0, lm1, lm2, rho_inj])
    lin = base + shift[[0, 2, 3, 4]]

    def nll(z):
        p = lin + L @ z
        if p[2] > p[1]:
            return 1e30
        ov = np.abs(np.sum(W * np.exp(1j * (psi(p[0], p[1], p[2], p[3], 0.0) - psi0))))
        return snr ** 2 * (1.0 - ov)

    best, bx = np.inf, None
    for z0 in [np.zeros(4), np.linalg.solve(L, base - lin)] + [rng.normal(0, 1.5, 4) for _ in range(starts)]:
        res = minimize(nll, z0, method="Nelder-Mead",
                       options=dict(maxiter=20000, maxfev=20000, xatol=1e-7, fatol=1e-10))
        res = minimize(nll, res.x, method="Powell", options=dict(maxiter=20000, xtol=1e-8, ftol=1e-12))
        if res.fun < best:
            best, bx = res.fun, lin + L @ res.x
    if verbose:
        sig = np.sqrt(np.diag(cn))
        print("      best-fit shift / sigma_Fisher:   exact    linear (Fisher) prediction")
        for k, name in enumerate(["t_c", "ln m1", "ln m2", "rho0"]):
            print(f"        {name:6s}                    {(bx[k] - base[k]) / sig[k]:+7.2f}   {(lin[k] - base[k]) / sig[k]:+7.2f}")
    return fis, best


def exact_likelihood_scan():
    print("\n(3) Exact likelihood vs Fisher for the friction test (Sec. 4.10)")
    rng = np.random.default_rng(11)
    print("  m1 = 1e5, q = 15, SNR 30, s = 4 (how the no-friction fit compensates):")
    fis, ex = exact_vs_fisher(1e5, 1e5 / 15, 30.0, 4.0, rng=rng, verbose=True)
    print(f"      -Delta lnL: Fisher {fis:.3f}, exact {ex:.3f}")
    print("  Scan at s = 2 (Fisher predicts -Delta lnL close to 2):")
    for m1, snr, qs in [(1e5, 30.0, (11, 13, 15, 17)), (1e5, 100.0, (11, 15, 18, 22)),
                        (1e4, 30.0, (12, 20, 30, 39))]:
        for q in qs:
            fis, ex = exact_vs_fisher(m1, m1 / q, snr, 2.0, rng=rng)
            print(f"    m1 = {m1:.0e}  SNR = {snr:4.0f}  q = {q:3d}:  Fisher {fis:6.3f}  exact {ex:6.3f}"
                  f"  exact/Fisher {ex / fis:5.2f}")


if __name__ == "__main__":
    shape_penalty()
    window_sound_speeds()
    if not SKIP_EXACT:
        exact_likelihood_scan()
