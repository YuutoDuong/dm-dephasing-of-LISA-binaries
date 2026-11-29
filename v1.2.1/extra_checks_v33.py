"""
extra_checks_v33.py
====================================================================
Two numbers quoted in manuscript v3.3 that robustness_checks.py does not
print:

  (1) the attribution penalty of the shape analysis (rho_A, rho_B free) with
      a 3.5PN TaylorF2 phase and free spins (beta, sigma; Gaussian priors of
      width 8.5 and 5), quoted in Sections 4.10 and 5.3 (82 -> 112 for the
      IMRI, 64 -> 82 for the EMRI), with its condition number;
  (2) the sound speed c_s/c = y^(-1/2) fixed by the fiducial window
      f_df^+ = 10 f_max at the edges of the moderate mass-ratio windows
      (last column of Table 10).

Usage
    python3 extra_checks_v33.py
    (needs robustness_checks.py and dm_dephasing_complete.py next to it;
     run time a few seconds)
====================================================================
"""
import importlib.util
import os
import sys

import numpy as np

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


if __name__ == "__main__":
    shape_penalty()
    window_sound_speeds()
