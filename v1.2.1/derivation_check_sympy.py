"""
derivation_check_sympy.py
====================================================================
Symbolic check that the dark-matter phase terms of the paper
(Eqs. 11-13 = Boudon et al. Eqs. 4.18-4.20) follow from the frequency
drifts D_X = fdot_X / f of Boudon et al. Eq. (4.8), and that the paper's
Eq. (8) does not.

The drifts themselves were re-derived by hand from the force laws
(Boudon et al. Eqs. 2.7-2.14 and 3.12-3.14):
  halo       D = -f^(2/3) 256 pi^(5/3) nu rho0 G^(8/3) m^(5/3) / (3 c^5)
  acc, high  D = (4 G rho0 / f) sum_i m_i^3/(mu^2 m) (3 + 2 m_i^2/(m mu))
  acc, low   D = (12 pi F* G^2 rho_a mu / c^3)(3 + 2 m_i^2/(m mu))
  friction   D = -(4 G rho0 / (3 f)) m_2^3/(mu^2 m) ln(f/f_df^+),  f < f_df^+

SPA phase (Boudon Eq. 4.15; the correct form of the paper's Eq. 8):
  Psi_X(f) = 2 pi [ f Int_f^inf df' D_X/(f' D_gw^2) - Int_f^inf df' D_X/D_gw^2 ]
i.e. Psi_X'' = -2 pi delta_X / fdot_gw with delta_X = D_X / D_gw.

Run: python3 derivation_check_sympy.py   (a few seconds; needs sympy, mpmath)
====================================================================
"""
import mpmath as mp
import sympy as sp

f, fp, fa = sp.symbols('f fprime f_a', positive=True)
G, c, m, nu, rho0, rhoa, Fstar = sp.symbols('G c m nu rho0 rho_a F_star', positive=True)
S, k = sp.symbols('S k', positive=True)

Mc = nu ** sp.Rational(3, 5) * m
x = sp.pi * G * Mc * f / c ** 3
pref = rho0 * G ** 3 * Mc ** 2 / c ** 6


def Dgw(ff):
    return ff ** sp.Rational(8, 3) * 96 * sp.pi ** sp.Rational(8, 3) * nu / (5 * c ** 5) * (G * m) ** sp.Rational(5, 3)


def psi_from_D(pieces):
    """pieces: list of (D_X(f'), lower, upper)."""
    t1 = sum(sp.integrate(d / (fp * Dgw(fp) ** 2), (fp, lo, hi)) for d, lo, hi in pieces)
    t2 = sum(sp.integrate(d / Dgw(fp) ** 2, (fp, lo, hi)) for d, lo, hi in pieces)
    return sp.simplify(2 * sp.pi * (f * t1 - t2))


# Halo, Eq. (11)
D_halo = -fp ** sp.Rational(2, 3) * 256 * sp.pi ** sp.Rational(5, 3) * nu * rho0 \
    * G ** sp.Rational(8, 3) * m ** sp.Rational(5, 3) / (3 * c ** 5)
paper = sp.Rational(25, 924) * sp.pi * pref * x ** sp.Rational(-11, 3)
print("Eq. (11) halo           derived/paper =", sp.simplify(psi_from_D([(D_halo, f, sp.oo)]) / paper))

# Accretion, high-f branch, Eq. (12)
paper = -sp.Rational(25, 38912) * sp.pi * pref * S * x ** sp.Rational(-16, 3)
print("Eq. (12) accretion      derived/paper =",
      sp.simplify(psi_from_D([(4 * G * rho0 / fp * S, f, sp.oo)]) / paper))

# Accretion, low-f branch of Boudon Eq. (4.19), matched at f_a to the high-f branch
mu = nu * m
D_lo = 12 * sp.pi * Fstar * G ** 2 * rhoa * mu / c ** 3 * k
S_i = D_lo * fa / (4 * G * rho0)          # rates equal at f_a <=> paper Eq. (24)
D_hi = 4 * G * rho0 / fp * S_i
paper = -sp.Rational(75, 26624) * sp.pi * Fstar * nu ** sp.Rational(2, 5) * rhoa * G ** 3 * Mc ** 2 \
    / c ** 6 * k * x ** sp.Rational(-13, 3) \
    * (1 - (f / fa) ** sp.Rational(13, 3) + sp.Rational(13, 19) * (f / fa) ** sp.Rational(16, 3))
print("low-f accretion         derived - paper =",
      sp.simplify(sp.expand(psi_from_D([(D_lo, f, fa), (D_hi, fa, sp.oo)]) - paper)))

# Friction, Eq. (13): integrate in u = f'/f+ with exact antiderivatives of u^a ln u
u, r = sp.symbols('u r', positive=True)


def int_pow_log(a, lo, hi):
    F = lambda t: t ** (a + 1) * (sp.log(t) / (a + 1) - 1 / (a + 1) ** 2)
    return F(hi) - F(lo)


shape = sp.expand(r * int_pow_log(sp.Rational(-22, 3), r, 1) - int_pow_log(sp.Rational(-19, 3), r, 1))
bracket = r ** sp.Rational(-16, 3) * (1 + sp.Rational(304, 105) * sp.log(r)
                                      - sp.Rational(361, 105) * r ** sp.Rational(16, 3)
                                      + sp.Rational(256, 105) * r ** sp.Rational(19, 3))
ratio = sp.nsimplify(sp.simplify(sp.expand(shape / bracket)))
W, fpl = sp.symbols('W f_plus', positive=True)
K = 5 * c ** 5 / (96 * sp.pi ** sp.Rational(8, 3) * nu * (G * m) ** sp.Rational(5, 3))
C = -(8 * sp.pi * G * rho0 * W * K ** 2 / 3) * fpl ** sp.Rational(-16, 3)
xp = sp.pi * G * Mc * fpl / c ** 3
paper_coeff = sp.Rational(875, 11829248) * sp.pi * pref * W * xp ** sp.Rational(-16, 3)
print("Eq. (13) friction       bracket shape ratio =", ratio,
      "(constant);  coefficient derived/paper =", sp.simplify(C * ratio / paper_coeff))
for rv in (1e-3, 0.05, 0.3, 0.9):
    num = rv * mp.quad(lambda t: t ** (-22 / 3) * mp.log(t), [rv, 1]) \
        - mp.quad(lambda t: t ** (-19 / 3) * mp.log(t), [rv, 1])
    print(f"    r = {rv:5.3f}: quadrature {float(num): .6e}   closed form {float(bracket.subs(r, rv)) * float(ratio): .6e}")

# Paper Eq. (8) versus the correct form, for delta = d0 f^p, fdot_gw = A f^(11/3)
d0, p, A = sp.symbols('d0 p A')
eq8 = -2 * sp.pi * d0 / A * f ** (p - sp.Rational(5, 3)) / (p - sp.Rational(5, 3))
correct = -2 * sp.pi * d0 / A * f ** (p - sp.Rational(5, 3)) / ((p - sp.Rational(8, 3)) * (p - sp.Rational(5, 3)))
print("check: correct form obeys Psi'' = -2 pi delta/fdot_gw :",
      sp.simplify(sp.diff(correct, f, 2) + 2 * sp.pi * d0 * f ** p / (A * f ** sp.Rational(11, 3))))
for lab, pv in (("-5.5PN (accretion, friction)", sp.Rational(-11, 3)), ("-3PN (halo)", -2)):
    print(f"Eq. (8) / correct for a {lab} term: {sp.simplify((eq8 / correct).subs(p, pv))}")
