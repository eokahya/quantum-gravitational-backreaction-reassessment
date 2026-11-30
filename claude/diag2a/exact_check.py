# exact_check.py -- Route B, task diag2a.  Independent (sympy) check that the symbolic LUH^2 totals printed by the
# analytic route (twolog/results_Kgrav_corrected_at_singleLogPartF_multiLogF.m, "totalCoefs") reduce to rationals,
# and h, lambda from them.  Expressions transcribed from that results file.
import sympy as sp
EG, L2 = sp.EulerGamma, sp.log(2)
psi = lambda x: sp.polygamma(0, x)
alpha_luh2 = -860 - 6*EG - 12*L2 - 123*psi(sp.Rational(1, 2)) + 204*psi(sp.Rational(3, 2)) - 357*psi(sp.Rational(5, 2)) + 270*psi(sp.Rational(7, 2))
gamma_luh2 = (sp.Rational(1039, 3) - 19*EG - 38*L2 + sp.Rational(65, 2)*psi(sp.Rational(1, 2)) + 112*psi(sp.Rational(3, 2))
              - sp.Rational(777, 2)*psi(sp.Rational(5, 2)) + 225*psi(sp.Rational(7, 2)))
alpha_luhle = 1240 + 12*EG + 24*L2 + 246*psi(sp.Rational(1, 2)) - 408*psi(sp.Rational(3, 2)) + 714*psi(sp.Rational(5, 2)) - 540*psi(sp.Rational(7, 2))
res = {}
for name, ex in [("alpha LUH^2", alpha_luh2), ("gamma LUH^2", gamma_luh2), ("alpha LUH.LE", alpha_luhle)]:
    val = sp.nsimplify(sp.simplify(sp.expand_func(ex)))
    res[name] = val
    print(name, "=", val, "; rational:", val.is_Rational, "; numeric check:", sp.N(ex - val, 50))
a2, g2 = res["alpha LUH^2"], res["gamma LUH^2"]
print("h = (alpha + 10 gamma)/18 =", (a2 + 10*g2)/18, "; lambda = -(alpha + 4 gamma)/3 =", -(a2 + 4*g2)/3)
