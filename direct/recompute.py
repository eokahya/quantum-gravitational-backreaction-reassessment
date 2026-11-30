"""Independent re-implementation (python/sympy, exact rationals) of the final number table of the
TW1996 two-loop reproduction, and of [BR]'s own chain (3.50) -> (3.51) -> (5.1) -> (5.2) -> (5.3).
Inputs: (i) [BR] numbers transcribed by eye from rendered PDF pages 14, 34, 41, 55, 56;
(ii) project triples (alpha, gamma) {LUH^2, LUH LE, LE^2} transcribed from assemble.log / LEDGER.
The chain (2.21)/(2.22)/(2.24) is re-derived here from the printed formulas, not from ExternalLeg.wl."""
import sympy as sp
from sympy import Rational as R

z, L, u, H, K, t = sp.symbols('zeta L u H K t', real=True)

# ---------------- 1. chain re-derived from [BR] (2.22a,b), (2.21), (2.24) ----------------
GAz = H**2/(3*z*(1 - z/3))*((H*u)**z - (1 - z/3) - z/3*(H*u)**3)
GCz = H**2/(2*(1 - z)*(1 - z/2))*(-(H*u)**z + 2*(1 - z/2)*H*u - (1 - z)*(H*u)**2)

# sanity: (2.22) solves the homogeneous ODEs with retarded data at u = 1/H
f = sp.Function('f')
DA = lambda g: -(1/(H*u))**2*(sp.diff(g, u, 2) - 2/u*sp.diff(g, u))          # -d_mu(Omega^2 d^mu) on f(u)
DC = lambda g: -(1/(H*u))*sp.diff((1/(H*u))*g, u, 2)                          # Omega d^2 Omega on f(u)
src = u**-4*(H*u)**z
chkA = sp.simplify(DA(GAz) - src)
chkC = sp.simplify(DC(GCz) - src)
icA = [sp.simplify(GAz.subs(u, 1/H)), sp.simplify(sp.diff(GAz, u).subs(u, 1/H))]
icC = [sp.simplify(GCz.subs(u, 1/H)), sp.simplify(sp.diff(GCz, u).subs(u, 1/H))]
print("ODE checks (2.22a,b):", chkA, chkC, " initial data:", icA, icC)

def G_on_logpow(Gz, n, order):
    """G[u^-4 ln^n(Hu)] = d^n/dz^n G[u^-4 (Hu)^z] at z=0; returned as polynomial in L=ln(Hu), Hu->0 dropped."""
    s = sp.series(Gz, z, 0, n + 1).removeO()
    c = sp.factorial(n)*s.coeff(z, n)
    c = sp.expand(c.subs((H*u)**z, sp.exp(z*L)))
    c = sp.expand(sp.expand_power_base(c, force=True))
    c = c.subs(sp.log(H*u), L)
    # drop terms vanishing at late time (positive powers of H u)
    c = sp.expand(c.subs(u, sp.Symbol('eps_u')*1/H)).subs(sp.Symbol('eps_u'), 0) if False else c
    return sp.expand(c)

# series of (Hu)^z: do it by hand to keep logs explicit
def G_log(Gz, n):
    w = sp.symbols('w', positive=True)   # w = H u
    expr = Gz.subs(H*u, w).subs(u, w/H)
    expr = expr.subs(w**z, sp.exp(z*L))
    s = sp.series(expr, z, 0, n + 1).removeO()
    c = sp.expand(sp.factorial(n)*s.coeff(z, n))
    late = sp.expand(c.subs(w, 0))       # Hu -> 0 at fixed L (power-suppressed pieces dropped)
    return late

ah, ch = sp.symbols('ahat chat')
GA2, GC2 = G_log(GAz, 2), G_log(GCz, 2)
print("G_A[u^-4 L^2] (late) =", sp.factor(GA2), ";  G_C[u^-4 L^2] (late) =", sp.factor(GC2))
# a = H^-2 K u^-4 ahat L^2 etc. (5.1 normalisation, K = (kappa H/4 pi)^4)
A_full = sp.expand(K/H**2*(-4*ah*GA2 + (3*ah + ch)*GC2))
C_full = sp.expand(K/H**2*((3*ah + ch)*GC2))
A3 = sp.Poly(A_full/K, L).coeff_monomial(L**3)
C2 = sp.Poly(C_full/K, L).coeff_monomial(L**2)
print("A ln^3 =", A3, ";  C ln^2 =", C2)
# (2.24): H_eff/H = (1-C)^(-1/2) (1 - (u/2) A'/(1+A));  u d/du acts on L = ln(Hu) as d/dL
Aexpr = K*A3*L**3; Cexpr = K*C2*L**2
Heff = (1 - Cexpr)**sp.Rational(-1, 2)*(1 - sp.Rational(1, 2)*sp.diff(Aexpr, L)/(1 + Aexpr))
Heff1 = sp.expand(sp.series(Heff, K, 0, 2).removeO())
# ln(Hu) = -Ht ;  H_eff = H{1 - K h (Ht)^2}
h_expr = sp.expand(-Heff1.coeff(K, 1).subs(L, -t).coeff(t, 2))
print("h (coefficient of -(kH/4pi)^4 (Ht)^2) =", h_expr)
assert sp.simplify(A3 + R(4, 9)*ah) == 0 and sp.simplify(C2 + (3*ah + ch)/2) == 0
assert sp.simplify(h_expr - (ah/12 + ch/4)) == 0
# Bianchi / conservation: rho ~ c u^4, p ~ a u^4 (eta-bar decomposition); u rho' = 3(rho+p)  <=> u c' + c - 3a = 0
a_, c_ = sp.symbols('a_ c_')
aa = a_*u**-4*L**2; cc = c_*u**-4*L**2
cons = sp.expand(u*(sp.diff(cc.subs(L, sp.log(H*u)), u)).subs(sp.log(H*u), L) + cc - 3*aa)
print("u c' + c - 3a at L^2 u^-4:", sp.factor(cons.coeff(L, 2)*u**4), " -> lambda := -(ahat+chat)/2 vanishes iff conserved")

hfun = lambda a, c: R(a)/12 + R(c)/4
lamf = lambda a, c: -(R(a) + R(c))/2
muf = lambda a, c: -(R(a) + 3*R(c))/2
A3f = lambda a, c: -R(4, 9)*R(a)
C2f = lambda a, c: -(3*R(a) + R(c))/2

# ---------------- 2. [BR] printed numbers (transcribed from rendered PDF) ----------------
BR350a = [R(-492), R(234), R(216)]              # p.41 (3.50a), units k^4H^2/(2^7 pi^4)
BR350g = [R(1157, 6), R(-400, 3), R(-56)]       # p.41 (3.50b)
BR351a = [R(-1795, 18), R(302, 9), R(160, 3)]   # p.41 (3.51a)
BR351c = [R(1157, 6), R(-400, 3), R(-56)]       # p.41 (3.51b)
BR422 = (R(-13, 3), R(2))                       # p.55 (4.22a,b), units k^4H^2/(2^6 pi^4)
BR51a = [R(-1795, 9), R(604, 9), R(320, 3), R(-52, 3)]   # p.55 (5.1a), units H^-2 (kH/4pi u)^4
BR51c = [R(1157, 3), R(-800, 3), R(-112), R(8)]          # p.55 (5.1b)
BR52A = [R(7180, 81), R(-2416, 81), R(-1280, 27), R(208, 27)]  # p.56 (5.2a)
BR52C = [R(319, 6), R(49, 3), R(-52), R(11)]             # p.56 (5.2b)
BR53a = [R(4309, 54), R(-1649, 27), R(-172, 9), R(5, 9)] # p.56 (5.3a)
BR53b = R(1, 6)                                          # p.56 (5.3b)

print("\n== [BR] internal chain ==")
# (3.27): a = (alpha+gamma)/3, c = gamma
for i, d in enumerate("abc"):
    print(f"(2{d}) (3.27) a=(al+ga)/3: {(BR350a[i]+BR350g[i])/3} vs (3.51a) {BR351a[i]};  c=ga: {BR350g[i]} vs (3.51b) {BR351c[i]}")
# 2^7 -> 2^8 unit: x2 ;  2^6 -> 2^8: x4
hat_from_BR = [(2*BR351a[i], 2*BR351c[i]) for i in range(3)] + [(4*BR422[0], 4*BR422[1])]
for i, d in enumerate("abcd"):
    print(f"(2{d}) (5.1) from (3.51)/(4.22): {hat_from_BR[i]} vs printed {(BR51a[i], BR51c[i])}",
          "OK" if hat_from_BR[i] == (BR51a[i], BR51c[i]) else "MISMATCH")
for i, d in enumerate("abcd"):
    a, c = BR51a[i], BR51c[i]
    print(f"(2{d}) chain: A3 {A3f(a,c)} (print {BR52A[i]}), C2 {C2f(a,c)} (print {BR52C[i]}, ratio {C2f(a,c)/BR52C[i]}),"
          f" h {hfun(a,c)} (print {BR53a[i]}), h from printed A3,C2: {R(3,2)*BR52A[i]-BR52C[i]/2}")
tota, totc = sum(BR51a), sum(BR51c)
print(f"[BR] totals: ahat {tota}, chat {totc}, h {hfun(tota,totc)} (print {BR53b}), sum(5.3a) {sum(BR53a)},"
      f" lambda {lamf(tota,totc)}, mu {muf(tota,totc)}, A3 {A3f(tota,totc)}, C2 {C2f(tota,totc)} (printed sum {sum(BR52C)})")

# ---------------- 3. project triples (2^7 units) ----------------
proj = {  # scheme B TW recipe (assemble.log section 7 / ledger summary of stage A)
 'a': ([-576, 1984, -1408], [R(673, 3), R(-2555, 3), R(1882, 3)]),
 'b': ([234, -460, 226], [R(-400, 3), R(668, 3), R(-268, 3)]),
 'c': ([216, -204, -12], [-56, 70, -14]),
 'd': ([-30, 0, 30], [4, 0, -4]),
}
blind_add = {'inGr_a': ([0, -2208, 2208], [0, 985, -985]), 'e': ([0, 912, -912], [0, -432, 432]), 'f': ([0, 0, 0], [0, 0, 0])}
schemeA = {'a': (R(-6445, 12), R(4441, 24)), 'b': (R(2315, 6), R(-5419, 24)), 'c': (R(453, 2), R(-62)), 'd': (R(-30), R(4))}

def hl(al, ga):  # per-diagram, 2^7 normalisation, 3-3-3-type (a = (al+ga)/3, c = ga)
    ahat, chat = 2*(R(al)+R(ga))/3, 2*R(ga)
    return dict(ahat=ahat, chat=chat, A3=A3f(ahat, chat), C2=C2f(ahat, chat), h=hfun(ahat, chat),
                lam=lamf(ahat, chat), mu=muf(ahat, chat), h_direct=(R(al)+10*R(ga))/18, lam_direct=-(R(al)+4*R(ga))/3)

print("\n== (2d) unit conversion: (4.22) 2^6 -> 2^7 (alpha, gamma) ==")
a43, c43 = BR422
a7, c7 = 2*a43, 2*c43
print(f"a43,c43 (2^6) {a43},{c43} -> a,c (2^7) {a7},{c7} -> gamma = c = {c7}, alpha = 3a - c = {3*a7 - c7};"
      f" assemble formula alpha = 6 a43 - 2 c43 = {6*a43 - 2*c43}, gamma = 2 c43 = {2*c43}")

print("\n== project scheme B (TW recipe), LUH^2 slot ==")
tot = [R(0), R(0)]
for d, (al, ga) in proj.items():
    r = hl(al[0], ga[0]); tot[0] += al[0]; tot[1] += ga[0]
    assert r['h'] == r['h_direct'] and r['lam'] == r['lam_direct']
    print(f"(2{d}) LUH^2 (al,ga)=({al[0]},{ga[0]}): ahat {r['ahat']} chat {r['chat']} A3 {r['A3']} C2 {r['C2']} h {r['h']} lam {r['lam']} mu {r['mu']}")
rt = hl(*tot)
print(f"TOTAL LUH^2 (al,ga)=({tot[0]},{tot[1]}): ahat {rt['ahat']} chat {rt['chat']} A3 {rt['A3']} C2 {rt['C2']} h {rt['h']} lam {rt['lam']} mu {rt['mu']}")

print("\n== project full triples: TW-recipe totals, blind additions, blind totals ==")
TW = [[sum(R(proj[d][k][i]) for d in proj) for i in range(3)] for k in range(2)]
add = [[sum(R(blind_add[d][k][i]) for d in blind_add) for i in range(3)] for k in range(2)]
BL = [[TW[k][i] + add[k][i] for i in range(3)] for k in range(2)]
print("TW total alpha", TW[0], "gamma", TW[1]); print("blind additions alpha", add[0], "gamma", add[1]); print("blind total alpha", BL[0], "gamma", BL[1])
for name, S in (("TW", TW), ("blind", BL)):
    slots = [hl(S[0][i], S[1][i]) for i in range(3)]
    print(f"  {name}: per-slot (h, lambda): LUH^2 {slots[0]['h_direct'],slots[0]['lam_direct']}, LUH*LE {slots[1]['h_direct'],slots[1]['lam_direct']},"
          f" LE^2 {slots[2]['h_direct'],slots[2]['lam_direct']};  P = {[sum(S[k]) for k in range(2)]}")
for d, (al, ga) in proj.items():
    print(f"  P(2{d}) = ({sum(map(R,al))}, {sum(map(R,ga))})")

print("\n== scheme A (A7 / A5 caches) LUH^2 ==")
totA = [sum(schemeA[d][0] for d in schemeA), sum(schemeA[d][1] for d in schemeA)]
for d, (al, ga) in schemeA.items():
    r = hl(al, ga); print(f"(2{d}) h {r['h']} lam {r['lam']} ahat {r['ahat']} chat {r['chat']} A3 {r['A3']} C2 {r['C2']}")
r = hl(*totA); print(f"scheme A total (al,ga) {totA}: h {r['h']} ({float(r['h']):.4f}) lam {r['lam']} mu {r['mu']} ahat {r['ahat']} chat {r['chat']} A3 {r['A3']} C2 {r['C2']}")
print(f"333-only alpha+10gamma: scheme A {totA[0]-schemeA['d'][0] + 10*(totA[1]-schemeA['d'][1])}, "
      f"scheme B {tot[0]-(-30) + 10*(tot[1]-4)}, [BR] {sum(BR350a) + 10*sum(BR350g)}")

print("\n== comparison with [BR] per diagram (LUH^2) ==")
for i, d in enumerate("abc"):
    al, ga = proj[d][0][0], proj[d][1][0]
    D = (al - BR350a[i], ga - BR350g[i])
    print(f"(2{d}) ours ({al},{ga}) [BR](3.50) ({BR350a[i]},{BR350g[i]}) diff {D}  dh {(D[0]+10*D[1])/18} dlam {-(D[0]+4*D[1])/3}")
D = (R(-84), R(63, 2))
lam_dir = (R(70), R(-7)); h_dir = (R(-154), R(77, 2))
print("D = h-part + lam-part:", (h_dir[0]+lam_dir[0], h_dir[1]+lam_dir[1]) == D,
      " h-part (h,lam)", ((h_dir[0]+10*h_dir[1])/18, -(h_dir[0]+4*h_dir[1])/3),
      " lam-part (h,lam)", ((lam_dir[0]+10*lam_dir[1])/18, -(lam_dir[0]+4*lam_dir[1])/3))
# uniqueness of the decomposition: h-blind direction (alpha+10 gamma = 0) = (10,-1); lam-blind (alpha + 4 gamma = 0) = (4,-1)
print("h-blind dir (10,-1): lam-part proportional?", lam_dir[0]/10 == -lam_dir[1], ";  lam-blind dir (4,-1): h-part proportional?", h_dir[0]/4 == -h_dir[1])
r = hl(*tot)
print(f"TOTAL ours h={r['h']} lam={r['lam']} mu={r['mu']}  vs [BR] h={BR53b} lam={lamf(tota,totc)} mu={muf(tota,totc)};  13 = 1/6 + 77/6 ? {R(1,6)+R(77,6)==13}")
print(f"(2a)+(2b) ours ({proj['a'][0][0]+proj['b'][0][0]}, {proj['a'][1][0]+proj['b'][1][0]}) [BR] ({BR350a[0]+BR350a[1]}, {BR350g[0]+BR350g[1]})")
# rho from QGSI (21a): rho = 6/k^2 (Heff^2 - H^2) -> rho = -(3/4) h G H^6 (Ht)^2/pi^3
print("QGSI (22) coefficient check: -(3/4) h / pi^3 with h=1/6 ->", R(3, 4)*R(1, 6), "= 1/8 (printed 1/(8 pi^3));  with h=13 ->", R(3, 4)*13)
