"""suite.py -- the 161 checks of the release's Mathematica suite (mathematica/PentagonChecks.wl), re-derived without
Mathematica.

Methods (never floating point as proof):
  EXACT-Qw   identity in Q(w), w = exp(i pi/10), with polynomials in a free variable where the claim has one
             (symtrig.py).  sqrt(5) is the Gauss sum G = z - z^2 - z^3 + z^4, z = w^4, shown to be +sqrt(5)
             by G^2 = 5 (exact) and G > 0 (certified).  A claim "x = sqrt(q)" is shown as x^2 = q (exact) and
             x >= 0, q >= 0 (certified).
  EXACT-Q    identity in Q or in Q[variables] (python-flint fmpq_mpoly), or exact integer square roots.
  EXACT-S    identity in Q(a, b, t)[S]/(S^2 - (a^2 - t^2)), derivatives by the chain rule S' = -t/S.
  ARB        strict inequality certified in Arb ball arithmetic at 200 bits; the margin printed is a certified
             lower bound of (left side - right side).
Controls.  EXACT checks: a named inner constant perturbed by 10^-6 must break the identity.  ARB inequalities:
the threshold raised by the margin's upper bound plus 10^-6 must fail (certified), which also shows the margin is
not understated by more than 10^-6.  ARB roundings: the printed decimal moved by one unit in its last place must
fail.
Cross-checks: the suite's Gamma data and pinwheel slice against the shared charts built from their definition
(tricontact.py, release_charts.py), and the monotonicity that the four case-4 cell bounds rely on.
The table CHECKS (ID, kind, place in the paper) is transcribed from the release's catalog; the claims themselves are
transcribed from PentagonChecks.wl into the code below.  The checks are computed when the module is imported;
run() prints the list and returns the verdict.
"""
import itertools, random
from fractions import Fraction as Q
import flint
import symtrig as ST
import tricontact as TC
import release_charts as RC

flint.ctx.prec = 200
arb, acb = flint.arb, flint.acb
DELTA = Q(1, 10 ** 6)

CHECKS = {     # section of the suite: (ID, kind in the suite, where the paper uses it, label), from checks_catalog.json and expected_checks.json
    "constants": [
        ("constants.kappa-radical", "EXACT", "Section 1", "sec:intro"),
        ("constants.sigma-radical", "EXACT", "Section 1", "sec:intro"),
        ("constants.acrit-radical", "EXACT", "Section 1", "sec:intro"),
        ("constants.density", "EXACT", "Section 1", "sec:intro"),
        ("constants.pentagon-area", "EXACT", "Section 1", "sec:intro"),
        ("constants.pythagorean", "EXACT", "Section 1", "sec:intro"),
        ("constants.golden-ratio", "EXACT", "Section 1", "sec:intro"),
        ("rounding.density", "EXACT", "Section 1", "sec:intro"),
        ("rounding.kappa", "EXACT", "Section 1", "sec:intro"),
        ("rounding.sigma", "EXACT", "Section 1", "sec:intro"),
        ("rounding.acrit", "EXACT", "Section 1", "sec:intro"),
        ("rounding.epsilonN", "EXACT", "Equation 2.1", "eqn:epsN"),
        ("constants.corrections-ordered", "EXACT", "Equation 2.2", "eqn:epsM"),
        ("constants.midpointer-rounded", "EXACT", "Lemma 4.8", "lemma:mid-172"),
        ("constants.sqrt8-kappa-rounded", "EXACT", "Lemma 4.2", "lemma:right"),
        ("constants.rational-inputs", "EXACT", "Equation 2.2", "eqn:epsM"),
    ],
    "triangle-bounds": [
        ("bound.lemma21", "EXACT", "Lemma 4.1", "lemma:21"),
        ("bound.right-gap", "EXACT", "Lemma 4.2", "lemma:right"),
        ("bound.midpointer", "EXACT", "Lemma 4.8", "lemma:mid-172"),
        ("bound.pseudo3", "EXACT", "Lemma 5.3", "calc:pseudo3"),
        ("bound.pseudo-table-111", "EXACT", "Lemma 8.3", "lemma:pd-nra-dimer"),
        ("bound.pseudo-table-110", "EXACT", "Lemma 8.3", "lemma:pd-nra-dimer"),
        ("bound.pseudo-table-100", "EXACT", "Lemma 8.3", "lemma:pd-nra-dimer"),
        ("bound.pseudo-table-11min", "EXACT", "Lemma 8.3", "lemma:pd-nra-dimer"),
        ("bound.obtuse-neighbor", "EXACT", "Lemma 8.13", "lemma:Nb"),
        ("bound.two-nonobtuse", "EXACT", "Section 9", "sec:obtuse"),
        ("bound.two-mcorrections", "EXACT", "Section 9", "sec:obtuse"),
        ("bound.three-m", "EXACT", "Section 9", "sec:obtuse"),
        ("bound.obtuse-adjacent", "EXACT", "Section 9", "sec:obtuse"),
        ("bound.obtuse-case1-circle", "EXACT", "Section 9", "sec:obtuse"),
        ("bound.obtuse-case1-right-boundary", "EXACT", "Section 9", "sec:obtuse"),
        ("bound.obtuse-case1-shared-chord", "EXACT", "Section 9", "sec:obtuse"),
        ("bound.case2-central", "EXACT", "Section 9", "sec:obtuse"),
        ("bound.case2-central-charged", "EXACT", "Section 9", "sec:obtuse"),
        ("bound.case2-small-radius", "EXACT", "Section 9", "sec:obtuse"),
        ("bound.case2-small-radius-charged", "EXACT", "Section 9", "sec:obtuse"),
        ("bound.case2-total-small", "EXACT", "Section 9", "sec:obtuse"),
        ("bound.obtuse-minimum", "EXACT", "Section 9", "sec:obtuse"),
        ("bound.case2-large-radius-central", "EXACT", "Section 9", "sec:obtuse"),
        ("bound.case2-total-large", "EXACT", "Section 9", "sec:obtuse"),
        ("bound.case3-equilateral", "EXACT", "Section 9", "sec:obtuse"),
        ("bound.case3-large-radius-central", "EXACT", "Section 9", "sec:obtuse"),
        ("bound.case3-total-small", "EXACT", "Section 9", "sec:obtuse"),
        ("bound.case3-total-large", "EXACT", "Section 9", "sec:obtuse"),
        ("bound.case5-center", "EXACT", "Section 9", "sec:obtuse"),
        ("bound.case5-total", "EXACT", "Section 9", "sec:obtuse"),
        ("bound.nonobtuse-two", "EXACT", "Section 10", "sec:nonobtuse"),
        ("bound.pseudo-area3-right", "EXACT", "Section B.4.4", "sec:pseudo-area3"),
        ("bound.pseudo1-preparation", "EXACT", "Section B.4.1", "sec:pseudo1"),
        ("bound.large-right-exclusion", "EXACT", "Section B.4.6", "sec:large"),
        ("bound.squeeze-side-cut", "EXACT", "Lemma 6.5", "lemma:squeeze-area"),
        ("bound.pent3-unshared-cut", "EXACT", "Lemma 5.11", "calc:pent3"),
        ("bound.C013-cap-below-epsN", "EXACT", "Lemma 5.5", "calc:pseudo-area3"),
        ("bound.BXZBPJW-stronger-cut", "EXACT", "Lemma 5.4", "calc:pseudo-area"),
        ("triangle.pythagorean.3", "EXACT", "Section 4", "sec:area"),
        ("triangle.pythagorean.5", "EXACT", "Section 4", "sec:area"),
        ("triangle.pythagorean.8", "EXACT", "Section 4", "sec:area"),
        ("triangle.pythagorean.7", "EXACT", "Section 4", "sec:area"),
        ("triangle.nonobtuse-equilateral", "EXACT", "Section 4", "sec:area"),
        ("triangle.area-permutations", "EXACT", "Section 4", "sec:area"),
        ("triangle.radius345", "EXACT", "Section 9", "sec:obtuse"),
    ],
    "obtuse-endpoints": [
        ("quadrilateral.cyclic.0", "EXACT", "Section 9", "sec:obtuse"),
        ("quadrilateral.cyclic.1", "EXACT", "Section 9", "sec:obtuse"),
        ("quadrilateral.cyclic.2", "EXACT", "Section 9", "sec:obtuse"),
        ("quadrilateral.cyclic.3", "EXACT", "Section 9", "sec:obtuse"),
        ("quadrilateral.cyclic.4", "EXACT", "Section 9", "sec:obtuse"),
        ("quadrilateral.right-nonempty.0", "EXACT", "Section 9", "sec:obtuse"),
        ("quadrilateral.right-nonempty.1", "EXACT", "Section 9", "sec:obtuse"),
        ("quadrilateral.right-nonempty.2", "EXACT", "Section 9", "sec:obtuse"),
        ("quadrilateral.right-nonempty.3", "EXACT", "Section 9", "sec:obtuse"),
        ("quadrilateral.right-nonempty.4", "EXACT", "Section 9", "sec:obtuse"),
        ("quadrilateral.right.0.1", "EXACT", "Section 9", "sec:obtuse"),
        ("quadrilateral.right.1.1", "EXACT", "Section 9", "sec:obtuse"),
        ("quadrilateral.right.1.2", "EXACT", "Section 9", "sec:obtuse"),
        ("quadrilateral.right.2.1", "EXACT", "Section 9", "sec:obtuse"),
        ("quadrilateral.right.2.2", "EXACT", "Section 9", "sec:obtuse"),
        ("quadrilateral.right.2.3", "EXACT", "Section 9", "sec:obtuse"),
        ("quadrilateral.right.2.4", "EXACT", "Section 9", "sec:obtuse"),
        ("quadrilateral.right.2.5", "EXACT", "Section 9", "sec:obtuse"),
        ("quadrilateral.right.3.1", "EXACT", "Section 9", "sec:obtuse"),
        ("quadrilateral.right.3.2", "EXACT", "Section 9", "sec:obtuse"),
        ("quadrilateral.right.4.1", "EXACT", "Section 9", "sec:obtuse"),
        ("case4.cell-lower-bound.1", "EXACT", "Section 9", "sec:obtuse"),
        ("case4.cell-lower-bound.2", "EXACT", "Section 9", "sec:obtuse"),
        ("case4.cell-lower-bound.3", "EXACT", "Section 9", "sec:obtuse"),
        ("case4.cell-lower-bound.4", "EXACT", "Section 9", "sec:obtuse"),
        ("trapezoid.second-derivative", "EXACT", "Section 9", "sec:obtuse"),
        ("trapezoid.radius-derivative", "EXACT", "Section 9", "sec:obtuse"),
    ],
    "gamma": [
        ("Gamma.diagonal-determinant", "EXACT", "Section 6.5", "sec:gamma"),
        ("Gamma.first-triangle", "EXACT", "Section 6.5", "sec:gamma"),
        ("Gamma.second-triangle", "EXACT", "Section 6.5", "sec:gamma"),
        ("Gamma.sum", "EXACT", "Section 6.5", "sec:gamma"),
        ("Gamma.stationary", "EXACT", "Section 6.5", "sec:gamma"),
        ("Gamma.second-derivative", "EXACT", "Section 6.5", "sec:gamma"),
        ("Gamma.strict-convexity", "EXACT", "Section 6.5", "sec:gamma"),
        ("Gamma.symmetry", "EXACT", "Section 6.5", "sec:gamma"),
        ("pinwheel.slice-stationary-parameter", "EXACT", "Lemma 4.11", "lemma:a0"),
        ("pinwheel.parameter-rounding", "EXACT", "Lemma 4.11", "lemma:a0"),
        ("pinwheel.slice-area-rounding", "EXACT", "Lemma 4.11", "lemma:a0"),
        ("Gamma.Heron-factor", "EXACT", "Section 6.5", "sec:gamma"),
        ("Gamma.positive-root-discriminant", "EXACT", "Section 6.5", "sec:gamma"),
        ("Gamma.raw-centered-identity", "EXACT", "Section A.7", "sec:shared"),
        ("Gamma.unique-minimum.-10", "EXACT", "Section 6.5", "sec:gamma"),
        ("Gamma.unique-minimum.-9", "EXACT", "Section 6.5", "sec:gamma"),
        ("Gamma.unique-minimum.-8", "EXACT", "Section 6.5", "sec:gamma"),
        ("Gamma.unique-minimum.-7", "EXACT", "Section 6.5", "sec:gamma"),
        ("Gamma.unique-minimum.-6", "EXACT", "Section 6.5", "sec:gamma"),
        ("Gamma.unique-minimum.-5", "EXACT", "Section 6.5", "sec:gamma"),
        ("Gamma.unique-minimum.-4", "EXACT", "Section 6.5", "sec:gamma"),
        ("Gamma.unique-minimum.-3", "EXACT", "Section 6.5", "sec:gamma"),
        ("Gamma.unique-minimum.-2", "EXACT", "Section 6.5", "sec:gamma"),
        ("Gamma.unique-minimum.-1", "EXACT", "Section 6.5", "sec:gamma"),
        ("Gamma.unique-minimum.0", "EXACT", "Section 6.5", "sec:gamma"),
        ("Gamma.unique-minimum.1", "EXACT", "Section 6.5", "sec:gamma"),
        ("Gamma.unique-minimum.2", "EXACT", "Section 6.5", "sec:gamma"),
        ("Gamma.unique-minimum.3", "EXACT", "Section 6.5", "sec:gamma"),
        ("Gamma.unique-minimum.4", "EXACT", "Section 6.5", "sec:gamma"),
        ("Gamma.unique-minimum.5", "EXACT", "Section 6.5", "sec:gamma"),
        ("Gamma.unique-minimum.6", "EXACT", "Section 6.5", "sec:gamma"),
        ("Gamma.unique-minimum.7", "EXACT", "Section 6.5", "sec:gamma"),
        ("Gamma.unique-minimum.8", "EXACT", "Section 6.5", "sec:gamma"),
        ("Gamma.unique-minimum.9", "EXACT", "Section 6.5", "sec:gamma"),
        ("Gamma.unique-minimum.10", "EXACT", "Section 6.5", "sec:gamma"),
    ],
    "contact-identities": [
        ("contact.slider-length", "EXACT", "Section A", "sec:coords"),
        ("contact.midpointer-length", "EXACT", "Section A", "sec:coords"),
        ("contact.reflection", "EXACT", "Section A", "sec:coords"),
        ("contact.midpoint-value", "EXACT", "Lemma 4.8", "lemma:mid-172"),
        ("contact.iceray-short-edge", "EXACT", "Section 6.5", "sec:gamma"),
        ("contact.iceray-unequal-boundary-edges", "EXACT", "Corollary 2.16", "cor:equal"),
        ("area.squared-sides-Heron", "EXACT", "Section A", "sec:coords"),
        ("area.determinant345", "EXACT", "Section A", "sec:coords"),
    ],
    "diagnostics": [
        ("diagnostic.area-determinant.1", "NUMERIC", "Section A", "sec:coords"),
        ("diagnostic.area-determinant.2", "NUMERIC", "Section A", "sec:coords"),
        ("diagnostic.area-determinant.3", "NUMERIC", "Section A", "sec:coords"),
        ("diagnostic.area-determinant.4", "NUMERIC", "Section A", "sec:coords"),
        ("diagnostic.area-determinant.5", "NUMERIC", "Section A", "sec:coords"),
        ("diagnostic.area-determinant.6", "NUMERIC", "Section A", "sec:coords"),
        ("diagnostic.area-determinant.7", "NUMERIC", "Section A", "sec:coords"),
        ("diagnostic.area-determinant.8", "NUMERIC", "Section A", "sec:coords"),
        ("diagnostic.area-determinant.9", "NUMERIC", "Section A", "sec:coords"),
        ("diagnostic.area-determinant.10", "NUMERIC", "Section A", "sec:coords"),
        ("diagnostic.area-determinant.11", "NUMERIC", "Section A", "sec:coords"),
        ("diagnostic.area-determinant.12", "NUMERIC", "Section A", "sec:coords"),
        ("diagnostic.area-determinant.13", "NUMERIC", "Section A", "sec:coords"),
        ("diagnostic.area-determinant.14", "NUMERIC", "Section A", "sec:coords"),
        ("diagnostic.area-determinant.15", "NUMERIC", "Section A", "sec:coords"),
        ("diagnostic.area-determinant.16", "NUMERIC", "Section A", "sec:coords"),
        ("diagnostic.area-determinant.17", "NUMERIC", "Section A", "sec:coords"),
        ("diagnostic.area-determinant.18", "NUMERIC", "Section A", "sec:coords"),
        ("diagnostic.area-determinant.19", "NUMERIC", "Section A", "sec:coords"),
        ("diagnostic.area-determinant.20", "NUMERIC", "Section A", "sec:coords"),
        ("diagnostic.rigid-area.1", "NUMERIC", "Section A", "sec:coords"),
        ("diagnostic.rigid-area.2", "NUMERIC", "Section A", "sec:coords"),
        ("diagnostic.rigid-area.3", "NUMERIC", "Section A", "sec:coords"),
        ("diagnostic.rigid-area.4", "NUMERIC", "Section A", "sec:coords"),
        ("diagnostic.rigid-area.5", "NUMERIC", "Section A", "sec:coords"),
        ("diagnostic.rigid-area.6", "NUMERIC", "Section A", "sec:coords"),
        ("diagnostic.rigid-area.7", "NUMERIC", "Section A", "sec:coords"),
        ("diagnostic.rigid-area.8", "NUMERIC", "Section A", "sec:coords"),
        ("diagnostic.rigid-area.9", "NUMERIC", "Section A", "sec:coords"),
        ("diagnostic.rigid-area.10", "NUMERIC", "Section A", "sec:coords"),
    ],
}

# ================================================================ exact side
RF, W = ST.RF, ST.W
def _rf_pow(self, n):
    """non-negative integer powers of an exact element (added here; symtrig.py is unchanged)"""
    n = int(n)
    if n < 0: raise ValueError("negative power")
    out = RF.of(1)
    for _ in range(n): out = out * self
    return out
RF.__pow__ = _rf_pow
K, S = ST.S.kappa, ST.S.sigma
X = ST.x                                              # free variable (t or x of the suite)
def C(q): return RF.of(q)
Z5 = RF(W ** 4)
G5 = Z5 - Z5 * Z5 - Z5 * Z5 * Z5 + Z5 * Z5 * Z5 * Z5  # Gauss sum, = sqrt(5)
AKe = 3 * S * K * (1 + K) / 2
AMINe, EPSMe = Q(1237, 1000), Q(1, 125)
EPSNe = AKe - AMINe
def angle(k10): return ST.Ang(0, 0, k10)               # k10 * pi/10

WV = (acb(0, 1) * acb.pi() / 10).exp()
def ev_poly(p):
    tot = acb(0)
    for e, c in zip(p.monoms(), p.coeffs()):
        if any(e[1:]): raise ValueError("not a constant")
        tot += acb(arb(c)) * WV ** e[0]
    return tot
def ev(r):
    """certified real value of an exact constant of Q(w)"""
    v = ev_poly(r.N) / ev_poly(r.D)
    if not v.imag.contains(0): raise ValueError("not real")
    return v.real
def zero(v):
    return v.is_zero() if isinstance(v, RF) else v == 0

def subsX(r, c):
    """substitute X = c (an exact constant) in an element of Q(w)(X)"""
    def sp(p):
        tot = C(0)
        for e, co in zip(p.monoms(), p.coeffs()):
            if e[1] or e[2]: raise ValueError("free angle present")
            tot = tot + RF(ST.CTX.from_dict({(e[0], 0, 0, 0): co})) * (c ** e[3] if e[3] else C(1))
        return tot
    return sp(r.N) / sp(r.D)
def dX(r):
    return RF(r.N.derivative(3) * r.D - r.N * r.D.derivative(3), r.D * r.D)

# ================================================================ Arb side
PI = arb.pi(); k = (PI / 5).cos(); s = (PI / 5).sin()
def fa(q): q = Q(q); return arb(flint.fmpq(q.numerator, q.denominator))
aK = 3 * s * k * (1 + k) / 2; amin = fa(AMINe); epsM = fa(EPSMe); epsN = aK - amin
SQ8 = arb(8).sqrt()
def tri(a, b, c):  return (2 * (a * a * b * b + b * b * c * c + c * c * a * a) - a ** 4 - b ** 4 - c ** 4).sqrt() / 4
def circ(a, b, r): return a * b * (a * (1 - b * b / (4 * r * r)).sqrt() + b * (1 - a * a / (4 * r * r)).sqrt()) / (4 * r)

# ================================================================ bookkeeping
RES = {}; BAD_CTRL = []; NCTRL = 0
def rec(cid, method, ok, detail, ctrl_ok, ctrl_text):
    global NCTRL
    NCTRL += 1
    if not ctrl_ok: BAD_CTRL.append((cid, ctrl_text))
    RES[cid] = dict(method=method, ok=bool(ok), detail=detail, ctrl=ctrl_ok, ctrl_text=ctrl_text)

def exact(cid, fn, method="EXACT-Qw", why=""):
    """fn(e) -> exact value that must be 0 at e = 0; at e = 10^-6 it must not be 0"""
    v = fn(Q(0)); ok = zero(v); c = not zero(fn(DELTA))
    rec(cid, method, ok, ("identity holds" if ok else "IDENTITY FAILS") + (f"; {why}" if why else ""), c, "perturbed constant breaks it")
def positive(cid, x, method="ARB", why=""):
    ok = bool(x > 0)
    c = bool(x - (x.upper() + fa(DELTA)) < 0)
    rec(cid, method, ok, (f"margin > {float(x.lower()):.6g}" if ok else f"NOT CERTIFIED: value {x.str(8)}") + (f"; {why}" if why else ""),
        c, "threshold raised by margin + 1e-6 fails")
def rounding(cid, x, d, p):
    d = Q(d); half = fa(Q(1, 2 * 10 ** p))
    ok = bool(half - abs(x - fa(d)) > 0)
    up = bool(half - abs(x - fa(d + Q(1, 10 ** p))) < 0); dn = bool(half - abs(x - fa(d - Q(1, 10 ** p))) < 0)
    rec(cid, "ARB", ok, f"|x - {float(d)}| < {float(Q(1, 2 * 10 ** p))}: " + (f"margin > {float((half - abs(x - fa(d))).lower()):.3g}" if ok else f"FAILS, x = {x.str(12)}"),
        up and dn, "last printed digit +-1 fails")

# ================================================================ foundations
FOUND = []
FOUND.append(("G^2 = 5 exactly and G > 0 (certified): G = sqrt(5)", (G5 * G5).same(5) and bool(ev(G5) > 0)))
FOUND.append(("exact kappa, sigma name cos(pi/5), sin(pi/5): certified enclosures overlap", ev(K).overlaps(k) and ev(S).overlaps(s) and bool(ev(S) > 0) and bool(ev(K) > 0)))

# ================================================================ constants (16)
exact("constants.kappa-radical", lambda e: K - (1 + G5 + e) / 4)
exact("constants.sigma-radical", lambda e: S * S - (10 + e - 2 * G5) / 16, why="sigma^2 = (10-2 sqrt5)/16 exactly; sigma > 0 and 10-2 sqrt5 > 0 certified")
assert bool(ev(10 - 2 * G5) > 0)
exact("constants.acrit-radical", lambda e: AKe * AKe - 9 * 5 * (5 + e + 2 * G5) / 256, why="a_crit^2 = 45(5+2 sqrt5)/256 exactly; both sides positive (certified)")
assert bool(ev(AKe) > 0)
exact("constants.density", lambda e: 5 * K * S / (2 * AKe) - (5 + e - G5) / 3)
exact("constants.pentagon-area", lambda e: 5 * K * S - (5 + e) * ST.S.sin(angle(4)) / 2)
exact("constants.pythagorean", lambda e: K * K + S * S - 1 - e)
exact("constants.golden-ratio", lambda e: 4 * K * K - 2 * K - 1 - e)
rounding("rounding.density", (5 - arb(5).sqrt()) / 3, Q(921311, 10 ** 6), 6)
rounding("rounding.kappa", k, Q(809, 1000), 3)
rounding("rounding.sigma", s, Q(5878, 10 ** 4), 4)
rounding("rounding.acrit", aK, Q(129036, 10 ** 5), 5)
rounding("rounding.epsilonN", epsN, Q(5336, 10 ** 5), 5)
positive("constants.corrections-ordered", epsN - epsM, why="and eps_M = 1/125 > 0 exactly")
rounding("constants.midpointer-rounded", (4 * k * k + s * s).sqrt(), Q(172149, 10 ** 5), 5)
rounding("constants.sqrt8-kappa-rounded", SQ8 * k, Q(2288, 1000), 3)
rec("constants.rational-inputs", "EXACT-Q", isinstance(AMINe, Q) and isinstance(EPSMe, Q) and AMINe == Q(1237, 1000) and EPSMe == Q(8, 1000),
    "a_min = 1237/1000 and eps_M = 8/1000 = 1/125 are exact rationals here",
    not isinstance(1.237, Q), "a float literal is not accepted as rational")

# ================================================================ triangle bounds (45)
d1 = fa(Q(43, 25)); n18 = fa(Q(9, 5))
P = positive
P("bound.lemma21", tri(fa(Q(21, 10)), 2 * k, 2 * k) - aK)
P("bound.right-gap", k * SQ8 - fa(Q(21, 10)))
P("bound.midpointer", (4 * k * k + s * s).sqrt() - d1)
P("bound.pseudo3", tri(d1, n18, n18) - (aK + epsN))
P("bound.pseudo-table-111", tri(n18, n18, n18) - (aK + fa(Q(112, 1000))))
P("bound.pseudo-table-110", tri(n18, n18, d1) - (aK + fa(Q(69, 1000))))
P("bound.pseudo-table-100", tri(n18, d1, d1) - (aK + 3 * epsM))
P("bound.pseudo-table-11min", tri(n18, n18, 2 * k) - (aK + epsM))
P("bound.obtuse-neighbor", tri(k * SQ8, 2 * k, d1) - (aK + epsN))
P("bound.two-nonobtuse", tri(k * SQ8, d1, d1) - (aK + 2 * epsN))
P("bound.two-mcorrections", tri(k * SQ8, d1, 2 * k) - (aK + 2 * epsM))
P("bound.three-m", tri(n18, n18, n18) - (aK + 3 * epsM + epsN))
P("bound.obtuse-adjacent", circ(2 * k, k * SQ8, arb(2)) - (aK + 2 * epsN))
P("bound.obtuse-case1-circle", (2 * k) ** 3 * (1 - (2 * k) ** 2 / 16) ** fa(Q(3, 2)) - (2 * aK + 4 * epsN))
P("bound.obtuse-case1-right-boundary", k * k * SQ8 + circ(2 * k, 2 * k, arb(2)) - (2 * aK + 4 * epsN))
P("bound.obtuse-case1-shared-chord", 4 * k * (1 - k * k / 4).sqrt() - d1 * arb(2).sqrt())
P("bound.case2-central", tri(2 * k, k * SQ8, k * SQ8) - fa(Q(173, 100)))
P("bound.case2-central-charged", tri(d1, k * SQ8, k * SQ8) - (fa(Q(173, 100)) + epsN))
P("bound.case2-small-radius", circ(2 * k, 2 * k, fa(Q(17, 10))) - fa(Q(108, 100)))
P("bound.case2-small-radius-charged", circ(2 * k, d1, fa(Q(17, 10))) - (fa(Q(108, 100)) + 2 * epsN))
P("bound.case2-total-small", fa(Q(173, 100)) + 2 * fa(Q(108, 100)) - 3 * aK)
P("bound.obtuse-minimum", circ(2 * k, 2 * k, arb(2)) - fa(Q(968, 1000)))
P("bound.case2-large-radius-central", k * (4 * fa(Q(17, 10)) ** 2 - 4 * k * k).sqrt() - fa(Q(241, 100)))
P("bound.case2-total-large", 2 * fa(Q(968, 1000)) + fa(Q(241, 100)) - (3 * aK + 5 * epsN))
P("bound.case3-equilateral", tri(k * SQ8, k * SQ8, k * SQ8) - fa(Q(22668, 10000)))
P("bound.case3-large-radius-central", SQ8 * k / 2 * (4 * fa(Q(17, 10)) ** 2 - 8 * k * k).sqrt() - fa(Q(26, 10)))
P("bound.case3-total-small", fa(Q(22668, 10000)) + 3 * fa(Q(108, 100)) - (4 * aK + 6 * epsN))
P("bound.case3-total-large", fa(Q(26, 10)) + 3 * fa(Q(968, 1000)) - (4 * aK + 6 * epsN))
P("bound.case5-center", circ(k * SQ8, k * SQ8, arb(2)) - fa(Q(245, 100)))
P("bound.case5-total", fa(Q(245, 100)) + 2 * fa(Q(968, 1000)) - (3 * aK + 5 * epsN))
P("bound.nonobtuse-two", amin + tri(n18, n18, d1) - 2 * epsM - 2 * aK)
P("bound.pseudo-area3-right", 2 * amin + n18 * k - (3 * aK + epsM))
P("bound.pseudo1-preparation", amin + tri(n18, n18, d1) - 2 * aK)
P("bound.large-right-exclusion", amin + d1 * k - (2 * aK + epsM))
P("bound.squeeze-side-cut", k * (fa(Q(58, 25)) ** 2 - (2 * k) ** 2).sqrt() - (aK + epsN))
P("bound.pent3-unshared-cut", tri(d1, d1, fa(Q(101, 50))) - (aK + 2 * epsN + epsM))
P("bound.C013-cap-below-epsN", epsN - 2 * epsM)
exact("bound.BXZBPJW-stronger-cut", lambda e: (Q(0) if ((2 * AMINe - Q(7, 1000)) - (2 * AMINe - EPSMe + e)) == Q(1, 1000) else Q(1)),
      method="EXACT-Q", why="(2 a_crit - 7/1000) - (2 a_crit - eps_M) = 1/1000 > 0; a_crit cancels")
def heron_rad(a, b, c): return 2 * (a * a * b * b + b * b * c * c + c * c * a * a) - a ** 4 - b ** 4 - c ** 4
for (a_, b_, c_, ar) in ((3, 4, 5, 6), (5, 12, 13, 30), (8, 15, 17, 60), (7, 24, 25, 84)):
    exact(f"triangle.pythagorean.{a_}", lambda e, a_=a_, b_=b_, c_=c_, ar=ar: Q(heron_rad(a_, b_, c_)) - 16 * (ar + e) ** 2,
          method="EXACT-Q", why=f"16 area^2 = {heron_rad(a_, b_, c_)} = 16*{ar}^2")
exact("triangle.nonobtuse-equilateral", lambda e: Q(heron_rad(2, 2, 2)) - 16 * (3 + e), method="EXACT-Q", why="radicand 48 = 16*3, so area = sqrt(3)")
exact("triangle.area-permutations", lambda e: Q(len({heron_rad(*p) for p in itertools.permutations((2, 3, 4))}) - 1) + e,
      method="EXACT-Q", why="the radicand is symmetric; all six orders give 135")
exact("triangle.radius345", lambda e: Q(3 * 4 * 5, 4 * 6) - Q(5, 2) - e, method="EXACT-Q", why="Heron(3,4,5) = 6 exactly (radicand 576)")

# ================================================================ obtuse endpoints (27)
D0e, D1e = 2 * K, C(Q(43, 25))
D0a, D1a = 2 * k, d1
for j in range(5):
    sides_e = [D1e] * j + [D0e] * (4 - j); sides_a = [D1a] * j + [D0a] * (4 - j)
    p = sum(sides_a) / 2; cyc = arb(1)
    for t in sides_a: cyc = cyc * (p - t)
    target = 2 * aK + j * epsN
    P(f"quadrilateral.cyclic.{j}", cyc.sqrt() - target)
    # Mathematica: DeleteDuplicates[Permutations[sides]]; reproduced as index-lexicographic order with duplicates removed
    seen = []; perms = []
    for idx in itertools.permutations(range(4)):
        key = tuple(j_ < j for j_ in idx)              # which positions carry d1
        if key not in seen: seen.append(key); perms.append(idx)
    def arrangements(sd, strict=False):
        out_, ties = [], 0
        for idx in perms:
            q = [sd[i] for i in idx]
            dlt = q[0] * q[0] + q[1] * q[1] - q[2] * q[2] - q[3] * q[3]
            z = dlt.is_zero(); ties += z                      # ties decided exactly
            if (z and not strict) or (not z and bool(ev(dlt) < 0)): out_.append(idx)   # other signs certified
        return out_, ties
    right, ties = arrangements(sides_e)
    strict, _ = arrangements(sides_e, strict=True)
    pert, _ = arrangements([C(Q(3, 2))] * j + [D0e] * (4 - j))   # d1 moved below d0
    rec(f"quadrilateral.right-nonempty.{j}", "EXACT-Qw", len(right) > 0,
        f"{len(right)} right arrangements (sum of squared legs <= sum of the other two squared); {ties} exact ties; other signs certified",
        strict != right or pert != right, "the strict test or d1 = 3/2 changes the set")
    for n, idx in enumerate(right, 1):
        q = [sides_a[i] for i in idx]
        total = q[0] * q[1] / 2 + tri(q[2], q[3], (q[0] * q[0] + q[1] * q[1]).sqrt())
        P(f"quadrilateral.right.{j}.{n}", total - target)
lo = k * SQ8; hi = 4 * k * (1 - k * k / 4).sqrt(); grid = [lo + (hi - lo) * i / 4 for i in range(5)]
for i in range(1, 5):
    P(f"case4.cell-lower-bound.{i}", tri(2 * k, 2 * k, grid[i]) + circ(2 * k, grid[i - 1], arb(2)) - (2 * aK + 4 * epsN))

class SR:
    """element P + Q*S of Q(a,b,t)[S]/(S^2 - (a^2 - t^2)); P, Q fractions (num, den) of fmpq_mpoly"""
    ctx = flint.fmpq_mpoly_ctx.get(("a", "b", "t"), "lex")
    a, b, t = ctx.gens(); one = a ** 0; R2 = a ** 2 - t ** 2
    def __init__(self, P=(None, None), Qp=(None, None)):
        z = (0 * SR.one, SR.one)
        self.P = P if P[0] is not None else z; self.Q = Qp if Qp[0] is not None else z
    @staticmethod
    def fadd(x, y): return (x[0] * y[1] + y[0] * x[1], x[1] * y[1])
    @staticmethod
    def fmul(x, y): return (x[0] * y[0], x[1] * y[1])
    @staticmethod
    def fder(x): return (x[0].derivative(2) * x[1] - x[0] * x[1].derivative(2), x[1] * x[1])
    def __add__(self, o): return SR(SR.fadd(self.P, o.P), SR.fadd(self.Q, o.Q))
    def deriv(self):
        # d(P + Q S) = P' + Q' S + Q S',  S' = -t/S = -t S / (a^2 - t^2)
        return SR(SR.fder(self.P), SR.fadd(SR.fder(self.Q), SR.fmul(self.Q, (-SR.t, SR.R2))))
    def is_zero(self): return self.P[0] == 0 and self.Q[0] == 0
a_, b_, t_ = SR.a, SR.b, SR.t
def trap(e):
    f = SR(Qp=(b_ + t_, SR.one))
    target = SR(Qp=(b_ * a_ ** 2 + 3 * a_ ** 2 * t_ - 2 * t_ ** 3 + flint.fmpq(e.numerator, e.denominator) * SR.one, SR.R2 ** 2))   # (a^2-t^2)^(-3/2) = S/(a^2-t^2)^2
    return f.deriv().deriv() + target
rec("trapezoid.second-derivative", "EXACT-S", trap(Q(0)).is_zero(),
    "d^2/dt^2[(b+t) sqrt(a^2-t^2)] = -(b a^2 + 3 a^2 t - 2 t^3)/(a^2-t^2)^(3/2), identity in Q(a,b,t)[S]",
    not trap(DELTA).is_zero(), "perturbed constant breaks it")
def rad(e):
    f = SR(P=(a_ ** 2 * (a_ ** 2 + b_ ** 2 + 2 * b_ * t_), 4 * SR.R2))
    tgt = SR(P=(-(a_ ** 2 * (b_ + t_) * (a_ ** 2 + b_ * t_) + flint.fmpq(e.numerator, e.denominator) * SR.one), 2 * SR.R2 ** 2))
    return f.deriv() + tgt
rec("trapezoid.radius-derivative", "EXACT-Q", rad(Q(0)).is_zero(),
    "d/dt[a^2(a^2+b^2+2bt)/(4(a^2-t^2))] = a^2(b+t)(a^2+bt)/(2(a^2-t^2)^2), identity in Q(a,b,t)",
    not rad(DELTA).is_zero(), "perturbed constant breaks it")

# ================================================================ Gamma (35)
def GA(t, e=Q(0)): return 2 * AKe + (S + e) * t * t
def cen(e=Q(0)):
    return [(C(0), C(0)), ((6 * K - 1) / 4 - S * X, 3 * K * S + K * X), (1 + K + e, X), ((6 * K - 1) / 4 + S * X, -3 * K * S + K * X)]
def det2(p, q): return p[0] * q[1] - p[1] * q[0]
exact("Gamma.diagonal-determinant", lambda e: det2((1 + K, X), (-2 * S * X, (6 + e) * K * S)) / 2 - GA(X))
exact("Gamma.first-triangle", lambda e: det2(cen(e)[2], cen(e)[1]) / 2 - (AKe + X / 4 + S * X * X / 2))
exact("Gamma.second-triangle", lambda e: -det2(cen(e)[2], cen(e)[3]) / 2 - (AKe - X / 4 + S * X * X / 2))
exact("Gamma.sum", lambda e: det2(cen(e)[2], cen(e)[1]) / 2 - det2(cen()[2], cen()[3]) / 2 - GA(X))
exact("Gamma.stationary", lambda e: subsX(dX(GA(X, e) + e * X), C(0)))
exact("Gamma.second-derivative", lambda e: dX(dX(GA(X))) - 2 * (S + e))
positive("Gamma.strict-convexity", 2 * s)
exact("Gamma.symmetry", lambda e: GA(X) - GA(-X) - e * X)
def bp(u, e=Q(0)): return S * u * u + (K - 1 + e) * u + S * (4 * K + 1)
xstar_e = (1 - K) / (2 * S); xstar = (1 - k) / (2 * s)
exact("pinwheel.slice-stationary-parameter", lambda e: subsX(dX(bp(X, e)), xstar_e))
rec("pinwheel.parameter-rounding", "ARB", bool(fa(Q(1, 200000)) - abs(xstar - fa(Q(16246, 10 ** 5))) > 0),
    f"|(1-kappa)/(2 sigma) - 0.16246| < 1/200000: margin > {float((fa(Q(1, 200000)) - abs(xstar - fa(Q(16246, 10 ** 5)))).lower()):.3g}",
    bool(fa(Q(1, 200000)) - abs(xstar - fa(Q(16247, 10 ** 5))) < 0), "0.16247 fails")
bstar = s * xstar * xstar + (k - 1) * xstar + s * (4 * k + 1)
rec("pinwheel.slice-area-rounding", "ARB", bool(fa(Q(1, 200000)) - abs(bstar / 2 - fa(Q(123719, 10 ** 5))) > 0),
    f"|B(x*)/2 - 1.23719| < 1/200000: margin > {float((fa(Q(1, 200000)) - abs(bstar / 2 - fa(Q(123719, 10 ** 5)))).lower()):.3g}",
    bool(fa(Q(1, 200000)) - abs(bstar / 2 - fa(Q(123720, 10 ** 5))) < 0), "1.23720 fails")
def sides_slice(e=Q(0)): return [4 * K * K + X * X, 4 * K * K + X * X / (4 * K * K), (1 + K) ** 2 + (S - X + e) ** 2]
def heron_sq(sd): return 2 * (sd[0] * sd[1] + sd[1] * sd[2] + sd[2] * sd[0]) - (sd[0] * sd[0] + sd[1] * sd[1] + sd[2] * sd[2])
exact("Gamma.Heron-factor", lambda e: heron_sq(sides_slice(e)) - 4 * bp(X) * bp(X))
exact("Gamma.positive-root-discriminant", lambda e: (K - 1) ** 2 - 4 * S * S * (4 * K + 1) + (13 + e + 15 * G5) / 8,
      why="so disc(B) < 0 and B > 0 since sigma > 0")
exact("Gamma.raw-centered-identity", lambda e: (bp(X) + bp(2 * S - X, e)) / 2 - GA(X - S))
for i in range(-10, 11):
    if i == 0: exact("Gamma.unique-minimum.0", lambda e: GA(C(0)) - 2 * AKe - e)
    else: positive(f"Gamma.unique-minimum.{i}", s * fa(Q(i, 1000)) ** 2, why="GammaArea(t) - 2 a_crit = sigma t^2")

# ================================================================ contact identities (8)
def ell2(x, al):
    return 1 + (S - x) ** 2 + K * K - 2 * (S - x) * ST.S.cos(al + angle(3)) + 2 * K * ST.S.sin(al + angle(3))
A0 = angle(0)
exact("contact.slider-length", lambda e: ell2(X, A0) - (4 * K * K + X * X + e))
exact("contact.midpointer-length", lambda e: ell2(X, angle(2)) - ((1 + K) ** 2 + (S - X) ** 2 + e),
      why="this is the contact at alpha = pi/5 (the shear contact of Gamma), not the paper's midpointer contact")
exact("contact.reflection", lambda e: ell2(X, ST.a) - ell2(2 * S - X + e, angle(4) - ST.a))
exact("contact.midpoint-value", lambda e: ell2(S, A0) - (4 * K * K + S * S + e), why="equal radicands, so equal square roots")
exact("contact.iceray-short-edge", lambda e: 4 * K * K + (S / (2 * K)) ** 2 - Q(11, 4) - e)
positive("contact.iceray-unequal-boundary-edges", (4 * k * k + s * s).sqrt() - arb(11).sqrt() / 2)
hctx = flint.fmpq_mpoly_ctx.get(("a", "b", "c"), "lex"); ha, hb, hc = hctx.gens()
exact("area.squared-sides-Heron", lambda e: (2 * (ha ** 2 * hb ** 2 + hb ** 2 * hc ** 2 + hc ** 2 * ha ** 2) - ha ** 4 - hb ** 4 - hc ** 4
       - (ha + hb + hc) * (-ha + hb + hc) * (ha - hb + hc) * (ha + hb - hc) + flint.fmpq(e.numerator, e.denominator) * ha ** 0),
      method="EXACT-Q", why="polynomial identity in Q[a,b,c]")
exact("area.determinant345", lambda e: Q(3 * 4 - 0 * 0, 2) - (Q(24, 4) + e), method="EXACT-Q", why="det/2 = 6; Heron(3,4,5) = sqrt(576)/4 = 6")

# ================================================================ diagnostics (30)
dctx = flint.fmpq_mpoly_ctx.get(("x1", "y1", "x2", "y2", "x3", "y3", "c", "s"), "lex")
x1, y1, x2, y2, x3, y3, cc, ss = dctx.gens()
def sq(u, v): return u * u + v * v
L1, L2, L3 = sq(x2 - x1, y2 - y1), sq(x3 - x2, y3 - y2), sq(x1 - x3, y1 - y3)
DET = (x2 - x1) * (y3 - y1) - (y2 - y1) * (x3 - x1)
D1_ok = (2 * (L1 * L2 + L2 * L3 + L3 * L1) - (L1 ** 2 + L2 ** 2 + L3 ** 2) - 4 * DET ** 2) == 0
D1_ctrl = (2 * (L1 * L2 + L2 * L3 + L3 * L1) - (L1 ** 2 + L2 ** 2 + L3 ** 2) - 4 * DET ** 2 + x1) != 0
rot = lambda u, v: (cc * u - ss * v, ss * u + cc * v)
p2 = rot(x2 - x1, y2 - y1); p3 = rot(x3 - x1, y3 - y1)
D2_ok = (p2[0] * p3[1] - p2[1] * p3[0] - (cc * cc + ss * ss) * DET) == 0
D2_ctrl = (p2[0] * p3[1] - p2[1] * p3[0] - DET) != 0
rng = random.Random(20261118)
for n in range(1, 21):
    pts = [(fa(Q(rng.randrange(-2 * 10 ** 12, 2 * 10 ** 12), 10 ** 12)), fa(Q(rng.randrange(-2 * 10 ** 12, 2 * 10 ** 12), 10 ** 12))) for _ in range(3)]
    sides = [((pts[(i + 1) % 3][0] - pts[i][0]) ** 2 + (pts[(i + 1) % 3][1] - pts[i][1]) ** 2).sqrt() for i in range(3)]
    ref = abs((pts[1][0] - pts[0][0]) * (pts[2][1] - pts[0][1]) - (pts[1][1] - pts[0][1]) * (pts[2][0] - pts[0][0])) / 2
    diff = abs(tri(*sides) - ref); ok = bool(diff < fa(Q(1, 10 ** 40)))
    rec(f"diagnostic.area-determinant.{n}", "EXACT-Q + sample", D1_ok and ok,
        "identity 16 Heron^2 = (2 det/2)^2 proved in Q[x1..y3]; sample at a random rational triangle agrees to 1e-40", D1_ctrl, "perturbed identity is not zero")
for n in range(1, 11):
    th = fa(Q(rng.randrange(-314159, 314159), 10 ** 5)); c_, s_ = th.cos(), th.sin()
    pts = [(fa(Q(rng.randrange(-2 * 10 ** 12, 2 * 10 ** 12), 10 ** 12)), fa(Q(rng.randrange(-2 * 10 ** 12, 2 * 10 ** 12), 10 ** 12))) for _ in range(3)]
    tr = [(c_ * p[0] - s_ * p[1] + fa(Q(3, 7)), s_ * p[0] + c_ * p[1] - fa(Q(5, 11))) for p in pts]
    d = lambda q: (q[1][0] - q[0][0]) * (q[2][1] - q[0][1]) - (q[1][1] - q[0][1]) * (q[2][0] - q[0][0])
    ok = bool(abs(d(pts) - d(tr)) < fa(Q(1, 10 ** 40)))
    rec(f"diagnostic.rigid-area.{n}", "EXACT-Q + sample", D2_ok and ok,
        "identity det(R p, R q) = (c^2 + s^2) det(p, q) proved in Q[...]; with c^2 + s^2 = 1; sample agrees to 1e-40", D2_ctrl, "dropping the factor c^2 + s^2 is not an identity")

# ================================================================ cross-checks
XR = []
def xr(cond, text, note=None): XR.append((bool(cond), text, note))
# Gamma data against the release's charts
TT = []
for name in ("sh_pinwheel", "sh_lj1", "sh_lj2", "sh_tj3"):
    Pc, Lst, dfc, fr = TC.G(ST.S, name, A0, angle(2), S + X)
    (ax, ay, _), (bx, by, _), (cx, cy, _) = Pc
    area = ((bx - ax) * (cy - ay) - (by - ay) * (cx - ax)) / 2
    plus = (area - (AKe + X / 4 + S * X * X / 2)).is_zero(); minus = (area - (AKe - X / 4 + S * X * X / 2)).is_zero()
    Pm, *_ = TC.G(ST.S, name, A0, angle(2), S - X)
    (ax, ay, _), (bx, by, _), (cx, cy, _) = Pm
    area_m = ((bx - ax) * (cy - ay) - (by - ay) * (cx - ax)) / 2
    tot = (area + area_m - GA(X)).is_zero()
    TT.append((name, plus, minus, tot))
xr(all(t_[1] and t_[3] for t_ in TT),
   "Gamma: in each of the release's shared charts pinw, LJ1, LJ2, TJ3 at (alpha_bar, beta_bar, x_bar) = (0, pi/5, sigma + t) the triangle "
   "has area a_crit + t/4 + sigma t^2/2 (the suite's first triangle), and with x_bar = sigma - t (the second triangle, pairing rule) the dimer "
   "has area 2 a_crit + sigma t^2 (exact, independent construction tricontact.G)")
XR[-1] = XR[-1][:2] + ("; ".join(f"{n}: +t/4 {p}, -t/4 {m}, dimer {d}" for n, p, m, d in TT),)
# suite's Gamma centres: squared side lengths against the chart's triangle
Pc, *_ = TC.G(ST.S, "sh_lj2", A0, angle(2), S + X)
def d2(p, q): return (p[0] - q[0]) ** 2 + (p[1] - q[1]) ** 2
chart_sides = [d2(Pc[i], Pc[(i + 1) % 3]) for i in range(3)]
cs = cen(); suite_sides = [d2(cs[0], cs[1]), d2(cs[1], cs[2]), d2(cs[2], cs[0])]
match = any(all(a_.same(b_) for a_, b_ in zip(chart_sides, perm)) for perm in itertools.permutations(suite_sides))
xr(match, "Gamma: the suite's hard-coded centres (A, B, C) have the same squared side lengths as the LJ2 chart's triangle (exact): congruent")
# pinwheel slice against the release's pinwheel chart
L = RC.c_pinwheel(ST.S, A0, A0, X)
chart_sl = [ell2(L[0][0], L[0][1]), ell2(L[1][0], L[1][1]), ell2(L[2][0], L[2][1])]
match = any(all(a_.same(b_) for a_, b_ in zip(chart_sl, perm)) for perm in itertools.permutations(sides_slice()))
xr(match, "pinwheel slice: the suite's three squared sides {4k^2+x^2, 4k^2+x^2/(4k^2), (1+k)^2+(s-x)^2} are the squared pair lengths "
          "of the release's pinwheel chart at alpha = beta = 0, x_gamma = x (exact; pair length by the formula of ell2)")
XR[-1] = XR[-1][:2] + ("pinwheel chart at alpha = beta = 0, x_gamma = x: " + ", ".join(f"{nm} = {'x' if L[i][0].same(X) else ('x/(2 kappa)' if L[i][0].same(X / (2 * K)) else 'other')}" for i, nm in ((0, "x_alpha"), (1, "x_beta"))),)
# the monotonicity behind the four case-4 cell bounds (stated in a comment of PentagonChecks.wl, not checked by the suite)
def deriv_sign(f, a0, a1, sign, depth=0):
    z = (a0 + a1) / 2 + arb(0, 1) * (a1 - a0) / 2
    d = f(flint.arb_series([z, 1], prec=2)).coeffs()[1]
    if (bool(d > 0) if sign > 0 else bool(d < 0)): return 1
    if depth > 30: return None
    m = (a0 + a1) / 2; l = deriv_sign(f, a0, m, sign, depth + 1); r = deriv_sign(f, m, a1, sign, depth + 1)
    return None if l is None or r is None else l + r
lo_lo, hi_hi = lo.lower(), hi.upper()
nH = deriv_sign(lambda z: z / 4 * (16 * k * k - z * z).sqrt(), lo.upper() + fa(Q(1, 10 ** 6)), hi_hi, -1)
nC = deriv_sign(lambda z: k * z / 4 * (2 * k * (1 - z * z / 16).sqrt() + z * (1 - k * k / 4).sqrt()), lo_lo, hi_hi, +1)
xr(nH is not None and nC is not None,
   f"on [kappa sqrt8, 4 kappa sqrt(1 - kappa^2/4)] Heron(2k,2k,z) is non-increasing (proved: d/dz = (16k^2 - 2z^2)/(4 sqrt(16k^2 - z^2)) <= 0 "
   f"for z^2 >= 8k^2; the formula covers the endpoint; certified negative from kappa sqrt8 + 1e-6 on, {nH} boxes) and CircleArea(2k,z,2) increases ({nC} boxes, certified, Arb series): "
   f"so each cell bound, taken at opposite ends, is a lower bound on the whole cell")

# ================================================================ report
def run():
    """prints every check with its verdict; True when all 161 agree, every control fails and every cross-check holds"""
    pr = print
    pr("Foundations")
    for t_, ok in FOUND: pr(f"  {'yes' if ok else 'NO '}  {t_}")
    allids = [c[0] for sec in CHECKS.values() for c in sec]
    miss = [i for i in allids if i not in RES]; extra = [i for i in RES if i not in allids]
    pr(f"Checks of the suite: {len(allids)} in {len(CHECKS)} sections; reproduced here: {len(RES)}")
    pr(f"  not reproduced: {miss if miss else 'none'};  reproduced but not in the suite: {extra if extra else 'none'}")
    for sec, rows in CHECKS.items():
        pr(f"\n[{sec}] {len(rows)} checks")
        for cid, kind, ref, label in rows:
            r = RES.get(cid)
            if r is None: pr(f"  NOT REPRODUCED  {cid}"); continue
            pr(f"  {'agrees' if r['ok'] else 'DISAGREES':9s} {cid:44s} {kind:7s} {ref + ' [' + label + ']':38s} {r['method']:9s} {r['detail']}" + ("" if r["ctrl"] else "   CONTROL DID NOT FAIL"))
    pr("\nCross-checks")
    for ok, text, note in XR:
        pr(f"  {'yes' if ok else 'NO '}  {text}")
        if note: pr("       " + note)
    from collections import Counter
    kinds = Counter(k for sec in CHECKS.values() for (_, k, _, _) in sec); bym = Counter(r["method"] for r in RES.values())
    dis = [cid for cid, r in RES.items() if not r["ok"]]
    pr(f"\nSummary\n  checks reproduced: {len(RES)} of {len(allids)} ({dict(kinds)}); disagreements: {dis if dis else 'none'}")
    pr(f"  methods: {dict(bym)}")
    pr(f"  controls run: {NCTRL}; controls that did not fail: {BAD_CTRL if BAD_CTRL else 'none'}")
    for j in range(5):
        if len([i for i in allids if i.startswith(f"quadrilateral.right.{j}.")]) != len([i for i in RES if i.startswith(f"quadrilateral.right.{j}.")]): return False
    return not miss and not extra and not dis and not BAD_CTRL and all(ok for ok, _, _ in XR) and all(ok for _, ok in FOUND)
