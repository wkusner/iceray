"""banana_domain.py -- the identities used in the proof that the six boxes of theta_banana describe the contact domain.

The proof (by hand) gives the contact domain D column by column,
      t0 <= t <= 0:      IV(t) <= l <= I(t);     0 <= t <= t1:   IV(t) <= l <= II(t);     t1 <= t <= pi/5:   III(t) <= l <= II(t),
and nothing outside t0 <= t <= pi/5 (t1 = -t0 = pi/5 - th_ks), from which the table of boxes follows.  Beyond the
identities of banana_identities.py it uses three more, checked here exactly (SymPy, division modulo C^2 + S^2 = 1, K^2 + G^2 = 1):
   F1  kappa - cos t cos(t + pi/5) = (kappa - cos(2t + pi/5))/2          [so I(t) - II(t) has the sign of kappa - cos(2t + pi/5)]
   F2  on h = sigma, with u, v = cos, sin of (phi + pi/5)/2:  X v - Y u = 0       [so t = (phi + pi/5)/2 on curve II]
   F3  on the line phi = -pi/5, c = p + Rot(-pi/5)(kappa, s):  X Y' - Y X' = 2 kappa   [so t increases with s along line I]
Controls: each with one term altered must fail.
Second part, NUMERICAL (floats; a check on the hand proof, not a proof): the definition of D against the column
description at random points of [-0.7, 0.7] x [1.3, 2.01] and at points within 1e-3 and 1e-6 of each of the six special
points; points within 1e-9 of a boundary curve are not counted.  Control: the description with curve I in place of II
in the middle column.
"""
import math, random
import sympy as sp

C, S, h, K, G, s = sp.symbols("C S h K G s")
REL = [C**2 + S**2 - 1, K**2 + G**2 - 1]
zero = lambda e: sp.reduced(sp.expand(e), REL, C, S, K, G, h, s, domain="QQ")[1] == 0
# F1: C, S = cos t, sin t
F1 = K - C * (C * K - S * G) - (K - ((C * C - S * S) * K - 2 * C * S * G)) / 2
F1x = K - C * (C * K - S * G) - (K - ((C * C - S * S) * K + 2 * C * S * G)) / 2
# F2: C, S = u, v; cos(phi + pi/5) = u^2 - v^2, sin(phi + pi/5) = 2 u v; with h = sigma, c - p = Rot(phi)(kappa, sigma) = Rot(phi + pi/5)(1, 0)
F2 = (1 + C * C - S * S) * S - 2 * C * S * C
F2x = (1 + C * C - S * S) * S - 2 * C * S * S
# F3: X = 1 + K^2 + s G, Y = -K G + s K (Rot(-pi/5)(kappa, s)); derivative in s
X3 = 1 + K * K + s * G; Y3 = -K * G + s * K
F3 = X3 * sp.diff(Y3, s) - Y3 * sp.diff(X3, s) - 2 * K
F3x = X3 * sp.diff(Y3, s) - Y3 * sp.diff(X3, s) - K

KF, GF = math.cos(math.pi / 5), math.sin(math.pi / 5); KS = math.sqrt(4 * KF * KF + GF * GF); T1 = math.pi / 5 - math.acos(2 * KF / KS)
cI = lambda t: 2 * KF / math.cos(t + math.pi / 5); cII = lambda t: 2 * math.cos(t); cIII = lambda t: 2 * KF / math.cos(t - math.pi / 5)
cIV = lambda t: math.cos(t) + math.sqrt(max(math.cos(t) ** 2 - GF * GF, 0.0))
def in_D(t, l):
    """by the definition: kappa <= r <= 1 and |arg(c - p) - atan(h/kappa)| <= pi/5; None if within 1e-9 of deciding otherwise."""
    x1 = l * math.cos(t) - 1; y = l * math.sin(t); r2 = x1 * x1 + y * y
    v = [r2 - KF * KF, 1 - r2]
    if min(v) < -1e-9: return False
    if min(v) < 1e-9 or x1 <= 0: return None
    phi = math.atan2(y, x1) - math.atan(math.sqrt(r2 - KF * KF) / KF); w = math.pi / 5 - abs(phi)
    return None if abs(w) < 1e-9 else w > 0
def columns(t, l, wrong=False):
    if t < -T1 - 1e-9 or t > math.pi / 5 + 1e-9: return False
    lo, hi = (cIV(t), cI(t)) if t <= 0 else (cIV(t), cI(t) if wrong else cII(t)) if t <= T1 else (cIII(t), cII(t))
    if min(abs(l - lo), abs(l - hi), abs(t), abs(t - T1), abs(t + T1), abs(t - math.pi / 5)) < 1e-9: return None
    return lo <= l <= hi
def sample(n, seed, wrong=False):
    rng = random.Random(seed); sp_ = [(-T1, KS), (0.0, 2.0), (T1, KS), (math.pi / 5, 2 * KF), (0.0, 1 + KF), (math.pi / 10, math.sqrt(2 + 2 * KF))]
    pts = [(rng.uniform(-0.7, 0.7), rng.uniform(1.3, 2.01)) for _ in range(n)]
    pts += [(t + d * rng.uniform(-1, 1), l + d * rng.uniform(-1, 1)) for (t, l) in sp_ for d in (1e-3, 1e-6) for _ in range(n // 20)]
    bad = cnt = ins = 0; w = None
    for (t, l) in pts:
        a, b = in_D(t, l), columns(t, l, wrong)
        if a is None or b is None: continue
        cnt += 1; ins += a
        if a != b: bad += 1; w = w or (t, l, a)
    return cnt, ins, bad, w

def run():
    """the three identities, the numerical comparison and its control"""
    print("banana_domain.py -- identities for the description of the contact domain by columns (SymPy %s)" % sp.__version__)
    ok = True
    for name, e, bad in (("F1  kappa - cos t cos(t + pi/5) = (kappa - cos(2t + pi/5))/2", F1, F1x), ("F2  t = (phi + pi/5)/2 on curve II", F2, F2x), ("F3  X Y' - Y X' = 2 kappa along line I", F3, F3x)):
        a, b = zero(e), zero(bad); ok = ok and a and not b
        print("   %-4s control %-6s %s" % ("PASS" if a else "FAIL", "fails" if not b else "PASSES", name))
    cnt, ins, bad, w = sample(200000, 1); ok = ok and bad == 0
    print("   NUMERICAL (not a proof): definition of D against the column description at %d points (%d in D): disagreements %d (must be 0)" % (cnt, ins, bad))
    if w: print("      WITNESS: (t, l) = (%.12f, %.12f) is %s D by the definition" % (w[0], w[1], "in" if w[2] else "not in"))
    c2, i2, b2, w2 = sample(200000, 1, wrong=True); ok = ok and b2 > 0
    print("   control (curve I in place of II in the middle column): disagreements %d of %d (must be > 0)" % (b2, c2))
    return ok
