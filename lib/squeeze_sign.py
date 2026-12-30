"""squeeze_sign.py -- the four squeeze_sign jobs (squeeze_sign.ml).

Job (flags b_to_a, b_to_c): B at the origin with a vertex at (1, 0); A and C are placed in contact with B from the
pair chart with normalised parameters (u, v) in [0, 1]^2 each (x = 2 sigma u, alpha = (2pi/5) v), flag true: B
points into the neighbour, flag false: the neighbour points into B; C is turned by 2pi m/5, m = 0..4.  A box of
[0, 1]^4 is a leaf when one of the following is certain, tried in this order (classify):
   orientation   det(A, C) <= 0                          short AC   |C - A|^2 < 4 kappa^2
   obtuse        one of the three dot products < 0       area       det(A, C)/2 > a_crit + eps_N
   signs         p, q, r, s > 0  (p = -n_A.g, q = det(n_A, g), r = n_C.g, s = det(n_C, g), g = C - A)
   overlap       the interiors of A and C certainly overlap (strict overlap on all ten edge axes)
otherwise it is bisected: the first widest coordinate (not the last, unlike pent.ml), at low + width/2; failure at
width <= 1e-8.  Transcribed here with the interval arithmetic of fastiv.py (sin and cos from Arb); no division
and no inverse function occurs.  A finished run is an independent derivation of the job's claim: every box of the
four-parameter domain, for every rotation, falls under one of the six alternatives.  It is not a run of the
release.  The release's accounting identities (nodes = 2 splits + 5, leaves = splits + 5, every rotation visited)
are checked.
Controls (must not finish), on case BA_BC: without the overlap alternative; with the sign test reversed (p < 0).
"""
from flint import arb
import fastiv
import chart_intervals as CI
from pet import I, m, sin_I, cos_I, pi15, pi25, kappa, ONE, ZERO

PI = arb.pi(); pi = I.of(PI); sigma, two = CI.sigma, CI.two; half = m(0.5)
AREA_CAP = I.of(3 * CI.SIG * CI.KAP * (1 + CI.KAP) / 2) + (I.of(3 * CI.SIG * CI.KAP * (1 + CI.KAP) / 2) - I.of(arb(1237) / 1000))
MUT = None
below = lambda x, y: x.hi < y.lo
above = lambda x, y: y.hi < x.lo
add = lambda a, b: (a[0] + b[0], a[1] + b[1]); sub = lambda a, b: (a[0] - b[0], a[1] - b[1])
scale = lambda t, a: (t * a[0], t * a[1]); qturn = lambda a: (-a[1], a[0])
dot = lambda a, b: a[0] * b[0] + a[1] * b[1]; det = lambda a, b: a[0] * b[1] - a[1] * b[0]
unit = lambda t: (cos_I(t), sin_I(t))
rot = lambda a, cs: (cs[0] * a[0] - cs[1] * a[1], cs[1] * a[0] + cs[0] * a[1])
def square(x):
    if x.lo >= 0.0 or x.hi <= 0.0: return x * x
    a = m(x.lo); b = m(x.hi); return I(0.0, max((a * a).hi, (b * b).hi))
norm2 = lambda a: square(a[0]) + square(a[1])
MIN_D2 = m(4.0) * square(kappa)
ROT = [unit(m(float(k)) * pi25) for k in range(5)]
JP = [m(float(j)) * pi25 for j in range(5)]

def contact(b_points, u, v):                             # -> centre, normal from B, orientation
    alpha = pi25 * v; h = sigma * ((two * u) - ONE)
    n = unit(alpha - pi15) if b_points else (kappa, sigma)
    first = (ONE, ZERO) if b_points else unit(pi25 - alpha)
    cen = add(add(first, scale(kappa, n)), scale(h, qturn(n)))
    return cen, n, (alpha + m(3.0) * pi15 if b_points else (pi + pi25) - alpha)
def vertex_support(angle):
    v = [cos_I(angle + JP[j]) for j in range(5)]
    return I(min(t.lo for t in v), min(t.hi for t in v)), I(max(t.lo for t in v), max(t.hi for t in v))
def axes_overlap(own, oth):
    d = sub(oth[0], own[0])
    for j in range(5):
        ang = (own[2] + pi15) + JP[j]; pr = dot(d, unit(ang)); lo, hi = vertex_support(oth[2] - ang)
        if not (below(pr + lo, kappa) and above(pr + hi, -ONE)): return False
    return True
def classify(ba, bc, k, xs):
    a = contact(ba, xs[0], xs[1]); c0 = contact(bc, xs[2], xs[3])
    c = (rot(c0[0], ROT[k]), rot(c0[1], ROT[k]), c0[2] + JP[k])
    g = sub(c[0], a[0]); ta = det(a[0], c[0])
    if ta.hi <= 0.0: return 0
    if below(norm2(g), MIN_D2): return 1
    if dot(a[0], c[0]).hi < 0.0 or dot(a[0], sub(a[0], c[0])).hi < 0.0 or dot(c[0], g).hi < 0.0: return 2
    if above(half * ta, AREA_CAP): return 3
    p, q_, r, s = -dot(a[1], g), det(a[1], g), dot(c[1], g), det(c[1], g)
    if MUT == "sign": p = -p
    if p.lo > 0.0 and q_.lo > 0.0 and r.lo > 0.0 and s.lo > 0.0: return 4
    if MUT != "no-overlap" and axes_overlap(a, c) and axes_overlap(c, a): return 5
    return None
REASONS = ["orientation", "AC shorter than 2 kappa", "obtuse", "area above a_crit + eps_N", "both contact signs", "A and C overlap"]
FLAGS = {"BA_BC": (True, True), "BA_CB": (True, False), "AB_BC": (False, True), "AB_CB": (False, False)}

def verify(name, budget=20000000):
    ba, bc = FLAGS[name]; reasons = [0] * 6; rotn = [0] * 5; n = splits = depth = 0
    stack = [(k, 0, [I(0.0, 1.0)] * 4) for k in range(4, -1, -1)]      # rotation 0 first
    while stack:
        k, d, xs = stack.pop(); n += 1; rotn[k] += 1; depth = max(depth, d)
        try: r = classify(ba, bc, k, xs)
        except CI.Unstable: r = None
        if r is not None: reasons[r] += 1; continue
        j = 0
        for t in range(1, 4):
            if xs[t].hi - xs[t].lo > xs[j].hi - xs[j].lo: j = t
        x = xs[j]; mid = x.lo + (x.hi - x.lo) * 0.5
        if x.hi - x.lo <= 1.0e-8 or mid <= x.lo or mid >= x.hi: return n, "width", splits, depth, reasons, rotn
        if n > budget: return n, "budget", splits, depth, reasons, rotn
        splits += 1; le = list(xs); le[j] = I(x.lo, mid); ri = list(xs); ri[j] = I(mid, x.hi)
        stack.append((k, d + 1, ri)); stack.append((k, d + 1, le))
    return n, "finished", splits, depth, reasons, rotn

def run():
    """the four squeeze_sign jobs and the two controls"""
    global MUT
    ok = True
    for name in ("BA_BC", "BA_CB", "AB_BC", "AB_CB"):
        n, state, splits, depth, reasons, rotn = verify(name)
        acct = n == 2 * splits + 5 and sum(reasons) == splits + 5 and all(t > 0 for t in rotn)
        ok = ok and state == "finished" and acct
        print("   squeeze_sign_%s  nodes %8d  %s  splits %d  depth %d  accounting %s" % (name, n, state, splits, depth, acct))
        print("      leaves: " + "; ".join("%s %d" % (REASONS[i], reasons[i]) for i in range(6)))
        print("      nodes by rotation: %s" % rotn, flush=True)
    for label, mut in (("without the overlap alternative", "no-overlap"), ("with the sign of p reversed", "sign")):
        MUT = mut
        try: n, state, splits, depth, reasons, rotn = verify("BA_BC", budget=400000)
        finally: MUT = None
        ok = ok and state == "width"
        print("   control: BA_BC %-32s nodes %8d  %s (must stop at width)" % (label, n, state), flush=True)
    return ok
