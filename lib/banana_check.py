"""banana_check.py -- every call of theta_banana checked against the pair chart, without its contract.

theta_banana(l, t) and theta_banana_neg(l, t) (ocaml/banana.ml; transcription banana.py) return an interval J meant
to contain the receptor's inclination alpha - t of every contact with (t, l) in the rectangle, on the side h >= 0
and h <= 0 of the edge's midpoint.  That J is right rests on what the release's source calls a contract; the paper proves it (Appendix A.3).
That proof is not relied on here.
Here J is checked call by call from the pair chart alone,
      c(h, phi) = p + Rot(phi)(kappa, h),  p = (1, 0),   l = |c|,  t = arg c,  alpha = phi + pi/5,
for h in [0, sigma] (theta_banana) or [-sigma, 0] (theta_banana_neg) and phi in [-pi/5, pi/5].  The chart is inverted
in closed form (c - p has length sqrt(kappa^2 + h^2) and argument phi + atan(h/kappa)): for c = l (cos t, sin t),
      r = |c - p|,  |h| = sqrt(r^2 - kappa^2),  phi = arg(c - p) -/+ atan(|h|/kappa),
and (t, l) belongs to a contact of the branch iff kappa <= r <= 1 and -pi/5 <= phi <= pi/5.  The rectangle is
subdivided, in Arb (cosines and sines of a cell from its end points, see bcos); a cell is discarded when it certainly holds no contact or when its alpha - t lies certainly in J
widened by EPS; other cells are split, down to width DMIN or until the budget of cells is used.  If cells are left, the
chart rectangle is subdivided as well, and then the rectangle again with a larger budget (see enclose()).  The value returned is J widened by EPS, joined with what could
not be discarded.  So:
   - the returned interval contains alpha - t of every contact over the rectangle whatever J was: nothing of the
     contract (boxes, curves, monotonicity, candidate points) is used, only the chart and its inverse (banana_identities.py);
   - "excess" = how far the returned interval reaches beyond J widened by EPS.  Excess 0 on a call means: on that
     call the release's rule was confirmed to within EPS.  A positive excess is a call where it was not confirmed, and
     is printed with its witness.  It is either a contact outside J (a finding) or a place where the checker's own
     enclosures are too wide; which of the two has to be settled for that call, and is not settled by the excess.
install() replaces the two functions in banana by the checked ones (so fillout.fillout5D uses them); counters
are shared between worker processes.  theta_banana_neg is checked on its own half of the chart, not through the
mirror rule of the code.  Derivatives are taken by forward differentiation in Arb (class Du), not from a formula.
"""
import math, heapq
import multiprocessing as mp
from flint import arb
import chart_intervals as CI
import banana as BN
from pet import I

PI = arb.pi(); P5 = PI / 5; KAP = P5.cos(); SIG = P5.sin(); UP = lambda v: math.nextafter(v, math.inf)
SIGU = UP(float(SIG.upper())); P5U = UP(float(P5.upper())); P25F = float((2 * P5).mid())
EPS = 1e-7; DMIN = 2.0 ** -44; BUDGET = [20000, 20000]; FIRST = 300; XMIN = KAP * KAP - SIG * SIG
ORIG = BN.theta_banana
STAT = dict(calls=mp.Value("q", 0), cells=mp.Value("q", 0), second=mp.Value("q", 0), widened=mp.Value("q", 0), revived=mp.Value("q", 0), capped=mp.Value("q", 0), excess=mp.Value("d", 0.0))
WIT = mp.Array("d", 6)                                                  # the call with the largest excess: t.lo, t.hi, l.lo, l.hi, branch, excess

SHARP = [True]
def bcos(x):
    """cos of a ball from its two end points (cos is monotone on [-3, 0] and on [0, 3]).  Arb's own radius for the cosine
    of a ball is far from sharp near 0 (460 times too wide at 6e-5), which left calls unsettled where a side of the
    rectangle passes through the end of the ridge, t = 0, phi = 0.  SHARP[0] = False gives Arb's own (the earlier form)."""
    lo, hi = x.lower(), x.upper()
    if not SHARP[0] or not (bool(lo > -3) and bool(hi < 3)): return x.cos()
    u = lo.cos().union(hi.cos())
    return u if (bool(lo > 0) or bool(hi < 0)) else u.union(arb(1))
def bsin(x):
    """sin of a ball from its two end points (sin is increasing on [-1.5, 1.5])."""
    lo, hi = x.lower(), x.upper()
    return lo.sin().union(hi.sin()) if SHARP[0] and bool(lo > -1.5) and bool(hi < 1.5) else x.sin()

class Du:
    """value and the two partial derivatives (in t and l) as Arb balls: forward differentiation, no formula by hand."""
    __slots__ = ("v", "a", "b")
    def __init__(s, v, a=0, b=0): s.v = v; s.a = a; s.b = b
    def __add__(s, o): return Du(s.v + o.v, s.a + o.a, s.b + o.b) if isinstance(o, Du) else Du(s.v + o, s.a, s.b)
    def __sub__(s, o): return Du(s.v - o.v, s.a - o.a, s.b - o.b) if isinstance(o, Du) else Du(s.v - o, s.a, s.b)
    def __mul__(s, o): return Du(s.v * o.v, s.a * o.v + s.v * o.a, s.b * o.v + s.v * o.b) if isinstance(o, Du) else Du(s.v * o, s.a * o, s.b * o)
    def cos(s): k = -bsin(s.v); return Du(bcos(s.v), k * s.a, k * s.b)
    def sin(s): k = bcos(s.v); return Du(bsin(s.v), k * s.a, k * s.b)
    def sqrt(s): r = s.v.sqrt(); return Du(r, s.a / (2 * r), s.b / (2 * r))
    def atan(s): k = 1 / (1 + s.v * s.v); return Du(s.v.atan(), k * s.a, k * s.b)
def atan2(y, x): d = x.v * x.v + y.v * y.v; return Du(arb.atan2(y.v, x.v), (x.v * y.a - y.v * x.a) / d, (x.v * y.b - y.v * x.b) / d)
def theta(T, L, neg):
    """alpha - t over a set of (t, l) given as Arb balls, by the inverse chart: None if no contact of the branch is there,
    else (enclosure, Du or None); the Du carries the derivatives where h > 0 on the whole set."""
    c = bcos(T); X1 = L * c - 1; g1 = 2 + L * L - 2 * L * c - 1 - KAP * KAP
    if bool(g1 < 0) or bool(g1 > SIG * SIG) or bool(X1 < XMIN): return None       # r < kappa, r > 1, or X - 1 below its minimum on the chart
    if not bool(X1 > 0): return arb(0, 4), None                                  # only for large sets (XMIN > 0)
    if bool(g1 > 0):
        t = Du(T, 1, 0); l = Du(L, 0, 1); ct = t.cos(); x1 = l * ct - 1; h = (l * l - l * ct * 2 + (1 - KAP * KAP)).sqrt()
        gam = (h * (1 / KAP)).atan(); phi = atan2(l * t.sin(), x1); phi = phi + gam if neg else phi - gam; th = phi + P5 - t
        return (None if bool(phi.v > P5) or bool(phi.v < -P5) else (th.v, th))
    h = I(0.0, UP(math.sqrt(max(UP(float(g1.upper())), 0.0)))).ball(); gam = (h / KAP).atan(); psi = arb.atan2(L * bsin(T), X1); phi = psi + gam if neg else psi - gam
    return None if bool(phi > P5) or bool(phi < -P5) else (phi + P5 - T, None)
def bnb(cell0, ev, jlo, jhi, dmin, budget):
    """largest cells first: (lo, hi, cells, capped); lo..hi is the hull of ev(cell) over the cells that could be neither
    discarded (ev -> None) nor shown to lie in [jlo, jhi], when the width dmin or the budget is reached."""
    heap = [(-max(cell0[1] - cell0[0], cell0[3] - cell0[2]), 0, cell0)]; lo, hi = math.inf, -math.inf; n = 0; capped = False
    while heap:
        w, _, (x0, x1, y0, y1) = heapq.heappop(heap); n += 1; r = ev(x0, x1, y0, y1)
        if r is None or (r[0] >= jlo and r[1] <= jhi): continue
        if -w <= dmin or n + len(heap) >= budget: capped = capped or -w > dmin; lo = min(lo, r[0]); hi = max(hi, r[1]); continue
        if x1 - x0 >= y1 - y0: m = 0.5 * (x0 + x1); kids = ((x0, m, y0, y1), (m, x1, y0, y1))
        else: m = 0.5 * (y0 + y1); kids = ((x0, x1, y0, m), (x0, x1, m, y1))
        for k in kids: heapq.heappush(heap, (-max(k[1] - k[0], k[3] - k[2]), n + len(heap), k))
    return lo, hi, n, capped
def enclose(T, L, J, neg, eps=EPS, dmin=DMIN, budget=None):
    """(lo, hi, cells, capped, method): lo..hi contains alpha - t of every contact of the branch with (t, l) in T x L that is
    not already in J widened by eps (lo > hi if there is none).  Two subdivisions, each sound on its own:
      "tl"     of the rectangle, with the inverse chart; on a cell with h > 0 the plain enclosure is cut by the mean-value
               form Theta(centre) + dTheta/dt (cell) (t - t_c) + dTheta/dl (cell) (l - l_c).  Sharp at the sides of the
               rectangle; blunt where the boundary of the contact domain is tangent to h = 0.
      "chart"  of the chart rectangle, forward; a cell is discarded when its (t, l) misses the rectangle.  Sharp at the
               boundary of the contact domain (it is the boundary of the chart); blunt at the sides of the rectangle near h = 0.
    Order: "tl" with a budget of FIRST cells; if cells are left, "chart" with its whole budget; if cells are still left, "tl"
    with its whole budget; then both hulls hold and their intersection is returned.  (A first version ran "tl" to its whole
    budget before "chart": the same answers, but up to half a second a call near the two points where the boundary of the
    contact domain is tangent to h = 0, where "chart" needs a few hundred cells.)"""
    jlo, jhi = (J.lo - eps, J.hi + eps) if J is not None else (1.0, -1.0); b1, b2 = budget or BUDGET
    def ev_tl(t0, t1, l0, l1):
        Tb = I(t0, t1).ball(); Lb = I(l0, l1).ball(); r = theta(Tb, Lb, neg)
        if r is None: return None
        th, d = r; a = float(th.lower()); b = float(th.upper())
        if d is not None:
            tc, lc = 0.5 * (t0 + t1), 0.5 * (l0 + l1); rc = theta(arb(tc), arb(lc), neg)
            if rc is not None:                                                   # None: the centre is no contact; keep the plain form
                mv = rc[0] + d.a * (Tb - tc) + d.b * (Lb - lc); a = max(a, float(mv.lower())); b = min(b, float(mv.upper()))
        return math.nextafter(a, -math.inf), UP(b)
    def ev_chart(h0, h1, f0, f1):
        H = I(h0, h1).ball(); F = I(f0, f1).ball(); c, s = bcos(F), bsin(F); X = 1 + KAP * c - H * s; Y = KAP * s + H * c
        t = arb.atan2(Y, X); l = (X * X + Y * Y).sqrt()
        if bool(t > T.hi) or bool(t < T.lo) or bool(l > L.hi) or bool(l < L.lo): return None
        if SHARP[0]:                                                             # the same l by the cosine law, |c|^2 = 1 + kappa^2 + h^2 + 2 (kappa cos phi - h sin phi)
            l = (1 + KAP * KAP + H * H + 2 * (KAP * c - H * s)).sqrt()
            if bool(l > L.hi) or bool(l < L.lo): return None
        th = F + P5 - t; return math.nextafter(float(th.lower()), -math.inf), UP(float(th.upper()))
    rect = (T.lo, T.hi, L.lo, L.hi); b0 = min(FIRST, b1)
    lo, hi, n, capped = bnb(rect, ev_tl, jlo, jhi, dmin, b0)                     # 1. a short run of "tl": settles most calls
    if lo > hi: return lo, hi, n, False, "tl"
    lo2, hi2, n2, cap2 = bnb(((-SIGU, 0.0) if neg else (0.0, SIGU)) + (-P5U, P5U), ev_chart, jlo, jhi, max(dmin, 2.0 ** -30), b2)   # 2. "chart" in full
    if lo2 > hi2: return lo2, hi2, n + n2, False, "chart"
    if b1 > b0:                                                                  # 3. "tl" in full
        lo, hi, n1, capped = bnb(rect, ev_tl, jlo, jhi, dmin, b1); n += n1
        if lo > hi: return lo, hi, n + n2, False, "tl"
    return max(lo, lo2), min(hi, hi2), n + n2, capped or cap2, "both"
def finish(J, T, L, neg):
    lo, hi, n, capped, how = enclose(T, L, J, neg)
    if J is None: out = None if lo > hi else I(lo, hi); ex = 0.0 if lo > hi else hi - lo
    else: out = I(min(J.lo - EPS, lo), max(J.hi + EPS, hi)); ex = max(J.lo - EPS - lo, hi - J.hi - EPS, 0.0) if lo <= hi else 0.0
    for k, v in (("calls", 1), ("cells", n), ("second", how != "tl"), ("widened", J is not None and ex > 0), ("revived", J is None and out is not None), ("capped", capped)):
        if v:
            with STAT[k].get_lock(): STAT[k].value += int(v)
    if ex > STAT["excess"].value:
        with STAT["excess"].get_lock():
            if ex > STAT["excess"].value: STAT["excess"].value = ex; WIT[:] = [T.lo, T.hi, L.lo, L.hi, float(neg), ex]
    return out, ex
NEG_RULE = [True]
def checked(lx, th_): return finish(ORIG(lx, th_), th_, lx, False)[0]
def checked_neg(lx, th_):
    t = ORIG(lx, -th_); J = None if t is None else (BN.pi25 - t if NEG_RULE[0] else t)
    return finish(J, th_, lx, True)[0]
def install(): BN.theta_banana = checked; BN.theta_banana_neg = checked_neg
def report():
    s = {k: v.value for k, v in STAT.items()}; w = list(WIT)
    txt = "checked calls %(calls)d, cells %(cells)d, calls needing the second subdivision %(second)d; calls widened beyond J + EPS: %(widened)d; empty answers not confirmed: %(revived)d; calls that hit the cell budget: %(capped)d; largest excess %(excess).3g" % s
    if s["excess"] > 0: txt += "\n      WITNESS (largest excess): t in [%.17g, %.17g], l in [%.17g, %.17g], %s branch, excess %.3g" % (w[0], w[1], w[2], w[3], "negative" if w[4] else "positive", w[5])
    return s, txt
