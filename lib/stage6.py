"""stage6.py -- stage 6: the 25 path jobs, autodiff_twist_lj2, face_lj1 and autodiff_twist_lj1.

Each job of the release is a subdivision of a box until a test holds on every piece.  This file reruns that
subdivision with the transcription of the jets and chart functions of autodiff.py, in Arb ball arithmetic, with the
release's bisection rule (widest coordinate, the last one at a tie; failure below width 1e-8).  A finished run is
an independent derivation of the job's claim on a box that contains the release's box (the ends are rounded
outwards).  It is not a run of the release and does not use its interval library.
  path job (i, j)     d/ds [area(first) + area(second)] < 0, first: (alpha, -1 or held at 0), (beta, +1), offset
                      fixed; second: glued beta = 2pi/5 - beta at rate -1, glued offset 2 sigma - x, alpha likewise
  autodiff_twist_lj2  beta = pi/5: d/ds area(LJ2) < 0 with alpha at rate -1
  face_lj1            beta = pi/5: d/ds area(LJ1) < 0 with alpha' at rate -1  (run here without the release's
                      out-of-domain alternative: a stronger statement)
  autodiff_twist_lj1  outside the LJ1 domain, or the offset x_a > sigma
Controls: the same subdivision with every rate reversed must meet a box on which the derivative is certainly > 0.
"""
import math, time
from flint import arb, ctx
from autodiff import J, CH, area_D, lawsinesD, PI, SIG
ctx.prec = 64
P = print
dn = lambda v: math.nextafter(float(v.lower()), -math.inf); up = lambda v: math.nextafter(float(v.upper()), math.inf)
E = up(arb(1) / 100); B0 = (dn(PI / 5 - arb(1) / 100), up(PI / 5)); X0 = (dn(SIG - arb(1) / 100), up(SIG + arb(1) / 100))
ball = lambda iv: (arb(iv[0]) + arb(iv[1])) / 2 + arb(0, 1) * (arb(iv[1]) - arb(iv[0])) / 2
P25 = 2 * PI / 5

def bisect(box, test, eps=1.0e-8, budget=400000):
    """returns (nodes, finished, largest upper bound returned by test over accepted boxes, witness)."""
    st = [box]; n = 0; worst = None
    while st:
        b = st.pop(); n += 1
        ok, val = test(b)
        if ok:
            if val is not None and (worst is None or val > worst): worst = val
            continue
        if val == "witness": return n, False, worst, b
        w = [t[1] - t[0] for t in b]; i = max(range(len(b)), key=lambda j: (w[j], j))
        if w[i] <= eps or n > budget: return n, False, worst, b
        mid = (b[i][0] + b[i][1]) / 2.0
        b1 = list(b); b1[i] = (b[i][0], mid); b2 = list(b); b2[i] = (mid, b[i][1]); st.append(b2); st.append(b1)
    return n, True, worst, None
def verdict(d, rev):
    """d: enclosure of the derivative.  Accept when certainly negative; with rev, stop at a certainly positive box."""
    if not d.is_finite(): return False, None
    if rev and bool(d > 0): return False, "witness"
    return (True, float(d.upper())) if bool(d < 0) else (False, None)

TOP = [("pinw_apos", "sh_pinwheel", True), ("pinw_a0", "sh_pinwheel", False), ("lj1top_apos", "sh_lj1", True), ("lj1top_a0", "sh_lj1", False), ("lj2top", "sh_lj2", True)]
BOT = [("lj1bot", "sh_lj1", True), ("lj2bot_apos", "sh_lj2", True), ("lj2bot_a0", "sh_lj2", False), ("tj3bot_apos", "sh_tj3", True), ("tj3bot_a0", "sh_tj3", False)]
def path_test(top, bot, rev=False):
    s = -1 if rev else 1
    def test(b):
        aB, bB, xB, aD = (ball(t) for t in b)
        a1 = area_D(*CH[top[1]](J(aB, -s if top[2] else 0), J(bB, s), J(xB)))
        a2 = area_D(*CH[bot[1]](J(aD, -s if bot[2] else 0), J(P25 - bB, -s), J(2 * SIG - xB)))
        return verdict((a1 + a2).d, rev)
    return test
def face_test(name, rev=False):
    s = -1 if rev else 1
    return lambda b: verdict(area_D(*CH[name](J(ball(b[0]), -s), J(PI / 5), J(ball(b[1])))).d, rev)
def lj1_offsets(al_, be, xb):                                 # pent.ml: shared_lj1edge_extended, the offsets xa, xc
    al = J(P25) - al_; ga = J(3 * PI / 5) - (al + be); be_, ga_ = J(P25) - be, J(P25) - ga; de_ = J(PI) - (al_ + ga_)
    c1, xaa = lawsinesD(J(2 * SIG), de_, al_, ga_); a, c2 = lawsinesD(xb, de_, be_, J(P25))
    return al, (xaa - a).v, (c1 + c2).v
def twist1_test(bound):
    def test(b):
        al_, be, xb = (J(ball(t)) for t in b); al, xa, xc = lj1_offsets(al_, be, xb); ab = al.v + be.v
        if not (xa.is_finite() and xc.is_finite()): return False, None
        outdom = bool(ab < PI / 5) or bool(ab > 3 * PI / 5) or bool(xa < 0) or bool(xa > 2 * SIG) or bool(xc < 0) or bool(xc > 2 * SIG)
        if outdom: return True, None
        return (True, -float(xa.lower())) if bool(xa > bound) else (False, None)
    return test
def run():
    """the 25 path jobs, autodiff_twist_lj2, face_lj1 and autodiff_twist_lj1, each with its control"""
    fails = []
    P("stage6.py -- replay of the stage-6 jobs (Arb, %d bits).  Box: alpha in [0, %.17g] or {0}, beta in [%.17g, %.17g], x in [%.17g, %.17g]" % (ctx.prec, E, B0[0], B0[1], X0[0], X0[1]))
    P("\n== the 25 path jobs: nodes, finished, largest upper bound of the derivative over the accepted boxes")
    t0 = time.time(); tot = 0; worst_all = -9.0
    for i, top in enumerate(TOP):
        for j, bot in enumerate(BOT):
            box = [(0.0, E if top[2] else 0.0), B0, X0, (0.0, E if bot[2] else 0.0)]
            n, fin, worst, wit = bisect(box, path_test(top, bot)); tot += n
            if fin: worst_all = max(worst_all, worst)
            else: fails.append(("path", i, j, wit))
            P("   autodiff_path_%d_%d  %-12s %-12s nodes %5d  finished: %-5s  derivative <= %s" % (i, j, top[0], bot[0], n, fin, "%.6f" % worst if fin else "-"))
    P("   all 25: %d nodes; derivative of the total area <= %.6f on every accepted box" % (tot, worst_all))
    n, fin, _, wit = bisect([(0.0, E), B0, X0, (0.0, E)], path_test(TOP[0], BOT[0], rev=True), budget=20000)
    P("   control (path 0 0, all rates reversed): finished: %s; stopped after %d nodes at a box where the derivative is certainly positive: %s" % (fin, n, wit is not None))
    if fin or wit is None: fails.append("path control")
    P("\n== the two face jobs (beta = pi/5), box alpha in [0, 0.01] x x in [sigma - 0.01, sigma + 0.01]")
    for job, name in (("autodiff_twist_lj2", "sh_lj2"), ("face_lj1", "sh_lj1")):
        n, fin, worst, wit = bisect([(0.0, E), X0], face_test(name))
        P("   %-18s nodes %5d  finished: %-5s  derivative <= %s" % (job, n, fin, "%.6f" % worst if fin else "-"))
        if not fin: fails.append((job, wit))
        n, fin, _, wit = bisect([(0.0, E), X0], face_test(name, rev=True), budget=20000)
        P("   %-18s control (rate reversed): finished: %s; certainly positive box found: %s" % ("", fin, wit is not None))
        if fin or wit is None: fails.append((job, "control"))
    B1 = (dn(PI / 5 - arb(1) / 100), up(PI / 5 + arb(1) / 100))
    P("\n== autodiff_twist_lj1, box alpha' in [0, 0.01] x beta in [pi/5 - 0.01, pi/5 + 0.01] x x in [sigma - 0.01, sigma + 0.01]")
    n, fin, worst, wit = bisect([(0.0, E), B1, X0], twist1_test(SIG))
    P("   nodes %5d  finished: %-5s  on every accepted box inside the domain x_a >= %s  (sigma = %s, 2 sigma = %s)" % (n, fin, "%.6f" % -worst if fin and worst is not None else "-", SIG.str(6, radius=False), (2 * SIG).str(6, radius=False)))
    if not fin: fails.append(("twist_lj1", wit))
    n, fin, _, wit = bisect([(0.0, E), B1, X0], twist1_test(2 * SIG - arb(1) / 1000), budget=20000)
    P("   control (x_a > 2 sigma - 0.001 in place of x_a > sigma): finished: %s (must be False)" % fin)
    if fin: fails.append("twist_lj1 control")
    if fails: P("   not as required: %s" % fails)
    return not fails
