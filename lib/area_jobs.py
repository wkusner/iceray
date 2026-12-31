"""area_jobs.py -- triple-contact jobs with an area bound or a cut-off.

Replayed, each on the release's box with the release's bisection rule (pent.ml: widest coordinate, last at a tie,
failure below 1e-8), in outward-rounded float intervals built on Arb (class I of pet.py):
  small3C_area, cases LJ, TJ, pin-T    out of domain, or a side > 1.8, or interval area > 1.262
  pintab_area                          out of domain, or x_gamma > 2 sigma, or d_AB < 1.72, or interval area > 1.315
  one_pinwheelx, one_ljx, one_tjx      out of domain, or areamin_acute > a_crit + eps_N, or the cut-off
  one_pintx                            out of domain, or x_gamma > 2 sigma, or area, or the four pin-T conclusions
The chart functions ljedge, tjedge, pintedge_extended are transcribed here from pent.ml; pinwheeledge is that of
pinwheel.py; ellxmono, area_I, areamin_acute are those of chart_intervals.py.  A value that is not finite accepts
nothing.  A finished run is an independent derivation of the job's claim; it is not a run of the release.  The
pinwheel case of small3C_area is in pinwheel.py.
Controls: for each kind of job a false claim (area bound 1.40; no area alternative) must not finish.
"""
import math
from flint import arb
import chart_intervals as CI
from pet import I, gg, ll, gge, pi15, pi25
from pinwheel import lawsines, pinwheeledge

PI = arb.pi(); two, sigma = CI.two, CI.sigma; pi = I.of(PI); pi35 = I.of(3 * PI / 5); pi45 = I.of(4 * PI / 5)
q = lambda a, b: I.of(arb(a) / b)
AK = 3 * CI.SIG * CI.KAP * (1 + CI.KAP) / 2; CAP = I.of(2 * AK - arb(1237) / 1000)
fin = lambda *xs: all(math.isfinite(t.lo) and math.isfinite(t.hi) for t in xs)
def guard(*xs):
    if not fin(*xs): raise CI.Unstable()
def ljedge(al, be, xa):                                 # pent.ml: ljedge_extended
    ga = pi35 - (al + be); al_, be_, ga_ = pi25 - al, pi25 - be, pi25 - ga; de_ = pi - (al_ + be_)
    s1, b1 = lawsines(xa, de_, be_, al_); b2, xg = lawsines(two * sigma - s1, pi25, ga_, de_); xb = b1 - b2
    guard(xb, xg); return CI.ellxmono(xa, al), CI.ellxmono(xb, be), CI.ellxmono(xg, ga)
def tjedge(al, be, xg):                                 # pent.ml: tjedge_extended
    ga = pi - (al + be); al_, be_, ga_ = pi25 - al, pi25 - be, pi25 - ga; de_ = pi - (pi25 + ga_); ep_ = pi - (pi25 + be_)
    t1, s1 = lawsines(xg, de_, ga_, pi25); a2, t2 = lawsines(two * sigma - s1, ep_, de_, al_)
    a3, xb = lawsines(two * sigma + t1 - t2, pi25, be_, ep_); xa = a2 - a3
    guard(xa, xb); return CI.ellxmono(xa, al), CI.ellxmono(xb, be), CI.ellxmono(xg, ga)
def pintedge_ext(al, be, xa):                           # pent.ml: pintedge_extended
    ga = pi - (al + be); al_, be_, ga_ = pi25 - al, pi25 - be, pi25 - ga; ep_ = pi35 - al_; ep = pi - ep_; de = pi - (be_ + ep); de_ = pi - de
    w1, w2 = lawsines(xa, ep_, pi25, al_); w3, w4 = lawsines(two * sigma + w2, de, be_, ep); w5, w6 = lawsines(two * sigma, de_, pi25, ga_)
    xb = w4 - w6; xg = w1 + w3 + w5
    guard(xb, xg); return CI.ellxmono(xa, al), CI.ellxmono(xb, be), CI.ellxmono(xg, ga), xg, xb
out_lj = lambda al, be: gg(pi15, al + be) or gg(al + be, pi35)
out_tj = lambda al, be: gg(pi35, al + be) or gg(al + be, pi45)
out_pint = lambda al, be: gg(pi35, al + be)
D_LJ = [I(0.0, pi25.hi), I(0.0, pi25.hi), I(0.0, (two * sigma).hi)]
D_TJ = [I(pi15.lo, pi25.hi), I(pi15.lo, pi25.hi), I(0.0, (two * sigma).hi)]
D_PT = [I(pi15.lo, pi25.hi), I(pi15.lo, pi25.hi), I(0.0, q(605, 10000).hi)]
D_PW = [I(0.0, pi15.hi), I(0.0, pi15.hi), I(0.0, (two * sigma).hi)]
E18, E172 = q(18, 10), q(172, 100)

def small3C(outdom, edges, amin):
    def one(al, be, x):
        if outdom(al, be): return True
        l = [CI.chk(t) for t in edges(al, be, x)[:3]]
        return max(t.lo for t in l) > E18.hi or gg(CI.area_I(*l), amin)
    return one
def pintab(amin=q(1315, 1000)):
    def one(al, be, xa):
        if out_pint(al, be): return True
        dBC, dAC, dAB, xc, _ = pintedge_ext(al, be, xa)
        return gg(xc, two * sigma) or ll(dAB, E172) or gg(CI.area_I(dBC, dAC, dAB), amin)
    return one
def cutoff(outdom, edges, side, area=True):
    def one(al, be, x):
        if outdom(al, be): return True
        return (area and gg(CI.areamin_acute(*edges(al, be, x)[:3]), CAP)) or side(al, be, x)
    return one
def pintx(area=True):
    def one(al, be, xa):
        if out_pint(al, be): return True
        dBC, dAC, dAB, xc, xb = pintedge_ext(al, be, xa)
        if gg(xc, two * sigma) or (area and gg(CI.areamin_acute(dBC, dAC, dAB), CAP)): return True
        return ll(dAC, E172) and gge(xb, q(9, 10)) and gge(be, q(12, 10)) and gg(dBC, dAB) and gg(dBC, dAC)
    return one
def replay(one, domain, eps=1.0e-8, budget=1500000):
    stack = [list(domain)]; n = 0
    while stack:
        box = stack.pop(); n += 1
        try: ok = one(*box)
        except CI.Unstable: ok = False
        if ok: continue
        w = [t.hi - t.lo for t in box]; i = max(range(3), key=lambda j: (w[j], j))
        if w[i] <= eps or n > budget: return n, False
        mid = (box[i].lo + box[i].hi) / 2.0
        b1 = list(box); b1[i] = I(box[i].lo, mid); b2 = list(box); b2[i] = I(mid, box[i].hi); stack.append(b2); stack.append(b1)
    return n, True

A1262 = q(1262, 1000)
JOBS = {"small3C_area, LJ": (small3C(out_lj, ljedge, A1262), D_LJ, True),
        "small3C_area, TJ": (small3C(out_tj, tjedge, A1262), D_TJ, True),
        "small3C_area, pin-T": (small3C(out_pint, pintedge_ext, A1262), D_PT, True),
        "pintab_area": (pintab(), D_PT, True),
        "one_pinwheelx": (cutoff(lambda al, be: gg(al + be, pi15), pinwheeledge, lambda al, be, x: ll(x, q(8, 10))), D_PW, True),
        "one_ljx": (cutoff(out_lj, ljedge, lambda al, be, x: ll(be, q(9, 10))), D_LJ, True),
        "one_tjx": (cutoff(out_tj, tjedge, lambda al, be, x: gg(be, q(1, 1))), D_TJ, True),
        "one_pintx": (pintx(), D_PT, True),
        "control: small3C_area, LJ, bound 1.40": (small3C(out_lj, ljedge, q(140, 100)), D_LJ, False),
        "control: pintab_area, bound 1.60": (pintab(q(160, 100)), D_PT, False),
        "control: one_ljx without the area alternative": (cutoff(out_lj, ljedge, lambda al, be, x: ll(be, q(9, 10)), area=False), D_LJ, False),
        "control: one_pintx without the area alternative": (pintx(area=False), D_PT, False)}

def run(names):
    """replays the named jobs; True when every job finished and no control did"""
    ok = True
    for name in names:
        one, dom, expect = JOBS[name]
        n, done = replay(one, dom, budget=1500000 if expect else 200000)
        print(("   %-48s nodes %8d  finished: %-5s %s" % (name, n, done, "" if expect else "(must be False)")).rstrip(), flush=True)
        ok = ok and (done == expect)
    return ok

def run_pinwheel():
    """small3C_area, pinwheel case: half of the angle triangle (the test of an earlier release), the whole triangle
    (the test of code v006), and a control"""
    import pinwheel as PW
    ok = True
    for mode, amin, expect in (("release", (1262, 1000), True), ("whole", (1262, 1000), True), ("control", (127, 100), False)):
        n, done, box, wmin = PW.run(PW.OUT["whole" if mode == "control" else mode], q(*amin))
        label = {"release": "small3C_area, pinwheel", "whole": "small3C_area, pinwheel (whole angle triangle)", "control": "control: small3C_area, pinwheel, bound 1.27"}[mode]
        print(("   %-48s nodes %8d  finished: %-5s %s" % (label, n, done, "" if expect else "(must be False)")).rstrip(), flush=True)
        ok = ok and (done == expect)
    return ok
