"""pinwheel.py -- the pinwheel chart, and the bound of small3C_area on the pinwheel angle triangle.

Claim (Appendix B.4.3, pinwheel case): a pinwheel triangle with all sides at most 1.8 has area > 1.262.
The job's algorithm in an independent interval implementation: a transcription of one_small3C, pinwheeledge,
lawsines, ellxmono and area_I (review_jobs.ml, pent.ml) in outward-rounded float intervals built on Arb (class I of
pet.py), with the release's subdivision rule (recurser and splitlist of pent.ml: bisect the widest coordinate, the
last one at a tie; stop with an error below width 1e-8).  A box is accepted when it is outside the angle domain, or
some side is certainly longer than 1.8, or the interval area is certainly above 1.262; an undefined value
(Unstable) accepts nothing and the box is split.

What a completed run shows: for every point (alpha, beta, x_gamma) of the box [0, pi/5]^2 x [0, 2 sigma] inside
the angle domain, the chart's three lengths have a side > 1.8 or interval area > 1.262.
Angle domains:  whole     alpha + beta <= pi/5 (the whole angle triangle)
                release   beta <= alpha, alpha + 2 beta >= pi/5, alpha + beta <= pi/5 (half of it): the test of an earlier
                          release.  Code v006 tests alpha + beta > pi/5 only (pent.ml: outdomfn_pinwheel), the whole triangle
"""
from flint import arb
import chart_intervals as CI
from pet import I, gg, sin_I, pi15, pi25

two, sigma = CI.two, CI.sigma
E18 = I.of(arb(18) / 10)
def lawsines(a, al, be, ga):                            # pent.ml:224
    aa = a / sin_I(al); return aa * sin_I(be), aa * sin_I(ga)
def pinwheeledge(al, be, xg):                           # pent.ml:334
    ga = pi15 - (al + be)
    xa, xb = lawsines(xg, pi25 - al, pi25 - be, pi25 - ga)
    return CI.ellxmono(xa, al), CI.ellxmono(xb, be), CI.ellxmono(xg, ga)
OUT = {"whole": lambda al, be: gg(al + be, pi15),
       "release": lambda al, be: gg(be, al) or gg(pi15, al + two * be) or gg(al + be, pi15)}
def one(box, outdom, amin):                             # review_jobs.ml: one_small3C
    al, be, xg = box
    try:
        if outdom(al, be): return True
        l = [CI.chk(t) for t in pinwheeledge(al, be, xg)]
        if max(t.lo for t in l) > E18.hi: return True   # longest_exceeds
        return gg(CI.area_I(*l), amin)
    except CI.Unstable:
        return False
def run(outdom, amin, eps=1.0e-8, budget=3000000):
    """returns (nodes, finished, deepest box when not finished, smallest width split)"""
    stack = [[I(0.0, pi15.hi), I(0.0, pi15.hi), I(0.0, (two * sigma).hi)]]; n = 0; wmin = 1.0
    while stack:
        box = stack.pop(); n += 1
        if one(box, outdom, amin): continue
        w = [t.hi - t.lo for t in box]; i = max(range(3), key=lambda j: (w[j], j))
        if w[i] <= eps or n > budget: return n, False, box, wmin
        wmin = min(wmin, w[i]); mid = (box[i].lo + box[i].hi) / 2.0
        b1 = list(box); b1[i] = I(box[i].lo, mid); b2 = list(box); b2[i] = I(mid, box[i].hi)
        stack.append(b2); stack.append(b1)              # the release treats the lower half first
    return n, True, None, wmin
