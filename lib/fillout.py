"""fillout.py -- the reconstruction functions fillout5D and fillout6D (banana.ml), transcribed.

fillout6D ((dAB, thABC, thBAC), (dBC, thCBA), dAC): no contact assumed.  From three lengths and three inclinations
it derives the centre angles, an area bound and the other three inclinations (thACB = -(arcA + thABC) and so on),
and returns None when one of the three pair tests (Pet.pet) excludes the pair.
fillout5D ((dAB, thABC, thBAC), dBC, dAC): A and C in contact, A the pointer.  The inclination of C along CA is
taken from theta_banana and theta_banana_neg (banana.py) for every representative of thACB; every branch that
passes the pair test of B and C is kept; None when the pair A, B fails its test or no branch survives.
None means "no configuration has this record", so it must never be returned for a box that contains the record
of a genuine configuration; and when a record is returned it must contain the true values.
pet, periodize_pent from pet.py; iarc, areamin_acute from chart_intervals.py; arithmetic of fastiv.py.
"""
from flint import arb
import fastiv
import chart_intervals as CI
import pet as B
import banana as BN

PI = arb.pi(); P25 = 2 * PI / 5; P25f = float(P25); MUT = None
def fillout6D(AB, BC, dAC):                              # banana.ml: fillout6D
    dAB, thABC, thBAC = AB; dBC, thCBA = BC
    if not B.pet(dAB, thABC, thBAC): return None
    arcC = CI.iarc(dAC, dBC, dAB); arcA = CI.iarc(dAC, dAB, dBC); arcB = CI.iarc(dAB, dBC, dAC)
    if MUT == "arcs": arcA, arcC = arcC, arcA
    a = CI.areamin_acute(dAC, dAB, dBC)
    thACB = -(arcA + thABC); thBCA = -(arcB + thBAC); thCAB = -(arcC + thCBA) if MUT != "thCAB-sign" else arcC + thCBA
    if B.pet(dAC, thACB, thCAB) and B.pet(dBC, thBCA, thCBA):
        return a, (dAB, thABC, thBAC, arcC), (dBC, thCBA, thBCA, arcA), (dAC, thACB, thCAB, arcB)
    return None
def fillout5D(AB, dBC, dAC):                             # banana.ml: fillout5D
    dAB, thABC, thBAC = AB
    if not B.pet(dAB, thABC, thBAC): return None
    arcC = CI.iarc(dAC, dBC, dAB); arcA = CI.iarc(dAC, dAB, dBC); arcB = CI.iarc(dAB, dBC, dAC)
    a = CI.areamin_acute(dAC, dAB, dBC)
    thACB = -(arcA + thABC) if MUT != "thACB-sign" else arcA + thABC
    thBCA = -(arcB + thBAC)
    reps = B.periodize_pent(thACB)
    pos = [] if MUT == "no-pos" else [(t, BN.theta_banana(dAC, t)) for t in reps]
    neg = [] if MUT == "no-neg" else [(t, BN.theta_banana_neg(dAC, t)) for t in reps]
    pairs = [(t, s) for (t, s) in pos + neg if s is not None]
    triples = [(t1, t, -(arcC + t)) for (t1, t) in pairs]
    triples = [(u, v, w) for (u, v, w) in triples if B.pet(dBC, thBCA, w)]
    if not triples: return None
    return a, [((dAB, thABC, thBAC, arcC), (dBC, w, thBCA, arcA), (dAC, u, v, arcB)) for (u, v, w) in triples]
