"""searches_six.py -- the two searches with the no-contact central chart (six coordinates).

Importing this module adds calc_pent4_6D_postcluster and calc_pent3_6D_postcluster to searches.SEARCH, so the engine
(engine.py, which has no code that depends on the chart) and the driver (search_run.py) can run them.  Transcribed from
ocaml/mitm-calcs.ml: coordinates (dAB, thABC, thBAC, dBC, thCBA, dAC) with the three inclinations in [0, 2pi/5];
reconstruction fillout6D (fillout.py), which returns one record; the key of an edge is the
inverted datum of that edge of the record (ckeyfn6AB, ckeyfn6BC, ckeyfn6AC); out-of-domain tests
      calc_pent4_6D_postcluster   dAB << dBC || dAB << dAC || dBC << dAC        (keys AB, BC, AC; peripherals init2Cps)
      calc_pent3_6D_postcluster   dAB << dBC                                    (keys AB, BC; peripherals init2Cps_isosceles_AC)
"""
import searches as SR
import fillout as F5
from pet import m, ll, pi25

SR.ENV["four"] = m(4.0)
def fill6(xs):
    r = F5.fillout6D((xs[0], xs[1], xs[2]), (xs[3], xs[4]), xs[5]); return None if r is None else [r]
# name: (side intervals, key edges, peripheral, target, cap, test, texts tied to the source)
TABLE6 = {
 "calc_pent4_6D_postcluster": ("d_subcrit_shared d_subcrit_shared d_subcrit_shared", "AB BC AC", "init2Cps", "four*aK", "aK + int 3*epsN_I",
    lambda r: ll(r[1][0], r[2][0]) or ll(r[1][0], r[3][0]) or ll(r[2][0], r[3][0]), ["(dAB<<dBC||dAB<<dAC||dBC<<dAC)in", "keyfns=[ckeyfn6AB;ckeyfn6BC;ckeyfn6AC]in"]),
 "calc_pent3_6D_postcluster": ("d_subcrit_shared d_subcrit_shared d_short", "AB BC", "init2Cps_isosceles_AC", "int 3*aK + epsM_I", "aK + two*epsN_I + epsM_I",
    lambda r: ll(r[1][0], r[2][0]), ["(dAB<<dBC)in", "keyfns=[ckeyfn6AB;ckeyfn6BC]in", "letd_short=merge_I(two*kappa)(202//100)in"]),
}
def make6(name):
    dom, keys, per, tsrc, csrc, out, ties = TABLE6[name]; a, b, c = [SR.D[t] for t in dom.split()]
    return dict(name=name, chart="6D", keys=keys.split(), per=per, per_out=SR.PER[per], per_range=SR.DSS, target=SR.expr(tsrc), cencut=SR.expr(csrc).hi, out=out,
                amin=SR.AMIN.lo, sides=(a, b, c), box=(a.lo, a.hi, 0.0, pi25.hi, 0.0, pi25.hi, b.lo, b.hi, 0.0, pi25.hi, c.lo, c.hi), fill=fill6)
for _n in TABLE6: SR.SEARCH[_n] = make6(_n)
