"""searches.py -- the 23 searches with a two-contact or one-contact central chart, as data for engine.py.

Transcribed from ocaml/mitm-calcs.ml: target, initial cap of the central area, central chart and box,
key edges in the release's order, peripheral test, out-of-domain test.  The two searches with the no-contact chart
(calc_pent3_6D_postcluster, calc_pent4_6D_postcluster) are in searches_six.py.
Record of a triangle (banana.ml): (area bound, AB, BC, AC) with AB = (dAB, thABC, thBAC, arcC),
BC = (dBC, thCBA, thBCA, arcA), AC = (dAC, thACB, thCAB, arcB).  The one-contact chart returns several alternatives
with the same lengths; a part is out of domain only if every alternative is (forall_dom).
An out-of-domain test may only reject boxes that hold no admissible triangle; one that rejected too little would
be sound, one that rejected too much would not.  The last entry of each row of TABLE holds the texts of the
release's source from which the row was transcribed.
"""
import fastiv
import chart_intervals as CI
import pet as B
from pet import I, m, gg, ll, pi15, pi25, kappa, ONE, ZERO
import two_contact as F2
import fillout as F5

two = CI.two; q = F2.q; merge = CI.merge
AK, EPSN = F2.AK, F2.EPSN; AMIN = q(1237, 1000); EPSM = q(8, 1000); K2 = two * kappa; D18 = q(18, 10)
ENV = {"aK": AK, "epsN_I": EPSN, "epsM_I": EPSM, "two": two, "I2": m(2.0), "I3": m(3.0)}
D = {"d_subcrit_shared": merge(q(172, 100), q(21, 10)), "d_subcrit_contact": merge(q(172, 100), two), "d_shared_pseudo": merge(q(172, 100), D18),
     "d_egress": merge(D18, q(204, 100)), "d_third_pseudo": merge(K2, D18), "d_18": D18, "d_short": merge(K2, q(202, 100)),
     "d_contact": merge(K2, two), "d_shared": merge(D18, q(192, 100)), "d_full": merge(K2, q(192, 100)),
     "range193": merge(q(172, 100), q(193, 100)), "range192": merge(D18, q(192, 100)), "d_short17": merge(K2, q(17, 10))}
DSS, DSP, DTP = D["d_subcrit_shared"], D["d_shared_pseudo"], D["d_third_pseudo"]
disjoint = lambda x, y: gg(x, y) or gg(y, x)
pp = B.periodize_pent
def abs_I(x): return x if x.lo >= 0.0 else (-x if x.hi <= 0.0 else I(0.0, max(-x.lo, x.hi)))
def pd(th, th_):                                         # forall_alpha_constraint_pseudo_dimer: pi/5 < alpha < 2pi/5
    return all(gg(al, pi15) and ll(al, pi25) for al in B.periodize_min(th + th_, pi25, ZERO))
def notslider(t, t_): return all(disjoint(ZERO, s + s_) for s in pp(t) for s_ in pp(t_))
THETA_ = CI.iarc(ONE, D18, kappa)
def out_of_theta_(t): return all(disjoint(THETA_, abs_I(s)) for s in pp(t))
def out_of_midpointer(dAC, thACB): return all(disjoint(kappa, CI.iloc(ONE, dAC, abs_I(s))) for s in pp(thACB))
def boundary_excluded(dAB, dBC, dAC):                    # pseudo2_boundary_excluded
    return disjoint(dAC, dAB) and disjoint(dAC, dBC) and disjoint(dAB, dBC) and disjoint(dAC, D18) and disjoint(dBC, D18)

# peripheral tests (init2Cps and its variants); rec = (a, AB, BC, AC)
def per_P(r): return gg(r[1][0], r[3][0]) or gg(r[2][0], r[3][0]) or gg(r[0], AK)
PER = {"init2Cps": per_P,
       "init2Cps_isosceles_AB_AC": lambda r: disjoint(r[1][0], r[3][0]) or gg(r[2][0], r[3][0]) or gg(r[0], AK),
       "init2Cps_isosceles_BC_AC": lambda r: disjoint(r[2][0], r[3][0]) or gg(r[1][0], r[3][0]) or gg(r[0], AK),
       "init2Cps_isosceles_AC": lambda r: gg(r[0], AK) or (disjoint(r[2][0], r[3][0]) and disjoint(r[1][0], r[3][0])),
       "init2Cps_precluster6": lambda r: (ll(r[3][0], D18) and per_P(r)) or gg(r[0], AK + two * EPSM)}
never = lambda r: False
# central tests; r = (a, AB, BC, AC); AB = (dAB, thABC, thBAC, .), BC = (dBC, thCBA, thBCA, .), AC = (dAC, thACB, thCAB, .)
def o_pent2_0(r): return ll(r[1][0], D18) or gg(r[2][0], q(179, 100)) or disjoint(r[3][0], D["range193"]) or pd(r[1][1], r[1][2])
def o_pre1_0(r): return disjoint(r[3][0], D["range192"]) or disjoint(r[1][0], D["range192"]) or disjoint(r[2][0], D["d_short17"])
def o_pre2_0(r): return disjoint(r[3][0], DSP) or disjoint(r[1][0], DSP) or disjoint(r[2][0], DTP) or ll(r[1][0], r[3][0]) or ll(r[1][0], r[2][0])
def o_dimiso(r): return gg(r[1][0], r[3][0]) or gg(r[2][0], r[3][0]) or disjoint(r[3][0], DSS)
def o_pre4(r): return ll(r[1][0], D18) or gg(r[2][0], D18) or disjoint(r[3][0], DSP)
def o_pre1_2(r): return (disjoint(r[3][0], D18) and disjoint(r[2][0], D18)) or notslider(r[3][1], r[3][2])
def o_pre2_1(r): return (out_of_midpointer(r[3][0], r[3][1]) or boundary_excluded(r[1][0], r[2][0], r[3][0]) or disjoint(r[1][0], DSP)
                         or disjoint(r[3][0], DTP) or disjoint(r[2][0], DTP))
def o_pre2_2(r): return boundary_excluded(r[1][0], r[2][0], r[3][0]) or notslider(r[3][1], r[3][2])

T3, T2M, T2, T2m = "int 3*aK + epsM_I", "two*aK + epsM_I", "two*aK", "two*aK - epsM_I"
C_L, C_P3, C_N, C_NM = "aK + epsN_I + epsM_I", "aK + two*epsN_I + epsM_I", "aK + epsN_I", "aK + epsN_I - epsM_I"
PD = "forall_alpha_constraint_pseudo_dimer"
# name: (chart, mk2Ce range or the three side intervals, key edges, peripheral, target, cap, test, texts tied to the source)
TABLE = {
 "calc_pent2_postcluster_case0": ("2C", "range193", "AC", "init2Cps", T2M, C_L, o_pent2_0, ["dAB<<18//10||dBC>>179//100||disjoint_IdACrange||" + PD + "(thABC,thBAC)", "range=merge_I(172//100)(193//100)"]),
 "calc_pent2_postcluster_case1": ("5D", "d_subcrit_shared d_third_pseudo d_18", "AB", "init2Cps", T2M, C_L, lambda r: pd(r[3][1], r[3][2]), [PD + "(thACB,thCAB)"]),
 "calc_pent2_postcluster_case2": ("5D", "d_subcrit_shared d_18 d_contact", "AB", "init2Cps", T2M, C_L, lambda r: pd(r[2][2], r[2][1]), [PD + "(thBCA,thCBA)"]),
 "calc_pent2_postcluster_case3": ("5D", "d_third_pseudo d_subcrit_shared d_18", "BC", "init2Cps", T2M, C_L, lambda r: pd(r[3][1], r[3][2]), [PD + "(thACB,thCAB)"]),
 "calc_pent2_postcluster_case4": ("5D", "d_18 d_subcrit_shared d_contact", "BC", "init2Cps", T2M, C_L, lambda r: pd(r[1][1], r[1][2]), [PD + "(thABC,thBAC)"]),
 "calc_pent3AB_postcluster": ("5D", "d_short d_subcrit_shared d_subcrit_contact", "BC AC", "init2Cps", T3, C_P3, never, ["outdomfn_=false"]),
 "calc_pent3BC_postcluster": ("5D", "d_subcrit_shared d_short d_subcrit_contact", "AB AC", "init2Cps", T3, "aK + int 2*epsN_I +epsM_I", never, ["outdomfn_=false"]),
 "calc_pent3AC_postcluster": ("5D", "d_subcrit_shared d_subcrit_shared d_short", "AB BC", "init2Cps", "int 3*aK +epsM_I", "aK + int 2*epsN_I + epsM_I", never, ["outdomfn_=false"]),
 "precluster1_case0": ("2C", "range192", "AC", "init2Cps", T2, C_N, o_pre1_0, ["(disjoint_IdACrange||disjoint_IdABrange||disjoint_IdBC(merge_I(two*kappa)(17//10)))", "range=merge_I(18//10)(192//100)"]),
 "precluster1_case1": ("5D", "d_shared d_short17 d_18", "AB", "init2Cps", T2, C_N, lambda r: out_of_theta_(r[3][1]),
    ["=out_of_theta'thACB", "theta'=iarcone(18//10)kappa", "forall_alpha(funt->disjoint_Itheta'(abs_It))t", "d_short=merge_I(two*kappa)(17//10)", "d_shared=merge_I(18//10)(192//100)"]),
 "precluster1_case2": ("5D", "d_shared d_full d_full", "AB", "init2Cps", T2, C_N, o_pre1_2,
    ["(disjoint_IdAC(18//10)&&disjoint_IdBC(18//10)||notslider(thACB,thCAB))", "notslider1(t,t')=disjoint_Izero(t+t')", "d_full=merge_I(two*kappa)(192//100)"]),
 "precluster2_case0": ("2C", "d_shared_pseudo", "AC", "init2Cps", T2, C_N, o_pre2_0, ["(disjoint_IdACd_shared_pseudo||disjoint_IdABd_shared_pseudo||disjoint_IdBCd_third_pseudo||dAB<<dAC||dAB<<dBC)"]),
 "precluster2_case1": ("5D", "d_shared_pseudo d_third_pseudo d_third_pseudo", "AB", "init2Cps", T2, C_N, o_pre2_1,
    ["=out_of_midpointerdACthACB||pseudo2_boundary_excludeddABdBCdAC||(disjoint_IdABd_shared_pseudo)||(disjoint_IdACd_third_pseudo)||(disjoint_IdBCd_third_pseudo)",
     "forall_alpha(funt->disjoint_Ikappa(iloconedAC(abs_It)))thACB"]),
 "precluster2_case2": ("5D", "d_shared_pseudo d_third_pseudo d_third_pseudo", "AB", "init2Cps", T2, C_N, o_pre2_2, ["pseudo2_boundary_excludeddABdBCdAC||notslider(thACB,thCAB)"]),
 "dimer_isosceles_precluster": ("2C", "d_subcrit_shared", "AC", "init2Cps_isosceles_AB_AC", T2, C_N, o_dimiso, ["(dAB>>dAC||dBC>>dAC||disjoint_IdACd_subcrit_shared)"]),
 "precluster4_case0_experimental": ("2C", "d_shared_pseudo", "AC", "init2Cps_isosceles_AB_AC", T2m, C_NM, o_pre4, ["(dAB<<18//10||dBC>>18//10||disjoint_IdACd_shared_pseudo)"]),
 "precluster4_case1_experimental": ("2C", "d_shared_pseudo", "AC", "init2Cps_isosceles_BC_AC", T2m, C_NM, o_pre4, ["(dAB<<18//10||dBC>>18//10||disjoint_IdACd_shared_pseudo)"]),
}
P6 = [("AB BC", "d_shared_pseudo d_egress d_third_pseudo"), ("AB AC", "d_shared_pseudo d_third_pseudo d_egress"), ("BC AB", "d_egress d_shared_pseudo d_third_pseudo"),
      ("BC AC", "d_third_pseudo d_shared_pseudo d_egress"), ("AC AB", "d_egress d_third_pseudo d_shared_pseudo"), ("AC BC", "d_third_pseudo d_egress d_shared_pseudo")]
for i, (ke, bx) in enumerate(P6):
    TABLE["precluster6_case%d" % (i + 1)] = ("5D", bx, ke, "init2Cps_precluster6", "(int 3)*aK + epsM_I", C_N, never, ["outdomfn_=false"])

def expr(s): return eval(s.replace("(int 3)", "I3").replace("int 3", "I3").replace("int 2", "I2"), {"__builtins__": {}}, ENV)
def fill5(xs):
    r = F5.fillout5D((xs[0], xs[1], xs[2]), xs[3], xs[4])
    return None if r is None else [(r[0],) + t for t in r[1]]
def make(name):
    chart, dom, keys, per, tsrc, csrc, out, ties = TABLE[name]
    S = dict(name=name, chart=chart, keys=keys.split(), per=per, per_out=PER[per], per_range=DSS, target=expr(tsrc), cencut=expr(csrc).hi, out=out, amin=AMIN.lo)
    if chart == "2C":
        rng = D[dom]; S["box"] = (0.0, F2.s2.hi, 0.0, CI.pi45.hi, 0.0, F2.s2.hi, 0.0, CI.pi45.hi); S["range"] = rng
        def fill(xs, rng=rng):
            r = F2.mk2C(rng, xs, (True, True)); return None if r is None else [r]
        S["fill"] = fill
    else:
        a, b, c = [D[t] for t in dom.split()]; S["sides"] = (a, b, c)
        S["box"] = (a.lo, a.hi, 0.0, pi25.hi, 0.0, pi25.hi, b.lo, b.hi, c.lo, c.hi); S["fill"] = fill5
    return S
SEARCH = {name: make(name) for name in TABLE}
