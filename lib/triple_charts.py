"""triple_charts.py -- interval transcriptions of the release's triple-contact charts.

Transcribed from pent.ml: deltajedge, pintedge_extended, ljedge_extended, tjedge_extended, the eight
shared charts (shared_pintedge, shared_pinwheeledge, shared_lj1..3edge, shared_tj1..3edge) and their
out-of-domain tests (outdomfn_shared_*).  lawsines and pinwheeledge are those of pinwheel.py; ellx and
ellxmono those of chart_intervals.py.  Arithmetic: class I of pet.py as changed by fastiv.py.
A shared chart takes (alpha-bar, beta-bar, x-bar) and returns (dBC, dAC, dAB) and, where the release has an
extended form, the offsets its out-of-domain test reads.
"""
from flint import arb
import fastiv
import chart_intervals as CI
from pet import I, gg, ll, pi15, pi25
from pinwheel import lawsines, pinwheeledge

PI = arb.pi(); two, sigma = CI.two, CI.sigma; s2 = two * sigma
pi = I.of(PI); pi35 = I.of(3 * PI / 5); pi45 = I.of(4 * PI / 5)
q = lambda a, b: I.of(arb(a) / b)
ellx, ellm = CI.ellx, CI.ellxmono
PINT_C = q(605, 10000)

def deltajedge(al, be, xa_):                             # pent.ml: deltajedge -> (l1, l2, l3), offsets
    ga = pi15 - (al + be); al_, be_, ga_ = pi25 - al, pi25 - be, pi25 - ga
    ya, yg = lawsines(s2, be_, al_, ga_); xb_ = s2 - (yg + xa_); xg_ = s2 - ya
    return (ellm(xa_, al_), ellm(xb_, be_), ellm(xg_, ga_)), (xa_, xb_, xg_)
def pintedge_ext(al, be, xa):                            # pent.ml: pintedge_extended -> (l1, l2, l3), (xa, xb, xg)
    ga = pi - (al + be); al_, be_, ga_ = pi25 - al, pi25 - be, pi25 - ga
    ep_ = pi35 - al_; ep = pi - ep_; de = pi - (be_ + ep); de_ = pi - de
    w1, w2 = lawsines(xa, ep_, pi25, al_); w3, w4 = lawsines(s2 + w2, de, be_, ep); w5, w6 = lawsines(s2, de_, pi25, ga_)
    xb = w4 - w6; xg = w1 + w3 + w5
    return (ellm(xa, al), ellm(xb, be), ellm(xg, ga)), (xa, xb, xg)
def ljedge_ext(al, be, xa):                              # pent.ml: ljedge_extended
    ga = pi35 - (al + be); al_, be_, ga_ = pi25 - al, pi25 - be, pi25 - ga; de_ = pi - (al_ + be_)
    s1, b1 = lawsines(xa, de_, be_, al_); b2, xg = lawsines(s2 - s1, pi25, ga_, de_); xb = b1 - b2
    return (ellm(xa, al), ellm(xb, be), ellm(xg, ga)), (xa, xb, xg)
def tjedge_ext(al, be, xg):                              # pent.ml: tjedge_extended
    ga = pi - (al + be); al_, be_, ga_ = pi25 - al, pi25 - be, pi25 - ga
    de_ = pi - (pi25 + ga_); ep_ = pi - (pi25 + be_)
    t1, s1 = lawsines(xg, de_, ga_, pi25); a2, t2 = lawsines(s2 - s1, ep_, de_, al_)
    a3, xb = lawsines(s2 + t1 - t2, pi25, be_, ep_); xa = a2 - a3
    return (ellm(xa, al), ellm(xb, be), ellm(xg, ga)), (xa, xb, xg)
BASE = {"pinwheel": lambda a, b, x: (pinwheeledge(a, b, x), None), "pint": pintedge_ext, "lj": ljedge_ext, "tj": tjedge_ext, "deltaj": deltajedge}

# shared charts: (alpha-bar, beta-bar, x-bar) -> (dBC, dAC, dAB), (offset of BC, of AC, of AB) or None
def sh_pinwheel(al, be, xb):
    dAB, dBC, dAC = pinwheeledge(pi15 - (al + be), al, xb); return (dBC, dAC, dAB), None
def sh_pint(al, be, xb):
    (dAC, dBC, dAB), (x1, x2, x3) = pintedge_ext(be, al, xb); return (dBC, dAC, dAB), (x2, x1, x3)
def sh_lj1(al_, be, xb):                                 # shared_lj1edge_extended (plain ellx, as in the release)
    al = pi25 - al_; ga = pi35 - (al + be); be_, ga_ = pi25 - be, pi25 - ga; de_ = pi - (al_ + ga_)
    c1, xaa = lawsines(s2, de_, al_, ga_); a, c2 = lawsines(xb, de_, be_, pi25); xa = xaa - a; xc = c1 + c2
    return (ellx(xa, al), ellx(xb, be), ellx(xc, ga)), (xa, xb, xc)
def sh_lj2(al, be, xb):
    (dAC, dBC, dAB), (x1, x2, x3) = ljedge_ext(be, al, xb); return (dBC, dAC, dAB), (x2, x1, x3)
def sh_lj3(al, be, xb):                                  # shared_lj3edge_extended
    ga = pi35 - (al + be); al_, be_, ga_ = pi25 - al, pi25 - be, pi25 - ga; de_ = pi - (al_ + ga_)
    s1, a1 = lawsines(xb, de_, pi25, be_); xg, aa = lawsines(s2 - s1, al_, de_, ga_); xa = aa - a1
    return (ellx(xa, al), ellx(xb, be), ellx(xg, ga)), (xa, xb, xg)
def sh_tj1(al, be, xb):                                  # shared_tj1edge
    ga = pi - (al + be); al_, be_, ga_ = pi25 - al, pi25 - be, pi25 - ga; de_ = pi - (al_ + ga_); ep_ = pi - (pi25 + be_)
    s1, a2 = lawsines(xb, ep_, pi25, be_); a1, cc = lawsines(s2, de_, ga_, al_); c2, a3 = lawsines(s2 - s1, de_, ep_, pi25)
    xa = (a1 + a3) - a2; xc = cc - c2
    return (ellx(xa, al), ellx(xb, be), ellx(xc, ga)), (xa, xb, xc)
def sh_tj2(al, be, xb):
    (dAB, dBC, dAC), (x1, x2, x3) = tjedge_ext(pi - (al + be), al, xb); return (dBC, dAC, dAB), (x2, x3, x1)
def sh_tj3(al_, be, xb):                                 # shared_tj3edge_extended
    al = pi25 - al_; ga = pi - (al + be); be_, ga_ = pi25 - be, pi25 - ga; ep_ = pi - (al_ + pi25); de_ = pi - (be_ + pi25)
    c2, a2 = lawsines(s2, ep_, al_, pi25); a1, s1 = lawsines(xb, de_, be_, pi25); a3, cc = lawsines(s2 - s1, ep_, ga_, de_)
    xa = (a2 + a3) - a1; xg = cc - c2
    return (ellx(xa, al), ellx(xb, be), ellx(xg, ga)), (xa, xb, xg)

o1535 = lambda al, be: gg(pi15, al + be) or gg(al + be, pi35)
o3545 = lambda al, be: gg(pi35, al + be) or gg(al + be, pi45)
osig = lambda x: ll(x, CI.B.ZERO) or gg(x, s2)
def out_pint(al, be, xb):                                # outdomfn_shared_pint
    if gg(pi35, al + be) or gg(xb, PINT_C): return True
    return gg(sh_pint(al, be, xb)[1][2], s2)
out_pinwheel = lambda al, be, xb: gg(al + be, pi15) or gg(xb, q(8, 10))
def out_lj1(al_, be, xb):
    if o1535(pi25 - al_, be): return True
    _, (xa, _, xc) = sh_lj1(al_, be, xb); return osig(xa) or osig(xc)
out_lj2 = lambda al, be, xb: o1535(al, be)
def out_lj3(al, be, xb):
    if o1535(al, be) or gg(al, q(9, 10)): return True
    _, (xa, _, xc) = sh_lj3(al, be, xb); return osig(xa) or osig(xc)
out_tj1 = lambda al, be, xb: o3545(al, be) or ll(be, q(1, 1))
def out_tj2(al, be, xb):
    if o3545(al, be): return True
    _, (x2, _, x1) = sh_tj2(al, be, xb); return osig(x1) or osig(x2)
out_tj3 = lambda al_, be, xb: o3545(pi25 - al_, be)
# the release's order of types (dimer.ml: dimer_types): index -> (name, chart, out-of-domain test)
DTYPES = [("pint", sh_pint, out_pint), ("pinw", sh_pinwheel, out_pinwheel), ("lj1", sh_lj1, out_lj1), ("lj2", sh_lj2, out_lj2),
          ("lj3", sh_lj3, out_lj3), ("tj1", sh_tj1, out_tj1), ("tj2", sh_tj2, out_tj2), ("tj3", sh_tj3, out_tj3)]
