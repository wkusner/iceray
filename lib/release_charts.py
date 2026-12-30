"""release_charts.py -- the release's triple-contact chart formulas (contact lists), transcribed.

Source: ocaml/pent.ml (lawsines, pinwheeledge, pintedge_extended, deltajedge, ljedge_extended,
tjedge_extended and the eight shared_* charts); the line numbers in the comments are those of code v004.1.
Only the contact lists are transcribed: for chart coordinates it returns the three
(offset, angle) pairs whose pair-lengths the release takes as the sides of the triangle.
The pair-length function itself (ellx / ellxmono) is not transcribed here.

Backend-generic: every function takes a backend M with attributes pi, sigma and a function sin,
so the same text runs on Python floats (class F) and on Arb balls (class A, python-flint).

Base charts return [(x_alpha, alpha), (x_beta, beta), (x_gamma, gamma)].
Shared charts take (alpha_bar, beta_bar, x_bar) and return the pairs in the release's order
(dBC, dAC, dAB): [pair of contact B-C, pair of the shared contact A-C, pair of contact A-B].

"""
import math

class F:
    """float backend"""
    pi = math.pi
    sigma = math.sin(math.pi / 5)
    kappa = math.cos(math.pi / 5)
    sin = staticmethod(math.sin)

def arb_backend(prec=200):
    import flint
    flint.ctx.prec = prec
    class A:
        pi = flint.arb.pi()
        sigma = (flint.arb.pi() / 5).sin()
        kappa = (flint.arb.pi() / 5).cos()
        sin = staticmethod(lambda t: t.sin())
    return A

def lawsines(M, a, al, be, ga):                 # pent.ml:224  (a sin be / sin al, a sin ga / sin al)
    s = M.sin(al)
    return a * M.sin(be) / s, a * M.sin(ga) / s

def c_pinwheel(M, a, b, xg):                    # pent.ml:334
    p15, p25 = M.pi / 5, 2 * M.pi / 5
    g = p15 - (a + b)
    xa, xb = lawsines(M, xg, p25 - a, p25 - b, p25 - g)
    return [(xa, a), (xb, b), (xg, g)]

def c_pint(M, a, b, xa):                        # pent.ml:344
    pi = M.pi; p25 = 2 * pi / 5; p35 = 3 * pi / 5; s2 = 2 * M.sigma
    g = pi - (a + b); a_ = p25 - a; b_ = p25 - b; g_ = p25 - g
    e_ = p35 - a_; e = pi - e_; d = pi - (b_ + e); d_ = pi - d
    w1, w2 = lawsines(M, xa, e_, p25, a_)
    w3, w4 = lawsines(M, s2 + w2, d, b_, e)
    w5, w6 = lawsines(M, s2, d_, p25, g_)
    return [(xa, a), (w4 - w6, b), (w1 + w3 + w5, g)]

def c_delta(M, a, b, xa_):                      # pent.ml:367 (angles returned are the primed ones)
    p15, p25 = M.pi / 5, 2 * M.pi / 5; s2 = 2 * M.sigma
    g = p15 - (a + b); a_ = p25 - a; b_ = p25 - b; g_ = p25 - g
    ya, yg = lawsines(M, s2, b_, a_, g_)
    return [(xa_, a_), (s2 - (yg + xa_), b_), (s2 - ya, g_)]

def c_lj(M, a, b, xa):                          # pent.ml:380
    pi = M.pi; p25 = 2 * pi / 5; p35 = 3 * pi / 5; s2 = 2 * M.sigma
    g = p35 - (a + b); a_ = p25 - a; b_ = p25 - b; g_ = p25 - g; d_ = pi - (a_ + b_)
    s1, b1 = lawsines(M, xa, d_, b_, a_)
    b2, xg = lawsines(M, s2 - s1, p25, g_, d_)
    return [(xa, a), (b1 - b2, b), (xg, g)]

def c_tj(M, a, b, xg):                          # pent.ml:400
    pi = M.pi; p25 = 2 * pi / 5; s2 = 2 * M.sigma
    g = pi - (a + b); a_ = p25 - a; b_ = p25 - b; g_ = p25 - g
    d_ = pi - (p25 + g_); e_ = pi - (p25 + b_)
    t1, s1 = lawsines(M, xg, d_, g_, p25)
    a2, t2 = lawsines(M, s2 - s1, e_, d_, a_)
    t3 = s2 + t1 - t2
    a3, xb = lawsines(M, t3, p25, b_, e_)
    return [(a2 - a3, a), (xb, b), (xg, g)]

def sh_pinwheel(M, al, be, xb):                 # pent.ml:425
    c = c_pinwheel(M, M.pi / 5 - (al + be), al, xb)
    return [c[1], c[2], c[0]]

def sh_pint(M, al, be, xb):                     # pent.ml:430
    c = c_pint(M, be, al, xb)
    return [c[1], c[0], c[2]]

def sh_lj1(M, al_, be, xb):                     # pent.ml:434
    pi = M.pi; p25 = 2 * pi / 5; p35 = 3 * pi / 5; s2 = 2 * M.sigma
    al = p25 - al_; g = p35 - (al + be); b_ = p25 - be; g_ = p25 - g; d_ = pi - (al_ + g_)
    c1, xaa = lawsines(M, s2, d_, al_, g_)
    a, c2 = lawsines(M, xb, d_, b_, p25)
    return [(xaa - a, al), (xb, be), (c1 + c2, g)]

def sh_lj2(M, al, be, xb):                      # pent.ml:451
    c = c_lj(M, be, al, xb)
    return [c[1], c[0], c[2]]

def sh_lj3(M, al, be, xb):                      # pent.ml:459
    pi = M.pi; p25 = 2 * pi / 5; p35 = 3 * pi / 5; s2 = 2 * M.sigma
    g = p35 - (al + be); a_ = p25 - al; b_ = p25 - be; g_ = p25 - g; d_ = pi - (a_ + g_)
    s1, a1 = lawsines(M, xb, d_, p25, b_)
    xg, aa = lawsines(M, s2 - s1, a_, d_, g_)
    return [(aa - a1, al), (xb, be), (xg, g)]

def sh_tj1(M, al, be, xb):                      # pent.ml:478
    pi = M.pi; p25 = 2 * pi / 5; s2 = 2 * M.sigma
    g = pi - (al + be); a_ = p25 - al; b_ = p25 - be; g_ = p25 - g
    d_ = pi - (a_ + g_); e_ = pi - (p25 + b_)
    s1, a2 = lawsines(M, xb, e_, p25, b_)
    a1, cc = lawsines(M, s2, d_, g_, a_)
    c2, a3 = lawsines(M, s2 - s1, d_, e_, p25)
    return [((a1 + a3) - a2, al), (xb, be), (cc - c2, g)]

def sh_tj2(M, al, be, xb):                      # pent.ml:492
    c = c_tj(M, M.pi - (al + be), al, xb)
    return [c[1], c[2], c[0]]

def sh_tj3(M, al_, be, xb):                     # pent.ml:502
    pi = M.pi; p25 = 2 * pi / 5; s2 = 2 * M.sigma
    al = p25 - al_; g = pi - (al + be); b_ = p25 - be; g_ = p25 - g
    e_ = pi - (al_ + p25); d_ = pi - (b_ + p25)
    c2, a2 = lawsines(M, s2, e_, al_, p25)
    a1, s1 = lawsines(M, xb, d_, b_, p25)
    a3, cc = lawsines(M, s2 - s1, e_, g_, d_)
    return [((a2 + a3) - a1, al), (xb, be), (cc - c2, g)]

BASE = {"pinwheel": c_pinwheel, "pint": c_pint, "deltaj": c_delta, "lj": c_lj, "tj": c_tj}
SHARED = {"sh_pinwheel": sh_pinwheel, "sh_pint": sh_pint, "sh_lj1": sh_lj1, "sh_lj2": sh_lj2,
          "sh_lj3": sh_lj3, "sh_tj1": sh_tj1, "sh_tj2": sh_tj2, "sh_tj3": sh_tj3}
