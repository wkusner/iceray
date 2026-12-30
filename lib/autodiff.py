"""autodiff.py -- first-order automatic differentiation, after autodiff.ml.

A jet is a pair (v, d) of intervals (Arb balls).  For a box of chart coordinates and a constant direction w, the jet
of a function f contains (f(p), Df(p).w) for every point p of the box.  Each rule (sum, product, quotient, square
root, sine, cosine, arc sine, arc cosine) is the exact differentiation rule evaluated in interval arithmetic, so
this holds by induction on the expression wherever the function is differentiable.
Differentiated chart functions: lawsinesD, locD, ell_auxD, ellD, pinwheeledgeD, ljedge_extendedD, the four shared
charts used by stage 6, and area_D.
"""
from flint import arb, ctx
ctx.prec = 100
MUT = None
PI = arb.pi(); KAP = (PI / 5).cos(); SIG = (PI / 5).sin()

class J:                                                      # autodiff.ml: (value, first derivative)
    def __init__(s, v, d=0): s.v, s.d = arb(v), arb(d)
    def __add__(s, o): o = jet(o); return J(s.v + o.v, s.d + o.d)
    def __sub__(s, o): o = jet(o); return J(s.v - o.v, s.d - o.d)
    def __rsub__(s, o): return jet(o) - s
    def __mul__(s, o):
        o = jet(o); return J(s.v * o.v, s.v * o.d - s.d * o.v if MUT == "product" else s.v * o.d + s.d * o.v)
    __rmul__ = __mul__
    def __truediv__(s, o):
        o = jet(o); return J(s.v / o.v, (s.d * o.v - s.v * o.d) / (o.v if MUT == "quotient" else o.v * o.v))
jet = lambda x: x if isinstance(x, J) else J(x)
sqrtD = lambda a: J(a.v.sqrt(), a.d / ((1 if MUT == "sqrt" else 2) * a.v.sqrt()))
sinD = lambda a: J(a.v.sin(), (-1 if MUT == "sin" else 1) * a.v.cos() * a.d)
cosD = lambda a: J(a.v.cos(), (1 if MUT == "cos" else -1) * a.v.sin() * a.d)
acosD = lambda a: J(a.v.acos(), (1 if MUT == "acos" else -1) * a.d / (1 - a.v * a.v).sqrt())
kD, sD = J(KAP), J(SIG); p15, p25, p35 = J(PI / 5), J(2 * PI / 5), J(3 * PI / 5)
def lawsinesD(a, al, be, ga): aa = a / sinD(al); return aa * sinD(be), aa * sinD(ga)
def locD(a, b, th): return sqrtD(a * a + b * b - 2 * a * b * cosD(th))
def ell_auxD(h, psi): r = sqrtD(h * h + kD * kD); return locD(J(1), r, psi + acosD(h / r))
def ellD(x, al): return ell_auxD(sD - x, al + J(3 * PI / 10))
def pinwheeledgeD(al, be, xg):
    ga = p15 - (al + be); xa, xb = lawsinesD(xg, p25 - al, p25 - be, p25 - ga)
    return ellD(xa, al), ellD(xb, be), ellD(xg, ga)
def ljedgeD(al, be, xa):
    ga = p35 - (al + be); al_, be_, ga_ = p25 - al, p25 - be, p25 - ga; de_ = J(PI) - (al_ + be_)
    s1, b1 = lawsinesD(xa, de_, be_, al_); b2, xg = lawsinesD(2 * sD - s1, p25, ga_, de_)
    return ellD(xa, al), ellD(b1 - b2, be), ellD(xg, ga)
def sh_pinwheel(al, be, xb): return pinwheeledgeD(p15 - (al + be), al, xb)
def sh_lj1(al_, be, xb):
    al = p25 - al_; ga = p35 - (al + be); be_, ga_ = p25 - be, p25 - ga; de_ = J(PI) - (al_ + ga_)
    c1, xaa = lawsinesD(2 * sD, de_, al_, ga_); a, c2 = lawsinesD(xb, de_, be_, p25)
    return ellD(xaa - a, al), ellD(xb, be), ellD(c1 + c2, ga)
def sh_lj2(al, be, xb): return ljedgeD(be, al, xb)
def sh_tj3(al_, be, xb):
    al = p25 - al_; ga = J(PI) - (al + be); be_, ga_ = p25 - be, p25 - ga; ep_ = J(PI) - (al_ + p25); de_ = J(PI) - (be_ + p25)
    c2, a2 = lawsinesD(2 * sD, ep_, al_, p25); a1, s1 = lawsinesD(xb, de_, be_, p25); a3, cc = lawsinesD(2 * sD - s1, ep_, ga_, de_)
    return ellD((a2 + a3) - a1, al), ellD(xb, be), ellD(cc - c2, ga)
def area_D(y1, y2, y3):
    x1, x2, x3 = y1 * y1, y2 * y2, y3 * y3
    return sqrtD(2 * (x1 * x2 + x2 * x3 + x3 * x1) - x1 * x1 - x2 * x2 - x3 * x3) / 4
CH = {"sh_pinwheel": sh_pinwheel, "sh_lj1": sh_lj1, "sh_lj2": sh_lj2, "sh_tj3": sh_tj3}
