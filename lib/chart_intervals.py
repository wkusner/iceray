"""chart_intervals.py -- the interval forms of the chart functions of pent.ml:
iloc (three branches), iarc (three branches), areamin_acute, ellx, thetax, shifted_thetax, ethetax, theta'mono,
thetamono, ellxmono_r, ellxmono.

What each must enclose:
  iloc a b t          sqrt(a^2 + b^2 - 2ab cos t) for all points of the box (a, b >= 0)
  iarc a b c          the angle opposite c in the triangle with sides a, b, c, for all triangles in the box
  areamin_acute       a lower bound for the area of every NON-OBTUSE triangle with sides in the box
  ellxmono x al       the centre distance l(x, al) on the box, x in [0, 2 sigma], al in [0, 4pi/5] (extended chart)
  thetamono, theta'mono   theta and theta' of ethetax on the box (same domain)
The transcription is of the release's algorithm in outward-rounded float intervals (class I of pet.py).
"""
from flint import arb, ctx
import pet as B
from pet import I, m, min_I, max_I, gg, ll, sin_I, cos_I, asin_I, sqrt_I, pi15, pi25, kappa, ONE

ctx.prec = 100
PI = arb.pi(); KAP = (PI / 5).cos(); SIG = (PI / 5).sin(); P25 = 2 * PI / 5
sigma = I.of(SIG); pi310 = I.of(3 * PI / 10); pi65 = I.of(6 * PI / 5); pi45 = I.of(4 * PI / 5); two = m(2.0); four = m(4.0)
class Unstable(Exception): pass
def chk(x):
    if x.lo != x.lo or x.hi != x.hi: raise Unstable()
    return x
acos_I = lambda x: chk(I.of(x.ball().acos()))
merge = lambda x, y: I(min(x.lo, y.lo), max(x.hi, y.hi))
max2 = lambda x, y: max_I(merge(x, y)); min2 = lambda x, y: min_I(merge(x, y))
meet = lambda x, y: not (gg(x, y) or gg(y, x))
mn, mx = min_I, max_I
MUT = None                                             # name of the alteration in force (controls)

def iloc(a, b, theta):                                 # pent.ml:228-244
    costh = cos_I(theta)
    if not ll(a, b): a, b = b, a
    f = lambda a, b, c: chk(sqrt_I(a * a + b * b - two * a * b * c))
    if gg(b * costh, a):
        if MUT == "iloc-obtuse": return merge(f(mx(a), mx(b), mn(costh)), f(mn(a), mn(b), mx(costh)))
        return merge(f(mn(a), mx(b), mn(costh)), f(mx(a), mn(b), mx(costh)))
    if ll(b * costh, a) and ll(a * costh, b):
        if MUT == "iloc-acute": return merge(f(mn(a), mx(b), mn(costh)), f(mx(a), mn(b), mx(costh)))
        return merge(f(mx(a), mx(b), mn(costh)), f(mn(a), mn(b), mx(costh)))
    return f(a, b, costh)

def iarc(a, b, cop):                                   # pent.ml:206-221
    f = lambda a, b, c: acos_I((a * a + b * b - c * c) / (two * a * b))
    if not ll(a, b): a, b = b, a
    if gg(b * b, a * a + cop * cop):
        if MUT == "iarc-obtuse": return merge(f(mx(a), mx(b), mn(cop)), f(mn(a), mn(b), mx(cop)))
        return merge(f(mn(a), mx(b), mn(cop)), f(mx(a), mn(b), mx(cop)))
    if ll(b * b, a * a + cop * cop) and ll(a * a, b * b + cop * cop):
        if MUT == "iarc-acute": return merge(f(mn(a), mx(b), mn(cop)), f(mx(a), mn(b), mx(cop)))
        return merge(f(mx(a), mx(b), mn(cop)), f(mn(a), mn(b), mx(cop)))
    return f(a, b, cop)

def area_I(y1, y2, y3):                                # pent.ml:190-197
    x1, x2, x3 = y1 * y1, y2 * y2, y3 * y3
    return chk(sqrt_I(two * (x1 * x2 + x2 * x3 + x3 * x1) - x1 * x1 - x2 * x2 - x3 * x3)) / four
def areamin_acute(y1, y2, y3):                         # pent.ml:202
    if MUT == "area-max": return area_I(mx(y1), mx(y2), mx(y3))
    return area_I(mn(y1), mn(y2), mn(y3))

def ellx(x, alpha):                                    # pent.ml:246-254
    h = sigma - x; r = sqrt_I(h * h + kappa * kappa)
    return iloc(ONE, r, (alpha + pi310) + acos_I(h / r))
def thetax(xa, alpha):                                 # pent.ml:257-267
    h = xa - sigma; r = sqrt_I(h * h + kappa * kappa); delta = pi65 - (alpha + asin_I(h / r))
    elx = iloc(r, ONE, delta); ely = iloc(r, two * sigma, delta - pi310)
    thp = pi25 - iarc(ONE, elx, ely)
    return elx, alpha - thp, thp
def shifted_thetax(xa, alpha):                         # pent.ml:270-272
    elx, th, thp = thetax(two * sigma - xa, alpha - pi25)
    return elx, thp + pi25, th
def ethetax(xa, alpha):                                # pent.ml:274-290 (mergefn inlined)
    if MUT == "no-shift" or ll(alpha, pi25): return thetax(xa, alpha)
    if gg(alpha, pi25): return shifted_thetax(xa, alpha)
    u = thetax(xa, merge(mn(alpha), pi25)); v = shifted_thetax(xa, merge(mx(alpha), pi25))
    return tuple(merge(p, q) for p, q in zip(u, v))
def thetapmono(xa, alpha):                             # pent.ml:292-295
    if MUT == "thp-cross": return merge(ethetax(mn(xa), mx(alpha))[2], ethetax(mx(xa), mn(alpha))[2])
    return merge(ethetax(mn(xa), mn(alpha))[2], ethetax(mx(xa), mx(alpha))[2])
def thetamono(xa, alpha):                              # pent.ml:297-300
    if MUT == "th-same": return merge(ethetax(mn(xa), mn(alpha))[1], ethetax(mx(xa), mx(alpha))[1])
    return merge(ethetax(mn(xa), mx(alpha))[1], ethetax(mx(xa), mn(alpha))[1])
def ellxmono_r(xa, alpha):                             # pent.ml:302-317
    def ellmax(x):
        h = x - sigma; r = sqrt_I(kappa * kappa + h * h); alpham = pi15 - asin_I(h / r)
        if meet(alpham, alpha) and MUT != "ellmax-ends": return ellx(x, alpham)
        return max2(ellx(x, mn(alpha)), ellx(x, mx(alpha)))
    ellM = max2(ellmax(mn(xa)), ellmax(mx(xa)))
    def ellmin(alp):
        xm = sigma + sin_I(alp - pi15)
        if meet(xm, xa) and MUT != "ellmin-ends": return ellx(xm, alp)
        return min2(ellx(mn(xa), alp), ellx(mx(xa), alp))
    return merge(min2(ellmin(mn(alpha)), ellmin(mx(alpha))), ellM)
def ellxmono(xa, alpha):                               # pent.ml:319-324
    if MUT == "ell-nofold" or ll(alpha, pi25): a2 = alpha
    elif gg(alpha, pi25): a2 = pi45 - alpha
    else: a2 = merge(min2(alpha, pi45 - alpha), pi25)
    return ellxmono_r(xa, a2)
