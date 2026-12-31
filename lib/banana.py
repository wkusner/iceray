"""banana.py -- the contact-domain enclosure theta_banana (banana.ml), transcribed.

theta_banana lx theta' is meant to enclose the receptor inclination theta over all contacts of two pentagons
whose centre distance lies in lx and whose pointer inclination lies in theta', on the branch of positive height
(the pointer vertex beyond the midpoint of the receptor edge); theta_banana_neg is the mirror branch; None means
that no contact has (theta', l) in the rectangle.  The release does not evaluate theta on the rectangle: it
collects candidate points (corners inside the domain, crossings of the rectangle's sides with the boundary curves
I to V, the ridge in box 0, two interior extrema) and returns the hull of theta_hpos at these points.  That the
extrema of theta over the rectangle are among these candidates is, in the release's words, a mathematical
contract.  The paper proves it (Appendix A.3); it is not relied on here (banana_check.py checks every call instead).
Transcribed: theta_hpos, the curves, the boxes, find_critical_points, critical_points_box, critical_points_banana,
theta_banana, theta_banana_neg.  iloc, iarc from chart_intervals.py; arithmetic of fastiv.py.
The square root in theta_hpos is cut at 0 (sqrt_h below).
"""
from flint import arb
import fastiv
import chart_intervals as CI
import pet as B
from pet import I, gg, ll, min_I, max_I, cos_I, pi15, pi25, kappa, ONE, ZERO

PI = arb.pi(); two, sigma, pi310, pi65 = CI.two, CI.sigma, CI.pi310, CI.pi65; pi110 = I.of(PI / 10)
merge, meet = CI.merge, CI.meet; acos = lambda x: CI.acos_I(x); sqrt = lambda x: B.sqrt_I(x); asin = lambda x: B.asin_I(x)
MUT = None
SQRT_CUT = [True]
def sqrt_h(x):
    """the square root in theta_hpos, h = sqrt(r^2 - kappa^2).  r is the distance from the pointer's vertex to the receptor's
    centre, at least the inradius kappa for every genuine contact, so a radicand interval reaching below 0 may be cut at 0
    (sound for the same reason as the cut of acos in fastiv.py).  With SQRT_CUT off it is undefined (Unstable) instead."""
    if x.lo < 0.0 and SQRT_CUT[0]:
        if x.hi < 0.0: raise CI.Unstable()
        x = I(0.0, x.hi)
    return sqrt(x)
class Void(Exception): pass                              # the release's Failure "inter_I void"
def inter(x, y):
    t = I(max(x.lo, y.lo), min(x.hi, y.hi))
    if not t.lo <= t.hi: raise Void()
    return t
def theta_hpos(lx, th_):                                 # banana.ml: theta_hpos
    ly = CI.iloc(ONE, lx, pi25 - th_); r = CI.iloc(ONE, lx, th_)
    h = sqrt_h(r * r - kappa * kappa)
    delta = pi310 + CI.iarc(r, two * sigma, ly); phi_ = asin(h / r)
    alpha = pi65 - (delta + phi_) if MUT != "hpos-sign" else pi65 - (delta - phi_)
    return inter(alpha - th_, merge(ZERO, pi25))
curveIt = lambda t: acos(two * kappa / t) - pi15
curveIIt = lambda t: acos(t / two)
curveIIIt = lambda t: -curveIt(t)
curveIVtpos = lambda t: acos((ONE + t * t - kappa * kappa) / (two * t))
curveIVtneg = lambda t: -curveIVtpos(t)
curveVt = lambda t: acos((ONE + kappa) / t)
curveIth = lambda th: two * kappa / cos_I(th + pi15)
curveIIth = lambda th: two * cos_I(th)
curveIIIth = lambda th: curveIth(-th)
def curveIVth(th): c = cos_I(th); return c + sqrt(c * c + kappa * kappa - ONE)
sq = lambda t: t * t
ks = sqrt(sq(two * kappa) + sq(sigma)); thks = acos(two * kappa / ks); k1s = sqrt(sq(ONE + kappa) + sq(sigma))
box0 = (merge(ZERO, pi110), merge(ONE + kappa, k1s)); box1 = (merge(thks - pi15, ZERO), merge(ks, two))
box2 = (merge(ZERO, pi110), merge(k1s, two)); box3 = (merge(ZERO, pi15 - thks), merge(ks, ONE + kappa))
box4 = (merge(pi15 - thks, pi110), merge(two * kappa, ONE + kappa)); box5 = (merge(pi110, pi15), merge(two * kappa, k1s))
def ridgeless():
    return [(box1, (curveIVth, curveIVtneg), (curveIth, curveIt)), (box2, None, (curveIIth, curveIIt)), (box3, (curveIVth, curveIVtpos), None),
            (box4, (curveIIIth, curveIIIt), None), (box5, (curveIIIth, curveIIIt), (curveIIth, curveIIt))]
someinter = lambda x, y: None if (gg(x, y) or gg(y, x)) else inter(x, y)
def restrict(xy, bxy):
    x1 = someinter(xy[0], bxy[0]); y1 = someinter(xy[1], bxy[1])
    return None if (x1 is None or y1 is None) else (x1, y1)
def max_theta_box0(ridget, x, y):
    lx = min_I(y); th = ridget(lx)
    if ll(th, x): return [(min_I(x), lx)]
    if gg(th, x): return [(max_I(x), lx)]
    return [(th, lx)]
def critical_theta_box0(ridget, r):
    if r is None: return []
    x, y = r; lx = max_I(y)
    return [(min_I(x), lx), (max_I(x), lx)] + max_theta_box0(ridget, x, y)
def never(_): raise AssertionError("invalid function extraction")
def find_critical_points(x, y, lowerc, upperc):          # banana.ml: find_critical_points
    ucx, ucy = upperc if upperc is not None else ((lambda t, v=max_I(y) + ONE: v), never)
    lcx, lcy = lowerc if lowerc is not None else ((lambda t, v=min_I(y) - ONE: v), never)
    xmin, xmax, ymin, ymax = min_I(x), max_I(x), min_I(y), max_I(y)
    lL, uL = lcx(xmin), ucx(xmin); lR, uR = lcx(xmax), ucx(xmax)
    corners = [p for p in ((xmin, ymin), (xmin, ymax)) if meet(p[1], merge(lL, uL))] + [p for p in ((xmax, ymin), (xmax, ymax)) if meet(p[1], merge(lR, uR))]
    curve_points = [p for p in ((xmin, lL), (xmin, uL), (xmax, lR), (xmax, uR)) if meet(p[1], y)]
    horiz = [(cy(yy), yy) for (lhs, rhs, yy, cy) in ((lL, lR, ymin, lcy), (lL, lR, ymax, lcy), (uL, uR, ymin, ucy), (uL, uR, ymax, ucy)) if meet(yy, merge(lhs, rhs))]
    return {"no-horiz": corners + curve_points, "no-vert": corners + horiz, "no-corners": curve_points + horiz}.get(MUT, corners + curve_points + horiz)
def critical_points_box(xy, boxdata):
    bxy, lowerc, upperc = boxdata; r = restrict(xy, bxy)
    return [] if r is None else find_critical_points(r[0], r[1], lowerc, upperc)
def critical_points_banana(x, y):                        # banana.ml: critical_points_banana
    v1 = [p for bd in ridgeless() for p in critical_points_box((x, y), bd)]
    gmax = (pi15 - thks, ks); gmin = (ZERO, two)
    v = v1 + ([] if MUT == "no-box0" else critical_theta_box0(curveVt, restrict((x, y), box0)))
    xmin, xmax, ymin, ymax = min_I(x), max_I(x), min_I(y), max_I(y)
    onb = [p for p in v if meet(p[0], xmin) or meet(p[0], xmax) or meet(p[1], ymin) or meet(p[1], ymax)]
    glob = ([gmax] if meet(gmax[0], x) and meet(gmax[1], y) else []) + ([gmin] if meet(gmin[0], x) and meet(gmin[1], y) else [])
    return ([] if MUT == "no-global" else glob) + onb
def theta_banana(lx, th_):
    vals = [theta_hpos(l, t) for (t, l) in critical_points_banana(th_, lx)]
    if not vals: return None
    out = vals[0]
    for t in vals[1:]: out = merge(out, t)
    return out
def theta_banana_neg(lx, th_):
    t = theta_banana(lx, -th_)
    return None if t is None else pi25 - t
