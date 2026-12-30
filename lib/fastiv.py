"""fastiv.py -- faster interval arithmetic.

Importing this module changes class I of pet.py (and so every transcription built on it) in three ways:
  +, -, *, /   are computed on the float endpoints and each endpoint is moved one float outwards.  Binary64
               arithmetic rounds to nearest, so the computed endpoint is within half a unit in the last place
               of the exact one, and the next float outwards bounds it.  (Before: every operation went through
               an Arb ball.  The enclosure property is the same; the cost is less than half.)
  sqrt         the same with math.sqrt (correctly rounded by IEEE 754), lower end clamped at 0.
  undefined    any operation whose result has an endpoint that is not finite, a division by an interval that
               contains 0, and a square root of an interval with a negative point raise Unstable.  The callers
               treat Unstable as "nothing shown, subdivide", which is the release's contract.  (What the
               release's library returns in these cases is not known here; raising is the strictest choice.)
  acos, asin   evaluated by Arb at the two endpoints (the functions are monotone), each rounded outwards.  An
               argument interval that leaves [-1, 1] is first cut down to [-1, 1] (CLIP).  This is sound wherever
               the true argument is in [-1, 1] for every genuine configuration, which holds at each call site:
               h/r with r = sqrt(h^2 + kappa^2) (ell_aux, thetax, ellxmono_r: |h| < r always); the cosine law of
               a triangle (iarc); the sine law of a triangle (ilawbeta in pet).  The excess comes from the
               interval evaluation, not from the geometry.  An argument wholly outside raises Unstable.
               With CLIP off, any excess raises Unstable (strict; used to measure what the cut is worth).
sin, cos, tan and the constants stay with Arb (outward-rounded hull of the ball).
This is interval arithmetic with directed outward rounding, not floating point used as proof.
"""
import math
import pet as B
import chart_intervals as CI

I, U = B.I, CI.Unstable
INF = math.inf; na = math.nextafter; isf = math.isfinite
def make(step):
    """the operations, with the outward step (step=True; without it the result is not an enclosure)."""
    dn = (lambda v: na(v, -INF)) if step else (lambda v: v)
    up = (lambda v: na(v, INF)) if step else (lambda v: v)
    def add(s, o):
        if type(o) is not I: o = I.c(o)
        lo = s.lo + o.lo; hi = s.hi + o.hi
        if not isf(lo + hi): raise U()
        return I(dn(lo), up(hi))
    def sub(s, o):
        if type(o) is not I: o = I.c(o)
        lo = s.lo - o.hi; hi = s.hi - o.lo
        if not isf(lo + hi): raise U()
        return I(dn(lo), up(hi))
    def mul(s, o):
        if type(o) is not I: o = I.c(o)
        a = s.lo * o.lo; b = s.lo * o.hi; c = s.hi * o.lo; d = s.hi * o.hi
        if not (isf(a) and isf(b) and isf(c) and isf(d)): raise U()
        return I(dn(min(a, b, c, d)), up(max(a, b, c, d)))
    def div(s, o):
        if type(o) is not I: o = I.c(o)
        if not (o.lo > 0.0 or o.hi < 0.0): raise U()
        a = s.lo / o.lo; b = s.lo / o.hi; c = s.hi / o.lo; d = s.hi / o.hi
        if not (isf(a) and isf(b) and isf(c) and isf(d)): raise U()
        return I(dn(min(a, b, c, d)), up(max(a, b, c, d)))
    def sqrt(x):
        if not (x.lo >= 0.0 and isf(x.hi)): raise U()
        return I(max(0.0, dn(math.sqrt(x.lo))), up(math.sqrt(x.hi)))
    return add, sub, mul, div, sqrt
add, sub, mul, div, sqrt = make(True)
rsub = lambda s, o: sub(I.c(o), s)
def of(b):                                      # hull of an Arb ball; not finite -> Unstable
    lo, hi = float(b.lower()), float(b.upper())
    if not (isf(lo) and isf(hi)): raise U()
    return I(na(lo, -INF), na(hi, INF))

CLIP = [True]                                   # False: strict inverse functions (argument partly outside [-1, 1] -> Unstable)
def clip(x):
    lo, hi = x.lo, x.hi
    if not (lo <= hi): raise U()
    if lo < -1.0 or hi > 1.0:
        if not CLIP[0]: raise U()
        lo = max(lo, -1.0); hi = min(hi, 1.0)
        if lo > hi: raise U()                   # no point of the argument is in the domain
    return B.arb(lo), B.arb(hi)
def acos(x):                                    # decreasing: endpoints, each rounded outwards
    a, b = clip(x); return I(na(float(b.acos().lower()), -INF), na(float(a.acos().upper()), INF))
def asin(x):                                    # increasing
    a, b = clip(x); return I(na(float(a.asin().lower()), -INF), na(float(b.asin().upper()), INF))
def install():
    I.__add__ = add; I.__sub__ = sub; I.__rsub__ = rsub; I.__mul__ = mul; I.__truediv__ = div
    I.__radd__ = add; I.__rmul__ = mul; I.__rtruediv__ = lambda s, o: div(I.c(o), s)
    I.of = staticmethod(of); B.sqrt_I = sqrt; CI.sqrt_I = sqrt
    CI.acos_I = acos; B.asin_I = asin; CI.asin_I = asin
install()
tan_I = lambda x: I.of(x.ball().tan())
