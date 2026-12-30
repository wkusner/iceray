"""pet.py -- the pentagon existence test Pet.pet of the release, in interval form, and the interval class I.

Two unit pentagons X, Y at centre distance l.  Each has a vertex nearest to the line of centres, at inclination
p (for X) and q (for Y), 0 <= p, q <= pi/5, measured at its own centre from the direction of the other centre; s = +1
if the two nearest vertices are on the same side of the line of centres, s = -1 otherwise.  With t1 = min(p, q),
t2 = max(p, q):
        L(t1, t2, s) = (kappa + cos(t1 + s (t2 - pi/5))) / cos(t2 - pi/5)
is the contact distance: the pentagons overlap for l < L, touch without overlapping at l = L, are disjoint for l > L.

The interval form is a transcription of pet.ml of the release (periodize_pent, splitat0, reorder, resize, pet0,
case_pet_pos, case_pet_neg, pet) in outward-rounded intervals.  Soundness means: never False on a box that contains
a touching, non-overlapping pair.
The transcription is of the release's algorithm, not of its interval library: intervals here are float pairs, every
operation is enclosed with Arb and rounded outward (fastiv.py replaces the arithmetic for the modules that import
it).  iloc is always called by pet.ml with degenerate (one-point) intervals, so its monotonicity branches play no
part and it is evaluated directly.
"""
import math
from flint import arb, ctx

ctx.prec = 100
PI = arb.pi(); KAP = (PI / 5).cos(); SIG = (PI / 5).sin()

# ---------------------------------------------------------------- interval form (transcription of pet.ml)
def up(x): return math.nextafter(x, math.inf)
def dn(x): return math.nextafter(x, -math.inf)

class I:
    __slots__ = ("lo", "hi")
    def __init__(self, lo, hi): self.lo = lo; self.hi = hi
    def ball(self):
        return arb(self.lo) if self.lo == self.hi else arb(self.lo).union(arb(self.hi))
    @staticmethod
    def of(b):                                 # outward-rounded float hull of an Arb ball
        return I(dn(float(b.lower())), up(float(b.upper())))
    @staticmethod
    def c(o): return o if isinstance(o, I) else I(float(o), float(o))
    def __add__(s, o): return I.of(s.ball() + I.c(o).ball())
    def __sub__(s, o): return I.of(s.ball() - I.c(o).ball())
    def __rsub__(s, o): return I.of(I.c(o).ball() - s.ball())
    def __mul__(s, o): return I.of(s.ball() * I.c(o).ball())
    def __truediv__(s, o): return I.of(s.ball() / I.c(o).ball())
    def __neg__(s): return I(-s.hi, -s.lo)
    def __repr__(s): return "[%.17g, %.17g]" % (s.lo, s.hi)

m = lambda r: I(r, r)
ONE = m(1.0); ZERO = m(0.0)
pi15 = I.of(PI / 5); pi25 = I.of(2 * PI / 5); kappa = I.of(KAP)
sin_I = lambda x: I.of(x.ball().sin()); cos_I = lambda x: I.of(x.ball().cos())
asin_I = lambda x: I.of(x.ball().asin()); sqrt_I = lambda x: I.of(x.ball().sqrt())
min_I = lambda y: I(y.lo, y.lo); max_I = lambda y: I(y.hi, y.hi)
gg = lambda x, y: x.lo > y.hi                  # >>
ll = lambda x, y: x.hi < y.lo                  # <<
gge = lambda x, y: x.lo >= y.hi                # >>=
lle = lambda x, y: x.hi <= y.lo                # <<=
def inter_I(x, y):
    t = I(max(x.lo, y.lo), min(x.hi, y.hi))
    if not t.lo <= t.hi: raise ValueError("inter_I void")
    return t
def iloc(a, b, theta):                         # degenerate arguments only (see the header)
    return sqrt_I(a * a + b * b - m(2.0) * a * b * cos_I(theta))

def periodize1(ix):
    if ix.hi >= 1.0 + ix.lo: return [I(0.0, 1.0)]
    iy = ix - m(float(math.floor(ix.lo)))
    if iy.hi <= 1.0: return [iy]
    return [I(iy.lo, 1.0), I(0.0, iy.hi - 1.0)]
def periodize(ix, r):
    if not gg(r, m(1.0e-8)): raise ValueError("underflow periodize")
    return [r * t for t in periodize1(ix / r)]
def periodize_min(ix, r, a): return [a + t for t in periodize(ix - a, r)]
def periodize_pent(ix): return periodize_min(ix, pi25, -pi15)
def ilawbeta(alpha, a, b): return asin_I(b * sin_I(alpha) / a)

def case_pet_pos(l, itheta_, iabstheta, mut):
    abstheta = min_I(iabstheta) if mut == "pos-t2-min" else max_I(iabstheta)
    locx = lambda th: iloc(l, ONE, th)
    beta = lambda th: ilawbeta(th, locx(th), ONE)
    r = lambda th: kappa / cos_I(beta(th) + pi15 - abstheta)
    f = lambda th: locx(th).hi >= r(th).lo
    if mut == "pos-only-min": return f(min_I(itheta_))
    if mut == "pos-only-max": return f(max_I(itheta_))
    return f(min_I(itheta_)) or f(max_I(itheta_))

def case_pet_neg(l, itheta_, iabstheta, mut):
    theta_ = min_I(itheta_) if mut == "neg-t1-min" else max_I(itheta_)
    iabstheta = inter_I(iabstheta, I(theta_.hi, iabstheta.hi))
    locx = iloc(l, ONE, theta_)
    beta = ilawbeta(theta_, locx, ONE)
    target = pi15 - beta
    if mut == "neg-far-end":
        abstheta = max_I(iabstheta) if gg(iabstheta, target) else (min_I(iabstheta) if ll(iabstheta, target) else max_I(iabstheta))
    elif gg(iabstheta, target): abstheta = min_I(iabstheta)
    elif ll(iabstheta, target): abstheta = max_I(iabstheta)
    else: abstheta = target
    r = kappa / cos_I(pi15 - (beta + abstheta))
    return locx.hi >= r.lo

def pet0(l, case, mut):
    itheta_, iabstheta, samesign = case
    locx = iloc(ONE, l, min_I(itheta_) if mut == "short-t1-min" else max_I(itheta_))
    if locx.hi >= ONE.lo: return True
    if ll(locx, kappa): return False
    if not samesign: return case_pet_neg(l, itheta_, iabstheta, mut)
    return case_pet_pos(l, itheta_, iabstheta, mut)

def splitat0(itheta):
    if gge(itheta, ZERO): return [(itheta, True)]
    if lle(itheta, ZERO): return [(-itheta, False)]
    return [(I(0.0, itheta.hi), True), (I(0.0, -itheta.lo), False)]

def resize(t1, t2, samesign):
    t = I(t1.lo, t2.hi)
    return (inter_I(t1, t), inter_I(t2, t), samesign)

def reorder(a, b, mut):
    (th1, b1), (th2, b2) = a, b; samesign = (b1 == b2)
    if mut == "no-order": return [(th1, th2, samesign)]
    if ll(th1, th2): return [(th1, th2, samesign)]
    if ll(th2, th1): return [(th2, th1, samesign)]
    if mut == "one-resize": return [resize(th1, th2, samesign)]
    return [resize(th1, th2, samesign), resize(th2, th1, samesign)]

def pet(il, itheta, itheta_, mut=None):
    split = lambda i: [u for t in periodize_pent(i) for u in splitat0(t)]
    cases = [c for x in split(itheta) for y in split(itheta_) for c in reorder(x, y, mut)]
    l = min_I(il) if mut == "l-min" else max_I(il)
    return any(pet0(l, c, mut) for c in cases)
