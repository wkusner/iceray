"""symtrig.py -- exact arithmetic for the trigonometric rational functions of the charts.

Used to prove identities, not to approximate them.
An angle is a linear form  ca*a + cb*b + k*(pi/10)  (class Ang) in two free angles a, b.
With w = exp(i pi/10), A = exp(i a), B = exp(i b):
    exp(i angle) = A^ca B^cb w^k,   cos = (e + 1/e)/2,   sin = (e - 1/e)/(2i),   i = w^5.
w is a primitive 20th root of unity: Phi_20(w) = w^8 - w^6 + w^4 - w^2 + 1 = 0.
A quantity is a quotient N/D of polynomials in (w, A, B, X) with rational coefficients (class RF, python-flint
fmpq_mpoly), X being a free length.  Two quantities are equal as functions of (a, b, X), wherever the
denominators do not vanish, if and only if N1 D2 - N2 D1 is divisible by Phi_20(w): Q(w)[A, B, X] is an
integral domain, and its elements are the remainders modulo Phi_20.
Class S is a backend with the interface used by release_charts.py and tricontact.py (pi, sigma, kappa, sin, cos).
"""
from fractions import Fraction as Q
import flint

CTX = flint.fmpq_mpoly_ctx.get(('w', 'A', 'B', 'X'), 'lex')
W, ZA, ZB, XV = CTX.gens()
ONE = W ** 0
PHI = W ** 8 - W ** 6 + W ** 4 - W ** 2 + 1

def red(p):
    return divmod(p, PHI)[1]

class Ang:
    def __init__(self, ca=0, cb=0, k=0):
        self.c = (Q(ca), Q(cb), Q(k))
    def __add__(self, o):
        if isinstance(o, Ang): return Ang(*(u + v for u, v in zip(self.c, o.c)))
        if o == 0: return self
        return NotImplemented
    __radd__ = __add__
    def __neg__(self): return Ang(*(-u for u in self.c))
    def __sub__(self, o): return self + (-o)
    def __rsub__(self, o): return (-self) + o
    def __mul__(self, t): return Ang(*(u * Q(t) for u in self.c))
    __rmul__ = __mul__
    def __truediv__(self, t): return Ang(*(u / Q(t) for u in self.c))
    def ints(self):
        if any(u.denominator != 1 for u in self.c): raise ValueError("angle is not an integer form")
        return tuple(int(u) for u in self.c)
    def is_multiple_of(self, period):
        """True if the form is a constant integer multiple of period * pi/10."""
        return self.c[0] == 0 and self.c[1] == 0 and (self.c[2] / period).denominator == 1
    def __repr__(self): return "Ang(%s a + %s b + %s pi/10)" % self.c

class RF:
    def __init__(self, N, D=None):
        self.N = red(N); self.D = ONE if D is None else red(D)
        if self.D.is_zero(): raise ZeroDivisionError("denominator is zero")
    @staticmethod
    def of(v):
        return v if isinstance(v, RF) else RF(ONE * flint.fmpq(Q(v).numerator, Q(v).denominator))
    def __add__(self, o):
        o = RF.of(o)
        if self.D == o.D: return RF(self.N + o.N, self.D)
        return RF(self.N * o.D + o.N * self.D, self.D * o.D)
    __radd__ = __add__
    def __neg__(self): return RF(-self.N, self.D)
    def __sub__(self, o): return self + (-RF.of(o))
    def __rsub__(self, o): return RF.of(o) + (-self)
    def __mul__(self, o):
        o = RF.of(o); return RF(self.N * o.N, self.D * o.D)
    __rmul__ = __mul__
    def __truediv__(self, o):
        o = RF.of(o)
        if o.N.is_zero(): raise ZeroDivisionError("division by zero")
        return RF(self.N * o.D, self.D * o.N)
    def __rtruediv__(self, o): return RF.of(o) / self
    def is_zero(self): return self.N.is_zero()
    def same(self, o):
        o = RF.of(o); return red(self.N * o.D - o.N * self.D).is_zero()

def expi(t):
    ca, cb, k = t.ints(); k %= 20
    num = W ** k * ZA ** max(ca, 0) * ZB ** max(cb, 0)
    den = ZA ** max(-ca, 0) * ZB ** max(-cb, 0)
    return RF(num, den)

class S:
    """exact backend"""
    pi = Ang(0, 0, 10)
    @staticmethod
    def cos(t):
        e = expi(t); return (e + 1 / e) / 2
    @staticmethod
    def sin(t):
        e = expi(t); return (e - 1 / e) * RF(-(W ** 5)) / 2
S.kappa = S.cos(Ang(0, 0, 2)); S.sigma = S.sin(Ang(0, 0, 2))
a = Ang(1, 0, 0); b = Ang(0, 1, 0); x = RF(XV)
