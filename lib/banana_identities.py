"""banana_identities.py -- exact identities behind the enclosure theta_banana (ocaml/banana.ml).

Setting (paper, section "Two pentagons in contact, alternative coordinates"; release: theta_hpos, curves I to V).
Pointer P with centre at the origin and its pointing vertex at p = (1, 0); receptor R touched on an edge.  Chart of
the contacts on the side h >= 0:   c(h, phi) = p + Rot(phi) (kappa, h),   0 <= h <= sigma,  -pi/5 <= phi <= pi/5,
the centre of R (kappa = cos(pi/5) the inradius, h the offset of the vertex from the midpoint of the edge,
alpha = phi + pi/5 the angle between the edges).  X, Y = c;  l = |c|,  t = arg c (the pointer's inclination),
Theta = alpha - t (what theta_hpos returns).  Everything below is an identity between polynomials in
C = cos phi, S = sin phi, h, K = kappa, G = sigma modulo C^2 + S^2 = 1 and K^2 + G^2 = 1, decided by exact division
(SymPy `reduced` over the rationals; the two relations are in disjoint variables, so they are a Groebner basis and
remainder 0 is equivalent to membership).  d/dphi acts by C -> -S, S -> C.
   E1   Jacobian of c in (h, phi) is h;      E1'  the same for (l, t): l^3 (l_h t_phi - l_phi t_h) = h l^2
   E2   l^2 t_h = kappa + cos phi;  l l_h = h - sin phi;  l^2 (1 - t_phi) = X;  |c - p|^2 = kappa^2 + h^2
   E3   the four sides of the chart and the line phi = 0 are the release's curves:
          h = sigma: l^2 = 2 X (II: l = 2 cos t);   h = 0: |c - p| = kappa (IV);   phi = -pi/5: kappa X - sigma Y = 2 kappa
          (I: l cos(t + pi/5) = 2 kappa);   phi = +pi/5: kappa X + sigma Y = 2 kappa (III);   phi = 0: X = 1 + kappa (V)
   E4   theta_hpos: with q = (cos 2pi/5, sin 2pi/5) the next vertex of P,  r^2 + 4 sigma^2 - |c - q|^2
          = 4 sigma (kappa cos(7pi/10 - phi) + h sin(7pi/10 - phi))   [then by hand: its arccos is 7pi/10 - phi - atan(h/kappa)]
   E5   special points: the four corners of the chart and the two ends of the line phi = 0, in the (t, l) of the release
   E6   the two flush lines as tangent lines of the circle r = kappa, and the factorisation that gives their sign
   E7   the sign of phi
Nothing here is floating point.  Controls: every identity with one term altered must fail.
"""
import sympy as sp

C, S, h, K, G = sp.symbols("C S h K G")
REL = [C**2 + S**2 - 1, K**2 + G**2 - 1]
def zero(e):
    return sp.reduced(sp.expand(e), REL, C, S, K, G, h, domain="QQ")[1] == 0
def dphi(e): return sp.expand(sp.diff(e, C) * (-S) + sp.diff(e, S) * C)
dh = lambda e: sp.diff(e, h)
X = 1 + K * C - h * S; Y = K * S + h * C; L2 = X**2 + Y**2
at = lambda e, **kw: e.subs({C: kw.get("C", C), S: kw.get("S", S), h: kw.get("h", h)}, simultaneous=True)
q = (2 * K**2 - 1, 2 * G * K)                                   # (cos 2pi/5, sin 2pi/5)
r2 = (X - 1)**2 + Y**2; ly2 = (X - q[0])**2 + (Y - q[1])**2
ks2 = 4 * K**2 + G**2; k1s2 = (1 + K)**2 + G**2

# name, expression that must vanish, the same with one term altered (must not vanish)
CHECKS = [
 ("E1  det d(X,Y)/d(h,phi) = h", dh(X) * dphi(Y) - dphi(X) * dh(Y) - h, dh(X) * dphi(Y) - dphi(X) * dh(Y) - 2 * h),
 ("E1' l^3 (l_h t_phi - l_phi t_h) = h l^2", (X * dh(X) + Y * dh(Y)) * (X * dphi(Y) - Y * dphi(X)) - (X * dphi(X) + Y * dphi(Y)) * (X * dh(Y) - Y * dh(X)) - h * L2,
  (X * dh(X) + Y * dh(Y)) * (X * dphi(Y) - Y * dphi(X)) - (X * dphi(X) + Y * dphi(Y)) * (X * dh(Y) - Y * dh(X)) + h * L2),
 ("E2a l^2 t_h = kappa + cos phi", X * dh(Y) - Y * dh(X) - (K + C), X * dh(Y) - Y * dh(X) - (K - C)),
 ("E2b l l_h = h - sin phi", X * dh(X) + Y * dh(Y) - (h - S), X * dh(X) + Y * dh(Y) - (h + S)),
 ("E2c l^2 (1 - t_phi) = X", L2 - (X * dphi(Y) - Y * dphi(X)) - X, L2 - (X * dphi(Y) - Y * dphi(X)) - Y),
 ("E2d |c - p|^2 = kappa^2 + h^2", r2 - K**2 - h**2, r2 - K**2 - 2 * h**2),
 ("E3  h = sigma: l^2 = 2 X (curve II)", at(L2 - 2 * X, h=G), at(L2 - 2 * X, h=G / 2)),
 ("E3  h = 0: |c - p|^2 = kappa^2 (curve IV)", at(r2 - K**2, h=0), at(r2 - K**2, h=G)),
 ("E3  phi = -pi/5: kappa X - sigma Y = 2 kappa (curve I)", at(K * X - G * Y - 2 * K, C=K, S=-G), at(K * X - G * Y - 2 * K, C=K, S=G)),
 ("E3  phi = +pi/5: kappa X + sigma Y = 2 kappa (curve III)", at(K * X + G * Y - 2 * K, C=K, S=G), at(K * X + G * Y - 2 * K, C=K, S=-G)),
 ("E3  phi = 0: X = 1 + kappa (curve V)", at(X - 1 - K, C=1, S=0), at(X - 1 - K, C=K, S=G)),
 ("E4  r^2 + 4 sigma^2 - |c - q|^2 = 4 sigma (kappa cos(7pi/10 - phi) + h sin(7pi/10 - phi))",
  r2 + 4 * G**2 - ly2 - 4 * G * (K * (-G * C + K * S) + h * (K * C + G * S)), r2 + 4 * G**2 - ly2 - 4 * G * (K * (-G * C + K * S) - h * (K * C + G * S))),
 ("E4  q - p = 2 sigma (cos 7pi/10, sin 7pi/10)", (q[0] - 1 + 2 * G * G)**2 + (q[1] - 2 * G * K)**2, (q[0] - 1 - 2 * G * G)**2 + (q[1] - 2 * G * K)**2),
 ("E5  (h, phi) = (sigma, -pi/5): c = (2, 0), that is (t, l) = (0, 2)", sum(at(e, h=G, C=K, S=-G)**2 for e in (X - 2, Y)), sum(at(e, h=G, C=K, S=G)**2 for e in (X - 2, Y))),
 ("E5  (0, +pi/5): l^2 = ks^2, l cos t = ks cos(pi/5 - th_ks), l sin t = ks sin(pi/5 - th_ks)   [cos th_ks = 2 kappa/ks, sin th_ks = sigma/ks]",
  sum(at(e, h=0, C=K, S=G)**2 for e in (L2 - ks2, X - (2 * K * K + G * G), Y - (2 * K * G - K * G))), sum(at(e, h=0, C=K, S=G)**2 for e in (L2 - ks2, X - (2 * K * K - G * G), Y - K * G))),
 ("E5  (0, -pi/5): the mirror image, (t, l) = (th_ks - pi/5, ks)", sum(at(e, h=0, C=K, S=-G)**2 for e in (L2 - ks2, X - (2 * K * K + G * G), Y + K * G)), sum(at(e, h=0, C=K, S=-G)**2 for e in (L2 - ks2, X - (2 * K * K + G * G), Y - K * G))),
 ("E5  (sigma, +pi/5): c = 2 kappa (kappa, sigma), that is (t, l) = (pi/5, 2 kappa)", sum(at(e, h=G, C=K, S=G)**2 for e in (X - 2 * K * K, Y - 2 * K * G)), sum(at(e, h=G, C=K, S=G)**2 for e in (X - 2 * K * K, Y - K * G))),
 ("E5  (0, 0): c = (1 + kappa, 0), that is (t, l) = (0, 1 + kappa)", sum(at(e, h=0, C=1, S=0)**2 for e in (X - 1 - K, Y)), sum(at(e, h=0, C=1, S=0)**2 for e in (X - 1, Y))),
 ("E5  (sigma, 0): c = (1 + kappa, sigma): l^2 = k1s^2 = 2 + 2 kappa, tan t = sigma/(1 + kappa)   [= tan(pi/10), half angle]",
  sum(at(e, h=G, C=1, S=0)**2 for e in (X - 1 - K, Y - G, L2 - k1s2, k1s2 - 2 - 2 * K)), sum(at(e, h=G, C=1, S=0)**2 for e in (X - 1 - K, Y - G, L2 - k1s2, k1s2 - 2 - K))),
 ("E6  (c - p).(kappa, -sigma) - kappa = kappa (cos a - 1) - h sin a,  a = phi + pi/5   [= l cos(t + pi/5) - 2 kappa]",
  (X - 1) * K - Y * G - K - (K * (C * K - S * G - 1) - h * (S * K + C * G)), (X - 1) * K - Y * G - K - (K * (C * K - S * G - 1) + h * (S * K + C * G))),
 ("E6  (c - p).(kappa, +sigma) - kappa = kappa (cos b - 1) - h sin b,  b = phi - pi/5   [= l cos(t - pi/5) - 2 kappa]",
  (X - 1) * K + Y * G - K - (K * (C * K + S * G - 1) - h * (S * K - C * G)), (X - 1) * K + Y * G - K - (K * (C * K + S * G - 1) - h * (S * K + C * G))),
 ("E6  kappa (cos a - 1) - h sin a = -2 sin(a/2) (kappa sin(a/2) + h cos(a/2))   [here C, S stand for cos(a/2), sin(a/2)]",
  K * (C * C - S * S - 1) - 2 * h * C * S + 2 * S * (K * S + h * C), K * (C * C - S * S - 1) - 2 * h * C * S + 2 * S * (K * S - h * C)),
 ("E7  kappa^2 Y^2 - h^2 (X - 1)^2 = (kappa^2 - (X - 1)^2) r^2   [sign of phi for Y >= 0, X > 1: that of 1 + kappa - X]",
  K * K * Y * Y - (r2 - K * K) * (X - 1)**2 - (K * K - (X - 1)**2) * r2, K * K * Y * Y - (r2 - K * K) * (X - 1)**2 - (K * K - (X - 1)**2) * L2),
]

def run():
    """the exact identities and their controls"""
    print("banana_identities.py -- exact identities behind theta_banana (SymPy %s, exact division modulo C^2 + S^2 = 1, K^2 + G^2 = 1)" % sp.__version__)
    ok = True
    for name, e, bad in CHECKS:
        a, b = zero(e), zero(bad); ok = ok and a and not b
        print("   %-4s control %-8s %s" % ("PASS" if a else "FAIL", "fails" if not b else "PASSES", name))
    print("   (a sum of squares vanishes modulo the relations only if each term does, at the real points K = cos(pi/5), G = sin(pi/5))")
    return ok
