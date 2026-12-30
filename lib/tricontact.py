"""tricontact.py -- three pentagons in triple contact, built from the definition of each chart.

Nothing here uses a formula of the release.  Backend-generic (floats, Arb balls, or the exact class symtrig.S):
a backend M supplies pi, kappa, sigma, cos, sin.

Pair chart (paper A.1).  Pointer p with vertex j at v = c_p + (cos, sin)(o_p + 2 pi j/5); n the unit vector at
angle phi = o_p + 2 pi j/5 + alpha - pi/5; J the quarter turn; receptor centre c_r = v + kappa n + (x - sigma) Jn;
the receptor's edge k has outward normal -n, so o_r = phi + pi - pi/5 - 2 pi k/5.   (x, alpha) is the standard
reading.  Reading relative to side s: s = +1 is (x, alpha); s = -1 is (2 sigma - x, 2pi/5 - alpha).

A triple contact is three contacts (pointer, receptor, side, vertex j, edge k) on pentagons 0, 1, 2 taken
counter-clockwise.  The hole lies to the left of an arrow p -> r when (p, r, third) is counter-clockwise, so the
hole side of a contact is s = +1 for arrows 0->1, 1->2, 2->0 and s = -1 for the others.  (Here this rule is only
the convention of the tables.)

Types (incidences):
  acyclic, source s = 0, middle m = 1, sink k = 2:  arrows sm, mk (s = +1) and sk (s = -1);
  cyclic: arrows c0 = 0->1, c1 = 1->2, c2 = 2->0 (s = +1).
build(M, type, angles, given, x): the configuration whose contacts have the hole-side angles `angles`
(a dict contact -> angle) and whose contact `given` has hole-side offset x.  The orientations follow from the
angles; the pair of the given contact from the pair chart; the third pentagon from two linear conditions
(a vertex on an edge line, twice).  Returns the pentagons, the three hole-side offsets and, per contact, the
defect of the orientation relation (which must be a multiple of 2 pi).
"""
ACY = {"sm": (0, 1, +1), "mk": (1, 2, +1), "sk": (0, 2, -1)}
CYC = {"c0": (0, 1, +1), "c1": (1, 2, +1), "c2": (2, 0, +1)}
# type -> (arrows, vertex and edge index of each contact, mirror); mirror = -1: all sides reversed (Delta chart)
TYPES = {
    "lj":       (ACY, {"sm": (0, 0), "mk": (0, 0), "sk": (1, 4)}, +1),
    "tj":       (ACY, {"sm": (0, 0), "mk": (4, 1), "sk": (1, 0)}, +1),
    "delta":    (ACY, {"sm": (4, 0), "mk": (0, 0), "sk": (0, 0)}, -1),
    "pinwheel": (CYC, {"c0": (0, 0), "c1": (0, 0), "c2": (0, 0)}, +1),
    "pint":     (CYC, {"c0": (0, 0), "c1": (4, 0), "c2": (4, 0)}, +1),
}

def contacts(M, typ, angles):
    arrows, idx, mir = TYPES[typ]
    return {c: (arrows[c][0], arrows[c][1], arrows[c][2] * mir, angles[c], idx[c][0], idx[c][1]) for c in arrows}

def build(M, typ, angles, given, x):
    pi = M.pi; spec = contacts(M, typ, angles)
    std = lambda s, th: th if s > 0 else 2 * pi / 5 - th
    p0, r0, s0, th0, j0, k0 = spec[given]
    o = {p0: 0 * pi}; phi = {}
    for _ in range(2):
        for c, (p, r, s, th, j, k) in spec.items():
            if c in phi: continue
            if p in o:
                phi[c] = o[p] + 2 * pi * j / 5 + std(s, th) - pi / 5
                if r not in o: o[r] = phi[c] + pi - pi / 5 - 2 * pi * k / 5
            elif r in o:
                phi[c] = o[r] + 2 * pi * k / 5 + pi / 5 - pi
                o[p] = phi[c] - (std(s, th) - pi / 5) - 2 * pi * j / 5
    defect = {c: (o[p] + 2 * pi * j / 5 + std(s, th) - pi / 5) - (o[r] + 2 * pi * k / 5 + pi / 5 - pi)
              for c, (p, r, s, th, j, k) in spec.items()}
    n = {c: (M.cos(phi[c]), M.sin(phi[c])) for c in spec}
    u = {c: (M.cos(o[spec[c][0]] + 2 * pi * spec[c][4] / 5), M.sin(o[spec[c][0]] + 2 * pi * spec[c][4] / 5)) for c in spec}
    zero = 0 * M.kappa
    cen = {p0: (zero, zero)}
    xs = x if s0 > 0 else 2 * M.sigma - x
    n0, u0 = n[given], u[given]
    cen[r0] = (u0[0] + M.kappa * n0[0] - (xs - M.sigma) * n0[1], u0[1] + M.kappa * n0[1] + (xs - M.sigma) * n0[0])
    t = 3 - p0 - r0; rows = []
    for c, (p, r, s, th, j, k) in spec.items():
        if c == given: continue
        nc, uc = n[c], u[c]
        if t == p: rhs = cen[r][0] * nc[0] + cen[r][1] * nc[1] - M.kappa - (uc[0] * nc[0] + uc[1] * nc[1])
        else: rhs = (cen[p][0] + uc[0]) * nc[0] + (cen[p][1] + uc[1]) * nc[1] + M.kappa
        rows.append((nc, rhs))
    (na, ra), (nb, rb) = rows
    det = na[0] * nb[1] - na[1] * nb[0]
    cen[t] = ((ra * nb[1] - rb * na[1]) / det, (na[0] * rb - nb[0] * ra) / det)
    off = {}; frame = {}
    for c, (p, r, s, th, j, k) in spec.items():
        nc, uc = n[c], u[c]
        v = (cen[p][0] + uc[0], cen[p][1] + uc[1])
        xstd = M.sigma - (cen[r][0] - v[0]) * nc[1] + (cen[r][1] - v[1]) * nc[0]
        off[c] = xstd if s > 0 else 2 * M.sigma - xstd
        q = 3 - p - r; d = (cen[q][0] - v[0], cen[q][1] - v[1])
        frame[c] = (s, -d[0] * nc[1] + d[1] * nc[0], d[0] * nc[0] + d[1] * nc[1])   # side, xi, eta of the third centre
    return [(cen[i][0], cen[i][1], o[i]) for i in range(3)], off, defect, frame

def chart_angles(pi, name, a, b):
    """hole-side angle of each contact as a function of the chart's two angle coordinates (the chart's definition)."""
    p25 = 2 * pi / 5
    if name == "lj": return {"sm": a, "mk": b, "sk": 3 * pi / 5 - a - b}
    if name == "tj": return {"sk": a, "mk": b, "sm": pi - a - b}
    if name == "pinwheel": return {"c0": a, "c2": b, "c1": pi / 5 - a - b}
    if name == "pint": return {"c0": a, "c1": b, "c2": pi - a - b}
    if name == "deltaj": return {"sk": p25 - a, "mk": p25 - b, "sm": p25 - (pi / 5 - a - b)}
    typ, order, given = CHARTS[name][0], CHARTS[name][1], CHARTS[name][2]
    S = {"lj": 3 * pi / 5, "tj": pi, "pinwheel": pi / 5, "pint": pi}[typ]
    t0 = p25 - a if name in ("sh_lj1", "sh_tj3") else a
    return {order[0]: t0, order[1]: b, order[2]: S - t0 - b}

# chart -> (type, contacts in the order of the release's list, contact whose offset is the chart's length coordinate)
CHARTS = {
    "lj": ("lj", ["sm", "mk", "sk"], "sm"), "tj": ("tj", ["sk", "mk", "sm"], "sm"),
    "pinwheel": ("pinwheel", ["c0", "c2", "c1"], "c1"), "pint": ("pint", ["c0", "c1", "c2"], "c0"),
    "deltaj": ("delta", ["sk", "mk", "sm"], "sk"),
    "sh_lj1": ("lj", ["sk", "mk", "sm"], "mk"), "sh_lj2": ("lj", ["mk", "sm", "sk"], "sm"), "sh_lj3": ("lj", ["mk", "sk", "sm"], "sk"),
    "sh_tj1": ("tj", ["sk", "mk", "sm"], "mk"), "sh_tj2": ("tj", ["mk", "sm", "sk"], "sm"), "sh_tj3": ("tj", ["mk", "sk", "sm"], "sk"),
    "sh_pinwheel": ("pinwheel", ["c1", "c0", "c2"], "c0"), "sh_pint": ("pint", ["c1", "c0", "c2"], "c0"),
}

def G(M, name, a, b, x):
    """the chart's configuration: pentagons, [(offset, angle)] in the order of the release's list, defects, frames."""
    typ, order, given = CHARTS[name]
    ang = chart_angles(M.pi, name, a, b)
    P, off, defect, frame = build(M, typ, ang, given, x)
    return P, [(off[c], ang[c]) for c in order], [defect[c] for c in order], [frame[c] for c in order]
