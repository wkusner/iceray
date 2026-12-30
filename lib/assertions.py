"""assertions.py -- the two start-up assertions of the release, certified with Arb (256 bits).

dimer.ml:       area(1.79, 1.79, 2 kappa) > a_crit
mitm-calcs.ml:  area(1.72, 1.8, 1.8) > a_crit + eps_N + eps_M     (calc_pent2_postcluster_case0)
"""
from flint import arb, ctx

def _check(rows):
    old = ctx.prec; ctx.prec = 256
    try:
        k, s = (arb.pi() / 5).cos(), (arb.pi() / 5).sin(); aK = 3 * s * k * (1 + k) / 2
        eN, eM = aK - arb(1237) / 1000, arb(8) / 1000
        area = lambda a, b, c: ((a + b + c) * (-a + b + c) * (a - b + c) * (a + b - c)).sqrt() / 4
        q = lambda n, d: arb(n) / d
        ok = True
        for name, sides, bound, want in rows:
            x = area(*[2 * k if t == "2k" else q(*t) for t in sides]); y = {"aK": aK, "aK+eN+eM": aK + eN + eM}[bound]
            r = bool(x > y); ok = ok and r == want
            print("   %-62s %s > %s: %s%s" % (name, x.str(9, radius=False), y.str(9, radius=False), r, "" if want else "  (must be False)"), flush=True)
        return ok
    finally: ctx.prec = old
def dimer():
    return _check([("area(1.79, 1.79, 2 kappa) > a_crit", [(179, 100), (179, 100), "2k"], "aK", True),
                   ("control: area(1.72, 1.72, 2 kappa) > a_crit", [(172, 100), (172, 100), "2k"], "aK", False)])
def pent2_case0():
    return _check([("area(1.72, 1.8, 1.8) > a_crit + eps_N + eps_M", [(172, 100), (18, 10), (18, 10)], "aK+eN+eM", True)])
