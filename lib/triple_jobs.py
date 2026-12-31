"""triple_jobs.py -- the nine triple-contact jobs pinwheel|lj|tj|pint + 17215|1237 and onedeltajmin.

Claims (pent.ml), each on the chart's box, with the release's bisection rule (widest coordinate, last at a tie;
failure below 1e-8); an undefined value accepts nothing:
   *17215        out of domain, or a side certainly longer than 1.7215, or interval area > a_crit
   *1237         out of domain, or areamin_acute > 1.237
   onedeltajmin  out of domain (beta > alpha, or alpha + beta > pi/5), or areamin_acute > 1.5,
                 on [0, pi/5]^2 x [0, 2 (sigma - sigma/(2 kappa))]
The two pinwheel jobs are run twice: with the out-of-domain test of an earlier release (beta > alpha, or
alpha + 2 beta < pi/5, or alpha + beta > pi/5: half of the angle triangle) and with the test alpha + beta > pi/5 only
(the whole triangle), which is the test of code v006 (pent.ml: outdomfn_pinwheel).
Charts: the transcriptions of triple_charts.py; ellxmono, area_I, areamin_acute those of chart_intervals.py;
arithmetic of fastiv.py.  A finished run is an independent derivation of the job's claim; it is not a run of the
release.  Controls (must not finish): one false claim for each kind of job.
"""
import fastiv
import chart_intervals as CI
from pet import I, gg, pi15, pi25
import triple_charts as CH

two, sigma, s2, q = CI.two, CI.sigma, CH.s2, CH.q
AK = I.of(3 * CI.SIG * CI.KAP * (1 + CI.KAP) / 2)
edges = {k: (lambda f: (lambda a, b, x: f(a, b, x)[0]))(CH.BASE[k]) for k in CH.BASE}
OUT = {"pinwheel": lambda al, be: gg(be, al) or gg(pi15, al + two * be) or gg(al + be, pi15),
       "pinwheel, whole triangle": lambda al, be: gg(al + be, pi15),
       "lj": lambda al, be: gg(pi15, al + be) or gg(al + be, CH.pi35),
       "tj": lambda al, be: gg(CH.pi35, al + be) or gg(al + be, CH.pi45),
       "pint": lambda al, be: gg(CH.pi35, al + be),
       "delta": lambda al, be: gg(be, al) or gg(al + be, pi15)}
Z = lambda t: I(0.0, t.hi); M = lambda a, b: I(a.lo, b.hi)
FF = sigma / (two * CI.kappa)
DOM = {"pinwheel": [Z(pi15), Z(pi15), Z(s2)], "lj": [Z(pi25), Z(pi25), Z(s2)], "tj": [M(pi15, pi25), M(pi15, pi25), Z(s2)],
       "pint": [M(pi15, pi25), M(pi15, pi25), Z(CH.PINT_C)], "delta": [Z(pi15), Z(pi15), Z(two * (sigma - FF))]}

def one172(out, edge, side=q(17215, 10000), amin=AK):    # pent.ml: one172
    def one(al, be, x):
        if out(al, be): return True
        l = edge(al, be, x)
        return max(t.lo for t in l) > side.hi or (amin is not None and gg(CI.area_I(*l), amin))
    return one
def one1237(out, edge, amin=q(1237, 1000)):              # pent.ml: one1237, onedeltajamin
    def one(al, be, x):
        if out(al, be): return True
        return gg(CI.areamin_acute(*edge(al, be, x)), amin)
    return one
def replay(one, domain, eps=1.0e-8, budget=2000000):
    stack = [list(domain)]; n = 0
    while stack:
        box = stack.pop(); n += 1
        try: ok = one(*box)
        except CI.Unstable: ok = False
        if ok: continue
        w = [t.hi - t.lo for t in box]; i = max(range(3), key=lambda j: (w[j], j))
        if w[i] <= eps: return n, "width"
        if n > budget: return n, "budget"
        mid = (box[i].lo + box[i].hi) / 2.0
        b1 = list(box); b1[i] = I(box[i].lo, mid); b2 = list(box); b2[i] = I(mid, box[i].hi); stack.append(b2); stack.append(b1)
    return n, "finished"

JOBS = {}
for _suffix, _mk in (("17215", one172), ("1237", one1237)):
    for _name in ("pinwheel", "pinwheel, whole triangle", "lj", "tj", "pint"):
        _base = _name.split(",")[0]
        JOBS[_base + _suffix + (" (whole angle triangle)" if "," in _name else "")] = (_mk(OUT[_name], edges[_base]), DOM[_base], True)
JOBS["onedeltajmin"] = (one1237(OUT["delta"], edges["deltaj"], q(15, 10)), DOM["delta"], True)
JOBS.update({
    "control: pinwheel17215 with side 1.80 for 1.7215": (one172(OUT["pinwheel"], edges["pinwheel"], side=q(18, 10)), DOM["pinwheel"], False),
    "control: lj17215 with side 2.10 and area 1.40": (one172(OUT["lj"], edges["lj"], side=q(21, 10), amin=q(14, 10)), DOM["lj"], False),
    "control: lj1237 with 1.30 for 1.237": (one1237(OUT["lj"], edges["lj"], q(13, 10)), DOM["lj"], False),
    "control: tj1237 with 1.40 for 1.237": (one1237(OUT["tj"], edges["tj"], q(14, 10)), DOM["tj"], False),
    "control: pint1237 with 1.40 for 1.237": (one1237(OUT["pint"], edges["pint"], q(14, 10)), DOM["pint"], False),
    "control: onedeltajmin with 1.80 for 1.5": (one1237(OUT["delta"], edges["deltaj"], q(18, 10)), DOM["delta"], False)})

def run(names):
    """replays the named jobs; True when every job finished and every control stopped at a box below 1e-8"""
    ok = True
    for name in names:
        one, dom, expect = JOBS[name]
        n, state = replay(one, dom, budget=2000000 if expect else 300000)
        good = (state == "finished") if expect else (state == "width"); ok = ok and good
        print(("   %-50s nodes %8d  %-8s %s%s" % (name, n, state, "" if expect else "(must stop at width)", "" if good else "  <-- NOT AS REQUIRED")).rstrip(), flush=True)
    return ok
