"""dimer_jobs.py -- dimer_group2, dimer_group3, dimer_group4.

Each job of the three groups is one ordered pair (type of the first triangle, type of the second) of the eight
shared charts, on the box  alpha_B, beta_B in [0, 2pi/5], x_B in [0, 2 sigma], alpha_D in [0, 2pi/5]; the second
triangle is glued by beta_D = 2pi/5 - beta_B, x_D = 2 sigma - x_B.  A box is accepted (dimer.ml: one_dimer_eps) when
   the first chart is out of domain, or the first triangle has areamin_acute > a_crit, or AC is certainly shorter
   than AB or BC, or the second chart is out of domain, or
   areamin(first) + areamin(second) > 2 a_crit - eps, or
   (pseudo) d_AD > d_AC + 0.03 and d_AD > 1.8, or
   (neighbourhood) the box lies within 0.01 of the ice-ray point (alpha_B = alpha_D = 0, beta_B = pi/5, x_B = sigma).
group2: 48 pairs with a type among pint, lj3, tj1, tj2; eps = 0; no pseudo, no neighbourhood.
group3: the 16 pairs of pinw, lj1, lj2, tj3; eps = 0; neighbourhood; pseudo for (pinw|lj2, lj2|tj3).
group4: those four pairs; eps = 0.007; no pseudo, no neighbourhood.
The charts and out-of-domain tests are the transcriptions of triple_charts.py;
bisection as in pent.ml (widest coordinate, the last at a tie; failure below 1e-8).  Undefined values accept
nothing.  A finished run is an independent derivation of the job's claim; it is not a run of the release.
Controls (must not finish):
   K1 group-2 test on (pinw, lj1) and K3 group-4 test on (pinw, lj2) with target 2 a_crit + 0.001, both on a box
      of width 0.02 whose lower corner is the ice-ray point (the lower half is treated first, so the search goes
      straight to the point);
   K2 group-3 test on (pinw, lj2) without the pseudo alternative, on the whole box.
The pairs of the three groups together take hours on two cores.
"""
import sys, time
from multiprocessing import Pool
import fastiv
import chart_intervals as CI
from pet import I, gg, ll, pi15, pi25
import triple_charts as CH

two, sigma, s2 = CI.two, CI.sigma, CH.s2
AK = I.of(3 * CI.SIG * CI.KAP * (1 + CI.KAP) / 2); q = CH.q
E01, D003, D18, ZERO = q(1, 100), q(3, 100), q(18, 10), CI.B.ZERO
near = lambda t, x: ll(x, t + E01) and gg(x, t - E01)
DOM = [I(0.0, pi25.hi), I(0.0, pi25.hi), I(0.0, s2.hi), I(0.0, pi25.hi)]

def one_dimer(i, j, pseudo, eps, nbd):
    _, edgeB, outB = CH.DTYPES[i]; _, edgeD, outD = CH.DTYPES[j]; target = two * AK - eps
    def one(aB, bB, xB, aD):
        if outB(aB, bB, xB): return True
        dBC, dAC, dAB = edgeB(aB, bB, xB)[0]
        aABC = CI.areamin_acute(dBC, dAC, dAB)
        if gg(aABC, AK) or ll(dAC, dAB) or ll(dAC, dBC): return True
        bD = pi25 - bB; xD = s2 - xB
        if outD(aD, bD, xD): return True
        dCD, dAC2, dAD = edgeD(aD, bD, xD)[0]
        aADC = CI.areamin_acute(dCD, dAC2, dAD)
        if gg(aABC + aADC, target): return True
        if pseudo and gg(dAD, dAC2 + D003) and gg(dAD, D18): return True
        return nbd and near(pi15, bB) and near(sigma, xB) and near(ZERO, aB) and near(ZERO, aD)
    return one
def replay(one, domain, eps=1.0e-8, budget=6000000):
    """returns (nodes, 'finished' | 'width' (a box below 1e-8 not accepted) | 'budget', smallest width split)."""
    stack = [list(domain)]; n = 0; wmin = 9.0
    while stack:
        box = stack.pop(); n += 1
        try: ok = one(*box)
        except CI.Unstable: ok = False
        if ok: continue
        w = [t.hi - t.lo for t in box]; k = max(range(4), key=lambda t: (w[t], t))
        if w[k] <= eps: return n, "width", wmin
        if n > budget: return n, "budget", wmin
        wmin = min(wmin, w[k]); mid = (box[k].lo + box[k].hi) / 2.0
        b1 = list(box); b1[k] = I(box[k].lo, mid); b2 = list(box); b2[k] = I(mid, box[k].hi); stack.append(b2); stack.append(b1)
    return n, "finished", wmin

G2 = sorted({(a, b) for a in range(8) for b in range(8) if {a, b} & {0, 4, 5, 6}})
G3 = [(1, 1), (2, 1), (3, 1), (7, 1), (1, 2), (2, 2), (3, 2), (7, 2), (2, 3), (7, 3), (2, 7), (7, 7), (1, 3), (3, 3), (1, 7), (3, 7)]
G4 = [(1, 3), (3, 3), (1, 7), (3, 7)]
KBOX = [I(0.0, 0.02), I(pi15.lo, pi15.lo + 0.02), I(sigma.lo, sigma.lo + 0.02), I(0.0, 0.02)]   # the ice-ray point is its lower corner
def jobs():
    L = [("group2", i, j, False, ZERO, False, DOM, 6000000) for i, j in G2]
    L += [("group3", i, j, (i, j) in G4, ZERO, True, DOM, 6000000) for i, j in G3]
    L += [("group4", i, j, False, q(7, 1000), False, DOM, 6000000) for i, j in G4]
    L += [("K1", 1, 2, False, ZERO, False, KBOX, 400000), ("K2", 1, 3, False, ZERO, True, DOM, 400000),
          ("K3", 1, 3, False, ZERO - q(1, 1000), False, KBOX, 400000)]
    return L
def work(job):
    g, i, j, pseudo, eps, nbd, dom, budget = job; t = time.time()
    n, state, wmin = replay(one_dimer(i, j, pseudo, eps, nbd), dom, budget=budget)
    sys.stderr.write("%s %s %s %d %s %.0fs\n" % (g, CH.DTYPES[i][0], CH.DTYPES[j][0], n, state, time.time() - t)); sys.stderr.flush()
    return g, i, j, pseudo, n, state, wmin

CONTROL = {"group2": "K1", "group3": "K2", "group4": "K3"}
def run(group, workers=2):
    """every pair of one group (group2, group3 or group4) and that group's control"""
    L = [t for t in jobs() if t[0] in (group, CONTROL[group])]
    with Pool(workers) as pool: R = pool.map(work, L, chunksize=1)
    ok = True; tot = 0
    for g, i, j, pseudo, n, state, wmin in R:
        ctl = g.startswith("K"); good = (state == "width") if ctl else (state == "finished"); ok = ok and good
        tot += 0 if ctl else n
        print(("   %-6s (%-4s, %-4s)%s nodes %9d  %-8s smallest width split %.3g  %s" % (g, CH.DTYPES[i][0], CH.DTYPES[j][0], " pseudo" if pseudo else "       ", n, state, wmin,
               ("(control: must stop at width)" if ctl else "") + ("" if good else "  <-- NOT AS REQUIRED"))).rstrip(), flush=True)
    print("   total nodes %s: %d" % (group, tot), flush=True)
    return ok
