"""two_contact.py -- the two-contact jobs: stage 2 (one_iso2C, one_iso2C' of dimer_group1) and squeeze.

fillout2C, mk2C (banana.ml) and getint (pent.ml) are transcribed; iarc, iloc,
areamin_acute, ellxmono, thetamono, theta'mono are those of chart_intervals.py, pet and periodize_pent those of
pet.py; arithmetic of fastiv.py (an undefined value raises Unstable and accepts nothing).
Jobs (dimer.ml), bisection as in pent.ml (widest coordinate, last at a tie; failure below 1e-8):
   one_iso2C   d_AC range [1.72, 1.79]; four boxes (slider / midpointer, two flag pairs).  Accepted: no triangle,
               or areamin > a_crit, or d_AB and d_AC disjoint, or every representative of theta_ABC is > 0.
   one_iso2C'  d_AC range [2 kappa, 1.79]; four boxes.  Accepted: no triangle, or areamin > a_crit, or d_BC and
               d_AB disjoint, or d_AC > d_AB.
   squeeze     d_AC range [2 kappa, 2.32]; box [0, 2 sigma] x [0, 4pi/5] x [0, 2 sigma] x [0, 4pi/5], flags (true,
               true).  Accepted: no triangle, or areamin > a_crit + eps_N, or sigma_A < h/d_AC, or sigma_C < h/d_AC,
               or (1/sigma_A + 1/sigma_C) h > d_AC, with h = d_AB sin(arc A) and the slopes of one_sigma.
               The job's preliminary inequality kappa sqrt(2.32^2 - 4 kappa^2) > a_crit + eps_N is checked too.
Controls of the replay (must not finish): four false claims.
"""
import math
from flint import arb
import fastiv
import chart_intervals as CI
import pet as B
from pet import I, m, gg, ll, min_I, max_I, sin_I, pi15, pi25, kappa, ONE, ZERO

two, sigma = CI.two, CI.sigma; s2 = two * sigma; merge, meet = CI.merge, CI.meet
PI = arb.pi(); pi2 = I.of(PI / 2); pi310 = CI.pi310; pi45 = CI.pi45
q = lambda a, b: I.of(arb(a) / b)
AK = I.of(3 * CI.SIG * CI.KAP * (1 + CI.KAP) / 2); EPSN = AK - q(1237, 1000)
MUT = None

def getint(x):                                           # pent.ml: getint
    k = m(float(math.floor(x.lo)))
    if not meet(k, x): k = m(k.lo + 1.0)
    if meet(m(k.lo + 1.0), x): raise CI.Unstable()
    return k if meet(k, x) else None
def fillout2C(dACr, AB, BC):                             # banana.ml: fillout2C
    dAB, thABC, thBAC = AB; dBC, thCBA, thBCA = BC
    arcBr = CI.iarc(dAB, dBC, dACr)
    prearc = pi25 - (thBAC + thBCA) if MUT != "prearc" else pi25 + (thBAC + thBCA)
    k = getint((arcBr - prearc) / pi25)
    if k is None: return None
    if MUT == "k": k = m(k.lo + 1.0)
    arcB = prearc + k * pi25
    dAC = CI.iloc(dAB, dBC, arcB)
    if ll(dAC, two * kappa): return None
    # d_AC >= 2 kappa for disjoint pentagons: raise the lower endpoint to the LOWER endpoint of the enclosure of
    # 2 kappa.  banana.ml of code v006 (fillout2C) raises it to the upper one, by max2_I, which loses d_AC = 2 kappa.
    dAC = I(max((two * kappa).hi if MUT == "kappa-upper" else (two * kappa).lo, dAC.lo), dAC.hi)
    arcC = CI.iarc(dAC, dBC, dAB); arcA = CI.iarc(dAC, dAB, dBC)
    if MUT == "arcs": arcA, arcC = arcC, arcA
    a = CI.areamin_acute(dAC, dAB, dBC)
    thACB = pi25 - (arcA + thABC); thCAB = pi25 - (arcC + thCBA)
    if gg(arcA, pi2) or gg(arcB, pi2) or gg(arcC, pi2) or not B.pet(dAC, thACB, thCAB): return None
    return a, (dAB, thABC, thBAC, arcC), (dBC, thCBA, thBCA, arcA), (dAC, thACB, thCAB, arcB)
def ellthetax_sgn(x, al, sgn):                           # pent.ml: ellthetax, ellthetax_sgn
    el, th, thp = CI.ellxmono(x, al), CI.thetamono(x, al), CI.thetapmono(x, al)
    return (el, th, thp) if sgn else (el, thp, th)
def mk2C(dACr, xs, flags):                               # banana.ml: mk2C
    xa, al, xb, be = xs
    return fillout2C(dACr, ellthetax_sgn(xa, al, flags[0]), ellthetax_sgn(xb, be, flags[1]))

def one_iso2C(xs, flags):                                # dimer.ml
    r = mk2C(merge(q(172, 100), q(179, 100)), xs, flags)
    if r is None: return True
    a, (dAB, thABC, _, _), _, (dAC, _, _, _) = r
    if (MUT != "iso-area" and gg(a, AK)) or gg(dAB, dAC) or gg(dAC, dAB): return True
    return MUT != "no-theta" and all(gg(t, ZERO) for t in B.periodize_pent(thABC))
def one_iso2Cp(xs, flags):
    r = mk2C(merge(two * kappa, q(179, 100)), xs, flags)
    if r is None: return True
    a, (dAB, _, _, _), (dBC, _, _, _), (dAC, _, _, _) = r
    return (MUT != "iso-area" and gg(a, AK)) or gg(dBC, dAB) or gg(dAB, dBC) or (MUT != "no-long" and gg(dAC, dAB))
def safetan(x):
    if x.hi < 1.57 and x.lo > -1.57: return fastiv.tan_I(x)
    raise CI.Unstable()
def one_sigma(arcA, thBAC, thABC, al):                   # dimer.ml: one_sigma (mergefn at 2pi/5)
    f0 = lambda t: safetan(-arcA + thBAC + pi310 + (pi25 - t)); f1 = lambda t: safetan(-arcA - thABC + pi310 + t)
    if ll(al, pi25): return f0(al)
    if gg(al, pi25): return f1(al)
    return merge(f0(merge(min_I(al), pi25)), f1(merge(max_I(al), pi25)))
def squeezable(xs, flags=None):                          # dimer.ml: squeezable, with squeeze_calc's arguments
    xa, al, xb, be = xs
    r = mk2C(merge(two * kappa, q(232, 100)), xs, (True, True))
    if r is None: return True
    a, (dAB, thABC, thBAC, arcC), (dBC, thCBA, thBCA, arcA), (dAC, _, _, _) = r
    if MUT != "no-area" and gg(a, AK + EPSN): return True
    h = dAB * sin_I(arcA); sA = one_sigma(arcA, thBAC, thABC, al); sC = one_sigma(arcC, thBCA, thCBA, be)
    if MUT == "third": return gg((ONE / sA + ONE / sC) * h, two * dAC)
    return ll(sA, h / dAC) or ll(sC, h / dAC) or gg((ONE / sA + ONE / sC) * h, dAC)

def replay(one, box, flags, eps=1.0e-8, budget=3000000):
    stack = [list(box)]; n = 0
    while stack:
        b = stack.pop(); n += 1
        try: ok = one(b, flags)
        except CI.Unstable: ok = False
        if ok: continue
        w = [t.hi - t.lo for t in b]; i = max(range(4), key=lambda j: (w[j], j))
        if w[i] <= eps: return n, "width"
        if n > budget: return n, "budget"
        mid = (b[i].lo + b[i].hi) / 2.0
        b1 = list(b); b1[i] = I(b[i].lo, mid); b2 = list(b); b2[i] = I(mid, b[i].hi); stack.append(b2); stack.append(b1)
    return n, "finished"
Z = lambda t: I(0.0, t.hi)
ISO = [("slider", [Z(s2), ZERO, Z(s2), Z(pi25)]), ("midpointer", [sigma, Z(pi25), Z(s2), Z(pi25)])]
ISOP = [("slider", [Z(s2), Z(pi25), Z(s2), ZERO]), ("midpointer", [Z(s2), Z(pi25), sigma, Z(pi15)])]
JOBS = [("one_iso2C  %-10s flags %s" % (nm, fl), one_iso2C, bx, fl) for nm, bx in ISO for fl in ((False, True), (False, False))] + \
       [("one_iso2C' %-10s flags %s" % (nm, fl), one_iso2Cp, bx, fl) for nm, bx in ISOP for fl in ((False, True), (True, True))] + \
       [("squeeze", squeezable, [Z(s2), Z(pi45), Z(s2), Z(pi45)], None)]

def _run(idx, controls):
    global MUT
    ok = True
    for i in idx:
        name, one, box, fl = JOBS[i]
        n, state = replay(one, box, fl); ok = ok and state == "finished"
        print("   %-44s nodes %8d  %s" % (name, n, state), flush=True)
    for label, mut, i in controls:
        name, one, box, fl = JOBS[i]
        MUT = mut
        try: n, state = replay(one, box, fl, budget=300000)
        finally: MUT = None
        ok = ok and state == "width"
        print("   control: %-64s nodes %8d  %s (must stop at width)" % (label, n, state), flush=True)
    return ok
def run_stage2():
    """one_iso2C and one_iso2C' (the two-contact jobs of dimer_group1): eight boxes and two controls"""
    ok = _run(range(8), [("one_iso2C midpointer (False, True) without theta_ABC > 0", "no-theta", 2),
                         ("one_iso2C' midpointer (False, True) without the area alternative", "iso-area", 6)])
    return shared_edge() and ok
def shared_edge():
    """A and C share an edge and B touches its endpoint (x = 0, alpha = pi/10 twice): d_AC = 2 kappa exactly, and
    the reconstruction must enclose it; with the upper endpoint of 2 kappa as the floor (control) it must not."""
    def encloses(mut):
        global MUT
        MUT = mut
        try: r = mk2C(merge(two * kappa, q(179, 100)), [ZERO, pi15 / two] * 2, (True, True))
        finally: MUT = None
        return r is not None and bool(arb(r[3][0].lo) <= 2 * CI.KAP) and bool(2 * CI.KAP <= arb(r[3][0].hi))
    good, bad = encloses(None), encloses("kappa-upper")
    print("   shared edge, d_AC = 2 kappa enclosed: %s" % good, flush=True)
    print("   control: shared edge with the upper endpoint of 2 kappa as the floor       enclosed: %s (must be False)" % bad, flush=True)
    return good and not bad
def run_squeeze():
    """squeeze: its preliminary inequality, the job, and two controls"""
    top = q(232, 100); pre = gg(kappa * B.sqrt_I(top * top - (two * kappa) * (two * kappa)), AK + EPSN)
    print("   squeeze, preliminary inequality kappa sqrt(2.32^2 - 4 kappa^2) > a_crit + eps_N: %s" % pre, flush=True)
    return _run([8], [("squeeze without the area alternative", "no-area", 8), ("squeeze with 2 d_AC in the third test", "third", 8)]) and pre
