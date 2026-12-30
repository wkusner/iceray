"""engine.py -- an independent meet-in-the-middle engine.

Statement proved by a run that ends in "success":
no central triangle of the search's family, with a peripheral two-contact triangle of the search's peripheral
family glued along each key edge, has total area at most the search's target.

Round at width w = 2^-r, r = 1, 2, ... (the run fails when w <= 1e-6):
  P-pass  every peripheral record (box, keys, area bound): its cut is the largest cut stored under its keys; after
          the first round it is dropped if no key has a cut or if area bound > cut.  Otherwise each coordinate is
          split into floor(length / w) + 1 equal parts (points: 1); each part is reconstructed (two_contact.mk2C);
          "empty" drops it; undefined (Unstable) bisects the widest coordinate (failure at width <= 1e-4); area
          bound > cut, or out of domain, drops it; else (part, keys of edge AC at w, area bound) is kept.
          Table: key -> smallest area bound of the kept records carrying it.          [reduction: minimum]
  C-pass  every central record (box, cap): split and reconstructed likewise; dropped if area bound > cap or out
          of domain in every alternative; for each key edge e, m_e = smallest table area over the keys of the
          inverted datum of e (union over alternatives); no key in the table: dropped; s = area bound + sum m_e;
          s > target: dropped.  Else every table key of e gets the cut  target - area bound - sum_{f != e} m_f
          (rounded up), and the part is kept with cap min(cap, target - sum m_e).     [reduction: maximum]
  success when a pass leaves no record.
Keys: exact integers.  A datum (l, t, t') gets the cells floor(l / w) and, for every representative of t
and of t' modulo 2pi/5 in the window [0, 2pi/5] (taken at both ends when within 1e-9 of one), floor(t / 2w); a closed interval gets every cell
from floor(low) to floor(high) (w is a power of two, so the scaling is exact).  Central data are keyed as
(l, -t, -t').  A real number in two closed intervals has its cell in both lists; a value near an end of the window
has representatives at both ends in both lists.
Arithmetic: fastiv.py (outward-rounded floats; Arb for the transcendental functions).  Area bounds, cuts and caps
are floats rounded in the safe direction (bounds down, cuts and caps up).  Nothing but Unstable is caught.
Both reductions are independent of order, so a pass is mapped over chunks of records in worker processes;
records are kept in arrays between rounds; one log line per round in the release's format, with the counts
of parts dropped for each reason; a checkpoint file after every round if a folder is given.
Square root: inside the engine the functions of chart_intervals.py cut a radicand interval at 0 (sqrt_cut below), as the
release's library does.  MUT names an alteration of the engine (None in every run of a search).
"""
import math, pickle, os
import numpy as np
from multiprocessing import get_context
import fastiv
import chart_intervals as CI
import pet as B
from pet import I, m, pi25
import two_contact as F2
import fillout as F5

MUT = None
NA = math.nextafter; INF = math.inf
_sqrt = CI.sqrt_I
def sqrt_cut(x):
    """square root for chart_intervals.py inside the engine: a radicand interval reaching below 0 is cut at 0, as the release's
    library does.  Sound there: every radicand in chart_intervals.py is a squared
    length or 16 area^2, not negative at any genuine configuration.  STRICT_SQRT restores "undefined" (more bisection)."""
    if x.lo < 0.0 and not STRICT_SQRT[0]:
        if x.hi < 0.0: raise CI.Unstable()
        x = I(0.0, x.hi)
    return _sqrt(x)
STRICT_SQRT = [False]; CI.sqrt_I = sqrt_cut
P25 = pi25; SLACK = 1e-9
S2 = F2.s2; PI45 = CI.pi45
PER_BOX = (0.0, S2.hi, 0.0, PI45.hi, 0.0, S2.hi, 0.0, PI45.hi)      # coord2Ce: [0, 2 sigma] x [0, 4pi/5] twice

# ---------------------------------------------------------------- keys
def cellrange(lo, hi, scale):
    a = math.floor(lo * scale); b = math.floor(hi * scale)
    if MUT == "nonstrict-ceil": b = math.ceil(hi * scale) - 1      # control: loses the cell of an end on a boundary
    return range(a, b + 1)
WIN = [m(0.0)]                                            # lower end of the window; the release's window starts at -pi/5
def reps(t):
    """representatives of the interval t modulo 2pi/5 as subintervals (lo, hi) of the window [a, a + 2pi/5]: one for every
    period shift that brings t within SLACK of the window (so a value within SLACK of an end is represented at both ends)."""
    out = []; a = WIN[0]; top = (a + P25).hi
    for k in range(math.floor((t.lo - a.hi) / P25.hi) - 1, math.floor((t.hi - a.lo) / P25.lo) + 2):
        s = t - m(float(k)) * P25
        if s.hi < a.lo - SLACK or s.lo > top + SLACK: continue
        out.append((min(max(s.lo, a.lo), top), max(min(s.hi, top), a.lo)))
    return out
def pack(i, j, k):
    if not (0 <= i < 1 << 22 and -(1 << 19) <= j < 1 << 19 and -(1 << 19) <= k < 1 << 19): raise OverflowError("cell index")
    return (i << 40) | ((j + (1 << 19)) << 20) | (k + (1 << 19))
def cells(datum, r, central=False):
    """keys of the edge datum (l, t, t') at width 2^-r; central: the datum is inverted first."""
    l, t, t_ = datum
    if central and MUT != "no-invert": t, t_ = -t, -t_
    sc = float(1 << r); sa = sc / 2 if not (central and MUT == "angle-w-central") else sc
    js = {j for (lo, hi) in reps(t) for j in cellrange(lo, hi, sa)}
    ks = {k for (lo, hi) in reps(t_) for k in cellrange(lo, hi, sa)}
    return {pack(i, j, k) for i in cellrange(l.lo, l.hi, sc) for j in js for k in ks}

# ---------------------------------------------------------------- boxes
def split(box, r):
    """parts of a box (tuple lo, hi, lo, hi, ...): each coordinate into floor(length * 2^r) + 1 equal pieces sharing ends."""
    sc = float(1 << r); axes = []
    for i in range(0, len(box), 2):
        lo, hi = box[i], box[i + 1]
        if hi == lo: axes.append([(lo, hi)]); continue
        n = math.floor(NA(hi - lo, INF) * sc) + 1
        e = [lo + (hi - lo) * j / n for j in range(n)] + [hi]
        axes.append([(e[j], e[j + 1]) for j in range(n)])
    parts = [()]
    for ax in axes: parts = [p + q for p in parts for q in ax]
    return parts
def bisect(box):
    ws = [box[i + 1] - box[i] for i in range(0, len(box), 2)]; w = max(ws)
    if not w > 1.0e-4: raise RuntimeError("width floor 1e-4 reached on an undefined box %r" % (box,))
    i = 2 * max(j for j, v in enumerate(ws) if v == w); mid = (box[i] + box[i + 1]) / 2
    return box[:i] + (box[i], mid) + box[i + 2:], box[:i] + (mid, box[i + 1]) + box[i + 2:]
def ivs(box): return [I(box[i], box[i + 1]) for i in range(0, len(box), 2)]
def evaluate(body, box, st):
    """[body(part)] over the box, bisecting while the body is undefined.  As in the release, the whole treatment of a
    part (reconstruction, tests, keys) is inside the handler, and only Unstable is handled."""
    try: return [body(box, ivs(box))]
    except CI.Unstable:
        if MUT == "unstable-empty": st["empty"] += 1; return []
        st["bisections"] += 1; a, b = bisect(box)
        return evaluate(body, a, st) + evaluate(body, b, st)

# ---------------------------------------------------------------- the two passes on a chunk (run in workers)
G = {}                                                    # set before a pass: search, r, table, initialized
def p_chunk(chunk):
    S, r, cut_of, init = G["search"], G["r"], G["cut"], G["init"]
    st = dict(empty=0, area=0, out=0, bisections=0, parent=0); res = []
    for (box, keys, area) in chunk:
        cuts = [cut_of[k] for k in keys if k in cut_of]; cut = max(cuts) if cuts else None
        if init and (cut is None or area > cut): st["parent"] += 1; continue
        def body(pb, xs):
            rec = F2.mk2C(S["per_range"], xs, (True, True))
            if rec is None: return "empty"
            a = rec[0].lo
            if init and a > cut: return "area"
            if S["per_out"](rec): return "out"
            return (pb, tuple(sorted(cells(rec[3][:3], r))), a)
        for part in split(box, r):
            for x in evaluate(body, part, st):
                if isinstance(x, str): st[x] += 1
                else: res.append(x)
    return res, st
EDGE = {"AB": 1, "BC": 2, "AC": 3}
def c_chunk(chunk):
    S, r, area_of = G["search"], G["r"], G["area"]
    st = dict(empty=0, area=0, out=0, bisections=0, nokey=0, total=0); res = []; cuts = {}
    thi = S["target"].hi
    for (box, cap) in chunk:
        def body(pb, xs):
            alts = S["fill"](xs)
            if not alts: return "empty"
            a = alts[0][0].lo
            if a > cap: return "area"
            if all(S["out"](alt) for alt in alts): return "out"
            ms = []; present = []
            for e in S["keys"]:
                ks = set()
                for alt in alts: ks |= cells(alt[EDGE[e]][:3], r, central=True)
                pk = [k for k in ks if k in area_of]
                if not pk: return "nokey"
                ms.append(min(area_of[k] for k in pk)); present.append(pk)
            tot = a
            for v in ms: tot = NA(tot + v, -INF)
            if tot > thi: return "total"
            new = []
            for i, pk in enumerate(present):
                low = a
                for j, v in enumerate(ms):
                    if j != i or MUT == "cut-own": low = NA(low + v, -INF)
                new.append((pk, NA(thi - low, INF)))
            sm = 0.0
            for v in ms: sm = NA(sm + v, -INF)
            return (pb, min(cap, NA(thi - sm, INF)), new)
        for part in split(box, r):
            for x in evaluate(body, part, st):
                if isinstance(x, str): st[x] += 1; continue
                res.append(x[:2])
                for (pk, c) in x[2]:
                    for k in pk:
                        if k not in cuts: cuts[k] = c
                        elif (c < cuts[k]) if MUT == "cut-min" else (c > cuts[k]): cuts[k] = c
    return res, cuts, st

def run_pass(fn, items, workers, chunk=400):
    chunks = [items[i:i + chunk] for i in range(0, len(items), chunk)]
    if workers <= 1 or len(chunks) < 2: return [fn(c) for c in chunks]
    with get_context("fork").Pool(workers) as pool: return pool.map(fn, chunks, chunksize=1)
def merge_stats(parts):
    out = {}
    for st in parts:
        for k, v in st.items(): out[k] = out.get(k, 0) + v
    return out

# ---------------------------------------------------------------- the engine
class Engine:
    def __init__(self, search, workers=1, per_boxes=None, cen_boxes=None, log=None, ckpt=None):
        self.S = search; self.workers = workers; self.r = 0; self.init = False; self.log = log or (lambda s: None); self.ckpt = ckpt
        self.per = [(tuple(b), (), search["amin"]) for b in (per_boxes or [PER_BOX])]; self.cut = {}; self.area = {}
        self.cen = [(tuple(b), search["cencut"]) for b in (cen_boxes or [search["box"]])]
        self.pack_per()
    def pack_per(self):                                   # arrays between rounds
        n = len(self.per)
        self.pbox = np.array([p[0] for p in self.per], dtype=np.float64).reshape(n, 8)
        self.parea = np.array([p[2] for p in self.per], dtype=np.float64)
        self.poff = np.cumsum([0] + [len(p[1]) for p in self.per]); self.pkeys = np.array([k for p in self.per for k in p[1]], dtype=np.int64)
        self.per = None
    def per_records(self):
        return [(tuple(self.pbox[i].tolist()), tuple(self.pkeys[self.poff[i]:self.poff[i + 1]].tolist()), float(self.parea[i])) for i in range(len(self.parea))]
    def step(self):
        """one round; returns "success" or "continue"."""
        self.r += 1; r = self.r
        if not 2.0 ** -r > 1.0e-6: raise RuntimeError("width floor 1e-6 reached")
        G.update(search=self.S, r=r, cut=self.cut, init=self.init)
        out = run_pass(p_chunk, self.per_records(), self.workers)
        self.per = [x for (res, st) in out for x in res]; self.pst = merge_stats([st for (res, st) in out])
        self.area = {}
        for (box, keys, a) in self.per:
            for k in keys:
                if k not in self.area or a < self.area[k]: self.area[k] = a
        nper = len(self.per); keysum = sum(len(p[1]) for p in self.per); maxkey = max([len(p[1]) for p in self.per] or [0])
        self.pack_per()
        plog = "   peripheral parts dropped: parent %(parent)d, empty %(empty)d, area %(area)d, out of domain %(out)d; bisections %(bisections)d" % self.pst
        if nper == 0: self.log("round %d, w=2^-%d: no peripheral record left" % (r - 1, r)); self.log(plog); return "success"
        G.update(area=self.area)
        out = run_pass(c_chunk, self.cen, self.workers, chunk=100)
        self.cen = [x for (res, cu, st) in out for x in res]; self.cst = merge_stats([st for (res, cu, st) in out])
        self.cut = {}
        for (res, cu, st) in out:
            for k, c in cu.items():
                if k not in self.cut: self.cut[k] = c
                elif (c < self.cut[k]) if MUT == "cut-min" else (c > self.cut[k]): self.cut[k] = c
        self.init = True
        clog = "   central parts dropped: empty %(empty)d, area %(area)d, out of domain %(out)d, no key %(nokey)d, total %(total)d; bisections %(bisections)d" % self.cst
        if not self.cen:
            self.log("round %d, w=2^-%d: no central record left (peripheral records %d)" % (r - 1, r, nper)); self.log(plog); self.log(clog); return "success"
        self.log("i=%d, w=%3.5f, length(ccs)=%d" % (r - 1, 2.0 ** -r, len(self.cen)))
        self.log(" length(ps)=%d maxkey=%d keysum=%d phash=%d" % (nper, maxkey, keysum, len(self.area)))
        self.log(plog); self.log(clog)
        if self.ckpt:
            with open(os.path.join(self.ckpt, "%s-round%02d.pkl" % (self.S["name"], r - 1)), "wb") as fh:
                pickle.dump(dict(r=r, pbox=self.pbox, parea=self.parea, poff=self.poff, pkeys=self.pkeys, cen=self.cen, cut=self.cut), fh)
        return "continue"
    def state(self):                                      # for the comparison of runs with different numbers of workers
        return (self.r, self.pbox.tobytes(), self.parea.tobytes(), self.pkeys.tobytes(), tuple(self.cen), tuple(sorted(self.cut.items())), tuple(sorted(self.area.items())))
    def run(self, max_rounds=40, budget=None):
        while self.r < max_rounds:
            if self.step() == "success": return "success"
            if budget and len(self.cen) + len(self.parea) > budget: return "budget"
        return "rounds"
