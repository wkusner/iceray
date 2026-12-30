"""search_run.py -- runs one meet-in-the-middle search on the engine (engine.py), with checked calls and with resuming.

Every call of theta_banana and theta_banana_neg is checked against the pair chart and replaced by the checked,
widened interval (banana_check.py); the counters are printed at the end.
ckpt     the engine writes <search>-roundNN.pkl in that folder after every round (its own format).
resume   start from the last checkpoint in the folder.  A checkpoint holds the round number, the peripheral boxes,
         area bounds and keys, the central boxes with their caps, and the table of cuts; the table of minimal areas
         is rebuilt by the engine in the next round.  Checkpoints are Python pickles: only load files you wrote
         yourself.  A checkpoint is trusted as it is, so the SHA-256 of the file is printed when it is loaded.
After every round the size of the table of minimal areas is printed, and how many of its keys have a cut.
"""
import os, glob, time, pickle, hashlib
import engine as E
import searches as SR
import searches_six                        # adds the two searches with the no-contact chart to SR.SEARCH
import banana_check as C

def last_checkpoint(folder, name):
    fs = sorted(glob.glob(os.path.join(folder, "%s-round[0-9][0-9].pkl" % name)))
    return fs[-1] if fs else None
def load(eng, path):
    with open(path, "rb") as fh: d = pickle.load(fh)
    eng.r = d["r"]; eng.pbox = d["pbox"]; eng.parea = d["parea"]; eng.poff = d["poff"]; eng.pkeys = d["pkeys"]; eng.cen = d["cen"]; eng.cut = d["cut"]
    eng.per = None; eng.init = True
    return d["r"]

def run(name, workers=2, ckpt=None, resume=False, rounds=40):
    """runs the search `name`; True when the engine reports success within `rounds` rounds"""
    S = SR.SEARCH[name]; t0 = time.time()
    C.install(); C.SHARP[0] = True
    print("   search %s, %d worker(s); chart %s, key edges %s, peripheral test %s" % (name, workers, S["chart"], " ".join(S["keys"]), S["per"]), flush=True)
    eng = E.Engine(S, workers, log=lambda s: print(s, flush=True), ckpt=ckpt)
    if ckpt:
        os.makedirs(ckpt, exist_ok=True)
        p = last_checkpoint(ckpt, name) if resume else None
        if p: print("resumed from %s (after round %d), SHA-256 %s" % (os.path.basename(p), load(eng, p) - 1, hashlib.sha256(open(p, "rb").read()).hexdigest()), flush=True)
    res = "rounds"
    while eng.r < rounds:
        end = eng.step()
        if end == "success": res = "success"; break
        both = len(set(eng.cut) & set(eng.area))        # the release logs its table with one more entry for every key that has a cut
        print("   table: %d keys, %d of them with a cut (sum %d); cuts under keys not in the table: %d" % (len(eng.area), both, len(eng.area) + both, len(eng.cut) - both), flush=True)
    print("   theta_banana: " + C.report()[1])
    print("   %s after %d rounds (last width 2^-%d), %.0f s" % ("SUCCESS" if res == "success" else "no success within the round limit", eng.r, eng.r, time.time() - t0), flush=True)
    return res == "success"

def steps(names):
    """the steps of a part whose jobs are searches: one step for each search"""
    return [(n, (lambda n: lambda workers=2, ckpt=None, resume=False: run(n, workers, ckpt, resume))(n)) for n in names]
