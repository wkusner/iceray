"""part.py -- the command line shared by the run.py of every part.

   python3 run.py [workers] [ckpt=FOLDER] [resume]         every step of the part, in order
   python3 run.py --list                                   the names of its steps
   python3 run.py STEP [workers] [ckpt=FOLDER] [resume]    one step

workers, ckpt and resume matter to the searches (and workers to the dimer groups) only.  A step prints its lines
and then "RESULT: PASS" or "RESULT: FAIL".  Every step runs in a Python process of its own: fastiv.py changes the
interval class of pet.py for the modules that import it, and a step must not depend on what another step imported.
The exit status is 0 only if every step run has passed.
"""
import sys, time, importlib, subprocess

def call(module, function, *args, forward=()):
    """a step: lib module `module` is imported when the step runs, and module.function(*args) is its verdict;
    forward names the command-line settings (workers, ckpt, resume) passed on as keywords"""
    def f(**kw):
        return getattr(importlib.import_module(module), function)(*args, **{k: kw[k] for k in forward})
    return f
def searches(names):
    """one step for each meet-in-the-middle search"""
    return [(n, call("search_run", "run", n, forward=("workers", "ckpt", "resume"))) for n in names]

def main(title, steps):
    """steps: list of (name, f); f(workers=..., ckpt=..., resume=...) returns True when the step has passed"""
    args = sys.argv[1:]
    names = [n for n, _ in steps]
    if args and args[0] == "--list":
        print("\n".join(names)); return
    if args and args[0] in names:
        name, args = args[0], args[1:]
        kw = dict(workers=next((int(a) for a in args if a.isdigit()), 2),
                  ckpt=next((a.split("=", 1)[1] for a in args if a.startswith("ckpt=")), None), resume="resume" in args)
        t0 = time.time()
        print("%s\n-- %s" % (title, name), flush=True)
        ok = bool(dict(steps)[name](**kw))
        print("RESULT: %s  (%s, %.0f s)" % ("PASS" if ok else "FAIL", name, time.time() - t0), flush=True)
        sys.exit(0 if ok else 1)
    bad = [a for a in args if not (a.isdigit() or a.startswith("ckpt=") or a == "resume")]
    if bad: sys.exit("no step %r in this part; steps: %s" % (bad[0], ", ".join(names)))
    failed = [n for n in names if subprocess.run([sys.executable, sys.argv[0], n] + args).returncode != 0]
    print("RESULT: %s  (%s; %d steps%s)" % ("FAIL" if failed else "PASS", title, len(names), "; failed: " + ", ".join(failed) if failed else ""), flush=True)
    sys.exit(1 if failed else 0)
