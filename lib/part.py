"""part.py -- the command line shared by the run.py of every part.

   python3 run.py [workers] [ckpt=FOLDER] [resume]         every step of the part, in order
   python3 run.py --list                                   the names of its steps
   python3 run.py STEP [workers] [ckpt=FOLDER] [resume]    one step

workers, ckpt and resume matter to the searches (and workers to the dimer groups) only.  A step prints its lines
and then "RESULT: PASS" or "RESULT: FAIL".  Every step runs in a Python process of its own: fastiv.py changes the
interval class of pet.py for the modules that import it, and a step must not depend on what another step imported.
The exit status is 0 only if every step run has passed.

Words used in the commentary of the parts (the block "Where the code is" of each run.py):
  job          a calculation of the release (the OCaml code of the paper), under the release's name
  step         what this code runs for one or more jobs; claim: what a step that passes has shown
  chart        a parametrisation of a family of triangles of pentagon centres by contact parameters; its box is the
               product of the parameter ranges, and "out of domain" marks a part of the box with no admissible triangle
  2C, 5D, 6D   the central chart of a search: the central triangle has two contacts (4 parameters), one contact
               (5 parameters) or none (6 parameters)
  replay       the subdivision of a job's box by bisection until the job's test is certain on every piece; it fails
               when a piece is narrower than 1e-8
  control      the same run with one test altered (the module's variable MUT, or a false bound); it must not finish
  ->, <-       a -> b: a calls b.   a (<- f.ml: g): a is transcribed from g of the release's file f.ml
  constants    kappa = cos(pi/5), sigma = sin(pi/5), a_crit = 3 sigma kappa (1 + kappa)/2 (the critical area of the
               paper), eps_N = a_crit - 1.237, eps_M = 0.008
  area_I       an interval for the area of a triangle from intervals for its three sides (chart_intervals.py)
  areamin_acute   area_I at the lower ends of the three side intervals: a lower bound of the area when the
               triangle is nonobtuse (chart_intervals.py)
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
