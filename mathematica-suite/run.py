"""The checks of the release's Mathematica suite, without Mathematica.

Not a job of the release's OCaml code: the 161 checks of mathematica/PentagonChecks.wl (constants, triangle bounds,
obtuse endpoints, the curve Gamma, contact identities, diagnostics), each listed with the place in the paper that
uses it.

Where the code is (module.function in lib/):
  step suite
    claim         each of the 161 checks of the release's Mathematica suite holds: identities exactly, strict
                  inequalities and printed decimals in Arb at 200 bits
    driver        suite.run prints the checks and returns the verdict.  The checks themselves are computed when
                  suite.py is imported, section by section of suite.CHECKS
    each check    suite.exact (an identity; control: a constant perturbed), suite.positive (an inequality in Arb;
                  control: the threshold raised), suite.rounding (a printed decimal; control: its last digit
                  moved); each is recorded by suite.rec
    exact side    symtrig.RF (the exact numbers), symtrig.Ang (angles), symtrig.S (the backend: pi, kappa, sigma,
                  sin, cos); certified values of exact numbers: suite.ev (Arb, 200 bits)
    cross-checks  suite.xr; the configurations come from tricontact.G (-> chart_angles, build) and the release's
                  contact list from release_charts.c_pinwheel, both on the backend symtrig.S
"""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lib"))
import part

part.main(__doc__.split("\n")[0], [
    ("suite", part.call("suite", "run")),
])
