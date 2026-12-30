"""The checks of the release's Mathematica suite, without Mathematica.

Not a job of the release's OCaml code: the 161 checks of mathematica/PentagonChecks.wl (constants, triangle bounds,
obtuse endpoints, the curve Gamma, contact identities, diagnostics), each listed with the place in the paper that
uses it.
"""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lib"))
import part

part.main(__doc__.split("\n")[0], [
    ("suite", part.call("suite", "run")),
])
