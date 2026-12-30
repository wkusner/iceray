"""Theorem 6.1 [thm:dimer-area], Section 6.4: dimer_group2, dimer_group3, dimer_group4.

Jobs of the release: dimer_group2, dimer_group3, dimer_group4.
"""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lib"))
import part

part.main(__doc__.split("\n")[0], [
    ("dimer_" + g, part.call("dimer_jobs", "run", g, forward=("workers",))) for g in ("group2", "group3", "group4")
])
