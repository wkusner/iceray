"""Lemma 5.10 [calc:dimer-isosc].

Job of the release: mitm_dimer_isosceles_precluster (meet-in-the-middle search).
"""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lib"))
import part

part.main(__doc__.split("\n")[0], part.searches([
    "dimer_isosceles_precluster",
]))
