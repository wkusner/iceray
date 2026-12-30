"""Lemma 5.1 [calc:pseudo1].

Jobs of the release: mitm_precluster1_case0, mitm_precluster1_case1, mitm_precluster1_case2 (meet-in-the-middle searches).
"""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lib"))
import part

part.main(__doc__.split("\n")[0], part.searches([
    "precluster1_case0",
    "precluster1_case1",
    "precluster1_case2",
]))
