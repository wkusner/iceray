"""Lemma 5.2 [calc:pseudo2].

Jobs of the release: mitm_precluster2_case0, mitm_precluster2_case1, mitm_precluster2_case2 (meet-in-the-middle searches).
"""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lib"))
import part

part.main(__doc__.split("\n")[0], part.searches([
    "precluster2_case0",
    "precluster2_case1",
    "precluster2_case2",
]))
