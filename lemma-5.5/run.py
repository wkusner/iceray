"""Lemma 5.5 [calc:pseudo-area3].

Jobs of the release: mitm_precluster6_case1 to mitm_precluster6_case6 (meet-in-the-middle searches).
"""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lib"))
import part

part.main(__doc__.split("\n")[0], part.searches([
    "precluster6_case1",
    "precluster6_case2",
    "precluster6_case3",
    "precluster6_case4",
    "precluster6_case5",
    "precluster6_case6",
]))
