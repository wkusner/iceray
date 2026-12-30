"""Lemma 5.12 [calc:pent4].

Job of the release: mitm_calc_pent4_6D_postcluster (meet-in-the-middle search).
"""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lib"))
import part

part.main(__doc__.split("\n")[0], part.searches([
    "calc_pent4_6D_postcluster",
]))
