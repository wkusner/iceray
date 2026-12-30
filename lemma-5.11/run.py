"""Lemma 5.11 [calc:pent3].

Jobs of the release: mitm_calc_pent3_6D_postcluster, mitm_calc_pent3AB_postcluster, mitm_calc_pent3BC_postcluster, mitm_calc_pent3AC_postcluster (meet-in-the-middle searches).
"""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lib"))
import part

part.main(__doc__.split("\n")[0], part.searches([
    "calc_pent3_6D_postcluster",
    "calc_pent3AB_postcluster",
    "calc_pent3BC_postcluster",
    "calc_pent3AC_postcluster",
]))
