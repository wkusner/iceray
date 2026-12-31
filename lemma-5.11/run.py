"""Lemma 5.11 [calc:pent3].

Jobs of the release: mitm_calc_pent3_6D_postcluster, mitm_calc_pent3AB_postcluster, mitm_calc_pent3BC_postcluster, mitm_calc_pent3AC_postcluster (meet-in-the-middle searches).

Where the code is (module.function in lib/; "<-" names the source of the release that is transcribed):
  every search step
    claim         when the search ends in success: no central triangle of its family, with a peripheral two-contact
                  triangle of its peripheral family glued along each key edge, has total area at most the target
                  (engine.py states this in full). Key edges, target and the initial cap on the central area are in
                  the table below
    driver        search_run.run; the data of the search is searches.SEARCH[name] (<- mitm-calcs.ml): a row of
                  searches.TABLE or searches_six.TABLE6, completed by searches.make or searches_six.make6;
                  it is run by engine.Engine, one round being Engine.step
    peripheral    engine.p_chunk: reconstruction two_contact.mk2C (-> ellthetax_sgn, fillout2C; <- banana.ml)
    central       engine.c_chunk: the reconstruction and the out-of-domain test of the search (table below)
    keys          engine.cells (-> reps, cellrange, pack); parts of a box engine.split; undefined values
                  engine.evaluate (-> bisect)
    pair test     pet.pet (<- pet.ml), called by the reconstructions
    chart         chart_intervals.ellxmono, thetamono, thetapmono, iarc, iloc, areamin_acute (<- pent.ml)
    arithmetic    class I of pet.py with the operations of fastiv.py; the square root of chart_intervals.py is
                  engine.sqrt_cut
  search                       chart  out-of-domain test of the central pass
    calc_pent3_6D_postcluster  6D     dAB << dBC, written in its row of searches_six.TABLE6
    calc_pent3AB_postcluster   5D     searches.never
    calc_pent3BC_postcluster   5D     searches.never
    calc_pent3AC_postcluster   5D     searches.never
  search                         key edges  target (total area)        cap on the central area
    calc_pent3_6D_postcluster    AB BC      3 a_crit + eps_M           a_crit + 2 eps_N + eps_M
    calc_pent3AB_postcluster     BC AC      3 a_crit + eps_M           a_crit + 2 eps_N + eps_M
    calc_pent3BC_postcluster     AB AC      3 a_crit + eps_M           a_crit + 2 eps_N + eps_M
    calc_pent3AC_postcluster     AB BC      3 a_crit + eps_M           a_crit + 2 eps_N + eps_M
  central chart and its reconstruction:
    5D  one contact: searches.fill5 -> fillout.fillout5D (<- banana.ml: fillout5D)
    6D  no contact: searches_six.fill6 -> fillout.fillout6D (<- banana.ml: fillout6D)
  peripheral test: searches.PER["init2Cps_isosceles_AC"] for the 6D search, searches.PER["init2Cps"] for the others
  5D charts only: fillout.fillout5D calls banana.theta_banana and theta_banana_neg (-> critical_points_banana,
  theta_hpos; <- banana.ml).  search_run.run replaces the two by banana_check.checked and checked_neg (-> finish ->
  enclose), which check every call against the pair chart.  The identities behind them: two-pentagons-in-contact.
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
