"""Lemma 5.5 [calc:pseudo-area3].

Jobs of the release: mitm_precluster6_case1 to mitm_precluster6_case6 (meet-in-the-middle searches).

Where the code is (module.function in lib/; "<-" names the source of the release that is transcribed):
  every search step
    claim         when the search ends in success: no central triangle of its family, with a peripheral two-contact
                  triangle of its peripheral family glued along each key edge, has total area at most the target
                  (engine.py states this in full). Key edges, target and the initial cap on the central area are in
                  the table below
    driver        search_run.run; the data of the search is searches.SEARCH[name] (<- mitm-calcs.ml): a row of
                  searches.TABLE, written from searches.P6, completed by searches.make;
                  it is run by engine.Engine, one round being Engine.step
    peripheral    engine.p_chunk: reconstruction two_contact.mk2C (-> ellthetax_sgn, fillout2C; <- banana.ml)
    central       engine.c_chunk: the reconstruction and the out-of-domain test of the search (table below)
    keys          engine.cells (-> reps, cellrange, pack); parts of a box engine.split; undefined values
                  engine.evaluate (-> bisect)
    pair test     pet.pet (<- pet.ml), called by the reconstructions
    chart         chart_intervals.ellxmono, thetamono, thetapmono, iarc, iloc, areamin_acute (<- pent.ml)
    arithmetic    class I of pet.py with the operations of fastiv.py; the square root of chart_intervals.py is
                  engine.sqrt_cut
  search                                    chart  out-of-domain test of the central pass
    precluster6_case1 to precluster6_case6  5D     searches.never
  search                 key edges  target (total area)        cap on the central area
    precluster6_case1    AB BC      3 a_crit + eps_M           a_crit + eps_N
    precluster6_case2    AB AC      3 a_crit + eps_M           a_crit + eps_N
    precluster6_case3    BC AB      3 a_crit + eps_M           a_crit + eps_N
    precluster6_case4    BC AC      3 a_crit + eps_M           a_crit + eps_N
    precluster6_case5    AC AB      3 a_crit + eps_M           a_crit + eps_N
    precluster6_case6    AC BC      3 a_crit + eps_M           a_crit + eps_N
  central chart and its reconstruction:
    5D  one contact: searches.fill5 -> fillout.fillout5D (<- banana.ml: fillout5D)
  peripheral test: searches.PER["init2Cps_precluster6"]
  5D charts only: fillout.fillout5D calls banana.theta_banana and theta_banana_neg (-> critical_points_banana,
  theta_hpos; <- banana.ml).  search_run.run replaces the two by banana_check.checked and checked_neg (-> finish ->
  enclose), which check every call against the pair chart.  The identities behind them: two-pentagons-in-contact.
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
