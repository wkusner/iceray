"""Lemma 5.14 [calc:large].

Jobs of the release: mitm_calc_pent2_postcluster_case0 to mitm_calc_pent2_postcluster_case4 (meet-in-the-middle
searches), and the start-up assertion of mitm-calcs.ml used by case 0.

Where the code is (module.function in lib/; "<-" names the source of the release that is transcribed):
  step start-up-assertion
    claim         area(1.72, 1.8, 1.8) > a_crit + eps_N + eps_M
    assertions.pent2_case0 -> assertions._check (Arb, 256 bits; <- the assertion at the start of mitm-calcs.ml)
  every search step
    claim         when the search ends in success: no central triangle of its family, with a peripheral two-contact
                  triangle of its peripheral family glued along each key edge, has total area at most the target
                  (engine.py states this in full). Key edges, target and the initial cap on the central area are in
                  the table below
    driver        search_run.run; the data of the search is searches.SEARCH[name] (<- mitm-calcs.ml): a row of
                  searches.TABLE, completed by searches.make;
                  it is run by engine.Engine, one round being Engine.step
    peripheral    engine.p_chunk: reconstruction two_contact.mk2C (-> ellthetax_sgn, fillout2C; <- banana.ml)
    central       engine.c_chunk: the reconstruction and the out-of-domain test of the search (table below)
    keys          engine.cells (-> reps, cellrange, pack); parts of a box engine.split; undefined values
                  engine.evaluate (-> bisect)
    pair test     pet.pet (<- pet.ml), called by the reconstructions
    chart         chart_intervals.ellxmono, thetamono, thetapmono, iarc, iloc, areamin_acute (<- pent.ml)
    arithmetic    class I of pet.py with the operations of fastiv.py; the square root of chart_intervals.py is
                  engine.sqrt_cut
  search                          chart  out-of-domain test of the central pass
    calc_pent2_postcluster_case0  2C     searches.o_pent2_0 (-> pd)
    calc_pent2_postcluster_case1  5D     searches.pd on (thACB, thCAB)
    calc_pent2_postcluster_case2  5D     searches.pd on (thBCA, thCBA)
    calc_pent2_postcluster_case3  5D     searches.pd on (thACB, thCAB)
    calc_pent2_postcluster_case4  5D     searches.pd on (thABC, thBAC)
  search                            key edges  target (total area)        cap on the central area
    calc_pent2_postcluster_case0    AC         2 a_crit + eps_M           a_crit + eps_N + eps_M
    calc_pent2_postcluster_case1    AB         2 a_crit + eps_M           a_crit + eps_N + eps_M
    calc_pent2_postcluster_case2    AB         2 a_crit + eps_M           a_crit + eps_N + eps_M
    calc_pent2_postcluster_case3    BC         2 a_crit + eps_M           a_crit + eps_N + eps_M
    calc_pent2_postcluster_case4    BC         2 a_crit + eps_M           a_crit + eps_N + eps_M
  central chart and its reconstruction:
    2C  two contacts: two_contact.mk2C (through the function fill of searches.make)
    5D  one contact: searches.fill5 -> fillout.fillout5D (<- banana.ml: fillout5D)
  peripheral test: searches.PER["init2Cps"]
  5D charts only: fillout.fillout5D calls banana.theta_banana and theta_banana_neg (-> critical_points_banana,
  theta_hpos; <- banana.ml).  search_run.run replaces the two by banana_check.checked and checked_neg (-> finish ->
  enclose), which check every call against the pair chart.  The identities behind them: two-pentagons-in-contact.
"""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lib"))
import part

part.main(__doc__.split("\n")[0], [
    ("start-up-assertion", part.call("assertions", "pent2_case0")),
] + part.searches(["calc_pent2_postcluster_case%d" % i for i in range(5)]))
