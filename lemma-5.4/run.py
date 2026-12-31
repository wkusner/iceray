"""Lemma 5.4 [calc:pseudo-area] and Appendix B.4.3.

Jobs of the release: mitm_precluster4_case0_experimental, mitm_precluster4_case1_experimental (meet-in-the-middle
searches), pintab_area, small3C_area.

Where the code is (module.function in lib/; "<-" names the source of the release that is transcribed):
  step pintab_area
    claim         at every point of the pin-T box: out of domain, or x_gamma > 2 sigma, or d_AB < 1.72, or interval
                  area > 1.315
    driver        area_jobs.run: each name is a row of area_jobs.JOBS (test, box, whether it must finish),
                  subdivided by area_jobs.replay
    test          area_jobs.pintab; out-of-domain test area_jobs.out_pint; box area_jobs.D_PT
    chart         area_jobs.pintedge_ext (<- pent.ml: pintedge_extended), built on pinwheel.lawsines and
                  chart_intervals.ellxmono (-> ellxmono_r -> ellx -> iloc)
    area          chart_intervals.area_I
    arithmetic    class I of pet.py as it is (every operation through an Arb ball; fastiv.py is not imported)
  step small3C_area-pinwheel
    claim         pinwheel type, at every point of the box [0, pi/5]^2 x [0, 2 sigma]: out of domain, or a side > 1.8,
                  or interval area > 1.262
    driver        area_jobs.run_pinwheel -> pinwheel.run (the subdivision), three times: with
                  pinwheel.OUT["release"] (half of the angle triangle, the test of an earlier release), with
                  pinwheel.OUT["whole"] (the test of code v006), and the control (bound 1.27; must not finish)
    test          pinwheel.one (<- review_jobs.ml: one_small3C)
    chart         pinwheel.pinwheeledge (<- pent.ml: pinwheeledge), built on pinwheel.lawsines and
                  chart_intervals.ellxmono
    area          chart_intervals.area_I
    arithmetic    as in the step pintab_area
  step small3C_area
    claim         types LJ, TJ, pin-T, at every point of the chart's box: out of domain, or a side > 1.8, or interval
                  area > 1.262
    driver        as in the step pintab_area
    test          area_jobs.small3C; out-of-domain tests area_jobs.out_lj, out_tj, out_pint; boxes area_jobs.D_LJ,
                  D_TJ, D_PT
    charts        area_jobs.ljedge, tjedge, pintedge_ext (<- pent.ml: ljedge_extended, tjedge_extended,
                  pintedge_extended), built on pinwheel.lawsines and chart_intervals.ellxmono
    area          chart_intervals.area_I
    arithmetic    as in the step pintab_area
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
  search                            chart  out-of-domain test of the central pass
    precluster4_case0_experimental  2C     searches.o_pre4
    precluster4_case1_experimental  2C     searches.o_pre4
  search                              key edges  target (total area)        cap on the central area
    precluster4_case0_experimental    AC         2 a_crit - eps_M           a_crit + eps_N - eps_M
    precluster4_case1_experimental    AC         2 a_crit - eps_M           a_crit + eps_N - eps_M
  central chart and its reconstruction:
    2C  two contacts: two_contact.mk2C (through the function fill of searches.make)
  peripheral test: searches.PER["init2Cps_isosceles_AB_AC"] for case 0,
                   searches.PER["init2Cps_isosceles_BC_AC"] for case 1
  No search of this part has a 5D chart, so none calls banana.theta_banana.
"""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lib"))
import part

part.main(__doc__.split("\n")[0], [
    ("pintab_area", part.call("area_jobs", "run", ["pintab_area", "control: pintab_area, bound 1.60"])),
    ("small3C_area-pinwheel", part.call("area_jobs", "run_pinwheel")),
    ("small3C_area", part.call("area_jobs", "run", [
        "small3C_area, LJ", "small3C_area, TJ", "small3C_area, pin-T", "control: small3C_area, LJ, bound 1.40"])),
] + part.searches(["precluster4_case0_experimental", "precluster4_case1_experimental"]))
