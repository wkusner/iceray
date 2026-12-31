"""Lemma 5.12 [calc:pent4].

Job of the release: mitm_calc_pent4_6D_postcluster (meet-in-the-middle search).

Where the code is (module.function in lib/; "<-" names the source of the release that is transcribed):
  every search step
    driver        search_run.run; the data of the search is searches.SEARCH[name] (<- mitm-calcs.ml): a row of
                  searches_six.TABLE6, completed by searches_six.make6;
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
    calc_pent4_6D_postcluster  6D     written in its row of searches_six.TABLE6
  central chart and its reconstruction:
    6D  no contact: searches_six.fill6 -> fillout.fillout6D (<- banana.ml: fillout6D)
  peripheral test: searches.PER["init2Cps"]
  The search has no 5D chart, so it does not call banana.theta_banana.
"""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lib"))
import part

part.main(__doc__.split("\n")[0], part.searches([
    "calc_pent4_6D_postcluster",
]))
