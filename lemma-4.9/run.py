"""Lemma 4.9 [lemma:172]: the bound 1.72.

Jobs of the release: pinwheel17215, lj17215, tj17215, pint17215, onedeltajmin.

Where the code is (module.function in lib/; "<-" names the source of the release that is transcribed):
  step 17215
    claim         for each of the types pinwheel, LJ, TJ, pin-T, at every point of the chart's box: out of domain, or
                  a side certainly longer than 1.7215, or interval area > a_crit
    driver        triple_jobs.run: each name is a row of triple_jobs.JOBS (test, box, whether it must finish),
                  subdivided by triple_jobs.replay
    test          triple_jobs.one172 (<- pent.ml: one172): a side > 1.7215, or area > a_crit
    domain        boxes triple_jobs.DOM; out-of-domain tests triple_jobs.OUT ("pinwheel": half of the angle
                  triangle, the test of an earlier release; "pinwheel, whole triangle": alpha + beta > pi/5 only,
                  the test of code v006)
    chart         triple_charts.BASE: pinwheel.pinwheeledge, triple_charts.ljedge_ext, tjedge_ext, pintedge_ext
                  (<- pent.ml: pinwheeledge, ljedge_extended, tjedge_extended, pintedge_extended)
                  built on pinwheel.lawsines and chart_intervals.ellxmono (-> ellxmono_r -> ellx -> iloc)
    area          chart_intervals.area_I
    arithmetic    class I of pet.py with the operations of fastiv.py
    controls      the two rows of triple_jobs.JOBS named in the step (false bounds; must not finish)
  step onedeltajmin
    claim         at every point of the box [0, pi/5]^2 x [0, 2 (sigma - sigma/(2 kappa))]: out of domain (beta >
                  alpha, or alpha + beta > pi/5), or areamin_acute > 1.5
    driver        triple_jobs.run: each name is a row of triple_jobs.JOBS (test, box, whether it must finish),
                  subdivided by triple_jobs.replay
    test          triple_jobs.one1237 with the bound 1.5 (<- pent.ml)
    domain        box triple_jobs.DOM["delta"]; out-of-domain test triple_jobs.OUT["delta"]
    chart         triple_charts.deltajedge (<- pent.ml: deltajedge)
                  built on pinwheel.lawsines and chart_intervals.ellxmono (-> ellxmono_r -> ellx -> iloc)
    area          chart_intervals.areamin_acute (-> area_I)
    arithmetic    class I of pet.py with the operations of fastiv.py
    controls      the row of triple_jobs.JOBS named in the step (a false bound; must not finish)
"""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lib"))
import part

part.main(__doc__.split("\n")[0], [
    ("17215", part.call("triple_jobs", "run", [
        "pinwheel17215", "pinwheel17215 (whole angle triangle)", "lj17215", "tj17215", "pint17215",
        "control: pinwheel17215 with side 1.80 for 1.7215", "control: lj17215 with side 2.10 and area 1.40"])),
    ("onedeltajmin", part.call("triple_jobs", "run", ["onedeltajmin", "control: onedeltajmin with 1.80 for 1.5"])),
])
