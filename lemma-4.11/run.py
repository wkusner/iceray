"""Lemma 4.11 [lemma:a0]: the bound 1.237.

Jobs of the release: pinwheel1237, lj1237, tj1237, pint1237, onedeltajmin.

Where the code is (module.function in lib/; "<-" names the source of the release that is transcribed):
  step 1237
    claim         for each of the types pinwheel, LJ, TJ, pin-T, at every point of the chart's box: out of domain, or
                  areamin_acute > 1.237
    driver        triple_jobs.run: each name is a row of triple_jobs.JOBS (test, box, whether it must finish),
                  subdivided by triple_jobs.replay
    test          triple_jobs.one1237 (<- pent.ml: one1237) with the bound 1.237
    domain        boxes triple_jobs.DOM; out-of-domain tests triple_jobs.OUT ("pinwheel": half of the angle
                  triangle, the test of an earlier release; "pinwheel, whole triangle": alpha + beta > pi/5 only,
                  the test of code v006)
    chart         triple_charts.BASE: pinwheel.pinwheeledge, triple_charts.ljedge_ext, tjedge_ext, pintedge_ext
                  (<- pent.ml: pinwheeledge, ljedge_extended, tjedge_extended, pintedge_extended)
                  built on pinwheel.lawsines and chart_intervals.ellxmono (-> ellxmono_r -> ellx -> iloc)
    area          chart_intervals.areamin_acute (-> area_I)
    arithmetic    class I of pet.py with the operations of fastiv.py
    controls      the three rows of triple_jobs.JOBS named in the step (false bounds)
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
    ("1237", part.call("triple_jobs", "run", [
        "pinwheel1237", "pinwheel1237 (whole angle triangle)", "lj1237", "tj1237", "pint1237",
        "control: lj1237 with 1.30 for 1.237", "control: tj1237 with 1.40 for 1.237", "control: pint1237 with 1.40 for 1.237"])),
    ("onedeltajmin", part.call("triple_jobs", "run", ["onedeltajmin", "control: onedeltajmin with 1.80 for 1.5"])),
])
