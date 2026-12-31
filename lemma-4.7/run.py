"""Lemma 4.7 [lemma:delta]: triangles of type Delta.

Job of the release: onedeltajmin.

Where the code is (module.function in lib/; "<-" names the source of the release that is transcribed):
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
    ("onedeltajmin", part.call("triple_jobs", "run", ["onedeltajmin", "control: onedeltajmin with 1.80 for 1.5"])),
])
