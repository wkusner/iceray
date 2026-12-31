"""Theorem 6.1 [thm:dimer-area], Section 6.4: dimer_group2, dimer_group3, dimer_group4.

Jobs of the release: dimer_group2, dimer_group3, dimer_group4.

Where the code is (module.function in lib/; "<-" names the source of the release that is transcribed):
  steps dimer_group2, dimer_group3, dimer_group4
    claim         for each ordered pair of types of the group, at every point of the box: the first chart is out of
                  domain, or the first triangle has areamin_acute > a_crit, or AC is certainly shorter than AB or BC,
                  or the second chart is out of domain, or areamin(first) + areamin(second) > 2 a_crit - eps (eps = 0
                  in groups 2 and 3, 0.007 in group 4); in group 3 also: d_AD > d_AC + 0.03 and d_AD > 1.8 (four
                  pairs), or the box lies within 0.01 of the ice-ray point
    driver        dimer_jobs.run: the jobs of the group and its control (dimer_jobs.CONTROL) from dimer_jobs.jobs,
                  whose pairs of types are dimer_jobs.G2, G3, G4; each job is run by dimer_jobs.work in a worker
                  process and subdivided by dimer_jobs.replay
    test          dimer_jobs.one_dimer (<- dimer.ml: one_dimer_eps)
    charts        triple_charts.DTYPES, in the release's order of types (dimer.ml: dimer_types); for each type its
                  chart and its out-of-domain test, all in triple_charts.py:
                    pint  sh_pint, out_pint          pinw  sh_pinwheel, out_pinwheel
                    lj1   sh_lj1, out_lj1            lj2   sh_lj2, out_lj2            lj3   sh_lj3, out_lj3
                    tj1   sh_tj1, out_tj1            tj2   sh_tj2, out_tj2            tj3   sh_tj3, out_tj3
                  sh_pinwheel -> pinwheel.pinwheeledge; sh_pint -> pintedge_ext; sh_lj2 -> ljedge_ext; sh_tj2 ->
                  tjedge_ext: these four take their lengths from chart_intervals.ellxmono.  sh_lj1, sh_lj3, sh_tj1,
                  sh_tj3 have formulas of their own and take their lengths from chart_intervals.ellx.  All use
                  pinwheel.lawsines.  (<- pent.ml: the shared_* charts and outdomfn_shared_*)
    area          chart_intervals.areamin_acute (-> area_I)
    arithmetic    class I of pet.py with the operations of fastiv.py
"""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lib"))
import part

part.main(__doc__.split("\n")[0], [
    ("dimer_" + g, part.call("dimer_jobs", "run", g, forward=("workers",))) for g in ("group2", "group3", "group4")
])
