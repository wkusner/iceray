"""Theorem 6.1 [thm:dimer-area], Section 6.2 and Appendix A.7: dimer_group1.

Job of the release: dimer_group1 (its two-contact jobs one_iso2C and one_iso2C', its triple-contact jobs
one_pinwheelx, one_ljx, one_tjx and one_pintx), and the start-up assertion of dimer.ml.

Where the code is (module.function in lib/; "<-" names the source of the release that is transcribed):
  step start-up-assertion
    assertions.dimer -> assertions._check (Arb, 256 bits; <- the assertion at the start of dimer.ml)
  step two-contacts
    driver        two_contact.run_stage2 -> two_contact._run: rows 0 to 7 of two_contact.JOBS (boxes two_contact.ISO
                  and ISOP), each subdivided by two_contact.replay; the controls alter the tests through
                  two_contact.MUT
    tests         two_contact.one_iso2C, one_iso2Cp (<- dimer.ml: one_iso2C, one_iso2C')
    triangle      two_contact.mk2C (-> ellthetax_sgn, fillout2C -> getint; <- banana.ml: mk2C, fillout2C, and
                  pent.ml: getint)
    shared edge   two_contact.shared_edge: fillout2C must enclose d_AC = 2 kappa where A and C share an edge; the
                  control puts the floor at the upper endpoint of 2 kappa, as banana.ml of code v006 does
    pair test     pet.pet (<- pet.ml), called by two_contact.fillout2C
    chart         chart_intervals.ellxmono, thetamono, thetapmono, iarc, iloc, areamin_acute (<- pent.ml)
    arithmetic    class I of pet.py with the operations of fastiv.py
  step three-contacts
    driver        area_jobs.run: each name is a row of area_jobs.JOBS (test, box, whether it must finish),
                  subdivided by area_jobs.replay
    tests         area_jobs.cutoff for one_pinwheelx, one_ljx, one_tjx; area_jobs.pintx for one_pintx; the area
                  bound is area_jobs.CAP (a_crit + eps_N)
    charts        pinwheel.pinwheeledge, area_jobs.ljedge, tjedge, pintedge_ext (<- pent.ml: pinwheeledge,
                  ljedge_extended, tjedge_extended, pintedge_extended), built on pinwheel.lawsines and
                  chart_intervals.ellxmono (-> ellxmono_r -> ellx -> iloc)
    area          chart_intervals.areamin_acute (-> area_I)
    arithmetic    class I of pet.py as it is (every operation through an Arb ball; fastiv.py is not imported)
"""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lib"))
import part

part.main(__doc__.split("\n")[0], [
    ("start-up-assertion", part.call("assertions", "dimer")),
    ("two-contacts", part.call("two_contact", "run_stage2")),
    ("three-contacts", part.call("area_jobs", "run", [
        "one_pinwheelx", "one_ljx", "one_tjx", "one_pintx",
        "control: one_ljx without the area alternative", "control: one_pintx without the area alternative"])),
])
