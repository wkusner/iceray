"""Theorem 6.1 [thm:dimer-area], Section 6.6 and Appendix A.7 (stage 6).

Jobs of the release: autodiff_path_0_0 to autodiff_path_4_4, autodiff_twist_lj1, autodiff_twist_lj2, face_lj1.

Where the code is (module.function in lib/; "<-" names the source of the release that is transcribed):
  step derivatives
    claim         on every piece of each job's box. The 25 path jobs: d/ds [area(first) + area(second)] < 0 along the
                  path. autodiff_twist_lj2 and face_lj1, on beta = pi/5: d/ds area < 0 with alpha (alpha' for LJ1) at rate -1.
                  autodiff_twist_lj1: outside the LJ1 domain, or the offset x_a > sigma
    driver        stage6.run; subdivision stage6.bisect; acceptance of a box stage6.verdict
    tests         stage6.path_test for the 25 path jobs (the pairs of stage6.TOP and stage6.BOT);
                  stage6.face_test for autodiff_twist_lj2 and face_lj1;
                  stage6.twist1_test (-> lj1_offsets) for autodiff_twist_lj1
    jets          autodiff.J with autodiff.sqrtD, sinD, cosD, acosD (<- autodiff.ml)
    charts        autodiff.CH: sh_pinwheel (-> pinwheeledgeD), sh_lj1, sh_lj2 (-> ljedgeD), sh_tj3; lengths
                  autodiff.ellD (-> ell_auxD -> locD); autodiff.lawsinesD
    area          autodiff.area_D
    arithmetic    Arb balls directly: no class I, no fastiv.py, nothing of chart_intervals.py
"""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lib"))
import part

part.main(__doc__.split("\n")[0], [
    ("derivatives", part.call("stage6", "run")),
])
