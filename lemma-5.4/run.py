"""Lemma 5.4 [calc:pseudo-area] and Appendix B.4.3.

Jobs of the release: mitm_precluster4_case0_experimental, mitm_precluster4_case1_experimental (meet-in-the-middle
searches), pintab_area, small3C_area.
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
