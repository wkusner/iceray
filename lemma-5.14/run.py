"""Lemma 5.14 [calc:large].

Jobs of the release: mitm_calc_pent2_postcluster_case0 to mitm_calc_pent2_postcluster_case4 (meet-in-the-middle
searches), and the start-up assertion of mitm-calcs.ml used by case 0.
"""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lib"))
import part

part.main(__doc__.split("\n")[0], [
    ("start-up-assertion", part.call("assertions", "pent2_case0")),
] + part.searches(["calc_pent2_postcluster_case%d" % i for i in range(5)]))
