"""Theorem 6.1 [thm:dimer-area], Section 6.6 and Appendix A.7 (stage 6).

Jobs of the release: autodiff_path_0_0 to autodiff_path_4_4, autodiff_twist_lj1, autodiff_twist_lj2, face_lj1.
"""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lib"))
import part

part.main(__doc__.split("\n")[0], [
    ("derivatives", part.call("stage6", "run")),
])
