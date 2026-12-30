"""Theorem 6.1 [thm:dimer-area], Section 6.2 and Appendix A.7: dimer_group1.

Job of the release: dimer_group1 (its two-contact jobs one_iso2C and one_iso2C', its triple-contact jobs
one_pinwheelx, one_ljx, one_tjx and one_pintx), and the start-up assertion of dimer.ml.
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
