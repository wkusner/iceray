"""Lemma 4.11 [lemma:a0]: the bound 1.237.

Jobs of the release: pinwheel1237, lj1237, tj1237, pint1237, onedeltajmin.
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
