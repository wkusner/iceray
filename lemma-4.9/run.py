"""Lemma 4.9 [lemma:172]: the bound 1.72.

Jobs of the release: pinwheel17215, lj17215, tj17215, pint17215, onedeltajmin.
"""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lib"))
import part

part.main(__doc__.split("\n")[0], [
    ("17215", part.call("triple_jobs", "run", [
        "pinwheel17215", "pinwheel17215 (whole angle triangle)", "lj17215", "tj17215", "pint17215",
        "control: pinwheel17215 with side 1.80 for 1.7215", "control: lj17215 with side 2.10 and area 1.40"])),
    ("onedeltajmin", part.call("triple_jobs", "run", ["onedeltajmin", "control: onedeltajmin with 1.80 for 1.5"])),
])
