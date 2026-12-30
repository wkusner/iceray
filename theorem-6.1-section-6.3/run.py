"""Theorem 6.1 [thm:dimer-area], Section 6.3 and Lemma 6.5 [lemma:squeeze-area].

Jobs of the release: squeeze_sign_BA_BC, squeeze_sign_BA_CB, squeeze_sign_AB_BC, squeeze_sign_AB_CB, squeeze.
"""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lib"))
import part

part.main(__doc__.split("\n")[0], [
    ("squeeze_sign", part.call("squeeze_sign", "run")),
    ("squeeze", part.call("two_contact", "run_squeeze")),
])
