"""Theorem 6.1 [thm:dimer-area], Section 6.3 and Lemma 6.5 [lemma:squeeze-area].

Jobs of the release: squeeze_sign_BA_BC, squeeze_sign_BA_CB, squeeze_sign_AB_BC, squeeze_sign_AB_CB, squeeze.

Where the code is (module.function in lib/; "<-" names the source of the release that is transcribed):
  step squeeze_sign
    claim         for each of the four flag pairs and the five rotations, every box of the four-parameter domain falls
                  under one of six alternatives: orientation (det(A, C) <= 0), |C - A| < 2 kappa, an obtuse angle,
                  area > a_crit + eps_N, the four signs p, q, r, s > 0, or the interiors of A and C overlap
    driver        squeeze_sign.run: for each flag pair of squeeze_sign.FLAGS, squeeze_sign.verify (the subdivision
                  of this job, over the five rotations); the controls alter the test through squeeze_sign.MUT
    test          squeeze_sign.classify: the six alternatives, in order (<- squeeze_sign.ml)
    placement     squeeze_sign.contact; overlap of A and C: squeeze_sign.axes_overlap (-> vertex_support)
    arithmetic    class I of pet.py with the operations of fastiv.py; pet.sin_I, pet.cos_I.  Of
                  chart_intervals.py only constants and Unstable are used: no chart function
  step squeeze
    claim         kappa sqrt(2.32^2 - 4 kappa^2) > a_crit + eps_N; and at every point of the box (d_AC in [2 kappa,
                  2.32]): no triangle, or areamin_acute > a_crit + eps_N, or sigma_A < h/d_AC, or sigma_C < h/d_AC, or
                  (1/sigma_A + 1/sigma_C) h > d_AC, with h = d_AB sin(arc A)
    driver        two_contact.run_squeeze: the preliminary inequality, then two_contact._run on row 8 of
                  two_contact.JOBS, subdivided by two_contact.replay; the controls alter the test through
                  two_contact.MUT
    test          two_contact.squeezable (-> one_sigma -> safetan; <- dimer.ml: squeezable, one_sigma)
    triangle      two_contact.mk2C (-> ellthetax_sgn, fillout2C -> getint; <- banana.ml: mk2C, fillout2C, and
                  pent.ml: getint)
    pair test     pet.pet (<- pet.ml), called by two_contact.fillout2C
    chart         chart_intervals.ellxmono, thetamono, thetapmono, iarc, iloc, areamin_acute (<- pent.ml)
    arithmetic    class I of pet.py with the operations of fastiv.py; tangent fastiv.tan_I
"""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lib"))
import part

part.main(__doc__.split("\n")[0], [
    ("squeeze_sign", part.call("squeeze_sign", "run")),
    ("squeeze", part.call("two_contact", "run_squeeze")),
])
