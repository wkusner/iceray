"""The enclosure theta_banana (two pentagons in contact, alternative coordinates).

Not a job of the release: the exact identities behind the enclosure used by the meet-in-the-middle searches
that have a one-contact (5D) central chart.

Where the code is (module.function in lib/; "<-" names the source of the release that is transcribed):
  step identities
    banana_identities.run: each row of banana_identities.CHECKS (an identity and the same with one term altered),
    decided by banana_identities.zero (exact division modulo banana_identities.REL, SymPy)
  step contact-domain
    banana_domain.run: the identities F1, F2, F3 of banana_domain.py, decided by banana_domain.zero; then the
    numerical comparison banana_domain.sample (-> in_D, columns)
  Neither step imports another module of lib/.  What the identities are about is in banana.py (theta_hpos, the
  curves and boxes, theta_banana, theta_banana_neg; <- banana.ml) and in banana_check.py (checked, checked_neg,
  the check of every call).  Those run inside the searches with a 5D central chart: lemma-5.1, lemma-5.2,
  lemma-5.5, lemma-5.11, lemma-5.14.
"""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lib"))
import part

part.main(__doc__.split("\n")[0], [
    ("identities", part.call("banana_identities", "run")),
    ("contact-domain", part.call("banana_domain", "run")),
])
