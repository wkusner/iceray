"""The enclosure theta_banana (two pentagons in contact, alternative coordinates).

Not a job of the release: the exact identities behind the enclosure that every meet-in-the-middle search uses.
"""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lib"))
import part

part.main(__doc__.split("\n")[0], [
    ("identities", part.call("banana_identities", "run")),
    ("contact-domain", part.call("banana_domain", "run")),
])
