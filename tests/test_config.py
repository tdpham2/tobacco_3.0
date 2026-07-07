# Copyright (C) 2026  (ToBaCCo modifications)
# Licensed under the GNU General Public License v3 (see LICENSE).
"""TobaccoConfig defaults must stay in sync with the legacy configuration.py."""
from dataclasses import fields

from tobacco3 import configuration
from tobacco3 import TobaccoConfig


def test_defaults_match_legacy_module():
    cfg = TobaccoConfig()
    mismatches = []
    for f in fields(TobaccoConfig):
        legacy = getattr(configuration, f.name, "<<missing>>")
        current = getattr(cfg, f.name)
        if legacy != current:
            mismatches.append((f.name, legacy, current))
    assert not mismatches, f"config drift: {mismatches}"
