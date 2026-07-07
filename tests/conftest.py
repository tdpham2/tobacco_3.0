# Copyright (C) 2026  (ToBaCCo modifications)
# Licensed under the GNU General Public License v3 (see LICENSE).
"""Make the tests/ directory importable (cif_compare) regardless of cwd."""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
