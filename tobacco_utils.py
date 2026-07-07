# Copyright (C) 2026  (ToBaCCo modifications)
# This file is part of a modified distribution of ToBaCCo 3.0 and is
# licensed under the GNU General Public License v3 (see LICENSE).
#
# NEW FILE (2026-07-07): shared small helpers that were previously duplicated
# verbatim across ciftemplate2graph.py, bbcif_properties.py and write_cifs.py.
"""Common string/geometry helpers used across ToBaCCo modules."""


def nn(string):
    """Return only the alphabetic characters of `string` (element from label)."""
    import re
    return re.sub('[^a-zA-Z]', '', string)


def nl(string):
    """Return only the numeric characters of `string` (index from label)."""
    import re
    return re.sub('[^0-9]', '', string)


def PBC3DF(c1, c2):
    """Apply the minimum-image convention to fractional coord `c2` vs `c1`.

    Identical to the copies previously defined in ciftemplate2graph.py,
    bbcif_properties.py and write_cifs.py.
    """
    diffa = c1[0] - c2[0]
    diffb = c1[1] - c2[1]
    diffc = c1[2] - c2[2]

    if diffa > 0.5:
        c2[0] = c2[0] + 1.0
    elif diffa < -0.5:
        c2[0] = c2[0] - 1.0

    if diffb > 0.5:
        c2[1] = c2[1] + 1.0
    elif diffb < -0.5:
        c2[1] = c2[1] - 1.0

    if diffc > 0.5:
        c2[2] = c2[2] + 1.0
    elif diffc < -0.5:
        c2[2] = c2[2] - 1.0

    return c2
