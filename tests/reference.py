"""Independent reference implementation used to validate the kinship engine.

This uses the classic *tabular method*: build the additive relationship matrix
``A`` in pedigree order, where ``A[i][j] = (A[sire_i][j] + A[dam_i][j]) / 2`` and
``A[i][i] = 1 + A[sire_i][dam_i] / 2``.  The kinship (coancestry) is ``A / 2``
and the inbreeding coefficient is ``A[i][i] / 2 - 1/2``.  It is intentionally
written differently from ``app.pedigree`` so a bug in one implementation is
unlikely to be mirrored in the other.
"""

from __future__ import annotations

from fractions import Fraction
from typing import Dict, Mapping, Optional, Sequence


def additive_matrix(
    order: Sequence[str],
    sires: Mapping[str, Optional[str]],
    dams: Mapping[str, Optional[str]],
) -> Dict[str, Dict[str, Fraction]]:
    A: Dict[str, Dict[str, Fraction]] = {a: {} for a in order}
    for i in order:
        sire = sires.get(i)
        dam = dams.get(i)
        for j in order:
            if j == i:
                continue
            if j not in A[i]:  # only earlier ones are filled
                pass
        # Fill row i for all earlier j.
        for j in order:
            if j == i:
                break
            s = A[sire][j] if sire in A and j in A[sire] else Fraction(0)
            d = A[dam][j] if dam in A and j in A[dam] else Fraction(0)
            A[i][j] = (s + d) / 2
            A[j][i] = A[i][j]
        s_d = Fraction(0)
        if sire in A and dam in A and dam in A[sire]:
            s_d = A[sire][dam]
        A[i][i] = 1 + s_d / 2
    return A


def reference_kinship(
    order: Sequence[str],
    sires: Mapping[str, Optional[str]],
    dams: Mapping[str, Optional[str]],
    a: str,
    b: str,
) -> Fraction:
    A = additive_matrix(order, sires, dams)
    return A[a][b] / 2


def reference_inbreeding(
    order: Sequence[str],
    sires: Mapping[str, Optional[str]],
    dams: Mapping[str, Optional[str]],
    a: str,
) -> Fraction:
    A = additive_matrix(order, sires, dams)
    # A_ii = 1 + F_i, hence F_i = A_ii - 1.
    return A[a][a] - 1
