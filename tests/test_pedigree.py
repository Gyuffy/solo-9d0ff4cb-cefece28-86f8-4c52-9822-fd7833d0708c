"""Unit tests for the pedigree / kinship engine."""

from __future__ import annotations

from fractions import Fraction

import pytest

from app.pedigree import Batch, Kinship, Pedigree, PedigreeError


# --------------------------------------------------------------------------- #
# Known pedigree coefficients
# --------------------------------------------------------------------------- #
def test_founder_is_unrelated_and_non_inbred() -> None:
    pedigree = Pedigree(sires={"C": "A"}, dams={"C": "B"})
    kinship = Kinship(pedigree)
    assert kinship.kinship("A", "B") == 0
    assert kinship.inbreeding("A") == 0
    assert kinship.kinship("A", "A") == Fraction(1, 2)


def test_parent_offspring_and_grandparent() -> None:
    pedigree = Pedigree(
        sires={"C": "A", "D": "C"}, dams={"C": "B", "D": "E"}
    )
    kinship = Kinship(pedigree)
    assert kinship.kinship("A", "C") == Fraction(1, 4)
    assert kinship.kinship("A", "D") == Fraction(1, 8)
    assert kinship.inbreeding("C") == 0
    assert kinship.inbreeding("D") == 0
    # Parent x offspring calf: F = f(parent, offspring) = 1/4.
    assert kinship.offspring_inbreeding("A", "C") == Fraction(1, 4)


def test_full_sibs_and_half_sibs() -> None:
    full = Pedigree(sires={"C": "A", "D": "A"}, dams={"C": "B", "D": "B"})
    kf = Kinship(full)
    assert kf.kinship("C", "D") == Fraction(1, 4)
    assert kf.offspring_inbreeding("C", "D") == Fraction(1, 4)

    half = Pedigree(sires={"C": "A", "D": "A"}, dams={"C": "B", "D": "E"})
    kh = Kinship(half)
    assert kh.kinship("C", "D") == Fraction(1, 8)
    assert kh.offspring_inbreeding("C", "D") == Fraction(1, 8)


def test_first_cousins() -> None:
    pedigree = Pedigree(
        sires={"C": "A", "D": "A", "E": "C", "F": "D"},
        dams={"C": "B", "D": "B", "E": "G", "F": "H"},
    )
    kinship = Kinship(pedigree)
    assert kinship.kinship("E", "F") == Fraction(1, 16)


def test_inbred_animal_and_kinship() -> None:
    # E's parents C and D are full sibs, so F(E) = 1/4.
    pedigree = Pedigree(
        sires={"C": "A", "D": "A", "E": "C"}, dams={"C": "B", "D": "B", "E": "D"}
    )
    kinship = Kinship(pedigree)
    assert kinship.inbreeding("E") == Fraction(1, 4)
    assert kinship.kinship("E", "E") == Fraction(5, 8)


def test_half_sibs_of_an_inbred_sire() -> None:
    pedigree = Pedigree(
        sires={"P": "A", "Q": "A", "C": "P", "E": "C", "F": "C"},
        dams={"P": "B", "Q": "B", "C": "Q", "E": "G", "F": "H"},
    )
    kinship = Kinship(pedigree)
    assert kinship.inbreeding("C") == Fraction(1, 4)
    assert kinship.kinship("E", "F") == Fraction(5, 32)


def test_unknown_parents_contribute_zero() -> None:
    pedigree = Pedigree(sires={"C": None}, dams={"C": "B"})
    kinship = Kinship(pedigree)
    assert kinship.inbreeding("C") == 0
    assert kinship.kinship("C", "Z") == 0


# --------------------------------------------------------------------------- #
# Batches
# --------------------------------------------------------------------------- #
def test_batch_alternatives_change_inbreeding() -> None:
    pedigree = Pedigree(
        sires={"C": "X"}, dams={"C": "B"}, batches=[Batch("X", ("A1", "A2"))]
    )
    for attribution in pedigree.assignment_universe():
        kinship = Kinship(pedigree, attribution)
        if attribution["X"] == "A1":
            assert kinship.inbreeding("C") == 0
            assert kinship.offspring_inbreeding("A1", "C") == Fraction(1, 4)
            assert kinship.offspring_inbreeding("A2", "C") == 0
        else:
            assert kinship.offspring_inbreeding("A2", "C") == Fraction(1, 4)
            assert kinship.offspring_inbreeding("A1", "C") == 0


def test_same_batch_implies_same_sire() -> None:
    # Two offspring from the same batch X: they are full/half sibs through X
    # and their kinship must reflect a shared sire in either attribution.
    pedigree = Pedigree(
        sires={"C": "X", "D": "X"},
        dams={"C": "B1", "D": "B2"},
        batches=[Batch("X", ("A1", "A2"))],
    )
    for attribution in pedigree.assignment_universe():
        kinship = Kinship(pedigree, attribution)
        assert kinship.kinship("C", "D") == Fraction(1, 8)


def test_three_batches_independent() -> None:
    pedigree = Pedigree(
        sires={"C": "X", "D": "Y", "E": "Z"},
        dams={"C": "M1", "D": "M2", "E": "M3"},
        batches=[
            Batch("X", ("A1", "A2")),
            Batch("Y", ("A1", "A3")),
            Batch("Z", ("A2", "A3")),
        ],
    )
    assert len(pedigree.assignment_universe()) == 8


def test_resolved_batch_is_fixed() -> None:
    pedigree = Pedigree(
        sires={"C": "X"},
        dams={"C": "B"},
        batches=[Batch("X", ("A1", "A2"))],
        resolutions={"X": "A1"},
    )
    assert pedigree.assignment_universe() == [{"X": "A1"}]
    assert Kinship(pedigree).offspring_inbreeding("A1", "C") == Fraction(1, 4)


def test_unused_batches_do_not_multiply_assignments() -> None:
    pedigree = Pedigree(
        sires={},
        dams={},
        batches=[Batch("X", ("A1", "A2")), Batch("Y", ("B1", "B2"))],
    )
    assert pedigree.assignment_universe() == [{"X": "A1", "Y": "B1"}]


# --------------------------------------------------------------------------- #
# Validation
# --------------------------------------------------------------------------- #
def test_rejects_cycles() -> None:
    with pytest.raises(PedigreeError):
        Pedigree(sires={"A": "B", "B": "A"})


def test_rejects_batch_as_dam() -> None:
    with pytest.raises(PedigreeError):
        Pedigree(
            sires={},
            dams={"C": "X"},
            batches=[Batch("X", ("A1", "A2"))],
        )


def test_rejects_batch_name_colliding_with_animal() -> None:
    with pytest.raises(PedigreeError):
        Pedigree(
            sires={"X": "A"},
            dams={},
            batches=[Batch("X", ("A1", "A2"))],
        )


def test_rejects_bad_resolution() -> None:
    with pytest.raises(PedigreeError):
        Pedigree(
            sires={},
            dams={},
            batches=[Batch("X", ("A1", "A2"))],
            resolutions={"X": "A3"},
        )


def test_rejects_more_than_three_batches() -> None:
    with pytest.raises(PedigreeError):
        Pedigree(
            sires={},
            dams={},
            batches=[Batch(name, ("A", "B")) for name in "WXYZ"],
        )


def test_self_parent_rejected() -> None:
    with pytest.raises(PedigreeError):
        Pedigree(sires={"A": "A"})
