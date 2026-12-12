"""Randomized cross-check of the kinship engine against the tabular method."""

from __future__ import annotations

import random

import pytest

from app.pedigree import Kinship, Pedigree

from .reference import additive_matrix


def _random_pedigree(rng: random.Random, n_founders: int, n_offspring: int):
    names = [f"A{i}" for i in range(n_founders + n_offspring)]
    sires, dams = {}, {}
    for index in range(n_founders, len(names)):
        animal = names[index]
        candidates = names[:index]
        if rng.random() < 0.9:
            sires[animal] = rng.choice(candidates)
        if rng.random() < 0.9:
            dams[animal] = rng.choice(candidates)
    return names, sires, dams


@pytest.mark.parametrize("seed", range(40))
def test_kinship_matches_tabular_method(seed: int) -> None:
    rng = random.Random(seed)
    names, sires, dams = _random_pedigree(rng, n_founders=4, n_offspring=8)
    pedigree = Pedigree(sires=sires, dams=dams)
    kinship = Kinship(pedigree)
    A = additive_matrix(names, sires, dams)
    for a in names:
        assert kinship.inbreeding(a) == A[a][a] - 1 or (
            # Founders have no recorded parents and are non-inbred by fiat.
            sires.get(a) is None and dams.get(a) is None and kinship.inbreeding(a) == 0
        ), f"seed={seed} F({a})"
    for i, a in enumerate(names):
        for b in names[i:]:
            assert kinship.kinship(a, b) == A[a][b] / 2, f"seed={seed} f({a},{b})"


@pytest.mark.parametrize("seed", range(20))
def test_kinship_with_one_batch_matches_each_resolution(seed: int) -> None:
    rng = random.Random(seed)
    names, sires, dams = _random_pedigree(rng, n_founders=4, n_offspring=6)
    # Give one later animal an ambiguous sire from batch "X".
    target = names[-1]
    sires[target] = "X"
    from app.pedigree import Batch

    pedigree = Pedigree(
        sires=sires, dams=dams, batches=[Batch("X", ("A0", "A1"))]
    )
    for assignment in pedigree.assignment_universe():
        resolved_sires = dict(sires)
        resolved_sires[target] = assignment["X"]
        A = additive_matrix(names, resolved_sires, dams)
        kinship = Kinship(pedigree, assignment)
        for animal in names:
            assert kinship.inbreeding(animal) == A[animal][animal] - 1 or (
                resolved_sires.get(animal) is None
                and dams.get(animal) is None
                and kinship.inbreeding(animal) == 0
            )
        for i, a in enumerate(names):
            for b in names[i:]:
                assert kinship.kinship(a, b) == A[a][b] / 2, (seed, assignment, a, b)
