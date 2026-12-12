"""Property tests: brute force the planner on tiny instances."""

from __future__ import annotations

from fractions import Fraction
from itertools import product

import pytest

from app.pedigree import Batch, Kinship, Pedigree
from app.planner import Bull, InfeasiblePlan, PlanningInput, plan_mating


def _brute_force(plan: PlanningInput):
    """Enumerate every table independently of the planner and score it."""
    attributions = plan.pedigree.assignment_universe()
    capacities = {bull.id: bull.capacity for bull in plan.bulls}
    for dam, bull in plan.fixed.items():
        capacities[bull] -= 1
    open_dams = [dam for dam in plan.dams if dam not in plan.fixed]

    best = None
    for choice in product(plan.bulls, repeat=len(open_dams)):
        counts = {}
        for bull in choice:
            counts[bull.id] = counts.get(bull.id, 0) + 1
        if any(counts.get(bull.id, 0) > capacities[bull.id] for bull in plan.bulls):
            continue
        table = dict(plan.fixed)
        for dam, bull in zip(open_dams, choice):
            table[dam] = bull.id
        worst = None
        for attribution in attributions:
            kinship = Kinship(plan.pedigree, attribution)
            total = sum(
                (kinship.offspring_inbreeding(table[dam], dam) for dam in plan.dams),
                Fraction(0),
            )
            worst = total if worst is None else max(worst, total)
        if best is None or worst < best:
            best = worst
    return best


@pytest.mark.parametrize("seed", range(30))
def test_planner_matches_brute_force(seed: int) -> None:
    import random

    rng = random.Random(seed)
    bulls_pool = ["B1", "B2", "B3"]
    # A small herd: founders plus a couple of offspring, one with a batch sire.
    sires = {}
    dams = {}
    for index in range(4):
        animal = f"M{index}"
        if index:
            sires[animal] = rng.choice(bulls_pool)
            dams[animal] = "F0"
    plan_dams = ["M0", "M1", "M2", "M3"]
    batches = [Batch("X", ("B1", "B2"))]
    if rng.random() < 0.7:
        sires["M3"] = "X"
    pedigree = Pedigree(sires=sires, dams=dams, batches=batches)

    chosen_bulls = rng.sample(bulls_pool, k=rng.randint(1, 3))
    bulls = [
        Bull(bull, rng.randint(0, len(plan_dams))) for bull in chosen_bulls
    ]
    planned_dams = rng.sample(plan_dams, k=rng.randint(0, len(plan_dams)))
    fixed = {}
    if planned_dams and rng.random() < 0.4:
        candidate = planned_dams[0]
        fixed[candidate] = rng.choice(chosen_bulls)

    plan = PlanningInput(
        pedigree=pedigree, dams=planned_dams, bulls=bulls, fixed=fixed
    )
    expected = _brute_force(plan)
    if expected is None:
        with pytest.raises(InfeasiblePlan):
            plan_mating(plan)
    else:
        table = plan_mating(plan)
        assert table.total == expected, f"seed={seed}"
        # Capacity constraints hold.
        counts = {}
        for bull in table.assignment.values():
            counts[bull] = counts.get(bull, 0) + 1
        for bull in bulls:
            assert counts.get(bull.id, 0) <= bull.capacity
        for dam, bull in fixed.items():
            assert table.assignment[dam] == bull
