"""Tests for the min-max mating planner."""

from __future__ import annotations

from fractions import Fraction
import pytest

from app.pedigree import Batch, Kinship, Pedigree
from app.planner import (
    Bull,
    InfeasiblePlan,
    PlanError,
    PlanningInput,
    Table,
    plan_mating,
)


def _assert_consistent(table: Table, planning_input: PlanningInput) -> None:
    """Cross-check the reported total independently of the planner."""
    attributions = planning_input.pedigree.assignment_universe()
    worst = None
    for attribution in attributions:
        kinship = Kinship(planning_input.pedigree, attribution)
        total = sum(
            (
                kinship.offspring_inbreeding(table.assignment[dam], dam)
                for dam in planning_input.dams
            ),
            Fraction(0),
        )
        assert total == table.total_for(attribution)
        worst = total if worst is None else max(worst, total)
    assert table.total == worst


def test_prefers_unrelated_bull() -> None:
    # D is a daughter of B1; mating her back to B1 gives F=1/4, to B2 gives 0.
    pedigree = Pedigree(sires={"D": "B1"}, dams={"D": "M"})
    plan = PlanningInput(
        pedigree=pedigree, dams=["D"], bulls=[Bull("B1", 1), Bull("B2", 1)]
    )
    table = plan_mating(plan)
    assert table.assignment == {"D": "B2"}
    assert table.total == 0
    _assert_consistent(table, plan)


def test_worst_case_over_unknown_batch() -> None:
    # D came from batch X, which may be B1 or B2.
    pedigree = Pedigree(
        sires={"D": "X"}, dams={"D": "M"}, batches=[Batch("X", ("B1", "B2"))]
    )
    plan = PlanningInput(
        pedigree=pedigree, dams=["D"], bulls=[Bull("B1", 1), Bull("B2", 1)]
    )
    table = plan_mating(plan)
    # Either bull may be the true sire, so the worst case is 1/4.
    assert table.total == Fraction(1, 4)
    _assert_consistent(table, plan)


def test_min_max_can_prefer_a_locally_worse_pairing() -> None:
    """Two dams; the planner optimises the worst-case total, not each dam."""
    # D1 is a daughter of batch X (candidates B1, B2). D2 is unrelated.
    # B1 has to take one dam. Pairing D1 with B1 risks F=1/4 when X=B1.
    # Pairing D1 away from both is impossible (only B1, B2 offered).
    pedigree = Pedigree(
        sires={"D1": "X"}, dams={"D1": "M1"}, batches=[Batch("X", ("B1", "B2"))]
    )
    plan = PlanningInput(
        pedigree=pedigree,
        dams=["D1", "D2"],
        bulls=[Bull("B1", 1), Bull("B2", 1)],
    )
    table = plan_mating(plan)
    _assert_consistent(table, plan)
    # D1 x B1 is 1/4 under X=B1; D1 x B2 is 1/4 under X=B2. The worst case is
    # 1/4 either way, so the tie-break picks the lexicographically first table.
    assert table.assignment == {"D1": "B1", "D2": "B2"}
    assert table.total == Fraction(1, 4)


def test_three_dams_sharing_one_batch_worst_case_is_sum_of_risks() -> None:
    # All three dams are daughters of batch X. With capacity 3 on B1 and none
    # on B2, every dam must go to B1 and the worst case is 3 * 1/4.
    pedigree = Pedigree(
        sires={"D1": "X", "D2": "X", "D3": "X"},
        dams={"D1": "M1", "D2": "M2", "D3": "M3"},
        batches=[Batch("X", ("B1", "B2"))],
    )
    plan = PlanningInput(
        pedigree=pedigree,
        dams=["D1", "D2", "D3"],
        bulls=[Bull("B1", 3), Bull("B2", 0)],
    )
    table = plan_mating(plan)
    assert table.assignment == {"D1": "B1", "D2": "B1", "D3": "B1"}
    assert table.total == Fraction(3, 4)
    _assert_consistent(table, plan)


def test_capacity_is_respected() -> None:
    pedigree = Pedigree(sires={}, dams={})
    plan = PlanningInput(
        pedigree=pedigree,
        dams=["D1", "D2", "D3"],
        bulls=[Bull("B1", 1), Bull("B2", 1)],
    )
    with pytest.raises(InfeasiblePlan):
        plan_mating(plan)


def test_zero_dams_is_feasible_with_zero_total() -> None:
    pedigree = Pedigree(sires={}, dams={})
    table = plan_mating(
        PlanningInput(pedigree=pedigree, dams=[], bulls=[Bull("B1", 2)])
    )
    assert table.assignment == {}
    assert table.total == 0


def test_zero_bulls_with_dams_is_infeasible() -> None:
    pedigree = Pedigree(sires={}, dams={})
    with pytest.raises(InfeasiblePlan):
        plan_mating(PlanningInput(pedigree=pedigree, dams=["D1"], bulls=[]))


def test_fixed_pairings_keep_slot_and_count_toward_total() -> None:
    # D1 already mated to B1 (a risky choice); D2 still open.
    pedigree = Pedigree(
        sires={"D1": "B1", "D2": "B2"}, dams={"D1": "M1", "D2": "M2"}
    )
    plan = PlanningInput(
        pedigree=pedigree,
        dams=["D1", "D2"],
        bulls=[Bull("B1", 1), Bull("B2", 1)],
        fixed={"D1": "B1"},
    )
    table = plan_mating(plan)
    assert table.assignment == {"D1": "B1", "D2": "B2"}
    assert table.total == Fraction(1, 4) + Fraction(1, 4)
    _assert_consistent(table, plan)


def test_fixed_pairings_reduce_remaining_capacity() -> None:
    pedigree = Pedigree(sires={}, dams={})
    plan = PlanningInput(
        pedigree=pedigree,
        dams=["D1", "D2"],
        bulls=[Bull("B1", 1), Bull("B2", 1)],
        fixed={"D1": "B1"},
    )
    table = plan_mating(plan)
    assert table.assignment["D1"] == "B1"
    assert table.assignment["D2"] == "B2"


def test_fixed_pairing_without_capacity_is_infeasible() -> None:
    pedigree = Pedigree(sires={}, dams={})
    plan = PlanningInput(
        pedigree=pedigree,
        dams=["D1"],
        bulls=[Bull("B1", 0)],
        fixed={"D1": "B1"},
    )
    with pytest.raises(InfeasiblePlan):
        plan_mating(plan)


def test_replan_after_resolution() -> None:
    # Original situation: batch X unknown, D1 and D2 planned. D3 not yet mated.
    pedigree = Pedigree(
        sires={"D1": "X", "D2": "B2", "D3": "B1"},
        dams={"D1": "M1", "D2": "M2", "D3": "M3"},
        batches=[Batch("X", ("B1", "B2"))],
    )
    plan = PlanningInput(
        pedigree=pedigree,
        dams=["D1", "D2", "D3"],
        bulls=[Bull("B1", 2), Bull("B2", 2)],
        fixed={"D1": "B2", "D2": "B1"},
    )
    table = plan_mating(plan)
    assert table.assignment["D1"] == "B2"
    assert table.assignment["D2"] == "B1"
    # Wedging D3 (a daughter of B1) onto B1 would add 1/4 to the round; on B2
    # it adds 0, so the worst case drops from 1/2 to 1/4.
    assert table.assignment["D3"] == "B2"
    assert table.total == Fraction(1, 4)
    _assert_consistent(table, plan)

    # Now X is found to be B1. The pedigree is updated and D3 replanned; the
    # committed pairings stay put.
    resolved = Pedigree(
        sires={"D1": "X", "D2": "B2", "D3": "B1"},
        dams={"D1": "M1", "D2": "M2", "D3": "M3"},
        batches=[Batch("X", ("B1", "B2"))],
        resolutions={"X": "B1"},
    )
    replanned = plan_mating(
        PlanningInput(
            pedigree=resolved,
            dams=["D1", "D2", "D3"],
            bulls=[Bull("B1", 2), Bull("B2", 2)],
            fixed={"D1": "B2", "D2": "B1"},
        )
    )
    assert replanned.assignment["D1"] == "B2"
    assert replanned.assignment["D2"] == "B1"
    assert replanned.worst_case == {"X": "B1"}
    # D1 is a daughter of B1, so D1 x B2 = 0; D2 x B1 = 0; D3 is a daughter of
    # B1, so D3 x B1 = 1/4, but B1's two slots are already used. D3 goes to B2,
    # which is unrelated to her: the round total is exactly 0.
    assert replanned.assignment["D3"] == "B2"
    assert replanned.total == 0
    _assert_consistent(
        replanned,
        PlanningInput(
            pedigree=resolved,
            dams=["D1", "D2", "D3"],
            bulls=[Bull("B1", 2), Bull("B2", 2)],
            fixed={"D1": "B2", "D2": "B1"},
        ),
    )


def test_max_six_dams_three_bulls() -> None:
    pedigree = Pedigree(sires={}, dams={})
    plan = PlanningInput(
        pedigree=pedigree,
        dams=[f"D{i}" for i in range(6)],
        bulls=[Bull("B1", 2), Bull("B2", 2), Bull("B3", 2)],
    )
    table = plan_mating(plan)
    assert len(table.assignment) == 6
    counts = {}
    for bull in table.assignment.values():
        counts[bull] = counts.get(bull, 0) + 1
    assert counts == {"B1": 2, "B2": 2, "B3": 2}


def test_rejects_too_many_dams() -> None:
    pedigree = Pedigree(sires={}, dams={})
    with pytest.raises(PlanError):
        plan_mating(
            PlanningInput(
                pedigree=pedigree,
                dams=[f"D{i}" for i in range(7)],
                bulls=[Bull("B1", 7)],
            )
        )


def test_rejects_too_many_bulls() -> None:
    pedigree = Pedigree(sires={}, dams={})
    with pytest.raises(PlanError):
        plan_mating(
            PlanningInput(
                pedigree=pedigree,
                dams=["D"],
                bulls=[Bull(f"B{i}", 1) for i in range(4)],
            )
        )


def test_rejects_batch_as_bull() -> None:
    pedigree = Pedigree(
        sires={}, dams={}, batches=[Batch("X", ("A1", "A2"))]
    )
    with pytest.raises(PlanError):
        plan_mating(
            PlanningInput(pedigree=pedigree, dams=["D"], bulls=[Bull("X", 1)])
        )


def test_deterministic_tie_break() -> None:
    pedigree = Pedigree(sires={}, dams={})
    plan = PlanningInput(
        pedigree=pedigree,
        dams=["D2", "D1"],
        bulls=[Bull("B2", 1), Bull("B1", 1)],
    )
    table = plan_mating(plan)
    # No dam has recorded ancestry, so every table totals 0.  The tie-break
    # follows request order: D2 gets the first bull listed, B2.
    assert table.assignment == {"D2": "B2", "D1": "B1"}
