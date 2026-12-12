"""The mating planner.

The breeder designates up to six dams and one common list of at most three
candidate bulls, with the number of dams each bull may serve this round.  We
produce one pairing table (dam -> bull) that respects the capacities, and among
all feasible tables we pick the one whose *worst-case round total* is lowest.
The round total is the sum of the expected offspring inbreeding coefficients of
the dams in the round, and the worst case is taken over every still-possible
attribution of the ambiguous semen batches.

One table is used for every batch attribution
---------------------------------------------
A dam's expected offspring inbreeding depends on which bull each ambiguous
batch came from.  The same table serves every attribution, so each table has
one total per attribution; the table's value is the maximum of those totals.
Formally we minimise

    max_A  sum_{dam in T}  F(dam, T(dam) | A)

over all capacity-feasible tables ``T`` and all attributions ``A``.  This is a
min-max: the table is chosen before (or regardless of) the batch outcome.

Feasibility is purely combinatorial
-----------------------------------
Capacities do not depend on the batches, so "名额不足" (not enough slots) means
exactly: the sum of capacities is less than the number of dams that still need
a pairing.  Then the API reports that it cannot complete the round.

Tie-breaking
------------
If several tables attain the minimal worst case, we choose the lexicographically
smallest pairing vector (dams in request order, bulls in request order).  This
is deterministic and adds no genetic assumptions.

Already-performed pairings
--------------------------
A breeder may mark pairings that were already carried out (for example while a
batch was still unresolved).  They keep their exact pairing, keep consuming the
bull's slot, and stay in the round total.  Only the remaining dams are
re-planned, against the current (possibly updated) pedigree.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from fractions import Fraction
from typing import Dict, Iterator, List, Mapping, Optional, Sequence, Tuple

from .fractions import fraction_decimal, fraction_string
from .pedigree import AnimalKey, BatchKey, Kinship, Pedigree, PedigreeError

MAX_DAMS = 6
MAX_BULLS = 3

AttributionKey = Tuple[Tuple[BatchKey, AnimalKey], ...]


class PlanError(ValueError):
    """Raised for inconsistent planner input."""


class InfeasiblePlan(PlanError):
    """Raised when the bull capacities cannot cover every designated dam."""


@dataclass(frozen=True)
class Bull:
    id: AnimalKey
    capacity: int

    def __post_init__(self) -> None:
        if not isinstance(self.id, str) or not self.id:
            raise PlanError("bull id must be a non-empty string")
        if isinstance(self.capacity, bool) or not isinstance(self.capacity, int):
            raise PlanError(f"capacity of bull {self.id!r} must be an integer")
        if self.capacity < 0:
            raise PlanError(f"capacity of bull {self.id!r} must be >= 0")


@dataclass(frozen=True)
class Table:
    """One pairing table with its exact worst-case round total."""

    assignment: Dict[AnimalKey, AnimalKey]  # dam -> bull
    total: Fraction                          # worst-case round total
    worst_case: Dict[BatchKey, AnimalKey]    # attribution attaining the worst
    per_attribution: Tuple[Tuple[AttributionKey, Fraction], ...] = field(
        default=(), repr=False
    )

    def total_for(self, attribution: Mapping[BatchKey, AnimalKey]) -> Fraction:
        key = tuple(sorted(attribution.items()))
        for attribution_key, total in self.per_attribution:
            if attribution_key == key:
                return total
        raise KeyError("unknown batch attribution")

    def as_dict(self) -> Dict[str, object]:
        return {
            "pairings": [
                {"dam": dam, "bull": self.assignment[dam]}
                for dam in sorted(self.assignment)
            ],
            "worst_case_total": fraction_string(self.total),
            "worst_case_total_decimal": fraction_decimal(self.total),
            "worst_case_resolution": dict(sorted(self.worst_case.items())),
        }


@dataclass
class PlanningInput:
    pedigree: Pedigree
    dams: Sequence[AnimalKey]
    bulls: Sequence[Bull]
    fixed: Mapping[AnimalKey, AnimalKey] = field(default_factory=dict)


# --------------------------------------------------------------------------- #
# Validation
# --------------------------------------------------------------------------- #
def validate_planning_input(plan: PlanningInput) -> None:
    pedigree = plan.pedigree
    if len(plan.dams) > MAX_DAMS:
        raise PlanError(f"at most {MAX_DAMS} dams may be planned at once")
    if len(set(plan.dams)) != len(plan.dams):
        raise PlanError("duplicate dam in the planning request")
    if len(plan.bulls) > MAX_BULLS:
        raise PlanError(f"at most {MAX_BULLS} candidate bulls are allowed")
    bull_ids = [bull.id for bull in plan.bulls]
    if len(set(bull_ids)) != len(bull_ids):
        raise PlanError("duplicate bull in the planning request")

    for dam in plan.dams:
        if not isinstance(dam, str) or not dam:
            raise PlanError("dam ids must be non-empty strings")
        if pedigree.is_batch(dam):
            raise PlanError(f"dam {dam!r} is a semen batch, not an animal")
    for bull in plan.bulls:
        if pedigree.is_batch(bull.id):
            raise PlanError(
                f"candidate {bull.id!r} is an ambiguous semen batch; name a bull"
            )

    unknown_fixed = set(plan.fixed) - set(plan.dams)
    if unknown_fixed:
        raise PlanError(
            "committed pairings mention dams outside the request: "
            + ", ".join(sorted(unknown_fixed))
        )
    for dam, bull in plan.fixed.items():
        if bull not in bull_ids:
            raise PlanError(
                f"committed pairing for {dam!r} uses bull {bull!r}, which is not "
                "a designated candidate"
            )
        if dam == bull:
            raise PlanError(f"bull {bull!r} cannot be mated to itself")


# --------------------------------------------------------------------------- #
# Enumeration and scoring
# --------------------------------------------------------------------------- #
def _capacities_after_fixed(plan: PlanningInput) -> Dict[AnimalKey, int]:
    capacities = {bull.id: bull.capacity for bull in plan.bulls}
    for dam, bull in plan.fixed.items():
        capacities[bull] -= 1
        if capacities[bull] < 0:
            raise InfeasiblePlan(
                f"bull {bull!r} has no capacity left for the already-performed "
                f"pairing with {dam!r}"
            )
    return capacities


def _enumerate_tables(
    dams: Sequence[AnimalKey],
    bulls: Sequence[Bull],
    capacities: Mapping[AnimalKey, int],
) -> Iterator[Dict[AnimalKey, AnimalKey]]:
    """Yield every capacity-feasible dam->bull table, in lexicographic order."""
    if not dams:
        yield {}
        return
    remaining = dict(capacities)
    assignment: Dict[AnimalKey, AnimalKey] = {}

    def backtrack(index: int) -> Iterator[Dict[AnimalKey, AnimalKey]]:
        if index == len(dams):
            yield dict(assignment)
            return
        dam = dams[index]
        for bull in bulls:
            # An animal cannot be its own mate.
            if bull.id == dam:
                continue
            if remaining[bull.id] <= 0:
                continue
            remaining[bull.id] -= 1
            assignment[dam] = bull.id
            yield from backtrack(index + 1)
            del assignment[dam]
            remaining[bull.id] += 1

    yield from backtrack(0)


def _attribution_keys(
    pedigree: Pedigree,
) -> List[AttributionKey]:
    """Attributions under which the pedigree is well-formed (acyclic)."""
    keys: List[AttributionKey] = []
    for attribution in pedigree.assignment_universe():
        key = tuple(sorted(attribution.items()))
        try:
            pedigree.order(dict(key))
        except PedigreeError:
            # This attribution would make some animal its own ancestor, so the
            # batch cannot have come from that bull.
            continue
        keys.append(key)
    if not keys:
        raise PedigreeError(
            "every possible batch attribution yields a cyclic pedigree"
        )
    return keys


def _coefficient_matrix(
    pedigree: Pedigree,
    attribution_keys: Sequence[AttributionKey],
    dams: Sequence[AnimalKey],
    bulls: Sequence[Bull],
) -> Dict[AttributionKey, Dict[Tuple[AnimalKey, AnimalKey], Fraction]]:
    """Offspring inbreeding for every dam x bull under every attribution."""
    matrix = {}
    for key in attribution_keys:
        kinship = Kinship(pedigree, dict(key))
        matrix[key] = {
            (dam, bull.id): kinship.offspring_inbreeding(bull.id, dam)
            for dam in dams
            for bull in bulls
        }
    return matrix


def _score(
    table: Mapping[AnimalKey, AnimalKey],
    matrix: Mapping[AttributionKey, Mapping[Tuple[AnimalKey, AnimalKey], Fraction]],
    attribution_keys: Sequence[AttributionKey],
) -> Tuple[Fraction, Tuple[Tuple[AttributionKey, Fraction], ...]]:
    """Return ``(worst total, totals per attribution)`` for a table."""
    totals = tuple(
        (
            key,
            sum(
                (matrix[key][(dam, bull)] for dam, bull in table.items()),
                Fraction(0),
            ),
        )
        for key in attribution_keys
    )
    return max(total for _, total in totals), totals


def _worst_attribution(
    totals: Sequence[Tuple[AttributionKey, Fraction]]
) -> Dict[BatchKey, AnimalKey]:
    # ``totals`` preserves the canonical attribution order, and ``max`` returns
    # the first maximal entry, keeping the result deterministic.
    return dict(max(totals, key=lambda item: item[1])[0])


# --------------------------------------------------------------------------- #
# Public planner
# --------------------------------------------------------------------------- #
def plan_mating(plan: PlanningInput) -> Table:
    """Choose the feasible table with the lowest worst-case round total."""
    validate_planning_input(plan)
    pedigree = plan.pedigree
    capacities = _capacities_after_fixed(plan)
    attribution_keys = _attribution_keys(pedigree)
    matrix = _coefficient_matrix(pedigree, attribution_keys, plan.dams, plan.bulls)

    planned_dams = [dam for dam in plan.dams if dam not in plan.fixed]
    if sum(capacities.values()) < len(planned_dams):
        raise InfeasiblePlan(
            f"insufficient capacity: {sum(capacities.values())} free slot(s) "
            f"for {len(planned_dams)} dam(s) still to be paired"
        )

    best_table: Optional[Dict[AnimalKey, AnimalKey]] = None
    best_rank: Optional[Tuple] = None
    # Tie-break on the pairing vector in request order (dams as requested,
    # bulls as requested) so identical inputs always give identical plans.
    bull_rank = {bull.id: index for index, bull in enumerate(plan.bulls)}
    for table in _enumerate_tables(planned_dams, plan.bulls, capacities):
        worst, _ = _score(table, matrix, attribution_keys)
        rank = (worst, tuple(bull_rank[table[dam]] for dam in planned_dams))
        if best_rank is None or rank < best_rank:
            best_rank = rank
            best_table = dict(table)

    assert best_table is not None
    combined = dict(plan.fixed)
    combined.update(best_table)
    worst, totals = _score(combined, matrix, attribution_keys)
    return Table(
        assignment=combined,
        total=worst,
        worst_case=_worst_attribution(totals),
        per_attribution=totals,
    )


def plan_with_fixed_pairings(
    plan: PlanningInput, fixed: Mapping[AnimalKey, AnimalKey]
) -> Table:
    """Re-plan around pairings that have already been carried out."""
    merged = dict(plan.fixed)
    merged.update(fixed)
    return plan_mating(
        PlanningInput(
            pedigree=plan.pedigree, dams=plan.dams, bulls=plan.bulls, fixed=merged
        )
    )


def attribution_keys(pedigree: Pedigree) -> List[AttributionKey]:
    """Public alias for the list of possible batch attributions."""
    return _attribution_keys(pedigree)


def expected_inbreeding_range(
    pedigree: Pedigree, dam: AnimalKey, bull: AnimalKey
) -> Tuple[Fraction, Fraction]:
    """(min, max) expected offspring inbreeding over all attributions."""
    values = [
        Kinship(pedigree, dict(key)).offspring_inbreeding(bull, dam)
        for key in _attribution_keys(pedigree)
    ]
    return min(values), max(values)
