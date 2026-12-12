"""Pedigree model and inbreeding / coancestry arithmetic.

Genetics model
--------------
Animals are identified by opaque string ids.  Every animal may have a sire and
a dam.  A sire is recorded either as a bull id or as a *semen batch* whose label
is ambiguous.  A batch is known to have come from exactly one of two candidate
bulls, and every calf conceived with that batch has the same sire.

First-generation animals (those without recorded parents) are by assumption
unrelated and non-inbred.  Offspring inbreeding follows the classic pedigree
recursion, using exact rational arithmetic:

    F(child) = f(sire, dam)
    f(a, a)  = (1 + F(a)) / 2
    f(a, b)  = ( f(sire(z), w) + f(dam(z), w) ) / 2

where ``f`` is the kinship (coancestry) coefficient, ``a`` and ``b`` are
distinct, ``z`` is whichever of them appears later in a parents-before-offspring
ordering, and ``w`` is the other one.  Expanding the younger animal guarantees
termination and correctly handles ancestor/descendant pairs.  An unknown parent
contributes kinship 0.

Because the result depends on which bull each ambiguous batch came from,
:class:`Kinship` is always built for one concrete attribution.  The planner
evaluates every attribution and keeps the worst case.
"""

from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from typing import Dict, Iterable, List, Mapping, Optional, Set, Tuple

BatchKey = str
AnimalKey = str

MAX_BATCHES = 3


class PedigreeError(ValueError):
    """Raised when a pedigree is malformed (cycles, name collisions, ...)."""


@dataclass(frozen=True)
class Batch:
    """An ambiguous semen batch: exactly one of two candidate bulls."""

    name: BatchKey
    candidates: Tuple[AnimalKey, AnimalKey]

    def __post_init__(self) -> None:
        if not isinstance(self.name, str) or not self.name:
            raise PedigreeError("batch name must be a non-empty string")
        if len(self.candidates) != 2:
            raise PedigreeError(
                f"batch {self.name!r} must list exactly two candidate bulls"
            )
        if self.candidates[0] == self.candidates[1]:
            raise PedigreeError(f"batch {self.name!r} lists the same bull twice")
        for bull in self.candidates:
            if not isinstance(bull, str) or not bull:
                raise PedigreeError(
                    f"batch {self.name!r} candidates must be non-empty strings"
                )


def _clean_parent(value: Optional[str]) -> Optional[str]:
    if value is None:
        return None
    text = str(value).strip()
    return text or None


class Pedigree:
    """A herd pedigree with optional ambiguous semen batches.

    Parameters
    ----------
    sires, dams:
        mappings ``animal -> parent id``.  A sire value may be either an animal
        id or a batch name.  ``None`` or an empty string means "unknown".
        Parents that are not themselves keys are treated as founders.
    batches:
        at most :data:`MAX_BATCHES` ambiguous batches.  Batches do not need to
        be used in the pedigree.
    resolutions:
        mapping ``batch -> bull`` for batches already identified.  A resolved
        batch behaves like a normal bull id in the pedigree and is no longer
        uncertain.  Every resolved bull must be one of the batch's candidates.
    """

    def __init__(
        self,
        sires: Optional[Mapping[AnimalKey, Optional[str]]] = None,
        dams: Optional[Mapping[AnimalKey, Optional[str]]] = None,
        batches: Optional[Iterable[Batch]] = None,
        resolutions: Optional[Mapping[BatchKey, AnimalKey]] = None,
    ) -> None:
        self.sires: Dict[AnimalKey, Optional[str]] = {
            str(animal): _clean_parent(sire) for animal, sire in (sires or {}).items()
        }
        self.dams: Dict[AnimalKey, Optional[str]] = {
            str(animal): _clean_parent(dam) for animal, dam in (dams or {}).items()
        }
        self.batches: Dict[BatchKey, Batch] = {}
        for batch in batches or ():
            if not isinstance(batch, Batch):
                raise PedigreeError("batches must be Batch instances")
            if batch.name in self.batches:
                raise PedigreeError(f"duplicate batch {batch.name!r}")
            self.batches[batch.name] = batch
        if len(self.batches) > MAX_BATCHES:
            raise PedigreeError(f"at most {MAX_BATCHES} ambiguous batches are allowed")

        self.resolutions: Dict[BatchKey, AnimalKey] = {}
        for batch_name, bull in (resolutions or {}).items():
            batch_name, bull = str(batch_name), str(bull)
            if batch_name not in self.batches:
                raise PedigreeError(f"cannot resolve unknown batch {batch_name!r}")
            if bull not in self.batches[batch_name].candidates:
                raise PedigreeError(
                    f"batch {batch_name!r} cannot be resolved to {bull!r}: "
                    "not one of its candidate bulls"
                )
            self.resolutions[batch_name] = bull

        self._animals: Set[AnimalKey] = set()
        self._topo_cache: Dict[
            Tuple[Tuple[BatchKey, AnimalKey], ...], List[AnimalKey]
        ] = {}
        self._validate()

    # ------------------------------------------------------------------ setup
    def _validate(self) -> None:
        declared: Set[AnimalKey] = set(self.sires) | set(self.dams)

        for animal, dam in self.dams.items():
            if animal == dam:
                raise PedigreeError(f"animal {animal!r} is its own dam")
            if dam in self.batches:
                raise PedigreeError(
                    f"dam of {animal!r} is batch {dam!r}; semen batches can "
                    "only be sires"
                )
            if dam:
                declared.add(dam)
        for animal, sire in self.sires.items():
            if animal == sire:
                raise PedigreeError(f"animal {animal!r} is its own sire")
            if sire and sire not in self.batches:
                declared.add(sire)

        collisions = declared & set(self.batches)
        candidates: Set[AnimalKey] = set()
        for batch in self.batches.values():
            candidates.update(batch.candidates)
        collisions |= candidates & set(self.batches)
        if collisions:
            raise PedigreeError(
                "batch names collide with animal ids: " + ", ".join(sorted(collisions))
            )

        # A candidate bull may itself be a descendant (for example a son of the
        # two original bulls), so candidates join the animal universe as normal
        # animals and founders when they have no recorded parents.
        self._animals = declared | candidates

        # Without ambiguous batches the parent graph is fully determined, so a
        # cycle can be reported immediately.  With unresolved batches a cycle
        # may depend on the attribution; the planner discards attributions that
        # produce an impossible (cyclic) pedigree and reports an error only if
        # every attribution is cyclic.
        if not self.used_unresolved_batches():
            for assignment in self.assignment_universe():
                self.order(assignment)

    # ------------------------------------------------------------- structure
    def sire_for(
        self, animal: AnimalKey, assignment: Mapping[BatchKey, AnimalKey]
    ) -> Optional[AnimalKey]:
        ref = self.sires.get(animal)
        if not ref:
            return None
        if ref in self.batches:
            if ref in self.resolutions:
                return self.resolutions[ref]
            if ref in assignment:
                return assignment[ref]
            return self.batches[ref].candidates[0]
        return ref

    def parents(
        self, animal: AnimalKey, assignment: Mapping[BatchKey, AnimalKey]
    ) -> Tuple[Optional[AnimalKey], Optional[AnimalKey]]:
        """Resolved ``(sire, dam)`` for *animal* under an attribution."""
        return self.sire_for(animal, assignment), self.dams.get(animal)

    def animals(self) -> Set[AnimalKey]:
        return set(self._animals)

    def has_animal(self, animal: AnimalKey) -> bool:
        return animal in self._animals

    def is_batch(self, name: str) -> bool:
        return name in self.batches

    def is_resolved(self, name: str) -> bool:
        return name in self.resolutions

    def unresolved_batches(self) -> List[BatchKey]:
        return sorted(name for name in self.batches if name not in self.resolutions)

    def used_unresolved_batches(self) -> List[BatchKey]:
        return sorted(
            {
                sire
                for sire in self.sires.values()
                if sire in self.batches and sire not in self.resolutions
            }
        )

    # -------------------------------------------------------------- ordering
    def order(self, assignment: Mapping[BatchKey, AnimalKey]) -> List[AnimalKey]:
        """Animals ordered parents-before-offspring; raises on cycles."""
        key = tuple(sorted(assignment.items()))
        cached = self._topo_cache.get(key)
        if cached is not None:
            return cached
        state: Dict[AnimalKey, int] = {}
        order: List[AnimalKey] = []
        for root in sorted(self._animals):
            if state.get(root) == 2:
                continue
            stack: List[Tuple[AnimalKey, bool]] = [(root, False)]
            while stack:
                node, expanded = stack.pop()
                if expanded:
                    if state.get(node) != 2:
                        state[node] = 2
                        order.append(node)
                    continue
                status = state.get(node, 0)
                if status == 2:
                    continue
                if status == 1:
                    raise PedigreeError(f"pedigree contains a cycle through {node!r}")
                state[node] = 1
                stack.append((node, True))
                sire, dam = self.parents(node, assignment)
                # Pushed dam-first so the sire is visited first (LIFO).
                for parent in (dam, sire):
                    if parent is None:
                        continue
                    parent_status = state.get(parent, 0)
                    if parent_status == 1:
                        raise PedigreeError(
                            f"pedigree contains a cycle through {parent!r}"
                        )
                    if parent_status == 0:
                        stack.append((parent, False))
        self._topo_cache[key] = order
        return order

    def assignment_universe(self) -> List[Dict[BatchKey, AnimalKey]]:
        """Every distinct attribution of the batches.

        Batches that appear as sires and are still unresolved are enumerated
        independently: ``2 ** k`` attributions with ``k <= 3``.  Unused
        unresolved batches are fixed to their first candidate (they cannot
        influence any result); already-resolved batches appear in every
        attribution with their confirmed bull.
        """
        used = [self.batches[name] for name in self.used_unresolved_batches()]
        used_names = {batch.name for batch in used}
        unused = [
            self.batches[name]
            for name in self.unresolved_batches()
            if name not in used_names
        ]
        fixed: Dict[BatchKey, AnimalKey] = dict(self.resolutions)
        used_sorted = sorted(used, key=lambda batch: batch.name)
        combos: List[Dict[BatchKey, AnimalKey]] = []

        def build(index: int, acc: Dict[BatchKey, AnimalKey]) -> None:
            if index == len(used_sorted):
                full = dict(fixed)
                full.update(acc)
                for batch in unused:
                    full[batch.name] = batch.candidates[0]
                combos.append(full)
                return
            batch = used_sorted[index]
            for bull in batch.candidates:
                acc[batch.name] = bull
                build(index + 1, acc)
            acc.pop(batch.name, None)

        build(0, {})
        return combos


class Kinship:
    """Kinship and inbreeding for one fixed batch attribution.

    Queries are evaluated lazily with an explicit stack, so deep pedigrees do
    not hit Python's recursion limit.  Results are exact
    :class:`fractions.Fraction` values.
    """

    def __init__(
        self,
        pedigree: Pedigree,
        assignment: Optional[Mapping[BatchKey, AnimalKey]] = None,
    ) -> None:
        self.pedigree = pedigree
        if assignment is None:
            universe = pedigree.assignment_universe()
            self.assignment: Dict[BatchKey, AnimalKey] = dict(universe[0])
        else:
            # Fill any unspecified unresolved batches with their first
            # candidate, matching Pedigree.sire_for's default.
            self.assignment = {
                batch.name: batch.candidates[0]
                for batch in pedigree.batches.values()
                if batch.name not in pedigree.resolutions
            }
            self.assignment.update(dict(assignment))
            for batch_name in pedigree.resolutions:
                self.assignment.pop(batch_name, None)
        order = pedigree.order(self.assignment)
        self.rank: Dict[AnimalKey, int] = {
            animal: index for index, animal in enumerate(order)
        }
        self._kin: Dict[Tuple[AnimalKey, AnimalKey], Fraction] = {}
        self._self: Dict[AnimalKey, Fraction] = {}
        self._f: Dict[AnimalKey, Fraction] = {}

    # --------------------------------------------------------------- helpers
    def _parents(
        self, animal: AnimalKey
    ) -> Tuple[Optional[AnimalKey], Optional[AnimalKey]]:
        return self.pedigree.parents(animal, self.assignment)

    def _norm(self, a: AnimalKey, b: AnimalKey) -> Tuple[AnimalKey, AnimalKey]:
        return (a, b) if self.rank[a] <= self.rank[b] else (b, a)

    def _value(self, a: Optional[AnimalKey], b: Optional[AnimalKey]) -> Fraction:
        if a is None or b is None:
            return Fraction(0)
        if a == b:
            return self._self.get(a, Fraction(1, 2))
        return self._kin.get(self._norm(a, b), Fraction(0))

    def _solve(self, root_a: AnimalKey, root_b: AnimalKey) -> None:
        """Populate the memo tables needed for one kinship query."""

        def solved(a: Optional[AnimalKey], b: Optional[AnimalKey]) -> bool:
            if a is None or b is None:
                return True
            if a == b:
                return a in self._self
            return self._norm(a, b) in self._kin

        stack: List[Tuple[AnimalKey, AnimalKey, bool]] = [(root_a, root_b, False)]
        while stack:
            a, b, expanded = stack.pop()
            if solved(a, b):
                continue
            if a == b:
                if a not in self.rank:
                    self._f[a] = Fraction(0)
                    self._self[a] = Fraction(1, 2)
                    continue
                sire, dam = self._parents(a)
                if not expanded:
                    stack.append((a, b, True))
                    if sire is not None and dam is not None:
                        stack.append((sire, dam, False))
                    continue
                inbreeding = self._value(sire, dam)
                self._f[a] = inbreeding
                self._self[a] = (1 + inbreeding) / 2
                continue

            key = self._norm(a, b)
            if a not in self.rank or b not in self.rank:
                self._kin[key] = Fraction(0)
                continue
            if self.rank[a] > self.rank[b]:
                younger, other = a, b
            else:
                younger, other = b, a
            sire, dam = self._parents(younger)
            if not expanded:
                stack.append((a, b, True))
                for parent in (sire, dam):
                    if parent is not None:
                        stack.append((parent, other, False))
                continue
            self._kin[key] = (
                self._value(sire, other) + self._value(dam, other)
            ) / 2

    # ---------------------------------------------------------------- public
    def kinship(self, a: Optional[AnimalKey], b: Optional[AnimalKey]) -> Fraction:
        """Kinship (coancestry) coefficient between two animals."""
        if a is None or b is None:
            return Fraction(0)
        if a == b:
            if a not in self.rank:
                return Fraction(1, 2)
            if a not in self._self:
                self._solve(a, a)
            return self._self[a]
        if a not in self.rank or b not in self.rank:
            return Fraction(0)
        key = self._norm(a, b)
        if key not in self._kin:
            self._solve(a, b)
        return self._kin[key]

    def inbreeding(self, animal: AnimalKey) -> Fraction:
        """Inbreeding coefficient ``F`` of an already-born animal."""
        if animal not in self.rank:
            return Fraction(0)
        if animal not in self._f:
            self._solve(animal, animal)
        return self._f[animal]

    def offspring_inbreeding(self, sire: AnimalKey, dam: AnimalKey) -> Fraction:
        """Expected inbreeding coefficient of a calf from ``sire x dam``."""
        return self.kinship(sire, dam)
