"""Herd-transfer handoff packages.

A conservation farm cannot hand over its whole pedigree when it transfers
animals.  This module turns a full in-house :class:`~app.pedigree.Pedigree`
plus a list of transferred ids into a *handoff package* that contains exactly
the kinship material the receiving farm needs and nothing else.

Privacy rules
-------------
* Only the transferred animals keep their original ids.  Every other animal
  that has to appear (an ancestor shared by two transferred lines, for
  example) is renamed to a fresh opaque placeholder, so no other animal's
  number ever leaves the farm -- this also covers records whose numbers were
  later changed, since only the ids of the transferred animals survive.
* Only the ambiguous semen batches actually used as sires inside the package
  are exported.  Batch labels are kept (the receiver reports findings per
  batch), but the two candidate bulls are referred to by their original
  candidate order: ``1`` and ``2``.  A candidate that is itself part of the
  transferred material is an ordinary package animal and additionally keeps
  its candidate position.

Fidelity rules
--------------
The package is the *ancestor closure* of the exported animals under the
parent graph.  Hence the receiving farm reconstructs exactly the same
kinship coefficients as the full pedigree, for any pair of animals it can
see, under every feasible batch attribution -- including after re-exporting
a subset (even descendants only), because re-export again closes under the
ancestors it already contains.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Dict, List, Mapping, Optional, Sequence, Set, Tuple

from .fractions import fraction_string
from .pedigree import (
    AnimalKey,
    Batch,
    BatchKey,
    Kinship,
    Pedigree,
    PedigreeError,
)
from .planner import _attribution_keys

PACKAGE_KIND = "conservation-herd-transfer"
PACKAGE_VERSION = 1

# Placeholder ids are generated from this stem plus a counter; the stem is
# deliberately not a cattle number and the counter is advanced past any id
# that already exists, so placeholders can never coincide with a real id.
PLACEHOLDER_STEM = "__ancestor_"


class TransferError(ValueError):
    """Raised when a transfer request or handoff package is malformed."""


# --------------------------------------------------------------------------- #
# Package data shapes (plain dicts; the Pydantic layer lives in schemas.py)
# --------------------------------------------------------------------------- #
@dataclass(frozen=True)
class PackageAnimal:
    id: AnimalKey
    sire: Optional[str]   # an animal id, a batch label, or None
    dam: Optional[AnimalKey]


@dataclass(frozen=True)
class PackageBatch:
    name: BatchKey
    # candidate position (1 or 2) -> package animal id of that bull
    candidates: Tuple[AnimalKey, AnimalKey]
    # candidate position (1 or 2) -> animal id, when the batch is settled
    resolution: Optional[AnimalKey] = None


@dataclass
class Package:
    animals: List[PackageAnimal]
    batches: List[PackageBatch]
    exported: List[AnimalKey]
    kind: str = PACKAGE_KIND
    version: int = PACKAGE_VERSION

    def to_dict(self) -> Dict[str, Any]:
        return {
            "kind": self.kind,
            "version": self.version,
            "exported": list(self.exported),
            "animals": [
                {
                    "id": animal.id,
                    "sire": animal.sire,
                    "dam": animal.dam,
                }
                for animal in self.animals
            ],
            "batches": [
                {
                    "name": batch.name,
                    "candidates": [
                        {"ordinal": 1, "animal": batch.candidates[0]},
                        {"ordinal": 2, "animal": batch.candidates[1]},
                    ],
                    "resolution": (
                        None
                        if batch.resolution is None
                        else {
                            "ordinal": (
                                1 if batch.resolution == batch.candidates[0] else 2
                            ),
                            "animal": batch.resolution,
                        }
                    ),
                }
                for batch in self.batches
            ],
        }


@dataclass
class LoadedPackage:
    """A validated package together with its domain pedigree."""

    package: Package
    pedigree: Pedigree
    # batch label -> (position 1 animal, position 2 animal), insertion order
    # of the package's batch list
    candidate_order: Dict[BatchKey, Tuple[AnimalKey, AnimalKey]]


# --------------------------------------------------------------------------- #
# Building a package from a full in-house pedigree
# --------------------------------------------------------------------------- #
def _ancestor_closure(
    pedigree: Pedigree, roots: Sequence[AnimalKey]
) -> Set[AnimalKey]:
    """Every animal that is a root itself or an ancestor (of either sex) of one."""
    closure: Set[AnimalKey] = set()
    stack: List[AnimalKey] = list(roots)
    while stack:
        animal = stack.pop()
        if animal in closure:
            continue
        closure.add(animal)
        # Read the raw parent references: a batch label must stay a label
        # (Pedigree.parents would resolve it to the first candidate bull).
        raw_sire = pedigree.sires.get(animal)
        if raw_sire is not None and not pedigree.is_batch(raw_sire):
            stack.append(raw_sire)
        dam = pedigree.dams.get(animal)
        if dam is not None:
            stack.append(dam)
    return closure


def _mint_placeholder(used: Set[str]) -> str:
    index = 1
    while f"{PLACEHOLDER_STEM}{index}" in used:
        index += 1
    placeholder = f"{PLACEHOLDER_STEM}{index}"
    used.add(placeholder)
    return placeholder


def build_package(
    pedigree: Pedigree,
    exported: Sequence[AnimalKey],
    extra_known: Optional[Set[AnimalKey]] = None,
) -> Tuple[Package, Dict[AnimalKey, AnimalKey]]:
    """Build the handoff package for *exported*.

    Returns the package and the mapping from original animal ids to the ids
    used inside the package (transferred animals map to themselves).

    ``extra_known`` lists ids that count as known animals even when the
    domain pedigree only stores them as bare ids (founder-only entries in a
    package that was itself received, for example).
    """
    requested = [str(animal).strip() for animal in exported]
    if not requested:
        raise TransferError("at least one animal must be transferred")
    if any(not animal for animal in requested):
        raise TransferError("animal ids must be non-empty strings")
    if len(set(requested)) != len(requested):
        raise TransferError("an animal is listed for transfer more than once")
    known = set(pedigree.animals()) | set(extra_known or ())
    unknown = sorted(set(requested) - known)
    if unknown:
        raise TransferError(
            "unknown animals cannot be transferred: " + ", ".join(unknown)
        )
    for animal in requested:
        if pedigree.is_batch(animal):
            raise TransferError(f"{animal!r} is a semen batch, not an animal")

    closure = _ancestor_closure(pedigree, requested)

    # The two candidate bulls of every batch used inside the fragment are
    # part of the kinship material: the receiver must be able to expand the
    # batch to either bull, and a bull's own ancestry may matter.  Including
    # a candidate can pull in more animals, whose sires may reference yet
    # more batches, so expand to a fixpoint.
    included_batches: Set[str] = set()
    while True:
        used_batch_names = {
            sire
            for animal in closure
            for sire in (pedigree.sires.get(animal),)
            if sire in pedigree.batches
        }
        new_batches = used_batch_names - included_batches
        if not new_batches:
            break
        included_batches |= new_batches
        candidate_roots = [
            bull
            for name in new_batches
            for bull in pedigree.batches[name].candidates
        ]
        closure = _ancestor_closure(
            pedigree, list(closure) + candidate_roots
        )
    used_batch_names = included_batches
    candidate_roots = [
        bull
        for name in used_batch_names
        for bull in pedigree.batches[name].candidates
    ]

    real_ids = set(pedigree.animals())
    used_ids = set(real_ids) | set(pedigree.batches)

    id_map: Dict[AnimalKey, AnimalKey] = {}
    # Deterministic placeholder assignment: walk the closure in sorted order.
    for animal in sorted(closure):
        if animal in requested:
            id_map[animal] = animal
        else:
            id_map[animal] = _mint_placeholder(used_ids)

    # Batches that actually sire an animal in the closed fragment; sorted by
    # label so the same pedigree always yields the same package.
    batch_names = sorted(
        {
            sire
            for animal in closure
            for sire in (pedigree.sires.get(animal),)
            if sire in pedigree.batches
        }
    )

    animals: List[PackageAnimal] = []
    for animal in sorted(closure, key=lambda name: id_map[name]):
        # Use the raw sire reference so unresolved batches keep their label.
        raw_sire = pedigree.sires.get(animal)
        dam = pedigree.dams.get(animal)
        sire_ref: Optional[str]
        if raw_sire is None:
            sire_ref = None
        elif raw_sire in pedigree.batches:
            # Batch labels pass through unchanged; they are batch names, not
            # animal numbers, and the receiver needs them to report findings.
            sire_ref = raw_sire
        else:
            sire_ref = id_map[raw_sire]
        animals.append(
            PackageAnimal(
                id=id_map[animal],
                sire=sire_ref,
                dam=None if dam is None else id_map[dam],
            )
        )

    batches: List[PackageBatch] = []
    for name in batch_names:
        batch = pedigree.batches[name]
        candidates = (
            id_map[batch.candidates[0]],
            id_map[batch.candidates[1]],
        )
        if name in pedigree.resolutions:
            resolved_bull = pedigree.resolutions[name]
            resolution = id_map[resolved_bull]
        else:
            resolution = None
        batches.append(
            PackageBatch(name=name, candidates=candidates, resolution=resolution)
        )

    package = Package(
        animals=animals,
        batches=batches,
        exported=list(requested),
    )
    return package, id_map


# --------------------------------------------------------------------------- #
# Loading a package received as JSON
# --------------------------------------------------------------------------- #
def _require_mapping(value: Any, what: str) -> Dict[str, Any]:
    if not isinstance(value, dict):
        raise TransferError(f"{what} must be an object")
    return dict(value)


def _optional_id(value: Any, what: str) -> Optional[str]:
    if value is None:
        return None
    text = str(value).strip()
    if not text:
        return None
    return text


def parse_package(data: Any) -> Package:
    """Parse and validate a handoff package from decoded JSON."""
    root = _require_mapping(data, "handoff package")
    kind = root.get("kind", PACKAGE_KIND)
    if kind != PACKAGE_KIND:
        raise TransferError(
            f"unsupported package kind {kind!r}; expected {PACKAGE_KIND!r}"
        )
    version = root.get("version", 1)
    if version != PACKAGE_VERSION:
        raise TransferError(
            f"unsupported package version {version!r}; expected {PACKAGE_VERSION}"
        )

    raw_animals = root.get("animals")
    if not isinstance(raw_animals, list) or not raw_animals:
        raise TransferError("package must contain a non-empty animals list")

    animals: List[PackageAnimal] = []
    seen: Set[str] = set()
    for index, record in enumerate(raw_animals):
        record = _require_mapping(record, f"animals[{index}]")
        animal_id = _optional_id(record.get("id"), "id")
        if not animal_id:
            raise TransferError(f"animals[{index}] is missing an id")
        if animal_id in seen:
            raise TransferError(f"duplicate animal id {animal_id!r} in package")
        seen.add(animal_id)
        animals.append(
            PackageAnimal(
                id=animal_id,
                sire=_optional_id(record.get("sire"), "sire"),
                dam=_optional_id(record.get("dam"), "dam"),
            )
        )

    raw_batches = root.get("batches", [])
    if not isinstance(raw_batches, list):
        raise TransferError("batches must be a list")

    batches: List[PackageBatch] = []
    batch_names: Set[str] = set()
    for index, record in enumerate(raw_batches):
        record = _require_mapping(record, f"batches[{index}]")
        name = _optional_id(record.get("name"), "name")
        if not name:
            raise TransferError(f"batches[{index}] is missing a name")
        if name in batch_names:
            raise TransferError(f"duplicate batch {name!r} in package")
        if name in seen:
            raise TransferError(
                f"batch name {name!r} collides with an animal id in the package"
            )
        batch_names.add(name)

        raw_candidates = record.get("candidates")
        if not isinstance(raw_candidates, list) or len(raw_candidates) != 2:
            raise TransferError(
                f"batch {name!r} must list exactly two candidate bulls"
            )
        candidate_animals: Dict[int, str] = {}
        for position, entry in enumerate(raw_candidates, start=1):
            if isinstance(entry, dict):
                ordinal = entry.get("ordinal", position)
                animal = _optional_id(entry.get("animal"), "candidate animal")
            else:
                ordinal = position
                animal = _optional_id(entry, "candidate animal")
            try:
                ordinal = int(ordinal)
            except (TypeError, ValueError):
                raise TransferError(
                    f"batch {name!r} candidate ordinal must be 1 or 2"
                ) from None
            if ordinal not in (1, 2) or not animal:
                raise TransferError(
                    f"batch {name!r} candidate ordinal must be 1 or 2"
                )
            if ordinal in candidate_animals:
                raise TransferError(
                    f"batch {name!r} lists candidate position {ordinal} twice"
                )
            candidate_animals[ordinal] = animal
        if candidate_animals[1] == candidate_animals[2]:
            raise TransferError(f"batch {name!r} lists the same bull twice")
        candidates = (candidate_animals[1], candidate_animals[2])

        resolution: Optional[str] = None
        raw_resolution = record.get("resolution")
        if raw_resolution is not None:
            if isinstance(raw_resolution, dict):
                ordinal = raw_resolution.get("ordinal")
                resolved_animal = _optional_id(
                    raw_resolution.get("animal"), "resolution animal"
                )
                try:
                    ordinal = int(ordinal)
                except (TypeError, ValueError):
                    ordinal = -1
                if ordinal not in (1, 2):
                    raise TransferError(
                        f"resolution of batch {name!r} must name ordinal 1 or 2"
                    )
                expected = candidates[ordinal - 1]
                if resolved_animal is not None and resolved_animal != expected:
                    raise TransferError(
                        f"resolution animal of batch {name!r} does not match "
                        f"candidate position {ordinal}"
                    )
                resolution = expected
            else:
                resolution = _optional_id(raw_resolution, "resolution")
                if resolution not in candidates:
                    raise TransferError(
                        f"resolution of batch {name!r} must be one of its "
                        "candidate bulls"
                    )
        batches.append(
            PackageBatch(
                name=name, candidates=candidates, resolution=resolution
            )
        )

    animal_ids = {animal.id for animal in animals}
    unknown_candidates = sorted(
        {
            bull
            for batch in batches
            for bull in batch.candidates
            if bull not in animal_ids
        }
    )
    if unknown_candidates:
        raise TransferError(
            "candidate bull missing from package animals: "
            + ", ".join(unknown_candidates)
        )

    for animal in animals:
        if animal.sire == animal.id or animal.dam == animal.id:
            raise TransferError(
                f"animal {animal.id!r} cannot be its own parent"
            )
        if animal.dam is not None and animal.dam in batch_names:
            raise TransferError(
                f"dam of {animal.id!r} is batch {animal.dam!r}; semen batches "
                "can only be sires"
            )
        if (
            animal.sire is not None
            and animal.sire not in batch_names
            and animal.sire not in animal_ids
        ):
            raise TransferError(
                f"sire {animal.sire!r} of {animal.id!r} is neither a package "
                "animal nor a package batch"
            )
        if animal.dam is not None and animal.dam not in animal_ids:
            raise TransferError(
                f"dam {animal.dam!r} of {animal.id!r} is missing from the package"
            )

    exported = [
        _optional_id(animal, "exported id")
        for animal in root.get("exported", [])
    ]
    exported = [animal for animal in exported if animal]
    if not exported:
        exported = sorted(animal_ids)
    if len(set(exported)) != len(exported):
        raise TransferError("duplicate id in the package's exported list")
    missing = sorted(set(exported) - animal_ids)
    if missing:
        raise TransferError(
            "exported id missing from package animals: " + ", ".join(missing)
        )

    package = Package(
        animals=animals,
        batches=batches,
        exported=exported,
        kind=kind,
        version=version,
    )
    # Building the domain pedigree performs the remaining structural
    # validation (cycles, batch/animal collisions, resolution candidates).
    _build_domain_pedigree(package)
    return package


def _build_domain_pedigree(package: Package) -> Pedigree:
    sires = {
        animal.id: animal.sire
        for animal in package.animals
        if animal.sire is not None
    }
    dams = {
        animal.id: animal.dam
        for animal in package.animals
        if animal.dam is not None
    }
    batches = [
        Batch(batch.name, (batch.candidates[0], batch.candidates[1]))
        for batch in package.batches
    ]
    resolutions = {
        batch.name: batch.resolution
        for batch in package.batches
        if batch.resolution is not None
    }
    try:
        return Pedigree(
            sires=sires, dams=dams, batches=batches, resolutions=resolutions
        )
    except PedigreeError as exc:
        raise TransferError(str(exc)) from exc


def load_package(data: Any) -> LoadedPackage:
    """Parse a package and build its domain pedigree."""
    package = parse_package(data)
    pedigree = _build_domain_pedigree(package)
    candidate_order = {
        batch.name: (batch.candidates[0], batch.candidates[1])
        for batch in package.batches
    }
    return LoadedPackage(
        package=package,
        pedigree=pedigree,
        candidate_order=candidate_order,
    )


# --------------------------------------------------------------------------- #
# Receiver-side updates: supplementary offspring and reported attributions
# --------------------------------------------------------------------------- #
@dataclass(frozen=True)
class AddedAnimal:
    id: AnimalKey
    sire: Optional[str]
    dam: Optional[AnimalKey]


def _normalise_additions(
    loaded: LoadedPackage, additions: Sequence[Any]
) -> List[AddedAnimal]:
    existing = {animal.id for animal in loaded.package.animals}
    batches = set(loaded.candidate_order)
    normalised: List[AddedAnimal] = []
    declared: Set[str] = set()
    for index, record in enumerate(additions):
        if not isinstance(record, dict):
            raise TransferError(
                f"additions[{index}] must be an object with id/sire/dam"
            )
        animal_id = _optional_id(record.get("id"), "id")
        if not animal_id:
            raise TransferError(f"additions[{index}] is missing an id")
        if animal_id in existing or animal_id in declared:
            raise TransferError(
                f"animal {animal_id!r} is already recorded in the package"
            )
        if animal_id in batches:
            raise TransferError(
                f"animal id {animal_id!r} collides with a batch name"
            )
        sire = _optional_id(record.get("sire"), "sire")
        dam = _optional_id(record.get("dam"), "dam")
        if sire == animal_id or dam == animal_id:
            raise TransferError(f"animal {animal_id!r} cannot be its own parent")
        if dam is not None and dam in batches:
            raise TransferError(
                f"dam of {animal_id!r} is a semen batch; batches can only be sires"
            )
        normalised.append(AddedAnimal(id=animal_id, sire=sire, dam=dam))
        declared.add(animal_id)

    # Every parent must already be in the package or be declared in the same
    # batch of additions; multi-generation additions are allowed as long as
    # the whole group is acyclic and parents precede offspring.
    available = existing | declared
    for animal in normalised:
        if (
            animal.sire is not None
            and animal.sire not in batches
            and animal.sire not in available
        ):
            raise TransferError(
                f"sire {animal.sire!r} of {animal.id!r} is not in the package "
                "or in the same batch of additions"
            )
        if animal.dam is not None and animal.dam not in available:
            raise TransferError(
                f"dam {animal.dam!r} of {animal.id!r} is not in the package or "
                "in the same batch of additions"
            )
    _assert_acyclic(loaded, normalised, batches)
    return normalised


def _assert_acyclic(
    loaded: LoadedPackage,
    additions: Sequence[AddedAnimal],
    batches: Set[BatchKey],
) -> None:
    """Reject any animal that would become its own ancestor.

    The domain constructor only checks cycles eagerly when no unresolved
    batch is in play; transfer packages usually carry open batches, so the
    receiver-side merge has to prove acyclicity itself, independently of how
    the batches get attributed later.  Kahn's algorithm keeps this iterative
    so a long ancestor chain cannot hit Python's recursion limit.
    """
    sire_of: Dict[AnimalKey, Optional[str]] = {
        animal.id: animal.sire for animal in loaded.package.animals
    }
    dam_of: Dict[AnimalKey, Optional[AnimalKey]] = {
        animal.id: animal.dam for animal in loaded.package.animals
    }
    for animal in additions:
        sire_of[animal.id] = animal.sire
        dam_of[animal.id] = animal.dam

    nodes = set(sire_of)
    indegree: Dict[AnimalKey, int] = {node: 0 for node in nodes}
    children: Dict[AnimalKey, List[AnimalKey]] = {node: [] for node in nodes}
    for node in nodes:
        for parent in (sire_of.get(node), dam_of.get(node)):
            # Batch sires are external labels, never nodes in the animal graph.
            if parent is None or parent in batches:
                continue
            indegree[node] += 1
            children[parent].append(node)

    queue = [node for node in sorted(nodes) if indegree[node] == 0]
    seen = 0
    while queue:
        node = queue.pop()
        seen += 1
        for child in children[node]:
            indegree[child] -= 1
            if indegree[child] == 0:
                queue.append(child)
    if seen != len(nodes):
        cyclic = sorted(node for node, degree in indegree.items() if degree > 0)
        raise TransferError(
            "animal cannot be its own ancestor; cycle reaches: "
            + ", ".join(cyclic[:5])
        )


def apply_additions(
    loaded: LoadedPackage, additions: Sequence[Any]
) -> LoadedPackage:
    """Return a new package with supplementary offspring recorded.

    Parents must be package animals/batches or animals declared in the same
    request.  The merged material is rejected if it contains a cycle.
    """
    normalised = _normalise_additions(loaded, additions)
    if not normalised:
        return loaded

    package = Package(
        animals=list(loaded.package.animals)
        + [
            PackageAnimal(id=animal.id, sire=animal.sire, dam=animal.dam)
            for animal in normalised
        ],
        batches=list(loaded.package.batches),
        exported=list(loaded.package.exported),
        kind=loaded.package.kind,
        version=loaded.package.version,
    )
    pedigree = _build_domain_pedigree(package)
    return LoadedPackage(
        package=package,
        pedigree=pedigree,
        candidate_order=dict(loaded.candidate_order),
    )


def feasible_attributions(
    loaded: LoadedPackage,
) -> List[Dict[BatchKey, AnimalKey]]:
    """Every still-possible batch attribution that yields an acyclic pedigree.

    Only batches that are used as sires and not yet resolved vary; resolved
    batches and unused batches are fixed.  Entries map the batch label to the
    package animal id of the attributed bull.
    """
    pedigree = loaded.pedigree
    try:
        keys = _attribution_keys(pedigree)
    except PedigreeError as exc:
        raise TransferError(str(exc)) from exc
    used_unresolved = set(pedigree.used_unresolved_batches())
    out: List[Dict[BatchKey, AnimalKey]] = []
    for key in keys:
        attribution = dict(key)
        out.append(
            {
                name: bull
                for name, bull in sorted(attribution.items())
                if name in used_unresolved
            }
        )
    return out


def apply_reports(
    loaded: LoadedPackage,
    reports: Mapping[BatchKey, Any],
) -> LoadedPackage:
    """Apply batch attributions reported by the receiving farm.

    Each report names a batch and the candidate position (1 or 2, or the
    candidate's animal id) that has been established.  The request is
    rejected unless every feasible attribution still open in the package is
    consistent with the reported positions, and a report contradicting an
    earlier resolution is rejected as well.
    """
    if not reports:
        return loaded

    pedigree = loaded.pedigree
    resolved_bull: Dict[BatchKey, AnimalKey] = {}
    for raw_name, raw_value in reports.items():
        name = str(raw_name).strip()
        if name not in loaded.candidate_order:
            raise TransferError(f"unknown batch {name!r} in reported attribution")
        first, second = loaded.candidate_order[name]
        if isinstance(raw_value, dict):
            ordinal = raw_value.get("ordinal")
            animal = _optional_id(raw_value.get("animal"), "candidate animal")
            if ordinal is not None:
                try:
                    ordinal = int(ordinal)
                except (TypeError, ValueError):
                    ordinal = -1
                if ordinal not in (1, 2):
                    raise TransferError(
                        f"reported attribution for batch {name!r} must name "
                        "candidate ordinal 1 or 2"
                    )
                expected = first if ordinal == 1 else second
                if animal is not None and animal != expected:
                    raise TransferError(
                        f"reported animal for batch {name!r} does not match "
                        f"candidate position {ordinal}"
                    )
                bull = expected
            elif animal is not None:
                if animal == first:
                    bull = first
                elif animal == second:
                    bull = second
                else:
                    raise TransferError(
                        f"bull {animal!r} is not a candidate of batch {name!r}"
                    )
            else:
                raise TransferError(
                    f"reported attribution for batch {name!r} must name an "
                    "ordinal (1/2) or a candidate animal"
                )
        else:
            text = _optional_id(raw_value, "attribution")
            if text in ("1", 1):
                bull = first
            elif text in ("2", 2):
                bull = second
            elif text == first:
                bull = first
            elif text == second:
                bull = second
            else:
                raise TransferError(
                    f"reported attribution for batch {name!r} must be candidate "
                    "position 1/2 or one of its candidate bulls"
                )
        if name in pedigree.resolutions and pedigree.resolutions[name] != bull:
            raise TransferError(
                f"batch {name!r} was already resolved to "
                f"{pedigree.resolutions[name]!r}; the report contradicts it"
            )
        resolved_bull[name] = bull

    # A report is only accepted if at least one currently feasible
    # attribution matches every reported position.
    feasible = feasible_attributions(loaded)
    matching = [
        attribution
        for attribution in feasible
        if all(
            attribution.get(name, pedigree.resolutions.get(name)) == bull
            for name, bull in resolved_bull.items()
        )
    ]
    if not matching:
        raise TransferError(
            "no feasible batch attribution matches the reported positions"
        )

    new_resolutions = dict(pedigree.resolutions)
    new_resolutions.update(resolved_bull)
    batches = [
        PackageBatch(
            name=batch.name,
            candidates=batch.candidates,
            resolution=new_resolutions.get(batch.name),
        )
        for batch in loaded.package.batches
    ]
    package = Package(
        animals=list(loaded.package.animals),
        batches=batches,
        exported=list(loaded.package.exported),
        kind=loaded.package.kind,
        version=loaded.package.version,
    )
    new_pedigree = _build_domain_pedigree(package)
    return LoadedPackage(
        package=package,
        pedigree=new_pedigree,
        candidate_order=dict(loaded.candidate_order),
    )


# --------------------------------------------------------------------------- #
# Kinship queries and re-export
# --------------------------------------------------------------------------- #
def _require_known(loaded: LoadedPackage, animal: AnimalKey) -> None:
    # Membership is the package's own animal list, not the domain pedigree's
    # universe: an animal that only ever appears as an id (a transferred
    # founder, say) still exists in the handoff material.
    known = {animal.id for animal in loaded.package.animals}
    if animal not in known:
        raise TransferError(f"unknown animal {animal!r}")


def query_kinship(
    loaded: LoadedPackage,
    pairs: Sequence[Tuple[AnimalKey, AnimalKey]],
) -> Dict[str, Any]:
    """Kinship for every requested pair under every feasible attribution."""
    if not pairs:
        raise TransferError("at least one animal pair must be queried")

    normalised_pairs: List[Tuple[AnimalKey, AnimalKey]] = []
    seen_pairs: Set[Tuple[AnimalKey, AnimalKey]] = set()
    for index, pair in enumerate(pairs):
        if (
            not isinstance(pair, (list, tuple))
            or len(pair) != 2
        ):
            raise TransferError(f"pairs[{index}] must be [animal_a, animal_b]")
        a = str(pair[0]).strip()
        b = str(pair[1]).strip()
        if not a or not b:
            raise TransferError(f"pairs[{index}] contains an empty animal id")
        _require_known(loaded, a)
        _require_known(loaded, b)
        key = tuple(sorted((a, b)))
        if key not in seen_pairs:
            seen_pairs.add(key)
            normalised_pairs.append((a, b))

    pedigree = loaded.pedigree
    used_unresolved = set(pedigree.used_unresolved_batches())
    try:
        attribution_keys = _attribution_keys(pedigree)
    except PedigreeError as exc:
        raise TransferError(str(exc)) from exc
    results = []
    for key in attribution_keys:
        attribution = dict(key)
        ordinal_attribution = {
            name: (
                1
                if attribution[name] == loaded.candidate_order[name][0]
                else 2
            )
            for name in sorted(attribution)
            if name in used_unresolved
        }
        kinship = Kinship(pedigree, attribution)
        coefficients = []
        for a, b in normalised_pairs:
            value = kinship.kinship(a, b)
            coefficients.append(
                {
                    "animals": [a, b],
                    "kinship": fraction_string(value),
                    "numerator": value.numerator,
                    "denominator": value.denominator,
                }
            )
        results.append(
            {
                "attribution": ordinal_attribution,
                "coefficients": coefficients,
            }
        )

    return {
        "feasible_attributions": [row["attribution"] for row in results],
        "results": results,
    }


def reexport(
    loaded: LoadedPackage,
    selected: Sequence[AnimalKey],
) -> Package:
    """Build a new handoff package for *selected* animals from this package."""
    requested = [str(animal).strip() for animal in selected]
    if not requested:
        raise TransferError("at least one animal must be re-exported")
    if any(not animal for animal in requested):
        raise TransferError("animal ids must be non-empty strings")
    if len(set(requested)) != len(requested):
        raise TransferError("an animal is selected more than once")
    package_ids = {animal.id for animal in loaded.package.animals}
    unknown = sorted(set(requested) - package_ids)
    if unknown:
        raise TransferError(
            "unknown animals cannot be re-exported: " + ", ".join(unknown)
        )
    package, _ = build_package(
        loaded.pedigree, requested, extra_known=package_ids
    )
    return package
