"""Pydantic request/response models for the mating API."""

from __future__ import annotations

from typing import Any, Dict, List, Optional

from pydantic import BaseModel, ConfigDict, Field, model_validator

from .pedigree import MAX_BATCHES, Batch, Pedigree
from .planner import MAX_BULLS, MAX_DAMS, Bull, PlanningInput


def _alias_id(value: Any) -> str:
    """Accept ``"A1"``, ``{"id": "A1"}`` or ``["A1"]`` as an identifier."""
    if isinstance(value, str):
        return value.strip()
    if isinstance(value, dict):
        for key in ("id", "animal", "name", "dam", "cow", "bull"):
            if value.get(key) is not None:
                return str(value[key]).strip()
    if isinstance(value, (list, tuple)) and value:
        return _alias_id(value[0])
    return str(value).strip()


def _first(data: Dict[str, Any], keys: tuple[str, ...]) -> Any:
    for key in keys:
        if data.get(key) is not None:
            return data[key]
    return None


class BatchIn(BaseModel):
    """An ambiguous semen batch: exactly one of two candidate bulls.

    Every calf conceived with this batch has the same sire.
    """

    model_config = ConfigDict(extra="ignore")

    name: str = Field(..., min_length=1, description="batch / label id")
    candidates: List[str] = Field(
        ...,
        min_length=2,
        max_length=2,
        description="the two bulls the batch may have come from",
    )

    @model_validator(mode="before")
    @classmethod
    def _coerce(cls, data: Any) -> Any:
        if not isinstance(data, dict):
            return data
        out = dict(data)
        name = _first(out, ("name", "id", "batch", "batch_id", "label", "code"))
        candidates = _first(
            out,
            ("candidates", "bulls", "sires", "possible_sires", "options", "fathers"),
        )
        if name is not None:
            out["name"] = _alias_id(name)
        if isinstance(candidates, dict):
            candidates = list(candidates)
        if candidates is not None:
            out["candidates"] = [_alias_id(candidate) for candidate in candidates]
        return out

    @model_validator(mode="after")
    def _distinct(self) -> "BatchIn":
        if self.candidates[0] == self.candidates[1]:
            raise ValueError(f"batch {self.name!r} lists the same bull twice")
        return self

    def to_domain(self) -> Batch:
        return Batch(self.name, (self.candidates[0], self.candidates[1]))


class PedigreeIn(BaseModel):
    """Herd pedigree.

    ``sires`` / ``dams`` map an animal id to its parent.  A sire may be a bull
    id or a batch name; ``null`` / a missing key means "unknown parent".  The
    first generation is unrelated and non-inbred by assumption.

    ``animals`` is an alternative to the two maps: either a mapping
    ``id -> {sire, dam}`` or a list of ``{id, sire, dam}`` records.
    """

    model_config = ConfigDict(extra="ignore")

    sires: Dict[str, str] = Field(
        default_factory=dict, description="animal -> sire id or batch name"
    )
    dams: Dict[str, str] = Field(
        default_factory=dict, description="animal -> dam id"
    )
    batches: List[BatchIn] = Field(
        default_factory=list, max_length=MAX_BATCHES, description="ambiguous batches"
    )
    resolutions: Dict[str, str] = Field(
        default_factory=dict,
        description="batches already identified: batch -> bull",
    )

    @model_validator(mode="before")
    @classmethod
    def _coerce(cls, data: Any) -> Any:
        if not isinstance(data, dict):
            return data
        out = dict(data)

        sires = _first(out, ("sires", "fathers", "sire_map", "father_map", "sire"))
        dams = _first(out, ("dams", "mothers", "dam_map", "mother_map", "dam"))
        if sires is not None:
            out["sires"] = sires
        if dams is not None:
            out["dams"] = dams

        batches = _first(
            out,
            (
                "batches",
                "pending_batches",
                "batches_to_verify",
                "unresolved_batches",
                "ambiguous_batches",
                "verify",
            ),
        )
        if isinstance(batches, dict):
            batches = [
                {"name": name, "candidates": candidates}
                for name, candidates in batches.items()
            ]
        if batches is not None:
            out["batches"] = batches

        resolutions = _first(
            out, ("resolutions", "resolved", "resolved_batches", "confirmed")
        )
        if resolutions is not None:
            out["resolutions"] = resolutions

        animals = out.pop("animals", None)
        if animals is not None:
            sire_map = dict(out.get("sires") or {})
            dam_map = dict(out.get("dams") or {})
            if isinstance(animals, dict):
                records = ((str(key), value) for key, value in animals.items())
            elif isinstance(animals, (list, tuple)):
                records = ((_alias_id(value), value) for value in animals if isinstance(value, dict))
            else:
                raise ValueError("animals must be a mapping or a list of records")
            for animal_id, record in records:
                if not isinstance(record, dict):
                    continue
                sire = _first(record, ("sire", "father", "sire_id"))
                dam = _first(record, ("dam", "mother", "dam_id"))
                parents = record.get("parents")
                if isinstance(parents, (list, tuple)) and len(parents) == 2:
                    sire = parents[0] if sire is None else sire
                    dam = parents[1] if dam is None else dam
                if sire is not None:
                    sire_map[animal_id] = _alias_id(sire)
                if dam is not None:
                    dam_map[animal_id] = _alias_id(dam)
            out["sires"] = sire_map
            out["dams"] = dam_map
        return out

    @model_validator(mode="after")
    def _clean(self) -> "PedigreeIn":
        # The domain model treats unknown parents as absent, not empty.
        self.sires = {
            str(animal): str(sire).strip()
            for animal, sire in self.sires.items()
            if sire is not None and str(sire).strip()
        }
        self.dams = {
            str(animal): str(dam).strip()
            for animal, dam in self.dams.items()
            if dam is not None and str(dam).strip()
        }
        names = [batch.name for batch in self.batches]
        if len(names) != len(set(names)):
            raise ValueError("duplicate batch names")
        return self

    def to_domain(self) -> Pedigree:
        return Pedigree(
            sires=self.sires,
            dams=self.dams,
            batches=[batch.to_domain() for batch in self.batches],
            resolutions=self.resolutions,
        )


class BullIn(BaseModel):
    model_config = ConfigDict(extra="ignore")

    id: str = Field(..., min_length=1)
    capacity: int = Field(..., ge=0, description="dams this bull may serve this round")


class CommitIn(BaseModel):
    """A pairing that has already been carried out."""

    model_config = ConfigDict(extra="ignore")

    dam: str = Field(..., min_length=1)
    bull: str = Field(..., min_length=1)


class PlanRequest(BaseModel):
    """One round of mating: a shared bull slate, capacities and dams."""

    model_config = ConfigDict(extra="ignore")

    pedigree: PedigreeIn
    dams: List[str] = Field(
        default_factory=list,
        max_length=MAX_DAMS,
        description="dams to mate this round",
    )
    bulls: List[BullIn] = Field(
        default_factory=list,
        max_length=MAX_BULLS,
        description="candidate bulls and their capacities",
    )
    committed: List[CommitIn] = Field(
        default_factory=list,
        description="pairings already performed; they keep their bull slot and "
        "stay in the round total",
    )
    resolution: Dict[str, str] = Field(
        default_factory=dict,
        description="newly confirmed batch -> bull (optional)",
    )

    @model_validator(mode="before")
    @classmethod
    def _coerce(cls, data: Any) -> Any:
        if not isinstance(data, dict):
            return data
        out = dict(data)

        # Allow a flat payload instead of a nested pedigree.  In a flat payload
        # the pedigree's ``dams`` map and the round's ``dams`` list share a key
        # name, so only mappings are pulled into the pedigree here; a list is
        # the list of dams to mate and is handled below.
        if "pedigree" not in out:
            flat = {
                key: out[key]
                for key in (
                    "sires",
                    "dams",
                    "batches",
                    "resolutions",
                    "animals",
                    "sire",
                    "dam",
                    "sire_map",
                    "dam_map",
                    "fathers",
                    "mothers",
                    "pending_batches",
                    "batches_to_verify",
                    "unresolved_batches",
                    "ambiguous_batches",
                    "resolved",
                    "resolved_batches",
                    "confirmed",
                )
                if key in out
            }
            for parent_key in ("sires", "dams"):
                if parent_key in flat and not isinstance(flat[parent_key], dict):
                    flat.pop(parent_key)
            if "sire_map" in out and "sires" not in flat:
                flat["sires"] = out["sire_map"]
            if "dam_map" in out and "dams" not in flat:
                flat["dams"] = out["dam_map"]
            if not isinstance(flat.get("dam"), dict):
                flat.pop("dam", None)
            if not isinstance(flat.get("sire"), dict):
                flat.pop("sire", None)
            if flat:
                out["pedigree"] = flat
        pedigree = out.get("pedigree")
        if isinstance(pedigree, dict):
            pedigree = dict(pedigree)
            if "batches" not in pedigree:
                batches = _first(
                    out,
                    (
                        "pending_batches",
                        "batches_to_verify",
                        "unresolved_batches",
                        "ambiguous_batches",
                        "verify",
                    ),
                )
                if batches is not None:
                    pedigree["batches"] = batches
            if "resolutions" not in pedigree:
                resolutions = _first(
                    out, ("resolutions", "resolved", "resolved_batches", "confirmed")
                )
                if resolutions is not None:
                    pedigree["resolutions"] = resolutions
            out["pedigree"] = pedigree

        dams = _first(
            out, ("dams", "cows", "mothers", "females", "dams_to_mate", "animals_to_mate")
        )
        if dams is not None:
            out["dams"] = [_alias_id(dam) for dam in dams]

        capacities = _first(
            out, ("capacities", "quotas", "slots", "bull_capacities", "limits")
        )
        # "sires" is deliberately not a bull-list alias: at the top level it
        # means the pedigree's sire map.
        bulls = _first(out, ("bulls", "candidates", "studs"))
        if bulls is None and isinstance(capacities, dict):
            bulls = capacities
        if isinstance(bulls, dict):
            bulls = [
                {"id": name, "capacity": capacity}
                for name, capacity in bulls.items()
            ]
        elif isinstance(bulls, (list, tuple)):
            normalized = []
            for bull in bulls:
                if isinstance(bull, str):
                    normalized.append({"id": _alias_id(bull)})
                elif isinstance(bull, dict):
                    record = dict(bull)
                    identifier = _first(record, ("id", "bull", "name", "sire"))
                    capacity = _first(
                        record, ("capacity", "slots", "quota", "count", "max", "limit")
                    )
                    if identifier is not None:
                        record["id"] = _alias_id(identifier)
                    if capacity is not None:
                        record["capacity"] = capacity
                    normalized.append(record)
                else:
                    normalized.append(bull)
            bulls = normalized
        if bulls is not None:
            if isinstance(bulls, list):
                default_capacity = len(out.get("dams") or [])
                for bull in bulls:
                    if isinstance(bull, dict) and "capacity" not in bull:
                        bull["capacity"] = default_capacity
            out["bulls"] = bulls
        if isinstance(capacities, dict):
            for bull in out.get("bulls") or []:
                if isinstance(bull, dict) and bull.get("id") in capacities:
                    bull["capacity"] = capacities[bull["id"]]

        committed = _first(
            out,
            ("committed", "fixed", "already_mated", "done", "completed", "performed"),
        )
        if committed is not None:
            out["committed"] = cls._coerce_committed(committed)

        resolution = _first(
            out, ("resolution", "batch_resolution", "attributions", "resolved_batches")
        )
        if resolution is not None:
            out["resolution"] = {str(k): _alias_id(v) for k, v in resolution.items()}
        return out

    @staticmethod
    def _coerce_committed(value: Any) -> List[Dict[str, str]]:
        pairs: List[Dict[str, str]] = []
        if isinstance(value, dict):
            return [
                {"dam": str(dam), "bull": _alias_id(bull)}
                for dam, bull in value.items()
            ]
        if not isinstance(value, (list, tuple)):
            raise ValueError("committed pairings must be a mapping or a list")
        for item in value:
            if isinstance(item, dict):
                dam = _first(item, ("dam", "cow", "mother", "female", "id"))
                bull = _first(item, ("bull", "sire", "father", "to"))
                if dam is None or bull is None:
                    raise ValueError(
                        'each committed pairing needs a dam and a bull, e.g. '
                        '{"dam": "D1", "bull": "B1"}'
                    )
                pairs.append({"dam": _alias_id(dam), "bull": _alias_id(bull)})
            elif isinstance(item, (list, tuple)) and len(item) == 2:
                pairs.append({"dam": _alias_id(item[0]), "bull": _alias_id(item[1])})
            else:
                raise ValueError(f"cannot read committed pairing {item!r}")
        return pairs

    @model_validator(mode="after")
    def _consistent(self) -> "PlanRequest":
        if len(self.dams) != len(set(self.dams)):
            raise ValueError("duplicate dam in request")
        ids = [bull.id for bull in self.bulls]
        if len(ids) != len(set(ids)):
            raise ValueError("duplicate bull in request")
        committed_dams = [commit.dam for commit in self.committed]
        if len(committed_dams) != len(set(committed_dams)):
            raise ValueError("a dam is committed more than once")

        known = {batch.name for batch in self.pedigree.batches}
        for batch_name, bull in self.resolution.items():
            if batch_name not in known:
                raise ValueError(f"cannot resolve unknown batch {batch_name!r}")
            candidates = next(
                batch.candidates
                for batch in self.pedigree.batches
                if batch.name == batch_name
            )
            if bull not in candidates:
                raise ValueError(
                    f"batch {batch_name!r} cannot be resolved to {bull!r}: not a "
                    "candidate"
                )
            self.pedigree.resolutions[batch_name] = bull

        # Committed pairings are part of the round even if the caller listed
        # only the still-open dams; append them in request order.
        extra = [dam for dam in committed_dams if dam not in set(self.dams)]
        if extra:
            self.dams = list(self.dams) + extra
            if len(self.dams) > MAX_DAMS:
                raise ValueError(
                    f"committed dams push the round beyond {MAX_DAMS} dams"
                )

        for commit in self.committed:
            if commit.bull not in set(ids):
                raise ValueError(
                    f"committed pairing for {commit.dam!r} uses bull "
                    f"{commit.bull!r}, which is not a designated candidate"
                )
            if commit.dam == commit.bull:
                raise ValueError(f"bull {commit.bull!r} cannot be mated to itself")
        return self

    def to_domain(self) -> PlanningInput:
        return PlanningInput(
            pedigree=self.pedigree.to_domain(),
            dams=list(self.dams),
            bulls=[Bull(bull.id, bull.capacity) for bull in self.bulls],
            fixed={commit.dam: commit.bull for commit in self.committed},
        )


class ResolveBatchRequest(PlanRequest):
    """Same payload as :class:`PlanRequest`; used by ``/plan/resolved``."""


class FractionPartsOut(BaseModel):
    numerator: int
    denominator: int
    fraction: str = Field(default="", description="reduced form, e.g. '1/8'")
    decimal: str = Field(default="", description="decimal if terminating, else ~12dp")


class PairingOut(BaseModel):
    dam: str
    bull: str
    expected_inbreeding: Optional[FractionPartsOut] = Field(
        default=None, description="calf F under the worst-case attribution"
    )
    expected_inbreeding_min: Optional[FractionPartsOut] = None
    expected_inbreeding_max: Optional[FractionPartsOut] = None


class AttributionTotalOut(BaseModel):
    resolution: Dict[str, str]
    total: str
    total_decimal: str


class PlanResponse(BaseModel):
    feasible: bool = True
    pairings: List[PairingOut]
    mating_table: Dict[str, str] = Field(
        default_factory=dict, description="same pairings as a dam -> bull map"
    )
    worst_case_total: str = Field(
        ..., description="exact reduced fraction, e.g. '1/8', '0'"
    )
    worst_case_total_fraction: str = Field(
        ..., description="same exact fraction, explicit alias of worst_case_total"
    )
    worst_case_total_decimal: str
    worst_case_total_parts: FractionPartsOut
    expected_inbreeding_sum: str = Field(
        ..., description="alias of worst_case_total: sum over the round"
    )
    worst_case_resolution: Dict[str, str] = Field(
        default_factory=dict,
        description="batch attribution that attains the worst-case total",
    )
    attribution_totals: List[AttributionTotalOut] = Field(
        default_factory=list,
        description="round total under every possible batch attribution",
    )
    committed: List[PairingOut] = Field(
        default_factory=list,
        description="pairings carried over from an earlier round",
    )


class InfeasibleResponse(BaseModel):
    feasible: bool = False
    detail: str
    pairings: List[PairingOut] = Field(default_factory=list)


class HealthResponse(BaseModel):
    status: str
    version: str
