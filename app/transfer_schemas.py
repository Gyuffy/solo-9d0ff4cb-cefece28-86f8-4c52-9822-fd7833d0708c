"""Pydantic models for the herd-transfer handoff API."""

from __future__ import annotations

from typing import Any, Dict, List, Optional

from pydantic import BaseModel, ConfigDict, Field, model_validator

from .schemas import _alias_id, _first
from .transfer import PACKAGE_KIND, PACKAGE_VERSION


# --------------------------------------------------------------------------- #
# Package shape (as produced / consumed by the service)
# --------------------------------------------------------------------------- #
class PackageAnimalOut(BaseModel):
    id: str
    sire: Optional[str] = Field(
        default=None, description="sire animal id, semen-batch label, or null"
    )
    dam: Optional[str] = None


class PackageCandidateOut(BaseModel):
    ordinal: int = Field(..., ge=1, le=2, description="candidate position in original order")
    animal: str


class PackageResolutionOut(BaseModel):
    ordinal: int = Field(..., ge=1, le=2)
    animal: str


class PackageBatchOut(BaseModel):
    name: str
    candidates: List[PackageCandidateOut]
    resolution: Optional[PackageResolutionOut] = None


class HandoffPackageOut(BaseModel):
    kind: str = PACKAGE_KIND
    version: int = PACKAGE_VERSION
    exported: List[str] = Field(
        ..., description="the animals this package actually transfers"
    )
    animals: List[PackageAnimalOut]
    batches: List[PackageBatchOut]


# --------------------------------------------------------------------------- #
# Inbound package (a JSON handoff package from another farm)
# --------------------------------------------------------------------------- #
class PackageCandidateIn(BaseModel):
    model_config = ConfigDict(extra="ignore")

    ordinal: Optional[int] = None
    animal: Optional[str] = None

    @model_validator(mode="before")
    @classmethod
    def _coerce(cls, data: Any) -> Any:
        if isinstance(data, str):
            return {"animal": data.strip()}
        if not isinstance(data, dict):
            return data
        out = dict(data)
        animal = _first(out, ("animal", "id", "bull", "candidate"))
        if animal is not None:
            out["animal"] = _alias_id(animal)
        return out


class PackageResolutionIn(BaseModel):
    model_config = ConfigDict(extra="ignore")

    ordinal: Optional[int] = None
    animal: Optional[str] = None

    @model_validator(mode="before")
    @classmethod
    def _coerce(cls, data: Any) -> Any:
        if not isinstance(data, dict):
            return data
        out = dict(data)
        animal = _first(out, ("animal", "id", "bull", "candidate"))
        if animal is not None:
            out["animal"] = _alias_id(animal)
        return out


class PackageBatchIn(BaseModel):
    model_config = ConfigDict(extra="ignore")

    name: str
    candidates: List[PackageCandidateIn]
    resolution: Optional[PackageResolutionIn] = None

    @model_validator(mode="before")
    @classmethod
    def _coerce(cls, data: Any) -> Any:
        if not isinstance(data, dict):
            return data
        out = dict(data)
        name = _first(out, ("name", "id", "batch", "batch_id", "label", "code"))
        if name is not None:
            out["name"] = _alias_id(name)
        candidates = _first(
            out,
            ("candidates", "bulls", "sires", "possible_sires", "options", "fathers"),
        )
        if isinstance(candidates, dict):
            candidates = list(candidates.values())
        if candidates is not None:
            out["candidates"] = candidates
        return out


class PackageAnimalIn(BaseModel):
    model_config = ConfigDict(extra="ignore")

    id: str
    sire: Optional[str] = None
    dam: Optional[str] = None

    @model_validator(mode="before")
    @classmethod
    def _coerce(cls, data: Any) -> Any:
        if not isinstance(data, dict):
            return data
        out = dict(data)
        animal_id = _first(out, ("id", "animal", "name"))
        if animal_id is not None:
            out["id"] = _alias_id(animal_id)
        sire = _first(out, ("sire", "father", "sire_id"))
        dam = _first(out, ("dam", "mother", "dam_id"))
        if sire is not None:
            out["sire"] = _alias_id(sire)
        if dam is not None:
            out["dam"] = _alias_id(dam)
        return out


class HandoffPackageIn(BaseModel):
    """A handoff package as accepted by the receiving-side endpoints."""

    model_config = ConfigDict(extra="ignore")

    kind: Optional[str] = PACKAGE_KIND
    version: Optional[int] = PACKAGE_VERSION
    exported: List[str] = Field(default_factory=list)
    animals: List[PackageAnimalIn]
    batches: List[PackageBatchIn] = Field(default_factory=list)

    @model_validator(mode="before")
    @classmethod
    def _coerce(cls, data: Any) -> Any:
        if not isinstance(data, dict):
            return data
        out = dict(data)
        exported = _first(out, ("exported", "transferred", "animals_transferred"))
        if exported is not None:
            if isinstance(exported, str):
                exported = [exported]
            out["exported"] = [_alias_id(animal) for animal in exported]
        return out

    def to_dict(self) -> Dict[str, Any]:
        return {
            "kind": self.kind,
            "version": self.version,
            "exported": list(self.exported),
            "animals": [
                {"id": animal.id, "sire": animal.sire, "dam": animal.dam}
                for animal in self.animals
            ],
            "batches": [
                {
                    "name": batch.name,
                    "candidates": [
                        {
                            "ordinal": candidate.ordinal,
                            "animal": candidate.animal,
                        }
                        for candidate in batch.candidates
                    ],
                    "resolution": (
                        None
                        if batch.resolution is None
                        else {
                            "ordinal": batch.resolution.ordinal,
                            "animal": batch.resolution.animal,
                        }
                    ),
                }
                for batch in self.batches
            ],
        }


# --------------------------------------------------------------------------- #
# Shared nested inputs
# --------------------------------------------------------------------------- #
class AddedAnimalIn(BaseModel):
    """A descendant the receiving farm records after the transfer."""

    model_config = ConfigDict(extra="ignore")

    id: str
    sire: Optional[str] = Field(
        default=None, description="package animal id or a package batch label"
    )
    dam: Optional[str] = None

    @model_validator(mode="before")
    @classmethod
    def _coerce(cls, data: Any) -> Any:
        if not isinstance(data, dict):
            return data
        out = dict(data)
        animal_id = _first(out, ("id", "animal", "name", "calf", "offspring"))
        if animal_id is not None:
            out["id"] = _alias_id(animal_id)
        sire = _first(out, ("sire", "father", "sire_id"))
        dam = _first(out, ("dam", "mother", "dam_id"))
        if sire is not None:
            out["sire"] = _alias_id(sire)
        if dam is not None:
            out["dam"] = _alias_id(dam)
        return out


class BatchReportIn(BaseModel):
    """One newly established batch attribution: batch -> candidate position."""

    model_config = ConfigDict(extra="ignore")

    batch: str
    ordinal: Optional[int] = Field(default=None, ge=1, le=2)
    animal: Optional[str] = None

    @model_validator(mode="before")
    @classmethod
    def _coerce(cls, data: Any) -> Any:
        if isinstance(data, dict):
            out = dict(data)
            batch = _first(
                out, ("batch", "batch_name", "name", "batch_id", "label", "code")
            )
            if batch is not None:
                out["batch"] = _alias_id(batch)
            animal = _first(out, ("animal", "bull", "candidate", "id"))
            if animal is not None:
                out["animal"] = _alias_id(animal)
            ordinal = _first(out, ("ordinal", "position", "candidate_ordinal", "choice"))
            if ordinal is not None:
                out["ordinal"] = ordinal
            return out
        return data


# --------------------------------------------------------------------------- #
# Requests
# --------------------------------------------------------------------------- #
class TransferRequest(BaseModel):
    """Farm-side request: cut a handoff package out of the full pedigree."""

    model_config = ConfigDict(extra="ignore")

    pedigree: "PedigreeInRef"
    animals: List[str] = Field(..., min_length=1, description="ids of the cattle transferred out")

    @model_validator(mode="before")
    @classmethod
    def _coerce(cls, data: Any) -> Any:
        if not isinstance(data, dict):
            return data
        out = dict(data)

        # The transfer list has its own dedicated names; resolve it first so
        # a pedigree ``animals`` record map (an accepted PedigreeIn alias)
        # cannot be mistaken for the list of transferred cattle.  The raw
        # ``animals`` field is kept aside because a record-map/list shape
        # belongs to the pedigree while a string-id list is the transfer list.
        raw_animals = out.get("animals")
        transferred = _first(
            out,
            (
                "transferred",
                "exported",
                "transfer_animals",
                "selected",
                "ids",
                "animals",
            ),
        )
        if isinstance(transferred, list) and all(
            isinstance(item, str) for item in transferred
        ):
            out["animals"] = [_alias_id(animal) for animal in transferred]
        elif isinstance(transferred, str):
            out["animals"] = [_alias_id(transferred)]

        if "pedigree" not in out:
            flat = {
                key: out[key]
                for key in (
                    "sires",
                    "dams",
                    "batches",
                    "resolutions",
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
                if key in out and isinstance(out[key], (dict, list))
            }
            # A non-id-list ``animals`` value is a pedigree record shape.
            if isinstance(raw_animals, dict) or (
                isinstance(raw_animals, list)
                and any(not isinstance(item, str) for item in raw_animals)
            ):
                flat["animals"] = raw_animals
            if flat:
                out["pedigree"] = flat
        return out

    @model_validator(mode="after")
    def _distinct(self) -> "TransferRequest":
        if len(set(self.animals)) != len(self.animals):
            raise ValueError("an animal is listed for transfer more than once")
        return self

    def to_domain(self):
        return self.pedigree.to_domain(), list(self.animals)


class _PackageBody(BaseModel):
    """Common fields for the two receiving-side requests."""

    model_config = ConfigDict(extra="ignore")

    package: HandoffPackageIn
    additions: List[AddedAnimalIn] = Field(
        default_factory=list,
        description="descendants recorded at the receiving farm; their parents "
        "must be in the package or in this same list",
    )
    reports: List[BatchReportIn] = Field(
        default_factory=list,
        description="newly established batch attributions, by batch and ordinal",
    )

    @model_validator(mode="before")
    @classmethod
    def _coerce(cls, data: Any) -> Any:
        if not isinstance(data, dict):
            return data
        out = dict(data)
        package = _first(
            out,
            (
                "package",
                "handoff",
                "handoff_package",
                "transfer_package",
                "data",
            ),
        )
        if package is None:
            # Accept the package fields at the top level as well.
            if "animals" in out and isinstance(out["animals"], list):
                package = {
                    key: out[key]
                    for key in (
                        "kind",
                        "version",
                        "exported",
                        "animals",
                        "batches",
                    )
                    if key in out
                }
        if package is not None:
            out["package"] = package
        additions = _first(
            out,
            (
                "additions",
                "descendants",
                "offspring",
                "new_animals",
                "records",
            ),
        )
        if additions is not None:
            out["additions"] = additions
        reports = _first(
            out,
            (
                "reports",
                "attributions",
                "resolutions",
                "reported",
                "confirmed",
            ),
        )
        if isinstance(reports, dict):
            reports = [
                {"batch": name, **(value if isinstance(value, dict) else {"ordinal": value})}
                for name, value in reports.items()
            ]
        if reports is not None:
            out["reports"] = reports
        return out


class KinshipRequest(_PackageBody):
    pairs: List[List[str]] = Field(
        ..., min_length=1, description="animal pairs whose kinship is queried"
    )

    @model_validator(mode="after")
    def _no_duplicate_reports(self) -> "KinshipRequest":
        names = [report.batch for report in self.reports]
        if len(set(names)) != len(names):
            raise ValueError("a batch is reported more than once in the request")
        return self

    @model_validator(mode="before")
    @classmethod
    def _coerce_pairs(cls, data: Any) -> Any:
        data = super()._coerce(data)
        if not isinstance(data, dict):
            return data
        out = dict(data)
        pairs = _first(out, ("pairs", "queries", "kinship_pairs", "pair_list"))
        if pairs is None:
            a_list = _first(out, ("animal_a", "a"))
            b_list = _first(out, ("animal_b", "b"))
            if isinstance(a_list, list) and isinstance(b_list, list):
                pairs = list(zip(a_list, b_list))
            elif isinstance(a_list, str) and isinstance(b_list, str):
                pairs = [[a_list, b_list]]
        if pairs is None:
            raise ValueError("at least one animal pair must be queried")
        normalised = []
        for index, pair in enumerate(pairs):
            if isinstance(pair, dict):
                a = _first(pair, ("a", "animal_a", "first", "animal"))
                b = _first(pair, ("b", "animal_b", "second", "other"))
                if a is None or b is None:
                    raise ValueError(f"pairs[{index}] must name two animals")
                normalised.append([_alias_id(a), _alias_id(b)])
            elif isinstance(pair, (list, tuple)) and len(pair) == 2:
                normalised.append([_alias_id(pair[0]), _alias_id(pair[1])])
            else:
                raise ValueError(f"pairs[{index}] must be [animal_a, animal_b]")
        out["pairs"] = normalised
        return out


class ReexportRequest(_PackageBody):
    animals: List[str] = Field(..., min_length=1, description="animals to transfer onward")

    @model_validator(mode="before")
    @classmethod
    def _coerce_animals(cls, data: Any) -> Any:
        data = super()._coerce(data)
        if not isinstance(data, dict):
            return data
        out = dict(data)
        selected = _first(
            out,
            ("animals", "selected", "transferred", "exported", "ids"),
        )
        if isinstance(selected, str):
            selected = [selected]
        if selected is None:
            raise ValueError("at least one animal must be re-exported")
        out["animals"] = [_alias_id(animal) for animal in selected]
        return out

    @model_validator(mode="after")
    def _distinct(self) -> "ReexportRequest":
        if len(set(self.animals)) != len(self.animals):
            raise ValueError("an animal is selected more than once")
        names = [report.batch for report in self.reports]
        if len(set(names)) != len(names):
            raise ValueError("a batch is reported more than once in the request")
        return self


# --------------------------------------------------------------------------- #
# Responses
# --------------------------------------------------------------------------- #
class KinshipCoefficientOut(BaseModel):
    animals: List[str]
    kinship: str = Field(..., description="reduced fraction, e.g. '1/8', '0'")
    numerator: int
    denominator: int


class AttributionResultOut(BaseModel):
    attribution: Dict[str, int] = Field(
        ...,
        description="batch label -> candidate ordinal (1 or 2); only still-open "
        "batches appear",
    )
    coefficients: List[KinshipCoefficientOut]


class KinshipResponse(BaseModel):
    feasible_attributions: List[Dict[str, int]]
    results: List[AttributionResultOut]


# Forward reference: the mating schemas define PedigreeIn; wire it in lazily
# to avoid an import cycle at module import time.
from .schemas import PedigreeIn as PedigreeInRef  # noqa: E402

TransferRequest.model_rebuild()
