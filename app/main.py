"""FastAPI application: inbreeding-aware mating planner for a conservation farm."""

from __future__ import annotations

from typing import List

from fastapi import APIRouter, FastAPI, HTTPException, Query
from fastapi.responses import JSONResponse

from . import __version__
from .fractions import fraction_decimal, fraction_parts, fraction_string
from .pedigree import Kinship, PedigreeError
from .planner import (
    InfeasiblePlan,
    PlanError,
    PlanningInput,
    Table,
    attribution_keys,
    plan_mating,
)
from .schemas import (
    AttributionTotalOut,
    FractionPartsOut,
    HealthResponse,
    InfeasibleResponse,
    PairingOut,
    PlanRequest,
    PlanResponse,
    ResolveBatchRequest,
)
from .transfer import (
    TransferError,
    apply_additions,
    apply_reports,
    build_package,
    load_package,
    query_kinship,
    reexport,
)
from .transfer_schemas import (
    HandoffPackageOut,
    KinshipRequest,
    KinshipResponse,
    ReexportRequest,
    TransferRequest,
)

app = FastAPI(
    title="Conservation Farm Mating Planner",
    version=__version__,
    description=(
        "Exact inbreeding-aware mating plans with ambiguous semen-batch "
        "attribution, per-bull capacity limits, worst-case round totals and "
        "re-planning around already-performed pairings."
    ),
)


def _pairing_rows(table: Table, plan: PlanningInput) -> List[PairingOut]:
    """Pairings with per-dam expected inbreeding under the worst attribution."""
    kinship = Kinship(plan.pedigree, table.worst_case)
    rows: List[PairingOut] = []
    for dam in sorted(table.assignment):
        bull = table.assignment[dam]
        values = [
            Kinship(plan.pedigree, dict(key)).offspring_inbreeding(bull, dam)
            for key in attribution_keys(plan.pedigree)
        ]
        rows.append(
            PairingOut(
                dam=dam,
                bull=bull,
                expected_inbreeding=_fraction(kinship.offspring_inbreeding(bull, dam)),
                expected_inbreeding_min=_fraction(min(values)),
                expected_inbreeding_max=_fraction(max(values)),
            )
        )
    return rows


def _fraction(value) -> FractionPartsOut:
    return FractionPartsOut(
        **fraction_parts(value),
        fraction=fraction_string(value),
        decimal=fraction_decimal(value),
    )


def _response(table: Table, plan: PlanningInput) -> PlanResponse:
    exact = fraction_string(table.total)
    parts = fraction_parts(table.total)
    return PlanResponse(
        feasible=True,
        pairings=_pairing_rows(table, plan),
        mating_table={
            dam: table.assignment[dam] for dam in sorted(table.assignment)
        },
        worst_case_total=exact,
        worst_case_total_fraction=exact,
        worst_case_total_decimal=fraction_decimal(table.total),
        worst_case_total_parts=FractionPartsOut(
            **parts, fraction=exact, decimal=fraction_decimal(table.total)
        ),
        expected_inbreeding_sum=exact,
        worst_case_resolution=dict(sorted(table.worst_case.items())),
        attribution_totals=[
            AttributionTotalOut(
                resolution=dict(sorted(attribution)),
                total=fraction_string(total),
                total_decimal=fraction_decimal(total),
            )
            for attribution, total in table.per_attribution
        ],
        committed=[
            PairingOut(dam=dam, bull=bull)
            for dam, bull in sorted(plan.fixed.items())
        ],
    )


def _run(request: PlanRequest, soft_errors: bool = False) -> PlanResponse:
    plan = request.to_domain()
    try:
        table = plan_mating(plan)
    except InfeasiblePlan as exc:
        if soft_errors:
            return JSONResponse(  # type: ignore[return-value]
                status_code=200,
                content=InfeasibleResponse(detail=str(exc)).model_dump(),
            )
        raise HTTPException(status_code=409, detail=str(exc)) from exc
    except (PlanError, PedigreeError) as exc:
        raise HTTPException(status_code=422, detail=str(exc)) from exc
    return _response(table, plan)


router = APIRouter(tags=["mating"])


@router.post(
    "/plan",
    response_model=PlanResponse,
    responses={
        409: {"model": InfeasibleResponse, "description": "insufficient capacity"},
        422: {"description": "invalid input"},
    },
)
def plan(
    request: PlanRequest,
    soft_errors: bool = Query(
        False,
        description="if set, an unfulfillable round answers 200 with "
        "feasible=false instead of 409",
    ),
) -> PlanResponse:
    """Plan one round of matings.

    Returns each dam's pairing and the worst-case total expected offspring
    inbreeding coefficient for the round as an exact fraction.  Among all
    capacity-feasible tables the one with the lowest worst case wins.
    """
    return _run(request, soft_errors=soft_errors)


@router.post(
    "/plan/resolved",
    response_model=PlanResponse,
    responses={
        409: {"model": InfeasibleResponse, "description": "insufficient capacity"},
        422: {"description": "invalid input"},
    },
)
def plan_after_resolution(
    request: ResolveBatchRequest,
    soft_errors: bool = Query(False),
) -> PlanResponse:
    """Re-plan the original table after a batch has been identified.

    Pairings already performed are passed in ``committed``: they keep their
    bull and slot and remain in the round total, while the other dams are
    planned against the updated pedigree.
    """
    return _run(request, soft_errors=soft_errors)


# The same operations under the names used by some front-ends.
@app.post(
    "/mate",
    response_model=PlanResponse,
    include_in_schema=False,
    responses={409: {"model": InfeasibleResponse}},
)
def mate_compat(
    request: PlanRequest,
    soft_errors: bool = Query(False),
) -> PlanResponse:
    return _run(request, soft_errors=soft_errors)


@app.post(
    "/plan/resolve",
    response_model=PlanResponse,
    include_in_schema=False,
    responses={409: {"model": InfeasibleResponse}},
)
def resolve_compat(
    request: ResolveBatchRequest,
    soft_errors: bool = Query(False),
) -> PlanResponse:
    return _run(request, soft_errors=soft_errors)


app.include_router(router)
app.include_router(router, prefix="/api")
app.include_router(router, prefix="/mating")


# --------------------------------------------------------------------------- #
# Herd-transfer handoff API
# --------------------------------------------------------------------------- #
transfer_router = APIRouter(tags=["herd-transfer"])


def _updated_loaded(request) -> "object":
    """Parse the package, fold in additions and reported attributions."""
    loaded = load_package(request.package.to_dict())
    loaded = apply_additions(
        loaded, [addition.model_dump() for addition in request.additions]
    )
    reports = {}
    for report in request.reports:
        if report.ordinal is None and not report.animal:
            raise HTTPException(
                status_code=422,
                detail=(
                    f"reported attribution for batch {report.batch!r} must name "
                    "candidate ordinal 1/2 or a candidate animal"
                ),
            )
        value: dict = {}
        if report.ordinal is not None:
            value["ordinal"] = report.ordinal
        if report.animal is not None:
            value["animal"] = report.animal
        reports[report.batch] = value
    loaded = apply_reports(loaded, reports)
    return loaded


@transfer_router.post(
    "/transfer/export",
    response_model=HandoffPackageOut,
    responses={422: {"description": "unknown animal or malformed pedigree"}},
)
def export_package(request: TransferRequest) -> HandoffPackageOut:
    """Cut a JSON handoff package for the transferred cattle.

    Only the transferred animals keep their numbers; every other required
    ancestor is renamed to an opaque placeholder.  Ambiguous semen batches
    keep their labels, but their two candidate bulls are referenced by their
    original candidate order (ordinal 1 and 2).
    """
    try:
        pedigree, animals = request.to_domain()
        package, _ = build_package(pedigree, animals)
    except (TransferError, PedigreeError) as exc:
        raise HTTPException(status_code=422, detail=str(exc)) from exc
    return HandoffPackageOut(**package.to_dict())


@transfer_router.post(
    "/transfer/kinship",
    response_model=KinshipResponse,
    responses={422: {"description": "invalid package, report or animal pair"}},
)
def transfer_kinship(request: KinshipRequest) -> KinshipResponse:
    """Kinship of arbitrary pairs on a fresh instance, from one handoff package.

    Lists every feasible batch-attribution combination and, for each one, the
    exact kinship coefficient (reduced fraction) of every requested pair.
    Supplementary descendants and newly established batch attributions may be
    reported in the same request; a report matching no feasible combination is
    rejected.
    """
    try:
        loaded = _updated_loaded(request)
        body = query_kinship(loaded, [tuple(pair) for pair in request.pairs])
    except (TransferError, PedigreeError) as exc:
        raise HTTPException(status_code=422, detail=str(exc)) from exc
    return KinshipResponse(**body)


@transfer_router.post(
    "/transfer/reexport",
    response_model=HandoffPackageOut,
    responses={422: {"description": "invalid package, report or selection"}},
)
def transfer_reexport(request: ReexportRequest) -> HandoffPackageOut:
    """Package any subset of the imported animals (and added descendants).

    The new package preserves previously established attributions and carries
    enough ancestor material that the next farm sees exactly the same feasible
    combinations and coefficients as under the full original pedigree.
    """
    try:
        loaded = _updated_loaded(request)
        package = reexport(loaded, request.animals)
    except (TransferError, PedigreeError) as exc:
        raise HTTPException(status_code=422, detail=str(exc)) from exc
    return HandoffPackageOut(**package.to_dict())


app.include_router(transfer_router)
app.include_router(transfer_router, prefix="/api")


@app.get("/health", response_model=HealthResponse, tags=["ops"])
def health() -> HealthResponse:
    return HealthResponse(status="ok", version=__version__)


@app.get("/", include_in_schema=False)
def root() -> JSONResponse:
    return JSONResponse(
        {
            "service": "mating-planner",
            "version": __version__,
            "docs": "/docs",
            "health": "/health",
            "plan": "/plan",
            "replan_after_resolution": "/plan/resolved",
            "transfer_export": "/transfer/export",
            "transfer_kinship": "/transfer/kinship",
            "transfer_reexport": "/transfer/reexport",
        }
    )
