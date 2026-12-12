"""End-to-end HTTP tests for the herd-transfer handoff API."""

from __future__ import annotations

import json
from fractions import Fraction

import pytest
from fastapi.testclient import TestClient

from app.main import app
from app.pedigree import Batch, Kinship, Pedigree


@pytest.fixture()
def client() -> TestClient:
    return TestClient(app)


def full_pedigree_payload() -> dict:
    return {
        "pedigree": {
            "sires": {"D1": "X", "D2": "B2", "E1": "D1", "G": "E1"},
            "dams": {"D1": "M1", "D2": "M2", "E1": "D2", "G": "M3"},
            "batches": [{"name": "X", "candidates": ["B1", "B2"]}],
        },
        "animals": ["G", "D2"],
    }


def full_domain() -> Pedigree:
    return Pedigree(
        sires={"D1": "X", "D2": "B2", "E1": "D1", "G": "E1"},
        dams={"D1": "M1", "D2": "M2", "E1": "D2", "G": "M3"},
        batches=[Batch("X", ("B1", "B2"))],
    )


def test_export_endpoint_cuts_package(client: TestClient) -> None:
    response = client.post("/transfer/export", json=full_pedigree_payload())
    assert response.status_code == 200, response.text
    package = response.json()
    assert package["kind"] == "conservation-herd-transfer"
    assert package["exported"] == ["G", "D2"]
    ids = {animal["id"] for animal in package["animals"]}
    assert {"G", "D2"} <= ids
    # no other in-house number leaves the farm
    assert not (ids & (set(full_domain().animals()) - {"G", "D2"}))
    batch = package["batches"][0]
    assert batch["name"] == "X"
    assert [candidate["ordinal"] for candidate in batch["candidates"]] == [1, 2]
    assert batch["resolution"] is None


def test_export_alias_routes(client: TestClient) -> None:
    payload = full_pedigree_payload()
    assert client.post("/api/transfer/export", json=payload).status_code == 200
    flat = {
        "sires": payload["pedigree"]["sires"],
        "dams": payload["pedigree"]["dams"],
        "batches": payload["pedigree"]["batches"],
        "animals": ["G"],
    }
    response = client.post("/transfer/export", json=flat)
    assert response.status_code == 200
    assert response.json()["exported"] == ["G"]


def test_export_accepts_animals_record_map_pedigree(client: TestClient) -> None:
    # ``animals`` as a pedigree record map must not be confused with the
    # transfer list; the dedicated transfer alias names the exported cattle.
    response = client.post(
        "/transfer/export",
        json={
            "animals": {
                "D1": {"sire": "X", "dam": "M1"},
                "D2": {"sire": "B2", "dam": "M2"},
            },
            "batches": [{"name": "X", "candidates": ["B1", "B2"]}],
            "transferred": ["D1"],
        },
    )
    assert response.status_code == 200, response.text
    assert response.json()["exported"] == ["D1"]


def test_receiving_endpoints_accept_field_aliases(client: TestClient) -> None:
    package = client.post(
        "/transfer/export", json=full_pedigree_payload()
    ).json()
    response = client.post(
        "/transfer/kinship",
        json={
            # package fields lifted to the top level
            "animals": package["animals"],
            "batches": package["batches"],
            "exported": package["exported"],
            "descendants": [{"id": "H", "sire": "G", "dam": "D2"}],
            "resolutions": {"X": 2},
            "pairs": [["H", "G"]],
        },
    )
    assert response.status_code == 200, response.text
    # the reported ordinal-2 attribution leaves nothing open
    assert response.json()["feasible_attributions"] == [{}]


def test_export_unknown_animal_returns_422(client: TestClient) -> None:
    payload = full_pedigree_payload()
    payload["animals"] = ["NOPE"]
    response = client.post("/transfer/export", json=payload)
    assert response.status_code == 422


def test_kinship_endpoint_lists_every_combination(client: TestClient) -> None:
    package = client.post(
        "/transfer/export", json=full_pedigree_payload()
    ).json()
    response = client.post(
        "/transfer/kinship",
        json={"package": package, "pairs": [["G", "D2"], ["G", "G"]]},
    )
    assert response.status_code == 200, response.text
    body = response.json()
    assert body["feasible_attributions"] == [{"X": 1}, {"X": 2}]
    assert len(body["results"]) == 2
    for row in body["results"]:
        bull = "B1" if row["attribution"]["X"] == 1 else "B2"
        reference = Kinship(full_domain(), {"X": bull})
        for coefficient in row["coefficients"]:
            a, b = coefficient["animals"]
            assert coefficient["kinship"] == str(reference.kinship(a, b))
            # every value is a reduced fraction with matching parts
            assert Fraction(coefficient["kinship"]) == Fraction(
                coefficient["numerator"], coefficient["denominator"]
            )


def test_kinship_accepts_self_and_single_pair_shapes(client: TestClient) -> None:
    package = client.post(
        "/transfer/export", json=full_pedigree_payload()
    ).json()
    response = client.post(
        "/transfer/kinship",
        json={
            "package": package,
            "pairs": [{"a": "G", "b": "G"}],
        },
    )
    assert response.status_code == 200, response.text
    assert response.json()["results"][0]["coefficients"][0]["kinship"] == "1/2"


def test_kinship_unknown_animal_returns_422(client: TestClient) -> None:
    package = client.post(
        "/transfer/export", json=full_pedigree_payload()
    ).json()
    response = client.post(
        "/transfer/kinship",
        json={"package": package, "pairs": [["G", "GHOST"]]},
    )
    assert response.status_code == 422


def test_supplementary_offspring_are_accepted_with_parents(client: TestClient) -> None:
    package = client.post(
        "/transfer/export", json=full_pedigree_payload()
    ).json()
    response = client.post(
        "/transfer/kinship",
        json={
            "package": package,
            "additions": [
                {"id": "H", "sire": "G", "dam": "D2"},
                {"id": "J", "sire": "H", "dam": "G"},
            ],
            "pairs": [["J", "H"], ["H", "D2"]],
        },
    )
    assert response.status_code == 200, response.text
    assert len(response.json()["results"]) == 2


def test_supplementary_offspring_missing_parent_rejected(client: TestClient) -> None:
    package = client.post(
        "/transfer/export", json=full_pedigree_payload()
    ).json()
    response = client.post(
        "/transfer/kinship",
        json={
            "package": package,
            "additions": [{"id": "H", "sire": "GHOST", "dam": "D2"}],
            "pairs": [["H", "D2"]],
        },
    )
    assert response.status_code == 422


def test_self_ancestry_is_rejected(client: TestClient) -> None:
    package = client.post(
        "/transfer/export", json=full_pedigree_payload()
    ).json()
    response = client.post(
        "/transfer/kinship",
        json={
            "package": package,
            "additions": [
                {"id": "H", "sire": "K", "dam": "D2"},
                {"id": "K", "sire": "H", "dam": "G"},
            ],
            "pairs": [["H", "K"]],
        },
    )
    assert response.status_code == 422
    assert "ancestor" in response.json()["detail"]


def test_reported_attribution_filters_combinations(client: TestClient) -> None:
    package = client.post(
        "/transfer/export", json=full_pedigree_payload()
    ).json()
    response = client.post(
        "/transfer/kinship",
        json={
            "package": package,
            "reports": [{"batch": "X", "ordinal": 2}],
            "pairs": [["G", "D2"]],
        },
    )
    assert response.status_code == 200, response.text
    body = response.json()
    assert body["feasible_attributions"] == [{}]
    reference = Kinship(full_domain(), {"X": "B2"})
    assert body["results"][0]["coefficients"][0]["kinship"] == str(
        reference.kinship("G", "D2")
    )


def test_report_with_no_matching_combination_is_rejected(client: TestClient) -> None:
    payload = {
        "pedigree": {
            "sires": {"C": "X"},
            "dams": {"C": "M"},
            "batches": [{"name": "X", "candidates": ["C", "B"]}],
        },
        "animals": ["C"],
    }
    package = client.post("/transfer/export", json=payload).json()
    response = client.post(
        "/transfer/kinship",
        json={
            "package": package,
            "reports": [{"batch": "X", "ordinal": 1}],
            "pairs": [["C", "C"]],
        },
    )
    assert response.status_code == 422
    assert "feasible" in response.json()["detail"]


def test_report_unknown_batch_returns_422(client: TestClient) -> None:
    package = client.post(
        "/transfer/export", json=full_pedigree_payload()
    ).json()
    response = client.post(
        "/transfer/kinship",
        json={
            "package": package,
            "reports": [{"batch": "Y", "ordinal": 1}],
            "pairs": [["G", "D2"]],
        },
    )
    assert response.status_code == 422


def test_reexport_packages_subset_without_other_numbers(client: TestClient) -> None:
    package = client.post(
        "/transfer/export", json=full_pedigree_payload()
    ).json()
    response = client.post(
        "/transfer/reexport", json={"package": package, "animals": ["G"]}
    )
    assert response.status_code == 200, response.text
    sub_package = response.json()
    assert sub_package["exported"] == ["G"]
    ids = {animal["id"] for animal in sub_package["animals"]}
    assert "D2" not in ids
    assert not (ids & (set(full_domain().animals()) - {"G"}))

    # the next farm gets the same combinations and coefficients as the first
    first = client.post(
        "/transfer/kinship",
        json={"package": package, "pairs": [["G", "G"]]},
    ).json()
    second = client.post(
        "/transfer/kinship",
        json={"package": sub_package, "pairs": [["G", "G"]]},
    ).json()
    assert [r["attribution"] for r in first["results"]] == [
        r["attribution"] for r in second["results"]
    ]
    assert [r["coefficients"][0]["kinship"] for r in first["results"]] == [
        r["coefficients"][0]["kinship"] for r in second["results"]
    ]


def test_reexport_retains_established_resolution(client: TestClient) -> None:
    package = client.post(
        "/transfer/export", json=full_pedigree_payload()
    ).json()
    response = client.post(
        "/transfer/reexport",
        json={
            "package": package,
            "animals": ["G"],
            "reports": [{"batch": "X", "ordinal": 1}],
        },
    )
    assert response.status_code == 200
    sub_package = response.json()
    assert sub_package["batches"][0]["resolution"]["ordinal"] == 1
    follow_up = client.post(
        "/transfer/kinship",
        json={"package": sub_package, "pairs": [["G", "G"]]},
    )
    assert follow_up.json()["feasible_attributions"] == [{}]


def test_reexport_with_added_descendant(client: TestClient) -> None:
    package = client.post(
        "/transfer/export", json=full_pedigree_payload()
    ).json()
    response = client.post(
        "/transfer/reexport",
        json={
            "package": package,
            "animals": ["J"],
            "additions": [
                {"id": "H", "sire": "G", "dam": "D2"},
                {"id": "J", "sire": "H", "dam": "G"},
            ],
        },
    )
    assert response.status_code == 200, response.text
    sub_package = response.json()
    assert sub_package["exported"] == ["J"]
    follow_up = client.post(
        "/transfer/kinship",
        json={"package": sub_package, "pairs": [["J", "J"]]},
    )
    assert follow_up.status_code == 200
    assert len(follow_up.json()["results"]) == 2


def test_full_transfer_chain_across_three_farms(client: TestClient) -> None:
    """Farm A -> farm B -> farm C: coefficients stay identical throughout."""
    package_ab = client.post(
        "/transfer/export", json=full_pedigree_payload()
    ).json()
    # farm B records a descendant, then forwards only that descendant
    package_bc = client.post(
        "/transfer/reexport",
        json={
            "package": package_ab,
            "animals": ["CALF"],
            "additions": [{"id": "CALF", "sire": "G", "dam": "D2"}],
        },
    ).json()
    assert package_bc["exported"] == ["CALF"]

    # farm C queries on a completely fresh client/instance
    fresh = TestClient(app)
    response = fresh.post(
        "/transfer/kinship",
        json={"package": package_bc, "pairs": [["CALF", "CALF"]]},
    )
    assert response.status_code == 200
    # reference: full pedigree extended with the calf
    reference_pedigree = Pedigree(
        sires={**full_pedigree_payload()["pedigree"]["sires"], "CALF": "G"},
        dams={**full_pedigree_payload()["pedigree"]["dams"], "CALF": "D2"},
        batches=[Batch("X", ("B1", "B2"))],
    )
    for row in response.json()["results"]:
        bull = "B1" if row["attribution"]["X"] == 1 else "B2"
        expected = Kinship(reference_pedigree, {"X": bull}).kinship("CALF", "CALF")
        assert row["coefficients"][0]["kinship"] == str(expected)


def test_batch_sire_addition_and_its_reexport(client: TestClient) -> None:
    package = client.post(
        "/transfer/export",
        json={
            "pedigree": {
                "sires": {"D1": "X"},
                "dams": {"D1": "M1"},
                "batches": [{"name": "X", "candidates": ["B1", "B2"]}],
            },
            "animals": ["D1"],
        },
    ).json()
    response = client.post(
        "/transfer/kinship",
        json={
            "package": package,
            "additions": [{"id": "CALF", "sire": "X", "dam": "D1"}],
            "pairs": [["CALF", "D1"]],
        },
    )
    assert response.status_code == 200
    assert len(response.json()["results"]) == 2

    reexported = client.post(
        "/transfer/reexport",
        json={
            "package": package,
            "animals": ["CALF"],
            "additions": [{"id": "CALF", "sire": "X", "dam": "D1"}],
        },
    ).json()
    # the batch label and candidate ordering travel with the calf
    assert any(animal["sire"] == "X" for animal in reexported["animals"])
    assert [batch["name"] for batch in reexported["batches"]] == ["X"]
    follow_up = client.post(
        "/transfer/kinship",
        json={"package": reexported, "pairs": [["CALF", "CALF"]]},
    )
    assert len(follow_up.json()["results"]) == 2


def test_full_workflow_scenario(client: TestClient) -> None:
    """The end-to-end story from the specification, in one sequence."""
    # Farm A holds the full pedigree and transfers three animals.
    payload = {
        "pedigree": {
            "sires": {
                "D1": "X", "D2": "B2", "E1": "D1",
                "G": "E1", "H9": "B1",
            },
            "dams": {
                "D1": "M1", "D2": "M2", "E1": "D2",
                "G": "M3", "H9": "M4",
            },
            "batches": [{"name": "X", "candidates": ["B1", "B2"]}],
        },
        "animals": ["G", "D2", "E1"],
    }
    package_a = client.post("/transfer/export", json=payload).json()
    # nothing outside the transfer list leaves farm A, including H9
    text = json.dumps(package_a)
    for hidden in ("B1", "B2", "M1", "M2", "M3", "M4", "D1", "H9"):
        assert f'"{hidden}"' not in text

    # Farm B loads the single package on a fresh instance and queries.
    fresh = TestClient(app)
    queried = fresh.post(
        "/transfer/kinship",
        json={"package": package_a, "pairs": [["G", "E1"], ["G", "D2"]]},
    )
    assert queried.status_code == 200
    assert len(queried.json()["results"]) == 2

    # Farm B records two generations of offspring, then establishes that
    # batch X came from its ordinal-2 candidate, and forwards one calf.
    forward = fresh.post(
        "/transfer/reexport",
        json={
            "package": package_a,
            "animals": ["CALF2"],
            "additions": [
                {"id": "CALF1", "sire": "G", "dam": "D2"},
                {"id": "CALF2", "sire": "CALF1", "dam": "E1"},
            ],
            "reports": [{"batch": "X", "ordinal": 2}],
        },
    )
    assert forward.status_code == 200
    package_b = forward.json()
    assert package_b["exported"] == ["CALF2"]
    assert package_b["batches"][0]["resolution"]["ordinal"] == 2

    # Farm C gets identical coefficients to the full-pedigree computation.
    full = Pedigree(
        sires={**payload["pedigree"]["sires"], "CALF1": "G", "CALF2": "CALF1"},
        dams={**payload["pedigree"]["dams"], "CALF1": "D2", "CALF2": "E1"},
        batches=[Batch("X", ("B1", "B2"))],
        resolutions={"X": "B2"},
    )
    farm_c = TestClient(app)
    answer = farm_c.post(
        "/transfer/kinship",
        json={"package": package_b, "pairs": [["CALF2", "CALF2"]]},
    )
    assert answer.status_code == 200
    assert answer.json()["feasible_attributions"] == [{}]
    expected = Kinship(full, {"X": "B2"}).kinship("CALF2", "CALF2")
    assert answer.json()["results"][0]["coefficients"][0]["kinship"] == str(
        expected
    )


def test_package_json_is_self_describing(client: TestClient) -> None:
    response = client.post(
        "/transfer/export", json=full_pedigree_payload()
    )
    # the payload must parse as strict JSON and carry no extra in-house ids
    package = json.loads(response.content)
    assert package["version"] == 1
    text = response.content.decode()
    for leaked in ("B1", "B2", "M1", "M2", "M3", "D1", "E1"):
        assert f'"{leaked}"' not in text
