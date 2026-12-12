"""End-to-end tests of the HTTP API."""

from __future__ import annotations

import pytest
from fastapi.testclient import TestClient

from app.main import app


@pytest.fixture()
def client() -> TestClient:
    return TestClient(app)


def basic_payload():
    return {
        "pedigree": {
            "sires": {"D1": "X", "D2": "B2"},
            "dams": {"D1": "M1", "D2": "M2"},
            "batches": [{"name": "X", "candidates": ["B1", "B2"]}],
        },
        "dams": ["D1", "D2", "D3"],
        "bulls": [{"id": "B1", "capacity": 2}, {"id": "B2", "capacity": 1}],
    }


def test_health(client: TestClient) -> None:
    response = client.get("/health")
    assert response.status_code == 200
    assert response.json()["status"] == "ok"


def test_plan_returns_pairings_and_exact_fraction(client: TestClient) -> None:
    response = client.post("/plan", json=basic_payload())
    assert response.status_code == 200
    body = response.json()
    assert body["feasible"] is True
    assert len(body["pairings"]) == 3
    assert body["worst_case_total"] == body["worst_case_total_fraction"]
    parts = body["worst_case_total_parts"]
    assert (parts["numerator"], parts["denominator"]) == (1, 4)
    assert parts["fraction"] == "1/4"
    assert parts["decimal"] == "0.25"
    assert body["worst_case_total_decimal"] == "0.25"
    assert body["mating_table"] == {pair["dam"]: pair["bull"] for pair in body["pairings"]}
    assert sorted(body["worst_case_resolution"]) == ["X"]
    assert len(body["attribution_totals"]) == 2


def test_plan_is_deterministic(client: TestClient) -> None:
    first = client.post("/plan", json=basic_payload()).json()
    second = client.post("/plan", json=basic_payload()).json()
    assert first == second


def test_insufficient_capacity_returns_409(client: TestClient) -> None:
    payload = basic_payload()
    payload["bulls"] = [{"id": "B1", "capacity": 1}, {"id": "B2", "capacity": 1}]
    response = client.post("/plan", json=payload)
    assert response.status_code == 409
    assert "capacity" in response.json()["detail"]


def test_validation_errors_return_422(client: TestClient) -> None:
    payload = basic_payload()
    payload["bulls"] = [{"id": f"B{i}", "capacity": 1} for i in range(4)]
    response = client.post("/plan", json=payload)
    assert response.status_code == 422


def test_unknown_bull_rejected(client: TestClient) -> None:
    payload = basic_payload()
    payload["committed"] = [{"dam": "D3", "bull": "B9"}]
    response = client.post("/plan", json=payload)
    assert response.status_code == 422


def test_committed_pairings_are_kept(client: TestClient) -> None:
    payload = basic_payload()
    payload["committed"] = [{"dam": "D1", "bull": "B2"}]
    response = client.post("/plan", json=payload)
    assert response.status_code == 200
    body = response.json()
    assert body["mating_table"]["D1"] == "B2"
    assert [(pair["dam"], pair["bull"]) for pair in body["committed"]] == [
        ("D1", "B2")
    ]


def test_committed_dam_may_be_outside_the_open_list(client: TestClient) -> None:
    payload = basic_payload()
    payload["dams"] = ["D2", "D3"]
    payload["committed"] = [{"dam": "D1", "bull": "B2"}]
    response = client.post("/plan", json=payload)
    assert response.status_code == 200
    assert response.json()["mating_table"]["D1"] == "B2"


def test_resolved_endpoint_keeps_committed_and_replans(client: TestClient) -> None:
    payload = basic_payload()
    payload["committed"] = [{"dam": "D1", "bull": "B2"}, {"dam": "D2", "bull": "B1"}]
    payload["resolution"] = {"X": "B1"}
    response = client.post("/plan/resolved", json=payload)
    assert response.status_code == 200
    body = response.json()
    assert body["mating_table"]["D1"] == "B2"
    assert body["mating_table"]["D2"] == "B1"
    assert body["worst_case_resolution"] == {"X": "B1"}


def test_resolution_must_be_a_candidate(client: TestClient) -> None:
    payload = basic_payload()
    payload["resolution"] = {"X": "B3"}
    response = client.post("/plan/resolved", json=payload)
    assert response.status_code == 422


def test_flat_alias_payload(client: TestClient) -> None:
    payload = {
        "cows": ["D1", "D2", "D3"],
        "sire_map": {"D1": "X", "D2": "B2"},
        "dam_map": {"D1": "M1", "D2": "M2"},
        "pending_batches": {"X": ["B1", "B2"]},
        "capacities": {"B1": 2, "B2": 2},
    }
    response = client.post("/plan", json=payload)
    assert response.status_code == 200
    assert response.json()["worst_case_total"] == "1/4"


def test_animals_table_alias(client: TestClient) -> None:
    payload = {
        "pedigree": {
            "animals": {
                "D1": {"sire": "X", "dam": "M1"},
                "D2": {"sire": "B2", "dam": "M2"},
            },
            "batches": [{"name": "X", "candidates": ["B1", "B2"]}],
        },
        "dams": ["D1", "D2"],
        "bulls": {"B1": 1, "B2": 1},
    }
    response = client.post("/plan", json=payload)
    assert response.status_code == 200
    body = response.json()
    assert body["worst_case_total"] == "1/4"


def test_zero_dams(client: TestClient) -> None:
    payload = basic_payload()
    payload["dams"] = []
    payload["committed"] = []
    response = client.post("/plan", json=payload)
    assert response.status_code == 200
    assert response.json()["pairings"] == []
    assert response.json()["worst_case_total"] == "0"


def test_openapi_is_available(client: TestClient) -> None:
    assert client.get("/openapi.json").status_code == 200
    assert client.get("/docs").status_code == 200


def test_flat_payload_with_dam_list_and_sire_map(client: TestClient) -> None:
    payload = {
        "sires": {"D1": "X"},
        "dam_map": {"D1": "M1"},
        "pending_batches": {"X": ["B1", "B2"]},
        "dams": ["D1"],
        "capacities": {"B1": 1, "B2": 1},
    }
    response = client.post("/plan", json=payload)
    assert response.status_code == 200
    assert response.json()["worst_case_total"] == "1/4"


def test_soft_errors_returns_200_with_feasible_false(client: TestClient) -> None:
    payload = basic_payload()
    payload["bulls"] = [{"id": "B1", "capacity": 1}]
    response = client.post("/plan?soft_errors=true", json=payload)
    assert response.status_code == 200
    assert response.json()["feasible"] is False


def test_committed_matches_worst_case_in_pairing_metadata(client: TestClient) -> None:
    payload = basic_payload()
    payload["committed"] = [{"dam": "D1", "bull": "B1"}]
    body = client.post("/plan", json=payload).json()
    by_dam = {row["dam"]: row for row in body["pairings"]}
    # D1's sire is batch X: mating her back to B1 means F = 1/4 only if X = B1,
    # and 0 if X = B2.
    assert by_dam["D1"]["expected_inbreeding"]["fraction"] == "1/4"
    assert by_dam["D1"]["expected_inbreeding_min"]["fraction"] == "0"
    assert by_dam["D1"]["expected_inbreeding_max"]["fraction"] == "1/4"
