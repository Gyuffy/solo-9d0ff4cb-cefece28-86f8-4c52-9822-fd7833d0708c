"""Unit tests for herd-transfer handoff packages."""

from __future__ import annotations

import random
from fractions import Fraction

import pytest

from app.pedigree import Batch, Kinship, Pedigree, PedigreeError
from app.transfer import (
    PLACEHOLDER_STEM,
    TransferError,
    apply_additions,
    apply_reports,
    build_package,
    feasible_attributions,
    load_package,
    query_kinship,
    reexport,
)


# --------------------------------------------------------------------------- #
# Fixtures
# --------------------------------------------------------------------------- #
def extended_pedigree() -> Pedigree:
    # D1 = X x M1 ; D2 = B2 x M2 ; E1 = D1 x D2 ; G = E1 x M3
    return Pedigree(
        sires={"D1": "X", "D2": "B2", "E1": "D1", "G": "E1"},
        dams={"D1": "M1", "D2": "M2", "E1": "D2", "G": "M3"},
        batches=[Batch("X", ("B1", "B2"))],
    )


# --------------------------------------------------------------------------- #
# Package construction and privacy
# --------------------------------------------------------------------------- #
def test_package_keeps_only_transferred_numbers() -> None:
    pedigree = extended_pedigree()
    package, id_map = build_package(pedigree, ["G", "D2"])
    visible = {animal.id for animal in package.animals}
    # G and D2 keep their numbers; nothing else real survives.
    assert {"G", "D2"} <= visible
    assert not (visible & (set(pedigree.animals()) - {"G", "D2"}))
    # placeholders are opaque and distinct from every real id
    placeholders = {name for name in visible if name.startswith(PLACEHOLDER_STEM)}
    assert placeholders and not (placeholders & pedigree.animals())
    # id map is identity on transferred animals
    assert id_map["G"] == "G" and id_map["D2"] == "D2"


def test_package_round_trips_through_json() -> None:
    pedigree = extended_pedigree()
    package, _ = build_package(pedigree, ["G"])
    loaded = load_package(package.to_dict())
    assert {animal.id for animal in loaded.package.animals} == {
        animal.id for animal in package.animals
    }


def test_renamed_records_never_leak_old_numbers() -> None:
    # OLD7 was renamed to NEW7; only C is transferred, so neither number
    # attached to the old record may appear in the package.
    pedigree = Pedigree(sires={"NEW7": "OLD7", "C": "NEW7"}, dams={"NEW7": "M", "C": "N"})
    package, _ = build_package(pedigree, ["C"])
    text = str(package.to_dict())
    assert "OLD7" not in text
    assert "NEW7" not in text
    assert "M'" not in text


def test_placeholder_numbering_skips_real_ids() -> None:
    pedigree = Pedigree(
        sires={"C": f"{PLACEHOLDER_STEM}1"},
        dams={"C": "M"},
        batches=[Batch("X", ("B1", "B2"))],
    )
    package, _ = build_package(pedigree, ["C"])
    placeholders = {
        animal.id for animal in package.animals if animal.id != "C"
    }
    assert f"{PLACEHOLDER_STEM}1" not in placeholders


def test_real_id_using_placeholder_stem_is_preserved_when_exported() -> None:
    colliding = f"{PLACEHOLDER_STEM}1"
    pedigree = Pedigree(
        sires={"CALF": colliding, "BEEF": "S2"},
        dams={"CALF": "COW", "BEEF": "COW2"},
    )
    package, _ = build_package(pedigree, ["CALF", "BEEF", colliding])
    ids = {animal.id for animal in package.animals}
    assert colliding in ids  # the exported animal keeps its real id
    generated = {name for name in ids if name != colliding}
    assert colliding not in generated
    loaded = load_package(package.to_dict())
    body = query_kinship(loaded, [(colliding, "CALF")])
    assert body["results"][0]["coefficients"][0]["kinship"] == "1/4"


def test_batch_label_kept_but_candidates_become_ordinals() -> None:
    pedigree = extended_pedigree()
    package, _ = build_package(pedigree, ["G", "D2"])
    assert len(package.batches) == 1
    batch = package.batches[0]
    assert batch.name == "X"
    # original order B1 then B2 -> ordinal 1 then 2
    assert batch.candidates[0] != batch.candidates[1]
    data = package.to_dict()
    assert [candidate["ordinal"] for candidate in data["batches"][0]["candidates"]] == [1, 2]


def test_export_rejects_unknown_and_duplicate_animals() -> None:
    pedigree = extended_pedigree()
    with pytest.raises(TransferError):
        build_package(pedigree, ["NOPE"])
    with pytest.raises(TransferError):
        build_package(pedigree, ["G", "G"])
    with pytest.raises(TransferError):
        build_package(pedigree, [])
    with pytest.raises(TransferError):
        build_package(pedigree, ["X"])  # batch name, not an animal


def test_resolved_batch_is_exported_with_its_resolution() -> None:
    pedigree = Pedigree(
        sires={"C": "X"},
        dams={"C": "M"},
        batches=[Batch("X", ("B1", "B2"))],
        resolutions={"X": "B2"},
    )
    package, _ = build_package(pedigree, ["C"])
    assert package.batches[0].resolution is not None
    data = package.to_dict()
    assert data["batches"][0]["resolution"]["ordinal"] == 2
    loaded = load_package(data)
    assert loaded.pedigree.used_unresolved_batches() == []


# --------------------------------------------------------------------------- #
# Kinship fidelity against the full pedigree
# --------------------------------------------------------------------------- #
def test_package_kinship_matches_full_pedigree_every_attribution() -> None:
    full = extended_pedigree()
    package, id_map = build_package(full, ["G", "D2"])
    loaded = load_package(package.to_dict())
    inv = {value: key for key, value in id_map.items()}
    pairs = [
        (animal.id, other.id)
        for index, animal in enumerate(package.animals)
        for other in package.animals[index:]
    ]
    body = query_kinship(loaded, pairs)
    full_feasible = [
        attribution
        for attribution in full.assignment_universe()
        if _acyclic(full, attribution)
    ]
    for row in body["results"]:
        wanted = {
            name: inv[loaded.candidate_order[name][position - 1]]
            for name, position in row["attribution"].items()
        }
        matches = [
            attribution
            for attribution in full_feasible
            if all(attribution.get(name) == bull for name, bull in wanted.items())
        ]
        assert matches
        kinship = Kinship(full, matches[0])
        for coefficient in row["coefficients"]:
            a, b = coefficient["animals"]
            assert Fraction(coefficient["kinship"]) == kinship.kinship(inv[a], inv[b])


def test_feasible_attributions_are_ordinal_coded() -> None:
    full = extended_pedigree()
    package, _ = build_package(full, ["G", "D2"])
    loaded = load_package(package.to_dict())
    attributions = feasible_attributions(loaded)
    assert attributions == [{"X": loaded.candidate_order["X"][0]},
                            {"X": loaded.candidate_order["X"][1]}]
    body = query_kinship(loaded, [("G", "G")])
    assert body["feasible_attributions"] == [{"X": 1}, {"X": 2}]


def test_cyclic_attribution_is_pruned() -> None:
    # C = X x M; if X = C the animal is its own sire -> impossible.
    pedigree = Pedigree(
        sires={"C": "X"},
        dams={"C": "M"},
        batches=[Batch("X", ("C", "B"))],
    )
    package, _ = build_package(pedigree, ["C"])
    loaded = load_package(package.to_dict())
    body = query_kinship(loaded, [("C", "C")])
    assert body["feasible_attributions"] == [{"X": 2}]
    with pytest.raises(TransferError):
        apply_reports(loaded, {"X": {"ordinal": 1}})
    # the surviving attribution is accepted
    updated = apply_reports(loaded, {"X": {"ordinal": 2}})
    surviving_bull = loaded.candidate_order["X"][1]
    assert updated.pedigree.resolutions == {"X": surviving_bull}


def test_all_cyclic_attributions_reject_queries() -> None:
    pedigree = Pedigree(
        sires={"C": "X", "D": "Y"},
        dams={"C": "M", "D": "N"},
        batches=[Batch("X", ("C", "D")), Batch("Y", ("C", "D"))],
    )
    package, _ = build_package(pedigree, ["C", "D"])
    loaded = load_package(package.to_dict())
    with pytest.raises(TransferError):
        query_kinship(loaded, [("C", "D")])


# --------------------------------------------------------------------------- #
# Supplementary descendants
# --------------------------------------------------------------------------- #
def test_multi_generation_additions_in_one_request() -> None:
    full = extended_pedigree()
    package, _ = build_package(full, ["G", "D2"])
    loaded = load_package(package.to_dict())
    additions = [
        {"id": "H", "sire": "G", "dam": "D2"},
        {"id": "J", "sire": "H", "dam": "G"},
    ]
    updated = apply_additions(loaded, additions)
    assert updated.package.animals[-1].id == "J"
    body = query_kinship(updated, [("J", "H"), ("H", "G")])
    assert len(body["results"]) == 2  # batch X still open
    # J = H x G => F(J) = f(H, G), deterministic value
    for row in body["results"]:
        coefficients = {tuple(c["animals"]): c["kinship"] for c in row["coefficients"]}
        assert coefficients[("J", "H")] is not None


def test_addition_parents_must_be_known_or_in_same_batch() -> None:
    full = extended_pedigree()
    package, _ = build_package(full, ["G", "D2"])
    loaded = load_package(package.to_dict())
    with pytest.raises(TransferError):
        apply_additions(loaded, [{"id": "H", "sire": "NOPE", "dam": "D2"}])
    with pytest.raises(TransferError):
        apply_additions(loaded, [{"id": "H", "sire": "H", "dam": "D2"}])
    with pytest.raises(TransferError):
        apply_additions(loaded, [{"id": "H", "sire": "G", "dam": "X"}])
    with pytest.raises(TransferError):
        # true two-animal cycle within the same batch of additions
        apply_additions(
            loaded,
            [
                {"id": "H", "sire": "K", "dam": "D2"},
                {"id": "K", "sire": "H", "dam": "G"},
            ],
        )
    # a forward declaration that is acyclic is fine
    updated = apply_additions(
        loaded,
        [
            {"id": "H", "sire": "K", "dam": "D2"},
            {"id": "K", "sire": "G", "dam": "D2"},
        ],
    )
    assert {a.id for a in updated.package.animals} >= {"H", "K"}


def test_addition_cannot_redeclare_existing_animal() -> None:
    full = extended_pedigree()
    package, _ = build_package(full, ["G", "D2"])
    loaded = load_package(package.to_dict())
    with pytest.raises(TransferError):
        apply_additions(loaded, [{"id": "G", "sire": "G", "dam": "D2"}])


def test_same_batch_offspring_share_a_sire() -> None:
    pedigree = Pedigree(
        sires={"P": "X", "Q": "X"},
        dams={"P": "M1", "Q": "M2"},
        batches=[Batch("X", ("B1", "B2"))],
    )
    package, _ = build_package(pedigree, ["P", "Q"])
    loaded = load_package(package.to_dict())
    body = query_kinship(loaded, [("P", "Q")])
    # half sibs through the same sire, identical under either attribution
    values = {
        tuple(sorted(row["attribution"].items())): row["coefficients"][0]["kinship"]
        for row in body["results"]
    }
    assert set(values.values()) == {"1/8"}


# --------------------------------------------------------------------------- #
# Reported attributions
# --------------------------------------------------------------------------- #
def test_report_matching_no_combination_is_rejected() -> None:
    pedigree = Pedigree(
        sires={"C": "X"},
        dams={"C": "M"},
        batches=[Batch("X", ("C", "B"))],
    )
    package, _ = build_package(pedigree, ["C"])
    loaded = load_package(package.to_dict())
    with pytest.raises(TransferError):
        apply_reports(loaded, {"X": {"ordinal": 1}})
    with pytest.raises(TransferError):
        apply_reports(loaded, {"Y": {"ordinal": 1}})


def test_report_by_animal_id_and_ordinal_equivalent() -> None:
    full = extended_pedigree()
    package, _ = build_package(full, ["G", "D2"])
    loaded = load_package(package.to_dict())
    first_bull = loaded.candidate_order["X"][0]
    updated_a = apply_reports(loaded, {"X": {"ordinal": 1}})
    updated_b = apply_reports(loaded, {"X": {"animal": first_bull}})
    assert updated_a.pedigree.resolutions == updated_b.pedigree.resolutions
    assert updated_a.pedigree.resolutions["X"] == first_bull


def test_report_cannot_contradict_existing_resolution() -> None:
    pedigree = Pedigree(
        sires={"C": "X"},
        dams={"C": "M"},
        batches=[Batch("X", ("B1", "B2"))],
        resolutions={"X": "B2"},
    )
    package, _ = build_package(pedigree, ["C"])
    loaded = load_package(package.to_dict())
    with pytest.raises(TransferError):
        apply_reports(loaded, {"X": {"ordinal": 1}})


# --------------------------------------------------------------------------- #
# Re-export
# --------------------------------------------------------------------------- #
def test_reexport_descendants_only_preserves_coefficients() -> None:
    full = extended_pedigree()
    package, _ = build_package(full, ["G", "D2"])
    loaded = load_package(package.to_dict())
    sub_package = reexport(loaded, ["G"])
    assert sub_package.exported == ["G"]
    sub_ids = {animal.id for animal in sub_package.animals}
    assert "D2" not in sub_ids and "G" in sub_ids
    # no real id besides G survives
    assert not (sub_ids & (set(full.animals()) - {"G"}))

    reloaded = load_package(sub_package.to_dict())
    first = query_kinship(loaded, [("G", "G")])
    second = query_kinship(reloaded, [("G", "G")])
    assert [r["attribution"] for r in first["results"]] == [
        r["attribution"] for r in second["results"]
    ]
    assert [r["coefficients"][0]["kinship"] for r in first["results"]] == [
        r["coefficients"][0]["kinship"] for r in second["results"]
    ]


def test_reexport_keeps_established_resolutions() -> None:
    full = extended_pedigree()
    package, _ = build_package(full, ["G", "D2"])
    loaded = load_package(package.to_dict())
    updated = apply_reports(loaded, {"X": {"ordinal": 1}})
    sub_package = reexport(updated, ["G"])
    assert sub_package.batches[0].resolution is not None
    reloaded = load_package(sub_package.to_dict())
    body = query_kinship(reloaded, [("G", "G")])
    assert body["feasible_attributions"] == [{}]


def test_reexport_rejects_unknown_animals() -> None:
    full = extended_pedigree()
    package, _ = build_package(full, ["G", "D2"])
    loaded = load_package(package.to_dict())
    with pytest.raises(TransferError):
        reexport(loaded, ["NOPE"])
    with pytest.raises(TransferError):
        reexport(loaded, [])


def test_founder_only_animal_can_be_queried_and_reexported() -> None:
    # An animal present only as an id (no parent records) is still a valid
    # package member once received; simulate by cutting and reloading it.
    pedigree = Pedigree(sires={"CALF": "SOLO"}, dams={"CALF": "COW"})
    package, _ = build_package(pedigree, ["SOLO"])
    loaded = load_package(package.to_dict())
    body = query_kinship(loaded, [("SOLO", "SOLO")])
    assert body["results"][0]["coefficients"][0]["kinship"] == "1/2"
    again = reexport(loaded, ["SOLO"])
    assert again.exported == ["SOLO"]


# --------------------------------------------------------------------------- #
# Malformed packages
# --------------------------------------------------------------------------- #
def test_malformed_packages_are_rejected() -> None:
    good = build_package(extended_pedigree(), ["G", "D2"])[0].to_dict()
    with pytest.raises(TransferError):
        load_package({"kind": "something-else", "animals": good["animals"]})
    broken = dict(good)
    broken["animals"] = []
    with pytest.raises(TransferError):
        load_package(broken)
    broken = dict(good)
    broken["animals"] = [dict(animal) for animal in good["animals"]]
    broken["animals"][0]["sire"] = "GHOST"
    with pytest.raises(TransferError):
        load_package(broken)
    broken = dict(good)
    broken["batches"] = [
        {"name": "X", "candidates": [{"ordinal": 1, "animal": "G"},
                                     {"ordinal": 1, "animal": "D2"}]}
    ]
    with pytest.raises(TransferError):
        load_package(broken)


# --------------------------------------------------------------------------- #
# Randomized cross-validation
# --------------------------------------------------------------------------- #
def _acyclic(pedigree: Pedigree, attribution) -> bool:
    try:
        pedigree.order(attribution)
    except PedigreeError:
        return False
    return True


def _random_pedigree(rng: random.Random):
    names = [f"A{i}" for i in range(10)]
    sires, dams = {}, {}
    for index in range(4, len(names)):
        pool = names[:index]
        if rng.random() < 0.85:
            sires[names[index]] = rng.choice(pool)
        if rng.random() < 0.85:
            dams[names[index]] = rng.choice(pool)
    batches = []
    for label in ("X", "Y"):
        if rng.random() < 0.6:
            target = rng.choice(names[4:])
            sires[target] = label
            candidates = tuple(rng.sample(names[:6], 2))
            if candidates[0] != candidates[1]:
                batches.append(Batch(label, candidates))
    return Pedigree(sires=sires, dams=dams, batches=batches)


@pytest.mark.parametrize("seed", range(60))
def test_randomized_export_reexport_fidelity(seed: int) -> None:
    rng = random.Random(seed)
    try:
        full = _random_pedigree(rng)
    except PedigreeError:
        pytest.skip("random pedigree invalid at construction")
    feasible = [att for att in full.assignment_universe() if _acyclic(full, att)]
    if not feasible:
        pytest.skip("every attribution cyclic in the full pedigree")
    exported = rng.sample(sorted(full.animals()), rng.randint(1, 4))
    package, id_map = build_package(full, exported)
    loaded = load_package(package.to_dict())
    inverse = {value: key for key, value in id_map.items()}
    package_batches = set(loaded.candidate_order)

    body = query_kinship(
        loaded, [(animal.id, animal.id) for animal in package.animals]
    )
    for row in body["results"]:
        wanted = {
            name: inverse[loaded.candidate_order[name][position - 1]]
            for name, position in row["attribution"].items()
        }
        if package_batches:
            matches = [
                att
                for att in feasible
                if all(att.get(name) == bull for name, bull in wanted.items())
            ]
            assert matches
            reference = Kinship(full, matches[0])
        else:
            reference = Kinship(full, feasible[0])
        for coefficient in row["coefficients"]:
            a, b = coefficient["animals"]
            assert Fraction(coefficient["kinship"]) == reference.kinship(
                inverse[a], inverse[b]
            )

    # re-export a subset and compare against the first package directly
    package_ids = [animal.id for animal in package.animals]
    if len(package_ids) >= 2:
        selected = rng.sample(package_ids, rng.randint(1, len(package_ids)))
        sub_package = reexport(loaded, selected)
        reloaded = load_package(sub_package.to_dict())
        common = sorted(
            ({a.id for a in sub_package.animals} & set(package_ids))
            or set(sub_package.exported)
        )
        first = query_kinship(loaded, [(name, name) for name in common])
        second = query_kinship(reloaded, [(name, name) for name in common])

        def lookup(results, attribution):
            for row in results:
                if all(
                    row["attribution"].get(name) == position
                    for name, position in attribution.items()
                ):
                    return {
                        tuple(c["animals"]): c["kinship"]
                        for c in row["coefficients"]
                    }
            raise AssertionError("attribution missing after re-export")

        for row in second["results"]:
            reference_coefficients = lookup(first["results"], row["attribution"])
            for coefficient in row["coefficients"]:
                assert (
                    coefficient["kinship"]
                    == reference_coefficients[tuple(coefficient["animals"])]
                )
        # privacy: no unselected package id leaks into the new package
        assert not (
            {a.id for a in sub_package.animals}
            & (set(package_ids) - set(selected))
        )
