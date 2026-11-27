"""Literal format tests and real source checks; never generate biological findings."""
import importlib.util
import json
from pathlib import Path

import pytest

spec = importlib.util.spec_from_file_location("h1b_v2", Path(__file__).with_name("h1b_name_mapping_v2.py"))
m = importlib.util.module_from_spec(spec)
spec.loader.exec_module(m)


def rule(group="MCR-3", aliases=None, enabled=True):
    aliases = aliases or {"CARD": [], "ResFinder": []}
    bases = {db: (["MCR-3"] if enabled else []) for db in ["CARD", "ResFinder"]}
    patterns = {db: [{"base": b, "suffix_branches": m.suffix_branches(b),
                      "full_pattern": m.variant_pattern(b)} for b in bases[db]]
                for db in bases}
    return {"ARG_group": group,
            "explicit_name_members_json": m.pack([group]),
            "native_bla_aliases_by_database_json": m.pack(aliases),
            "exact_CARD_family_whitelist_json": m.pack([]),
            "variant_layer_enabled": enabled,
            "variant_bases_by_database_json": m.pack(bases),
            "variant_patterns_by_database_json": m.pack(patterns)}


def row(name, db="CARD"):
    if db == "CARD":
        return {"database": db, "ARG_names_raw_json": m.pack([name]),
                "gene_families_raw_json": m.pack([])}
    return {"database": db, "native_header_gene_token_raw": name}


def test_approved_variant_suffixes_and_boundaries():
    lookup = m.build_lookup([rule()])
    for name in ["MCR-3.1", "MCR-3.2", "MCR-3-1", "MCR-3-1a"]:
        assert "MCR-3" in m.match_native_row(row(name), lookup)
    # The base itself remains a name-layer hit, never a variant-layer hit.
    base_hit = m.match_native_row(row("MCR-3"), lookup)["MCR-3"]
    assert {e["layer"] for e in base_hit} == {"name"}
    for name in ["MCR-4", "MCR-31", "MCR-3x", "MCR-3.1.2", "MCR-3.1 note"]:
        assert "MCR-3" not in m.match_native_row(row(name), lookup)


def test_direct_digits_only_for_letter_ending_bases():
    qnr = rule("QnrB")
    qnr["variant_bases_by_database_json"] = m.pack({"CARD": ["QnrB"], "ResFinder": ["QnrB"]})
    qnr["variant_patterns_by_database_json"] = m.pack({
        db: [{"base": "QnrB", "suffix_branches": m.suffix_branches("QnrB"),
              "full_pattern": m.variant_pattern("QnrB")}] for db in ["CARD", "ResFinder"]})
    lookup = m.build_lookup([qnr])
    assert "QnrB" in m.match_native_row(row("QnrB19"), lookup)
    fos = rule("FosA1")
    lookup = m.build_lookup([fos])
    assert "FosA1" not in m.match_native_row(row("FosA11"), lookup)


def test_ctx_m_disabled_and_oqxab_not_split():
    ctx = rule("CTX-M-1,2,3,4,5,6,7", enabled=False)
    ctx["variant_bases_by_database_json"] = m.pack({"CARD": [], "ResFinder": []})
    ctx["variant_patterns_by_database_json"] = m.pack({"CARD": [], "ResFinder": []})
    lookup = m.build_lookup([ctx])
    assert not m.match_native_row(row("CTX-M-15"), lookup)
    oqx = rule("OqxAB")
    oqx["variant_bases_by_database_json"] = m.pack({"CARD": ["OqxAB"], "ResFinder": ["OqxAB"]})
    oqx["variant_patterns_by_database_json"] = m.pack({
        db: [{"base": "OqxAB", "suffix_branches": m.suffix_branches("OqxAB"),
              "full_pattern": m.variant_pattern("OqxAB")}] for db in ["CARD", "ResFinder"]})
    lookup = m.build_lookup([oqx])
    assert "OqxAB" not in m.match_native_row(row("OqxA"), lookup)
    assert "OqxAB" not in m.match_native_row(row("OqxB"), lookup)


def test_three_layers_do_not_duplicate_union():
    r = rule("MCR-3")
    r["exact_CARD_family_whitelist_json"] = m.pack(["literal-family"])
    lookup = m.build_lookup([r])
    source = row("MCR-3-1")
    source["gene_families_raw_json"] = m.pack(["literal-family"])
    evidence = m.match_native_row(source, lookup)["MCR-3"]
    assert {e["layer"] for e in evidence} == {"family", "variant"}
    record = {"matched_layers_json": m.pack(["family", "variant"]), "original_identifier": "id",
              "molecule_type_native_file": "DNA", "source_file_role": "native_molecule_file"}
    assert m.count_layer([record], "union", "CARD")["occurrences"] == 1


def test_diagnostic_core_prefix_and_difference_labels():
    assert m.core("tet(X4)") == "tetx4"
    labels, explanation = m.difference_types("tet(X4)", "TetX")
    assert "parentheses" in labels and "case" in labels and "other" in labels
    assert "diagnostic" in explanation
    labels, _ = m.difference_types("QnrB 19", "QnrB")
    assert "space" in labels and "other" in labels


def test_identity_flag_specific_and_no_alias_IV_VI():
    flagged = m.identity_fields(m.FLAG_GROUP, "original reference title")
    assert flagged["source_internal_identity_inconsistency"]
    assert flagged["future_search_identity_review_required"]
    assert not m.identity_fields("KPC", "")["source_internal_identity_inconsistency"]
    assert not any("VI" in x for x in m.members(m.FLAG_GROUP))


@pytest.mark.skipif(not (m.REF / "origins/reviewed_origins.tsv").exists(), reason="Needs acquired real inputs.")
def test_real_origin_37_groups_fox_and_original_conflict():
    reviewed, confirmed, groups, controls, title = m.origin_context()
    assert len(groups) == 37 and len(reviewed) == 38 and len(confirmed) == 30
    fox = [r for r in reviewed if r[m.GROUP_COLUMN] == "FOX"]
    assert [r["Conclusive evidence"] for r in fox] == ["No", "Yes"]
    assert "Aph(3’)-VI" in title
    assert {g for g, c in controls.items() if c.startswith("negative")} == m.NEGATIVES


@pytest.mark.skipif(not (m.REF / "tables/ResFinder_fasta_records.tsv").exists(), reason="Needs acquired real inputs.")
def test_real_rules_have_35_enabled_and_approved_aliases_only():
    _, _, groups, controls, title = m.origin_context()
    native = {db: m.load_rows(m.REF / f"tables/{db}_fasta_records.tsv") for db in ["CARD", "ResFinder"]}
    rules = m.construct_rules(groups, controls, title, native)
    assert len(rules) == 37
    assert sum(r["variant_layer_enabled"] for r in rules) == 35
    assert {r["ARG_group"] for r in rules if not r["variant_layer_enabled"]} == m.CTX_GROUPS
    assert all(r["variant_layer_reason"] for r in rules)
    for rule in rules:
        for db, aliases in json.loads(rule["native_bla_aliases_by_database_json"]).items():
            observed = {v for r in native[db] for v in m.native_values(r)["name"]}
            assert set(aliases) <= observed
            assert all(v.casefold().startswith("bla") for v in aliases)


def test_family_plus_variant_still_counts_as_name_family_parity():
    # Regression: CARD "ACC-1" matches both the ACC family whitelist and the
    # ACC + -1 variant pattern. v1 parity must use intersection semantics
    # (matches name OR family), not subset semantics (matches ONLY name/family).
    acc = rule("ACC")
    acc["explicit_name_members_json"] = m.pack(["ACC"])
    acc["exact_CARD_family_whitelist_json"] = m.pack(["ACC beta-lactamase"])
    acc["variant_bases_by_database_json"] = m.pack({"CARD": ["ACC"], "ResFinder": ["ACC"]})
    acc["variant_patterns_by_database_json"] = m.pack({
        db: [{"base": "ACC", "suffix_branches": m.suffix_branches("ACC"),
              "full_pattern": m.variant_pattern("ACC")}] for db in ["CARD", "ResFinder"]})
    lookup = m.build_lookup([acc])
    card_row = {"database": "CARD", "ARG_names_raw_json": m.pack(["ACC-1"]),
                "gene_families_raw_json": m.pack(["ACC beta-lactamase"])}
    layers = {e["layer"] for e in m.match_native_row(card_row, lookup)["ACC"]}
    assert layers == {"family", "variant"}
    assert layers & {"name", "family"}  # parity filter must retain this relation
