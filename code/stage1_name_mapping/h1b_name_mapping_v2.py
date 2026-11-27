"""Approved H1b phase 1 v2: three metadata layers plus isolated diagnostics.

No sequence content is read, compared, searched, or annotated. The near-miss
list is for human adjudication only and never becomes a match or alias.
"""
from collections import Counter, defaultdict
import csv
import datetime as dt
import hashlib
import json
from pathlib import Path
import re
import unicodedata

import pandas as pd


RESULTS = Path("/mnt/results")
REF = RESULTS / "02_phase2_reference_acquisition"
V1 = RESULTS / "03_H1b_stage1_name_mapping"
OUT = RESULTS / "03_H1b_stage1_name_mapping_v2"
GROUP_COLUMN = "Resistance determinant"
FLAG_GROUP = "APH(3’)-IV"
NEGATIVES = {"KPC", "MCR-3", "MCR-4", "MCR-8", "MCR-9", "QnrS", "TetX"}
COMBINATIONS = {
    "CMY-1/MOX-1": ["CMY-1", "MOX-1"],
    "OXA-48/181": ["OXA-48", "OXA-181"],
    "CTX-M-8/9/25": ["CTX-M-8", "CTX-M-9", "CTX-M-25"],
    "CTX-M-1,2,3,4,5,6,7": [f"CTX-M-{i}" for i in range(1, 8)],
    "FosA5/6": ["FosA5", "FosA6"],
    "FosA3/4": ["FosA3", "FosA4"],
}
EXACT_FAMILIES = {
    name: f"{name} beta-lactamase"
    for name in ["FOX", "DHA", "ACC", "SHV", "PER", "KPC", "OXA-51-like"]
}
BETA_GROUPS = {
    "FOX", "CMY-1/MOX-1", "MOX-2", "MOX-9", "CMY-2-like", "DHA", "ACT-1",
    "MIR-1", "ACC", "SHV", "OXA-23", "OXA-48/181", "OXA-51-like", "PER",
    "CTX-M-8/9/25", "CTX-M-1,2,3,4,5,6,7", "LMB-1", "KPC", "GPC-1", "BKC-1",
}
CTX_GROUPS = {"CTX-M-8/9/25", "CTX-M-1,2,3,4,5,6,7"}
LIKE_GROUPS = {"CMY-2-like", "OXA-51-like"}
INPUT_RELS = [
    "02_phase2_reference_acquisition/origins/reviewed_origins.tsv",
    "02_phase2_reference_acquisition/origins/confirmed_origins.tsv",
    "02_phase2_reference_acquisition/tables/CARD_fasta_records.tsv",
    "02_phase2_reference_acquisition/tables/ResFinder_fasta_records.tsv",
    "02_phase2_reference_acquisition/tables/native_mobility_evidence.tsv",
    "02_phase2_reference_acquisition/provenance/version_lock.json",
    "02_phase2_reference_acquisition/provenance/native_reference_summary.json",
    "02_phase2_reference_acquisition/provenance/native_mobility_schema_audit.json",
    "02_phase2_reference_acquisition/provenance/acceptance.json",
    "03_H1b_stage1_name_mapping/group_matching_rules.tsv",
    "03_H1b_stage1_name_mapping/group_reference_summary.tsv",
    "03_H1b_stage1_name_mapping/matched_reference_records.tsv",
    "03_H1b_stage1_name_mapping/reviewed_origins_v2.tsv",
    "03_H1b_stage1_name_mapping/confirmed_origins_v2.tsv",
    "03_H1b_stage1_name_mapping/provenance/acceptance.json",
    "D1a_v1.0/genomes.parquet",
    "D1a_v1.0/D1a_file_md5.tsv",
    "D1a_v1.0/D1a_manifest.md",
    "D1a_v1.0/annotation_protocol_lock.json",
    "D1a_v1.0/qc/current_route_closure.json",
    "D1a_v1.0/qc/stage1_budget_pause.json",
    "D1a_v1.0/qc/genome_benchmark.parquet",
]


def utc():
    return dt.datetime.now(dt.timezone.utc).isoformat()


def pack(value):
    return json.dumps(value, ensure_ascii=False, separators=(",", ":"), allow_nan=False)


def fingerprint(path):
    md5, sha256, size = hashlib.md5(), hashlib.sha256(), 0
    with Path(path).open("rb") as f:
        for block in iter(lambda: f.read(4 * 1024**2), b""):
            size += len(block)
            md5.update(block)
            sha256.update(block)
    return {"bytes": size, "md5": md5.hexdigest(), "sha256": sha256.hexdigest()}


def save_bytes(path, content):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists():
        if path.read_bytes() == content:
            return
        path.unlink()
    path.write_bytes(content)


def save_json(path, obj):
    save_bytes(path, (json.dumps(obj, ensure_ascii=False, indent=2, allow_nan=False) + "\n").encode())


def save_tsv(path, rows):
    frame = rows if isinstance(rows, pd.DataFrame) else pd.DataFrame(rows, dtype=object)
    save_bytes(path, frame.to_csv(sep="\t", index=False, na_rep="NULL").encode())
    restored = pd.read_csv(path, sep="\t", keep_default_na=False)
    assert len(restored) == len(frame)
    assert restored.columns.tolist() == frame.columns.tolist()


def load_rows(path):
    with Path(path).open(newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def comparison_key(value):
    return value.replace("’", "'").replace("′", "'").casefold()


def members(group):
    if group in COMBINATIONS:
        return COMBINATIONS[group] + [group]
    if group in LIKE_GROUPS:
        return [group, group[:-5]]
    return [group]


def identity_fields(group, source_title):
    flagged = group == FLAG_GROUP
    return {
        "source_internal_identity_inconsistency": flagged,
        "source_table_ARG_label_raw": group,
        "source_cited_title_raw": source_title if flagged else None,
        "identity_status": "questionable_source_internal_inconsistency" if flagged else "not_flagged_in_this_step",
        "future_search_identity_review_required": flagged,
        "identity_note": (
            "Original Table 1 says APH(3’)-IV; its cited reference title says Aph(3’)-VI. "
            "Source-internal inconsistency, not our transcription error. IV and VI are not "
            "renamed, merged, or treated as aliases; review identity before any future search."
        ) if flagged else None,
    }


def origin_context():
    reviewed = load_rows(REF / "origins/reviewed_origins.tsv")
    confirmed = load_rows(REF / "origins/confirmed_origins.tsv")
    groups = list(dict.fromkeys(row[GROUP_COLUMN] for row in reviewed))
    assert len(groups) == 37 and len(reviewed) == 38 and len(confirmed) == 30
    accepted = {row[GROUP_COLUMN] for row in confirmed}
    assert len(accepted) == 30 and set(groups) - accepted == NEGATIVES
    flagged = [r for r in reviewed if r[GROUP_COLUMN] == FLAG_GROUP]
    assert len(flagged) == 1
    title = json.loads(flagged[0]["original_reference_links_json"])[0]["title"]
    assert "Aph(3’)-VI" in title and flagged[0][GROUP_COLUMN] == "APH(3’)-IV"
    controls = {g: "positive_author_confirmed" if g in accepted else "negative_author_unconfirmed"
                for g in groups}
    return reviewed, confirmed, groups, controls, title


def native_values(row):
    if row["database"] == "CARD":
        return {"name": json.loads(row["ARG_names_raw_json"]),
                "family": json.loads(row["gene_families_raw_json"])}
    return {"name": [row["native_header_gene_token_raw"]], "family": []}


def variant_bases(group, database, aliases):
    if group in CTX_GROUPS:
        return []
    if group in COMBINATIONS:
        bases = COMBINATIONS[group]
    elif group in LIKE_GROUPS:
        bases = [group[:-5]]
    else:
        bases = [group]
    return sorted(set(bases + aliases[database]))


def suffix_branches(base):
    branches = {"dot_digits": True, "hyphen_digit_alnum": True,
                "direct_digits": bool(base and base[-1].isascii() and base[-1].isalpha())}
    return branches


def variant_pattern(base):
    branches = suffix_branches(base)
    parts = [r"\.[0-9]+", r"-[0-9][0-9A-Za-z]*"]
    if branches["direct_digits"]:
        parts.append(r"[0-9]+")
    return re.escape(base) + "(?:" + "|".join(parts) + ")"


def variant_reason(group):
    if group in CTX_GROUPS:
        return ("disabled: CTX-M combination labels retain only explicit members; "
                "variant expansion could cross subgroup boundaries, e.g. CTX-M-1 to CTX-M-15")
    if group in COMBINATIONS:
        return ("enabled only for v1 explicitly enumerated members; the combined slash/comma "
                "label is not a variant base")
    if group in LIKE_GROUPS:
        return ("enabled only for the v1 explicit base name; the full '-like' label and broad "
                "family are not variant bases")
    return "enabled for the single explicit group name; no cross-group or recursive expansion"


def construct_rules(groups, controls, title, native):
    observed_names = {
        db: {comparison_key(v): v for r in rows for v in native_values(r)["name"]}
        for db, rows in native.items()
    }
    rules = []
    for group in groups:
        native_aliases = {}
        for database, existing in observed_names.items():
            aliases = []
            if group in BETA_GROUPS:
                for member in members(group):
                    proposed = "bla" + member
                    if comparison_key(proposed) in existing:
                        aliases.append(existing[comparison_key(proposed)])
            native_aliases[database] = sorted(set(aliases))
        bases = {db: variant_bases(group, db, native_aliases) for db in ["CARD", "ResFinder"]}
        patterns = {db: [{"base": b, "suffix_branches": suffix_branches(b),
                          "full_pattern": variant_pattern(b)} for b in bases[db]]
                    for db in bases}
        rules.append({
            "ARG_group": group,
            "explicit_name_members_json": pack(members(group)),
            "native_bla_aliases_by_database_json": pack(native_aliases),
            "exact_CARD_family_whitelist_json": pack([EXACT_FAMILIES[group]] if group in EXACT_FAMILIES else []),
            "name_rule": "whole_value_equality_after_casefold_and_apostrophe_typography_only",
            "family_rule": "whole_native_family_value_equality_to_explicit_whitelist",
            "variant_rule": "full_value_match_to_escaped_base_plus_one_approved_suffix",
            "variant_layer_enabled": group not in CTX_GROUPS,
            "variant_layer_reason": variant_reason(group),
            "variant_bases_by_database_json": pack(bases),
            "variant_patterns_by_database_json": pack(patterns),
            "CTX_M_variant_protection": group in CTX_GROUPS,
            "CARD_name_field": "ARO Name",
            "CARD_family_field": "AMR Gene Family",
            "ResFinder_name_field": "native_header_gene_token_raw",
            "ResFinder_family_field": None,
            "combination_handling": "literal_enumerated_members_only_no_subfamily_inference"
                if group in COMBINATIONS else "no_implicit_member_or_numbered_variant_expansion",
            "broad_family_expansion_allowed": False,
            "family_granularity": "explicit_same_granularity_CARD_family"
                if group in EXACT_FAMILIES else "no_authorized_same_granularity_family_mapping",
            "control_label": controls[group],
            "control_is_descriptive_not_a_gate": True,
            "study_scope_mobility": "mobile_ARG_by_Ebmeyer2021_study_definition",
            "library_record_mobility_status": "unknown_unchanged",
            **identity_fields(group, title),
        })
    return rules


def build_lookup(rules):
    lookup = {db: {"name": defaultdict(list), "family": defaultdict(list), "variant": []}
              for db in ["CARD", "ResFinder"]}
    for rule in rules:
        group = rule["ARG_group"]
        for db in lookup:
            aliases = json.loads(rule["native_bla_aliases_by_database_json"])[db]
            for value in json.loads(rule["explicit_name_members_json"]) + aliases:
                item = {"ARG_group": group, "allowed_value": value,
                        "basis": "observed_native_bla_spelling_alias" if value in aliases else "explicit_group_name_or_member"}
                lookup[db]["name"][comparison_key(value)].append(item)
            for pattern in json.loads(rule["variant_patterns_by_database_json"])[db]:
                lookup[db]["variant"].append({
                    "ARG_group": group, "allowed_value": pattern["base"],
                    "basis": "approved_numbered_variant_suffix",
                    "suffix_branches": pattern["suffix_branches"],
                    "full_pattern": pattern["full_pattern"],
                    "regex": re.compile(pattern["full_pattern"], re.IGNORECASE)})
        for value in json.loads(rule["exact_CARD_family_whitelist_json"]):
            lookup["CARD"]["family"][comparison_key(value)].append({
                "ARG_group": group, "allowed_value": value, "basis": "explicit_same_granularity_family"})
    return lookup


def match_native_row(row, lookup):
    evidence = defaultdict(list)
    values = native_values(row)
    db = row["database"]
    for layer, raw_values in values.items():
        for native_value in dict.fromkeys(raw_values):
            for allowed in lookup[db][layer].get(comparison_key(native_value), []):
                item = {"layer": layer, "native_field":
                        ("ARO Name" if layer == "name" else "AMR Gene Family") if db == "CARD"
                        else "native_header_gene_token_raw",
                        "native_value": native_value, "allowed_value": allowed["allowed_value"],
                        "rule_basis": allowed["basis"], "comparison_key": comparison_key(native_value)}
                if item not in evidence[allowed["ARG_group"]]:
                    evidence[allowed["ARG_group"]].append(item)
    for native_value in dict.fromkeys(values["name"]):
        for allowed in lookup[db]["variant"]:
            if allowed["regex"].fullmatch(native_value):
                item = {"layer": "variant", "native_field":
                        "ARO Name" if db == "CARD" else "native_header_gene_token_raw",
                        "native_value": native_value, "allowed_value": allowed["allowed_value"],
                        "rule_basis": allowed["basis"],
                        "suffix_branches": allowed["suffix_branches"],
                        "full_pattern": allowed["full_pattern"]}
                if item not in evidence[allowed["ARG_group"]]:
                    evidence[allowed["ARG_group"]].append(item)
    return dict(evidence)


def protect_inputs():
    checks = {rel: fingerprint(RESULTS / rel) for rel in INPUT_RELS}
    path = OUT / "provenance/input_fingerprints.json"
    if path.exists() and json.loads(path.read_text()) != checks:
        raise ValueError("Old inputs changed since this task began; do not overwrite baseline.")
    save_json(path, checks)
    old = json.loads((REF / "provenance/acceptance.json").read_text())["protected_old_files_unchanged"]
    assert all(checks["D1a_v1.0/" + rel] == fp for rel, fp in old.items())
    return checks


def write_deviation(context):
    v1_acceptance = json.loads((V1 / "provenance/acceptance.json").read_text())
    record = {
        "recorded_utc": utc(),
        "recorded_before_first_variant_matching": True,
        "revision_stage": "after_v1_name_family_coverage_review_before_any_sequence_search_or_origin_inference",
        "sequence_search_or_origin_inference_performed_before_revision": False,
        "v1_name_family_coverage_statistics_were_reviewed": True,
        "reason": ("v1 prohibited numbered suffix expansion, concentrating zero matches in groups "
                   "whose database naming uses numbered variants, while groups with same-granularity "
                   "CARD family fields had another coverage path. This is a naming-rule coverage "
                   "asymmetry, not evidence that the databases lack those genes."),
        "old_rule": "name and family layers only; no numbered variant expansion",
        "new_rule": ("add an independent variant layer: escaped base plus one suffix of dot+digits, "
                     "hyphen+digit+alphanumerics, or direct digits only for bases ending in an ASCII letter"),
        "approved_boundaries": {
            "direct_digits_only_for_letter_ending_bases": True,
            "CTX_M_combination_groups_variant_disabled": sorted(CTX_GROUPS),
            "other_combination_and_like_groups_use_only_v1_explicit_bases": True,
            "OqxAB_not_split": True,
            "no_alias_addition_from_diagnostics": True,
        },
        "v1_acceptance_summary": {
            "matched_group_record_relations": v1_acceptance["matched_group_record_relations"],
            "groups_with_any_match": v1_acceptance["groups_with_any_match"],
            "zero_match_groups": v1_acceptance["zero_match_groups"],
        },
        "diagnostic_addition": {
            "recorded_utc": utc(),
            "is_not_a_matching_rule": True,
            "scope": "only group-database pairs with zero v2 three-layer union matches",
            "label": "candidate near-miss names for human adjudication",
            "cannot_change_hits_union_zero_status_or_alias_whitelist": True,
        },
        "input_fingerprints": context["before"],
    }
    save_json(OUT / "provenance/deviation_record.json", record)
    return record


def prepare():
    before = protect_inputs()
    reviewed, confirmed, groups, controls, title = origin_context()
    native = {db: load_rows(REF / f"tables/{db}_fasta_records.tsv")
              for db in ["CARD", "ResFinder"]}
    assert len(native["CARD"]) == 12744 and len(native["ResFinder"]) == 6424
    keys = [r["record_key"] for rows in native.values() for r in rows]
    assert len(keys) == len(set(keys)) == 19168
    assert all(r["mobility_status"] == "unknown" for rows in native.values() for r in rows)
    assert all(r["gene_family_raw"] == "NULL" for r in native["ResFinder"])
    rules = construct_rules(groups, controls, title, native)
    assert len(rules) == 37
    assert sum(not r["variant_layer_enabled"] for r in rules) == 2
    assert sum(r["variant_layer_enabled"] for r in rules) == 35
    assert all(r["variant_layer_reason"] for r in rules)
    context = {"before": before, "reviewed": reviewed, "confirmed": confirmed, "groups": groups,
               "controls": controls, "title": title, "native": native, "rules": rules,
               "lookup": build_lookup(rules)}
    context["deviation"] = write_deviation(context)
    save_tsv(OUT / "group_matching_rules.tsv", rules)
    return context


def pilot(context):
    records = []
    for db, rows in context["native"].items():
        records.extend(rows[:20])
        records.extend(r for r in rows if any(
            comparison_key(v) in {comparison_key(x) for x in
                                  ["aph(3')-IV", "MCR-3.1", "QnrB19", "tet(X4)", "OqxA"]}
            for v in native_values(r)["name"]))
    for row in records:
        hit = match_native_row(row, context["lookup"])
        for group, evidence in hit.items():
            for e in evidence:
                if e["layer"] == "variant":
                    assert re.fullmatch(e["full_pattern"], e["native_value"], re.IGNORECASE)
                else:
                    assert comparison_key(e["native_value"]) == comparison_key(e["allowed_value"])
            if group == FLAG_GROUP:
                assert all("vi" not in comparison_key(e["native_value"]).split("-")[-1]
                           for e in evidence)
    return {"real_record_pilot_occurrences": len(records), "no_sequence_content_read": True}


def count_layer(records, layer, db):
    if layer == "family" and db == "ResFinder":
        return {suffix: None for suffix in [
            "occurrences", "unique_original_ids", "DNA_occurrences", "protein_occurrences",
            "DNA_unique_original_ids", "protein_unique_original_ids",
            "official_aggregate_occurrences", "class_file_occurrences"]}
    subset = records if layer == "union" else [r for r in records if layer in json.loads(r["matched_layers_json"])]
    out = {"occurrences": len(subset),
           "unique_original_ids": len({r["original_identifier"] for r in subset})}
    for molecule in ["DNA", "protein"]:
        block = [r for r in subset if r["molecule_type_native_file"] == molecule]
        out[molecule + "_occurrences"] = len(block)
        out[molecule + "_unique_original_ids"] = len({r["original_identifier"] for r in block})
    out["official_aggregate_occurrences"] = sum(r["source_file_role"] == "official_aggregate" for r in subset)
    out["class_file_occurrences"] = sum(r["source_file_role"] == "native_class_file" for r in subset)
    return out


def full_match(context):
    matched, by_group = [], defaultdict(list)
    rules_by_group = {r["ARG_group"]: r for r in context["rules"]}
    for db, rows in context["native"].items():
        for source in rows:
            found = match_native_row(source, context["lookup"])
            for group, evidence in found.items():
                row = {
                    "ARG_group": group, "database": db, "record_key": source["record_key"],
                    "original_identifier": source["original_identifier"],
                    "original_header": source["original_header"],
                    "source_file": source["source_file"], "record_ordinal": source["record_ordinal"],
                    "molecule_type_native_file": source["molecule_type_native_file"],
                    "source_file_role": source.get("source_file_role", "native_molecule_file"),
                    "native_gene_name_values_raw_json": pack(native_values(source)["name"]),
                    "native_gene_family_values_raw_json": pack(native_values(source)["family"]),
                    "matched_layers_json": pack(sorted({e["layer"] for e in evidence})),
                    "match_evidence_json": pack(evidence),
                    "native_annotation_source_file": source["native_annotation_source_file"],
                    "native_annotation_records_json": source["native_annotation_records_json"],
                    "database_version_raw": source["database_version"],
                    "fixed_commit": source.get("fixed_commit"),
                    "original_ARO_identifier": source.get("original_ARO_identifier"),
                    "source_file_sha256": source["source_file_sha256"],
                    "source_requested_url": source["source_requested_url"],
                    "library_record_mobility_status": source["mobility_status"],
                    "study_scope_mobility": "mobile_ARG_by_Ebmeyer2021_study_definition",
                    "control_label": context["controls"][group],
                    "control_is_descriptive_not_a_gate": True,
                    **identity_fields(group, context["title"]),
                }
                matched.append(row)
                by_group[(group, db)].append(row)
    assert len({(r["ARG_group"], r["record_key"]) for r in matched}) == len(matched)
    summary = []
    for group in context["groups"]:
        for db in ["CARD", "ResFinder"]:
            records = by_group[(group, db)]
            row = {
                "ARG_group": group, "database": db,
                "control_label": context["controls"][group],
                "control_is_descriptive_not_a_gate": True,
                "study_scope_mobility": "mobile_ARG_by_Ebmeyer2021_study_definition",
                "library_record_mobility_status": "unknown_unchanged",
                "family_field_available": db == "CARD",
                "family_mapping_status": (
                    "native_family_field_absent" if db == "ResFinder" else
                    "explicit_same_granularity_whitelist" if group in EXACT_FAMILIES
                    else "no_authorized_same_granularity_family_mapping"),
                "variant_layer_enabled": rules_by_group[group]["variant_layer_enabled"],
                "variant_layer_reason": rules_by_group[group]["variant_layer_reason"],
                "mapping_coverage_status": "matched_under_explicit_rules" if records else "zero_matches_under_explicit_rules_not_proof_of_absence",
                "additional_unlisted_member_assignment": (
                    "not_inferred_beyond_explicit_CARD_family" if db == "CARD" and group in EXACT_FAMILIES
                    else "unresolved_not_inferred"),
                "rule_explicit_name_members_json": rules_by_group[group]["explicit_name_members_json"],
                "rule_native_bla_aliases_json": pack(json.loads(
                    rules_by_group[group]["native_bla_aliases_by_database_json"])[db]),
                "rule_exact_family_whitelist_json": rules_by_group[group]["exact_CARD_family_whitelist_json"]
                    if db == "CARD" else pack([]),
                "rule_variant_bases_json": pack(json.loads(
                    rules_by_group[group]["variant_bases_by_database_json"])[db]),
                **identity_fields(group, context["title"]),
            }
            for layer in ["name", "family", "variant", "union"]:
                row.update({layer + "_" + k: v for k, v in count_layer(records, layer, db).items()})
            summary.append(row)
    return matched, summary


def compare_v1(context, matched, summary):
    v1_rules = load_rows(V1 / "group_matching_rules.tsv")
    v1_matched = load_rows(V1 / "matched_reference_records.tsv")
    v1_summary = load_rows(V1 / "group_reference_summary.tsv")
    current_rules = load_rows(OUT / "group_matching_rules.tsv")
    v1_rule_map = {r["ARG_group"]: r for r in v1_rules}
    for rule in current_rules:
        old = v1_rule_map[rule["ARG_group"]]
        for key in ["explicit_name_members_json", "native_bla_aliases_by_database_json",
                    "exact_CARD_family_whitelist_json", "name_rule", "family_rule"]:
            assert rule[key] == old[key]
    # Name/family parity: a relation counts as name/family if it matches EITHER layer,
    # regardless of whether the new variant layer also matches (e.g. CARD "ACC-1" matches
    # both the ACC family whitelist and the ACC + -1 variant pattern in v2).
    v1_rel = {(r["ARG_group"], r["record_key"]) for r in v1_matched
              if set(json.loads(r["matched_layers_json"])) & {"name", "family"}}
    v2_nf = {(r["ARG_group"], r["record_key"]) for r in matched
             if set(json.loads(r["matched_layers_json"])) & {"name", "family"}}
    assert v1_rel == v2_nf
    v2_rel = {(r["ARG_group"], r["record_key"]) for r in matched}
    assert v1_rel <= v2_rel
    v1_by = {(r["ARG_group"], r["database"]): r for r in v1_summary}
    differences = []
    for row in summary:
        key = (row["ARG_group"], row["database"])
        old = v1_by[key]
        new_rel = {r["record_key"] for r in matched if (r["ARG_group"], r["database"]) == key}
        old_rel = {r["record_key"] for r in v1_matched if (r["ARG_group"], r["database"]) == key}
        added = new_rel - old_rel
        differences.append({
            "ARG_group": key[0], "database": key[1],
            "v1_union_occurrences": int(old["union_occurrences"]),
            "v2_union_occurrences": row["union_occurrences"],
            "net_new_union_occurrences": len(added),
            "net_new_unique_original_ids": len({r["original_identifier"] for r in matched
                                                if (r["ARG_group"], r["database"]) == key
                                                and r["record_key"] in added}),
            "v1_zero_union": not old_rel,
            "v2_zero_union": not new_rel,
            "variant_layer_newly_rescued_group_database_pair": not old_rel and bool(new_rel),
            "variant_layer_enabled": row["variant_layer_enabled"],
            "variant_layer_reason": row["variant_layer_reason"],
            "net_new_record_keys_json": pack(sorted(added)),
            **identity_fields(key[0], context["title"]),
        })
    return differences, v1_rel, v2_rel


def core(value):
    return "".join(c for c in value.casefold() if c.isalnum())


def difference_types(native, base):
    labels = set()
    if any(unicodedata.category(c).startswith("P") and c in "()[]{}⟨⟩" for c in native):
        labels.add("parentheses")
    if any(c.isspace() for c in native):
        labels.add("space")
    if any(unicodedata.category(c) == "Pd" for c in native):
        labels.add("hyphen")
    if native.casefold() != native:
        labels.add("case")
    if any(unicodedata.category(c).startswith("P") and unicodedata.category(c) != "Pd"
           and c not in "()[]{}⟨⟩" for c in native):
        labels.add("other_punctuation")
    native_core, base_core = core(native), core(base)
    if native_core != base_core and native_core.startswith(base_core):
        labels.add("other")
    if not labels:
        labels.add("other")
    explanation = []
    if "parentheses" in labels:
        explanation.append("parentheses removed only for diagnostic core comparison")
    if "space" in labels:
        explanation.append("whitespace removed only for diagnostic core comparison")
    if "hyphen" in labels:
        explanation.append("dash removed only for diagnostic core comparison")
    if "case" in labels:
        explanation.append("case differs in the compared core")
    if "other_punctuation" in labels:
        explanation.append("other punctuation removed only for diagnostic core comparison")
    if "other" in labels:
        explanation.append("additional alphanumeric suffix or unclassified symbol difference")
    return sorted(labels), "; ".join(explanation)


def diagnostics(context, summary):
    zero_pairs = {(r["ARG_group"], r["database"]) for r in summary if r["union_occurrences"] == 0}
    rules = {r["ARG_group"]: r for r in context["rules"]}
    candidates, diagnostic_summary = [], []
    for group, db in sorted(zero_pairs, key=lambda x: (context["groups"].index(x[0]), x[1])):
        rule = rules[group]
        aliases = json.loads(rule["native_bla_aliases_by_database_json"])[db]
        bases = sorted(set(json.loads(rule["explicit_name_members_json"]) + aliases))
        if group in COMBINATIONS:
            bases = sorted(set(COMBINATIONS[group] + aliases))
        elif group in LIKE_GROUPS:
            bases = sorted(set([group[:-5]] + aliases))
        base_cores = {b: core(b) for b in bases if core(b)}
        by_name = {}
        for source in context["native"][db]:
            for native_name in dict.fromkeys(native_values(source)["name"]):
                native_core = core(native_name)
                if not native_core:
                    continue
                matched_bases = [b for b, bc in base_cores.items()
                                 if native_core == bc or native_core.startswith(bc)]
                if not matched_bases:
                    continue
                entry = by_name.setdefault(native_name, {"occurrences": [], "bases": set()})
                entry["occurrences"].append({
                    "source_file": source["source_file"], "record_ordinal": int(source["record_ordinal"]),
                    "record_key": source["record_key"], "original_identifier": source["original_identifier"]})
                entry["bases"].update(matched_bases)
        ordered = sorted(by_name)
        shown = ordered[:20]
        all_labels, all_explanations = set(), set()
        for name in shown:
            entry = by_name[name]
            base_details = []
            for base in sorted(entry["bases"]):
                labels, explanation = difference_types(name, base)
                all_labels.update(labels)
                all_explanations.add(explanation)
                base_details.append({"allowed_base": base, "base_core": core(base),
                                     "native_core": core(name), "difference_types": labels,
                                     "difference_explanation": explanation})
            representative = sorted(entry["occurrences"], key=lambda x: (x["source_file"], x["record_ordinal"], x["record_key"]))[0]
            candidates.append({
                "ARG_group": group, "database": db,
                "candidate_status": "candidate near-miss names for human adjudication",
                "not_a_match": True,
                "does_not_change_any_layer_union_or_zero_status": True,
                "original_database_name_raw": name,
                "native_name_field": "ARO Name" if db == "CARD" else "native_header_gene_token_raw",
                "representative_source_file": representative["source_file"],
                "representative_record_ordinal": representative["record_ordinal"],
                "representative_record_key": representative["record_key"],
                "all_occurrences_json": pack(entry["occurrences"]),
                "matched_allowed_bases_json": pack(sorted(entry["bases"])),
                "diagnostic_basis_json": pack(base_details),
                "difference_types_json": pack(sorted(set().union(*(d["difference_types"] for d in base_details)))),
                "difference_explanation": " | ".join(sorted(all_explanations)),
                "diagnostic_rule": "casefold_then_remove_all_non_alphanumeric; native core equals or starts with allowed base core",
                "no_alias_or_rule_added": True,
                **identity_fields(group, context["title"]),
            })
        diagnostic_summary.append({
            "ARG_group": group, "database": db,
            "formal_three_layer_union_occurrences": 0,
            "distinct_candidate_names_total": len(ordered),
            "candidate_names_shown": len(shown),
            "display_limit_per_group_database": 20,
            "truncated": len(ordered) > 20,
            "candidate_status": "candidate near-miss names for human adjudication",
            "not_a_match": True,
            "zero_candidate_names_does_not_prove_absence": True,
            **identity_fields(group, context["title"]),
        })
    return candidates, diagnostic_summary


def write_report(context, matched, summary, differences, candidates, diagnostic_summary):
    by = {(r["ARG_group"], r["database"]): r for r in summary}
    layer_groups = {db: {layer: sum(r["database"] == db and r[layer + "_occurrences"] not in (0, None)
                                    for r in summary)
                         for layer in ["name", "family", "variant", "union"]}
                    for db in ["CARD", "ResFinder"]}
    variant_total = {db: sum(r["variant_occurrences"] for r in summary if r["database"] == db)
                     for db in ["CARD", "ResFinder"]}
    new_pairs = [d for d in differences if d["variant_layer_newly_rescued_group_database_pair"]]
    new_groups = {db: sorted({d["ARG_group"] for d in new_pairs if d["database"] == db})
                  for db in ["CARD", "ResFinder"]}
    zero = {db: [r["ARG_group"] for r in summary if r["database"] == db and r["union_occurrences"] == 0]
            for db in ["CARD", "ResFinder"]}
    lines = [
        "# H1b第一阶段v2：37组ARG的三层名称／家族／变体覆盖核对",
        "",
        "## 范围与规则修订",
        "",
        "本次仍是方法验证前的参考覆盖核对，不是发现性研究。规则修订发生在查看v1名称覆盖之后、任何序列检索与起源推断之前；偏离记录已先于首次变体匹配保存。",
        "v1禁止编号扩展，使零命中集中于以编号变体命名的组；这是命名规则覆盖不对称，不是数据库缺少这些基因的证据。新增变体层只接受完整基名加一段批准的编号后缀。",
        "名称、家族、变体三层分别计数并给并集；同一组同一原始记录跨层只计一次。ResFinder没有家族字段，家族层为NULL（不适用）。",
        "全部37组按Ebmeyer研究对象定义纳入；两库19,168次原始FASTA出现的移动性仍为unknown。30／7对照仅描述性，不阻断。现有授权来源不能界定“尚无已知起源的可移动ARG”全集；更大的“96%未知起源”问题留待另行立项。",
        "",
        "## 三层命中组数",
        "",
        "| 数据库 | 名称层 | 家族层 | 变体层 | 三层并集 |",
        "|---|---:|---:|---:|---:|",
    ]
    for db in ["CARD", "ResFinder"]:
        lines.append(f"| {db} | {layer_groups[db]['name']} | "
                     f"{layer_groups[db]['family'] if db == 'CARD' else 'NULL'} | "
                     f"{layer_groups[db]['variant']} | {layer_groups[db]['union']} |")
    lines.extend([
        "",
        "## 变体层新增",
        "",
        f"- 变体层自身命中：CARD {variant_total['CARD']}次组—记录关系，ResFinder {variant_total['ResFinder']}次。",
        f"- 相对v1并集净新增组：CARD {len(new_groups['CARD'])}组（{'、'.join(new_groups['CARD']) or '无'}）；ResFinder {len(new_groups['ResFinder'])}组（{'、'.join(new_groups['ResFinder']) or '无'}）。",
        f"- 相对v1并集净新增条目：CARD {sum(d['net_new_union_occurrences'] for d in differences if d['database']=='CARD')}次组—记录关系；ResFinder {sum(d['net_new_union_occurrences'] for d in differences if d['database']=='ResFinder')}次。",
        "",
        "## 修订后仍零命中",
        "",
        f"- CARD（{len(zero['CARD'])}组）：" + "、".join(zero["CARD"]) + "。",
        f"- ResFinder（{len(zero['ResFinder'])}组）：" + "、".join(zero["ResFinder"]) + "。",
        "零命中只表示既定三层规则未命中，不能证明数据库不存在该组。",
        "",
        "## 逐组三层并集计数",
        "",
        "| ARG组 | 对照 | CARD DNA | CARD蛋白 | ResFinder唯一ID | ResFinder全部出现 |",
        "|---|---|---:|---:|---:|---:|",
    ])
    for g in context["groups"]:
        c, r = by[g, "CARD"], by[g, "ResFinder"]
        label = "阳性" if context["controls"][g].startswith("positive") else "阴性"
        if g == FLAG_GROUP:
            label += "；身份存疑"
        lines.append(f"| {g} | {label} | {c['union_DNA_occurrences']} | {c['union_protein_occurrences']} | "
                     f"{r['union_unique_original_ids']} | {r['union_occurrences']} |")
    lines.extend([
        "",
        "## 原文身份问题（单列）",
        "",
        f"原表组名`{FLAG_GROUP}`，其引文标题为“{context['title']}”。这是原文内部不一致，非本次转录错误；保留IV，不改名、不合并VI，后续检索前必须复核身份。",
        "",
        "## 隔离的人工候选诊断",
        "",
        "仅对三层并集仍为零的组×库生成`candidate near-miss names for human adjudication`。候选按原始名称去重，最多展示20个，保留全部出现位置；剥除非字母数字仅用于诊断核心比较。",
        "这些候选**不是匹配、不是别名、不是任何层的证据**，不改变命中数、并集或零命中状态，也不写回参考库。本轮不据此增补规则。",
        f"诊断覆盖{len(diagnostic_summary)}个零命中组×库，展示{len(candidates)}个不同候选名称；详见`near_miss_candidates.tsv`与`near_miss_zero_pair_summary.tsv`。",
        "",
        "## 验收与停止",
        "",
        "v1名称／家族规则及每条关系精确不变，v2正式并集为其超集。所有新交付独立读回并重算；输入与旧保护状态未变。未读取序列内容，未做序列比对、检索、搜索库建立、起源推断或全库扩展；未自动发布或冻结。完成后暂停。",
    ])
    save_bytes(OUT / "report_H1b_stage1_name_mapping_v2.md", ("\n".join(lines) + "\n").encode())


def validate(context, matched, summary, differences, candidates, diagnostic_summary):
    assert len(context["rules"]) == 37 and len(summary) == 74
    assert Counter(r["control_label"] for r in context["rules"]) == {
        "positive_author_confirmed": 30, "negative_author_unconfirmed": 7}
    originals = {r["record_key"]: r for rows in context["native"].values() for r in rows}
    saved_matched = load_rows(OUT / "matched_reference_records.tsv")
    assert len(saved_matched) == len(matched)
    assert len({(r["ARG_group"], r["record_key"]) for r in saved_matched}) == len(saved_matched)
    for row in saved_matched:
        source = originals[row["record_key"]]
        assert row["library_record_mobility_status"] == source["mobility_status"] == "unknown"
        assert row["original_identifier"] == source["original_identifier"]
        assert row["original_header"] == source["original_header"]
        evidence = json.loads(row["match_evidence_json"])
        assert evidence == match_native_row(source, context["lookup"])[row["ARG_group"]]
        for e in evidence:
            if e["layer"] == "variant":
                assert re.fullmatch(e["full_pattern"], e["native_value"], re.IGNORECASE)
            else:
                assert comparison_key(e["native_value"]) == comparison_key(e["allowed_value"])
            if row["database"] == "CARD":
                annotations = json.loads(source["native_annotation_records_json"])
                assert e["native_value"] in [a["fields"][e["native_field"]] for a in annotations]
            else:
                assert e["layer"] in {"name", "variant"}
                assert e["native_value"] == source["original_header"].split()[0].split("_", 1)[0]
        assert (row["source_internal_identity_inconsistency"] == "True") == (row["ARG_group"] == FLAG_GROUP)
    reread_summary = load_rows(OUT / "group_reference_summary.tsv")
    by = defaultdict(list)
    for r in saved_matched:
        by[r["ARG_group"], r["database"]].append(r)
    for row in reread_summary:
        db, group = row["database"], row["ARG_group"]
        records = by[group, db]
        for layer in ["name", "family", "variant", "union"]:
            counts = count_layer(records, layer, db)
            for k, v in counts.items():
                assert row[layer + "_" + k] == ("NULL" if v is None else str(v))
        assert int(row["union_occurrences"]) <= len(context["native"][db])
        assert int(row["union_DNA_occurrences"]) + int(row["union_protein_occurrences"]) == int(row["union_occurrences"])
        if db == "ResFinder":
            assert int(row["union_official_aggregate_occurrences"]) + int(row["union_class_file_occurrences"]) == int(row["union_occurrences"])
            assert row["family_occurrences"] == "NULL"
        layer_counts = [int(row[x + "_occurrences"]) if row[x + "_occurrences"] != "NULL" else 0
                        for x in ["name", "family", "variant"]]
        assert max(layer_counts) <= len(records) <= sum(layer_counts)
    saved_differences = load_rows(OUT / "v1_to_v2_differences.tsv")
    assert len(saved_differences) == len(differences) == 74
    saved_candidates = load_rows(OUT / "near_miss_candidates.tsv")
    saved_diag = load_rows(OUT / "near_miss_zero_pair_summary.tsv")
    assert len(saved_candidates) == len(candidates)
    assert len(saved_diag) == len(diagnostic_summary)
    zero_pairs = {(r["ARG_group"], r["database"]) for r in reread_summary if r["union_occurrences"] == "0"}
    assert {(r["ARG_group"], r["database"]) for r in saved_diag} == zero_pairs
    assert {(r["ARG_group"], r["database"]) for r in saved_candidates} <= zero_pairs
    matched_keys = {(r["ARG_group"], r["record_key"]) for r in saved_matched}
    for row in saved_candidates:
        assert row["candidate_status"] == "candidate near-miss names for human adjudication"
        assert row["not_a_match"] == "True"
        assert (row["ARG_group"], row["representative_record_key"]) not in matched_keys
        assert row["original_database_name_raw"] not in json.loads(
            next(r for r in context["rules"] if r["ARG_group"] == row["ARG_group"])["explicit_name_members_json"])
        occurrences = json.loads(row["all_occurrences_json"])
        assert occurrences
        assert all(originals[o["record_key"]]["record_key"] == o["record_key"] for o in occurrences)
    after = {rel: fingerprint(RESULTS / rel) for rel in INPUT_RELS}
    assert context["before"] == after
    source_mobility = load_rows(REF / "tables/native_mobility_evidence.tsv")
    assert len(source_mobility) == 19168 and {r["mobility_status"] for r in source_mobility} == {"unknown"}
    deviation = json.loads((OUT / "provenance/deviation_record.json").read_text())
    assert deviation["recorded_before_first_variant_matching"]
    assert not deviation["sequence_search_or_origin_inference_performed_before_revision"]
    return {
        "input_files_unchanged": True, "input_files_checked": len(after),
        "native_mobility_unknown_unchanged_occurrences": len(source_mobility),
        "all_74_summary_rows_independently_recounted": True,
        "all_match_evidence_rechecked_against_allowed_source_fields": True,
        "v1_name_family_relations_unchanged": True,
        "diagnostics_isolated_from_formal_matches": True,
        "deviation_recorded_before_variant_matching": True,
    }


def run(context=None, matching_result=None):
    context = prepare() if context is None else context
    pilot_result = pilot(context)
    matched, summary = full_match(context) if matching_result is None else matching_result
    save_tsv(OUT / "matched_reference_records.tsv", matched)
    save_tsv(OUT / "group_reference_summary.tsv", summary)
    differences, v1_rel, v2_rel = compare_v1(context, matched, summary)
    save_tsv(OUT / "v1_to_v2_differences.tsv", differences)
    candidates, diagnostic_summary = diagnostics(context, summary)
    save_tsv(OUT / "near_miss_candidates.tsv", candidates)
    save_tsv(OUT / "near_miss_zero_pair_summary.tsv", diagnostic_summary)
    write_report(context, matched, summary, differences, candidates, diagnostic_summary)
    checks = validate(context, matched, summary, differences, candidates, diagnostic_summary)
    for name in ["h1b_name_mapping_v2.py", "test_h1b_name_mapping_v2.py"]:
        path = Path(__file__).parent / name
        save_bytes(OUT / "code" / name, path.read_bytes())
        assert fingerprint(OUT / "code" / name) == fingerprint(path)
    inventory_path = OUT / "provenance/output_checksums.tsv"
    acceptance_path = OUT / "provenance/acceptance.json"
    files = sorted(p for p in OUT.rglob("*") if p.is_file() and p not in {inventory_path, acceptance_path})
    inventory = [{"relative_path": str(p.relative_to(OUT)), **fingerprint(p)} for p in files]
    save_tsv(inventory_path, inventory)
    for row in load_rows(inventory_path):
        actual = fingerprint(OUT / row["relative_path"])
        assert actual == {"bytes": int(row["bytes"]), "md5": row["md5"], "sha256": row["sha256"]}
    layer_groups = {db: {layer: sum(r["database"] == db and r[layer + "_occurrences"] not in (0, None)
                                    for r in summary)
                         for layer in ["name", "family", "variant", "union"]}
                    for db in ["CARD", "ResFinder"]}
    new_pairs = [d for d in differences if d["variant_layer_newly_rescued_group_database_pair"]]
    receipt = {
        "scope": "37_ARG_groups_three_layer_native_name_family_variant_coverage_only",
        "CARD_version": "4.0.2", "ResFinder_VERSION": "2.6.0",
        "ResFinder_commit": "eecf0aa207594fe6d51badf808473de62b28cb06",
        "ARG_groups": 37, "group_database_summary_rows": 74,
        "descriptive_positive_groups": 30, "descriptive_negative_groups": 7,
        "matched_group_record_relations": len(matched),
        "pilot": pilot_result, "verification": checks,
        "layer_groups_with_any_match": layer_groups,
        "variant_layer_total_group_record_relations": {
            db: sum(r["variant_occurrences"] for r in summary if r["database"] == db)
            for db in ["CARD", "ResFinder"]},
        "variant_layer_net_new_groups": {
            db: sorted({d["ARG_group"] for d in new_pairs if d["database"] == db})
            for db in ["CARD", "ResFinder"]},
        "variant_layer_net_new_group_record_relations": {
            db: sum(d["net_new_union_occurrences"] for d in differences if d["database"] == db)
            for db in ["CARD", "ResFinder"]},
        "zero_match_groups_after_three_layers": {
            db: [r["ARG_group"] for r in summary if r["database"] == db and r["union_occurrences"] == 0]
            for db in ["CARD", "ResFinder"]},
        "near_miss_zero_group_database_pairs": len(diagnostic_summary),
        "near_miss_candidate_names_shown": len(candidates),
        "near_miss_candidates_are_not_matches": True,
        "source_internal_APH_IV_VI_inconsistency_preserved": True,
        "origin_inference_or_control_outcome_validation_performed": False,
        "sequence_content_read_or_compared": False,
        "sequence_search_or_annotation_started": False,
        "automatic_publication_or_freezing": False,
        "stop_after_three_layer_mapping_and_isolated_diagnostic": True,
        "output_checksums_fingerprint": fingerprint(inventory_path),
        "checksums_exclude_inventory_and_acceptance_to_avoid_self_reference": True,
        "output_file_count_in_inventory": len(files),
    }
    save_json(acceptance_path, receipt)
    assert json.loads(acceptance_path.read_text()) == receipt
    print(json.dumps(receipt, ensure_ascii=False, indent=2), flush=True)
    return receipt


if __name__ == "__main__":
    run()
