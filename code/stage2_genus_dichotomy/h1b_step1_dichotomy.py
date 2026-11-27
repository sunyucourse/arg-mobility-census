"""H1b stage 2 step 1: genus-level host-associated/environmental dichotomy table.

Method validation only. No ARG sequences, no homolog search. Frozen keyword table
(user-provided 2026-11-06, verbatim); word-boundary matching (pre-execution revision
from substring matching, recorded in the deviation record). Classification uses all
QC-passing GTDB R232 genomes; the representative level is reported in parallel.
"""
import hashlib
import json
import re
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd

RESULTS = Path("/mnt/results")
OUT = RESULTS / "04_H1b_stage2_step1_dichotomy"
RAW = RESULTS / "D1a_v1.0" / "raw"
GENOMES_PARQUET = RESULTS / "D1a_v1.0" / "genomes.parquet"
CONFIRMED = RESULTS / "02_phase2_reference_acquisition" / "origins" / "confirmed_origins.tsv"
PRIOR_PROVENANCE = RESULTS / "01_isolation_source_descriptive" / "statistics_provenance.json"

# ---------------------------------------------------------------- frozen keywords
HOST_KEYWORDS = ["gut", "intestin", "feces", "faeces", "stool", "rumen", "cecum",
                 "colon", "oral", "saliva", "dental", "plaque", "skin", "sputum",
                 "lung", "blood", "urine", "urinary", "wound", "abscess", "clinical",
                 "patient", "hospital", "milk", "mastitis", "nasal", "nares", "vagina",
                 "placenta", "biopsy", "infection", "poultry", "swine", "bovine", "canine"]
ENV_KEYWORDS = ["soil", "sediment", "seawater", "ocean", "marine", "freshwater", "lake",
                "river", "groundwater", "aquifer", "hot spring", "hydrothermal", "glacier",
                "permafrost", "desert", "rock", "subsurface", "air", "dust", "rhizosphere",
                "phyllosphere", "root nodule"]
AMBIGUOUS_KEYWORDS = ["wastewater", "sewage", "activated sludge", "compost", "manure",
                      "slurry", "food", "fermented", "bioreactor", "enrichment culture"]
# Operationalization of the frozen open class "all culture-medium and
# experimental-treatment descriptions" (published in full before execution).
AMBIGUOUS_OPEN_DETECTORS = ["medium", "media", "broth", "agar", "culture", "chemostat",
                            "incubated", "inoculated", "supplemented", "treated",
                            "treatment", "experiment"]

MULTIWORD = {"hot spring", "root nodule", "activated sludge", "enrichment culture"}
PREFIX_KEYWORDS = {"intestin"}  # sole prefix exception: keeps intestinal/intestine

MISSING_EXACT_ORIGINAL = {"none"}
MISSING_STRIP_CASEFOLD = {"", "na", "n/a", "nan", "null", "unknown", "not applicable",
                          "not collected", "missing", "-", "_"}

ALNUM = r"[^\W_]"  # Unicode letter or digit; underscore counts as a boundary


def keyword_pattern(kw):
    """Word-boundary regex for one keyword under the pre-execution revision."""
    if " " in kw:  # multi-word phrase: internal single whitespace or hyphen
        body = r"[ -]".join(re.escape(part) for part in kw.split(" "))
        return rf"(?<!{ALNUM})(?:{body})(?!{ALNUM})"
    if kw in PREFIX_KEYWORDS:
        return rf"(?<!{ALNUM}){re.escape(kw)}"  # word-initial boundary + prefix
    return rf"(?<!{ALNUM}){re.escape(kw)}(?!{ALNUM})"


def build_matchers():
    rows = []
    for cls, kws, sub in [("host_associated", HOST_KEYWORDS, "keyword"),
                          ("environmental", ENV_KEYWORDS, "keyword"),
                          ("ambiguous", AMBIGUOUS_KEYWORDS, "keyword"),
                          ("ambiguous", AMBIGUOUS_OPEN_DETECTORS, "open_class_detector")]:
        for kw in kws:
            rows.append({"class": cls, "keyword": kw, "detector_kind": sub,
                         "pattern": keyword_pattern(kw),
                         "regex": re.compile(keyword_pattern(kw))})
    return rows


MATCHERS = build_matchers()
CLASS_REGEX = {cls: re.compile("|".join(f"(?:{m['pattern']})"
                                        for m in MATCHERS if m["class"] == cls))
               for cls in ["host_associated", "environmental", "ambiguous"]}


def is_missing(raw):
    """Specified-missing expressions: 'none' exact-original; others strip/casefold exact."""
    if raw is None or (isinstance(raw, float) and pd.isna(raw)):
        return True
    if raw in MISSING_EXACT_ORIGINAL:
        return True
    return raw.strip().casefold() in MISSING_STRIP_CASEFOLD


def classify_string(raw):
    """Classify one verbatim source string.

    Returns dict(category, host_hits, env_hits, ambiguous_hits, matched_keywords).
    category: missing | no_hit | host_associated | environmental | ambiguous.
    ambiguous = ambiguous-list/open-class hit OR simultaneous host+environmental hit.
    """
    if is_missing(raw):
        return {"category": "missing", "host_hits": [], "env_hits": [],
                "ambiguous_hits": [], "matched_keywords": []}
    s = raw.strip().casefold()
    host_hits = [m["keyword"] for m in MATCHERS if m["class"] == "host_associated"
                 and m["regex"].search(s)]
    env_hits = [m["keyword"] for m in MATCHERS if m["class"] == "environmental"
                and m["regex"].search(s)]
    amb_hits = [m["keyword"] for m in MATCHERS if m["class"] == "ambiguous"
                and m["regex"].search(s)]
    if amb_hits or (host_hits and env_hits):
        cat = "ambiguous"
    elif host_hits:
        cat = "host_associated"
    elif env_hits:
        cat = "environmental"
    else:
        cat = "no_hit"
    return {"category": cat, "host_hits": host_hits, "env_hits": env_hits,
            "ambiguous_hits": amb_hits,
            "matched_keywords": host_hits + env_hits + amb_hits}


def classify_genus(qualified, host, env, ambiguous):
    """Revised rules (re-frozen 2026-11-06): original rule 1 (50% parseable-fraction
    gate) abolished; stratify by absolute parseable count n_resolvable instead.

    Returns (category, evidence_tier):
      n_resolvable = 0            -> ("unknown", "none")
      n_resolvable 1-4            -> classified, tier "low_evidence"
      n_resolvable >= 5           -> classified, tier "primary"
    Classification thresholds unchanged: host/parseable >= 0.70 -> host_associated;
    env/parseable >= 0.70 -> environmental; else mixed.
    """
    if qualified == 0:
        return "no_qualified_genomes", "none"
    n_resolvable = host + env + ambiguous
    if n_resolvable == 0:
        return "unknown", "none"
    tier = "low_evidence" if n_resolvable <= 4 else "primary"
    if host / n_resolvable >= 0.70:
        return "host_associated", tier
    if env / n_resolvable >= 0.70:
        return "environmental", tier
    return "mixed", tier


# ---------------------------------------------------------------- io helpers
def fingerprint(path):
    data = Path(path).read_bytes()
    return {"bytes": len(data), "md5": hashlib.md5(data).hexdigest(),
            "sha256": hashlib.sha256(data).hexdigest()}


def utc():
    return datetime.now(timezone.utc).isoformat()


def save_tsv(path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(path, sep="\t", index=False)


def save_json(path, obj):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(obj, ensure_ascii=False, indent=2))


def parse_gtdb_taxonomy(tax):
    out = {"gtdb_domain": None, "gtdb_phylum": None, "gtdb_genus": None}
    if not isinstance(tax, str):
        return out
    for part in tax.split(";"):
        if part.startswith("d__"):
            out["gtdb_domain"] = part[3:] or None
        elif part.startswith("p__"):
            out["gtdb_phylum"] = part[3:] or None
        elif part.startswith("g__"):
            out["gtdb_genus"] = part[3:] or None
    return out


# ---------------------------------------------------------------- execution
FULL_METADATA_FILES = ["bac120_metadata_r232.tsv.gz", "ar53_metadata_r232.tsv.gz"]
METADATA_COLS = ["accession", "checkm2_completeness", "checkm2_contamination",
                 "ncbi_isolation_source", "gtdb_taxonomy"]


def load_full_metadata():
    frames = []
    for name in FULL_METADATA_FILES:
        df = pd.read_csv(RAW / name, sep="\t", usecols=METADATA_COLS, dtype=str,
                         low_memory=False)
        df["source_file"] = name
        frames.append(df)
    df = pd.concat(frames, ignore_index=True)
    tax = df["gtdb_taxonomy"].map(parse_gtdb_taxonomy).apply(pd.Series)
    return pd.concat([df.drop(columns=["gtdb_taxonomy"]), tax], axis=1)


def load_representatives():
    df = pd.read_parquet(GENOMES_PARQUET, columns=[
        "accession", "checkm2_completeness", "checkm2_contamination",
        "ncbi_isolation_source", "gtdb_domain", "gtdb_phylum", "gtdb_genus"])
    # genomes.parquet carries prefixed ranks (g__X); strip to match parse_gtdb_taxonomy
    for col, prefix in [("gtdb_domain", "d__"), ("gtdb_phylum", "p__"), ("gtdb_genus", "g__")]:
        df[col] = df[col].map(lambda v: v[len(prefix):] if isinstance(v, str)
                              and v.startswith(prefix) else v)
        df[col] = df[col].replace({"": None})
    df["source_file"] = "genomes.parquet"
    return df


def qc_mask(df):
    c = pd.to_numeric(df["checkm2_completeness"], errors="coerce")
    x = pd.to_numeric(df["checkm2_contamination"], errors="coerce")
    return (c >= 50) & (x <= 10)  # NaN -> False -> not qualified, listed separately


def classify_level(df, level_name):
    """Classify one genome level. Returns (genus_rows, string_table, qc_counts)."""
    qualified = qc_mask(df)
    qc_counts = {"level": level_name, "genomes_total": int(len(df)),
                 "qualified": int(qualified.sum()),
                 "not_qualified_or_missing_qc": int((~qualified).sum())}
    q = df[qualified].copy()
    q["source_key"] = q["ncbi_isolation_source"].where(
        q["ncbi_isolation_source"].notna(), other=None)
    uniq = q["source_key"].value_counts(dropna=False)
    strings = []
    for value, n in uniq.items():
        raw = None if pd.isna(value) else value
        r = classify_string(raw)
        strings.append({"source_raw": raw, "genome_count": int(n), **r})
    st = pd.DataFrame(strings)
    cat_map = st.set_index("source_raw")["category"]
    # NaN key (true null) maps through the None-classified row
    q["string_category"] = q["source_key"].map(cat_map)
    null_mask = q["source_key"].isna()
    if null_mask.any():
        q.loc[null_mask, "string_category"] = "missing"
    no_genus = int(q["gtdb_genus"].isna().sum())
    qc_counts["qualified_genomes_without_gtdb_genus"] = no_genus
    # genera with zero qualified genomes: listed separately as no_qualified_genomes
    all_genera = (df.dropna(subset=["gtdb_genus"])
                    .groupby(["gtdb_domain", "gtdb_phylum", "gtdb_genus"])
                    .size().reset_index(name="genomes_total_in_level"))
    g = q.dropna(subset=["gtdb_genus"])
    agg = (g.pivot_table(index=["gtdb_domain", "gtdb_phylum", "gtdb_genus"],
                         columns="string_category", values="accession",
                         aggfunc="count", fill_value=0)
           .reset_index())
    for col in ["host_associated", "environmental", "ambiguous", "no_hit", "missing"]:
        if col not in agg.columns:
            agg[col] = 0
    agg["qualified_genomes"] = agg[["host_associated", "environmental", "ambiguous",
                                    "no_hit", "missing"]].sum(axis=1)
    agg["parseable_sources"] = agg[["host_associated", "environmental",
                                    "ambiguous"]].sum(axis=1)
    agg["parseable_fraction"] = agg["parseable_sources"] / agg["qualified_genomes"]
    # annotation_rate covariate (revised rules): reported per genus, never used for filtering
    agg["annotation_rate"] = agg["parseable_fraction"]
    agg["host_fraction_of_parseable"] = agg["host_associated"] / agg["parseable_sources"].where(agg["parseable_sources"] > 0)
    agg["environmental_fraction_of_parseable"] = agg["environmental"] / agg["parseable_sources"].where(agg["parseable_sources"] > 0)
    cat_tier = [classify_genus(r.qualified_genomes, r.host_associated,
                               r.environmental, r.ambiguous)
                for r in agg.itertuples()]
    agg["category"] = [c for c, _ in cat_tier]
    agg["evidence_tier"] = [t for _, t in cat_tier]
    zero_q = all_genera[~all_genera["gtdb_genus"].isin(agg["gtdb_genus"])].copy()
    if len(zero_q):
        zero_q = zero_q.drop(columns=["genomes_total_in_level"])
        for col in ["host_associated", "environmental", "ambiguous", "no_hit",
                    "missing", "qualified_genomes", "parseable_sources"]:
            zero_q[col] = 0
        zero_q["parseable_fraction"] = None
        zero_q["annotation_rate"] = None
        zero_q["host_fraction_of_parseable"] = None
        zero_q["environmental_fraction_of_parseable"] = None
        zero_q["category"] = "no_qualified_genomes"
        zero_q["evidence_tier"] = "none"
        agg = pd.concat([agg, zero_q[agg.columns]], ignore_index=True)
    agg["level"] = level_name
    cols = ["level", "gtdb_domain", "gtdb_phylum", "gtdb_genus", "category",
            "evidence_tier", "qualified_genomes", "parseable_sources",
            "annotation_rate", "parseable_fraction",
            "host_associated", "environmental", "ambiguous", "no_hit", "missing",
            "host_fraction_of_parseable", "environmental_fraction_of_parseable"]
    return agg[cols].sort_values(["gtdb_domain", "gtdb_phylum", "gtdb_genus"]), st, qc_counts


def category_summary(genus_rows, level):
    """Four-category counts by evidence tier (revised rules): primary and low_evidence
    reported separately, plus an all-genera view. Unknown (n_resolvable=0) and
    no_qualified_genomes carry tier 'none'."""
    rows = []
    for tier_label, sub_all in [("all_tiers", genus_rows)] + [
            (t, genus_rows[genus_rows["evidence_tier"] == t])
            for t in ["primary", "low_evidence", "none"]]:
        for cat in ["host_associated", "environmental", "mixed", "unknown",
                    "no_qualified_genomes"]:
            sub = sub_all[sub_all["category"] == cat]
            rows.append({"level": level, "evidence_tier": tier_label, "category": cat,
                         "n_genera": int(len(sub)),
                         "n_qualified_genomes": int(sub["qualified_genomes"].sum()),
                         "median_qualified_genomes_per_genus":
                             float(sub["qualified_genomes"].median()) if len(sub) else None,
                         "median_annotation_rate":
                             float(sub["annotation_rate"].median())
                             if sub["annotation_rate"].notna().any() else None})
    return rows


def domain_phylum_distribution(genus_rows, level):
    return (genus_rows.groupby(["gtdb_domain", "gtdb_phylum", "category"])
            .size().reset_index(name="n_genera")
            .assign(level=level)
            [["level", "gtdb_domain", "gtdb_phylum", "category", "n_genera"]])


def keyword_reports(st_full):
    """Per-keyword hit-string counts and top-5 most frequent original strings (full level)."""
    rows, top5 = [], []
    exploded = st_full.explode("matched_keywords")
    for m_ in MATCHERS:
        kw, cls, kind = m_["keyword"], m_["class"], m_["detector_kind"]
        hit = st_full[st_full["matched_keywords"].map(lambda ks: kw in ks)]
        rows.append({"class": cls, "keyword": kw, "detector_kind": kind,
                     "unique_strings_hit": int(len(hit)),
                     "genome_occurrences": int(hit["genome_count"].sum())})
        top = hit.sort_values(["genome_count", "source_raw"],
                              ascending=[False, True]).head(5)
        for rank, r in enumerate(top.itertuples(), 1):
            top5.append({"class": cls, "keyword": kw, "rank": rank,
                         "source_raw": r.source_raw, "genome_count": int(r.genome_count)})
    return rows, top5
