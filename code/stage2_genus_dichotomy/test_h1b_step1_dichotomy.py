"""Format and rule tests for the step-1 dichotomy module; no biological findings."""
import importlib.util
from pathlib import Path

spec = importlib.util.spec_from_file_location(
    "h1b_s1", Path(__file__).with_name("h1b_step1_dichotomy.py"))
m = importlib.util.module_from_spec(spec)
spec.loader.exec_module(m)


def cat(s):
    return m.classify_string(s)["category"]


def test_frozen_table_counts_and_no_additions():
    assert len(m.HOST_KEYWORDS) == 35
    assert len(m.ENV_KEYWORDS) == 22
    assert len(m.AMBIGUOUS_KEYWORDS) == 10
    assert len(m.AMBIGUOUS_OPEN_DETECTORS) == 12
    assert len(set(m.HOST_KEYWORDS) & set(m.ENV_KEYWORDS)) == 0


def test_word_boundary_blocks_confirmed_collisions():
    for s in ["colony", "instrument", "coral", "airway", "hair", "industrial",
              "driver", "Rockefeller", "flake"]:
        assert cat(s) == "no_hit", s


def test_word_boundary_positive_hits():
    assert cat("colon") == "host_associated"
    assert cat("human gut sample") == "host_associated"
    assert cat("soil") == "environmental"
    assert cat("river sediment") == "environmental"  # both river and sediment hit env
    assert cat("(feces)") == "host_associated"  # punctuation is a boundary


def test_intestin_prefix_exception():
    assert cat("intestinal") == "host_associated"
    assert cat("intestine") == "host_associated"
    assert cat("intestinal tract") == "host_associated"
    # prefix exception still requires a word-initial boundary
    assert cat("spleenintestinal") == "no_hit"


def test_multiword_phrases_space_or_hyphen():
    assert cat("hot spring") == "environmental"
    assert cat("hot-spring") == "environmental"
    assert cat("hot  spring") == "no_hit"  # double space not allowed
    assert cat("enrichment culture") == "ambiguous"
    assert cat("enrichment-culture") == "ambiguous"
    assert cat("activated sludge") == "ambiguous"
    assert cat("root nodule") == "environmental"


def test_dual_hit_and_ambiguous_dominance():
    assert cat("soil and feces") == "ambiguous"  # host + environmental
    assert cat("hospital wastewater") == "ambiguous"  # ambiguous list dominates
    assert cat("wastewater") == "ambiguous"
    assert cat("compost") == "ambiguous"


def test_open_class_detectors():
    assert cat("LB medium") == "ambiguous"
    assert cat("agar plate") == "ambiguous"
    assert cat("culture collection") == "ambiguous"
    assert cat("treated with antibiotics") == "ambiguous"


def test_missing_tokens():
    for s in ["none", "NA", "n/a", "Unknown", "not applicable", "missing", "-", "", None]:
        assert cat(s) == "missing", s
    assert cat("None of the above") != "missing"  # exact-original rule for 'none'


def test_genus_revised_rules_n_resolvable_strata():
    # revised rules (re-frozen 2026-11-06): rule 1 abolished; strata by absolute count
    # n_resolvable = 0 -> unknown regardless of qualified genome count
    assert m.classify_genus(10000, 0, 0, 0) == ("unknown", "none")
    # n_resolvable 1-4 -> classified, low_evidence tier
    assert m.classify_genus(10000, 3, 1, 0) == ("host_associated", "low_evidence")
    assert m.classify_genus(5, 1, 0, 0) == ("host_associated", "low_evidence")  # 1/1 = 1.0
    # n_resolvable >= 5 -> primary tier
    assert m.classify_genus(10, 7, 1, 2) == ("host_associated", "primary")   # 7/10 = 0.70
    assert m.classify_genus(10, 1, 7, 2) == ("environmental", "primary")
    assert m.classify_genus(10, 4, 4, 2) == ("mixed", "primary")
    assert m.classify_genus(10, 6, 2, 2) == ("mixed", "primary")             # 6/10 < 0.70
    # ambiguous counts in the parseable denominator; 0.70 threshold untouched
    assert m.classify_genus(10, 7, 0, 3) == ("host_associated", "primary")   # 7/10 = 0.70
    assert m.classify_genus(10, 6, 0, 4) == ("mixed", "primary")             # 6/10 < 0.70
    # low_evidence boundary: n_resolvable = 4 vs 5
    assert m.classify_genus(10, 2, 1, 1)[1] == "low_evidence"                # n=4
    assert m.classify_genus(10, 3, 1, 1)[1] == "primary"                     # n=5
    # zero qualified genomes
    assert m.classify_genus(0, 0, 0, 0) == ("no_qualified_genomes", "none")


def test_casefold_and_strip_before_matching():
    assert cat("  Soil  ") == "environmental"
    assert cat("FECES") == "host_associated"
