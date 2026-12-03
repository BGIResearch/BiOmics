import subprocess
import sys
from pathlib import Path

import networkx as nx
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

import networkx as nx
from reasoning import (
    _aggregate_scored,
    _coerce_bool_value,
    _entity_in_text,
    infer_polarity,
    normalize_evidence_df,
    score_evidence_df,
)
from rankgraph import infer_terminal_node_prefix, rank


def test_multihop_normalization_preserves_edge_metadata_and_weak_co_mentions():
    df = pd.DataFrame([
        {
            "path.0.name": "GeneA",
            "path.0.type": "Gene",
            "path.1.relation": "co_mentioned",
            "path.1.info_source": "PubMed text-mined",
            "path.1.info_source_length": 1,
            "path.1.relation_confidence": 0.9,
            "path.1.original_relation": "GeneA and ProteinB appeared in the same abstract",
            "path.1.condition": "disease context",
            "path.2.name": "ProteinB",
            "path.2.type": "Protein",
            "path.3.relation": "participate_in",
            "path.3.info_source": "Reactome",
            "path.3.relation_confidence": 0.95,
            "path.3.original_relation": "ProteinB participates in PathwayC",
            "path.4.name": "PathwayC",
            "path.4.type": "Pathway",
        },
        {
            "path.0.name": "GeneA",
            "path.0.type": "Gene",
            "path.1.relation": "pharmaco_effect_on",
            "path.1.info_source": "DrugBank",
            "path.1.relation_confidence": 0.92,
            "path.1.original_relation": "GeneA targeted by DrugD",
            "path.2.name": "DrugD",
            "path.2.type": "Chemical",
        },
    ])
    evidence = normalize_evidence_df(df, provenance_file="unit.csv")
    assert len(evidence) == 3
    assert {"path_hops", "edge_position", "original_relation", "condition", "evidence_group", "answer_role"}.issubset(evidence.columns)
    weak = evidence[evidence["relation"].eq("co_mentioned")].iloc[0]
    assert weak["manual_review_required"] is True or str(weak["manual_review_required"]).lower() == "true"
    assert str(weak["evidence_strength"]).startswith("weak")
    assert weak["evidence_group"] == "weak_trace"
    assert weak["answer_role"] == "weak_trace"

    scored = score_evidence_df(evidence)
    weak_score = scored.loc[scored["relation"].astype(str).str.contains("co_mentioned"), "evidence_score"].max()
    assert weak_score <= 0.40


def test_mixed_onehop_multihop_rows_have_row_specific_path_hops():
    df = pd.DataFrame([
        {
            "path.0.name": "GeneA",
            "path.0.type": "Gene",
            "path.1.relation": "pharmaco_effect_on",
            "path.1.info_source": "DrugBank",
            "path.1.original_relation": "GeneA targeted by DrugD",
            "path.2.name": "DrugD",
            "path.2.type": "Chemical",
        },
        {
            "path.0.name": "GeneA",
            "path.0.type": "Gene",
            "path.1.relation": "interact_with",
            "path.1.info_source": "BioGRID_hs",
            "path.1.original_relation": "GeneA interacts with ProteinB",
            "path.2.name": "ProteinB",
            "path.2.type": "Protein",
            "path.3.relation": "participate_in",
            "path.3.info_source": "Reactome",
            "path.3.original_relation": "ProteinB participates in PathwayC",
            "path.4.name": "PathwayC",
            "path.4.type": "Pathway",
        },
    ])
    evidence = normalize_evidence_df(df, provenance_file="mixed.csv")
    onehop = evidence[evidence["target"].eq("DrugD")].iloc[0]
    assert onehop["path_hops"] == 1
    assert onehop["evidence_kind"] == "kg_edge"
    path_edges = evidence[evidence["path_hops"].eq(2)]
    assert len(path_edges) == 2


def test_inhibition_is_effect_direction_not_negative_evidence():
    evidence = pd.DataFrame([
        {
            "source": "DrugA",
            "relation": "pharmaco_effect_on",
            "target": "EGFR",
            "confidence": 0.9,
            "info_source": "DrugBank",
            "info_source_count": 1,
            "evidence_text": "DrugA inhibits EGFR kinase activity.",
            "evidence_strength": "direct",
        }
    ])
    scored = score_evidence_df(evidence)
    row = scored.iloc[0]
    assert row["evidence_polarity"] == "positive"
    assert row["effect_direction"] == "inhibitory"


def test_rankgraph_auto_uses_terminal_multihop_node():
    df = pd.DataFrame([
        {
            "path.0.name": "GeneA",
            "path.0.id": "G1",
            "path.0.type": "Gene",
            "path.1.relation": "interact_with",
            "path.1.info_source": "BioGRID_hs",
            "path.1.info_source_length": 1,
            "path.1.relation_confidence": 0.8,
            "path.2.name": "ProteinB",
            "path.2.id": "P1",
            "path.2.type": "Protein",
            "path.3.relation": "participate_in",
            "path.3.info_source": "Reactome",
            "path.3.info_source_length": 1,
            "path.3.relation_confidence": 0.9,
            "path.4.name": "PathwayC",
            "path.4.id": "PW1",
            "path.4.type": "Pathway",
        }
    ])
    assert infer_terminal_node_prefix(df) == "path.4"
    ranked = rank(df, metrics=["match_count"], target_index="auto")
    assert ranked.iloc[0]["path.2.name"] == "PathwayC"


def test_explain_reports_global_strength_summary_and_co_mentioned_only_warning(tmp_path):
    evidence = pd.DataFrame([
        {
            "evidence_id": "e1",
            "source": "GeneA",
            "relation": "co_mentioned",
            "target": "DiseaseX",
            "confidence": 0.6,
            "info_source": "PubMed text-mined",
            "info_source_count": 1,
            "original_relation": "GeneA and DiseaseX appeared in the same sentence.",
            "evidence_text": "GeneA and DiseaseX appeared in the same sentence.",
        }
    ])
    path = tmp_path / "evidence.csv"
    evidence.to_csv(path, index=False)
    result = subprocess.run(
        [
            sys.executable,
            str(ROOT / "scripts" / "reasoning.py"),
            "explain",
            "-e",
            str(path),
            "--target",
            "DiseaseX",
        ],
        cwd=str(ROOT),
        text=True,
        check=True,
        capture_output=True,
    )
    assert "## Evidence strength summary" in result.stdout
    assert "weak_co_mentioned_review_required" in result.stdout
    assert "Review required: this claim is supported only by co-mentioned/text-mined evidence." in result.stdout


def test_source_quality_aligns_clinicaltrials_drugcentral_repodb_and_guards_websearch():
    df = pd.DataFrame([
        {
            "path.0.name": "DrugA",
            "path.0.type": "Chemical",
            "path.1.relation": "pharmaco_effect_on",
            "path.1.info_source": "['CLINICALTRAILS:NCT01234567']",
            "path.1.original_relation": "DrugA tested in DiseaseX.",
            "path.2.name": "DiseaseX",
            "path.2.type": "Disease",
        },
        {
            "path.0.name": "DrugB",
            "path.0.type": "Chemical",
            "path.1.relation": "pharmaco_effect_on",
            "path.1.info_source": "CLINICALTRIALS:NCT999",
            "path.1.original_relation": "DrugB tested in DiseaseX.",
            "path.2.name": "DiseaseX",
            "path.2.type": "Disease",
        },
        {
            "path.0.name": "DrugC",
            "path.0.type": "Chemical",
            "path.1.relation": "pharmaco_effect_on",
            "path.1.info_source": "ClinicalTrails",
            "path.1.original_relation": "DrugC tested in DiseaseX.",
            "path.2.name": "DiseaseX",
            "path.2.type": "Disease",
        },
        {
            "path.0.name": "DrugD",
            "path.0.type": "Chemical",
            "path.1.relation": "pharmaco_effect_on",
            "path.1.info_source": "DRUGCENTRAL",
            "path.1.original_relation": "DrugD treats DiseaseX.",
            "path.2.name": "DiseaseX",
            "path.2.type": "Disease",
        },
        {
            "path.0.name": "DrugE",
            "path.0.type": "Chemical",
            "path.1.relation": "pharmaco_effect_on",
            "path.1.info_source": "REPODB",
            "path.1.original_relation": "DrugE repurposed for DiseaseX.",
            "path.2.name": "DiseaseX",
            "path.2.type": "Disease",
        },
        {
            "path.0.name": "DrugF",
            "path.0.type": "Chemical",
            "path.1.relation": "pharmaco_effect_on",
            "path.1.info_source": "IUPHAR",
            "path.1.original_relation": "DrugF modulates TargetY.",
            "path.2.name": "TargetY",
            "path.2.type": "Protein",
        },
        {
            "path.0.name": "DrugG",
            "path.0.type": "Chemical",
            "path.1.relation": "co_mentioned",
            "path.1.info_source": "['WebSearch:ClinicalTrials']",
            "path.1.original_relation": "DrugG trial for DiseaseX.",
            "path.2.name": "DiseaseX",
            "path.2.type": "Disease",
        },
        {
            "path.0.name": "DrugH",
            "path.0.type": "Chemical",
            "path.1.relation": "pharmaco_effect_on",
            "path.1.info_source": "PrimeKG",
            "path.1.original_relation": "DrugH linked to DiseaseX.",
            "path.2.name": "DiseaseX",
            "path.2.type": "Disease",
        },
        {
            "path.0.name": "DrugI",
            "path.0.type": "Chemical",
            "path.1.relation": "interact_with",
            "path.1.info_source": "STITCH",
            "path.1.original_relation": "DrugI interacts with ProteinZ.",
            "path.2.name": "ProteinZ",
            "path.2.type": "Protein",
        },
        {
            "path.0.name": "TF1",
            "path.0.type": "Gene",
            "path.1.relation": "regulated",
            "path.1.info_source": "SCENIC",
            "path.1.original_relation": "TF1 regulates GeneK.",
            "path.2.name": "GeneK",
            "path.2.type": "Gene",
        },
    ])
    units = normalize_evidence_df(df)
    scored = score_evidence_df(units)
    by_src = {row["source"]: row for _, row in scored.iterrows()}

    for drug in ["DrugA", "DrugB", "DrugC", "DrugD", "DrugE", "DrugF"]:
        assert by_src[drug]["source_quality"] == "curated_or_manual_source"
        assert by_src[drug]["evidence_strength"] == "strong_curated"

    assert by_src["DrugG"]["source_quality"] == "other_source"
    assert by_src["DrugG"]["evidence_strength"] == "weak_co_mentioned_review_required"

    for net in ["DrugH", "DrugI", "TF1"]:
        assert by_src[net]["source_quality"] == "network_textmined_or_predicted_source"


def test_normalize_evidence_df_preserves_evidence_metadata_path_and_generic_branches():
    path_df = pd.DataFrame([
        {
            "path.0.id": "CHEM:1",
            "path.0.name": "DrugA",
            "path.0.type": "Chemical",
            "path.1.relation": "pharmaco_effect_on",
            "path.1.info_source": "DrugBank",
            "path.1.original_relation": "DrugA treats DiseaseX.",
            "path.2.id": "DOID:1",
            "path.2.name": "DiseaseX",
            "path.2.type": "Disease",
            "evidence.origin": float("nan"),
            "evidence.url": float("nan"),
            "evidence.pub_year": float("nan"),
            "evidence.polarity": float("nan"),
            "evidence.inferred_relation": float("nan"),
            "query.stage": "initial",
        },
        {
            "path.0.id": "CHEM:1",
            "path.0.name": "DrugA",
            "path.0.type": "Chemical",
            "path.1.relation": "co_mentioned",
            "path.1.info_source": "['WebSearch:PubMed']",
            "path.1.condition": "[FAILED_ENDPOINT]; polarity=negative",
            "path.1.original_relation": "DrugA trial in DiseaseX.",
            "path.2.id": "WEB_ENTITY:Disease:diseasex",
            "path.2.name": "DiseaseX",
            "path.2.type": "Disease",
            "evidence.origin": "web_literature",
            "evidence.url": "https://pubmed.ncbi.nlm.nih.gov/123456/",
            "evidence.pub_year": 2025.0,
            "evidence.polarity": "negative",
            "evidence.inferred_relation": "no_effect_or_association",
            "cautions": ["FAILED_ENDPOINT"],
            "query.stage": "web_bridge",
        },
    ])
    path_units = normalize_evidence_df(path_df, provenance_file="path.csv")
    assert list(path_units["evidence_origin"]) == ["kg", "web_literature"]
    assert list(path_units["pub_year"]) == ["", "2025"]
    assert list(path_units["evidence_polarity"]) == ["", "negative"]
    assert list(path_units["inferred_relation"]) == ["", "no_effect_or_association"]
    assert list(path_units["query_stage"]) == ["initial", "web_bridge"]
    assert path_units.iloc[1]["cautions"] == "FAILED_ENDPOINT"
    assert path_units.iloc[1]["evidence_url"] == "https://pubmed.ncbi.nlm.nih.gov/123456/"

    generic_df = pd.DataFrame([
        {
            "source": "DrugA",
            "source_type": "Chemical",
            "relation": "co_mentioned",
            "target": "DiseaseX",
            "target_type": "Disease",
            "info_source": "['WebSearch:ClinicalTrials']",
            "evidence.origin": "web_clinical_trial",
            "evidence.url": "https://clinicaltrials.gov/study/NCT000001",
            "evidence.pub_year": 2024.0,
            "evidence.polarity": "negative",
            "evidence.inferred_relation": "trial_suspended",
            "cautions": ["TRIAL_SUSPENDED"],
            "query.stage": "web_supplement",
        }
    ])
    generic_units = normalize_evidence_df(generic_df, provenance_file="generic.csv")
    row = generic_units.iloc[0]
    assert row["evidence_origin"] == "web_clinical_trial"
    assert row["evidence_url"] == "https://clinicaltrials.gov/study/NCT000001"
    assert row["pub_year"] == "2024"
    assert row["evidence_polarity"] == "negative"
    assert row["inferred_relation"] == "trial_suspended"
    assert row["cautions"] == "TRIAL_SUSPENDED"
    assert row["query_stage"] == "web_supplement"


def test_infer_polarity_patterns_and_negation_guards():
    neg_rows = [
        {"evidence.polarity": "negative", "evidence_text": "DrugA evaluated in DiseaseX."},
        {"evidence.polarity": " negative ", "evidence_text": "DrugA evaluated in DiseaseX."},
        {"condition": "polarity=negative", "evidence_text": "DrugA evaluated in DiseaseX."},
        {"condition": "[NO_EFFECT_OR_ASSOCIATION]"},
        {"condition": "[NOT_SUPPORTED]"},
        {"condition": "[NOT_ASSOCIATED]"},
        {"condition": "[FAILED_ENDPOINT]"},
        {"condition": "[LACK_OF_EFFICACY]"},
        {"condition": "[ANTAGONISTIC]"},
        {"condition": "[TRIAL_TERMINATED]"},
        {"condition": "[TRIAL_WITHDRAWN]"},
        {"condition": "[TRIAL_STOPPED]"},
        {"condition": "[TRIAL_SUSPENDED]"},
        {"evidence_text": "Trial failed to meet its primary endpoint."},
    ]
    for r in neg_rows:
        assert infer_polarity(r) == "negative", f"expected negative for {r!r}"

    pos_rows = [
        {"evidence_text": "DrugA showed non-antagonistic activity in DiseaseX."},
        {"evidence_text": "DrugA had no antagonistic effect with gemcitabine."},
        {"evidence_text": "EGFR antagonist erlotinib inhibits tumor growth."},
        {"evidence_text": "DrugA inhibits EGFR kinase activity."},
    ]
    for r in pos_rows:
        assert infer_polarity(r) == "positive", f"expected positive for {r!r}"


def test_noise_rows_isolated_in_scoring_aggregation_and_conflicts(tmp_path):
    df = pd.DataFrame([
        {
            "path.0.id": "CHEM:1",
            "path.0.name": "Doxycycline",
            "path.0.type": "Chemical",
            "path.1.relation": "pharmaco_effect_on",
            "path.1.info_source": "DrugBank",
            "path.1.info_source_length": 2,
            "path.1.relation_confidence": 0.9,
            "path.1.condition": "undef",
            "path.1.original_relation": "Doxycycline treats glioblastoma.",
            "path.2.id": "DOID:3068",
            "path.2.name": "glioblastoma",
            "path.2.type": "Disease",
            "evidence.origin": "kg",
        },
        {
            "path.0.id": "CHEM:1",
            "path.0.name": "Doxycycline",
            "path.0.type": "Chemical",
            "path.1.relation": "co_mentioned",
            "path.1.info_source": "['WebSearch:PubMed']",
            "path.1.info_source_length": 1,
            "path.1.relation_confidence": 0.25,
            "path.1.condition": "[RETRACTED]; 2019; polarity=negative",
            "path.1.original_relation": "Retracted study on Doxycycline and glioblastoma.",
            "path.2.id": "DOID:3068",
            "path.2.name": "glioblastoma",
            "path.2.type": "Disease",
            "evidence.origin": "web_literature",
            "evidence.polarity": "negative",
        },
        {
            "path.0.id": "CHEM:1",
            "path.0.name": "Doxycycline",
            "path.0.type": "Chemical",
            "path.1.relation": "co_mentioned",
            "path.1.info_source": "['WebSearch:PubMed']",
            "path.1.info_source_length": 1,
            "path.1.relation_confidence": 0.25,
            "path.1.condition": "[REAGENT_INDUCIBLE_SYSTEM]; 2025",
            "path.1.original_relation": "Doxycycline-inducible shRNA glioblastoma cell line.",
            "path.2.id": "DOID:3068",
            "path.2.name": "glioblastoma",
            "path.2.type": "Disease",
            "evidence.origin": "web_literature",
        },
        {
            "path.0.id": "CHEM:1",
            "path.0.name": "Doxycycline",
            "path.0.type": "Chemical",
            "path.1.relation": "co_mentioned",
            "path.1.info_source": "['WebSearch:PubMed']",
            "path.1.info_source_length": 1,
            "path.1.relation_confidence": 0.65,
            "path.1.condition": "[NO_EFFECT_OR_ASSOCIATION]; 2019; polarity=negative",
            "path.1.original_relation": "No survival advantage observed in glioblastoma.",
            "path.2.id": "DOID:3068",
            "path.2.name": "glioblastoma",
            "path.2.type": "Disease",
            "evidence.origin": "web_literature",
            "evidence.polarity": "negative",
        },
    ])
    units = normalize_evidence_df(df)
    scored = score_evidence_df(units)

    assert bool(scored.iloc[0]["is_noise"]) is False
    assert scored.iloc[0]["evidence_polarity"] == "positive"

    assert bool(scored.iloc[1]["is_noise"]) is True
    assert scored.iloc[1]["evidence_score"] == 0.0
    assert scored.iloc[1]["evidence_polarity"] == "noise"

    assert bool(scored.iloc[2]["is_noise"]) is True
    assert scored.iloc[2]["evidence_score"] == 0.0
    assert scored.iloc[2]["evidence_polarity"] == "noise"

    assert bool(scored.iloc[3]["is_noise"]) is False
    assert scored.iloc[3]["evidence_polarity"] == "negative"
    assert 0.0 < float(scored.iloc[3]["evidence_score"]) <= 0.35

    agg = _aggregate_scored(scored, "source-target").iloc[0]
    assert agg["positive_count"] == 1
    assert agg["negative_count"] == 1
    assert agg["noise_count"] == 2
    assert agg["evidence_count"] == 2
    assert agg["support_score"] == float(scored.iloc[0]["evidence_score"])

    # False-conflict check 1: Positive KG + [RETRACTED] only -> NO conflict
    pos_plus_retracted = tmp_path / "pos_retracted.csv"
    units.iloc[[0, 1]].to_csv(pos_plus_retracted, index=False)
    res1 = subprocess.run(
        [sys.executable, str(ROOT / "scripts" / "reasoning.py"), "conflicts", "-i", str(pos_plus_retracted)],
        cwd=str(ROOT),
        text=True,
        check=True,
        capture_output=True,
    )
    assert res1.stdout.strip() == ""

    # False-conflict check 2: [REAGENT_INDUCIBLE_SYSTEM] + real negative only -> NO conflict
    reagent_plus_neg = tmp_path / "reagent_neg.csv"
    units.iloc[[2, 3]].to_csv(reagent_plus_neg, index=False)
    res2 = subprocess.run(
        [sys.executable, str(ROOT / "scripts" / "reasoning.py"), "conflicts", "-i", str(reagent_plus_neg)],
        cwd=str(ROOT),
        text=True,
        check=True,
        capture_output=True,
    )
    assert res2.stdout.strip() == ""

    # Real conflict check: all 4 rows -> reports 1 conflict with positive_count=1, negative_count=1, noise_count=2
    all_csv = tmp_path / "all_rows.csv"
    units.to_csv(all_csv, index=False)
    conflicts_out = tmp_path / "conflicts.csv"
    subprocess.run(
        [sys.executable, str(ROOT / "scripts" / "reasoning.py"), "conflicts", "-i", str(all_csv), "-o", str(conflicts_out)],
        cwd=str(ROOT),
        text=True,
        check=True,
        capture_output=True,
    )
    cdf = pd.read_csv(conflicts_out)
    assert len(cdf) == 1
    assert int(cdf.iloc[0]["positive_count"]) == 1
    assert int(cdf.iloc[0]["negative_count"]) == 1
    assert int(cdf.iloc[0]["noise_count"]) == 2


def test_web_entity_and_bridged_onehop_rows_end_to_end(tmp_path):
    assert _entity_in_text("HIF-1α", "Niclosamide suppresses HIF-1alpha expression.") is True

    df = pd.DataFrame([
        {
            "path.0.id": "MESH:D009534",
            "path.0.name": "Niclosamide",
            "path.0.type": "Chemical",
            "path.1.relation": "co_mentioned",
            "path.1.info_source": "['WebSearch:PubMed']",
            "path.1.info_source_length": 1,
            "path.1.relation_confidence": 0.75,
            "path.1.original_relation": "Niclosamide inhibits HIF-1alpha.",
            "path.2.id": "WEB_ENTITY:Protein:hif_1alpha",
            "path.2.name": "HIF-1alpha",
            "path.2.type": "Protein",
            "query.stage": "web_bridge",
            "evidence.origin": "web_literature",
            "evidence.polarity": "positive",
            "evidence.inferred_relation": "inhibits",
        },
        {
            "path.0.id": "WEB_ENTITY:Protein:hif_1alpha",
            "path.0.name": "HIF-1alpha",
            "path.0.type": "Protein",
            "path.1.relation": "co_mentioned",
            "path.1.info_source": "['WebSearch:PubMed']",
            "path.1.info_source_length": 1,
            "path.1.relation_confidence": 0.75,
            "path.1.original_relation": "HIF-1alpha promotes pancreatic cancer progression.",
            "path.2.id": "DOID:4905",
            "path.2.name": "pancreatic cancer",
            "path.2.type": "Disease",
            "query.stage": "web_bridge",
            "evidence.origin": "web_literature",
            "evidence.polarity": "positive",
            "evidence.inferred_relation": "promotes",
        },
    ])
    units = normalize_evidence_df(df)
    assert list(units["source_id"]) == ["MESH:D009534", "WEB_ENTITY:Protein:hif_1alpha"]
    assert list(units["target_id"]) == ["WEB_ENTITY:Protein:hif_1alpha", "DOID:4905"]
    assert list(units["query_stage"]) == ["web_bridge", "web_bridge"]

    scored = score_evidence_df(units)
    agg = _aggregate_scored(scored, "target")
    assert set(agg["target"]) == {"WEB_ENTITY:Protein:hif_1alpha", "pancreatic cancer"} or set(agg["target"]) == {"HIF-1alpha", "pancreatic cancer"}

    ev_csv = tmp_path / "bridge_evidence.csv"
    scored.to_csv(ev_csv, index=False)

    graph = nx.Graph()
    graph.add_node("MESH:D009534", name="Niclosamide")
    graph.add_node("WEB_ENTITY:Protein:hif_1alpha", name="HIF-1alpha")
    graph.add_node("DOID:4905", name="pancreatic cancer")
    graph.add_edge("MESH:D009534", "WEB_ENTITY:Protein:hif_1alpha", relation="co_mentioned")
    graph.add_edge("WEB_ENTITY:Protein:hif_1alpha", "DOID:4905", relation="co_mentioned")
    graphml_path = tmp_path / "bridge.graphml"
    nx.write_graphml(graph, graphml_path)

    path_out = tmp_path / "path_scores.csv"
    subprocess.run(
        [
            sys.executable,
            str(ROOT / "scripts" / "reasoning.py"),
            "path-score",
            "-g",
            str(graphml_path),
            "--source",
            "MESH:D009534",
            "--target",
            "DOID:4905",
            "-e",
            str(ev_csv),
            "-o",
            str(path_out),
        ],
        cwd=str(ROOT),
        text=True,
        check=True,
        capture_output=True,
    )
    pdf = pd.read_csv(path_out)
    assert len(pdf) == 1
    assert int(pdf.iloc[0]["length"]) == 2
    assert "WEB_ENTITY:Protein:hif_1alpha" in pdf.iloc[0]["path"]
    assert float(pdf.iloc[0]["mean_edge_score"]) == pytest.approx(
        float(scored["evidence_score"].mean()), abs=1e-4
    )


def test_infer_polarity_explicit_positive_does_not_mask_negative_indicators():
    masked_neg_rows = [
        {
            "source": "DrugA",
            "relation": "pharmaco_effect_on",
            "target": "DiseaseX",
            "condition": "[NO_EFFECT_OR_ASSOCIATION]",
            "evidence.polarity": "positive",
            "original_relation": "DrugA showed no effect in DiseaseX",
        },
        {
            "source": "DrugA",
            "relation": "co_mentioned",
            "target": "DiseaseX",
            "evidence.polarity": "positive",
            "original_relation": "DrugA showed no effect in DiseaseX",
        },
        {
            "source": "DrugA",
            "relation": "pharmaco_effect_on",
            "target": "DiseaseX",
            "evidence.polarity": "positive",
            "condition": "[FAILED_ENDPOINT]",
            "evidence_text": "DrugA studied in DiseaseX.",
        },
        {
            "source": "DrugA",
            "relation": "pharmaco_effect_on",
            "target": "DiseaseX",
            "evidence.polarity": "positive",
            "condition": "polarity=negative",
        },
    ]
    for row in masked_neg_rows:
        assert infer_polarity(row) == "negative", f"expected negative for {row!r}"

    pos_rows = [
        {"evidence.polarity": "positive", "evidence_text": "DrugA showed non-antagonistic activity in DiseaseX."},
        {"evidence.polarity": "positive", "evidence_text": "DrugA had no antagonistic effect with gemcitabine."},
        {"evidence.polarity": "positive", "evidence_text": "EGFR antagonist erlotinib inhibits tumor growth."},
        {"evidence.polarity": "positive", "evidence_text": "DrugA inhibits EGFR kinase activity."},
    ]
    for row in pos_rows:
        assert infer_polarity(row) == "positive", f"expected positive for {row!r}"


def test_presupplied_string_or_nan_is_noise_not_coerced_to_true(tmp_path):
    pre_scored = pd.DataFrame([
        {
            "evidence_id": "e_pos",
            "source": "DrugA",
            "relation": "pharmaco_effect_on",
            "target": "DiseaseX",
            "info_source": "DrugBank",
            "evidence_text": "DrugA treats DiseaseX.",
            "evidence_polarity": "positive",
            "evidence_score": 0.9,
            "is_noise": "False",
            "manual_review_required": "False",
        },
        {
            "evidence_id": "e_neg",
            "source": "DrugA",
            "relation": "co_mentioned",
            "target": "DiseaseX",
            "info_source": "PubMed",
            "evidence_text": "DrugA showed no effect in DiseaseX.",
            "evidence_polarity": "negative",
            "evidence_score": 0.3,
            "is_noise": float("nan"),
            "manual_review_required": "0",
        },
        {
            "evidence_id": "e_noise",
            "source": "DrugA",
            "relation": "co_mentioned",
            "target": "DiseaseX",
            "info_source": "PubMed",
            "evidence_text": "Retracted study.",
            "evidence_polarity": "noise",
            "evidence_score": 0.0,
            "is_noise": "True",
            "manual_review_required": "yes",
        },
    ])
    agg = _aggregate_scored(pre_scored, "source-target").iloc[0]
    assert int(agg["positive_count"]) == 1
    assert int(agg["negative_count"]) == 1
    assert int(agg["noise_count"]) == 1
    assert int(agg["evidence_count"]) == 2
    assert int(agg["weak_or_review_count"]) == 0

    csv_in = tmp_path / "prescored.csv"
    csv_out = tmp_path / "conflicts_out.csv"
    pre_scored.to_csv(csv_in, index=False)
    subprocess.run(
        [sys.executable, str(ROOT / "scripts" / "reasoning.py"), "conflicts", "-i", str(csv_in), "-o", str(csv_out)],
        cwd=str(ROOT),
        text=True,
        check=True,
        capture_output=True,
    )
    cdf = pd.read_csv(csv_out)
    assert len(cdf) == 1
    assert int(cdf.iloc[0]["positive_count"]) == 1
    assert int(cdf.iloc[0]["negative_count"]) == 1
    assert int(cdf.iloc[0]["noise_count"]) == 1


def test_infer_polarity_and_noise_reason_handle_evidence_cautions_and_hop_conditions():
    df = pd.DataFrame([
        {
            "source": "DrugA",
            "source_type": "Chemical",
            "relation": "pharmaco_effect_on",
            "target": "DiseaseX",
            "target_type": "Disease",
            "info_source": "DrugCentral",
            "evidence.polarity": "positive",
            "evidence.cautions": ["NO_EFFECT_OR_ASSOCIATION"],
            "evidence_text": "DrugA evaluated in DiseaseX.",
        }
    ])
    scored = score_evidence_df(df)
    assert scored.iloc[0]["evidence_group"] == "weak_trace"
    assert scored.iloc[0]["evidence_polarity"] == "negative"

    assert infer_polarity({
        "source": "DrugA",
        "relation": "pharmaco_effect_on",
        "target": "DiseaseX",
        "path.3.condition": "antagonistic",
        "evidence.polarity": "positive",
    }) == "negative"
    assert infer_polarity({
        "source": "DrugA",
        "relation": "pharmaco_effect_on",
        "target": "DiseaseX",
        "path.5.condition": "trial_terminated",
        "evidence.polarity": "positive",
    }) == "negative"
    assert infer_polarity({
        "source": "DrugA",
        "relation": "pharmaco_effect_on",
        "target": "DiseaseX",
        "evidence.cautions": ("FAILED_ENDPOINT",),
        "evidence.polarity": "positive",
    }) == "negative"
    assert infer_polarity({
        "source": "DrugA",
        "relation": "pharmaco_effect_on",
        "target": "DiseaseX",
        "evidence.cautions": ["non-antagonistic"],
        "evidence.polarity": "positive",
    }) == "positive"
    assert infer_polarity({
        "source": "DrugA",
        "relation": "pharmaco_effect_on",
        "target": "DiseaseX",
        "path.3.condition": "no antagonistic effect",
        "evidence.polarity": "positive",
    }) == "positive"

    noise_df = pd.DataFrame([
        {
            "source": "DrugA",
            "source_type": "Chemical",
            "relation": "co_mentioned",
            "target": "DiseaseX",
            "target_type": "Disease",
            "info_source": "['WebSearch:PubMed']",
            "evidence.origin": "web_literature",
            "evidence.cautions": ["RETRACTED"],
            "evidence_text": "Retracted DrugA report.",
        }
    ])
    noise_scored = score_evidence_df(noise_df)
    assert bool(noise_scored.iloc[0]["is_noise"]) is True
    assert float(noise_scored.iloc[0]["evidence_score"]) == 0.0
    assert noise_scored.iloc[0]["evidence_polarity"] == "noise"
    assert noise_scored.iloc[0]["evidence_strength"] == "weak_noise_retracted"


def test_coerce_bool_value_numeric_strings():
    assert _coerce_bool_value("1.0") is True
    assert _coerce_bool_value("0.0") is False
    assert _coerce_bool_value("1.00") is True
    assert _coerce_bool_value("0.00") is False
    assert _coerce_bool_value("False") is False
    assert _coerce_bool_value("True") is True
    assert _coerce_bool_value(float("nan")) is False
    assert _coerce_bool_value("inf") is False


def test_cmd_explain_respects_false_and_nan_manual_review_required(tmp_path):
    csv_path = tmp_path / "handcrafted.csv"
    out_path = tmp_path / "explain.md"
    pd.DataFrame([
        {
            "evidence_id": "e1",
            "source": "DrugA",
            "relation": "pharmaco_effect_on",
            "target": "DiseaseX",
            "info_source": "DrugBank",
            "evidence_text": "DrugA treats DiseaseX.",
            "evidence_polarity": "positive",
            "evidence_score": 0.9,
            "evidence_strength": "strong_curated",
            "edge_support_class": "structured_relation",
            "edge_review_note": "Structured KG relation; inspect edge provenance as needed.",
            "is_noise": "False",
            "manual_review_required": "False",
        },
        {
            "evidence_id": "e2",
            "source": "DrugC",
            "relation": "pharmaco_effect_on",
            "target": "DiseaseX",
            "info_source": "DrugCentral",
            "evidence_text": "DrugC showed no benefit in DiseaseX.",
            "evidence_polarity": "negative",
            "evidence_score": 0.5,
            "evidence_strength": "medium_structured",
            "edge_support_class": "structured_relation",
            "edge_review_note": "Negative non-co-mentioned edge note.",
            "is_noise": "0.0",
            "manual_review_required": float("nan"),
        },
        {
            "evidence_id": "e3",
            "source": "DrugB",
            "relation": "co_mentioned",
            "target": "DiseaseX",
            "info_source": "PubMed",
            "evidence_text": "Noise",
            "evidence_polarity": "noise",
            "evidence_score": 0.0,
            "evidence_strength": "weak_noise_retracted",
            "edge_support_class": "co_mentioned_edge_text",
            "edge_review_note": "Noise study.",
            "is_noise": "1.0",
            "manual_review_required": "True",
        },
    ]).to_csv(csv_path, index=False)

    subprocess.run(
        [
            sys.executable,
            str(ROOT / "scripts" / "reasoning.py"),
            "explain",
            "-e",
            str(csv_path),
            "--target",
            "DiseaseX",
            "-o",
            str(out_path),
        ],
        cwd=str(ROOT),
        text=True,
        check=True,
        capture_output=True,
    )
    rendered = out_path.read_text()
    assert "Review note: Structured KG relation" not in rendered
    assert "Review note: Negative non-co-mentioned edge note." not in rendered
    assert "Review note: Noise study." in rendered
