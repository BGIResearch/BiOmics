import json
import subprocess
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

from evidence_packet import (
    _source_reliability,
    build_evidence_packet,
    build_optionwise_evidence_packets,
    classify_evidence_row,
    render_prompt_evidence,
)


def test_evidence_packet_separates_strong_weak_and_background():
    rows = [
        {
            "source": "DrugA",
            "source_type": "Chemical",
            "relation": "pharmaco_effect_on",
            "target": "DiseaseX",
            "target_type": "Disease",
            "info_source": "DrugBank",
            "evidence_text": "DrugA has a pharmacological effect on DiseaseX.",
        },
        {
            "source": "DrugB",
            "source_type": "Chemical",
            "relation": "co_mentioned",
            "target": "DiseaseX",
            "target_type": "Disease",
            "info_source": "PubMed text-mined",
            "evidence_text": "DrugB and DiseaseX appeared in one abstract.",
        },
        {
            "source": "DrugC",
            "source_type": "Chemical",
            "relation": "pharmaco_effect_on",
            "target": "ProteinY",
            "target_type": "Protein",
            "info_source": "DrugBank",
            "evidence_text": "DrugC affects ProteinY.",
        },
        {
            "source": "DrugD",
            "source_type": "Chemical",
            "relation": "no_relation",
            "target": "DiseaseX",
            "target_type": "Disease",
        },
    ]
    packet = build_evidence_packet(rows, expected_answer_type="Disease", question_scope_terms=["DiseaseX"])

    assert [row["source"] for row in packet["strong_curated"]] == ["DrugA"]
    assert {row["source"] for row in packet["weak_trace"]} == {"DrugB"}
    assert {row["source"] for row in packet["drop"]} == {"DrugD"}
    assert [row["source"] for row in packet["background"]] == ["DrugC"]
    assert packet["strong_curated"][0]["answer_role"] == "candidate_answer"
    assert all(not row["candidate_eligible"] for row in packet["weak_trace"])
    assert packet["diagnostics"]["has_strong_evidence"] is True


def test_no_relation_and_co_mentioned_are_never_strong_candidates():
    for relation in ["co_mentioned", "mentioned"]:
        row = {
            "source": "OptionA",
            "source_type": "Gene",
            "relation": relation,
            "target": "DiseaseX",
            "target_type": "Disease",
        }
        classification = classify_evidence_row(
            row,
            expected_answer_type="Gene",
            candidate_terms=["OptionA"],
            candidate_side="source",
        )
        assert classification["evidence_group"] == "weak_trace"
        assert classification["candidate_eligible"] is False
    no_relation = classify_evidence_row(
        {
            "source": "OptionA",
            "source_type": "Gene",
            "relation": "no_relation",
            "target": "DiseaseX",
            "target_type": "Disease",
        },
        expected_answer_type="Gene",
        candidate_terms=["OptionA"],
        candidate_side="source",
    )
    assert no_relation["evidence_group"] == "drop"
    assert no_relation["candidate_eligible"] is False


def test_optionwise_packets_support_mcq_direct_only_fallback():
    option_rows = {
        "TERT": pd.DataFrame([
            {
                "path.0.name": "TERT",
                "path.0.type": "Gene",
                "path.1.relation": "causally_related_to",
                "path.1.info_source": "ClinVar",
                "path.1.original_relation": "TERT is causally related to DiseaseX.",
                "path.2.name": "DiseaseX",
                "path.2.type": "Disease",
            }
        ]),
        "HLA-B": pd.DataFrame([
            {
                "path.0.name": "HLA-B",
                "path.0.type": "Gene",
                "path.1.relation": "co_mentioned",
                "path.1.info_source": "PubMed text-mined",
                "path.2.name": "DiseaseX",
                "path.2.type": "Disease",
            }
        ]),
    }
    result = build_optionwise_evidence_packets(
        option_rows,
        expected_answer_type="Gene",
        question_scope_terms=["DiseaseX"],
    )
    assert result["fallback_native"] is False
    assert result["option_strong_counts"]["TERT"] == 1
    assert result["option_strong_counts"]["HLA-B"] == 0
    assert result["option_weak_counts"]["HLA-B"] == 1
    assert result["prompt_groups"] == ["strong_curated"]

    weak_only = build_optionwise_evidence_packets(
        {"HLA-B": option_rows["HLA-B"]},
        expected_answer_type="Gene",
        question_scope_terms=["DiseaseX"],
    )
    assert weak_only["fallback_native"] is True
    assert weak_only["prompt_groups"] == []


def test_snippet_supported_co_mentioned_is_capped_to_factoid_or_list_only():
    rows = [
        {
            "source": "DrugA",
            "source_type": "Chemical",
            "relation": "co_mentioned",
            "target": "DiseaseX",
            "target_type": "Disease",
            "info_source": "PubMed",
            "evidence_text": "DrugA treatment was associated with improved DiseaseX response.",
        },
        {
            "source": "DrugB",
            "source_type": "Chemical",
            "relation": "co_mentioned",
            "target": "DiseaseX",
            "target_type": "Disease",
            "info_source": "PubMed",
            "evidence_text": "DrugB and DiseaseX appeared in one abstract.",
        },
    ]
    packet = build_evidence_packet(
        rows,
        expected_answer_type="Disease",
        question_scope_terms=["DrugA"],
        candidate_side="target",
        task_type="ShortEntity",
        weak_evidence_policy="snippet_supported",
        allow_weak_final_types="factoid,list",
    )
    assert packet["diagnostics"]["snippet_supported_weak_rows"] == 1
    assert packet["diagnostics"]["weak_trace_rows"] == 1
    assert packet["snippet_supported_weak"][0]["candidate_eligible"] is True
    assert packet["snippet_supported_weak"][0]["evidence_tier"] == "E2"

    mcq_packet = build_evidence_packet(
        rows[:1],
        expected_answer_type="Chemical",
        question_scope_terms=["DiseaseX"],
        candidate_terms=["DrugA"],
        candidate_side="source",
        task_type="ClosedChoice",
        weak_evidence_policy="snippet_supported",
        allow_weak_final_types="factoid,list",
    )
    assert mcq_packet["diagnostics"]["snippet_supported_weak_rows"] == 1
    assert mcq_packet["snippet_supported_weak"][0]["candidate_eligible"] is False


def test_optionwise_scope_match_all_requires_all_question_targets():
    option_rows = {
        "PTPN22": pd.DataFrame([
            {
                "path.0.name": "PTPN22",
                "path.0.type": "Gene",
                "path.1.relation": "functionally_related_to",
                "path.1.info_source": "AGRKB",
                "path.1.original_relation": "PTPN22 is functionally related to head and neck cancer.",
                "path.2.name": "head and neck cancer",
                "path.2.type": "Disease",
            }
        ]),
        "TERT": pd.DataFrame([
            {
                "path.0.name": "TERT",
                "path.0.type": "Gene",
                "path.1.relation": "causally_related_to",
                "path.1.info_source": "ClinVar",
                "path.1.original_relation": "TERT is causally related to head and neck cancer.",
                "path.2.name": "head and neck cancer",
                "path.2.type": "Disease",
            },
            {
                "path.0.name": "TERT",
                "path.0.type": "Gene",
                "path.1.relation": "causally_related_to",
                "path.1.info_source": "ClinVar",
                "path.1.original_relation": "TERT is causally related to uveal melanoma.",
                "path.2.name": "uveal melanoma",
                "path.2.type": "Disease",
            },
        ]),
        "HLA-B": pd.DataFrame([
            {
                "path.0.name": "HLA-B",
                "path.0.type": "Gene",
                "path.1.relation": "functionally_related_to",
                "path.1.info_source": "AGRKB",
                "path.1.original_relation": "HLA-B is related to head and neck cancer and uveal melanoma.",
                "path.2.name": "uveal melanoma",
                "path.2.type": "Disease",
            }
        ]),
    }
    result = build_optionwise_evidence_packets(
        option_rows,
        expected_answer_type="Gene",
        question_scope_terms=["head and neck cancer", "uveal melanoma"],
        question_scope_match="all",
    )
    assert result["option_strong_counts"]["PTPN22"] == 0
    assert result["option_partial_strong_counts"]["PTPN22"] == 1
    assert result["option_scope_pass"]["PTPN22"] is False
    assert result["option_strong_counts"]["TERT"] == 2
    assert result["option_scope_pass"]["TERT"] is True
    assert result["option_covered_targets"]["TERT"] == ["head and neck cancer", "uveal melanoma"]
    assert result["option_strong_counts"]["HLA-B"] == 1
    assert result["option_scope_pass"]["HLA-B"] is True


def test_optionwise_stage_policy_demotes_drop_target_candidates():
    option_rows = {
        "TERT": pd.DataFrame([
            {
                "path.0.name": "TERT",
                "path.0.type": "Gene",
                "path.1.relation": "causally_related_to",
                "path.1.info_source": "ClinVar",
                "path.1.original_relation": "TERT is causally related to Crohn's disease.",
                "path.2.name": "Crohn's disease",
                "path.2.type": "Disease",
                "query.stage": "fallback_drop_target_no_relation",
            }
        ]),
        "IL23R": pd.DataFrame([
            {
                "path.0.name": "IL23R",
                "path.0.type": "Gene",
                "path.1.relation": "disease_relation",
                "path.1.info_source": "OMIM",
                "path.1.original_relation": "IL23R is related to Crohn's disease.",
                "path.2.name": "Crohn's disease",
                "path.2.type": "Disease",
                "query.stage": "initial",
            }
        ]),
    }
    result = build_optionwise_evidence_packets(
        option_rows,
        expected_answer_type="Gene",
        question_scope_terms=["Crohn's disease"],
        candidate_stage_policy="target_retained_only",
    )
    assert result["option_strong_counts"]["TERT"] == 0
    assert result["option_background_counts"]["TERT"] == 1
    assert "stage is not candidate-eligible" in result["packets"]["TERT"]["background"][0]["boundary_reason"]
    assert result["option_strong_counts"]["IL23R"] == 1


def test_optionwise_ranking_margin_controls_prompt_options():
    option_rows = {
        "TERT": pd.DataFrame([
            {
                "path.0.name": "TERT",
                "path.0.type": "Gene",
                "path.1.relation": "causally_related_to",
                "path.1.info_source": "ClinVar",
                "path.1.original_relation": "TERT is causally related to lung carcinoma and lung adenocarcinoma.",
                "path.2.name": "lung carcinoma",
                "path.2.type": "Disease",
                "query.stage": "initial",
            }
        ]),
        "TP53": pd.DataFrame([
            {
                "path.0.name": "TP53",
                "path.0.type": "Gene",
                "path.1.relation": "functionally_related_to",
                "path.1.info_source": "AGRKB",
                "path.1.original_relation": "TP53 is functionally related to lung carcinoma and lung adenocarcinoma.",
                "path.2.name": "lung carcinoma",
                "path.2.type": "Disease",
                "query.stage": "fallback_relax_target_type",
            }
        ]),
    }
    result = build_optionwise_evidence_packets(
        option_rows,
        expected_answer_type="Gene",
        question_scope_terms=["lung carcinoma", "lung adenocarcinoma"],
        question_scope_match="all",
        scope_aggregation="option",
        evidence_ranking=True,
        evidence_margin=0.15,
    )
    assert result["fallback_native"] is False
    assert result["prompt_options"] == ["TERT"]
    assert result["best_option"] == "TERT"

    blocked = build_optionwise_evidence_packets(
        option_rows,
        expected_answer_type="Gene",
        question_scope_terms=["lung carcinoma", "lung adenocarcinoma"],
        question_scope_match="all",
        scope_aggregation="option",
        evidence_ranking=True,
        evidence_margin=0.9,
    )
    assert blocked["fallback_native"] is True
    assert blocked["prompt_options"] == []


def test_reason_packet_cli_outputs_boundary_groups(tmp_path):
    path = tmp_path / "kg.csv"
    pd.DataFrame([
        {
            "path.0.name": "DrugA",
            "path.0.type": "Chemical",
            "path.1.relation": "pharmaco_effect_on",
            "path.1.info_source": "DrugBank",
            "path.1.original_relation": "DrugA treats DiseaseX.",
            "path.2.name": "DiseaseX",
            "path.2.type": "Disease",
        },
        {
            "path.0.name": "DrugB",
            "path.0.type": "Chemical",
            "path.1.relation": "co_mentioned",
            "path.1.info_source": "PubMed text-mined",
            "path.2.name": "DiseaseX",
            "path.2.type": "Disease",
        },
    ]).to_csv(path, index=False)

    result = subprocess.run(
        [
            sys.executable,
            str(ROOT / "scripts" / "reasoning.py"),
            "packet",
            "-i",
            str(path),
            "--expected-answer-type",
            "Disease",
            "--scope-term",
            "DiseaseX",
        ],
        cwd=str(ROOT),
        text=True,
        check=True,
        capture_output=True,
    )
    packet = json.loads(result.stdout)
    assert packet["diagnostics"]["strong_curated_rows"] == 1
    assert packet["diagnostics"]["weak_trace_rows"] == 1


def test_source_reliability_aligns_clinical_and_drug_sources_with_kgpolicy():
    high_sources = [
        "ClinicalTrials",
        "ClinicalTrails",
        "CLINICALTRAILS",
        "ClinicalTrials.gov",
        "CLINICALTRAILS:NCT01234567",
        "CLINICALTRIALS:NCT09999999",
        "['CLINICALTRAILS:NCT01234567']",
        "REPODB",
        "repodb",
        "IUPHAR",
        "iuphar",
        "DRUGCENTRAL",
        "DrugCentral",
        "drugcentral:42",
        "DrugCentral_hs",
        "DrugBank",
        "ClinVar",
        "MONDO",
        "HPO",
    ]
    for src in high_sources:
        assert _source_reliability(src) == 1.0, f"expected 1.0 for {src!r}"

    for web_lit in [
        "WebSearch:ClinicalTrials",
        "['WebSearch:ClinicalTrials']",
        "WebSearch:ClinicalTrails",
        "WebSearch:PubMed",
        "WebSearch:EuropePMC",
    ]:
        assert _source_reliability(web_lit) == 0.40, f"expected 0.40 for {web_lit!r}"
    assert _source_reliability("WebSearch:DDG") == 0.22

    for med_src in ["AGRKB", "GOA", "GO", "Reactome", "KEGG", "NCIT", "EFO", "GWAS"]:
        assert _source_reliability(med_src) == 0.65, f"expected 0.65 for {med_src!r}"

    for default_src in ["STRING", "StringDB", "STITCH", "UnknownSource"]:
        assert _source_reliability(default_src) == 0.45, f"expected 0.45 for {default_src!r}"

    assert _source_reliability("PubMed") == 0.25
    assert _source_reliability("PubMed text-mined") == 0.25
    assert _source_reliability("") == 0.35
    assert _source_reliability(None) == 0.35


def test_optionwise_scoring_ranks_clinicaltrials_suffix_and_repodb_as_high_reliability():
    for high_source in ["['CLINICALTRAILS:NCT01234567']", "REPODB", "IUPHAR", "DRUGCENTRAL"]:
        option_rows = {
            "DrugA": pd.DataFrame([
                {
                    "path.0.name": "DrugA",
                    "path.0.type": "Chemical",
                    "path.1.relation": "pharmaco_effect_on",
                    "path.1.info_source": high_source,
                    "path.1.original_relation": "DrugA is evaluated for DiseaseX.",
                    "path.2.name": "DiseaseX",
                    "path.2.type": "Disease",
                    "query.stage": "initial",
                }
            ]),
            "DrugB": pd.DataFrame([
                {
                    "path.0.name": "DrugB",
                    "path.0.type": "Chemical",
                    "path.1.relation": "pharmaco_effect_on",
                    "path.1.info_source": "AGRKB",
                    "path.1.original_relation": "DrugB is associated with DiseaseX.",
                    "path.2.name": "DiseaseX",
                    "path.2.type": "Disease",
                    "query.stage": "initial",
                }
            ]),
        }
        result = build_optionwise_evidence_packets(
            option_rows,
            expected_answer_type="Chemical",
            question_scope_terms=["DiseaseX"],
            evidence_ranking=True,
        )
        assert result["option_evidence_scores"]["DrugA"]["source"] == 1.0
        assert result["option_evidence_scores"]["DrugB"]["source"] == 0.65
        assert result["best_option"] == "DrugA"


def test_reagent_inducible_system_blocked_from_e2_to_e1_weak_trace():
    rows = [
        {
            "path.0.name": "Doxycycline",
            "path.0.type": "Chemical",
            "path.1.relation": "co_mentioned",
            "path.1.info_source": "['WebSearch:PubMed']",
            "path.1.condition": "[REAGENT_INDUCIBLE_SYSTEM]; 2025",
            "path.1.original_relation": "Doxycycline-inducible shRNA overexpressing cells studied in glioblastoma.",
            "path.2.name": "glioblastoma",
            "path.2.type": "Disease",
            "evidence.origin": "web_literature",
        },
        {
            "path.0.name": "Doxycycline",
            "path.0.type": "Chemical",
            "path.1.relation": "co_mentioned",
            "path.1.info_source": "['WebSearch:PubMed']",
            "path.1.condition": "2025",
            "cautions": ["REAGENT_INDUCIBLE_SYSTEM"],
            "path.1.original_relation": "Doxycycline-inducible shRNA overexpressing cells studied in glioblastoma.",
            "path.2.name": "glioblastoma",
            "path.2.type": "Disease",
            "evidence.origin": "web_literature",
        },
    ]
    packet = build_evidence_packet(
        rows,
        expected_answer_type="Disease",
        task_type="list",
        weak_evidence_policy="snippet_supported",
        allow_weak_final_types="factoid,list",
    )
    assert packet["snippet_supported_weak"] == []
    assert len(packet["weak_trace"]) == 2
    assert all(row["evidence_tier"] == "E1" for row in packet["weak_trace"])
    assert all(row["candidate_eligible"] is False for row in packet["weak_trace"])
    assert render_prompt_evidence(packet) == ""


def test_retracted_web_and_kg_rows_land_in_e1_weak_trace():
    rows = [
        {
            "path.0.name": "DrugA",
            "path.0.type": "Chemical",
            "path.1.relation": "co_mentioned",
            "path.1.info_source": "['WebSearch:PubMed']",
            "path.1.condition": "[RETRACTED]; 2020",
            "path.1.original_relation": "DrugA inhibits DiseaseX progression.",
            "path.2.name": "DiseaseX",
            "path.2.type": "Disease",
            "evidence.origin": "web_literature",
        },
        {
            "path.0.name": "DrugB",
            "path.0.type": "Chemical",
            "path.1.relation": "pharmaco_effect_on",
            "path.1.info_source": "DrugBank",
            "path.1.condition": "",
            "cautions": ["RETRACTED"],
            "path.1.original_relation": "DrugB treats DiseaseX.",
            "path.2.name": "DiseaseX",
            "path.2.type": "Disease",
            "evidence.origin": "kg",
        },
    ]
    packet = build_evidence_packet(
        rows,
        expected_answer_type="Disease",
        question_scope_terms=["DiseaseX"],
        task_type="list",
        weak_evidence_policy="snippet_supported",
        allow_weak_final_types="factoid,list",
    )
    assert packet["strong_curated"] == []
    assert packet["snippet_supported_weak"] == []
    assert len(packet["weak_trace"]) == 2
    assert all(row["evidence_tier"] == "E1" and not row["candidate_eligible"] for row in packet["weak_trace"])


def test_negative_polarity_web_rows_blocked_from_e2_even_without_negation_words():
    base_row = {
        "path.0.name": "DrugA",
        "path.0.type": "Chemical",
        "path.1.relation": "co_mentioned",
        "path.1.info_source": "['WebSearch:PubMed']",
        "path.1.original_relation": "DrugA treatment in DiseaseX was evaluated and associated with response.",
        "path.2.name": "DiseaseX",
        "path.2.type": "Disease",
        "evidence.origin": "web_literature",
    }
    variants = [
        {"evidence.polarity": "negative"},
        {"evidence_polarity": "negative"},
        {"polarity": "negative"},
        {"path.1.condition": "polarity=negative"},
        {"cautions": ["FAILED_ENDPOINT"]},
    ]
    for marker in [
        "NO_EFFECT_OR_ASSOCIATION",
        "NOT_SUPPORTED",
        "NOT_ASSOCIATED",
        "FAILED_ENDPOINT",
        "LACK_OF_EFFICACY",
        "ANTAGONISTIC",
        "TRIAL_TERMINATED",
        "TRIAL_WITHDRAWN",
        "TRIAL_STOPPED",
        "TRIAL_SUSPENDED",
    ]:
        variants.append({"path.1.condition": f"[{marker}]"})
    variants.append({"path.1.original_relation": "DrugA failed to meet primary endpoint in DiseaseX."})

    rows = [{**base_row, **extra} for extra in variants]
    packet = build_evidence_packet(
        rows,
        expected_answer_type="Disease",
        task_type="list",
        weak_evidence_policy="snippet_supported",
        allow_weak_final_types="factoid,list",
    )
    assert packet["snippet_supported_weak"] == []
    assert len(packet["weak_trace"]) == len(variants)
    assert all(row["evidence_tier"] == "E1" and not row["candidate_eligible"] for row in packet["weak_trace"])


def test_non_antagonistic_not_falsely_blocked_as_negative():
    rows = [
        {
            "path.0.name": "DrugA",
            "path.0.type": "Chemical",
            "path.1.relation": "co_mentioned",
            "path.1.info_source": "['WebSearch:PubMed']",
            "path.1.condition": "[NON-ANTAGONISTIC]",
            "path.1.original_relation": "DrugA showed non-antagonistic efficacy in DiseaseX.",
            "path.2.name": "DiseaseX",
            "path.2.type": "Disease",
            "evidence.origin": "web_literature",
            "evidence.polarity": "positive",
        }
    ]
    packet = build_evidence_packet(
        rows,
        expected_answer_type="Disease",
        task_type="list",
        weak_evidence_policy="snippet_supported",
        allow_weak_final_types="factoid,list",
    )
    assert len(packet["snippet_supported_weak"]) == 1
    assert packet["snippet_supported_weak"][0]["evidence_tier"] == "E2"
    assert packet["snippet_supported_weak"][0]["candidate_eligible"] is True
    assert packet["weak_trace"] == []


def test_negative_and_noise_kg_strong_rows_blocked_from_e3_strong_curated():
    rows = [
        {
            "path.0.name": "DrugA",
            "path.0.type": "Chemical",
            "path.1.relation": "pharmaco_effect_on",
            "path.1.info_source": "ClinicalTrials",
            "path.1.original_relation": "DrugA evaluated in DiseaseX.",
            "path.2.name": "DiseaseX",
            "path.2.type": "Disease",
            "evidence.origin": "kg",
            "evidence.polarity": "negative",
        },
        {
            "path.0.name": "DrugB",
            "path.0.type": "Chemical",
            "path.1.relation": "pharmaco_effect_on",
            "path.1.info_source": "DrugBank",
            "path.1.condition": "[FAILED_ENDPOINT]",
            "path.1.original_relation": "DrugB evaluated in DiseaseX.",
            "path.2.name": "DiseaseX",
            "path.2.type": "Disease",
            "evidence.origin": "kg",
        },
        {
            "path.0.name": "Doxycycline",
            "path.0.type": "Chemical",
            "path.1.relation": "pharmaco_effect_on",
            "path.1.info_source": "DrugBank",
            "path.1.condition": "[REAGENT_INDUCIBLE_SYSTEM]",
            "path.1.original_relation": "Doxycycline-inducible vector in DiseaseX.",
            "path.2.name": "DiseaseX",
            "path.2.type": "Disease",
            "evidence.origin": "kg",
        },
        {
            "path.0.name": "DrugC",
            "path.0.type": "Chemical",
            "path.1.relation": "pharmaco_effect_on",
            "path.1.info_source": "DrugBank",
            "path.1.condition": "[RETRACTED]",
            "path.1.original_relation": "DrugC treats DiseaseX.",
            "path.2.name": "DiseaseX",
            "path.2.type": "Disease",
            "evidence.origin": "kg",
        },
    ]
    packet = build_evidence_packet(
        rows,
        expected_answer_type="Disease",
        question_scope_terms=["DiseaseX"],
        task_type="list",
    )
    assert packet["strong_curated"] == []
    assert packet["snippet_supported_weak"] == []
    assert len(packet["weak_trace"]) == 4
    assert all(row["evidence_tier"] == "E1" and not row["candidate_eligible"] for row in packet["weak_trace"])


def test_web_entity_ids_and_bridged_one_hop_rows():
    rows = [
        {
            "path.0.id": "MESH:D009534",
            "path.0.name": "Niclosamide",
            "path.0.type": "Chemical",
            "path.1.relation": "co_mentioned",
            "path.1.info_source": "['WebSearch:PubMed']",
            "path.1.original_relation": "Niclosamide inhibits HIF-1alpha signaling.",
            "path.2.id": "WEB_ENTITY:Protein:hif_1alpha",
            "path.2.name": "HIF-1α",
            "path.2.type": "Protein",
            "query.stage": "web_bridge",
            "evidence.origin": "web_literature",
            "evidence.polarity": "positive",
            "evidence.inferred_relation": "inhibits",
        },
        {
            "path.0.id": "MESH:D009534",
            "path.0.name": "Niclosamide",
            "path.0.type": "Chemical",
            "path.1.relation": "co_mentioned",
            "path.1.info_source": "['WebSearch:PubMed']",
            "path.1.condition": "polarity=negative",
            "path.1.original_relation": "Niclosamide did not alter TP53 expression.",
            "path.2.id": "WEB_ENTITY:Gene:tp53",
            "path.2.name": "TP53",
            "path.2.type": "Gene",
            "query.stage": "web_bridge",
            "evidence.origin": "web_literature",
            "evidence.polarity": "negative",
        },
        {
            "path.0.id": "MESH:D004318",
            "path.0.name": "Doxycycline",
            "path.0.type": "Chemical",
            "path.1.relation": "co_mentioned",
            "path.1.info_source": "['WebSearch:PubMed']",
            "path.1.condition": "[REAGENT_INDUCIBLE_SYSTEM]",
            "path.1.original_relation": "Doxycycline-inducible GFP expression.",
            "path.2.id": "WEB_ENTITY:Protein:gfp",
            "path.2.name": "GFP",
            "path.2.type": "Protein",
            "query.stage": "web_bridge",
            "evidence.origin": "web_literature",
        },
    ]
    packet = build_evidence_packet(
        rows,
        expected_answer_type="Protein,Gene",
        candidate_stage_policy="target_retained_only",
        task_type="list",
        weak_evidence_policy="snippet_supported",
        allow_weak_final_types="factoid,list",
    )
    assert len(packet["snippet_supported_weak"]) == 1
    assert packet["snippet_supported_weak"][0]["candidate_name"] == "HIF-1α"
    assert packet["snippet_supported_weak"][0]["evidence_tier"] == "E2"
    assert packet["snippet_supported_weak"][0]["evidence.polarity"] == "positive"
    assert packet["snippet_supported_weak"][0]["evidence.inferred_relation"] == "inhibits"
    assert len(packet["weak_trace"]) == 2
    assert all(row["candidate_eligible"] is False for row in packet["weak_trace"])

    normalized_style = build_evidence_packet(
        [
            {
                "source": "Niclosamide",
                "source_type": "Chemical",
                "relation": "co_mentioned",
                "target": "HIF-1α",
                "target_type": "Protein",
                "info_source": "['WebSearch:PubMed']",
                "evidence_text": "Niclosamide inhibits HIF-1alpha signaling.",
                "query_stage": "web_bridge",
                "evidence_origin": "web_literature",
                "evidence_polarity": "positive",
                "inferred_relation": "inhibits",
                "cautions": ["CURATED_CHECK"],
            }
        ],
        expected_answer_type="Protein",
        candidate_stage_policy="target_retained_only",
        task_type="list",
        weak_evidence_policy="snippet_supported",
        allow_weak_final_types="factoid,list",
    )
    assert normalized_style["snippet_supported_weak"][0]["evidence_polarity"] == "positive"
    assert normalized_style["snippet_supported_weak"][0]["inferred_relation"] == "inhibits"
    assert normalized_style["snippet_supported_weak"][0]["cautions"] == "CURATED_CHECK"


def test_policy_drop_still_drops_weak_noise_and_negative_and_no_relation():
    rows = [
        {
            "path.0.name": "DrugA",
            "path.0.type": "Chemical",
            "path.1.relation": "co_mentioned",
            "path.1.info_source": "['WebSearch:PubMed']",
            "path.1.condition": "[RETRACTED]",
            "path.1.original_relation": "DrugA treats DiseaseX.",
            "path.2.name": "DiseaseX",
            "path.2.type": "Disease",
            "evidence.origin": "web_literature",
        },
        {
            "path.0.name": "Doxycycline",
            "path.0.type": "Chemical",
            "path.1.relation": "co_mentioned",
            "path.1.info_source": "['WebSearch:PubMed']",
            "path.1.condition": "[REAGENT_INDUCIBLE_SYSTEM]",
            "path.1.original_relation": "Doxycycline-inducible DiseaseX.",
            "path.2.name": "DiseaseX",
            "path.2.type": "Disease",
            "evidence.origin": "web_literature",
        },
        {
            "path.0.name": "DrugB",
            "path.0.type": "Chemical",
            "path.1.relation": "co_mentioned",
            "path.1.info_source": "['WebSearch:PubMed']",
            "path.1.condition": "polarity=negative",
            "path.1.original_relation": "DrugB evaluated in DiseaseX.",
            "path.2.name": "DiseaseX",
            "path.2.type": "Disease",
            "evidence.origin": "web_literature",
        },
        {
            "path.0.name": "DrugC",
            "path.0.type": "Chemical",
            "path.1.relation": "no_relation",
            "path.1.info_source": "DrugBank",
            "path.2.name": "DiseaseX",
            "path.2.type": "Disease",
        },
    ]
    for kwargs in [
        {"kg_relation_policy": "curated_only"},
        {"weak_evidence_policy": "drop"},
    ]:
        packet = build_evidence_packet(rows, expected_answer_type="Disease", **kwargs)
        assert packet["diagnostics"]["drop_rows"] == 4
        assert packet["weak_trace"] == []
        assert packet["snippet_supported_weak"] == []


def test_nan_evidence_origin_does_not_mask_evidence_origin_web_bridge():
    strong_like_web_row = {
        "source": "DrugA",
        "source_type": "Chemical",
        "relation": "pharmaco_effect_on",
        "target": "DiseaseX",
        "target_type": "Disease",
        "info_source": "PubMed",
        "evidence.origin": float("nan"),
        "evidence_origin": "web_bridge",
        "evidence_text": "DrugA inhibits DiseaseX progression.",
    }
    cls_res = classify_evidence_row(
        strong_like_web_row,
        expected_answer_type="Disease",
        question_scope_terms=["DrugA"],
    )
    assert cls_res["evidence_tier"] == "E2"
    assert cls_res["evidence_group"] == "snippet_supported_weak"
    assert cls_res["candidate_eligible"] is False

    weak_web_row = {
        "source": "DrugB",
        "source_type": "Chemical",
        "relation": "co_mentioned",
        "target": "DiseaseX",
        "target_type": "Disease",
        "info_source": "PubMed",
        "evidence.origin": float("nan"),
        "evidence_origin": "web_supplement",
        "evidence_text": "DrugB treats DiseaseX in xenografts.",
    }
    packet = build_evidence_packet(
        [strong_like_web_row, weak_web_row],
        expected_answer_type="Disease",
        task_type="list",
    )
    assert packet["strong_curated"] == []
    assert packet["diagnostics"]["web_raw_rows"] == 2
    assert packet["diagnostics"]["web_supported_rows"] == 2


def test_lowercase_unbracketed_antagonistic_on_kg_blocked_but_negation_guards_allowed():
    for cond_extra in [
        {"path.1.condition": "antagonistic"},
        {"path.1.condition": "no_effect_or_association"},
        {"path.1.condition": "failed_endpoint"},
        {"path.1.condition": "trial_terminated"},
        {"cautions": ["antagonistic"]},
    ]:
        blocked_row = {
            "path.0.name": "DrugA",
            "path.0.type": "Chemical",
            "path.1.relation": "pharmaco_effect_on",
            "path.1.info_source": "DrugCentral",
            "path.2.name": "DiseaseX",
            "path.2.type": "Disease",
            "evidence.origin": "kg",
            **cond_extra,
        }
        cls_res = classify_evidence_row(blocked_row, expected_answer_type="Disease")
        assert cls_res["evidence_tier"] == "E1", f"expected E1 for {cond_extra!r}, got {cls_res}"
        assert cls_res["evidence_group"] == "weak_trace"
        assert cls_res["candidate_eligible"] is False

    for safe_cond in [
        "non-antagonistic",
        "[NON-ANTAGONISTIC]",
        "no antagonistic effect",
        "not antagonistic",
        "EGFR antagonist",
    ]:
        allowed_row = {
            "path.0.name": "DrugA",
            "path.0.type": "Chemical",
            "path.1.relation": "pharmaco_effect_on",
            "path.1.info_source": "DrugCentral",
            "path.1.condition": safe_cond,
            "path.2.name": "DiseaseX",
            "path.2.type": "Disease",
            "evidence.origin": "kg",
        }
        cls_res = classify_evidence_row(allowed_row, expected_answer_type="Disease")
        assert cls_res["evidence_tier"] == "E3", f"expected E3 for {safe_cond!r}, got {cls_res}"
        assert cls_res["candidate_eligible"] is True


def test_reason_packet_cli_supports_snippet_supported_target_retained_and_neutral_protocol(tmp_path):
    import reasoning

    path = tmp_path / "fused_units.csv"
    pd.DataFrame(
        [
            # 1) Broad fallback_drop_target KG row for an unrequested tapeworm disease -> must land in background (E0), NOT E3
            {
                "path.0.name": "Niclosamide",
                "path.0.type": "Chemical",
                "path.1.relation": "pharmaco_effect_on",
                "path.1.info_source": "['DrugCentral']",
                "path.1.original_relation": "Niclosamide treats Taenia saginata infection.",
                "path.2.name": "Taenia saginata infection",
                "path.2.type": "Disease",
                "query.stage": "fallback_drop_target",
                "evidence.origin": "kg",
            },
            # 2) Positive verified Web literature row -> E2 snippet_supported_weak
            {
                "path.0.name": "Niclosamide",
                "path.0.type": "Chemical",
                "path.1.relation": "co_mentioned",
                "path.1.info_source": "['WebSearch:PubMed']",
                "path.1.condition": "2025; iScience",
                "path.1.original_relation": "Niclosamide inhibits pancreatic cancer growth in xenografts. [PMID:41403839]",
                "path.2.name": "pancreatic cancer",
                "path.2.type": "Disease",
                "query.stage": "web_supplement",
                "evidence.origin": "web_literature",
                "evidence.polarity": "positive",
            },
            # 3) ClinicalTrials protocol-only row -> E1 weak_trace (neutral), never E2
            {
                "path.0.name": "Niclosamide",
                "path.0.type": "Chemical",
                "path.1.relation": "co_mentioned",
                "path.1.info_source": "['WebSearch:ClinicalTrials']",
                "path.1.condition": "[TRIAL_PROTOCOL_ONLY]; 2024; polarity=neutral",
                "path.1.original_relation": "Phase 2 trial evaluating Niclosamide in pancreatic cancer. [NCT05999999]",
                "path.2.name": "pancreatic cancer",
                "path.2.type": "Disease",
                "query.stage": "web_supplement",
                "evidence.origin": "web_clinical_trial",
                "evidence.polarity": "neutral",
            },
            # 4) Adverse toxicity row -> E1 weak_trace (negative), never E2
            {
                "path.0.name": "Pembrolizumab",
                "path.0.type": "Chemical",
                "path.1.relation": "co_mentioned",
                "path.1.info_source": "['WebSearch:PubMed']",
                "path.1.condition": "[ADVERSE_OR_TOXICITY]; 2024; polarity=negative",
                "path.1.original_relation": "Pembrolizumab-induced myocarditis associated with checkpoint blockade.",
                "path.2.name": "myocarditis",
                "path.2.type": "Disease",
                "query.stage": "web_supplement",
                "evidence.origin": "web_literature",
                "evidence.polarity": "negative",
            },
        ]
    ).to_csv(path, index=False)

    result = subprocess.run(
        [
            sys.executable,
            str(ROOT / "scripts" / "reasoning.py"),
            "packet",
            "-i",
            str(path),
            "--expected-answer-type",
            "Disease",
            "--weak-evidence-policy",
            "snippet_supported",
            "--task-type",
            "list",
        ],
        cwd=str(ROOT),
        text=True,
        check=True,
        capture_output=True,
    )
    packet = json.loads(result.stdout)
    assert packet["strong_curated"] == []
    assert len(packet["background"]) == 1
    assert packet["background"][0]["target"] == "Taenia saginata infection"
    assert len(packet["snippet_supported_weak"]) == 1
    assert packet["snippet_supported_weak"][0]["target"] == "pancreatic cancer"
    assert len(packet["weak_trace"]) == 2
    assert all(not r["candidate_eligible"] for r in packet["weak_trace"])

    units = reasoning.normalize_evidence_df(pd.read_csv(path))
    scored = reasoning.score_evidence_df(units)
    pol_by_info = dict(zip(scored["info_source"], scored["evidence_polarity"]))
    assert pol_by_info["['WebSearch:ClinicalTrials']"] == "neutral"
    assert pol_by_info["['WebSearch:PubMed']"] in {"positive", "negative"}
    agg = reasoning._aggregate_scored(scored[scored["target"] == "pancreatic cancer"], "target")
    assert int(agg.iloc[0]["positive_count"]) == 1

