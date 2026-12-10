"""Unit tests for keyless WebSearch supplement and downstream isolation."""

import json
from pathlib import Path
import sys
import pandas as pd
import pytest
import requests

SCRIPTS_DIR = Path(__file__).resolve().parents[1] / "scripts"
if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))

import entity_align
import evidence_packet
import kgpolicy
import querygraph
import rankgraph
import reasoning
import websupplement


def test_select_entities_for_web_supplement_modes():
    kg_df = pd.DataFrame(
        [
            {
                "path.0.name": "TP53",
                "path.0.type": "Gene",
                "path.1.relation": "causally_related_to",
                "path.2.name": "colorectal cancer",
                "path.2.type": "Disease",
                "query.stage": "initial",
            },
            {
                "path.0.name": "ZNF536",
                "path.0.type": "Gene",
                "path.1.relation": "co_mentioned",
                "path.2.name": "Diabetes Mellitus, Type 2",
                "path.2.type": "Disease",
                "query.stage": "fallback_no_relation",
            },
            {
                "path.0.name": "Niclosamide",
                "path.0.type": "Chemical",
                "path.1.relation": "pharmaco_effect_on",
                "path.2.name": "Taenia saginata infection",
                "path.2.type": "Disease",
                "query.stage": "fallback_drop_target",
            },
        ]
    )

    off_selected, _ = websupplement.select_entities_for_web_supplement(
        ["TP53", "ZNF536", "NovelGeneX"], kg_df, web_mode="off"
    )
    assert off_selected == []

    # TP53 has strong curated evidence; ZNF536 has only co_mentioned; NovelGeneX has 0 rows
    sparse_selected, info = websupplement.select_entities_for_web_supplement(
        ["TP53", "ZNF536", "NovelGeneX", "ExtraGeneY"],
        kg_df,
        web_mode="on-sparse",
        max_entities=2,
    )
    assert sparse_selected == ["ZNF536", "NovelGeneX"]
    assert info["entity_strong_counts"]["TP53"] == 1
    assert info["entity_strong_counts"]["ZNF536"] == 0

    # Target-anchored check: Niclosamide only matched an unrelated disease via fallback_drop_target
    target_selected, _ = websupplement.select_entities_for_web_supplement(
        ["Niclosamide"],
        kg_df,
        target_entities=["pancreatic cancer"],
        web_mode="on-sparse",
    )
    assert target_selected == ["Niclosamide"]


def test_analyze_text_evidence_cues_greek_and_retraction():
    pos = websupplement._analyze_text_evidence(
        "Niclosamide nanoparticles enhance pancreatic cancer sensitivity to gemcitabine via HIF-1α inhibition",
        "Polyanhydride niclosamide nanoparticles inhibit HIF-1alpha and sensitize pancreatic cancer cells to gemcitabine.",
        source="Niclosamide",
        target="pancreatic cancer",
        scope_terms=["HIF-1alpha", "gemcitabine"],
        pub_types=["Journal Article"],
    )
    assert pos["polarity"] == "positive"
    assert pos["inferred_relation"] == "pharmaco_effect_on"
    assert pos["source_in_snippet"] is True
    assert pos["target_in_snippet"] is True
    assert pos["cautions"] == []

    retracted = websupplement._analyze_text_evidence(
        "Clinical outcomes of doxycycline in glioblastoma patients",
        "Doxycycline combined with metabolic therapy was evaluated in glioblastoma.",
        source="Doxycycline",
        target="glioblastoma",
        pub_types=["Journal Article", "Retracted Publication"],
    )
    assert retracted["polarity"] == "negative"
    assert "RETRACTED" in retracted["cautions"]

    antag = websupplement._analyze_text_evidence(
        "Preclinical combination of doxycycline and temozolomide in glioblastoma",
        "Combination of doxycycline with temozolomide showed antagonistic effects and failed to extend survival in orthotopic glioblastoma.",
        source="Doxycycline",
        target="glioblastoma",
    )
    assert antag["polarity"] == "negative"
    assert any(c in antag["cautions"] for c in ("ANTAGONISTIC", "FAILED_ENDPOINT"))


def test_supplement_kg_results_merges_and_aligns_columns(monkeypatch):
    kg_df = pd.DataFrame(
        [
            {
                "path.0.id": "MESH:D009534",
                "path.0.name": "Niclosamide",
                "path.0.type": "Chemical",
                "path.1.relation": "co_mentioned",
                "path.1.info_source": "['PubMed']",
                "path.1.info_source_length": 1,
                "path.1.relation_confidence": 0.4,
                "path.1.condition": "undef",
                "path.1.original_relation": "Niclosamide and cancer were mentioned.",
                "path.2.id": "DOID:4905",
                "path.2.name": "pancreatic cancer",
                "path.2.type": "Disease",
                "query.stage": "fallback_no_relation",
            }
        ]
    )

    def fake_fetch(source, **kwargs):
        return (
            [
                {
                    "provider": "PubMed",
                    "origin": "web_literature",
                    "external_id": "PMID:41403839",
                    "url": "https://pubmed.ncbi.nlm.nih.gov/41403839/",
                    "title": "Niclosamide nanoparticles enhance pancreatic cancer sensitivity to gemcitabine via HIF-1α inhibition",
                    "abstract": "Niclosamide nanoparticles potently inhibit HIF-1alpha and sensitize pancreatic cancer to gemcitabine.",
                    "journal": "iScience",
                    "pub_year": "2025",
                    "pub_types": ["Journal Article"],
                    "mesh_terms": [],
                    "chemicals": [],
                    "_queried_target": "pancreatic cancer",
                    "_scope_terms": ["gemcitabine"],
                }
            ],
            [],
        )

    def fake_cypher(cypher, parameters=None):
        names = set((parameters or {}).get("names") or [])
        lower = set((parameters or {}).get("lower_names") or [])
        if "HIF-1α" in names or "hif 1alpha" in lower:
            return pd.DataFrame([{"id": "GENE:3091", "name": "HIF-1alpha", "labels": ["Gene"]}])
        return pd.DataFrame(columns=["id", "name", "labels"])

    monkeypatch.setattr(websupplement, "_fetch_entity_web_records", fake_fetch)
    merged, diag = websupplement.supplement_kg_results(
        source_entities=["Niclosamide"],
        kg_df=kg_df,
        target_entities=["pancreatic cancer"],
        source_entity_type="Chemical",
        target_entity_type="Disease",
        web_mode="on-sparse",
        kg_cypher_fn=fake_cypher,
    )

    assert diag["web_triggered"] is True
    assert diag["kg_lookup_hits"] >= 1
    assert diag["bridge_rows_added"] >= 2
    assert diag["web_rows_added"] == 1 + diag["bridge_rows_added"]
    assert len(merged) == 1 + diag["web_rows_added"]
    assert diag["filtered_noise_count"] == 0
    assert json.dumps(diag)  # must be 100% JSON-serializable

    direct_rows = merged[merged["query.stage"] == "web_supplement"]
    assert len(direct_rows) == 1
    web_row = direct_rows.iloc[0]
    assert web_row["path.0.id"] == "MESH:D009534"
    assert web_row["path.2.id"] == "DOID:4905"
    assert web_row["path.1.info_source"] == "['WebSearch:PubMed']"
    assert "PMID:41403839" in web_row["path.1.original_relation"]
    assert web_row["evidence.pub_year"] == "2025"

    # Bridge rows align HIF-1alpha -> GENE:3091 and gemcitabine -> WEB_ENTITY:Chemical:gemcitabine
    bridge_rows = merged[merged["query.stage"] == "web_bridge"]
    assert not bridge_rows.empty
    bridge_node_ids = set(bridge_rows["path.0.id"]) | set(bridge_rows["path.2.id"])
    assert "GENE:3091" in bridge_node_ids
    assert entity_align.make_web_entity_id("Chemical", "gemcitabine") in bridge_node_ids


def test_evidence_packet_caps_web_at_e2_and_blocks_retracted():
    rows = pd.DataFrame(
        [
            {
                "path.0.name": "Niclosamide",
                "path.0.type": "Chemical",
                # Even if relation were edited to pharmaco_effect_on, web_literature must cap at E2
                "path.1.relation": "pharmaco_effect_on",
                "path.1.info_source": "['WebSearch:PubMed']",
                "path.1.condition": "2025; iScience",
                "path.1.original_relation": "Niclosamide nanoparticles sensitize pancreatic cancer to gemcitabine. [PMID:41403839]",
                "path.2.name": "pancreatic cancer",
                "path.2.type": "Disease",
                "evidence.origin": "web_literature",
            },
            {
                "path.0.name": "Doxycycline",
                "path.0.type": "Chemical",
                "path.1.relation": "co_mentioned",
                "path.1.info_source": "['WebSearch:PubMed']",
                "path.1.condition": "[RETRACTED]; 2019; polarity=negative",
                "path.1.original_relation": "Doxycycline treated glioblastoma cohort. [PMID:31316378]",
                "path.2.name": "glioblastoma",
                "path.2.type": "Disease",
                "evidence.origin": "web_literature",
            },
        ]
    )

    packet = evidence_packet.build_evidence_packet(
        rows,
        expected_answer_type="Disease",
        task_type="list",
    )
    assert packet["diagnostics"]["strong_curated_rows"] == 0
    assert packet["diagnostics"]["web_raw_rows"] == 2
    assert packet["diagnostics"]["web_supported_rows"] == 1
    assert len(packet["snippet_supported_weak"]) == 1
    assert packet["snippet_supported_weak"][0]["candidate_name"] == "pancreatic cancer"
    assert packet["snippet_supported_weak"][0]["evidence_tier"] == "E2"
    # Retracted row must be demoted to E1 weak_trace, never E2
    assert len(packet["weak_trace"]) == 1
    assert packet["weak_trace"][0]["candidate_name"] == "glioblastoma"
    assert packet["weak_trace"][0]["candidate_eligible"] is False


def test_rank_keeps_web_rows_with_lower_weight_and_enrich_excludes_them(monkeypatch):
    assert kgpolicy.source_quality_weight("['DrugBank']") > kgpolicy.source_quality_weight("['WebSearch:PubMed']")
    assert kgpolicy.source_quality_weight("['WebSearch:PubMed']") > kgpolicy.source_quality_weight("['WebSearch:DDG']")

    df = pd.DataFrame(
        [
            {
                "path.0.id": "GENE:1",
                "path.0.name": "TP53",
                "path.0.type": "Gene",
                "path.1.relation": "causally_related_to",
                "path.1.info_source": "['ClinVar']",
                "path.1.info_source_length": 2,
                "path.1.relation_confidence": 0.95,
                "path.1.condition": "undef",
                "path.1.original_relation": "curated",
                "path.2.id": "DOID:1",
                "path.2.name": "Li-Fraumeni syndrome",
                "path.2.type": "Disease",
                "evidence.origin": "kg",
            },
            {
                "path.0.id": "GENE:1",
                "path.0.name": "TP53",
                "path.0.type": "Gene",
                "path.1.relation": "co_mentioned",
                "path.1.info_source": "['WebSearch:PubMed']",
                "path.1.info_source_length": 1,
                "path.1.relation_confidence": 0.7,
                "path.1.condition": "2025",
                "path.1.original_relation": "TP53 mutation is associated with novel subtype X.",
                "path.2.id": "WEB:PubMed:novel_subtype_X",
                "path.2.name": "novel subtype X",
                "path.2.type": "Disease",
                "evidence.origin": "web_literature",
            },
        ]
    )

    ranked = rankgraph.rank(df)
    assert len(ranked) == 2
    assert ranked.iloc[0]["path.2.name"] == "Li-Fraumeni syndrome"

    # enrich() should drop the web_literature row and only query Neo4j background for DOID:1
    queried_targets = []

    def fake_query_cypher(cypher, parameters=None):
        queried_targets.extend((parameters or {}).get("target_set", []))
        return pd.DataFrame({"n.id": ["DOID:1"], "count(m)": [15]})

    monkeypatch.setattr(rankgraph, "query_cypher", fake_query_cypher)
    enriched = rankgraph.enrich(df, background_method="cypher")
    assert len(enriched) == 1
    assert enriched.iloc[0]["path.2.name"] == "Li-Fraumeni syndrome"
    assert queried_targets == ["DOID:1"]

    # Pure web DataFrame should raise a clear ValueError in enrich()
    with pytest.raises(ValueError, match="external web_supplement rows"):
        rankgraph.enrich(df.iloc[[1]].copy(), background_method="cypher")


def test_reasoning_normalize_and_conflict_on_retracted_or_antagonistic_web_row():
    merged_df = pd.DataFrame(
        [
            {
                "path.0.id": "CHEM:1",
                "path.0.name": "Doxycycline",
                "path.0.type": "Chemical",
                "path.1.relation": "pharmaco_effect_on",
                "path.1.info_source": "['PrimeKG']",
                "path.1.info_source_length": 1,
                "path.1.relation_confidence": 0.85,
                "path.1.condition": "undef",
                "path.1.original_relation": "curated drug-disease association",
                "path.2.id": "DOID:3068",
                "path.2.name": "glioblastoma",
                "path.2.type": "Disease",
                "evidence.origin": "kg",
                "evidence.url": "",
                "evidence.pub_year": "",
            },
            {
                "path.0.id": "CHEM:1",
                "path.0.name": "Doxycycline",
                "path.0.type": "Chemical",
                "path.1.relation": "co_mentioned",
                "path.1.info_source": "['WebSearch:PubMed']",
                "path.1.info_source_length": 1,
                "path.1.relation_confidence": 0.55,
                "path.1.condition": "[ANTAGONISTIC]; 2023; polarity=negative",
                "path.1.original_relation": "Doxycycline with temozolomide showed antagonistic effects and no survival benefit in glioblastoma.",
                "path.2.id": "DOID:3068",
                "path.2.name": "glioblastoma",
                "path.2.type": "Disease",
                "evidence.origin": "web_literature",
                "evidence.url": "https://pubmed.ncbi.nlm.nih.gov/30961616/",
                "evidence.pub_year": "2019",
            },
        ]
    )

    units = reasoning.normalize_evidence_df(merged_df)
    assert "evidence_origin" in units.columns
    assert list(units["evidence_origin"]) == ["kg", "web_literature"]

    scored = reasoning.score_evidence_df(units)
    assert list(scored["evidence_polarity"]) == ["positive", "negative"]
    # Web row score must be capped at 0.35
    assert float(scored.iloc[1]["evidence_score"]) <= 0.35


def test_abbreviation_negative_conclusion_and_inducible_reagent_demotion():
    # Real-world case (PMID:30961616): abstract abbreviates Doxycycline as DXC and reports no survival advantage
    neg_rec = {
        "provider": "PubMed",
        "origin": "web_literature",
        "external_id": "PMID:30961616",
        "url": "https://pubmed.ncbi.nlm.nih.gov/30961616/",
        "title": "Radiosensitization of orthotopic GIC-driven glioblastoma by doxycycline causes skin damage.",
        "abstract": (
            "Doxycycline (DXC) is a tetracycline antibiotic hypothesized to radiosensitize brain tumors. "
            "No survival advantage was observed in DXC-treated mice as compared to vehicle-treated mice. "
            "These results do not support the use of DXC as a radiosensitizer for glioblastoma."
        ),
        "journal": "Radiation oncology",
        "pub_year": "2019",
        "pub_types": ["Journal Article"],
        "_queried_target": "glioblastoma",
        "_scope_terms": [],
    }
    # Real-world reagent trap (PMID:40429897): doxycycline-inducible overexpression cell line, not drug therapy
    reagent_rec = {
        "provider": "PubMed",
        "origin": "web_literature",
        "external_id": "PMID:40429897",
        "url": "https://pubmed.ncbi.nlm.nih.gov/40429897/",
        "title": "Iron Mediates Radiation-Induced Glioblastoma Cell Diffusion.",
        "abstract": "U251 and a doxycycline-inducible ferritin heavy chain overexpressing U251 cell line were used to study glioblastoma motility.",
        "journal": "IJMS",
        "pub_year": "2025",
        "pub_types": ["Journal Article"],
        "_queried_target": "glioblastoma",
        "_scope_terms": [],
    }

    rows, cards = websupplement._records_to_brick_rows(
        source="Doxycycline",
        source_type="Chemical",
        source_id_hint="MESH:D004318",
        target_type="Disease",
        records=[reagent_rec, neg_rec],
        max_results=5,
    )
    assert len(rows) == 2
    # Therapeutic/negative study must outrank Tet-On inducible reagent paper
    assert "PMID:30961616" in rows[0]["path.1.original_relation"]
    assert rows[0]["evidence.polarity"] == "negative"
    assert "NO_EFFECT_OR_ASSOCIATION" in rows[0]["path.1.condition"] or "NOT_SUPPORTED" in rows[0]["path.1.condition"]
    assert "No survival advantage" in rows[0]["path.1.original_relation"] or "do not support" in rows[0]["path.1.original_relation"]
    # Inducible reagent paper must be tagged and confidence-capped
    assert "[REAGENT_INDUCIBLE_SYSTEM]" in rows[1]["path.1.condition"]
    assert float(rows[1]["path.1.relation_confidence"]) <= 0.30


def test_tier1_aligns_against_path4_and_path6_mesh_and_greek_variants(monkeypatch):
    kg_df = pd.DataFrame(
        [
            {
                "path.0.id": "MESH:D009534",
                "path.0.name": "Niclosamide",
                "path.0.type": "Chemical",
                "path.1.relation": "co_mentioned",
                "path.1.info_source": "['PubMed']",
                "path.1.info_source_length": 1,
                "path.1.relation_confidence": 0.4,
                "path.2.id": "PATH:1",
                "path.2.name": "Hypoxia signaling",
                "path.2.type": "Pathway",
                "path.4.id": "GENE:3091",
                "path.4.name": "HIF-1alpha",
                "path.4.type": "Gene",
                "path.6.id": "DOID:4905",
                "path.6.name": "Carcinoma, Pancreatic",
                "path.6.type": "Disease",
                "query.stage": "fallback_no_relation",
            }
        ]
    )

    def fake_fetch(source, **kwargs):
        return (
            [
                {
                    "provider": "EuropePMC",
                    "origin": "web_literature",
                    "external_id": "PMID:41409999",
                    "url": "https://pubmed.ncbi.nlm.nih.gov/41409999/",
                    "title": "Niclosamide inhibits HIF-1α in pancreatic carcinoma",
                    "abstract": "Niclosamide suppresses HIF-1α signaling in pancreatic carcinoma models.",
                    "journal": "Cancer Lett",
                    "pub_year": "2025",
                    "pub_types": ["Journal Article"],
                    "mesh_terms": [],
                    "chemicals": [],
                    "_queried_target": "Pancreatic Carcinoma",
                    "_scope_terms": [],
                }
            ],
            [],
            {"europepmc": 45},
        )

    monkeypatch.setattr(websupplement, "_fetch_entity_web_records", fake_fetch)
    merged, diag = websupplement.supplement_kg_results(
        source_entities=["Niclosamide"],
        kg_df=kg_df,
        target_entities=["Pancreatic Carcinoma"],
        source_entity_type="Chemical",
        target_entity_type="Disease",
        web_mode="always",
        enable_kg_lookup=False,
    )

    assert diag["web_triggered"] is True
    web_part = merged[merged["evidence.origin"] != "kg"]
    assert not web_part.empty
    all_ids = set(web_part["path.0.id"]) | set(web_part["path.2.id"])
    assert "MESH:D009534" in all_ids
    assert "GENE:3091" in all_ids
    assert "DOID:4905" in all_ids


def test_tier2_relation_fallback_and_tier3_cross_provider_convergence(monkeypatch):
    def fake_fetch(source, **kwargs):
        return (
            [
                {
                    "provider": "PubMed",
                    "origin": "web_literature",
                    "external_id": "PMID:555001",
                    "url": "https://pubmed.ncbi.nlm.nih.gov/555001/",
                    "title": "NovelDrugX targets STAT3 in novel_syndrome_alpha",
                    "abstract": "NovelDrugX inhibits STAT3 activation in novel_syndrome_alpha.",
                    "journal": "J Med",
                    "pub_year": "2025",
                    "pub_types": ["Journal Article"],
                    "mesh_terms": [],
                    "chemicals": [],
                    "_queried_target": "novel_syndrome_alpha",
                    "_scope_terms": [],
                },
                {
                    "provider": "DDG",
                    "origin": "web_general",
                    "external_id": "example.org",
                    "url": "https://example.org/noveldrugx-study",
                    "title": "NovelDrugX efficacy in novel_syndrome_alpha",
                    "abstract": "NovelDrugX showed activity in novel_syndrome_alpha models.",
                    "journal": "example.org",
                    "pub_year": "2025",
                    "pub_types": ["Web Page"],
                    "mesh_terms": [],
                    "chemicals": [],
                    "_queried_target": "novel_syndrome_alpha",
                    "_scope_terms": [],
                },
            ],
            [],
            {"pubmed": 20, "ddg": 30},
        )

    def failing_cypher(cypher, parameters=None):
        raise RuntimeError("404 /v1/cypher unavailable")

    def fallback_relation(**kwargs):
        names = kwargs.get("source_entity_set") or []
        if any(str(n).upper() == "STAT3" for n in names):
            return pd.DataFrame(
                [
                    {
                        "path.0.id": "GENE:6774",
                        "path.0.name": "STAT3",
                        "path.0.type": "Gene",
                        "path.2.id": "DOID:99",
                        "path.2.name": "cancer",
                        "path.2.type": "Disease",
                    }
                ]
            )
        return pd.DataFrame()

    monkeypatch.setattr(websupplement, "_fetch_entity_web_records", fake_fetch)
    merged, diag = websupplement.supplement_kg_results(
        source_entities=["NovelDrugX"],
        kg_df=pd.DataFrame(),
        target_entities=["novel_syndrome_alpha"],
        source_entity_type="Chemical",
        target_entity_type="Disease",
        web_mode="on-sparse",
        kg_cypher_fn=failing_cypher,
        kg_relation_fn=fallback_relation,
    )

    assert diag["kg_lookup_hits"] >= 1
    expected_src_id = entity_align.make_web_entity_id("Chemical", "NovelDrugX")
    expected_tgt_id = entity_align.make_web_entity_id("Disease", "novel_syndrome_alpha")
    direct = merged[merged["query.stage"] == "web_supplement"]
    assert len(direct) == 2
    assert set(direct["path.0.id"]) == {expected_src_id}
    assert set(direct["path.2.id"]) == {expected_tgt_id}
    assert "GENE:6774" in (set(merged["path.0.id"]) | set(merged["path.2.id"]))


def test_noise_filtering_excludes_retracted_and_reagent_retains_negative_and_audit(monkeypatch):
    def fake_fetch(source, **kwargs):
        return (
            [
                {
                    "provider": "PubMed",
                    "origin": "web_literature",
                    "external_id": "PMID:1001",
                    "url": "https://pubmed.ncbi.nlm.nih.gov/1001/",
                    "title": "Doxycycline inhibits glioblastoma invasion",
                    "abstract": "Doxycycline suppressed glioblastoma progression.",
                    "pub_year": "2024",
                    "pub_types": ["Journal Article"],
                    "_queried_target": "glioblastoma",
                    "_scope_terms": [],
                },
                {
                    "provider": "PubMed",
                    "origin": "web_literature",
                    "external_id": "PMID:1002",
                    "url": "https://pubmed.ncbi.nlm.nih.gov/1002/",
                    "title": "Retracted: Doxycycline trial in glioblastoma",
                    "abstract": "Doxycycline improved glioblastoma outcomes.",
                    "pub_year": "2020",
                    "pub_types": ["Journal Article", "Retracted Publication"],
                    "_queried_target": "glioblastoma",
                    "_scope_terms": [],
                },
                {
                    "provider": "PubMed",
                    "origin": "web_literature",
                    "external_id": "PMID:1003",
                    "url": "https://pubmed.ncbi.nlm.nih.gov/1003/",
                    "title": "Gene modulation in glioblastoma",
                    "abstract": "A doxycycline-regulated shRNA knockdown system was used in glioblastoma cells.",
                    "pub_year": "2025",
                    "pub_types": ["Journal Article"],
                    "_queried_target": "glioblastoma",
                    "_scope_terms": [],
                },
                {
                    "provider": "PubMed",
                    "origin": "web_literature",
                    "external_id": "PMID:1004",
                    "url": "https://pubmed.ncbi.nlm.nih.gov/1004/",
                    "title": "Doxycycline combination in glioblastoma",
                    "abstract": "No survival advantage was observed and results do not support clinical use in glioblastoma.",
                    "pub_year": "2019",
                    "pub_types": ["Journal Article"],
                    "_queried_target": "glioblastoma",
                    "_scope_terms": [],
                },
            ],
            [],
            {"pubmed": 15},
        )

    monkeypatch.setattr(websupplement, "_fetch_entity_web_records", fake_fetch)
    merged, diag = websupplement.supplement_kg_results(
        source_entities=["Doxycycline"],
        kg_df=pd.DataFrame(),
        target_entities=["glioblastoma"],
        source_entity_type="Chemical",
        target_entity_type="Disease",
        web_mode="always",
        enable_kg_lookup=False,
    )

    assert len(merged) == 2
    assert set(merged["evidence.polarity"]) == {"positive", "negative"}
    assert not any("[RETRACTED]" in str(c) or "[REAGENT_INDUCIBLE_SYSTEM]" in str(c) for c in merged["path.1.condition"])
    assert diag["filtered_noise_count"] == 2
    assert len(diag["cards"]) == 4
    assert len(diag["filtered_noise_cards"]) == 2
    assert diag["raw_web_rows_count"] == 4
    assert "raw_web_df" not in merged.attrs
    assert len(merged.attrs["raw_web_rows"]) == 4
    assert len(websupplement.get_raw_web_df(merged)) == 4
    assert len(websupplement.get_raw_web_df(diag)) == 4
    assert json.dumps(diag)


def test_reagent_inducible_regex_expanded_and_spares_pharmacology():
    positives = [
        "doxycycline-inducible overexpression",
        "doxycycline-regulated expression",
        "tamoxifen-controlled Cre system",
        "tetracycline-dependent promoter",
        "doxycycline-responsive reporter",
        "tamoxifen-activatable fusion",
        "Tet-On inducible cells",
        "Tet-Off cassette",
        "TetR repressor",
        "rtTA transactivator",
        "rtTA2S-M2 lentivirus",
        "Cre-ERT2 knockin",
        "CreERT2 mice",
        "Cre-ER recombinase",
        "doxycycline-induced shRNA knockdown",
        "doxycycline-induced PTEN CRISPR/Cas9 system",
        "tamoxifen-induced Cre recombination",
        "doxycycline-induced transgene overexpression",
    ]
    for phrase in positives:
        assert websupplement.REAGENT_INDUCIBLE_RE.search(phrase), f"Expected reagent match: {phrase!r}"

    negatives = [
        "doxycycline-induced apoptosis",
        "doxycycline-induced cytotoxicity",
        "doxycycline-induced cell death in this system",
        "doxycycline-induced inhibition of MMP-9 expression",
        "tetracycline-induced antitumor activity",
        "tamoxifen-induced cell-cycle arrest in this system",
    ]
    for phrase in negatives:
        assert not websupplement.REAGENT_INDUCIBLE_RE.search(phrase), f"Unexpected reagent match: {phrase!r}"


def test_europepmc_fast_timeout_proxy_budget_and_circuit_breaker(monkeypatch):
    websupplement.reset_europepmc_circuit_breaker()
    recorded_timeouts = []
    recorded_max_total = []

    class DummyResp:
        def raise_for_status(self):
            return None

        def json(self):
            return {"resultList": {"result": []}}

    def fake_http(url, **kwargs):
        recorded_timeouts.append(kwargs.get("timeout"))
        recorded_max_total.append(kwargs.get("max_total_timeout"))
        return DummyResp()

    monkeypatch.setattr(websupplement, "_http_request", fake_http)
    fake_http._supports_total_timeout = True
    websupplement.search_europepmc("niclosamide", timeout=12.0)
    assert recorded_timeouts == [4.5]
    assert recorded_max_total == [4.5]

    # Verify _http_request enforces <= 4.5s total budget even with proxy env fallback
    monkeypatch.undo()
    websupplement.reset_europepmc_circuit_breaker()
    monkeypatch.setenv("HTTPS_PROXY", "http://127.0.0.1:9999")
    session_timeouts = []
    fake_now = [100.0]

    monkeypatch.setattr(websupplement.time, "monotonic", lambda: fake_now[0])

    def slow_get(self, url, **kwargs):
        t = float(kwargs.get("timeout"))
        session_timeouts.append(t)
        fake_now[0] += t
        raise requests.Timeout("simulated timeout")

    monkeypatch.setattr(requests.Session, "get", slow_get)
    monkeypatch.setattr(websupplement, "EUROPEPMC_CB_THRESHOLD", 2)
    monkeypatch.setattr(websupplement, "EUROPEPMC_CB_COOLDOWN_SECONDS", 60.0)

    with pytest.raises(requests.Timeout):
        websupplement.search_europepmc("niclosamide", timeout=12.0, proxy_mode="auto")
    assert len(session_timeouts) == 2
    assert all(t <= 4.5 for t in session_timeouts)
    assert sum(session_timeouts) <= 4.5 + 1e-6
    assert websupplement.get_europepmc_circuit_breaker_state()["consecutive_failures"] == 1
    assert websupplement.get_europepmc_circuit_breaker_state()["is_open"] is False

    # 2nd consecutive failure (HTTP 503) trips the breaker
    resp_503 = requests.Response()
    resp_503.status_code = 503

    def get_503(self, url, **kwargs):
        raise requests.HTTPError("503 Service Unavailable", response=resp_503)

    monkeypatch.setattr(requests.Session, "get", get_503)
    with pytest.raises(requests.HTTPError):
        websupplement.search_europepmc("niclosamide", timeout=12.0, proxy_mode="direct")

    cb_state = websupplement.get_europepmc_circuit_breaker_state()
    assert cb_state["is_open"] is True
    assert cb_state["trip_count"] == 1

    # 3rd call short-circuits immediately without hitting HTTP
    called = []
    monkeypatch.setattr(
        websupplement,
        "_http_request",
        lambda *a, **kw: called.append(a) or DummyResp(),
    )
    assert websupplement.search_europepmc("niclosamide", timeout=12.0) == []
    assert called == []

    websupplement.reset_europepmc_circuit_breaker()
    assert websupplement.get_europepmc_circuit_breaker_state()["is_open"] is False


def test_question_scope_keywords_and_mechanism_type_inference():
    q = "Can niclosamide sensitize pancreatic cancer to gemcitabine via HIF-1alpha?"
    scope = websupplement._extract_scope_keywords(q, exclude=["niclosamide", "pancreatic cancer"])
    assert "gemcitabine" in scope
    assert "HIF-1alpha" in scope
    assert "sensitize" not in scope
    assert "via" not in scope

    rec = {
        "provider": "PubMed",
        "title": "Niclosamide nanoparticles sensitize pancreatic cancer to gemcitabine via HIF-1α",
        "abstract": "Niclosamide inhibits HIF-1alpha and sensitizes pancreatic cancer to gemcitabine.",
    }
    mechs = websupplement._extract_mechanism_entities(
        rec,
        source="niclosamide",
        target="pancreatic cancer",
        scope_terms=scope,
        max_entities=2,
    )
    assert ("HIF-1α", "Gene") in mechs
    assert ("gemcitabine", "Chemical") in mechs
    assert all(name.casefold() not in {"sensitize", "via"} for name, _ in mechs)

    # Non-chemical English words & Title-case prose words must not become fake Chemical/Gene bridges
    for non_entity in (
        "sensitize", "via", "activate", "regulate", "evaluate", "mediate",
        "indicate", "control", "protocol", "determine", "examine", "baseline",
        "medicine", "alone", "none", "bone", "provide", "inside", "outside",
        "Evaluate", "Combination", "Progression",
    ):
        assert websupplement._infer_scope_entity_type(non_entity) is None, non_entity

    assert websupplement._infer_scope_entity_type("gemcitabine") == "Chemical"
    assert websupplement._infer_scope_entity_type("imatinib") == "Chemical"
    assert websupplement._infer_scope_entity_type("HIF-1alpha") == "Gene"
    assert websupplement._infer_scope_entity_type("STAT3") == "Gene"


def test_cell_and_pathway_extraction_rejects_prose_keeps_valid_entities():
    dxc_prose_rec = {
        "provider": "PubMed",
        "title": "Doxycycline (DXC) suppresses glioblastoma by activating DXC-sensitive STAT3",
        "abstract": (
            "Doxycycline (DXC) suppresses glioblastoma by activating DXC-sensitive STAT3, "
            "whereas U251 and GIC are cell models used in single cell assays and dead cell staining. "
            "Live cell, viable cell, primary cell, host cell, normal cell, whole cell, and target cell terms also appear."
        ),
    }
    dxc_mechs = websupplement._extract_mechanism_entities(
        dxc_prose_rec,
        source="Doxycycline",
        target="glioblastoma",
        max_entities=5,
    )
    dxc_names_low = {name.casefold() for name, _ in dxc_mechs}
    for bad in (
        "dxc", "u251", "gic",
        "are cell", "single cell", "dead cell", "live cell", "viable cell",
        "primary cell", "host cell", "normal cell", "whole cell", "target cell",
    ):
        assert bad not in dxc_names_low
    assert dxc_mechs == []

    pathway_prose_rec = {
        "provider": "PubMed",
        "title": "Niclosamide suppresses pancreatic adenocarcinoma pathway in pancreatic cancer",
        "abstract": "Niclosamide suppresses pancreatic adenocarcinoma pathway.",
    }
    pathway_mechs = websupplement._extract_mechanism_entities(
        pathway_prose_rec,
        source="Niclosamide",
        target="pancreatic cancer",
        max_entities=5,
    )
    pathway_names_low = {name.casefold() for name, _ in pathway_mechs}
    assert "niclosamide suppresses pancreatic adenocarcinoma pathway" not in pathway_names_low
    assert "pancreatic adenocarcinoma pathway" not in pathway_names_low

    # Valid pathways and biological cell types still extract cleanly
    bio_rec = {
        "provider": "PubMed",
        "title": "DrugX modulates Wnt/beta-catenin signaling pathway and PI3K/AKT pathway",
        "abstract": "In pancreatic stellate cells and T cells, DrugX regulates NF-κB signaling pathway and HIF-1α/VEGF axis.",
    }
    bio_mechs = websupplement._extract_mechanism_entities(
        bio_rec,
        source="DrugX",
        target="pancreatic cancer",
        max_entities=8,
    )
    assert ("Wnt/beta-catenin signaling pathway", "Pathway") in bio_mechs
    assert ("PI3K/AKT pathway", "Pathway") in bio_mechs
    assert ("NF-κB signaling pathway", "Pathway") in bio_mechs
    assert ("HIF-1α/VEGF axis", "Pathway") in bio_mechs
    assert ("pancreatic stellate cells", "Cell") in bio_mechs
    assert ("T cells", "Cell") in bio_mechs


def test_tier2_lookup_cap_deduplication_no_starvation(monkeypatch):
    # 5 records with repeated source/target and 2 unique mechanisms each (STAT3 in record 5)
    recs = []
    for idx in range(4):
        m1 = f"MECH-{idx * 2 + 1}α"
        m2 = f"MECH-{idx * 2 + 2}α"
        recs.append(
            {
                "provider": "PubMed",
                "origin": "web_literature",
                "external_id": f"PMID:910{idx}",
                "url": f"https://pubmed.ncbi.nlm.nih.gov/910{idx}/",
                "title": f"DrugAlpha modulates {m1} and {m2} in RareCondBeta",
                "abstract": f"DrugAlpha inhibits {m1} and activates {m2} in RareCondBeta.",
                "pub_year": "2025",
                "pub_types": ["Journal Article"],
                "_queried_target": "RareCondBeta",
                "_scope_terms": [],
            }
        )
    recs.append(
        {
            "provider": "PubMed",
            "origin": "web_literature",
            "external_id": "PMID:9105",
            "url": "https://pubmed.ncbi.nlm.nih.gov/9105/",
            "title": "DrugAlpha modulates MECH-9α and STAT3 in RareCondBeta",
            "abstract": "DrugAlpha inhibits MECH-9α and suppresses STAT3 in RareCondBeta.",
            "pub_year": "2025",
            "pub_types": ["Journal Article"],
            "_queried_target": "RareCondBeta",
            "_scope_terms": [],
        }
    )

    looked_up_names = []

    def fake_cypher(cypher, parameters=None):
        names = list((parameters or {}).get("names") or [])
        looked_up_names.extend(names)
        if any(str(n).upper() == "STAT3" for n in names):
            return pd.DataFrame([{"id": "GENE:6774", "name": "STAT3", "labels": ["Gene"]}])
        return pd.DataFrame(columns=["id", "name", "labels"])

    monkeypatch.setattr(websupplement, "_fetch_entity_web_records", lambda *a, **kw: (recs, [], {"pubmed": 10}))
    merged, diag = websupplement.supplement_kg_results(
        source_entities=["DrugAlpha"],
        kg_df=pd.DataFrame(),
        target_entities=["RareCondBeta"],
        source_entity_type="Chemical",
        target_entity_type="Disease",
        web_mode="always",
        web_max_results=5,
        kg_cypher_fn=fake_cypher,
    )

    assert "STAT3" in looked_up_names
    assert diag["kg_lookup_hits"] >= 1
    all_ids = set(merged["path.0.id"]) | set(merged["path.2.id"])
    assert "GENE:6774" in all_ids
    assert entity_align.make_web_entity_id("Gene", "STAT3") not in all_ids


def test_post_alignment_bridge_collision_drops_both_halves(monkeypatch):
    kg_df = pd.DataFrame(
        [
            {
                "path.0.id": "MESH:D009534",
                "path.0.name": "Niclosamide",
                "path.0.type": "Chemical",
                "path.1.relation": "co_mentioned",
                "path.1.info_source": "['PubMed']",
                "path.1.info_source_length": 1,
                "path.1.relation_confidence": 0.4,
                "path.1.condition": "undef",
                "path.1.original_relation": "Niclosamide and pancreatic cancer",
                "path.2.id": "DOID:4905",
                "path.2.name": "pancreatic cancer",
                "path.2.type": "Disease",
                "query.stage": "fallback_no_relation",
            }
        ]
    )

    recs = [
        {
            "provider": "PubMed",
            "origin": "web_literature",
            "external_id": "PMID:8801",
            "url": "https://pubmed.ncbi.nlm.nih.gov/8801/",
            "title": "Niclosamide inhibits STAT3 and pancreatic adenocarcinoma in pancreatic cancer",
            "abstract": "Niclosamide inhibits STAT3 in pancreatic adenocarcinoma.",
            "pub_year": "2025",
            "pub_types": ["Journal Article"],
            "mesh_terms": [("pancreatic adenocarcinoma", "D010190")],
            "_queried_target": "pancreatic cancer",
            "_scope_terms": [],
        }
    ]

    def fake_cypher(cypher, parameters=None):
        names = {str(n).casefold() for n in (parameters or {}).get("names") or []}
        rows = []
        if "pancreatic adenocarcinoma" in names:
            rows.append({"id": "DOID:4905", "name": "pancreatic adenocarcinoma", "labels": ["Disease"]})
        if "stat3" in names:
            rows.append({"id": "GENE:6774", "name": "STAT3", "labels": ["Gene"]})
        return pd.DataFrame(rows) if rows else pd.DataFrame(columns=["id", "name", "labels"])

    monkeypatch.setattr(websupplement, "_fetch_entity_web_records", lambda *a, **kw: (recs, [], {"pubmed": 10}))
    merged, diag = websupplement.supplement_kg_results(
        source_entities=["Niclosamide"],
        kg_df=kg_df,
        target_entities=["pancreatic cancer"],
        source_entity_type="Chemical",
        target_entity_type="Disease",
        web_mode="always",
        kg_cypher_fn=fake_cypher,
    )

    assert "_bridge_pair_id" not in merged.columns
    assert all("_bridge_pair_id" not in r for r in diag["raw_web_rows"])

    bridge_rows = merged[merged["query.stage"] == "web_bridge"]
    # Colliding bridge (pancreatic adenocarcinoma -> DOID:4905) must NOT leave an unpaired MESH:D009534 -> DOID:4905 web_bridge row
    colliding = bridge_rows[
        (bridge_rows["path.0.id"] == "MESH:D009534") & (bridge_rows["path.2.id"] == "DOID:4905")
    ]
    assert colliding.empty
    # Non-colliding STAT3 bridge pair remains intact
    assert len(bridge_rows) == 2
    assert set(zip(bridge_rows["path.0.id"], bridge_rows["path.2.id"])) == {
        ("MESH:D009534", "GENE:6774"),
        ("GENE:6774", "DOID:4905"),
    }


def test_merged_df_attrs_raw_web_rows_pandas_safe_and_get_raw_web_df(monkeypatch):
    recs = [
        {
            "provider": "PubMed",
            "origin": "web_literature",
            "external_id": "PMID:55555",
            "url": "https://pubmed.ncbi.nlm.nih.gov/55555/",
            "title": "Niclosamide inhibits STAT3 in pancreatic cancer",
            "abstract": "Niclosamide suppresses STAT3 signaling in pancreatic cancer.",
            "pub_year": "2024",
            "pub_types": ["Journal Article"],
            "_queried_target": "pancreatic cancer",
            "_scope_terms": [],
        }
    ]
    monkeypatch.setattr(websupplement, "_fetch_entity_web_records", lambda *a, **kw: (recs, [], {"pubmed": 5}))

    merged, diag = websupplement.supplement_kg_results(
        source_entities=["Niclosamide"],
        kg_df=pd.DataFrame(),
        target_entities=["pancreatic cancer"],
        source_entity_type="Chemical",
        target_entity_type="Disease",
        web_mode="always",
        enable_kg_lookup=False,
    )

    assert "raw_web_df" not in merged.attrs
    assert isinstance(merged.attrs.get("raw_web_rows"), list)
    assert len(str(merged)) > 0
    assert len(repr(merged)) > 0
    assert len(merged.to_string(max_cols=5)) > 0

    doubled = pd.concat([merged, merged], ignore_index=True)
    assert len(doubled) == 2 * len(merged)

    # Strong-KG / web_mode="off" DataFrame has empty raw_web_rows list and concatenates cleanly with non-empty merged
    strong_kg = pd.DataFrame(
        [
            {
                "path.0.id": "MESH:D009534",
                "path.0.name": "Niclosamide",
                "path.0.type": "Chemical",
                "path.1.relation": "pharmaco_effect_on",
                "path.1.info_source": "['DrugCentral']",
                "path.1.info_source_length": 1,
                "path.1.relation_confidence": 0.9,
                "path.1.condition": "approved",
                "path.1.original_relation": "pharmaco_effect_on",
                "path.2.id": "DOID:4905",
                "path.2.name": "pancreatic cancer",
                "path.2.type": "Disease",
                "query.stage": "strict_direct",
            }
        ]
    )
    empty_raw_df, empty_diag = websupplement.supplement_kg_results(
        source_entities=["Niclosamide"],
        kg_df=strong_kg,
        target_entities=["pancreatic cancer"],
        source_entity_type="Chemical",
        target_entity_type="Disease",
        web_mode="on-sparse",
        web_min_kg_strong=1,
    )
    assert empty_raw_df.attrs["raw_web_rows"] == []
    assert websupplement.get_raw_web_df(empty_raw_df).empty
    assert websupplement.get_raw_web_df(empty_diag).empty
    assert len(str(empty_raw_df)) > 0
    assert len(repr(empty_raw_df)) > 0

    combined = pd.concat([empty_raw_df, merged], ignore_index=True)
    assert len(combined) == len(empty_raw_df) + len(merged)

    raw_from_df = websupplement.get_raw_web_df(merged)
    raw_from_diag = websupplement.get_raw_web_df(diag)
    assert len(raw_from_df) == len(diag["raw_web_rows"])
    assert len(raw_from_diag) == len(diag["raw_web_rows"])


def test_infer_scope_entity_type_strong_suffixes_and_non_chemical_rejection():
    strong_chemicals = [
        "metformin",
        "simvastatin",
        "atorvastatin",
        "rosuvastatin",
        "olaparib",
        "rucaparib",
        "bortezomib",
        "carfilzomib",
        "sildenafil",
        "sirolimus",
        "everolimus",
        "abemaciclib",
        "palbociclib",
        "celecoxib",
        "ibuprofen",
        "gemcitabine",
        "niclosamide",
        "osimertinib",
        "remdesivir",
        "methotrexate",
    ]
    for chem in strong_chemicals:
        assert websupplement._infer_scope_entity_type(chem) == "Chemical", f"Expected Chemical for {chem!r}"

    non_chemicals = [
        "cytokine",
        "chemokine",
        "peptide",
        "polypeptide",
        "nucleotide",
        "oligonucleotide",
        "hormone",
        "alcohol",
        "aerosol",
        "steroid",
        "lipid",
        "glycoprotein",
        "histone",
        "intron",
        "exon",
        "codon",
        "private",
        "delicate",
        "intricate",
        "certificate",
        "communicate",
        "contaminate",
        "dominate",
        "terminate",
        "penetrate",
        "methylate",
        "acetylate",
        "ubiquitinate",
        "glycosylate",
        "phosphorylate",
        "stat",
        "mab",
        "nib",
        "vir",
        "cillin",
        "mycin",
        "amide",
        "statin",
    ]
    for term in non_chemicals:
        assert websupplement._infer_scope_entity_type(term) is None, f"Expected None for {term!r}"

    # End-to-end scope extraction & mechanism inference checks
    q1 = "Does remdesivir inhibit viral replication and cytokine storm in COVID-19?"
    kws1 = websupplement._extract_scope_keywords(q1, exclude=["remdesivir", "COVID-19"])
    rec1 = {
        "provider": "PubMed",
        "title": "Remdesivir inhibits viral replication and cytokine storm in COVID-19",
        "abstract": "Remdesivir reduces viral replication and cytokine storm in severe COVID-19.",
    }
    mechs1 = websupplement._extract_mechanism_entities(
        rec1, source="remdesivir", target="COVID-19", scope_terms=kws1, max_entities=4
    )
    assert all(name.casefold() != "cytokine" for name, _ in mechs1)

    q2 = "Evaluate baseline protocol for combination therapy with osimertinib and metformin"
    kws2 = websupplement._extract_scope_keywords(q2, exclude=["lung cancer"])
    rec2 = {
        "provider": "PubMed",
        "title": "Combination therapy with osimertinib and metformin in lung cancer",
        "abstract": "Baseline protocol evaluating osimertinib plus metformin.",
    }
    mechs2 = websupplement._extract_mechanism_entities(
        rec2, source="lung cancer", target=None, scope_terms=kws2, max_entities=4
    )
    assert ("osimertinib", "Chemical") in mechs2
    assert ("metformin", "Chemical") in mechs2

    # Additional cell-type coverage noted in Challenger review
    assert websupplement._is_valid_cell_phrase("cancer-associated fibroblasts")
    assert websupplement._is_valid_cell_phrase("myeloid-derived suppressor cells")


def test_infer_scope_entity_type_modifiers_clinical_english_peptides_and_losartan():
    # Hyphenated disease/condition adjectival modifiers must return None
    for modifier in (
        "cancer-associated",
        "tumor-associated",
        "diabetes-induced",
        "disease-modifying",
        "myeloid-derived",
        "TNF-induced",
        "HER2-negative",
    ):
        assert websupplement._infer_scope_entity_type(modifier) is None, modifier

    # Intact cell phrases containing disease modifiers must return "Cell", not "Disease"
    assert websupplement._infer_scope_entity_type("cancer-associated fibroblasts") == "Cell"
    assert websupplement._infer_scope_entity_type("tumor-associated macrophages") == "Cell"
    assert websupplement._infer_scope_entity_type("myeloid-derived suppressor cells") == "Cell"

    # Clinical/English -line/-side/-ool/-stat words & endogenous -statin peptides must return None
    for non_chem in (
        "frontline", "midline", "bloodline", "sideline", "baseline",
        "stool", "bedside", "upside", "downside", "backside",
        "reexamine", "intertwine", "subdivide",
        "thermostat", "hemostat", "cryostat",
        "somatostatin", "myostatin", "angiostatin", "follistatin", "endostatin",
        "cystatin", "vasostatin", "cortistatin", "canstatin", "tumstatin",
        "non-cytokine", "pre-baseline",
        # Bare 5+ char INN suffixes must remain rejected
        "sartan", "parib", "zomib", "ciclib", "lutamide", "prazole", "setron",
        "lukast", "gliptin", "gliflozin", "citabine", "arabine", "platin",
        "rubicin", "taxel", "poside", "cycline", "dronate", "trexate",
    ):
        assert websupplement._infer_scope_entity_type(non_chem) is None, f"Expected None for {non_chem!r}"

    # 2-char stem prefix before 5+ char INN suffixes (e.g., losartan) must classify as Chemical
    assert websupplement._infer_scope_entity_type("losartan") == "Chemical"
    assert websupplement._infer_scope_entity_type("nystatin") == "Chemical"


def test_mechanism_extraction_intact_cells_before_scope_and_no_clinical_false_bridges():
    q_caf = "Does niclosamide suppress cancer-associated fibroblasts and myeloid-derived suppressor cells?"
    kws_caf = websupplement._extract_scope_keywords(q_caf, exclude=["niclosamide"])
    rec_caf = {
        "provider": "PubMed",
        "origin": "web_literature",
        "external_id": "PMID:1",
        "title": q_caf,
        "abstract": "Niclosamide targets cancer-associated fibroblasts and myeloid-derived suppressor cells.",
    }
    mechs_caf = websupplement._extract_mechanism_entities(
        rec_caf, source="niclosamide", scope_terms=kws_caf, max_entities=2
    )
    assert mechs_caf == [
        ("cancer-associated fibroblasts", "Cell"),
        ("myeloid-derived suppressor cells", "Cell"),
    ]
    # Even with larger max_entities, split single-word fragment "fibroblasts" is not duplicated
    mechs_caf_4 = websupplement._extract_mechanism_entities(
        rec_caf, source="niclosamide", scope_terms=kws_caf, max_entities=4
    )
    assert mechs_caf_4 == [
        ("cancer-associated fibroblasts", "Cell"),
        ("myeloid-derived suppressor cells", "Cell"),
    ]

    q_tam = "Does niclosamide inhibit tumor-associated macrophages in pancreatic cancer?"
    kws_tam = websupplement._extract_scope_keywords(q_tam, exclude=["niclosamide", "pancreatic cancer"])
    rec_tam = {
        "provider": "PubMed",
        "origin": "web_literature",
        "external_id": "PMID:2",
        "title": q_tam,
        "abstract": "Niclosamide inhibits tumor-associated macrophages in pancreatic cancer.",
    }
    assert websupplement._extract_mechanism_entities(
        rec_tam, source="niclosamide", target="pancreatic cancer", scope_terms=kws_tam, max_entities=2
    ) == [("tumor-associated macrophages", "Cell")]

    q_clinical = "Does frontline osimertinib alter stool microbiome in lung cancer?"
    kws_clinical = websupplement._extract_scope_keywords(q_clinical, exclude=["osimertinib", "lung cancer"])
    rec_clinical = {
        "provider": "PubMed",
        "origin": "web_literature",
        "external_id": "PMID:3",
        "title": q_clinical,
        "abstract": "Frontline osimertinib alters stool microbiome composition in lung cancer.",
    }
    assert websupplement._extract_mechanism_entities(
        rec_clinical, source="osimertinib", target="lung cancer", scope_terms=kws_clinical, max_entities=4
    ) == []


def test_infer_scope_entity_type_r4_disease_modifiers_line_wide_and_xifen():
    # All 17 Challenger R4 hyphenated disease-modifier leaks + additional participle/prefix modifiers -> None
    for modifier in (
        "tumor-infiltrating",
        "tumor-bearing",
        "tumor-promoting",
        "tumor-targeting",
        "tumor-suppressive",
        "cancer-promoting",
        "cancer-causing",
        "cancer-fighting",
        "cancer-prone",
        "diabetes-prone",
        "disease-causing",
        "fibrosis-prone",
        "anti-cancer",
        "non-cancer",
        "pre-cancer",
        "pro-tumor",
        "anti-tumor",
        "tumor-naive",
        "cancer-treated",
        "tumor-exposed",
        "tumor-challenged",
        "tumor-stimulated",
        "tumor-depleted",
        "tumor-enriched",
        "tumor-restricted",
        "tumor-directed",
        "tumor-based",
        "tumor-responsive",
        "tumor-inducible",
        "tumor-refractory",
        "tumor-expressing",
        "tumor-producing",
        "tumor-secreting",
        "tumor-binding",
        "tumor-forming",
        "post-cancer",
        "pan-cancer",
        "peri-tumoral",
        "sub-tumor",
        "intra-tumor",
        "extra-tumor",
        "inter-tumor",
        "trans-tumor",
        "para-tumor",
        "pseudo-tumor",
        "tumor-stroma",
    ):
        assert websupplement._infer_scope_entity_type(modifier) is None, f"Expected None for {modifier!r}"

    # Genuine multi-word diseases, cells, and COVID-19 keep expected classification
    assert websupplement._infer_scope_entity_type("non-Hodgkin lymphoma") == "Disease"
    assert websupplement._infer_scope_entity_type("non-small cell lung cancer") == "Disease"
    assert websupplement._infer_scope_entity_type("cancer-associated fibroblasts") == "Cell"
    assert websupplement._infer_scope_entity_type("tumor-associated macrophages") == "Cell"
    assert websupplement._infer_scope_entity_type("COVID-19") in (None, "Disease")
    assert websupplement._infer_scope_entity_type("COVID-19") != "Gene"

    # Clinical -line / -wide terms must return None while real -line/-lline drugs stay Chemical
    for non_chem in (
        "firstline",
        "secondline",
        "thirdline",
        "fourthline",
        "lateline",
        "earlyline",
        "nextline",
        "multiline",
        "subline",
        "cellline",
        "microline",
        "macroline",
        "statewide",
        "countrywide",
        "citywide",
        "systemwide",
        "xifen",
    ):
        assert websupplement._infer_scope_entity_type(non_chem) is None, f"Expected None for {non_chem!r}"

    for chem in ("sertraline", "theophylline", "aminophylline", "tamoxifen", "4-hydroxytamoxifen"):
        assert websupplement._infer_scope_entity_type(chem) == "Chemical", f"Expected Chemical for {chem!r}"


def test_supplement_kg_results_r4_no_bogus_disease_or_line_wide_bridges(monkeypatch):
    cases = [
        (
            "TIL_Q",
            "Niclosamide",
            "pancreatic cancer",
            "Does niclosamide enhance tumor-infiltrating lymphocytes in pancreatic cancer?",
            "Niclosamide enhances tumor-infiltrating lymphocytes in pancreatic cancer.",
            [("lymphocytes", "Cell")],
        ),
        (
            "ANTI_TUMOR_Q",
            "osimertinib",
            "lung cancer",
            "Does anti-tumor immunity mediate osimertinib response in lung cancer?",
            "Anti-tumor immunity mediates osimertinib response in lung cancer.",
            [],
        ),
        (
            "TUMOR_PROMOTING_Q",
            "Niclosamide",
            "colitis",
            "Does niclosamide block tumor-promoting inflammation in colitis?",
            "Niclosamide blocks tumor-promoting inflammation in colitis.",
            [("inflammation", "Pathway")],
        ),
        (
            "FIRSTLINE_STATEWIDE_Q",
            "osimertinib",
            "lung cancer",
            "Does firstline osimertinib improve survival in statewide lung cancer cohorts?",
            "Firstline osimertinib improves survival in statewide lung cancer cohorts.",
            [],
        ),
        (
            "SUBLINE_RECOMBINE_Q",
            "tamoxifen",
            "breast cancer",
            "Does tamoxifen alter subline sensitivity in breast cancer?",
            "Tamoxifen alters subline sensitivity in breast cancer.",
            [],
        ),
    ]

    for label, src, tgt, question, title, expected_mechs in cases:
        kws = websupplement._extract_scope_keywords(question, exclude=[src, tgt])
        rec = {
            "provider": "PubMed",
            "origin": "web_literature",
            "external_id": f"PMID:{label}",
            "url": f"https://pubmed.ncbi.nlm.nih.gov/{label}/",
            "title": title,
            "abstract": title,
            "pub_year": "2025",
            "pub_types": ["Journal Article"],
            "_queried_target": tgt,
            "_scope_terms": kws,
        }
        mechs = websupplement._extract_mechanism_entities(
            rec, source=src, target=tgt, scope_terms=kws, max_entities=4
        )
        assert mechs == expected_mechs, f"{label}: got {mechs}"

        monkeypatch.setattr(websupplement, "_fetch_entity_web_records", lambda *a, _r=rec, **kw: ([dict(_r)], [], {"pubmed": 5}))
        merged, _ = websupplement.supplement_kg_results(
            source_entities=[src],
            kg_df=pd.DataFrame(),
            target_entities=[tgt],
            source_entity_type="Chemical",
            target_entity_type="Disease",
            question=question,
            web_mode="always",
            enable_kg_lookup=False,
        )
        bridge_rows = merged[merged["query.stage"] == "web_bridge"]
        if not expected_mechs:
            assert bridge_rows.empty, f"{label}: unexpected bridge rows {bridge_rows[['path.2.name', 'path.2.type']].to_dict('records')}"
        else:
            bridge_targets = {
                (r["path.2.name"], r["path.2.type"])
                for _, r in bridge_rows.iterrows()
                if r["path.0.name"].casefold() == src.casefold()
            }
            assert bridge_targets == set(expected_mechs), f"{label}: got {bridge_targets}"
            assert not any(
                r["path.2.type"] == "Disease" and r["path.0.name"].casefold() == src.casefold()
                for _, r in bridge_rows.iterrows()
            ), f"{label}: bogus Disease bridge emitted"


def test_dual_entity_grounding_rejects_fake_drug_fake_variant_and_fuzzy_ct_crossmatch(monkeypatch):
    # 1) Fake drug Zorblaxinib + generic glioblastoma paper returned by ungrounded search -> 0 rows
    fake_drug_recs = [
        {
            "provider": "PubMed",
            "origin": "web_literature",
            "external_id": "PMID:990001",
            "title": "Standard temozolomide and radiation in newly diagnosed glioblastoma",
            "abstract": "Temozolomide improves survival in glioblastoma multiforme patients.",
            "pub_year": "2024",
            "pub_types": ["Journal Article"],
            "_queried_target": "glioblastoma",
            "_scope_terms": [],
        },
        {
            "provider": "ClinicalTrials",
            "origin": "web_clinical_trial",
            "external_id": "NCT03400124",
            "title": "Perioperative Antibiotics in Glioblastoma Surgery",
            "abstract": "Evaluating routine antibiotic prophylaxis during craniotomy for glioblastoma.",
            "conditions": ["Glioblastoma"],
            "interventions": ["Antibiotics"],
            "drug_interventions": ["Antibiotics"],
            "trial_status": "COMPLETED",
            "_queried_target": "glioblastoma",
            "_scope_terms": [],
        },
    ]
    rows_fake, _ = websupplement._records_to_brick_rows(
        source="Zorblaxinib",
        source_type="Chemical",
        source_id_hint="",
        target_type="Disease",
        records=fake_drug_recs,
    )
    assert rows_fake == []

    # Fuzzy ClinicalTrials "Antibiotics" arm without Amoxicillin mention must also be rejected
    rows_amox, _ = websupplement._records_to_brick_rows(
        source="Amoxicillin",
        source_type="Chemical",
        source_id_hint="",
        target_type="Disease",
        records=fake_drug_recs[1:],
    )
    assert rows_amox == []

    # 2) Non-existent mutation BRAF V600Z vs real BRAF V600E paper -> 0 rows for V600Z, >=1 row for V600E
    v600e_rec = {
        "provider": "PubMed",
        "origin": "web_literature",
        "external_id": "PMID:990002",
        "title": "Targeted inhibition of BRAF V600E (p.Val600Glu) in metastatic melanoma",
        "abstract": "Vemurafenib inhibits BRAF V600E mutant melanoma progression.",
        "pub_year": "2024",
        "pub_types": ["Journal Article"],
        "_queried_target": "melanoma",
        "_scope_terms": [],
    }
    rows_v600z, _ = websupplement._records_to_brick_rows(
        source="BRAF V600Z",
        source_type="Mutation",
        source_id_hint="",
        target_type="Disease",
        records=[v600e_rec],
    )
    assert rows_v600z == []

    rows_v600e, _ = websupplement._records_to_brick_rows(
        source="BRAF V600E",
        source_type="Mutation",
        source_id_hint="",
        target_type="Disease",
        records=[v600e_rec],
    )
    assert len(rows_v600e) >= 1

    # 3) _fetch_entity_web_records never sends unquoted bag-of-words queries and logs Stage B empty SERP warnings
    seen_pubmed_queries = []
    monkeypatch.setattr(websupplement, "search_pubmed", lambda q, **kw: seen_pubmed_queries.append(q) or [])
    monkeypatch.setattr(websupplement, "search_europepmc", lambda q, **kw: [])
    monkeypatch.setattr(websupplement, "search_clinicaltrials", lambda *a, **kw: [])
    monkeypatch.setattr(websupplement, "search_ddg_lite", lambda q, **kw: [])
    monkeypatch.setattr(websupplement, "search_bing_web", lambda q, **kw: [])

    warnings_box = []
    recs_out, errs_out, _ = websupplement._fetch_entity_web_records(
        "Zorblaxinib",
        targets=["glioblastoma"],
        source_type="Chemical",
        target_type="Disease",
        relation=None,
        question=None,
        providers=["pubmed", "clinicaltrials", "ddg", "bing"],
        max_results=5,
        year_from=None,
        timeout=5.0,
        proxy_mode="direct",
        warnings_out=warnings_box,
    )
    assert recs_out == []
    assert errs_out == []
    assert all('"Zorblaxinib"' in q and '"glioblastoma"' in q for q in seen_pubmed_queries)
    assert {w["provider"] for w in warnings_box} == {"ddg", "bing"}
    assert all(w["warning"] == "empty_or_unparseable_serp_response" for w in warnings_box)


def test_homonym_gene_disambiguation_blocks_english_words_and_cat_questionnaire_keeps_real_genes():
    noise_records = [
        (
            "IMPACT",
            "Diabetes Mellitus, Type 2",
            {
                "provider": "PubMed",
                "origin": "web_literature",
                "external_id": "PMID:88001",
                "title": "Socioeconomic impact on Diabetes Mellitus, Type 2 outcomes",
                "abstract": "IMPACT: Glycemic control had a major impact on Type 2 diabetes complications.",
                "_queried_target": "Diabetes Mellitus, Type 2",
            },
        ),
        (
            "REST",
            "heart failure",
            {
                "provider": "PubMed",
                "origin": "web_literature",
                "external_id": "PMID:88002",
                "title": "Bed rest versus exercise rehabilitation in chronic heart failure",
                "abstract": "Prolonged rest did not improve ejection fraction in heart failure patients.",
                "_queried_target": "heart failure",
            },
        ),
        (
            "CAT",
            "chronic obstructive pulmonary disease",
            {
                "provider": "PubMed",
                "origin": "web_literature",
                "external_id": "PMID:88003",
                "title": "COPD Assessment Test (CAT) scores predict exacerbation in chronic obstructive pulmonary disease",
                "abstract": "Patients completed the COPD Assessment Test (CAT) questionnaire at baseline.",
                "_queried_target": "chronic obstructive pulmonary disease",
            },
        ),
    ]
    for sym, tgt, rec in noise_records:
        rows, _ = websupplement._records_to_brick_rows(
            source=sym,
            source_type="Gene",
            source_id_hint="",
            target_type="Disease",
            records=[rec],
        )
        assert rows == [], f"Expected 0 rows for homonym noise on {sym}, got {rows}"

    real_gene_records = [
        (
            "IMPACT",
            "glioblastoma",
            {
                "provider": "PubMed",
                "origin": "web_literature",
                "external_id": "PMID:88101",
                "title": "IMPACT gene overexpression inhibits GCN2 kinase in glioblastoma",
                "abstract": "High IMPACT mRNA expression promotes survival in glioblastoma cells.",
                "_queried_target": "glioblastoma",
            },
        ),
        (
            "REST",
            "glioblastoma",
            {
                "provider": "PubMed",
                "origin": "web_literature",
                "external_id": "PMID:88102",
                "title": "REST transcription factor represses neuronal differentiation in glioblastoma",
                "abstract": "Silencing of REST protein reduces glioblastoma stemness.",
                "_queried_target": "glioblastoma",
            },
        ),
        (
            "CAT",
            "chronic obstructive pulmonary disease",
            {
                "provider": "PubMed",
                "origin": "web_literature",
                "external_id": "PMID:88103",
                "title": "Catalase (CAT) promoter polymorphism is associated with chronic obstructive pulmonary disease",
                "abstract": "Antioxidant enzyme Catalase (CAT) gene expression is reduced in chronic obstructive pulmonary disease.",
                "_queried_target": "chronic obstructive pulmonary disease",
            },
        ),
    ]
    for sym, tgt, rec in real_gene_records:
        rows, _ = websupplement._records_to_brick_rows(
            source=sym,
            source_type="Gene",
            source_id_hint="",
            target_type="Disease",
            records=[rec],
        )
        assert len(rows) >= 1, f"Expected real gene paper to pass for {sym}"


def test_adverse_toxicity_animal_model_and_lab_vehicle_cautions(monkeypatch):
    # 1) Pembrolizumab-induced myocarditis -> ADVERSE_OR_TOXICITY (polarity=negative, 0 bridge rows)
    tox_rec = {
        "provider": "PubMed",
        "origin": "web_literature",
        "external_id": "PMID:77001",
        "title": "Pembrolizumab-induced myocarditis: an immune-related adverse event treated with corticosteroids",
        "abstract": "Fatal pembrolizumab-induced myocarditis occurred after immune checkpoint blockade and was treated with methylprednisolone.",
        "pub_year": "2024",
        "pub_types": ["Case Reports"],
        "_queried_target": "myocarditis",
        "_scope_terms": [],
    }
    tox_rows, _ = websupplement._records_to_brick_rows(
        source="Pembrolizumab",
        source_type="Chemical",
        source_id_hint="MESH:C582435",
        target_type="Disease",
        records=[tox_rec],
    )
    assert len(tox_rows) == 1
    assert tox_rows[0]["evidence.polarity"] == "negative"
    assert "[ADVERSE_OR_TOXICITY]" in tox_rows[0]["path.1.condition"]
    assert all(r["query.stage"] != "web_bridge" for r in tox_rows)

    # 2) Streptozotocin-induced diabetes model + Puromycin selection + Tamoxifen Cre-ERT2/atg7iKO -> filtered as noise
    noise_recs = [
        (
            "Streptozotocin",
            "diabetes",
            {
                "provider": "PubMed",
                "origin": "web_literature",
                "external_id": "PMID:77002",
                "title": "Protective effects of curcumin in streptozotocin-induced diabetic rats",
                "abstract": "Experimental diabetes was induced using streptozotocin-induced diabetic model rats.",
                "_queried_target": "diabetes",
            },
            "[DISEASE_INDUCING_MODEL]",
        ),
        (
            "Puromycin",
            "breast cancer",
            {
                "provider": "PubMed",
                "origin": "web_literature",
                "external_id": "PMID:77003",
                "title": "CRISPR knockout of YAP1 in breast cancer",
                "abstract": "Cells were transduced with lentiviral sgRNA and selected with puromycin in breast cancer.",
                "_queried_target": "breast cancer",
            },
            "[EXPERIMENTAL_REAGENT_OR_VEHICLE]",
        ),
        (
            "Tamoxifen",
            "Alzheimer's disease",
            {
                "provider": "PubMed",
                "origin": "web_literature",
                "external_id": "PMID:77004",
                "title": "Microglial atg7iKO inducible switch in Alzheimer's disease mice",
                "abstract": "After tamoxifen administration, conditional knock-in allelic switch mice modeled Alzheimer's disease.",
                "_queried_target": "Alzheimer's disease",
            },
            "[REAGENT_INDUCIBLE_SYSTEM]",
        ),
    ]
    for src, tgt, rec, expected_marker in noise_recs:
        monkeypatch.setattr(websupplement, "_fetch_entity_web_records", lambda *a, _r=rec, **kw: ([dict(_r)], [], {"pubmed": 5}))
        merged, diag = websupplement.supplement_kg_results(
            source_entities=[src],
            kg_df=pd.DataFrame(),
            target_entities=[tgt],
            source_entity_type="Chemical",
            target_entity_type="Disease",
            web_mode="always",
            enable_kg_lookup=False,
        )
        assert merged.empty, f"Expected noise exclusion for {src} -> {tgt}"
        assert diag["filtered_noise_count"] == 1
        assert expected_marker in diag["raw_web_rows"][0]["path.1.condition"]


def test_clinical_negation_phrases_and_trial_protocol_only_neutrality():
    neg1 = websupplement._analyze_text_evidence(
        "Randomized trial of ivermectin in outpatient COVID-19",
        "The findings do not support utilizing ivermectin for treatment of mild COVID-19.",
        source="Ivermectin",
        target="COVID-19",
        source_type="Chemical",
        target_type="Disease",
    )
    assert neg1["polarity"] == "negative"
    assert "NOT_SUPPORTED" in neg1["cautions"]

    neg2 = websupplement._analyze_text_evidence(
        "Observational cohort of hydroxychloroquine in hospitalized COVID-19",
        "Hydroxychloroquine administration was not shown to improve intubation-free survival in COVID-19.",
        source="Hydroxychloroquine",
        target="COVID-19",
        source_type="Chemical",
        target_type="Disease",
    )
    assert neg2["polarity"] == "negative"
    assert "FAILED_ENDPOINT" in neg2["cautions"]

    ct_protocol = {
        "provider": "ClinicalTrials",
        "origin": "web_clinical_trial",
        "external_id": "NCT06123456",
        "title": "Phase 3 Study of Resmetirom in Patients With NASH",
        "abstract": "Phase: PHASE3. Status: RECRUITING. Conditions: NASH. Interventions: Resmetirom, Placebo. This trial evaluates Resmetirom in NASH.",
        "conditions": ["NASH"],
        "interventions": ["Resmetirom", "Placebo"],
        "drug_interventions": ["Resmetirom"],
        "trial_status": "RECRUITING",
        "has_results": False,
        "_queried_target": "NASH",
        "_scope_terms": [],
    }
    rows, _ = websupplement._records_to_brick_rows(
        source="Resmetirom",
        source_type="Chemical",
        source_id_hint="",
        target_type="Disease",
        records=[ct_protocol],
    )
    assert len(rows) == 1
    assert rows[0]["evidence.polarity"] == "neutral"
    assert "[TRIAL_PROTOCOL_ONLY]" in rows[0]["path.1.condition"]
    assert "polarity=neutral" in rows[0]["path.1.condition"]
    assert float(rows[0]["path.1.relation_confidence"]) <= 0.52


def test_open_target_and_web_bridge_purification():
    # 1) Pathway open target rejects Kidney / Exome / Phenotype and emits 0 paper-title WEB_CTX nodes
    pathway_rec = {
        "provider": "PubMed",
        "origin": "web_literature",
        "external_id": "PMID:66001",
        "title": "Exome sequencing of PKD1 in polycystic kidney cohorts",
        "abstract": "Whole exome sequencing identified PKD1 variants.",
        "mesh_terms": [("Kidney", "MESH:D007668"), ("Exome", "MESH:D059472"), ("Phenotype", "MESH:D010641")],
        "chemicals": [],
    }
    assert websupplement._extract_open_targets_from_record(
        pathway_rec, source="PKD1", target_type="Pathway"
    ) == []

    # 2) Cell open target with no cell mentions returns [] instead of paper title
    cell_empty_rec = {
        "provider": "PubMed",
        "origin": "web_literature",
        "external_id": "PMID:66002",
        "title": "Genomic landscape of rare sarcomas in 2025",
        "abstract": "Whole-genome profiling revealed structural rearrangements.",
        "mesh_terms": [],
        "chemicals": [],
    }
    assert websupplement._extract_open_targets_from_record(
        cell_empty_rec, source="TP53", target_type="Cell"
    ) == []

    # 3) Chemical open target rejects proteins / broad classes / placebos while keeping real chemicals
    chem_rec = {
        "provider": "PubMed",
        "origin": "web_literature",
        "external_id": "PMID:66003",
        "title": "SLC30A8 variants and metformin response",
        "abstract": "SLC30A8 modulates metformin efficacy.",
        "mesh_terms": [],
        "chemicals": [
            ("Zinc Transporter 8", "MESH:C1"),
            ("Cation Transport Proteins", "MESH:D1"),
            ("TCF7L2 protein, human", "MESH:C2"),
            ("Sulfonylurea Compounds", "MESH:D2"),
            ("Metformin", "MESH:D008687"),
        ],
    }
    chem_targets = websupplement._extract_open_targets_from_record(
        chem_rec, source="SLC30A8", target_type="Chemical", max_targets=5
    )
    assert [t[0] for t in chem_targets] == ["Metformin"]

    # 4) Bridge purification: NaV1.8 -> SCN10A (not NAV1), BRCA1 Protein -> Gene, no MB-231 / CoV-2 / factor-1α / unrequested co-drugs
    bridge_rec = {
        "provider": "PubMed",
        "origin": "web_literature",
        "external_id": "PMID:66004",
        "title": "Suzetrigine selective inhibitor of NaV1.8 in MDA-MB-231 and SARS-CoV-2 pain models",
        "abstract": "Suzetrigine blocks NaV1.8 without altering hypoxia-inducible factor-1α.",
        "chemicals": [
            ("BRCA1 Protein", "MESH:C3"),
            ("Pembrolizumab (200 mg", "MESH:C4"),
            ("Placebo oral tablet", ""),
            ("Antineoplastic Agents", "MESH:D3"),
        ],
        "mesh_terms": [],
    }
    mechs = websupplement._extract_mechanism_entities(
        bridge_rec,
        source="Suzetrigine",
        target="acute pain",
        source_type="Chemical",
        max_entities=6,
    )
    mech_dict = dict(mechs)
    assert mech_dict.get("BRCA1") == "Gene"
    assert mech_dict.get("SCN10A") == "Gene"
    for forbidden in ("NAV1", "NaV1", "MB-231", "CoV-2", "factor-1α", "Pembrolizumab", "Placebo", "Antineoplastic Agents"):
        assert forbidden not in mech_dict


def test_round2_balanced_parentheses_and_structured_protein_family_rejection():
    assert websupplement._strip_outer_punct("Lipoprotein(a)") == "Lipoprotein(a)"
    assert websupplement._strip_outer_punct("(Lipoprotein(a))") == "Lipoprotein(a)"
    assert websupplement._strip_outer_punct("(+)-JQ1") == "(+)-JQ1"
    assert websupplement._strip_outer_punct("Poly(I:C)") == "Poly(I:C)"
    assert websupplement._strip_outer_punct("Benzo[a]pyrene") == "Benzo[a]pyrene"
    assert websupplement._strip_outer_punct("metformin)") == "metformin"
    assert websupplement._strip_outer_punct("(metformin") == "metformin"

    for non_chem in (
        "Lipoprotein(a)",
        "Apolipoprotein(a)",
        "NLR Family, Pyrin Domain-Containing 3 Protein",
        "X-Box Binding Protein 1",
        "Heterogeneous-Nuclear Ribonucleoprotein K",
        "Transforming Growth Factor beta",
        "Proteome",
        "Phosphoproteins",
        "Lysophospholipids",
        "Gasdermins",
        "Inflammasomes",
        "Interleukin-1beta",
        "Interferon Type I",
    ):
        cleaned, stype = websupplement._classify_structured_substance(non_chem)
        assert stype is None, f"Expected non-Chemical rejection for {non_chem!r}, got {(cleaned, stype)!r}"
        assert cleaned.count("(") == cleaned.count(")")

    # Specific gene-protein entries still resolve to Gene
    assert websupplement._classify_structured_substance("BRCA1 Protein") == ("BRCA1", "Gene")
    assert websupplement._classify_structured_substance("TCF7L2 protein, human") == ("TCF7L2", "Gene")
    # Real drugs still resolve to Chemical
    assert websupplement._classify_structured_substance("Pelacarsen") == ("Pelacarsen", "Chemical")
    assert websupplement._classify_structured_substance("Drug: Olpasiran (75 mg)") == ("Olpasiran", "Chemical")


def test_round2_homonym_acronyms_and_clinicaltrials_background_chemical_guard():
    # Non-gene inline expansions, plurals (ACEs/METs), microbiome richness (ACE; Chao1), syndrome diagnosis of WAS, lipid LPA
    false_gene_cases = [
        ("ACE", "Adipokines in depressed women", "Adverse childhood experiences (ACE) elevate the risk of major depressive disorder."),
        ("ACE", "Childhood trauma and depression", "Preventing ACEs and incorporating ACE history into clinical assessment for MDD."),
        ("ACE", "Gut microbiota in major depression", "Sequencing 16S rRNA gene showed no group differences in richness (ACE; Chao1) in MDD."),
        ("WAS", "Cohort Study of Classic Wiskott-Aldrich Syndrome Cases", "Thirty-eight boys with a definite diagnosis of WAS were evaluated in the Asthma Research Institute."),
        ("LPA", "LPAR1 inhibition in fibrosis", "Lysophosphatidic acid (LPA)-mediated activation of LPAR1 drives pulmonary fibrosis."),
        ("LPA", "Hnrnpk protects against osteoarthritis", "Intra-articular injection of LPA ameliorates cartilage degeneration."),
        ("MET", "Physical activity and obesity", "Metabolic equivalent of task (MET) and weekly METs inversely correlated with obesity."),
        ("BAD", "Lacunar stroke outcomes", "Branch atheromatous disease (BAD) was associated with progressive motor deficits in stroke."),
    ]
    for sym, title, abstract in false_gene_cases:
        rec = {"provider": "PubMed", "title": title, "abstract": abstract, "chemicals": [], "mesh_terms": []}
        assert not websupplement._verify_entity_grounded_in_record(sym, "Gene", rec, role="source"), f"Should reject {sym}: {title}"

    # Genuine molecular ACE / WAS / LPA gene records remain grounded
    true_gene_cases = [
        ("ACE", "ACE gene polymorphism in depression", "Angiotensin-converting enzyme (ACE) I/D polymorphism was genotyped in major depressive disorder."),
        ("WAS", "WAS gene expression in airway inflammation", "WAS protein (WASp) regulates T-cell cytoskeleton signaling in asthma."),
        ("LPA", "Lipoprotein(a): from Causality to Treatment", "Genetic variants of the LPA gene determine apolipoprotein(a) isoform size."),
    ]
    for sym, title, abstract in true_gene_cases:
        rec = {"provider": "PubMed", "title": title, "abstract": abstract, "chemicals": [], "mesh_terms": []}
        assert websupplement._verify_entity_grounded_in_record(sym, "Gene", rec, role="source"), f"Should keep {sym}: {title}"

    # ClinicalTrials background-only mention of chemical model/reagent must be rejected when role="source"
    ct_bg = {
        "provider": "ClinicalTrials",
        "origin": "web_clinical_trial",
        "external_id": "NCT09990001",
        "title": "The Effect of Gluten-free Diet on Parkinsonism",
        "abstract": "Investigations focus on gluten-free diet in chronic MPTP-induced mouse model of Parkinson disease.",
        "conditions": ["Parkinson Disease"],
        "interventions": ["Gluten-free Diet"],
        "drug_interventions": [],
    }
    assert not websupplement._verify_entity_grounded_in_record("MPTP", "Chemical", ct_bg, role="source")

    # Institutional registry/hospital affiliation must not falsely ground a Disease target when disease is otherwise absent
    inst_rec = {
        "provider": "PubMed",
        "title": "A Cohort Study of 38 Classic Wiskott-Aldrich Syndrome Cases with Six Novel Mutations",
        "abstract": "Wiskott-Aldrich syndrome (WAS) patients underwent WAS gene analysis at the Immunology, Asthma, and Allergy Research Institute registry in Tehran.",
        "chemicals": [],
        "mesh_terms": [],
    }
    assert websupplement._verify_entity_grounded_in_record("WAS", "Gene", inst_rec, role="source")
    assert not websupplement._verify_entity_grounded_in_record("asthma", "Disease", inst_rec, role="target")


def test_round2_expanded_toxicity_models_reagents_negations_and_bridges(monkeypatch):
    # 1) Expanded epidemiological & oncology adverse-event toxicities -> negative + [ADVERSE_OR_TOXICITY]
    tox_cases = [
        (
            "Rofecoxib",
            "myocardial infarction",
            "Cardiovascular safety of non-steroidal anti-inflammatory drugs",
            "Compared with placebo, rofecoxib was associated with the highest risk of myocardial infarction (RR 2.12).",
        ),
        (
            "Rofecoxib",
            "myocardial infarction",
            "Myocardial infarction and individual NSAIDs",
            "Low and high doses of diclofenac and rofecoxib were associated with high risk of AMI.",
        ),
        (
            "Rofecoxib",
            "myocardial infarction",
            "Upper GI toxicity of rofecoxib and naproxen",
            "The incidence of myocardial infarction was lower among patients in the naproxen group than among those in the rofecoxib group.",
        ),
        (
            "Rofecoxib",
            "myocardial infarction",
            "The futility of adverse drug event reporting systems for monitoring known safety issues: A case study of myocardial infarction with rofecoxib and other drugs.",
            "",
        ),
        (
            "Nivolumab",
            "pneumonitis",
            "Nivolumab plus ipilimumab versus nivolumab in microsatellite instability-high metastatic colorectal cancer (CheckMate 8HW)",
            "There were three treatment-related deaths: one event of myocarditis and pneumonitis each in the nivolumab plus ipilimumab group and one pneumonitis event in the nivolumab group.",
        ),
        (
            "Nivolumab",
            "pneumonitis",
            "Adjuvant Nivolumab versus Placebo in Urothelial Carcinoma",
            "Two treatment-related deaths due to pneumonitis were noted in the nivolumab group.",
        ),
        (
            "Clozapine",
            "agranulocytosis",
            "Agranulocytosis and clozapine.",
            "",
        ),
        (
            "Haloperidol",
            "parkinsonism",
            "Valproate-induced Periorbital Edema",
            "When he developed drug-induced parkinsonism, the haloperidol was stopped.",
        ),
        (
            "Haloperidol",
            "parkinsonism",
            "Safety of olanzapine",
            "Clinical safety database included 810 patients treated with haloperidol. Significant adverse events and minimal parkinsonism were noted.",
        ),
    ]
    for src, tgt, title, body in tox_cases:
        res = websupplement._analyze_text_evidence(
            title, body, source=src, target=tgt, source_type="Chemical", target_type="Disease"
        )
        assert res["polarity"] == "negative", f"Expected negative toxicity polarity for {src} -> {tgt}: {title}"
        assert "ADVERSE_OR_TOXICITY" in res["cautions"]

    # Therapeutic oncology efficacy with TRAEs in patients with the target cancer MUST remain positive!
    onc_pos = websupplement._analyze_text_evidence(
        "First-Line Zongertinib in Advanced HER2-Mutant Non-Small-Cell Lung Cancer",
        "Zongertinib showed sustained efficacy in previously untreated patients with HER2-mutant NSCLC. Treatment-related adverse events occurred in 65%.",
        source="Zongertinib",
        target="non-small cell lung cancer",
        source_type="Chemical",
        target_type="Disease",
    )
    assert onc_pos["polarity"] == "positive"
    assert "ADVERSE_OR_TOXICITY" not in onc_pos["cautions"]

    # 2) Expanded animal disease-inducing models (CCl4, LPS, Bleomycin, STZ-hyperglycemia) & Matrigel scaffold -> filtered noise
    model_reagent_cases = [
        (
            "Carbon tetrachloride",
            "liver fibrosis",
            {
                "provider": "PubMed",
                "origin": "web_literature",
                "external_id": "PMID:88001",
                "title": "Mangiferin relieves CCl4-induced liver fibrosis in mice",
                "abstract": "Mice were treated with carbon tetrachloride (CCl4) via intraperitoneal injection for 4 weeks.",
                "_queried_target": "liver fibrosis",
            },
            "[DISEASE_INDUCING_MODEL]",
        ),
        (
            "Lipopolysaccharide",
            "sepsis",
            {
                "provider": "PubMed",
                "origin": "web_literature",
                "external_id": "PMID:88002",
                "title": "Blood-Brain Barrier Disruption by Lipopolysaccharide and Sepsis-Associated Encephalopathy",
                "abstract": "Lipopolysaccharide signaling drives experimental sepsis in mice.",
                "_queried_target": "sepsis",
            },
            "[DISEASE_INDUCING_MODEL]",
        ),
        (
            "Bleomycin",
            "pulmonary fibrosis",
            {
                "provider": "PubMed",
                "origin": "web_literature",
                "external_id": "PMID:88003",
                "title": "N-Acetylglucosamine mitigates lung injury and pulmonary fibrosis induced by bleomycin",
                "abstract": "NAG treatment improves pulmonary function in bleomycin (BLM)-induced lung injury model.",
                "_queried_target": "pulmonary fibrosis",
            },
            "[DISEASE_INDUCING_MODEL]",
        ),
        (
            "Streptozotocin",
            "non-small cell lung cancer",
            {
                "provider": "PubMed",
                "origin": "web_literature",
                "external_id": "PMID:88004",
                "title": "Hyperglycemia promotes K-Ras-induced lung tumorigenesis",
                "abstract": "Inducible K-Ras NSCLC mouse model was treated with subtoxic doses of streptozotocin (STZ) to induce chronic hyperglycemia.",
                "_queried_target": "non-small cell lung cancer",
            },
            "[DISEASE_INDUCING_MODEL]",
        ),
        (
            "Matrigel",
            "breast cancer",
            {
                "provider": "PubMed",
                "origin": "web_literature",
                "external_id": "PMID:88005",
                "title": "Breast cancer cells and macrophages in a paracrine-juxtacrine loop",
                "abstract": "Breast cancer organoid spheroid cultures were embedded in Matrigel to assay invasion.",
                "_queried_target": "breast cancer",
            },
            "[EXPERIMENTAL_REAGENT_OR_VEHICLE]",
        ),
    ]
    for src, tgt, rec, marker in model_reagent_cases:
        monkeypatch.setattr(websupplement, "_fetch_entity_web_records", lambda *a, _r=rec, **kw: ([dict(_r)], [], {"pubmed": 5}))
        merged, diag = websupplement.supplement_kg_results(
            source_entities=[src],
            kg_df=pd.DataFrame(),
            target_entities=[tgt],
            source_entity_type="Chemical",
            target_entity_type="Disease",
            web_mode="always",
            enable_kg_lookup=False,
        )
        assert merged.empty, f"Expected noise filter for {src} -> {tgt}"
        assert marker in diag["raw_web_rows"][0]["path.1.condition"]

    # 3) Subtle clinical trial failure / early termination negations
    semag = websupplement._analyze_text_evidence(
        "A phase 3 trial of semagacestat for treatment of Alzheimer's disease",
        "The trial, which was intended to last 76 weeks, was terminated before completion because semagacestat was associated with worse cognitive outcomes and an unfavorable risk-benefit profile.",
        source="Semagacestat",
        target="Alzheimer disease",
        source_type="Chemical",
        target_type="Disease",
    )
    assert semag["polarity"] == "negative"
    assert "TRIAL_STOPPED" in semag["cautions"]

    # 4) Bridge hygiene: reject FIRE-3, VX-770, ligand-1, trophoblast cell-surface antigen 2 slice, and strip "additional " from pathway
    mech_rec = {
        "provider": "PubMed",
        "title": "Datopotamab deruxtecan targets trophoblast cell-surface antigen 2 in FIRE-3 and VX-770 cohorts",
        "abstract": "Programmed death-ligand-1 and additional RAS pathway signaling were profiled with TACSTD2.",
        "chemicals": [("TACSTD2 protein, human", "MESH:C9")],
        "mesh_terms": [("Antigens, Neoplasm", "MESH:D000951")],
    }
    mechs = websupplement._extract_mechanism_entities(
        mech_rec,
        source="Datopotamab deruxtecan",
        target="breast cancer",
        source_type="Chemical",
        target_type="Disease",
        max_entities=6,
    )
    mdict = dict(mechs)
    assert mdict.get("TACSTD2") == "Gene"
    assert mdict.get("RAS pathway") == "Pathway"
    for bad in ("FIRE-3", "VX-770", "ligand-1", "trophoblast cell", "additional RAS pathway", "Antigens, Neoplasm"):
        assert bad not in mdict

    # 5) Open-target hygiene: rodent Title-case Gsdmd(-/-), no "Apoptosis Regulatory Proteins" Pathway, no leading "and " in Disease
    gsdmd_rec = {
        "provider": "PubMed",
        "title": "Caspase-11 cleaves gasdermin D for non-canonical inflammasome signalling",
        "abstract": "Macrophages from Gsdmd(-/-) mice exhibit defective pyroptosis.",
        "mesh_terms": [("Apoptosis Regulatory Proteins", "MESH:D051057"), ("Apoptosis", "MESH:D017209")],
        "chemicals": [],
    }
    assert websupplement._verify_entity_grounded_in_record("GSDMD", "Gene", gsdmd_rec, role="source")
    gsdmd_open = websupplement._extract_open_targets_from_record(gsdmd_rec, source="GSDMD", target_type="Pathway", max_targets=3)
    assert [t[0].casefold() for t in gsdmd_open] == ["pyroptosis"]

    dato_rec = {
        "provider": "PubMed",
        "title": "Datopotamab deruxtecan in Hormone Receptor-Positive and Triple-Negative Breast Cancer",
        "abstract": "Dato-DXd demonstrated antitumor activity in triple-negative breast cancer.",
        "mesh_terms": [("Breast Neoplasms", "MESH:D001943"), ("Antigens, Neoplasm", "MESH:D000951")],
        "chemicals": [],
    }
    dato_open = websupplement._extract_open_targets_from_record(dato_rec, source="Datopotamab deruxtecan", target_type="Disease", max_targets=3)
    assert dato_open and all(not t[0].lower().startswith("and ") for t in dato_open)
    assert any("triple-negative breast cancer" == t[0].casefold() for t in dato_open)


def test_queried_entity_scoped_generic_negation_and_survival_negation():
    # 1) Unrelated biomarker/covariate "not associated" sentence must NOT flip drug efficacy to negative
    cov_pos = websupplement._analyze_text_evidence(
        "Doxycycline inhibits glioblastoma stem cell proliferation",
        (
            "Doxycycline significantly suppressed glioblastoma tumor growth and metabolic reprogramming. "
            "Metabolic/mTOR alterations were not associated with glioma classification."
        ),
        source="Doxycycline",
        target="glioblastoma",
        source_type="Chemical",
        target_type="Disease",
    )
    assert cov_pos["polarity"] == "positive"
    assert "NOT_ASSOCIATED" not in cov_pos["cautions"]
    assert "NO_EFFECT_OR_ASSOCIATION" not in cov_pos["cautions"]

    # Compound contrast sentence in a single sentence: mTOR not associated, whereas doxycycline suppressed tumor
    contrast_pos = websupplement._analyze_text_evidence(
        "Doxycycline in glioblastoma",
        "Metabolic/mTOR alterations were not associated with glioblastoma classification, whereas doxycycline inhibited glioblastoma proliferation.",
        source="Doxycycline",
        target="glioblastoma",
        source_type="Chemical",
        target_type="Disease",
    )
    assert contrast_pos["polarity"] == "positive"
    assert contrast_pos["cautions"] == []

    # 2) Explicit queried-drug survival / association negations MUST be negative
    for neg_body, expected_label in (
        ("Doxycycline did not improve survival in patients with glioblastoma.", "FAILED_ENDPOINT"),
        ("Doxycycline did not prolong overall survival compared with control.", "FAILED_ENDPOINT"),
        ("Doxycycline exposure was not associated with glioblastoma survival.", "NOT_ASSOCIATED"),
        ("Treatment did not improve progression-free survival in glioblastoma.", "FAILED_ENDPOINT"),
    ):
        res = websupplement._analyze_text_evidence(
            "Clinical evaluation of doxycycline in glioblastoma",
            neg_body,
            source="Doxycycline",
            target="glioblastoma",
            source_type="Chemical",
            target_type="Disease",
        )
        assert res["polarity"] == "negative", f"Expected negative for {neg_body!r}"
        assert expected_label in res["cautions"]










