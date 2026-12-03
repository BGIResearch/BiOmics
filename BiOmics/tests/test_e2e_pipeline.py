import json
from pathlib import Path
import sys
import types

import anndata as ad
import networkx as nx
import numpy as np
import pandas as pd
import pytest
import requests
import scanpy as sc
import scipy.sparse as sp

ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "scripts"
if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))

import embedgraph
import entity_align
import graphadapter
from plotting import cli as plotting_cli
import querygraph
import rankgraph
import reasoning
import websupplement


class _FakeResponse:
    def __init__(self, payload, status_code=200):
        self._payload = payload
        self.status_code = status_code

    def raise_for_status(self):
        if self.status_code >= 400:
            err = requests.HTTPError(f"HTTP {self.status_code}")
            err.response = self
            raise err

    def json(self):
        return self._payload


def _run_cli(monkeypatch, fn, argv):
    monkeypatch.setattr(sys, "argv", list(argv))
    fn()


def test_e2e_chemical_disease_full_pipeline_r1_r2_r4(monkeypatch, tmp_path):
    """End-to-end offline pipeline: qr -> rk -> ga -> pl (static/interact) -> reason."""
    monkeypatch.chdir(tmp_path)

    relation_requests = []
    cypher_requests = []

    def fake_post_api(url, payload):
        if url.endswith("/v1/relation"):
            relation_requests.append(dict(payload))
            sources = set(payload.get("source_entity_set") or [])
            targets = set(payload.get("target_entity_set") or [])
            # R4.1: Chemical and Disease queries must probe capitalized + lowercase variants
            assert "Doxycycline" in sources and "doxycycline" in sources
            if targets:
                assert "glioblastoma" in targets and "Glioblastoma" in targets

            columns = [
                "path.0.id",
                "path.0.name",
                "path.0.type",
                "path.1.relation",
                "path.1.info_source",
                "path.1.info_source_length",
                "path.1.relation_confidence",
                "path.1.condition",
                "path.1.original_relation",
                "path.2.id",
                "path.2.name",
                "path.2.type",
                "path.3.relation",
                "path.3.info_source",
                "path.3.info_source_length",
                "path.3.relation_confidence",
                "path.3.condition",
                "path.3.original_relation",
                "path.4.id",
                "path.4.name",
                "path.4.type",
                "path.5.relation",
                "path.5.info_source",
                "path.5.info_source_length",
                "path.5.relation_confidence",
                "path.5.condition",
                "path.5.original_relation",
                "path.6.id",
                "path.6.name",
                "path.6.type",
            ]
            rows = [
                # Row 1: R4.2 DRUGCENTRAL + CLINICALTRAILS:* curated clinical sources
                [
                    "CHEMBL1200699",
                    "Doxycycline",
                    "Chemical",
                    "pharmaco_effect_on",
                    "['DRUGCENTRAL', 'CLINICALTRAILS:NCT01234567']",
                    2,
                    0.88,
                    "curated",
                    "Doxycycline evaluated in glioblastoma clinical trial NCT01234567.",
                    "DOID:3068",
                    "glioblastoma",
                    "Disease",
                    None,
                    None,
                    None,
                    None,
                    None,
                    None,
                    None,
                    None,
                    None,
                    None,
                    None,
                    None,
                    None,
                    None,
                    None,
                    None,
                    None,
                    None,
                ],
                # Row 2: R4.1 case-variant node ("doxycycline", "Glioblastoma") + path.4/path.6 local KG nodes
                [
                    "CHEMBL1200699",
                    "doxycycline",
                    "Chemical",
                    "pharmaco_effect_on",
                    "['DrugBank']",
                    1,
                    0.91,
                    "curated",
                    "doxycycline targets VEGFA and angiogenesis in Glioblastoma.",
                    "DOID:3068",
                    "Glioblastoma",
                    "Disease",
                    "regulated",
                    "['Reactome']",
                    1,
                    0.82,
                    "curated",
                    "VEGFA regulates angiogenesis",
                    "GENE:7422",
                    "VEGFA",
                    "Gene",
                    "participate_in",
                    "['KEGG']",
                    1,
                    0.80,
                    "curated",
                    "VEGFA participates in angiogenesis",
                    "PATHWAY:hsa04370",
                    "angiogenesis",
                    "Pathway",
                ],
            ]
            return _FakeResponse({"success": True, "data": {"columns": columns, "rows": rows}})

        if url.endswith("/v1/cypher"):
            cypher_requests.append(dict(payload))
            params = payload.get("parameters") or {}
            names = {str(x) for x in (params.get("names") or [])}
            lower_names = {str(x).casefold() for x in (params.get("lower_names") or [])}
            rows = []
            if "STAT3" in names or "stat3" in lower_names:
                rows.append(["GENE:6774", "STAT3", ["Gene"]])
            return _FakeResponse(
                {"success": True, "data": {"columns": ["id", "name", "labels"], "rows": rows}}
            )

        raise AssertionError(f"Unexpected KG API URL: {url}")

    def fake_fetch_web(source, **kwargs):
        return (
            [
                # 1) Positive mechanism record: aligns VEGFA (local path.4), STAT3 (Tier 2 Cypher),
                #    and JAK2/STAT3 signaling pathway (Tier 3 WEB_ENTITY:Pathway:...)
                {
                    "provider": "PubMed",
                    "origin": "web_literature",
                    "external_id": "PMID:51000001",
                    "url": "https://pubmed.ncbi.nlm.nih.gov/51000001/",
                    "title": "Doxycycline inhibits STAT3 and VEGFA in glioblastoma",
                    "abstract": (
                        "Doxycycline inhibits STAT3 and suppresses JAK2/STAT3 signaling pathway "
                        "to inhibit VEGFA expression in glioblastoma."
                    ),
                    "journal": "Neuro-Oncology",
                    "pub_year": "2025",
                    "pub_types": ["Journal Article"],
                    "mesh_terms": [],
                    "chemicals": [],
                    "_queried_target": "glioblastoma",
                    "_scope_terms": [],
                },
                # 2) R4.3 Pharmacological survival: "doxycycline-induced apoptosis" MUST NOT be marked reagent
                #    Also references VEGFA (local path.4 KG node) to verify Tier 1 alignment
                {
                    "provider": "PubMed",
                    "origin": "web_literature",
                    "external_id": "PMID:51000002",
                    "url": "https://pubmed.ncbi.nlm.nih.gov/51000002/",
                    "title": "Doxycycline-induced apoptosis suppresses glioblastoma via VEGFA",
                    "abstract": (
                        "Doxycycline-induced apoptosis inhibits VEGFA and significantly reduced "
                        "glioblastoma tumor growth."
                    ),
                    "journal": "Cancer Letters",
                    "pub_year": "2025",
                    "pub_types": ["Journal Article"],
                    "mesh_terms": [],
                    "chemicals": [],
                    "_queried_target": "glioblastoma",
                    "_scope_terms": [],
                },
                # 3) R2.2 Real negative clinical/preclinical evidence for queried target (kept in fused & ga/pl)
                {
                    "provider": "PubMed",
                    "origin": "web_literature",
                    "external_id": "PMID:30961616",
                    "url": "https://pubmed.ncbi.nlm.nih.gov/30961616/",
                    "title": "Evaluation of doxycycline (DXC) in glioblastoma xenografts",
                    "abstract": (
                        "No survival advantage was observed in DXC-treated mice and our results "
                        "do not support the use of DXC in glioblastoma."
                    ),
                    "journal": "J Neurooncol",
                    "pub_year": "2019",
                    "pub_types": ["Journal Article"],
                    "mesh_terms": [],
                    "chemicals": [],
                    "_queried_target": "glioblastoma",
                    "_scope_terms": [],
                },
                # 4) Negative-only open target from terminated clinical trial (no positive hits for astrocytoma)
                {
                    "provider": "ClinicalTrials",
                    "origin": "web_clinical_trial",
                    "external_id": "NCT09998888",
                    "url": "https://clinicaltrials.gov/study/NCT09998888",
                    "title": "Phase II trial of Doxycycline in recurrent astrocytoma",
                    "abstract": "The study was terminated early due to lack of efficacy in astrocytoma.",
                    "journal": "ClinicalTrials.gov (TERMINATED)",
                    "pub_year": "2024",
                    "pub_types": ["Clinical Trial"],
                    "conditions": ["astrocytoma"],
                    "interventions": ["Doxycycline"],
                    "trial_status": "TERMINATED",
                    "_queried_target": None,
                    "_scope_terms": [],
                },
                # 5) R4.3 Reagent inducible system noise ("doxycycline-regulated shRNA knockdown")
                {
                    "provider": "PubMed",
                    "origin": "web_literature",
                    "external_id": "PMID:40429897",
                    "url": "https://pubmed.ncbi.nlm.nih.gov/40429897/",
                    "title": "Doxycycline-regulated shRNA knockdown of EGFR in glioblastoma",
                    "abstract": (
                        "Using a Tet-On doxycycline-regulated shRNA knockdown vector in glioblastoma "
                        "cells, EGFR silencing was induced."
                    ),
                    "journal": "Cell Reports",
                    "pub_year": "2025",
                    "pub_types": ["Journal Article"],
                    "mesh_terms": [],
                    "chemicals": [],
                    "_queried_target": "glioblastoma",
                    "_scope_terms": [],
                },
                # 6) Retracted noise record
                {
                    "provider": "PubMed",
                    "origin": "web_literature",
                    "external_id": "PMID:51000006",
                    "url": "https://pubmed.ncbi.nlm.nih.gov/51000006/",
                    "title": "[Retracted] High-dose doxycycline cures glioblastoma",
                    "abstract": "This article has been retracted by the editors.",
                    "journal": "Retracted Journal",
                    "pub_year": "2020",
                    "pub_types": ["Retracted Publication"],
                    "mesh_terms": [],
                    "chemicals": [],
                    "_queried_target": "glioblastoma",
                    "_scope_terms": [],
                },
            ],
            [],
        )

    monkeypatch.setattr(querygraph, "_post_api", fake_post_api)
    monkeypatch.setattr(websupplement, "_fetch_entity_web_records", fake_fetch_web)

    fused_csv = tmp_path / "fused.csv"
    sidecar_json = tmp_path / "fused.web.json"
    raw_web_csv = tmp_path / "fused.web_raw.csv"

    _run_cli(
        monkeypatch,
        querygraph._cli_main,
        [
            "brick qr",
            "Doxycycline",
            "-t",
            "glioblastoma",
            "--st",
            "Chemical",
            "--tt",
            "Disease",
            "--kg-policy",
            "auto",
            "--web-mode",
            "always",
            "--web-max-results",
            "10",
            "--web-sidecar",
            str(sidecar_json),
            "--web-raw-csv",
            str(raw_web_csv),
            "-o",
            str(fused_csv),
        ],
    )

    # Verify R4.2 auto routing for Chemical -> Disease
    assert relation_requests, "Expected /v1/relation to be called"
    req_sources = relation_requests[0].get("relation_info_source") or []
    assert "ClinicalTrials" in req_sources
    assert "CLINICALTRAILS" in req_sources
    assert "REPODB" in req_sources
    assert "DrugCentral" in req_sources

    # Verify Tier 2 batch Cypher lookup ran
    assert cypher_requests, "Expected Tier 2 batch /v1/cypher lookup"

    fused_df = pd.read_csv(fused_csv)
    assert not fused_df.empty

    # R4.1 case-equivalent node merging: "doxycycline" and "Glioblastoma" should merge cleanly
    assert set(fused_df.loc[fused_df["path.0.name"].str.casefold() == "doxycycline", "path.0.name"]) == {"Doxycycline"}
    merged_gbm_names = set(fused_df.loc[fused_df["path.2.name"].str.casefold() == "glioblastoma", "path.2.name"])
    assert len(merged_gbm_names) == 1

    # R2.1: [RETRACTED] and [REAGENT_INDUCIBLE_SYSTEM] excluded from fused CSV
    fused_conds = fused_df["path.1.condition"].fillna("").astype(str)
    assert not fused_conds.str.contains("RETRACTED", case=False).any()
    assert not fused_conds.str.contains("REAGENT_INDUCIBLE_SYSTEM", case=False).any()

    # R4.3: Pharmacological "Doxycycline-induced apoptosis" survived into fused CSV
    fused_orig = fused_df["path.1.original_relation"].fillna("").astype(str)
    assert fused_orig.str.contains("Doxycycline-induced apoptosis", case=False).any()

    # R2.2: Negative evidence retained in fused CSV
    neg_fused = fused_df[fused_df["evidence.polarity"].fillna("").astype(str) == "negative"]
    assert len(neg_fused) >= 2  # PMID:30961616 (glioblastoma) + NCT09998888 (astrocytoma)

    # R1: 3-tier alignment & web_bridge 1-hop pairs
    bridge_df = fused_df[fused_df["query.stage"].fillna("").astype(str) == "web_bridge"]
    assert not bridge_df.empty
    bridge_node_ids = set(bridge_df["path.0.id"].dropna()) | set(bridge_df["path.2.id"].dropna())
    assert "GENE:6774" in bridge_node_ids  # Tier 2 Cypher lookup hit (STAT3)
    assert "GENE:7422" in bridge_node_ids  # Tier 1 local path.4 hit (VEGFA)
    assert entity_align.make_web_entity_id("Pathway", "apoptosis") in bridge_node_ids  # Tier 3

    # Audit retention: --web-sidecar JSON and --web-raw-csv retain ALL unfiltered rows including noise
    sidecar = json.loads(sidecar_json.read_text(encoding="utf-8"))
    assert sidecar["filtered_noise_count"] == 2
    assert sidecar["kg_lookup_hits"] >= 1
    assert sidecar["bridge_rows_added"] >= 2
    assert len(sidecar["filtered_noise_cards"]) == 2
    raw_df = pd.read_csv(raw_web_csv)
    raw_conds = raw_df["path.1.condition"].fillna("").astype(str)
    assert raw_conds.str.contains("RETRACTED", case=False).any()
    assert raw_conds.str.contains("REAGENT_INDUCIBLE_SYSTEM", case=False).any()

    # Step 2: brick rk --rank
    rank_csv = tmp_path / "rank.csv"
    _run_cli(monkeypatch, rankgraph._cli_main, ["brick rk", "-i", str(fused_csv), "--rank", "-o", str(rank_csv)])
    rank_df = pd.read_csv(rank_csv)
    assert "negative_evidence_count" in rank_df.columns
    gbm_row = rank_df[rank_df["path.2.name"].str.casefold() == "glioblastoma"].iloc[0]
    assert int(gbm_row["negative_evidence_count"]) >= 1
    assert int(gbm_row["path.2.match_count"]) >= 1
    astro_row = rank_df[rank_df["path.2.name"].str.casefold() == "astrocytoma"].iloc[0]
    assert int(astro_row["negative_evidence_count"]) == 1
    assert int(astro_row["path.2.match_count"]) == 0
    assert float(astro_row["path.2.info_source_count"]) == 0.0
    # Negative-only target sorted strictly below positive targets
    assert rank_df.index[rank_df["path.2.name"].str.casefold() == "astrocytoma"][0] > rank_df.index[rank_df["path.2.name"].str.casefold() == "glioblastoma"][0]

    # Step 3: brick ga data2nxg & brick pl static + interact
    graph_ml = tmp_path / "graph.graphml"
    _run_cli(
        monkeypatch,
        graphadapter._cli_main,
        ["brick ga", "data2nxg", "-i", str(fused_csv), "-t", "df", "--directed", "-o", str(graph_ml)],
    )
    G = nx.read_graphml(graph_ml)
    assert G.number_of_edges() > 0
    neg_edges = [
        d for _, _, d in G.edges(data=True)
        if str(d.get("polarity", "")).lower() == "negative"
    ]
    assert len(neg_edges) >= 2
    for d in neg_edges:
        assert d["color"] == "red"
        assert d["style"] == "dashed"
        assert str(d["dashes"]).lower() == "true"
        assert str(d["conflict"]).lower() == "true"

    plot_png = tmp_path / "plot.png"
    plot_html = tmp_path / "plot.html"
    _run_cli(
        monkeypatch,
        plotting_cli.main,
        ["brick pl", "static", "-i", str(graph_ml), "--layout", "spring", "-o", str(plot_png)],
    )
    _run_cli(
        monkeypatch,
        plotting_cli.main,
        ["brick pl", "interact", "-i", str(graph_ml), "-o", str(plot_html)],
    )
    assert plot_png.exists() and plot_png.stat().st_size > 1000
    html_text = plot_html.read_text(encoding="utf-8")
    assert '"color": "red"' in html_text
    assert '"dashes": true' in html_text

    # Step 4: brick reason normalize -> score -> conflicts -> explain -> packet
    units_csv = tmp_path / "units.csv"
    scored_csv = tmp_path / "scored.csv"
    conflicts_csv = tmp_path / "conflicts.csv"
    explain_md = tmp_path / "explain.md"
    packet_json = tmp_path / "packet.json"

    _run_cli(monkeypatch, reasoning._cli_main, ["brick reason", "normalize", "-i", str(fused_csv), "-o", str(units_csv)])
    units_df = pd.read_csv(units_csv)
    assert {"evidence_origin", "evidence_polarity", "inferred_relation", "source_quality"}.issubset(units_df.columns)
    curated_units = units_df[units_df["info_source"].astype(str).str.contains("DRUGCENTRAL|CLINICALTRAILS", case=False)]
    assert not curated_units.empty
    assert (curated_units["source_quality"] == "curated_or_manual_source").all()

    _run_cli(
        monkeypatch,
        reasoning._cli_main,
        ["brick reason", "score", "-i", str(units_csv), "--aggregate", "target", "-o", str(scored_csv)],
    )
    scored_df = pd.read_csv(scored_csv)
    assert (scored_df["noise_count"].fillna(0).astype(int) == 0).all()

    _run_cli(
        monkeypatch,
        reasoning._cli_main,
        ["brick reason", "conflicts", "-i", str(units_csv), "--by", "source-target", "-o", str(conflicts_csv)],
    )
    conflicts_df = pd.read_csv(conflicts_csv)
    gbm_conf = conflicts_df[conflicts_df["target"].astype(str).str.casefold() == "glioblastoma"].iloc[0]
    assert int(gbm_conf["positive_count"]) > 0
    assert int(gbm_conf["negative_count"]) > 0
    assert int(gbm_conf["noise_count"]) == 0

    _run_cli(
        monkeypatch,
        reasoning._cli_main,
        ["brick reason", "explain", "-e", str(units_csv), "--hypotheses", str(rank_csv), "-o", str(explain_md)],
    )
    assert explain_md.exists() and len(explain_md.read_text(encoding="utf-8")) > 100

    _run_cli(
        monkeypatch,
        reasoning._cli_main,
        [
            "brick reason",
            "packet",
            "-i",
            str(units_csv),
            "--expected-answer-type",
            "Disease",
            "--weak-evidence-policy",
            "allow_weak_candidates",
            "--format",
            "json",
            "-o",
            str(packet_json),
        ],
    )
    packet = json.loads(packet_json.read_text(encoding="utf-8"))
    assert len(packet["strong_curated"]) >= 1  # DRUGCENTRAL / CLINICALTRAILS:* / DrugBank
    assert len(packet["snippet_supported_weak"]) >= 1  # Positive Web rows in E2
    weak_trace_names = {item["candidate_name"].casefold() for item in packet["weak_trace"]}
    assert "astrocytoma" in weak_trace_names or "glioblastoma" in weak_trace_names
    for item in packet["weak_trace"]:
        if item.get("evidence_polarity") == "negative":
            assert item["candidate_eligible"] is False
    # Zero noise leakage into E2 or E3
    for tier_key in ("strong_curated", "snippet_supported_weak"):
        for item in packet[tier_key]:
            cond = str(item.get("condition", "")).upper()
            assert "RETRACTED" not in cond
            assert "REAGENT_INDUCIBLE_SYSTEM" not in cond


def test_e2e_tp53_omics_embedding_and_enrichment(monkeypatch, tmp_path):
    """End-to-end TP53 pipeline: qr -> rk (--rank & --enrich) -> pl radial -> emb (-m umap)."""
    monkeypatch.chdir(tmp_path)

    genes = ["TP53", "MDM2", "CDKN1A", "KRAS"]
    rng = np.random.RandomState(7)
    X = sp.csr_matrix(rng.uniform(0.5, 4.0, size=(6, len(genes))).astype(np.float32))
    adata = ad.AnnData(
        X=X,
        obs=pd.DataFrame({"cell_type": ["Tumor"] * 3 + ["Normal"] * 3}, index=[f"Cell_{i}" for i in range(6)]),
        var=pd.DataFrame(index=genes),
    )
    omics_h5ad = tmp_path / "tp53_omics.h5ad"
    adata.write(omics_h5ad)

    def fake_post_api(url, payload):
        if url.endswith("/v1/relation"):
            cols = [
                "path.0.id",
                "path.0.name",
                "path.0.type",
                "path.1.relation",
                "path.1.info_source",
                "path.1.info_source_length",
                "path.1.relation_confidence",
                "path.1.condition",
                "path.1.original_relation",
                "path.2.id",
                "path.2.name",
                "path.2.type",
            ]
            rows = [
                ["GENE:7157", "TP53", "Gene", "causally_related_to", "['ClinVar']", 1, 0.95, "curated", "TP53 causes Li-Fraumeni syndrome", "DOID:3012", "Li-Fraumeni syndrome", "Disease"],
                ["GENE:7157", "TP53", "Gene", "causally_related_to", "['OMIM']", 1, 0.92, "curated", "TP53 associated with breast cancer", "DOID:1612", "breast cancer", "Disease"],
                ["GENE:7157", "TP53", "Gene", "causally_related_to", "['ClinVar']", 1, 0.90, "curated", "TP53 causes ovarian cancer", "DOID:2394", "ovarian cancer", "Disease"],
                ["GENE:7157", "TP53", "Gene", "causally_related_to", "['ClinVar']", 1, 0.89, "curated", "TP53 causes colorectal cancer", "DOID:9256", "colorectal cancer", "Disease"],
            ]
            return _FakeResponse({"success": True, "data": {"columns": cols, "rows": rows}})

        if url.endswith("/v1/cypher"):
            cypher = str(payload.get("cypher") or "")
            if "count(m)" in cypher:
                target_set = (payload.get("parameters") or {}).get("target_set") or []
                return _FakeResponse(
                    {
                        "success": True,
                        "data": {
                            "columns": ["n.id", "count(m)"],
                            "rows": [[tid, 5] for tid in target_set],
                        },
                    }
                )
            return _FakeResponse({"success": True, "data": {"columns": ["id", "name", "labels"], "rows": []}})

        raise AssertionError(f"Unexpected KG API URL: {url}")

    def fake_fetch_web(source, **kwargs):
        return (
            [
                {
                    "provider": "PubMed",
                    "origin": "web_literature",
                    "external_id": "PMID:52000001",
                    "url": "https://pubmed.ncbi.nlm.nih.gov/52000001/",
                    "title": "TP53 mutation sensitizes pancreatic ductal adenocarcinoma via MDM2 axis",
                    "abstract": "TP53 loss promotes pancreatic ductal adenocarcinoma progression.",
                    "journal": "Gastroenterology",
                    "pub_year": "2025",
                    "pub_types": ["Journal Article"],
                    "mesh_terms": [("pancreatic ductal adenocarcinoma", "")],
                    "chemicals": [],
                    "_queried_target": None,
                    "_scope_terms": [],
                },
                {
                    "provider": "PubMed",
                    "origin": "web_literature",
                    "external_id": "PMID:52000002",
                    "url": "https://pubmed.ncbi.nlm.nih.gov/52000002/",
                    "title": "TP53 is not associated with benign nevus risk",
                    "abstract": "TP53 germline status is not associated with benign nevus.",
                    "journal": "Dermatology",
                    "pub_year": "2024",
                    "pub_types": ["Journal Article"],
                    "mesh_terms": [("benign nevus", "")],
                    "chemicals": [],
                    "_queried_target": "benign nevus",
                    "_scope_terms": [],
                },
                {
                    "provider": "PubMed",
                    "origin": "web_literature",
                    "external_id": "PMID:52000003",
                    "url": "https://pubmed.ncbi.nlm.nih.gov/52000003/",
                    "title": "[Retracted] TP53 causes Retracted Melanoma",
                    "abstract": "Retracted publication linking TP53 to Retracted Melanoma.",
                    "journal": "Retracted",
                    "pub_year": "2021",
                    "pub_types": ["Retracted Publication"],
                    "mesh_terms": [("Retracted Melanoma", "")],
                    "chemicals": [],
                    "_queried_target": "Retracted Melanoma",
                    "_scope_terms": [],
                },
            ],
            [],
        )

    monkeypatch.setattr(querygraph, "_post_api", fake_post_api)
    monkeypatch.setattr(websupplement, "_fetch_entity_web_records", fake_fetch_web)

    fused_csv = tmp_path / "tp53_qr.csv"
    _run_cli(
        monkeypatch,
        querygraph._cli_main,
        [
            "brick qr",
            "TP53",
            "--st",
            "Gene",
            "--tt",
            "Disease",
            "--web-mode",
            "always",
            "-n",
            "10",
            "-o",
            str(fused_csv),
        ],
    )

    fused_df = pd.read_csv(fused_csv)
    assert "Li-Fraumeni syndrome" in set(fused_df["path.2.name"])
    assert "pancreatic ductal adenocarcinoma" in set(fused_df["path.2.name"])
    assert "benign nevus" in set(fused_df["path.2.name"])
    assert "Retracted Melanoma" not in set(fused_df["path.2.name"])

    # Rank & Enrich
    rank_csv = tmp_path / "tp53_rk.csv"
    enrich_csv = tmp_path / "tp53_enrich.csv"
    radial_png = tmp_path / "tp53_radial.png"

    _run_cli(monkeypatch, rankgraph._cli_main, ["brick rk", "-i", str(fused_csv), "--rank", "-o", str(rank_csv)])
    _run_cli(monkeypatch, rankgraph._cli_main, ["brick rk", "-i", str(fused_csv), "--enrich", "-o", str(enrich_csv)])

    enrich_df = pd.read_csv(enrich_csv)
    assert "path.2.enrich_pvalue" in enrich_df.columns
    enriched_names = set(enrich_df["path.2.name"])
    assert "Li-Fraumeni syndrome" in enriched_names
    assert "pancreatic ductal adenocarcinoma" not in enriched_names
    assert "benign nevus" not in enriched_names
    assert "Retracted Melanoma" not in enriched_names

    _run_cli(monkeypatch, plotting_cli.main, ["brick pl", "radial", "-i", str(enrich_csv), "--top-k", "4", "-o", str(radial_png)])
    assert radial_png.exists() and radial_png.stat().st_size > 1000

    # Embedding on BOTH fused.csv and rank.csv via `brick emb -m umap`
    emb_qr_h5ad = tmp_path / "tp53_emb_qr.h5ad"
    emb_rk_h5ad = tmp_path / "tp53_emb_rk.h5ad"
    _run_cli(
        monkeypatch,
        embedgraph._cli_main,
        ["brick emb", "-a", str(omics_h5ad), "-i", str(fused_csv), "-m", "umap", "-o", str(emb_qr_h5ad)],
    )
    _run_cli(
        monkeypatch,
        embedgraph._cli_main,
        ["brick emb", "-a", str(omics_h5ad), "-i", str(rank_csv), "-m", "umap", "-o", str(emb_rk_h5ad)],
    )

    for h5_path in (emb_qr_h5ad, emb_rk_h5ad):
        out_ad = sc.read_h5ad(h5_path)
        assert "KG_Omics_distance" in out_ad.uns
        dist_df = out_ad.uns["KG_Omics_distance"]
        assert "Li-Fraumeni syndrome" in dist_df.columns
        assert "pancreatic ductal adenocarcinoma" in dist_df.columns
        assert "benign nevus" not in dist_df.columns
        assert "Retracted Melanoma" not in dist_df.columns
        assert "benign nevus" not in set(out_ad.obs_names)
        assert "Retracted Melanoma" not in set(out_ad.obs_names)

    # Also verify [REAGENT_INDUCIBLE_SYSTEM] rows are excluded from KG_Omics_distance
    reagent_df = pd.concat(
        [
            fused_df,
            pd.DataFrame(
                [
                    {
                        "path.0.id": "GENE:7157",
                        "path.0.name": "TP53",
                        "path.0.type": "Gene",
                        "path.1.relation": "co_mentioned",
                        "path.1.info_source": "['WebSearch:PubMed']",
                        "path.1.condition": "[REAGENT_INDUCIBLE_SYSTEM]",
                        "path.2.id": "WEB_ENTITY:Disease:reagent_sarcoma",
                        "path.2.name": "Reagent Sarcoma",
                        "path.2.type": "Disease",
                        "query.stage": "web_supplement",
                        "evidence.origin": "web_literature",
                        "evidence.polarity": "positive",
                    }
                ]
            ),
        ],
        ignore_index=True,
    )
    reagent_csv = tmp_path / "tp53_reagent.csv"
    reagent_h5ad = tmp_path / "tp53_reagent_emb.h5ad"
    reagent_df.to_csv(reagent_csv, index=False)
    _run_cli(
        monkeypatch,
        embedgraph._cli_main,
        ["brick emb", "-a", str(omics_h5ad), "-i", str(reagent_csv), "-m", "umap", "-o", str(reagent_h5ad)],
    )
    reagent_ad = sc.read_h5ad(reagent_h5ad)
    assert "Reagent Sarcoma" not in reagent_ad.uns["KG_Omics_distance"].columns
    assert "Reagent Sarcoma" not in set(reagent_ad.obs_names)


def test_e2e_r4_case_preservation_and_europepmc_circuit_breaker(monkeypatch, tmp_path):
    """Verify -i distinct-case preservation, Gene non-expansion, and EuropePMC timeout/breaker."""
    input_txt = tmp_path / "entities.txt"
    input_txt.write_text("doxycycline\nDoxycycline\n", encoding="utf-8")

    loaded = querygraph._load_entities_from_file(str(input_txt))
    assert loaded == ["doxycycline", "Doxycycline"]

    # Gene must NOT be case-expanded; Chemical must expand
    assert querygraph._expand_kg_query_entities(["TP53"], "Gene") == ["TP53"]
    assert querygraph._expand_kg_query_entities(["doxycycline"], "Chemical") == ["doxycycline", "Doxycycline"]

    # EuropePMC timeout cap (<= 4.5s) & circuit breaker tripping + clean reset
    websupplement.reset_europepmc_circuit_breaker()
    recorded_timeouts = []

    def fake_http_request(url, *, params=None, timeout=12.0, proxy_mode="auto", max_total_timeout=None):
        recorded_timeouts.append((timeout, max_total_timeout))
        if "ebi.ac.uk/europepmc" in url:
            raise requests.Timeout("simulated EuropePMC timeout")
        raise RuntimeError(f"unexpected URL in offline test: {url}")

    fake_http_request._supports_total_timeout = True

    try:
        monkeypatch.setattr(websupplement, "_http_request", fake_http_request)

        # Even if caller passes timeout=12.0, search_europepmc must cap timeout <= 4.5s
        for _ in range(websupplement.EUROPEPMC_CB_THRESHOLD):
            with pytest.raises(requests.Timeout):
                websupplement.search_europepmc("Doxycycline", timeout=12.0)

        assert recorded_timeouts
        for t, mt in recorded_timeouts:
            assert t <= websupplement.EUROPEPMC_MAX_TIMEOUT <= 4.5
            assert mt is not None and mt <= 4.5

        cb_state = websupplement.get_europepmc_circuit_breaker_state()
        assert cb_state["is_open"] is True
        assert cb_state["trip_count"] >= 1

        # While breaker is open, subsequent calls short-circuit immediately without hitting _http_request
        calls_before = len(recorded_timeouts)
        assert websupplement.search_europepmc("Doxycycline", timeout=12.0) == []
        assert len(recorded_timeouts) == calls_before

        # End-to-end qr resilience when europepmc breaker trips
        def fake_post_api(url, payload):
            return _FakeResponse({"success": True, "data": {"columns": [], "rows": []}})

        monkeypatch.setattr(querygraph, "_post_api", fake_post_api)
        df, diag = querygraph.query_relation_with_fallback(
            source_entity_set="Doxycycline",
            target_entity_set="glioblastoma",
            source_entity_type="Chemical",
            target_entity_type="Disease",
            return_diagnostics=True,
            web_mode="always",
            web_providers="europepmc",
            web_timeout=12.0,
        )
        assert df.empty
        assert diag["web_supplement"]["web_triggered"] is True
        assert len(recorded_timeouts) == calls_before  # still short-circuited cleanly
    finally:
        websupplement.reset_europepmc_circuit_breaker()
        assert websupplement.get_europepmc_circuit_breaker_state()["is_open"] is False
