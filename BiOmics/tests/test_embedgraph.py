import importlib.util
from pathlib import Path
import sys
import types

import numpy as np
import pandas as pd
import pytest


SCRIPTS_DIR = Path(__file__).resolve().parents[1] / "scripts"
if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))


def _load_embedgraph_without_scanpy_runtime():
    module_name = "brick_embedgraph_test_module"
    sys.modules.pop(module_name, None)
    previous_scanpy = sys.modules.get("scanpy")
    if previous_scanpy is None:
        sys.modules["scanpy"] = types.ModuleType("scanpy")
    try:
        spec = importlib.util.spec_from_file_location(
            module_name,
            SCRIPTS_DIR / "embedgraph.py",
        )
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        return module
    finally:
        if previous_scanpy is None:
            sys.modules.pop("scanpy", None)
        else:
            sys.modules["scanpy"] = previous_scanpy


def test_pairwise_distance_supports_euclidean_and_cosine():
    embedgraph = _load_embedgraph_without_scanpy_runtime()
    left = np.asarray([[1.0, 0.0], [0.0, 1.0]])
    right = np.asarray([[1.0, 0.0]])

    np.testing.assert_allclose(
        embedgraph._pairwise_distance(left, right, metric="euclidean"),
        [[0.0], [np.sqrt(2.0)]],
    )
    np.testing.assert_allclose(
        embedgraph._pairwise_distance(left, right, metric="cosine"),
        [[0.0], [1.0]],
    )


def test_embed_dispatch_keeps_legacy_method_isolated_from_grace_options(monkeypatch):
    embedgraph = _load_embedgraph_without_scanpy_runtime()
    captured = {}

    def fake_umap(adata_path, query_path, **kwargs):
        captured.update(kwargs)
        return adata_path, query_path

    monkeypatch.setattr(embedgraph, "UMAP_graph", fake_umap)
    result = embedgraph.embed_graph(
        "input.h5ad",
        "query.csv",
        method="umap",
        cell_neighbor=True,
        distance_metric="euclidean",
        epochs=999,
    )

    assert result == ("input.h5ad", "query.csv")
    assert captured == {"cell_neighbor": True, "distance_metric": "euclidean"}


def test_query_df2nxg_filters_noise_and_negative_and_handles_web_entities_and_multihop():
    embedgraph = _load_embedgraph_without_scanpy_runtime()
    df = pd.DataFrame(
        [
            {
                "path.0.id": "G1",
                "path.0.name": "TP53",
                "path.0.type": "Gene",
                "path.1.relation": "participate_in",
                "path.1.condition": "2024",
                "path.2.id": "WEB_ENTITY:Pathway:stat3_signaling",
                "path.2.name": "STAT3 signaling",
                "path.2.type": "Pathway",
                "path.3.relation": "associated_with",
                "path.3.condition": "2024",
                "path.4.id": "DOID:4905",
                "path.4.name": "pancreatic cancer",
                "path.4.type": "Disease",
                "evidence.polarity": "positive",
                "query.stage": "web_bridge",
            },
            {
                "path.0.id": "G2",
                "path.0.name": "KRAS",
                "path.0.type": "Gene",
                "path.1.relation": "co_mentioned",
                "path.1.condition": "[RETRACTED]",
                "path.2.id": "D_RET",
                "path.2.name": "Retracted Disease",
                "path.2.type": "Disease",
                "path.3.relation": "",
                "path.3.condition": "",
                "path.4.id": "",
                "path.4.name": "",
                "path.4.type": "",
                "evidence.polarity": "positive",
                "query.stage": "web_supplement",
            },
            {
                "path.0.id": "G3",
                "path.0.name": "MYC",
                "path.0.type": "Gene",
                "path.1.relation": "co_mentioned",
                "path.1.condition": "[REAGENT_INDUCIBLE_SYSTEM]",
                "path.2.id": "D_REAG",
                "path.2.name": "Reagent Disease",
                "path.2.type": "Disease",
                "path.3.relation": "",
                "path.3.condition": "",
                "path.4.id": "",
                "path.4.name": "",
                "path.4.type": "",
                "evidence.polarity": "positive",
                "query.stage": "web_supplement",
            },
            {
                "path.0.id": "G4",
                "path.0.name": "EGFR",
                "path.0.type": "Gene",
                "path.1.relation": "co_mentioned",
                "path.1.condition": "[ANTAGONISTIC]",
                "path.2.id": "D_NEG",
                "path.2.name": "Negative Disease",
                "path.2.type": "Disease",
                "path.3.relation": "",
                "path.3.condition": "",
                "path.4.id": "",
                "path.4.name": "",
                "path.4.type": "",
                "evidence.polarity": "negative",
                "query.stage": "web_supplement",
            },
            {
                "path.0.id": "G5",
                "path.0.name": "BRCA1",
                "path.0.type": "Gene",
                "path.1.relation": "associated_with",
                "path.1.condition": "2024",
                "path.2.id": "X1",
                "path.2.name": "Unknown Typed Entity",
                "path.2.type": np.nan,
                "path.3.relation": "",
                "path.3.condition": "",
                "path.4.id": "",
                "path.4.name": "",
                "path.4.type": "",
                "evidence.polarity": "positive",
                "query.stage": "kg",
            },
        ]
    )

    nxg = embedgraph.query_df2nxg(df, directed=True)
    assert nxg.has_edge("TP53", "STAT3 signaling")
    assert nxg.has_edge("STAT3 signaling", "pancreatic cancer")
    assert nxg.has_edge("BRCA1", "Unknown Typed Entity")
    assert nxg.nodes["Unknown Typed Entity"]["type"] == "KG_Other"
    for bad in ("Retracted Disease", "Reagent Disease", "Negative Disease", "KRAS", "MYC", "EGFR"):
        assert bad not in nxg

    # Empty / all-noise / all-negative must return empty graph without IndexError
    assert embedgraph.df2nxg(pd.DataFrame()).number_of_nodes() == 0
    assert embedgraph.df2nxg(df.iloc[[1, 2, 3]].copy()).number_of_nodes() == 0


def test_count_df2nxg_filters_noise_negative_and_empty_gene_lists():
    embedgraph = _load_embedgraph_without_scanpy_runtime()
    rank_df = pd.DataFrame(
        [
            {
                "path.0.name": "['TP53', 'STAT3']",
                "path.0.type": "Gene",
                "path.1.condition": "['2024', '[RETRACTED]']",
                "path.2.name": "pancreatic cancer",
                "path.2.type": "Disease",
                "negative_evidence_count": 0,
            },
            {
                "path.0.name": "['BRCA1', 'CDK4']",
                "path.0.type": "Gene",
                "path.1.condition": "['2024', '2025']",
                "path.2.name": "pancreatic cancer",
                "path.2.type": "Disease",
                "negative_evidence_count": 0,
            },
            {
                "path.0.name": "[]",
                "path.0.type": "Gene",
                "path.1.condition": "[]",
                "path.2.name": "Negative Only Disease",
                "path.2.type": "Disease",
                "negative_evidence_count": 2,
            },
            {
                "path.0.name": "['KRAS']",
                "path.0.type": "Gene",
                "path.1.condition": "['[REAGENT_INDUCIBLE_SYSTEM]']",
                "path.2.name": "Reagent Disease",
                "path.2.type": "Disease",
                "negative_evidence_count": 0,
            },
            {
                "path.0.name": "['EGFR']",
                "path.0.type": "Gene",
                "path.1.condition": "['[polarity=negative]']",
                "path.2.name": "All Negative List Disease",
                "path.2.type": "Disease",
                "negative_evidence_count": 1,
            },
        ]
    )

    nxg = embedgraph.df2nxg(rank_df)
    assert set(nxg.nodes) == {"TP53", "BRCA1", "CDK4", "pancreatic cancer"}
    assert nxg.has_edge("TP53", "pancreatic cancer")
    assert nxg.has_edge("BRCA1", "pancreatic cancer")
    assert nxg.has_edge("CDK4", "pancreatic cancer")
    assert "STAT3" not in nxg
    assert "Negative Only Disease" not in nxg
    assert "Reagent Disease" not in nxg
    assert "All Negative List Disease" not in nxg


def test_prepare_integrated_graph_filters_before_gene_subset_and_raises_on_empty(tmp_path):
    import anndata as ad
    import embedgraph

    adata = ad.AnnData(
        X=np.array([[1.0, 2.0], [3.0, 4.0]], dtype=np.float32),
        obs=pd.DataFrame(index=["Cell1", "Cell2"]),
        var=pd.DataFrame(index=["TP53", "KRAS"]),
    )
    adata_path = tmp_path / "omics.h5ad"
    adata.write(adata_path)

    mixed_csv = tmp_path / "mixed.csv"
    pd.DataFrame(
        [
            {
                "path.0.name": "TP53",
                "path.0.type": "Gene",
                "path.1.condition": "2024",
                "path.2.name": "pancreatic cancer",
                "path.2.type": "Disease",
                "evidence.polarity": "positive",
            },
            {
                "path.0.name": "KRAS",
                "path.0.type": "Gene",
                "path.1.condition": "[polarity=negative]",
                "path.2.name": "pancreatic cancer",
                "path.2.type": "Disease",
                "evidence.polarity": "negative",
            },
            {
                "path.0.name": "KRAS",
                "path.0.type": "Gene",
                "path.1.condition": "[RETRACTED]",
                "path.2.name": "glioblastoma",
                "path.2.type": "Disease",
                "evidence.polarity": "positive",
            },
        ]
    ).to_csv(mixed_csv, index=False)

    adata_sub, nxg = embedgraph._prepare_integrated_graph(str(adata_path), str(mixed_csv))
    assert list(adata_sub.var_names) == ["TP53"]
    assert "KRAS" not in nxg
    assert "glioblastoma" not in nxg
    assert nxg.has_edge("TP53", "pancreatic cancer")

    all_invalid_csv = tmp_path / "all_invalid.csv"
    pd.DataFrame(
        [
            {
                "path.0.name": "TP53",
                "path.0.type": "Gene",
                "path.1.condition": "[RETRACTED]",
                "path.2.name": "pancreatic cancer",
                "path.2.type": "Disease",
                "evidence.polarity": "positive",
            },
            {
                "path.0.name": "KRAS",
                "path.0.type": "Gene",
                "path.1.condition": "[polarity=negative]",
                "path.2.name": "glioblastoma",
                "path.2.type": "Disease",
                "evidence.polarity": "negative",
            },
        ]
    ).to_csv(all_invalid_csv, index=False)

    with pytest.raises(ValueError, match="No valid positive evidence rows"):
        embedgraph._prepare_integrated_graph(str(adata_path), str(all_invalid_csv))

    with pytest.raises(ValueError, match="No valid positive evidence rows"):
        embedgraph.UMAP_graph(str(adata_path), str(all_invalid_csv))

    with pytest.raises(ValueError, match="No valid positive evidence rows"):
        embedgraph.GRACE_graph(str(adata_path), str(all_invalid_csv), epochs=2, verbose=False)


def test_prepare_integrated_graph_and_umap_accepts_rank_csv_and_negative_stubs(tmp_path):
    import anndata as ad
    import embedgraph
    import rankgraph

    adata = ad.AnnData(
        X=np.array(
            [
                [1.0, 2.0, 0.5],
                [3.0, 4.0, 1.5],
                [2.0, 1.0, 2.5],
                [4.0, 3.0, 3.5],
            ],
            dtype=np.float32,
        ),
        obs=pd.DataFrame(index=["Cell1", "Cell2", "Cell3", "Cell4"]),
        var=pd.DataFrame(index=["TP53", "KRAS", "EGFR"]),
    )
    adata_path = tmp_path / "omics.h5ad"
    adata.write(adata_path)

    qr_df = pd.DataFrame(
        [
            {
                "path.0.id": "G1",
                "path.0.name": "TP53",
                "path.0.type": "Gene",
                "path.1.relation": "associated_with",
                "path.1.info_source": "['ClinVar']",
                "path.1.info_source_length": 1,
                "path.1.relation_confidence": 0.9,
                "path.1.condition": "2024",
                "path.2.id": "DOID:4905",
                "path.2.name": "pancreatic cancer",
                "path.2.type": "Disease",
                "evidence.polarity": "positive",
            },
            {
                "path.0.id": "G2",
                "path.0.name": "KRAS",
                "path.0.type": "Gene",
                "path.1.relation": "associated_with",
                "path.1.info_source": "['OMIM']",
                "path.1.info_source_length": 1,
                "path.1.relation_confidence": 0.85,
                "path.1.condition": "2024",
                "path.2.id": "DOID:4905",
                "path.2.name": "pancreatic cancer",
                "path.2.type": "Disease",
                "evidence.polarity": "positive",
            },
            {
                "path.0.id": "G3",
                "path.0.name": "EGFR",
                "path.0.type": "Gene",
                "path.1.relation": "co_mentioned",
                "path.1.info_source": "['WebSearch:PubMed']",
                "path.1.info_source_length": 1,
                "path.1.relation_confidence": 0.8,
                "path.1.condition": "[polarity=negative]",
                "path.2.id": "DOID:999",
                "path.2.name": "Negative Disease",
                "path.2.type": "Disease",
                "evidence.polarity": "negative",
            },
            {
                "path.0.id": "G1",
                "path.0.name": "TP53",
                "path.0.type": "Gene",
                "path.1.relation": "co_mentioned",
                "path.1.info_source": "['WebSearch:PubMed']",
                "path.1.info_source_length": 1,
                "path.1.relation_confidence": 0.8,
                "path.1.condition": "[RETRACTED]",
                "path.2.id": "DOID:888",
                "path.2.name": "Retracted Disease",
                "path.2.type": "Disease",
                "evidence.polarity": "positive",
            },
        ]
    )
    ranked_df = rankgraph.rank(qr_df)
    assert "path.0.type" in ranked_df.columns
    rank_csv = tmp_path / "rank.csv"
    ranked_df.to_csv(rank_csv, index=False)

    adata_sub, nxg = embedgraph._prepare_integrated_graph(str(adata_path), str(rank_csv))
    assert set(adata_sub.var_names) == {"TP53", "KRAS"}
    assert nxg.has_edge("TP53", "pancreatic cancer")
    assert nxg.has_edge("KRAS", "pancreatic cancer")
    assert "Negative Disease" not in nxg
    assert "Retracted Disease" not in nxg

    adata_graph = embedgraph.UMAP_graph(str(adata_path), str(rank_csv))
    assert "pancreatic cancer" in adata_graph.uns["KG_Omics_distance"].columns
    assert "Negative Disease" not in adata_graph.uns["KG_Omics_distance"].columns

    # Legacy rank.csv missing path.0.type must still work via inferred Gene type
    legacy_rank_csv = tmp_path / "legacy_rank.csv"
    ranked_df.drop(columns=["path.0.type"]).to_csv(legacy_rank_csv, index=False)
    _, legacy_nxg = embedgraph._prepare_integrated_graph(str(adata_path), str(legacy_rank_csv))
    assert legacy_nxg.has_edge("TP53", "pancreatic cancer")

    # Raw query.csv missing path.0.type must still fail loudly
    raw_missing_type_csv = tmp_path / "raw_missing_type.csv"
    qr_df.iloc[[0]].drop(columns=["path.0.type"]).to_csv(raw_missing_type_csv, index=False)
    with pytest.raises(ValueError, match="missing required columns: path.0.type"):
        embedgraph._prepare_integrated_graph(str(adata_path), str(raw_missing_type_csv))

    # All-negative rank.csv (only negative stub rows) must raise clear ValueError
    all_neg_rank_csv = tmp_path / "all_neg_rank.csv"
    rankgraph.rank(qr_df.iloc[[2]].copy()).to_csv(all_neg_rank_csv, index=False)
    with pytest.raises(ValueError, match="No valid positive evidence rows"):
        embedgraph._prepare_integrated_graph(str(adata_path), str(all_neg_rank_csv))


def test_count_df2nxg_and_helpers_support_np_ndarray_without_value_error():
    embedgraph = _load_embedgraph_without_scanpy_runtime()
    df = pd.DataFrame(
        [
            {
                "path.0.name": np.array(["TP53", "MDM2 axis"]),
                "path.0.type": np.array(["Gene", "Pathway"]),
                "path.2.name": "LFS",
                "path.2.type": "Disease",
            },
            {
                "path.0.name": np.array(["BRCA1", None, "PDAC"], dtype=object),
                "path.0.type": np.array(["Gene", None, "Disease"], dtype=object),
                "path.2.name": "LFS",
                "path.2.type": "Disease",
            },
        ]
    )

    assert embedgraph._is_list_like_cell(np.array(["TP53", "MDM2 axis"])) is True
    assert embedgraph._is_list_like_cell(np.array("TP53")) is False
    assert embedgraph._coerce_gene_list(np.array(["TP53", None, "PDAC"], dtype=object)) == ["TP53", "PDAC"]
    assert embedgraph._cell_has_gene_type(np.array(["Pathway", "Gene"])) is True

    nxg = embedgraph.df2nxg(df)
    assert nxg.nodes["TP53"]["type"] == "Gene"
    assert nxg.nodes["MDM2 axis"]["type"] == "KG_Pathway"
    assert nxg.nodes["BRCA1"]["type"] == "Gene"
    assert nxg.nodes["PDAC"]["type"] == "KG_Disease"
    assert nxg.nodes["LFS"]["type"] == "KG_Disease"
    assert nxg.has_edge("TP53", "LFS")
    assert nxg.has_edge("MDM2 axis", "LFS")
    assert nxg.has_edge("PDAC", "LFS")


def test_slot_preserving_path0_type_with_none_keeps_kg_disease_and_protects_omics_gene_in_umap(tmp_path):
    import anndata as ad
    import embedgraph

    rng = np.random.RandomState(11)
    adata = ad.AnnData(
        X=rng.uniform(0.5, 4.0, size=(6, 2)).astype(np.float32),
        obs=pd.DataFrame(index=[f"C{i}" for i in range(6)]),
        var=pd.DataFrame(index=["TP53", "KRAS"]),
    )
    adata_path = tmp_path / "omics.h5ad"
    adata.write(adata_path)

    # Case A: None in middle of path.0.type must NOT shift 'Disease' off 'PDAC'
    case_a_csv = tmp_path / "case_a.csv"
    pd.DataFrame(
        [
            {
                "path.0.name": "['TP53', 'MidNode', 'PDAC']",
                "path.0.type": "['Gene', None, 'Disease']",
                "path.2.name": "LFS",
                "path.2.type": "Disease",
            }
        ]
    ).to_csv(case_a_csv, index=False)
    ad_a = embedgraph.UMAP_graph(str(adata_path), str(case_a_csv))
    assert ad_a.obs.loc["PDAC", "entity_type"] == "KG_Disease"
    assert "PDAC" in ad_a.uns["KG_Omics_distance"].columns
    assert "LFS" in ad_a.uns["KG_Omics_distance"].columns
    assert "TP53" not in ad_a.uns["KG_Omics_distance"].columns

    # Case B: None at TP53 slot must keep TP53 as 'Gene' (not promote to 'KG_Pathway')
    case_b_csv = tmp_path / "case_b.csv"
    pd.DataFrame(
        [
            {
                "path.0.name": "['MDM2 axis', 'TP53']",
                "path.0.type": "['Pathway', None]",
                "path.2.name": "LFS",
                "path.2.type": "Disease",
            }
        ]
    ).to_csv(case_b_csv, index=False)
    ad_b = embedgraph.UMAP_graph(str(adata_path), str(case_b_csv))
    assert ad_b.obs.loc["TP53", "entity_type"] == "Gene"
    assert ad_b.obs.loc["MDM2 axis", "entity_type"] == "KG_Pathway"
    assert "TP53" not in ad_b.uns["KG_Omics_distance"].columns
    assert set(ad_b.uns["KG_Omics_distance"].columns) == {"MDM2 axis", "LFS"}


def test_count_df2nxg_filters_per_slot_noise_and_negative_inside_mixed_row(tmp_path):
    import anndata as ad
    import embedgraph

    grouped_df = pd.DataFrame(
        [
            {
                "path.0.name": ["TP53", "EGFR", "KRAS", "MYC"],
                "path.0.type": ["Gene", "Gene", "Gene", "Gene"],
                "path.1.condition": ["curated", "[RETRACTED]", "[REAGENT_INDUCIBLE_SYSTEM]", "2024"],
                "evidence.polarity": ["positive", "negative", "positive", "positive"],
                "cautions": ["", "", "", "[FAILED_ENDPOINT]"],
                "path.2.name": "GBM",
                "path.2.type": "Disease",
            }
        ]
    )
    nxg = embedgraph.count_df2nxg(grouped_df)
    assert set(nxg.nodes) == {"TP53", "GBM"}
    assert nxg.has_edge("TP53", "GBM")
    for bad in ("EGFR", "KRAS", "MYC"):
        assert bad not in nxg

    # Verify _prepare_integrated_graph also excludes bad slot genes from mixed CSV rows
    rng = np.random.RandomState(13)
    adata = ad.AnnData(
        X=rng.uniform(0.5, 3.0, size=(4, 2)).astype(np.float32),
        obs=pd.DataFrame(index=[f"C{i}" for i in range(4)]),
        var=pd.DataFrame(index=["TP53", "EGFR"]),
    )
    adata_path = tmp_path / "omics.h5ad"
    adata.write(adata_path)
    mixed_rank_csv = tmp_path / "mixed_rank.csv"
    pd.DataFrame(
        [
            {
                "path.0.name": "['TP53', 'EGFR']",
                "path.0.type": "['Gene', 'Gene']",
                "path.1.condition": "['curated', '[RETRACTED]']",
                "evidence.polarity": "['positive', 'negative']",
                "path.2.name": "GBM",
                "path.2.type": "Disease",
            }
        ]
    ).to_csv(mixed_rank_csv, index=False)
    adata_sub, integrated = embedgraph._prepare_integrated_graph(str(adata_path), str(mixed_rank_csv))
    assert list(adata_sub.var_names) == ["TP53"]
    assert integrated.has_edge("TP53", "GBM")
    assert "EGFR" not in integrated


def test_query_and_count_df2nxg_node_type_precedence_is_order_symmetric():
    embedgraph = _load_embedgraph_without_scanpy_runtime()

    # query_df2nxg: Disease <-> Gene and Disease <-> NaN are order-invariant
    q_dis_first = pd.DataFrame(
        [
            {"path.0.name": "PDAC", "path.0.type": "Disease", "path.2.name": "TP53", "path.2.type": "Gene"},
            {"path.0.name": "PDAC", "path.0.type": "Gene", "path.2.name": "KRAS", "path.2.type": "Gene"},
            {"path.0.name": "LFS", "path.0.type": "Disease", "path.2.name": "TP53", "path.2.type": np.nan},
            {"path.0.name": "BRCA1", "path.0.type": "Gene", "path.2.name": "PDAC", "path.2.type": np.nan},
        ]
    )
    q_rev = q_dis_first.iloc[::-1].copy()
    g1 = embedgraph.query_df2nxg(q_dis_first)
    g2 = embedgraph.query_df2nxg(q_rev)
    for g in (g1, g2):
        assert g.nodes["PDAC"]["type"] == "KG_Disease"
        assert g.nodes["LFS"]["type"] == "KG_Disease"
        assert g.nodes["TP53"]["type"] == "Gene"
        assert g.nodes["BRCA1"]["type"] == "Gene"

    # count_df2nxg: target (path.2) and source (path.0) preserve specific KG_* over Gene and KG_Other
    c_dis_first = pd.DataFrame(
        [
            {"path.0.name": "['TP53']", "path.0.type": "['Gene']", "path.2.name": "PDAC", "path.2.type": "Disease"},
            {"path.0.name": "['KRAS']", "path.0.type": "['Gene']", "path.2.name": "PDAC", "path.2.type": np.nan},
            {"path.0.name": "['BRCA1']", "path.0.type": "['Gene']", "path.2.name": "PDAC", "path.2.type": "Gene"},
            {"path.0.name": "['MDM2 axis']", "path.0.type": "['Pathway']", "path.2.name": "LFS", "path.2.type": "Disease"},
            {"path.0.name": "['MDM2 axis']", "path.0.type": "[None]", "path.2.name": "GBM", "path.2.type": "Disease"},
        ]
    )
    c_rev = c_dis_first.iloc[::-1].copy()
    cg1 = embedgraph.count_df2nxg(c_dis_first)
    cg2 = embedgraph.count_df2nxg(c_rev)
    for g in (cg1, cg2):
        assert g.nodes["PDAC"]["type"] == "KG_Disease"
        assert g.nodes["MDM2 axis"]["type"] == "KG_Pathway"
        assert g.nodes["TP53"]["type"] == "Gene"


def test_parse_group_cell_items_normalizes_unquoted_nonfinite_literals_without_touching_quotes():
    embedgraph = _load_embedgraph_without_scanpy_runtime()

    assert embedgraph._parse_group_cell_items("['Gene', nan, 'Disease']") == (
        True,
        ["Gene", None, "Disease"],
    )
    assert embedgraph._coerce_type_list("['Gene', nan, 'Disease']") == [
        "Gene",
        "Gene",
        "Disease",
    ]
    assert embedgraph._parse_group_cell_items(
        "['nan', \"NaN\", '-inf', nan, NaN, NAN, inf, Inf, INF, -inf, +inf, -nan, +NaN]"
    ) == (
        True,
        ["nan", "NaN", "-inf", None, None, None, None, None, None, None, None, None, None],
    )
    assert embedgraph._parse_group_cell_items("('Gene', nan, -inf, 'Disease')") == (
        True,
        ["Gene", None, None, "Disease"],
    )
    assert embedgraph._parse_group_cell_items("['Gene', 'nan']") == (True, ["Gene", "nan"])
    assert embedgraph._parse_group_cell_items("[RETRACTED]") == (False, ["[RETRACTED]"])
    assert embedgraph._parse_group_cell_items("(TP53)") == (False, ["(TP53)"])


def test_rank_csv_with_nan_type_condition_and_csv_slot_nan_polarity_retracted(tmp_path):
    import anndata as ad
    import embedgraph
    import rankgraph

    rng = np.random.RandomState(17)
    adata = ad.AnnData(
        X=rng.uniform(0.5, 4.0, size=(5, 2)).astype(np.float32),
        obs=pd.DataFrame(index=[f"C{i}" for i in range(5)]),
        var=pd.DataFrame(index=["TP53", "KRAS"]),
    )
    adata_path = tmp_path / "omics.h5ad"
    adata.write(adata_path)

    qr_df = pd.DataFrame(
        [
            {
                "path.0.id": "G1",
                "path.0.name": "TP53",
                "path.0.type": "Gene",
                "path.1.relation": "associated_with",
                "path.1.info_source": "['ClinVar']",
                "path.1.info_source_length": 1,
                "path.1.relation_confidence": 0.9,
                "path.1.condition": np.nan,
                "path.2.id": "DOID:LFS",
                "path.2.name": "LFS",
                "path.2.type": "Disease",
                "evidence.polarity": "positive",
            },
            {
                "path.0.id": "X_MID",
                "path.0.name": "MidNode",
                "path.0.type": np.nan,
                "path.1.relation": "associated_with",
                "path.1.info_source": "['OMIM']",
                "path.1.info_source_length": 1,
                "path.1.relation_confidence": 0.85,
                "path.1.condition": "2024",
                "path.2.id": "DOID:LFS",
                "path.2.name": "LFS",
                "path.2.type": "Disease",
                "evidence.polarity": "positive",
            },
            {
                "path.0.id": "DOID:PDAC",
                "path.0.name": "PDAC",
                "path.0.type": "Disease",
                "path.1.relation": "associated_with",
                "path.1.info_source": "['DisGeNET']",
                "path.1.info_source_length": 1,
                "path.1.relation_confidence": 0.8,
                "path.1.condition": "2024",
                "path.2.id": "DOID:LFS",
                "path.2.name": "LFS",
                "path.2.type": "Disease",
                "evidence.polarity": "positive",
            },
        ]
    )
    rank_csv = tmp_path / "rank.csv"
    rankgraph.rank(qr_df).to_csv(rank_csv, index=False)

    ad_umap = embedgraph.UMAP_graph(str(adata_path), str(rank_csv))
    assert ad_umap.obs.loc["TP53", "entity_type"] == "Gene"
    assert ad_umap.obs.loc["PDAC", "entity_type"] == "KG_Disease"
    assert "TP53" not in ad_umap.uns["KG_Omics_distance"].columns
    assert "PDAC" in ad_umap.uns["KG_Omics_distance"].columns
    assert "LFS" in ad_umap.uns["KG_Omics_distance"].columns

    neg_csv = tmp_path / "neg_nan.csv"
    pd.DataFrame(
        [
            {
                "path.0.name": "['TP53', 'KRAS']",
                "path.0.type": "['Gene', 'Gene']",
                "evidence.polarity": "[nan, 'negative']",
                "path.2.name": "LFS",
                "path.2.type": "Disease",
            }
        ]
    ).to_csv(neg_csv, index=False)
    neg_nxg = embedgraph.count_df2nxg(pd.read_csv(neg_csv))
    assert neg_nxg.has_edge("TP53", "LFS")
    assert "KRAS" not in neg_nxg

    ret_csv = tmp_path / "ret_nan.csv"
    pd.DataFrame(
        [
            {
                "path.0.name": "['TP53', 'KRAS']",
                "path.0.type": "['Gene', 'Gene']",
                "path.1.condition": "[nan, '[RETRACTED]']",
                "path.2.name": "LFS",
                "path.2.type": "Disease",
            }
        ]
    ).to_csv(ret_csv, index=False)
    ret_nxg = embedgraph.count_df2nxg(pd.read_csv(ret_csv))
    assert ret_nxg.has_edge("TP53", "LFS")
    assert "KRAS" not in ret_nxg
