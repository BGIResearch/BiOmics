import sys
from pathlib import Path

import anndata as ad
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import networkx as nx
from networkx.drawing.nx_pydot import to_pydot
import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "scripts"
if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))

import graphadapter
from plotting import cli as plotting_cli
from plotting.interact_graph import interact_visualize_network
from plotting.radial_enrich import radial_enrich_plot
from plotting.static_graph import _safe_float, static_visualize_network


def _mixed_query_df():
    return pd.DataFrame(
        [
            {
                "path.0.id": "CHEMBL1448",
                "path.0.name": "Niclosamide",
                "path.0.type": "Chemical",
                "path.1.relation": "pharmaco_effect_on",
                "path.1.info_source": "['DrugBank']",
                "path.1.info_source_length": 1,
                "path.1.relation_confidence": 0.9,
                "path.1.condition": "2024",
                "path.1.original_relation": "curated drug indication",
                "path.2.id": "WEB_ENTITY:Disease:pancreatic_cancer",
                "path.2.name": "pancreatic cancer",
                "path.2.type": "Disease",
                "query.stage": "kg",
                "evidence.origin": "kg",
                "evidence.polarity": "positive",
                "evidence.url": "",
                "evidence.pub_year": "",
                "evidence.inferred_relation": "",
            },
            {
                "path.0.id": "CHEMBL1448",
                "path.0.name": "Niclosamide",
                "path.0.type": "Chemical",
                "path.1.relation": "co_mentioned",
                "path.1.info_source": "['WebSearch:ClinicalTrials']",
                "path.1.info_source_length": 1,
                "path.1.relation_confidence": 0.75,
                "path.1.condition": "[polarity=negative] [FAILED_ENDPOINT]",
                "path.1.original_relation": "Phase II trial failed primary endpoint",
                "path.2.id": "WEB_ENTITY:Disease:pancreatic_cancer",
                "path.2.name": "pancreatic cancer",
                "path.2.type": "Disease",
                "query.stage": "web_supplement",
                "evidence.origin": "web_clinical_trial",
                "evidence.polarity": "negative",
                "evidence.url": "https://clinicaltrials.gov/study/NCT02519582",
                "evidence.pub_year": 2023,
                "evidence.inferred_relation": "failed_endpoint_for",
            },
            {
                "path.0.id": "CHEMBL1448",
                "path.0.name": "Niclosamide",
                "path.0.type": "Chemical",
                "path.1.relation": "co_mentioned",
                "path.1.info_source": "['WebSearch:PubMed']",
                "path.1.info_source_length": 1,
                "path.1.relation_confidence": 0.6,
                "path.1.condition": "[RETRACTED]",
                "path.1.original_relation": "Retracted study",
                "path.2.id": "DOID:1",
                "path.2.name": "Retracted Disease",
                "path.2.type": "Disease",
                "query.stage": "web_supplement",
                "evidence.origin": "web_literature",
                "evidence.polarity": "positive",
                "evidence.url": "https://pubmed.ncbi.nlm.nih.gov/999999/",
                "evidence.pub_year": 2022,
                "evidence.inferred_relation": "associated_with",
            },
            {
                "path.0.id": "CHEMBL1448",
                "path.0.name": "Niclosamide",
                "path.0.type": "Chemical",
                "path.1.relation": "co_mentioned",
                "path.1.info_source": "['WebSearch:EuropePMC']",
                "path.1.info_source_length": 1,
                "path.1.relation_confidence": 0.5,
                "path.1.condition": "[REAGENT_INDUCIBLE_SYSTEM]",
                "path.1.original_relation": "Tet-on reporter",
                "path.2.id": "DOID:2",
                "path.2.name": "Reagent Disease",
                "path.2.type": "Disease",
                "query.stage": "web_supplement",
                "evidence.origin": "web_literature",
                "evidence.polarity": "positive",
                "evidence.url": "",
                "evidence.pub_year": 2021,
                "evidence.inferred_relation": "associated_with",
            },
        ]
    )


def test_data2nxg_filters_noise_and_keeps_parallel_positive_negative_edges():
    df = _mixed_query_df()
    G = graphadapter.data2nxg(df, data_type="df", directed=True)
    assert isinstance(G, nx.MultiDiGraph)
    assert "Retracted Disease" not in G
    assert "Reagent Disease" not in G

    edges = list(G.get_edge_data("Niclosamide", "pancreatic cancer").values())
    assert len(edges) == 2

    pos_edges = [e for e in edges if e.get("evidence_origin") == "kg"]
    neg_edges = [e for e in edges if e.get("polarity") == "negative"]
    assert len(pos_edges) == 1
    assert len(neg_edges) == 1

    neg = neg_edges[0]
    assert neg["color"] == "red"
    assert neg["style"] == "dashed"
    assert neg["dashes"] is True
    assert neg["conflict"] is True
    assert neg["evidence_polarity"] == "negative"
    assert neg["evidence_url"] == "https://clinicaltrials.gov/study/NCT02519582"
    assert neg["inferred_relation"] == "failed_endpoint_for"
    assert neg["query_stage"] == "web_supplement"
    assert "Conflict / Negative Evidence" in neg["title"]

    # All attributes must be primitive GraphML-safe scalars
    for _, _, _, data in G.edges(keys=True, data=True):
        for val in data.values():
            assert isinstance(val, (str, int, float, bool))


def test_data2nxg_all_noise_returns_empty_graph_and_count_df_handles_negative():
    df = _mixed_query_df()
    noise_only = df.iloc[[2, 3]].copy()
    G_empty = graphadapter.data2nxg(noise_only, data_type="df", directed=True)
    assert isinstance(G_empty, nx.MultiDiGraph)
    assert G_empty.number_of_nodes() == 0
    assert G_empty.number_of_edges() == 0

    count_df = pd.DataFrame(
        [
            {
                "path.0.name": "['TP53', 'KRAS']",
                "path.1.relation": "co_mentioned",
                "path.1.info_source": "['WebSearch:PubMed']",
                "path.1.condition": "[polarity=negative]",
                "path.2.id": "DOID:4905",
                "path.2.name": "pancreatic cancer",
                "path.2.type": np.nan,
                "evidence.polarity": "negative",
            },
            {
                "path.0.name": "['MYC']",
                "path.1.relation": "co_mentioned",
                "path.1.info_source": "['WebSearch:PubMed']",
                "path.1.condition": "[RETRACTED]",
                "path.2.id": "DOID:999",
                "path.2.name": "Retracted Target",
                "path.2.type": "Disease",
                "evidence.polarity": "positive",
            },
        ]
    )
    G_cnt = graphadapter.data2nxg(count_df, data_type="df", directed=True)
    assert "Retracted Target" not in G_cnt
    assert G_cnt.nodes["pancreatic cancer"]["type"] == "KG_Other"
    assert G_cnt.edges["TP53", "pancreatic cancer", 0]["color"] == "red"
    assert G_cnt.edges["TP53", "pancreatic cancer", 0]["style"] == "dashed"
    assert G_cnt.edges["TP53", "pancreatic cancer", 0]["dashes"] is True


def test_combine_graph_anndata_and_mixed_polarity():
    adata = ad.AnnData(
        X=np.array([[1.0, 0.0]], dtype=np.float32),
        obs=pd.DataFrame(index=["CellA"]),
        var=pd.DataFrame(index=["TP53", "KRAS"]),
    )
    df = pd.DataFrame(
        [
            {
                "path.0.name": "TP53",
                "path.0.type": "Gene",
                "path.1.relation": "associated_with",
                "path.1.info_source": "['ClinVar']",
                "path.1.condition": "2024",
                "path.2.name": "pancreatic cancer",
                "path.2.type": "Disease",
                "evidence.polarity": "positive",
            },
            {
                "path.0.name": "TP53",
                "path.0.type": "Gene",
                "path.1.relation": "co_mentioned",
                "path.1.info_source": "['WebSearch:PubMed']",
                "path.1.condition": "[polarity=negative]",
                "path.2.name": "pancreatic cancer",
                "path.2.type": "Disease",
                "evidence.polarity": "negative",
            },
        ]
    )
    G = graphadapter.combine_graph(adata, df, directed=True)
    assert isinstance(G, nx.MultiDiGraph)
    assert G.has_edge("CellA", "TP53")
    assert len(G.get_edge_data("TP53", "pancreatic cancer")) == 2


def test_complete_result_noise_filtering_and_conflict_vs_disconnected():
    base = nx.DiGraph()
    base.add_node("Niclosamide", name="Niclosamide")
    base.add_node("IsolatedA", name="IsolatedA")
    base.add_node("IsolatedB", name="IsolatedB")
    base.add_edge("IsolatedA", "IsolatedB")

    df = _mixed_query_df()
    merged = graphadapter.complete_result(
        original_graph=base,
        query_results=df,
        node_attrs={"color": "gray"},
        edge_attrs={"color": "green", "weight": 8, "arrows": "to"},
        highlight_disconnected=True,
    )
    assert "Retracted Disease" not in merged
    assert "Reagent Disease" not in merged

    # Parallel edges on Niclosamide -> pancreatic cancer: positive green + negative red dashed
    edges = list(merged.get_edge_data("Niclosamide", "pancreatic cancer").values())
    assert len(edges) == 2
    pos = [e for e in edges if e.get("color") == "green"]
    neg = [e for e in edges if e.get("polarity") == "negative"]
    assert len(pos) == 1
    assert len(neg) == 1
    assert neg[0]["color"] == "red"
    assert neg[0]["style"] == "dashed"
    assert neg[0]["dashes"] is True
    assert neg[0]["conflict"] is True

    # Disconnected edge must stay solid red, NOT dashed/conflict
    disc = merged.get_edge_data("IsolatedA", "IsolatedB")[0]
    assert disc["color"] == "red"
    assert disc.get("dashes") is not True
    assert disc.get("style") != "dashed"
    assert disc.get("conflict") is not True

    # list[tuple] with noise item must also be filtered
    tuple_merged = graphadapter.complete_result(
        original_graph=nx.DiGraph(),
        query_results=[
            ("A", "rel", "B", {"condition": "[RETRACTED]"}),
            ("A", "rel", "C", {"polarity": "negative"}),
        ],
        edge_attrs={"color": "green"},
        highlight_disconnected=False,
    )
    assert "B" not in tuple_merged
    assert tuple_merged.get_edge_data("A", "C")[0]["color"] == "red"
    assert tuple_merged.get_edge_data("A", "C")[0]["style"] == "dashed"


def test_save_graph_roundtrip_graphml_pkl_and_pydot_colons(tmp_path):
    G = nx.MultiDiGraph()
    G.add_node(
        "WEB_ENTITY:Disease:pancreatic_cancer",
        name="pancreatic cancer",
        tags=["a", "b"],
        empty_attr=None,
        nan_attr=np.nan,
        flag=np.bool_(True),
    )
    G.add_node("TP53", name="TP53")
    G.add_edge(
        "TP53",
        "WEB_ENTITY:Disease:pancreatic_cancer",
        color="red",
        style="dashed",
        dashes=np.bool_(True),
        conflict=np.bool_(True),
        polarity="negative",
        evidence_url="https://pubmed.ncbi.nlm.nih.gov/123/",
        info_source=["WebSearch:PubMed"],
        title="Conflict: failed endpoint",
        ignored=None,
    )

    gml_path = tmp_path / "test.graphml"
    pkl_path = tmp_path / "test.pkl"
    graphadapter.save_graph(G, str(gml_path))
    graphadapter.save_graph(G, str(pkl_path))

    # Caller graph must remain unmutated (no arrowhead injected into caller)
    assert "arrowhead" not in G.edges["TP53", "WEB_ENTITY:Disease:pancreatic_cancer", 0]

    loaded_gml = graphadapter.read_graph(str(gml_path))
    loaded_pkl = graphadapter.read_graph(str(pkl_path))
    if loaded_gml.is_multigraph():
        edge_gml = list(loaded_gml.get_edge_data("TP53", "WEB_ENTITY:Disease:pancreatic_cancer").values())[0]
    else:
        edge_gml = loaded_gml.edges["TP53", "WEB_ENTITY:Disease:pancreatic_cancer"]
    assert edge_gml["color"] == "red"
    assert edge_gml["style"] == "dashed"
    assert edge_gml["dashes"] is True
    assert edge_gml["conflict"] is True
    assert loaded_pkl.number_of_edges() == 1

    # Parallel positive + negative edges must also survive GraphML roundtrip
    G_par = G.copy()
    G_par.add_edge("TP53", "WEB_ENTITY:Disease:pancreatic_cancer", color="green", style="solid", polarity="positive")
    par_gml_path = tmp_path / "parallel.graphml"
    graphadapter.save_graph(G_par, str(par_gml_path))
    loaded_par = graphadapter.read_graph(str(par_gml_path))
    assert loaded_par.is_multigraph()
    assert len(loaded_par.get_edge_data("TP53", "WEB_ENTITY:Disease:pancreatic_cancer")) == 2

    # DOT colon-quoting must allow to_pydot without ValueError or TypeError('name')
    dot_graph = graphadapter._prepare_graph_for_pydot(G)
    pydot_obj = to_pydot(dot_graph)
    assert len(pydot_obj.get_nodes()) == 2
    assert len(pydot_obj.get_edges()) == 1


def test_static_visualize_network_red_dashed_parallel_edges_and_legend(tmp_path, monkeypatch):
    G = nx.MultiDiGraph()
    G.add_node("Niclosamide", color="lightblue", shape="circle", size=12)
    G.add_node("pancreatic cancer", color="orange", shape="hexagon", size=12)
    G.add_edge("Niclosamide", "pancreatic cancer", color="green", arrows="to", weight=4)
    G.add_edge(
        "Niclosamide",
        "pancreatic cancer",
        color="red",
        style="dashed",
        dashes=True,
        conflict=True,
        polarity="negative",
        arrows="to",
        weight=4,
    )

    legend_calls = []
    orig_legend = plt.legend

    def spy_legend(*args, **kwargs):
        legend_calls.append((args, kwargs))
        return orig_legend(*args, **kwargs)

    monkeypatch.setattr(plt, "legend", spy_legend)

    png_path = tmp_path / "net.png"
    svg_path = tmp_path / "net.svg"
    static_visualize_network(G, layout="spring", save_path=str(png_path))
    static_visualize_network(G, layout="circular", save_path=str(svg_path))

    assert png_path.exists() and png_path.stat().st_size > 0
    assert svg_path.exists() and svg_path.stat().st_size > 0
    # Legend must be built once per call (not once per edge style inside a loop)
    assert len(legend_calls) == 2
    handles = legend_calls[0][1]["handles"]
    labels = [h.get_label() for h in handles]
    assert "Conflict / Negative Evidence" in labels
    assert "Verified Edge" in labels
    svg_text = svg_path.read_text(encoding="utf-8")
    assert "stroke-dasharray" in svg_text


def test_static_visualize_network_tree_layout_digraph_and_multidigraph(tmp_path):
    dg = nx.DiGraph()
    dg.add_node("Root", color="lightblue", shape="circle", size=10)
    dg.add_node("ChildA", color="orange", shape="circle", size=10)
    dg.add_node("ChildB", color="pink", shape="circle", size=10)
    dg.add_edge("Root", "ChildA", color="green", arrows="to")
    dg.add_edge("Root", "ChildB", color="red", style="dashed", polarity="negative", arrows="to")

    out_dg = tmp_path / "tree_dg.png"
    static_visualize_network(dg, layout="tree", root="Root", save_path=str(out_dg))
    assert out_dg.exists() and out_dg.stat().st_size > 0

    mdg = nx.MultiDiGraph(dg)
    mdg.add_edge("Root", "ChildA", color="red", style="dashed", polarity="negative", arrows="to")
    out_mdg = tmp_path / "tree_mdg.png"
    static_visualize_network(mdg, layout="tree", root="Root", save_path=str(out_mdg))
    assert out_mdg.exists() and out_mdg.stat().st_size > 0


def test_static_visualize_network_tree_layout_undirected_multigraph_string_weights(tmp_path):
    umg = nx.MultiGraph()
    umg.add_node("DrugA", color="lightblue", shape="circle", size=10)
    umg.add_node("DiseaseX", color="orange", shape="hexagon", size=10)
    umg.add_node("GeneY", color="pink", shape="circle", size=10)
    umg.add_edge("DrugA", "DiseaseX", color="green", weight="8")
    umg.add_edge("DrugA", "DiseaseX", color="red", style="dashed", polarity="negative", weight="4")
    umg.add_edge("DiseaseX", "GeneY", color="gray", weight="non_numeric")

    out_png = tmp_path / "tree_umg.png"
    static_visualize_network(umg, layout="tree", save_path=str(out_png))
    assert out_png.exists() and out_png.stat().st_size > 0
    # Caller graph edge weights must remain unmutated
    assert umg.get_edge_data("DrugA", "DiseaseX")[0]["weight"] == "8"
    assert umg.get_edge_data("DiseaseX", "GeneY")[0]["weight"] == "non_numeric"


def test_interact_visualize_network_missing_labels_and_red_dashed_html(tmp_path):
    G = nx.MultiDiGraph()
    G.add_node("WEB_ENTITY:Disease:pc")  # no 'name' attribute
    G.add_node("TP53", name="TP53")
    G.add_edge(
        "TP53",
        "WEB_ENTITY:Disease:pc",
        polarity="negative",
        relation="co_mentioned",
        info_source="['WebSearch:PubMed']",
        dashes=np.bool_(True),
    )

    out_html = tmp_path / "interact.html"
    interact_visualize_network(G, notebook=False, save=str(out_html))

    # Caller graph must remain unmutated
    assert "label" not in G.nodes["WEB_ENTITY:Disease:pc"]
    html = out_html.read_text(encoding="utf-8")
    assert '"dashes": true' in html
    assert "red" in html
    assert "WEB_ENTITY:Disease:pc" in html


def test_plotting_cli_static_and_interact_from_graphml(tmp_path, monkeypatch):
    G = nx.MultiDiGraph()
    G.add_node("NodeWithName", name="Named Node")
    G.add_node("NodeWithoutName")  # second node missing 'name'
    G.add_edge(
        "NodeWithName",
        "NodeWithoutName",
        polarity="negative",
        evidence_polarity="negative",
        color="red",
        style="dashed",
        dashes=True,
        conflict=True,
        arrows="to",
    )
    gml_path = tmp_path / "cli_input.graphml"
    graphadapter.save_graph(G, str(gml_path))

    static_out = tmp_path / "cli_static.png"
    interact_out = tmp_path / "cli_interact.html"

    monkeypatch.setattr(sys, "argv", ["brick pl", "static", "-i", str(gml_path), "-o", str(static_out)])
    plotting_cli.main()
    assert static_out.exists() and static_out.stat().st_size > 0

    monkeypatch.setattr(sys, "argv", ["brick pl", "interact", "-i", str(gml_path), "-o", str(interact_out)])
    plotting_cli.main()
    assert interact_out.exists()
    assert '"dashes": true' in interact_out.read_text(encoding="utf-8")


def test_radial_enrich_plot_stringified_lists_and_nan_pvalues(tmp_path):
    df = pd.DataFrame(
        [
            {
                "path.0.name": "['TP53', 'TP53', 'KRAS', 'STAT3', 'EGFR']",
                "path.2.id": "DOID:4905",
                "path.2.name": "Shared Target",
                "path.2.type": "Disease",
                "path.2.enrich_pvalue": 0.001,
                "path.2.match_count": 4,
                "path.2.background_count": 20,
            },
            {
                "path.0.name": "['KRAS', 'STAT3', 'MYC']",
                "path.2.id": "DOID:3068",
                "path.2.name": "Shared Target",
                "path.2.type": "Disease",
                "path.2.enrich_pvalue": 0.02,
                "path.2.match_count": 3,
                "path.2.background_count": 30,
            },
            {
                "path.0.name": "['TP53', 'MYC']",
                "path.2.id": "DOID:999",
                "path.2.name": "Screened NaN Row",
                "path.2.type": "Disease",
                "path.2.enrich_pvalue": np.nan,
                "path.2.match_count": 2,
                "path.2.background_count": 5000,
            },
        ]
    )

    fig = radial_enrich_plot(df, n_neighbors=2, top_k=5)
    out_png = tmp_path / "radial.png"
    fig.savefig(out_png, dpi=150)
    plt.close(fig)
    assert out_png.exists() and out_png.stat().st_size > 0


def test_data2nxg_excludes_multi_caution_noise_query_rows_and_preserves_mixed_count_df():
    multi_caution_noise_query = pd.DataFrame(
        [
            {
                "path.0.name": "TP53",
                "path.0.type": "Gene",
                "path.1.relation": "co_mentioned",
                "path.1.condition": "2024",
                "cautions": "['NO_DIRECT_BINDING', 'RETRACTED']",
                "path.2.name": "RetractedDisease",
                "path.2.type": "Disease",
            },
            {
                "path.0.name": "KRAS",
                "path.0.type": "Gene",
                "path.1.relation": "co_mentioned",
                "path.1.condition": "2024",
                "cautions": "['TRIAL_TERMINATED', 'REAGENT_INDUCIBLE_SYSTEM']",
                "path.2.name": "ReagentDisease",
                "path.2.type": "Disease",
            },
        ]
    )
    G_noise = graphadapter.data2nxg(multi_caution_noise_query, data_type="df", directed=True)
    assert G_noise.number_of_edges() == 0
    assert G_noise.number_of_nodes() == 0

    mixed_count_df = pd.DataFrame(
        [
            {
                "path.0.name": ["TP53", "KRAS"],
                "path.1.relation": "co_mentioned",
                "path.1.condition": ["2024", "[RETRACTED]"],
                "cautions": ["", "['RETRACTED']"],
                "path.2.name": "MixedDisease",
                "path.2.type": "Disease",
            },
            {
                "path.0.name": ["MYC", "EGFR"],
                "path.1.relation": "co_mentioned",
                "path.1.condition": ["[RETRACTED]", "2024"],
                "cautions": ["", "['REAGENT_INDUCIBLE_SYSTEM']"],
                "path.2.name": "AllNoiseDisease",
                "path.2.type": "Disease",
            },
        ]
    )
    G_cnt = graphadapter.data2nxg(mixed_count_df, data_type="df", directed=True)
    assert "MixedDisease" in G_cnt
    assert "AllNoiseDisease" not in G_cnt
    assert G_cnt.has_edge("TP53", "MixedDisease")
    assert G_cnt.has_edge("KRAS", "MixedDisease")


def test_static_graph_safe_float_rejects_numpy_bool():
    assert _safe_float(np.bool_(True), default=2.5) == 2.5
    assert _safe_float(np.bool_(False), default=2.5) == 2.5
    assert _safe_float(True, default=2.5) == 2.5
    assert _safe_float("3.5", default=2.5) == 3.5
