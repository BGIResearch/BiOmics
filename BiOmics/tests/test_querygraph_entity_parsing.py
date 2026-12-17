import json
import os
import shlex
import subprocess
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "scripts"
sys.path.insert(0, str(SCRIPTS))

from querygraph import _extract_entities_from_text, _load_entities_from_file


def _subprocess_env():
    env = os.environ.copy()
    existing = env.get("PYTHONPATH")
    env["PYTHONPATH"] = str(SCRIPTS) if not existing else str(SCRIPTS) + os.pathsep + existing
    env.setdefault("PYTHONIOENCODING", "utf-8")
    return env


def test_inline_parser_preserves_internal_spaces_and_hgvs_colon():
    assert _extract_entities_from_text("rs7756992 A G") == ["rs7756992 A G"]
    assert _extract_entities_from_text("NC_000010.11:g.112988738=") == [
        "NC_000010.11:g.112988738="
    ]


def test_entity_files_preserve_spaces_commas_colons_and_parentheses(tmp_path):
    entities = tmp_path / "entities.txt"
    entities.write_text(
        "NC_000010.11:g.112988738=\n"
        "rs7756992 A G\n"
        "Diabetes Mellitus, Type 2\n"
        "NM_017774.3(CDKAL1):c.371+30101A>G\n",
        encoding="utf-8",
    )

    assert _load_entities_from_file(str(entities)) == [
        "NC_000010.11:g.112988738=",
        "rs7756992 A G",
        "Diabetes Mellitus, Type 2",
        "NM_017774.3(CDKAL1):c.371+30101A>G",
    ]


def test_dry_run_shell_command_round_trips_multiword_entity():
    source = "rs7756992 A G"
    result = subprocess.run(
        [
            sys.executable,
            str(SCRIPTS / "querygraph.py"),
            source,
            "--st",
            "Mutation",
            "--tt",
            "Disease",
            "--dry-run-plan",
        ],
        cwd=str(ROOT),
        env=_subprocess_env(),
        text=True,
        check=True,
        capture_output=True,
    )

    plan = json.loads(result.stdout)
    assert plan["source_entities_preview"] == [source]
    assert shlex.split(plan["command_sh"]) == plan["command"]


def test_cli_rejoins_unquoted_snp_words_before_parsing():
    result = subprocess.run(
        [
            sys.executable,
            str(SCRIPTS / "querygraph.py"),
            "NC_000010.11:g.112998590",
            "A",
            "G",
            "--st",
            "Mutation",
            "--tt",
            "Disease",
            "--dry-run-plan",
        ],
        cwd=str(ROOT),
        env=_subprocess_env(),
        text=True,
        check=True,
        capture_output=True,
    )

    plan = json.loads(result.stdout)
    assert plan["source_entities_preview"] == ["NC_000010.11:g.112998590 A G"]
    assert plan["command_sh"].startswith(
        "brick qr 'NC_000010.11:g.112998590 A G'"
    )


def test_dry_run_files_keep_exact_snp_and_disease_literals(tmp_path):
    sources = tmp_path / "snps.txt"
    targets = tmp_path / "diseases.txt"
    sources.write_text("NC_000010.11:g.112988738=\n", encoding="utf-8")
    targets.write_text("Diabetes Mellitus, Type 2\n", encoding="utf-8")

    result = subprocess.run(
        [
            sys.executable,
            str(SCRIPTS / "querygraph.py"),
            "-i",
            str(sources),
            "--target-file",
            str(targets),
            "--st",
            "Mutation",
            "--tt",
            "Disease",
            "--dry-run-plan",
        ],
        cwd=str(ROOT),
        env=_subprocess_env(),
        text=True,
        check=True,
        capture_output=True,
    )

    plan = json.loads(result.stdout)
    assert plan["source_entities_preview"] == ["NC_000010.11:g.112988738="]
    assert plan["target_entities_preview"] == ["Diabetes Mellitus, Type 2"]


def test_extract_entities_preserves_explicit_case_variants(tmp_path):
    import querygraph

    assert querygraph._extract_entities_from_text("niclosamide, Niclosamide, niclosamide") == [
        "niclosamide",
        "Niclosamide",
    ]
    assert querygraph._extract_entities_from_text("TP53, Tp53") == ["TP53", "Tp53"]

    lines_text = "\ufeffniclosamide\nNiclosamide\nniclosamide\n"
    assert querygraph._extract_entities_from_lines(lines_text) == ["niclosamide", "Niclosamide"]

    entities_file = tmp_path / "mixed_case_drugs.txt"
    entities_file.write_text("niclosamide\nNiclosamide\n", encoding="utf-8")
    assert _load_entities_from_file(str(entities_file)) == ["niclosamide", "Niclosamide"]

    result = subprocess.run(
        [
            sys.executable,
            str(SCRIPTS / "querygraph.py"),
            "-i",
            str(entities_file),
            "--st",
            "Chemical",
            "--tt",
            "Disease",
            "--dry-run-plan",
        ],
        cwd=str(ROOT),
        env=_subprocess_env(),
        text=True,
        check=True,
        capture_output=True,
    )
    plan = json.loads(result.stdout)
    assert plan["source_entities_preview"] == ["niclosamide", "Niclosamide"]
    assert plan["source_entities_for_query_preview"] == ["niclosamide", "Niclosamide"]


def test_fallback_query_plan_expands_chemical_and_nouns_protects_genes_and_symbols():
    import querygraph

    chem_plan = querygraph.build_fallback_query_plan(
        source_entity_set=["niclosamide"],
        target_entity_set=["pancreatic cancer"],
        source_entity_type="Chemical",
        target_entity_type="Disease",
        target_mode="strict",
    )
    assert chem_plan["source_entities_preview"] == ["niclosamide"]
    assert chem_plan["source_entities_for_query_preview"] == ["niclosamide", "Niclosamide"]
    assert chem_plan["target_entities_preview"] == ["pancreatic cancer"]
    assert chem_plan["target_entities_for_query_preview"] == ["pancreatic cancer", "Pancreatic cancer"]
    assert chem_plan["_stages"][0]["source_entity_set"] == ["niclosamide", "Niclosamide"]
    assert chem_plan["_stages"][0]["target_entity_set"] == ["pancreatic cancer", "Pancreatic cancer"]

    # Genes, proteins, ontology IDs, rsIDs, and single-token mixed-case symbols must NOT be case-expanded
    gene_plan = querygraph.build_fallback_query_plan(
        source_entity_set=["TP53", "EGFR"],
        target_entity_set=["DiseaseX"],
        source_entity_type="Gene",
        target_entity_type="Disease",
        target_mode="strict",
    )
    assert gene_plan["source_entities_for_query_preview"] == ["TP53", "EGFR"]
    assert gene_plan["target_entities_for_query_preview"] == ["DiseaseX"]

    cell_plan = querygraph.build_fallback_query_plan(
        source_entity_set=["HepG2"],
        target_entity_set=["DOID:4905"],
        source_entity_type="Cell",
        target_entity_type="Disease",
        target_mode="strict",
    )
    assert cell_plan["source_entities_for_query_preview"] == ["HepG2"]
    assert cell_plan["target_entities_for_query_preview"] == ["DOID:4905"]


def test_query_relation_with_fallback_probes_case_merges_nodes_and_dedupes_web_source(monkeypatch):
    import pandas as pd
    import querygraph

    kg_calls = []
    web_calls = []

    def fake_query_relation(**kwargs):
        kg_calls.append(kwargs)
        return pd.DataFrame(
            [
                {
                    "path.0.id": "MESH:D009534",
                    "path.0.name": "Niclosamide",
                    "path.0.type": "Chemical",
                    "path.1.relation": "co_mentioned",
                    "path.1.info_source": "['PubMed']",
                    "path.1.info_source_length": 1,
                    "path.1.relation_confidence": 0.5,
                    "path.1.condition": "undef",
                    "path.1.original_relation": "mentioned",
                    "path.2.id": "DOID:4905",
                    "path.2.name": "pancreatic cancer",
                    "path.2.type": "Disease",
                },
                {
                    "path.0.id": "",
                    "path.0.name": "niclosamide",
                    "path.0.type": "Chemical",
                    "path.1.relation": "co_mentioned",
                    "path.1.info_source": "['CTD']",
                    "path.1.info_source_length": 1,
                    "path.1.relation_confidence": 0.4,
                    "path.1.condition": "undef",
                    "path.1.original_relation": "mentioned in CTD",
                    "path.2.id": "",
                    "path.2.name": "Pancreatic Cancer",
                    "path.2.type": "Disease",
                },
            ]
        )

    def fake_supplement_kg_results(**kwargs):
        web_calls.append(kwargs)
        df = kwargs["kg_df"].copy()
        return df, {"web_mode": kwargs["web_mode"], "web_triggered": True, "web_rows_added": 0}

    monkeypatch.setattr(querygraph, "query_relation", fake_query_relation)
    monkeypatch.setattr(querygraph, "supplement_kg_results", fake_supplement_kg_results)

    df, diag = querygraph.query_relation_with_fallback(
        source_entity_set=["niclosamide", "Niclosamide"],
        target_entity_set=["pancreatic cancer"],
        source_entity_type="Chemical",
        target_entity_type="Disease",
        web_mode="on-sparse",
        return_diagnostics=True,
    )

    assert kg_calls[0]["source_entity_set"] == ["niclosamide", "Niclosamide"]
    assert kg_calls[0]["target_entity_set"] == ["pancreatic cancer", "Pancreatic cancer"]
    # WebSearch must deduplicate case-equivalent Chemical inputs & wire KG lookup callbacks
    assert web_calls[0]["source_entities"] == ["niclosamide"]
    assert web_calls[0]["kg_cypher_fn"] is querygraph.query_cypher
    assert web_calls[0]["kg_relation_fn"] is querygraph._query_relation_single_batch
    # Case-equivalent nodes merged onto canonical KG IDs
    assert set(df["path.0.id"]) == {"MESH:D009534"}
    assert set(df["path.2.id"]) == {"DOID:4905"}
    assert diag["web_supplement"]["web_triggered"] is True


def test_query_shortest_path_api_expands_and_merges_case_variants(monkeypatch):
    import querygraph

    posted_payloads = []

    class DummyResp:
        def raise_for_status(self):
            return None

        def json(self):
            return {
                "success": True,
                "data": {
                    "columns": [
                        "path.0.id",
                        "path.0.name",
                        "path.0.type",
                        "path.1.relation",
                        "path.1.info_source",
                        "path.2.id",
                        "path.2.name",
                        "path.2.type",
                    ],
                    "rows": [
                        [
                            "MESH:D009534",
                            "Niclosamide",
                            "Chemical",
                            "pharmaco_effect_on",
                            "['DrugBank']",
                            "DOID:4905",
                            "pancreatic cancer",
                            "Disease",
                        ],
                        [
                            "",
                            "niclosamide",
                            "Chemical",
                            "co_mentioned",
                            "['PubMed']",
                            "",
                            "Pancreatic Cancer",
                            "Disease",
                        ],
                    ],
                },
            }

    def fake_post(url, payload):
        posted_payloads.append(payload)
        return DummyResp()

    monkeypatch.setattr(querygraph, "_post_api", fake_post)
    df = querygraph.query_shortest_path_api(
        source_entities=["niclosamide"],
        target_entities=["pancreatic cancer"],
        source_entity_type="Chemical",
        target_entity_type="Disease",
    )

    assert len(posted_payloads) == 2
    assert {p["source_entity_name"] for p in posted_payloads} == {"niclosamide", "Niclosamide"}
    assert set(df["path.0.id"]) == {"MESH:D009534"}
    assert set(df["path.2.id"]) == {"DOID:4905"}


def test_apply_kg_query_policy_preserves_case_distinct_info_sources_dry_run():
    res_intact = subprocess.run(
        [
            sys.executable,
            str(SCRIPTS / "querygraph.py"),
            "TP53",
            "--st",
            "Protein",
            "--tt",
            "Protein",
            "--info-source",
            "IntAct,INTACT",
            "--dry-run-plan",
        ],
        cwd=str(ROOT),
        env=_subprocess_env(),
        text=True,
        check=True,
        capture_output=True,
    )
    plan_intact = json.loads(res_intact.stdout)
    assert plan_intact["info_sources"] == ["IntAct", "INTACT"]

    res_dc = subprocess.run(
        [
            sys.executable,
            str(SCRIPTS / "querygraph.py"),
            "Niclosamide",
            "--st",
            "Chemical",
            "--tt",
            "Disease",
            "--info-source",
            "DrugCentral,DRUGCENTRAL",
            "--dry-run-plan",
        ],
        cwd=str(ROOT),
        env=_subprocess_env(),
        text=True,
        check=True,
        capture_output=True,
    )
    plan_dc = json.loads(res_dc.stdout)
    assert plan_dc["info_sources"] == ["DrugCentral", "DRUGCENTRAL"]

    res_db = subprocess.run(
        [
            sys.executable,
            str(SCRIPTS / "querygraph.py"),
            "Niclosamide",
            "--st",
            "Chemical",
            "--tt",
            "Disease",
            "--info-source",
            "DrugBank,drugbank",
            "--dry-run-plan",
        ],
        cwd=str(ROOT),
        env=_subprocess_env(),
        text=True,
        check=True,
        capture_output=True,
    )
    plan_db = json.loads(res_db.stdout)
    assert plan_db["info_sources"] == ["DrugBank"]


def test_cli_web_fusion_empty_kg_with_sidecar_and_web_raw_csv(tmp_path, monkeypatch):
    import pandas as pd
    import querygraph
    import websupplement

    monkeypatch.setattr(querygraph, "query_relation", lambda **kwargs: pd.DataFrame())
    monkeypatch.setattr(querygraph, "query_cypher", lambda *a, **kw: pd.DataFrame())
    monkeypatch.setattr(querygraph, "_query_relation_single_batch", lambda *a, **kw: pd.DataFrame())

    # Case 1: Mixed valid + negative + retracted/reagent records when KG is empty
    def fake_fetch_mixed(source, **kwargs):
        return (
            [
                {
                    "provider": "PubMed",
                    "origin": "web_literature",
                    "external_id": "PMID:7001",
                    "url": "https://pubmed.ncbi.nlm.nih.gov/7001/",
                    "title": "Niclosamide sensitizes pancreatic cancer",
                    "abstract": "Niclosamide inhibits pancreatic cancer progression.",
                    "pub_year": "2025",
                    "pub_types": ["Journal Article"],
                    "_queried_target": "pancreatic cancer",
                    "_scope_terms": [],
                },
                {
                    "provider": "PubMed",
                    "origin": "web_literature",
                    "external_id": "PMID:7002",
                    "url": "https://pubmed.ncbi.nlm.nih.gov/7002/",
                    "title": "Retracted: Niclosamide trial",
                    "abstract": "Niclosamide in pancreatic cancer.",
                    "pub_year": "2021",
                    "pub_types": ["Journal Article", "Retracted Publication"],
                    "_queried_target": "pancreatic cancer",
                    "_scope_terms": [],
                },
            ],
            [],
            {"pubmed": 10},
        )

    monkeypatch.setattr(websupplement, "_fetch_entity_web_records", fake_fetch_mixed)

    out_csv = tmp_path / "fused.csv"
    sidecar_json = tmp_path / "sidecar.json"
    raw_csv = tmp_path / "raw_web.csv"
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "querygraph.py",
            "Niclosamide",
            "-t",
            "pancreatic cancer",
            "--st",
            "Chemical",
            "--tt",
            "Disease",
            "--web-mode",
            "on-sparse",
            "-o",
            str(out_csv),
            "--web-sidecar",
            str(sidecar_json),
            "--web-raw-csv",
            str(raw_csv),
        ],
    )
    querygraph._cli_main()

    fused_df = pd.read_csv(out_csv)
    raw_df = pd.read_csv(raw_csv)
    sidecar_data = json.loads(sidecar_json.read_text(encoding="utf-8"))
    assert len(fused_df) == 1
    assert fused_df.iloc[0]["query.stage"] == "web_supplement"
    assert fused_df.iloc[0]["query.target_query_mode"] == "auto_strict"
    assert len(raw_df) == 2
    assert sidecar_data["filtered_noise_count"] == 1
    assert len(sidecar_data["cards"]) == 2

    # Case 2: 100% noise Web records -> -o is NOT written, but sidecar & raw CSV still capture audit trail
    def fake_fetch_only_noise(source, **kwargs):
        return (
            [
                {
                    "provider": "PubMed",
                    "origin": "web_literature",
                    "external_id": "PMID:7003",
                    "url": "https://pubmed.ncbi.nlm.nih.gov/7003/",
                    "title": "Doxycycline-controlled shRNA in glioblastoma",
                    "abstract": "A doxycycline-controlled shRNA system was used in glioblastoma.",
                    "pub_year": "2024",
                    "pub_types": ["Journal Article"],
                    "_queried_target": "glioblastoma",
                    "_scope_terms": [],
                }
            ],
            [],
            {"pubmed": 8},
        )

    monkeypatch.setattr(websupplement, "_fetch_entity_web_records", fake_fetch_only_noise)
    out_noise_csv = tmp_path / "fused_noise_only.csv"
    sidecar_noise = tmp_path / "sidecar_noise.json"
    raw_noise_csv = tmp_path / "raw_noise.csv"
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "querygraph.py",
            "Doxycycline",
            "-t",
            "glioblastoma",
            "--st",
            "Chemical",
            "--tt",
            "Disease",
            "--web-mode",
            "always",
            "-o",
            str(out_noise_csv),
            "--web-sidecar",
            str(sidecar_noise),
            "--web-raw-csv",
            str(raw_noise_csv),
        ],
    )
    querygraph._cli_main()

    assert not out_noise_csv.exists()
    assert len(pd.read_csv(raw_noise_csv)) == 1
    assert json.loads(sidecar_noise.read_text(encoding="utf-8"))["filtered_noise_count"] == 1


def test_kg_lookup_callbacks_fallback_on_cypher_404(monkeypatch):
    import entity_align
    import querygraph

    calls = []

    class Resp404:
        status_code = 404

        def raise_for_status(self):
            import requests

            raise requests.HTTPError("404 Not Found", response=self)

    class RespRel:
        def raise_for_status(self):
            return None

        def json(self):
            return {
                "success": True,
                "data": {
                    "columns": [
                        "path.0.id",
                        "path.0.name",
                        "path.0.type",
                        "path.2.id",
                        "path.2.name",
                        "path.2.type",
                    ],
                    "rows": [["GENE:3091", "HIF1A", "Gene", "DOID:4905", "pancreatic cancer", "Disease"]],
                },
            }

    def fake_post(url, payload):
        calls.append((url, payload))
        if url.endswith("/v1/cypher"):
            return Resp404()
        return RespRel()

    monkeypatch.setattr(querygraph, "_post_api", fake_post)
    hits = entity_align.batch_lookup_kg_entities(
        ["HIF1A"],
        entity_type_hint="Gene",
        cypher_fn=querygraph.query_cypher,
        relation_fn=querygraph._query_relation_single_batch,
        cache={},
    )

    assert hits["HIF1A"] == {"id": "GENE:3091", "name": "HIF1A", "type": "Gene"}
    assert any(u.endswith("/v1/cypher") for u, _ in calls)
    assert any(u.endswith("/v1/relation") for u, _ in calls)


def test_shortest_web_mode_explicit_on_sparse_vs_omitted_dry_run():
    base_cmd = [
        sys.executable,
        str(SCRIPTS / "querygraph.py"),
        "Niclosamide",
        "-t",
        "pancreatic cancer",
        "--st",
        "Chemical",
        "--tt",
        "Disease",
        "--shortest",
        "--dry-run-plan",
    ]
    omitted_res = subprocess.run(
        base_cmd,
        cwd=str(ROOT),
        env=_subprocess_env(),
        text=True,
        check=True,
        capture_output=True,
    )
    omitted_plan = json.loads(omitted_res.stdout)
    assert omitted_plan["web_supplement"]["web_mode"] == "off"

    explicit_res = subprocess.run(
        base_cmd[:-1] + ["--web-mode", "on-sparse", "--dry-run-plan"],
        cwd=str(ROOT),
        env=_subprocess_env(),
        text=True,
        check=True,
        capture_output=True,
    )
    explicit_plan = json.loads(explicit_res.stdout)
    assert explicit_plan["web_supplement"]["web_mode"] == "on-sparse"


def test_web_target_entities_deduplicated_in_fallback_and_shortest(monkeypatch):
    import pandas as pd
    import querygraph

    fallback_web_calls = []
    monkeypatch.setattr(querygraph, "query_relation", lambda **kwargs: pd.DataFrame())

    def fake_supplement(**kwargs):
        fallback_web_calls.append(kwargs)
        return kwargs["kg_df"].copy(), {"web_mode": kwargs["web_mode"], "web_triggered": True, "web_rows_added": 0}

    monkeypatch.setattr(querygraph, "supplement_kg_results", fake_supplement)

    querygraph.query_relation_with_fallback(
        source_entity_set=["niclosamide", "Niclosamide"],
        target_entity_set=["pancreatic cancer", "Pancreatic cancer"],
        source_entity_type="Chemical",
        target_entity_type="Disease",
        web_mode="on-sparse",
        return_diagnostics=True,
    )
    assert fallback_web_calls[0]["source_entities"] == ["niclosamide"]
    assert fallback_web_calls[0]["target_entities"] == ["pancreatic cancer"]

    # CLI --shortest --web-mode on-sparse also honors web_mode and deduplicates case-expanded targets
    shortest_web_calls = []
    monkeypatch.setattr(querygraph, "query_shortest_path_api", lambda **kwargs: pd.DataFrame())
    monkeypatch.setattr(
        querygraph,
        "supplement_kg_results",
        lambda **kwargs: shortest_web_calls.append(kwargs)
        or (kwargs["kg_df"].copy(), {"web_mode": kwargs["web_mode"], "web_triggered": True, "web_rows_added": 0}),
    )
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "querygraph.py",
            "niclosamide,Niclosamide",
            "-t",
            "pancreatic cancer,Pancreatic cancer",
            "--st",
            "Chemical",
            "--tt",
            "Disease",
            "--shortest",
            "--web-mode",
            "on-sparse",
        ],
    )
    querygraph._cli_main()
    assert len(shortest_web_calls) == 1
    assert shortest_web_calls[0]["web_mode"] == "on-sparse"
    assert shortest_web_calls[0]["source_entities"] == ["niclosamide"]
    assert shortest_web_calls[0]["target_entities"] == ["pancreatic cancer"]


def test_query_relation_with_fallback_preserves_raw_web_rows_attr(monkeypatch):
    import pandas as pd
    import querygraph

    monkeypatch.setattr(querygraph, "query_relation", lambda **kwargs: pd.DataFrame())

    raw_rows = [{"path.0.id": "WEB_ENTITY:Chemical:niclosamide", "path.0.name": "niclosamide"}]

    def fake_supplement(**kwargs):
        df = pd.DataFrame(
            [
                {
                    "path.0.id": "WEB_ENTITY:Chemical:niclosamide",
                    "path.0.name": "niclosamide",
                    "path.0.type": "Chemical",
                    "path.1.relation": "co_mentioned",
                    "path.1.info_source": "['WebSearch:PubMed']",
                    "path.1.info_source_length": 1,
                    "path.1.relation_confidence": 0.7,
                    "path.1.condition": "2024",
                    "path.1.original_relation": "niclosamide in pancreatic cancer",
                    "path.2.id": "WEB_ENTITY:Disease:pancreatic_cancer",
                    "path.2.name": "pancreatic cancer",
                    "path.2.type": "Disease",
                    "query.stage": "web_supplement",
                }
            ]
        )
        df.attrs["raw_web_rows"] = list(raw_rows)
        return df, {
            "web_mode": kwargs["web_mode"],
            "web_triggered": True,
            "web_rows_added": 1,
            "raw_web_rows": list(raw_rows),
        }

    monkeypatch.setattr(querygraph, "supplement_kg_results", fake_supplement)

    res_df, diag = querygraph.query_relation_with_fallback(
        source_entity_set=["niclosamide"],
        target_entity_set=["pancreatic cancer"],
        source_entity_type="Chemical",
        target_entity_type="Disease",
        web_mode="always",
        return_diagnostics=True,
    )
    assert "raw_web_df" not in res_df.attrs
    assert res_df.attrs.get("raw_web_rows") == raw_rows
    assert len(str(res_df)) > 0
    assert len(repr(res_df)) > 0
    assert len(pd.concat([res_df, res_df], ignore_index=True)) == 2
    assert diag["web_supplement"]["raw_web_rows"] == raw_rows


def test_extract_entities_preserves_single_comma_ontology_labels_and_splits_lists():
    assert _extract_entities_from_text("Diabetes Mellitus, Type 2") == ["Diabetes Mellitus, Type 2"]
    assert _extract_entities_from_text("CD4-positive, alpha-beta T cell") == ["CD4-positive, alpha-beta T cell"]
    assert _extract_entities_from_text("CD14-positive, CD16-negative classical monocyte") == [
        "CD14-positive, CD16-negative classical monocyte"
    ]
    assert _extract_entities_from_text("Carcinoma, Pancreatic") == ["Carcinoma, Pancreatic"]
    assert _extract_entities_from_text("Arthritis, Rheumatoid") == ["Arthritis, Rheumatoid"]
    # True comma-separated lists still split cleanly
    assert _extract_entities_from_text("colorectal cancer, pancreatic cancer") == [
        "colorectal cancer",
        "pancreatic cancer",
    ]
    assert _extract_entities_from_text("TP53, EGFR, KRAS") == ["TP53", "EGFR", "KRAS"]


def test_query_relation_multibatch_dedup_handles_unhashable_list_columns(monkeypatch):
    import pandas as pd
    import querygraph

    row_shared = {
        "path.0.id": "NCBI:7157",
        "path.0.name": "TP53",
        "path.1.relation": "causally_related_to",
        "path.1.info_source": ["ClinVar"],
        "path.1.condition": ["Undef"],
        "path.2.id": "MONDO:0018875",
        "path.2.name": "Li-Fraumeni syndrome",
    }
    row_unique = {
        "path.0.id": "NCBI:672",
        "path.0.name": "BRCA1",
        "path.1.relation": "causally_related_to",
        "path.1.info_source": ["OMIM"],
        "path.1.condition": ["Undef"],
        "path.2.id": "MONDO:0003582",
        "path.2.name": "hereditary breast ovarian cancer syndrome",
    }

    def fake_single_batch(**kwargs):
        src = kwargs["source_entity_set"][0]
        if src == "TP53":
            return pd.DataFrame([row_shared])
        return pd.DataFrame([row_shared, row_unique])

    monkeypatch.setattr(querygraph, "_query_relation_single_batch", fake_single_batch)

    out = querygraph.query_relation(
        source_entity_set=["TP53", "BRCA1"],
        source_entity_type="Gene",
        target_entity_type="Disease",
        relation="causally_related_to",
        batch_size=1,
    )
    assert len(out) == 2
    assert set(out["path.2.id"]) == {"MONDO:0018875", "MONDO:0003582"}




