import json
import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "scripts"
sys.path.insert(0, str(SCRIPTS))

from kgpolicy import (
    DEFAULT_CATALOG,
    KNOWN_KG_RELATIONS,
    STRONG_CURATED_RELATIONS,
    WEAK_TRACE_RELATIONS,
    canonicalize_info_source,
    canonicalize_info_sources,
    expand_info_source_filter,
    normalize_query_info_sources,
    resolve_relation_aliases,
    select_kg_policy,
    source_quality_tier,
    source_quality_weight,
)


def _subprocess_env():
    env = os.environ.copy()
    existing = env.get("PYTHONPATH")
    env["PYTHONPATH"] = str(SCRIPTS) if not existing else str(SCRIPTS) + os.pathsep + existing
    env.setdefault("PYTHONIOENCODING", "utf-8")
    return env


def test_drug_policy_routes_to_curated_sources():
    policy = select_kg_policy(
        question="Which drugs target upregulated macrophage genes?",
        source_type="Gene",
        target_type="Chemical",
        kg_policy="auto",
    )
    assert policy["use_kg"] is True
    assert policy["intent"] == "drug_target_or_repositioning"
    assert "DrugBank" in policy["primary_info_sources"]
    assert "pharmaco_effect_on" in policy["relations"]
    assert policy["hops"] == 1


def test_auto_policy_does_not_guess_for_vague_gene_query():
    policy = select_kg_policy(
        question="TP53 neighbors",
        source_type="Gene",
        kg_policy="auto",
    )
    assert policy["intent"] == "ambiguous"
    assert policy["kg_policy"] == "manual_required"
    assert policy["info_sources"] == []
    assert policy["broad_query"] is True


def test_relation_aliases_resolve_to_known_kg_relations():
    resolved, unknown, aliases = resolve_relation_aliases("marker_of,regulate,associated_with")
    assert "produce" in resolved
    assert "regulated" in resolved
    assert "associated_with" not in resolved
    assert "marker_of" not in resolved
    assert "regulate" not in resolved
    assert aliases["marker_of"] == ["produce"]
    assert aliases["associated_with"] == []
    assert unknown == []


def test_associated_with_is_dropped():
    resolved, unknown, aliases = resolve_relation_aliases("associated_with")
    assert resolved == []
    assert aliases["associated_with"] == []
    assert unknown == []


def test_no_relation_is_blocked():
    resolved, unknown, aliases = resolve_relation_aliases("no_relation")
    assert resolved == []
    assert aliases == {}
    assert unknown == []


def test_known_relations_include_supplementary_table_schema_terms():
    assert "chemical_relation" in KNOWN_KG_RELATIONS
    resolved, unknown, aliases = resolve_relation_aliases("chemical_relation")
    assert resolved == ["chemical_relation"]
    assert aliases == {}
    assert unknown == []


def test_schema_declares_evidence_boundary_relation_sets():
    assert "pharmaco_effect_on" in STRONG_CURATED_RELATIONS
    assert "causally_related_to" in STRONG_CURATED_RELATIONS
    assert "co_mentioned" in WEAK_TRACE_RELATIONS
    assert "mentioned" in WEAK_TRACE_RELATIONS
    assert "no_relation" in WEAK_TRACE_RELATIONS
    assert "no_relation" not in STRONG_CURATED_RELATIONS


def test_default_policy_catalog_matches_reference_json():
    reference = json.loads((ROOT / "references" / "kg_source_policy.json").read_text(encoding="utf-8"))
    assert DEFAULT_CATALOG == reference


def test_policy_export_default_matches_reference_json(tmp_path):
    output = tmp_path / "kg_source_policy.json"
    subprocess.run(
        [
            sys.executable,
            str(SCRIPTS / "kgpolicy.py"),
            "export-default",
            "-o",
            str(output),
        ],
        cwd=str(ROOT),
        env=_subprocess_env(),
        text=True,
        check=True,
        capture_output=True,
    )
    exported = json.loads(output.read_text(encoding="utf-8"))
    reference = json.loads((ROOT / "references" / "kg_source_policy.json").read_text(encoding="utf-8"))
    assert exported == reference


def test_querygraph_dry_run_uses_policy_without_api(tmp_path):
    genes = tmp_path / "genes.txt"
    genes.write_text("GeneA\nGeneB\n", encoding="utf-8")
    result = subprocess.run(
        [
            sys.executable,
            str(SCRIPTS / "querygraph.py"),
            "-i",
            str(genes),
            "--st",
            "Gene",
            "--tt",
            "Chemical",
            "--kg-policy",
            "auto",
            "--dry-run-plan",
        ],
        cwd=str(ROOT),
        env=_subprocess_env(),
        text=True,
        check=True,
        capture_output=True,
    )
    plan = json.loads(result.stdout)
    assert "--info-source" in plan["command"]
    assert "DrugBank" in plan["info_sources"]
    assert "pharmaco_effect_on" in plan["relations"]


def test_querygraph_question_defaults_to_auto_policy():
    result = subprocess.run(
        [
            sys.executable,
            str(SCRIPTS / "querygraph.py"),
            "TP53",
            "--st",
            "Gene",
            "--tt",
            "Chemical",
            "--question",
            "which drugs target TP53",
            "--dry-run-plan",
        ],
        cwd=str(ROOT),
        env=_subprocess_env(),
        text=True,
        check=True,
        capture_output=True,
    )
    plan = json.loads(result.stdout)
    assert "DrugBank" in plan["info_sources"]
    assert plan["policy"]["kg_policy"] == "auto"


def test_querygraph_manual_relation_alias_is_resolved():
    result = subprocess.run(
        [
            sys.executable,
            str(SCRIPTS / "querygraph.py"),
            "GeneA",
            "--st",
            "Gene",
            "--tt",
            "Cell",
            "-r",
            "marker_of",
            "--dry-run-plan",
        ],
        cwd=str(ROOT),
        env=_subprocess_env(),
        text=True,
        check=True,
        capture_output=True,
    )
    plan = json.loads(result.stdout)
    assert plan["relations"] == ["produce"]


def test_querygraph_dry_run_drops_associated_with_and_softens_natural_language_target():
    result = subprocess.run(
        [
            sys.executable,
            str(SCRIPTS / "querygraph.py"),
            "colorectal cancer",
            "--st",
            "Disease",
            "--target",
            "consensus molecular subtype",
            "--tt",
            "Disease",
            "-r",
            "associated_with",
            "--dry-run-plan",
        ],
        cwd=str(ROOT),
        env=_subprocess_env(),
        text=True,
        check=True,
        capture_output=True,
    )
    plan = json.loads(result.stdout)
    assert plan["target_query_mode"] == "auto_soft"
    assert plan["target_entities_for_query_preview"] == []
    assert plan["relations"] in (None, [])
    assert plan["policy"]["relation_aliases"]["associated_with"] == []
    assert plan["recommended_action"] == "query_kg"
    assert plan["fallback_enabled"] is True
    assert [stage["stage"] for stage in plan["fallback_stages"]] == ["initial"]


def test_querygraph_dry_run_shows_fallback_stage_plan_for_hard_target():
    result = subprocess.run(
        [
            sys.executable,
            str(SCRIPTS / "querygraph.py"),
            "DrugA",
            "--st",
            "Chemical",
            "--target",
            "DiseaseX",
            "--target-mode",
            "strict",
            "--tt",
            "Disease",
            "-r",
            "pharmaco_effect_on",
            "--dry-run-plan",
        ],
        cwd=str(ROOT),
        env=_subprocess_env(),
        text=True,
        check=True,
        capture_output=True,
    )
    plan = json.loads(result.stdout)
    assert [stage["stage"] for stage in plan["fallback_stages"]] == [
        "initial",
        "fallback_no_relation",
        "fallback_relax_target_type",
        "fallback_drop_target",
        "fallback_drop_target_no_relation",
    ]


def test_querygraph_api_payload_uses_live_info_source_key(monkeypatch):
    import querygraph

    captured = {}

    class DummyResponse:
        def raise_for_status(self):
            return None

        def json(self):
            return {"success": True, "data": {"rows": [], "columns": ["path.1.info_source"]}}

    def fake_post_api(url, payload):
        captured.update(payload)
        return DummyResponse()

    monkeypatch.setattr(querygraph, "_post_api", fake_post_api)
    querygraph._query_relation_single_batch(
        ["TP53"],
        relation=["pharmaco_effect_on"],
        source_entity_type="Gene",
        target_entity_type="Chemical",
        relation_info_source=["DrugBank"],
        limit_number=1,
    )
    # Live FastAPI /v1/relation contract uses relation_info_source (scripts/querygraph.py:943, references/kg_data_sources.md:13).
    assert captured["relation_info_source"] == ["DrugBank"]
    assert "info_source" not in captured


def test_query_relation_drops_associated_with_before_api(monkeypatch):
    import querygraph

    captured = {}

    def fake_single_batch(**kwargs):
        captured.update(kwargs)
        return querygraph.pd.DataFrame()

    monkeypatch.setattr(querygraph, "_query_relation_single_batch", fake_single_batch)
    querygraph.query_relation(
        source_entity_set=["colorectal cancer"],
        target_entity_set=["consensus molecular subtype"],
        relation="associated_with",
        source_entity_type="Disease",
        target_entity_type="Disease",
        limit_number=1,
    )
    assert captured["relation"] is None


def test_query_relation_with_fallback_selects_first_nonempty_stage(monkeypatch):
    import querygraph

    calls = []

    def fake_query_relation(**kwargs):
        calls.append(kwargs)
        if kwargs["target_entity_set"] is None and kwargs["relation"] == ["pharmaco_effect_on"]:
            return querygraph.pd.DataFrame([
                {
                    "path.0.name": "DrugA",
                    "path.0.type": "Chemical",
                    "path.1.relation": "pharmaco_effect_on",
                    "path.2.name": "DiseaseX",
                    "path.2.type": "Disease",
                }
            ])
        return querygraph.pd.DataFrame()

    monkeypatch.setattr(querygraph, "query_relation", fake_query_relation)
    df, diagnostics = querygraph.query_relation_with_fallback(
        source_entity_set=["DrugA"],
        target_entity_set=["DiseaseX"],
        relation="pharmaco_effect_on",
        source_entity_type="Chemical",
        target_entity_type="Disease",
        target_mode="strict",
        return_diagnostics=True,
    )
    assert not df.empty
    assert diagnostics["selected_stage"] == "fallback_drop_target"
    assert diagnostics["fallback_drop_target_nonempty"] is True
    assert [call["target_entity_set"] for call in calls] == [
        ["DiseaseX"],
        ["DiseaseX"],
        ["DiseaseX"],
        None,
    ]


def test_query_relation_with_fallback_can_wait_for_candidate_eligible(monkeypatch):
    import querygraph

    calls = []

    def fake_query_relation(**kwargs):
        calls.append(kwargs)
        if (
            kwargs["target_entity_set"] == ["DiseaseX"]
            and kwargs["relation"] == ["pharmaco_effect_on"]
            and kwargs["target_entity_type"] == "Disease"
        ):
            return querygraph.pd.DataFrame([
                {
                    "path.0.name": "DrugA",
                    "path.0.type": "Chemical",
                    "path.1.relation": "co_mentioned",
                    "path.2.name": "DiseaseX",
                    "path.2.type": "Disease",
                }
            ])
        if kwargs["target_entity_set"] is None and kwargs["relation"] == ["pharmaco_effect_on"]:
            return querygraph.pd.DataFrame([
                {
                    "path.0.name": "DrugA",
                    "path.0.type": "Chemical",
                    "path.1.relation": "pharmaco_effect_on",
                    "path.2.name": "DiseaseX",
                    "path.2.type": "Disease",
                }
            ])
        return querygraph.pd.DataFrame()

    def candidate_evaluator(df):
        return "pharmaco_effect_on" in set(df["path.1.relation"].astype(str))

    monkeypatch.setattr(querygraph, "query_relation", fake_query_relation)
    df, diagnostics = querygraph.query_relation_with_fallback(
        source_entity_set=["DrugA"],
        target_entity_set=["DiseaseX"],
        relation="pharmaco_effect_on",
        source_entity_type="Chemical",
        target_entity_type="Disease",
        target_mode="strict",
        stop_condition="candidate_eligible",
        candidate_evaluator=candidate_evaluator,
        return_diagnostics=True,
    )
    assert len(df) == 2
    assert diagnostics["stopped_by"] == "candidate_eligible"
    assert diagnostics["selected_stage"] == "fallback_drop_target"
    assert diagnostics["selected_nonempty_stages"] == ["initial", "fallback_drop_target"]
    assert [call["target_entity_set"] for call in calls] == [
        ["DiseaseX"],
        ["DiseaseX"],
        ["DiseaseX"],
        None,
    ]


def test_querygraph_blocks_unscoped_broad_query(tmp_path):
    genes = tmp_path / "genes.txt"
    genes.write_text("GeneA\n", encoding="utf-8")
    result = subprocess.run(
        [
            sys.executable,
            str(SCRIPTS / "querygraph.py"),
            "-i",
            str(genes),
            "--st",
            "Gene",
            "--dry-run-plan",
        ],
        cwd=str(ROOT),
        env=_subprocess_env(),
        text=True,
        capture_output=True,
    )
    assert result.returncode != 0
    assert "Broad KG neighbor query" in result.stderr


def test_querygraph_dry_run_strips_utf8_bom(tmp_path):
    genes = tmp_path / "genes_bom.txt"
    genes.write_text("GeneA\nGeneB\n", encoding="utf-8-sig")
    result = subprocess.run(
        [
            sys.executable,
            str(SCRIPTS / "querygraph.py"),
            "-i",
            str(genes),
            "--st",
            "Gene",
            "--tt",
            "Chemical",
            "--kg-policy",
            "auto",
            "--dry-run-plan",
        ],
        cwd=str(ROOT),
        env=_subprocess_env(),
        text=True,
        check=True,
        capture_output=True,
    )
    plan = json.loads(result.stdout)
    assert plan["source_entities_preview"][0] == "GeneA"


def test_drug_workflow_commands_merge_before_reasoning(tmp_path):
    genes = tmp_path / "genes.txt"
    genes.write_text("TP53\nEGFR\n", encoding="utf-8")
    out_dir = tmp_path / "wf_drug"
    subprocess.run(
        [
            sys.executable,
            str(SCRIPTS / "workflow.py"),
            "drug",
            "--genes",
            str(genes),
            "--kg-policy",
            "auto",
            "--question",
            "find drugs for these genes",
            "-o",
            str(out_dir),
        ],
        cwd=str(ROOT),
        env=_subprocess_env(),
        text=True,
        check=True,
        capture_output=True,
    )
    commands = (out_dir / "commands.ps1").read_text(encoding="utf-8")
    assert "brick plan merge-csv" in commands
    assert commands.index("brick plan merge-csv") < commands.index("brick reason normalize")


def test_celltype_workflow_uses_produce_relation(tmp_path):
    marker_dir = tmp_path / "markers"
    marker_dir.mkdir()
    (marker_dir / "cluster_0.txt").write_text("GeneA\nGeneB\n", encoding="utf-8")
    out_dir = tmp_path / "wf_celltype"
    subprocess.run(
        [
            sys.executable,
            str(SCRIPTS / "workflow.py"),
            "celltype",
            "--marker-dir",
            str(marker_dir),
            "--kg-policy",
            "auto",
            "-o",
            str(out_dir),
        ],
        cwd=str(ROOT),
        env=_subprocess_env(),
        text=True,
        check=True,
        capture_output=True,
    )
    commands = (out_dir / "commands.ps1").read_text(encoding="utf-8")
    assert "-r produce" in commands
    assert "marker_of" not in commands


def test_enrichment_workflow_lets_policy_choose_relations(tmp_path):
    genes = tmp_path / "genes.txt"
    genes.write_text("TP53\nEGFR\n", encoding="utf-8")
    out_dir = tmp_path / "wf_enrich"
    subprocess.run(
        [
            sys.executable,
            str(SCRIPTS / "workflow.py"),
            "enrichment",
            "--genes",
            str(genes),
            "--target-types",
            "Chemical,Disease",
            "--kg-policy",
            "auto",
            "-o",
            str(out_dir),
        ],
        cwd=str(ROOT),
        env=_subprocess_env(),
        text=True,
        check=True,
        capture_output=True,
    )
    commands = (out_dir / "commands.ps1").read_text(encoding="utf-8")
    assert "brick plan merge-csv" in commands
    assert commands.index("brick plan merge-csv") < commands.index("brick reason normalize")
    assert "pharmaco_effect_on,interact_with,regulated" in commands
    assert "causally_related_to,disease_relation,participate_in" in commands
    assert "marker_of" not in commands


def test_auto_policy_prioritizes_drug_intent_for_chemical_queries():
    for kwargs in [
        {"question": None, "source_type": "Chemical", "target_type": "Disease"},
        {
            "question": "Does Niclosamide treat disease phenotype or symptom?",
            "source_type": "Chemical",
            "target_type": "Disease",
        },
        {"question": None, "source_type": "Chemical", "target_type": "Phenotype"},
        {"question": None, "source_type": "Chemical", "target_type": "Protein"},
        {"question": "Does Niclosamide regulate STAT3?", "source_type": "Chemical", "target_type": "Gene"},
        {"question": None, "source_type": "Disease", "target_type": "Chemical"},
    ]:
        policy = select_kg_policy(kg_policy="auto", **kwargs)
        assert policy["intent"] == "drug_target_or_repositioning"
        for src in ("ClinicalTrials", "ClinicalTrails", "CLINICALTRAILS", "REPODB", "DrugBank", "DrugCentral"):
            assert src in policy["primary_info_sources"]

    chem_open = select_kg_policy(source_type="Chemical", target_type=None, kg_policy="auto")
    assert chem_open["intent"] == "drug_target_or_repositioning"
    assert chem_open["target_type"] is None
    assert chem_open["broad_query"] is False

    gene_disease = select_kg_policy(source_type="Gene", target_type="Disease", kg_policy="auto")
    assert gene_disease["intent"] == "disease_gene_or_variant"

    explicit_task = select_kg_policy(
        source_type="Chemical",
        target_type="Disease",
        task="disease",
        kg_policy="auto",
    )
    assert explicit_task["intent"] == "disease_gene_or_variant"


def test_querygraph_dry_run_chemical_disease_auto_policy():
    result = subprocess.run(
        [
            sys.executable,
            str(SCRIPTS / "querygraph.py"),
            "Niclosamide",
            "--st",
            "Chemical",
            "--tt",
            "Disease",
            "--kg-policy",
            "auto",
            "--dry-run-plan",
        ],
        cwd=str(ROOT),
        env=_subprocess_env(),
        text=True,
        check=True,
        capture_output=True,
    )
    plan = json.loads(result.stdout)
    assert plan["policy"]["intent"] == "drug_target_or_repositioning"
    assert "pharmaco_effect_on" in plan["relations"]
    for src in ("ClinicalTrials", "ClinicalTrails", "CLINICALTRAILS", "REPODB"):
        assert src in plan["info_sources"]


def test_expand_info_source_filter_preserves_case_distinct_aliases(monkeypatch):
    import querygraph

    dc_list = expand_info_source_filter(["DrugCentral", "DRUGCENTRAL"])
    assert "DrugCentral" in dc_list
    assert "DRUGCENTRAL" in dc_list

    dc_single = expand_info_source_filter("DrugCentral")
    assert "DrugCentral" in dc_single
    assert "DRUGCENTRAL" in dc_single

    ct_list = expand_info_source_filter(["ClinicalTrials", "ClinicalTrails", "CLINICALTRAILS"])
    for expected in ("ClinicalTrials", "ClinicalTrails", "CLINICALTRAILS", "CLINICALTRIALS", "ClinicalTrials.gov"):
        assert expected in ct_list

    assert "REPODB" in expand_info_source_filter("REPODB")

    intact_list = expand_info_source_filter(["IntAct", "INTACT"])
    assert "IntAct" in intact_list
    assert "INTACT" in intact_list

    for single_intact in ("IntAct", "INTACT"):
        expanded_intact = expand_info_source_filter(single_intact)
        assert "IntAct" in expanded_intact
        assert "INTACT" in expanded_intact

    captured = {}

    class DummyResponse:
        def raise_for_status(self):
            return None

        def json(self):
            return {"success": True, "data": {"rows": [], "columns": []}}

    def fake_post_api(url, payload):
        captured.update(payload)
        return DummyResponse()

    monkeypatch.setattr(querygraph, "_post_api", fake_post_api)
    querygraph.query_relation(
        source_entity_set=["Niclosamide"],
        source_entity_type="Chemical",
        relation_info_source=["DrugCentral", "DRUGCENTRAL", "ClinicalTrials"],
        limit_number=1,
    )
    for expected in ("DrugCentral", "DRUGCENTRAL", "ClinicalTrials", "ClinicalTrails", "CLINICALTRAILS"):
        assert expected in captured["relation_info_source"]


def test_canonicalize_and_tier_clinical_and_drug_sources_case_insensitive():
    for raw_ct in (
        "CLINICALTRAILS:NCT01234567",
        "CLINICALTRIALS:NCT01234567",
        "clinicaltrails:nct99",
        "['ClinicalTrials', 'ClinicalTrails', 'CLINICALTRAILS:NCT1']",
    ):
        assert canonicalize_info_source(raw_ct) == "ClinicalTrials"

    for raw_dc in ("DRUGCENTRAL", "drugcentral", "['DrugCentral', 'DRUGCENTRAL']"):
        assert canonicalize_info_source(raw_dc) == "DrugCentral"

    for raw_repodb in ("REPODB", "repodb", "repoDB"):
        assert canonicalize_info_source(raw_repodb) == "REPODB"

    assert canonicalize_info_source("WebSearch:ClinicalTrials") == "WebSearch:ClinicalTrials"

    minimal_catalog = {
        "source_quality_tiers": {
            "curated_clinical": ["ClinicalTrials", "DrugCentral", "REPODB"],
            "web_literature": ["WebSearch:ClinicalTrials"],
        }
    }
    for token in (
        "['CLINICALTRAILS:NCT01234567']",
        "CLINICALTRIALS:NCT999",
        "DRUGCENTRAL",
        "drugcentral",
        "REPODB",
        "repodb",
    ):
        assert source_quality_tier(token) == "curated_clinical"
        assert source_quality_weight(token) == 1.0
        assert source_quality_tier(token, catalog=minimal_catalog) == "curated_clinical"

    assert source_quality_tier("['WebSearch:ClinicalTrials']") == "web_literature"


def test_chemical_auto_routing_dominates_disease_keyword_saturation():
    policy = select_kg_policy(
        question="disease phenotype variant mutation causal pathogenic symptom gwas",
        source_type="Chemical",
        target_type="Disease",
        kg_policy="auto",
    )
    assert policy["intent"] == "drug_target_or_repositioning"

    explicit_task = select_kg_policy(
        question="disease phenotype variant mutation causal pathogenic symptom gwas",
        source_type="Chemical",
        target_type="Disease",
        task="disease",
        kg_policy="auto",
    )
    assert explicit_task["intent"] == "disease_gene_or_variant"

    gene_disease = select_kg_policy(
        question="disease phenotype variant mutation",
        source_type="Gene",
        target_type="Disease",
        kg_policy="auto",
    )
    assert gene_disease["intent"] == "disease_gene_or_variant"


def test_select_kg_policy_preserves_case_distinct_info_sources():
    policy_str = select_kg_policy(
        source_type="Protein",
        target_type="Protein",
        info_source="IntAct,INTACT",
        kg_policy="auto",
    )
    assert policy_str["info_sources"] == ["IntAct", "INTACT"]

    policy_list = select_kg_policy(
        source_type="Protein",
        target_type="Protein",
        info_source=["IntAct", "INTACT"],
        kg_policy="auto",
    )
    assert policy_list["info_sources"] == ["IntAct", "INTACT"]

    policy_dc = select_kg_policy(
        source_type="Chemical",
        target_type="Disease",
        info_source=["DrugCentral", "drugcentral"],
        kg_policy="auto",
    )
    assert policy_dc["info_sources"] == ["DrugCentral"]


def test_canonicalize_info_sources_collapses_case_variants_without_breaking_raw_policy_filters():
    assert canonicalize_info_sources(["DrugBank", "drugbank"]) == ["DrugBank"]
    assert canonicalize_info_sources(["drugbank", "DrugBank"]) == ["DrugBank"]
    assert canonicalize_info_sources(["DrugCentral", "drugcentral"]) == ["DrugCentral"]
    assert canonicalize_info_sources(["DrugCentral", "DRUGCENTRAL"]) == ["DrugCentral"]
    assert canonicalize_info_sources(["IntAct", "INTACT"]) == ["IntAct"]
    assert canonicalize_info_sources(["ClinicalTrials", "ClinicalTrails", "CLINICALTRAILS"]) == ["ClinicalTrials"]
    assert canonicalize_info_sources(["TRRUST", "trrust"]) == ["TRRUST"]
    assert canonicalize_info_sources(["CustomSrc", "customsrc"]) == ["CustomSrc"]

    assert normalize_query_info_sources(["IntAct", "INTACT"]) == ["IntAct", "INTACT"]
    assert normalize_query_info_sources(["DrugCentral", "DRUGCENTRAL"]) == ["DrugCentral", "DRUGCENTRAL"]
    assert normalize_query_info_sources(["DrugBank", "drugbank"]) == ["DrugBank"]
    assert normalize_query_info_sources(["CustomSrc", "customsrc"]) == ["CustomSrc"]

    assert (
        select_kg_policy(
            source_type="Protein",
            target_type="Protein",
            info_source="IntAct,INTACT",
            kg_policy="auto",
        )["info_sources"]
        == ["IntAct", "INTACT"]
    )
    assert (
        select_kg_policy(
            source_type="Protein",
            target_type="Protein",
            info_source=["IntAct", "INTACT"],
            kg_policy="auto",
        )["info_sources"]
        == ["IntAct", "INTACT"]
    )
    assert (
        select_kg_policy(
            source_type="Chemical",
            target_type="Disease",
            info_source=["DrugCentral", "drugcentral"],
            kg_policy="auto",
        )["info_sources"]
        == ["DrugCentral"]
    )
    assert (
        select_kg_policy(
            source_type="Chemical",
            target_type="Disease",
            info_source=["DrugBank", "drugbank"],
            kg_policy="auto",
        )["info_sources"]
        == ["DrugBank"]
    )
    assert (
        select_kg_policy(
            source_type="Chemical",
            target_type="Disease",
            info_source=["drugbank"],
            kg_policy="auto",
        )["info_sources"]
        == ["DrugBank"]
    )


def test_mutation_protein_change_does_not_route_to_ppi():
    q = "What is the protein change in this mutation: ENSMUSG00000020181.18_Nav3.chr10.109824664.G.C ?"
    for st, tt in [
        ("Mutation", "Protein"),
        ("Gene", "Protein"),
        (None, "Protein"),
        ("Mutation", None),
    ]:
        policy = select_kg_policy(
            question=q,
            source_type=st,
            target_type=tt,
            kg_policy="auto",
        )
        assert policy["intent"] == "disease_gene_or_variant"
        assert policy["intent"] != "ppi_or_protein_complex"
        assert policy["intent_confidence"] >= 0.25
        assert "BioGRID" not in policy["primary_info_sources"]
        assert "IntAct" not in policy["primary_info_sources"]
        assert not any(
            "biogrid" in src.casefold() or "intact" in src.casefold()
            for src in policy["primary_info_sources"]
        )
        assert any("Ensembl VEP" in w and "Mutalyzer" in w for w in policy["warnings"])


def test_regular_ppi_queries_still_route_to_ppi():
    p1 = select_kg_policy(
        question="EGFR interaction partners",
        source_type="Protein",
        target_type="Protein",
        kg_policy="auto",
    )
    p2 = select_kg_policy(
        question="TP53 binding proteins",
        source_type=None,
        target_type="Protein",
        kg_policy="auto",
    )
    assert p1["intent"] == "ppi_or_protein_complex"
    assert p2["intent"] == "ppi_or_protein_complex"

