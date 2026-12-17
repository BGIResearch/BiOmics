import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "scripts"
if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))

import entity_align


@pytest.fixture(autouse=True)
def _clear_lookup_cache():
    entity_align.clear_kg_lookup_cache()
    yield
    entity_align.clear_kg_lookup_cache()


def test_canonical_slug_unicode_greek_punctuation_and_length_cap():
    assert entity_align.canonical_slug("Café TNF-α / β-catenin (γ, κ, μg)") == "cafe_tnf_alpha_beta_catenin_gamma_kappa_mug"
    assert entity_align.canonical_slug("") == "unknown"
    assert entity_align.canonical_slug("   ") == "unknown"
    assert entity_align.canonical_slug(None) == "unknown"

    non_ascii_only = entity_align.canonical_slug("胰腺癌")
    assert non_ascii_only.startswith("entity_")
    assert len(non_ascii_only) == len("entity_") + 8
    assert non_ascii_only == entity_align.canonical_slug("胰腺癌")

    prefix = "a" * 60
    long_a = prefix + "_alpha_variant"
    long_b = prefix + "_beta_variant"
    slug_a = entity_align.canonical_slug(long_a)
    slug_b = entity_align.canonical_slug(long_b)
    assert len(slug_a) <= 60
    assert len(slug_b) <= 60
    assert slug_a != slug_b
    assert slug_a == entity_align.canonical_slug(long_a)


def test_make_web_entity_id_canonical_types_and_convergence():
    expected_types = [
        "Gene",
        "Protein",
        "Chemical",
        "Disease",
        "Phenotype",
        "Pathway",
        "Cell",
        "Tissue",
        "Process",
        "Function",
        "Mutation",
        "Species",
        "Other",
        "Cell_Component",
        "Stage",
    ]
    for etype in expected_types:
        wid = entity_align.make_web_entity_id(etype.lower(), "Test Entity")
        assert wid == f"WEB_ENTITY:{etype}:test_entity"

    assert entity_align.make_web_entity_id("drug", "Niclosamide") == "WEB_ENTITY:Chemical:niclosamide"
    assert entity_align.make_web_entity_id("compound", "Metformin") == "WEB_ENTITY:Chemical:metformin"
    assert entity_align.make_web_entity_id("unmapped_type", "Alpha") == "WEB_ENTITY:Other:alpha"

    assert (
        entity_align.make_web_entity_id("Protein", "HIF-1α")
        == entity_align.make_web_entity_id("protein", "HIF-1alpha")
        == "WEB_ENTITY:Protein:hif_1alpha"
    )


def test_normalize_entity_key_and_entity_match_variants():
    assert entity_align.normalize_entity_key("HIF-1α") == "hif 1alpha"
    assert entity_align.normalize_entity_key("HIF-1alpha") == "hif 1alpha"

    t_cells = entity_align.entity_match_variants("T-cells")
    t_cell = entity_align.entity_match_variants("T cell")
    assert set(t_cells) & set(t_cell)
    assert "t cell" in t_cells
    assert "tcell" in t_cells
    assert "t cells" in t_cell

    macro = entity_align.entity_match_variants("macrophages")
    assert "macrophage" in macro

    ab = entity_align.entity_match_variants("antibodies")
    assert "antibody" in ab

    mesh_variants = entity_align.entity_match_variants("Carcinoma, Pancreatic")
    plain_variants = entity_align.entity_match_variants("pancreatic carcinoma")
    assert "pancreatic carcinoma" in mesh_variants
    assert "carcinoma pancreatic" in plain_variants

    dm_variants = entity_align.entity_match_variants("Diabetes Mellitus, Type 2")
    assert "type 2 diabetes mellitus" in dm_variants

    # All-caps gene symbol must not be singular-stemmed by dropping trailing 's'
    kras_variants = entity_align.entity_match_variants("KRAS")
    assert kras_variants == ["kras"]

    # Possessive apostrophe-s normalization ("Alzheimer's disease" <-> "alzheimer disease")
    ad_poss = set(entity_align.entity_match_variants("Alzheimer's disease"))
    ad_plain = set(entity_align.entity_match_variants("alzheimer disease"))
    assert ad_poss & ad_plain
    pd_curly = set(entity_align.entity_match_variants("Parkinson’s disease"))
    pd_plain = set(entity_align.entity_match_variants("parkinson disease"))
    assert pd_curly & pd_plain


def test_collect_kg_node_index_all_hops_and_priority():
    df = pd.DataFrame([
        {
            "path.0.id": "WEB_ENTITY:Chemical:niclosamide",
            "path.0.name": "niclosamide",
            "path.0.type": "Chemical",
            "path.2.id": "GENE:7157",
            "path.2.name": "TP53",
            "path.2.type": "Gene",
            "path.4.id": "GO:0006915",
            "path.4.name": "apoptotic process",
            "path.4.type": "Process",
            "path.6.id": "DOID:1793",
            "path.6.name": "Carcinoma, Pancreatic",
            "path.6.type": "Disease",
        },
        {
            "path.0.id": "CHEBI:34886",
            "path.0.name": "Niclosamide",
            "path.0.type": "Chemical",
            "path.2.id": None,
            "path.2.name": float("nan"),
            "path.2.type": "Gene",
            "path.4.id": "DOID:9999",
            "path.4.name": "pancreatic carcinomas",
            "path.4.type": "Disease",
            "path.6.id": "",
            "path.6.name": "EmptyIdNode",
            "path.6.type": "Other",
        },
    ])

    idx = entity_align.collect_kg_node_index(df)
    assert idx["niclosamide"]["id"] == "CHEBI:34886"
    assert idx["tp53"]["id"] == "GENE:7157"
    assert idx["apoptotic process"]["id"] == "GO:0006915"
    # Primary exact key "pancreatic carcinoma" from DOID:1793 (via MeSH inversion) vs DOID:9999 (primary "pancreatic carcinomas")
    assert idx["pancreatic carcinomas"]["id"] == "DOID:9999"
    assert idx["carcinoma pancreatic"]["id"] == "DOID:1793"
    assert "emptyidnode" not in idx


def test_is_noise_evidence_row():
    assert entity_align.is_noise_evidence_row({"path.1.condition": "evidence; [RETRACTED]"}) is True
    assert entity_align.is_noise_evidence_row({"path.3.condition": "[reagent_inducible_system]; Tet-On"}) is True
    assert entity_align.is_noise_evidence_row({"condition": "Dox inducible [REAGENT_INDUCIBLE_SYSTEM]"}) is True
    assert entity_align.is_noise_evidence_row({"cautions": ["RETRACTED"]}) is True
    assert entity_align.is_noise_evidence_row({"cautions": "['REAGENT_INDUCIBLE_SYSTEM']"}) is True
    assert entity_align.is_noise_evidence_row(pd.Series({"path.1.condition": "[retracted]"})) is True

    assert entity_align.is_noise_evidence_row({"path.1.condition": "polarity=negative; [FAILED_ENDPOINT]"}) is False
    assert entity_align.is_noise_evidence_row({"condition": "Curated clinical observation"}) is False
    assert entity_align.is_noise_evidence_row(None) is False


def test_is_negative_polarity_row():
    assert entity_align.is_negative_polarity_row({"evidence.polarity": "negative"}) is True
    assert entity_align.is_negative_polarity_row({"evidence_polarity": "NEGATIVE"}) is True
    assert entity_align.is_negative_polarity_row({"polarity": "negative"}) is True
    assert entity_align.is_negative_polarity_row({"path.1.condition": "clinical; polarity=negative"}) is True
    assert entity_align.is_negative_polarity_row({"condition": "Phase II [TRIAL_TERMINATED]"}) is True

    for marker in entity_align.NEGATIVE_CAUTION_MARKERS:
        assert entity_align.is_negative_polarity_row({"condition": f"[{marker}]"}) is True
        assert entity_align.is_negative_polarity_row({"cautions": [marker]}) is True

    assert entity_align.is_negative_polarity_row({"evidence.polarity": "positive", "condition": "supports"}) is False
    # [RETRACTED]-only noise row without polarity=negative must return False
    assert entity_align.is_negative_polarity_row({"path.1.condition": "[RETRACTED]", "cautions": ["RETRACTED"]}) is False
    assert entity_align.is_negative_polarity_row(None) is False


def test_expand_case_variants():
    assert entity_align.expand_case_variants(["niclosamide", "Niclosamide"], "Chemical") == [
        "niclosamide",
        "Niclosamide",
    ]
    assert entity_align.expand_case_variants(["doxycycline"], "Chemical") == [
        "doxycycline",
        "Doxycycline",
    ]
    assert entity_align.expand_case_variants(["Pancreatic cancer"], "Disease") == [
        "Pancreatic cancer",
        "pancreatic cancer",
    ]
    for noun_type in ("Cell", "Phenotype", "Tissue", "Process", "Pathway", "Function"):
        expanded = entity_align.expand_case_variants(["macrophage"], noun_type)
        assert expanded == ["macrophage", "Macrophage"]

    # Sensitive types and unknown/None type must NOT expand
    for sensitive_type in ("Gene", "Protein", "Mutation", "Species", None, "Other"):
        assert entity_align.expand_case_variants(["TP53", "Tp53"], sensitive_type) == ["TP53", "Tp53"]

    # All-caps symbols, ontology IDs, rsIDs, and HGVS tokens must NOT expand
    protected = [
        "TP53",
        "EGFR",
        "DMSO",
        "DOID:4905",
        "GO:0008150",
        "CHEMBL25",
        "rs7756992 A G",
        "NC_000010.11:g.112988738=",
    ]
    assert entity_align.expand_case_variants(protected, "Chemical") == protected


def test_merge_case_equivalent_nodes():
    df = pd.DataFrame([
        {
            "path.0.id": "WEB_ENTITY:Chemical:niclosamide",
            "path.0.name": "niclosamide",
            "path.0.type": "Chemical",
            "path.1.relation": "pharmaco_effect_on",
            "path.1.info_source": "DrugBank",
            "path.2.id": "DOID:1793",
            "path.2.name": "pancreatic cancer",
            "path.2.type": "Disease",
            "path.4.id": "GENE:7157",
            "path.4.name": "TP53",
            "path.4.type": "Gene",
            "path.6.id": "PROT:P46531",
            "path.6.name": "SHH",
            "path.6.type": "Protein",
        },
        {
            "path.0.id": "CHEBI:34886",
            "path.0.name": "Niclosamide",
            "path.0.type": "Chemical",
            "path.1.relation": "pharmaco_effect_on",
            "path.1.info_source": "DrugBank",
            "path.2.id": "WEB_ENTITY:Disease:pancreatic_cancer",
            "path.2.name": "Pancreatic cancer",
            "path.2.type": "Disease",
            "path.4.id": "GENE:22059",
            "path.4.name": "Tp53",
            "path.4.type": "Gene",
            "path.6.id": "PROT:Q62226",
            "path.6.name": "Shh",
            "path.6.type": "Protein",
        },
        {
            "path.0.id": "CHEBI:34886",
            "path.0.name": "Niclosamide",
            "path.0.type": "Chemical",
            "path.1.relation": "pharmaco_effect_on",
            "path.1.info_source": "DrugCentral",
            "path.2.id": "DOID:1793",
            "path.2.name": "Pancreatic cancer",
            "path.2.type": "Disease",
            "path.4.id": "GENE:7157",
            "path.4.name": "TP53",
            "path.4.type": "Gene",
            "path.6.id": "PROT:P46531",
            "path.6.name": "SHH",
            "path.6.type": "Protein",
        },
        {
            "path.0.id": "WEB_ENTITY:Chemical:niclosamide",
            "path.0.name": "niclosamide",
            "path.0.type": "Chemical",
            "path.1.relation": "pharmaco_effect_on",
            "path.1.info_source": "DrugBank",
            "path.2.id": "DOID:1793",
            "path.2.name": "pancreatic cancer",
            "path.2.type": "Disease",
            "path.4.id": "GENE:7157",
            "path.4.name": "TP53",
            "path.4.type": "Gene",
            "path.6.id": "PROT:P46531",
            "path.6.name": "SHH",
            "path.6.type": "Protein",
        },
    ])

    merged = entity_align.merge_case_equivalent_nodes(df)
    # Row 0 and Row 3 collapse into a single deduplicated row, while Row 1 (Tp53/Shh) and Row 2 (DrugCentral) stay distinct
    assert len(merged) == 3
    assert set(merged["path.0.id"]) == {"CHEBI:34886"}
    assert set(merged["path.0.name"]) == {"Niclosamide"}
    assert set(merged["path.2.id"]) == {"DOID:1793"}
    assert list(merged["path.4.name"]) == ["TP53", "Tp53", "TP53"]
    assert list(merged["path.6.name"]) == ["SHH", "Shh", "SHH"]


def test_batch_lookup_kg_entities_cypher_and_relation_fallback_and_cache():
    cypher_calls = []

    def fake_cypher(cypher, parameters=None):
        cypher_calls.append((cypher, parameters))
        return pd.DataFrame([
            {"n.id": "GENE:6774", "n.name": "STAT3", "labels(n)": ["Gene"]},
            {"n.id": "DOID:1793", "n.name": "Pancreatic carcinoma", "labels(n)": ["Disease"]},
        ])

    res1 = entity_align.batch_lookup_kg_entities(
        ["STAT3", "Carcinoma, Pancreatic", "UnmappedX"],
        cypher_fn=fake_cypher,
    )
    assert res1["STAT3"]["id"] == "GENE:6774"
    assert res1["Carcinoma, Pancreatic"]["id"] == "DOID:1793"
    assert "UnmappedX" not in res1
    assert len(cypher_calls) == 1

    # Repeat lookup hits in-run cache without calling cypher_fn again
    res2 = entity_align.batch_lookup_kg_entities(
        ["STAT3", "UnmappedX"],
        cypher_fn=fake_cypher,
    )
    assert res2["STAT3"]["id"] == "GENE:6774"
    assert len(cypher_calls) == 1

    # Fallback to per-entity /v1/relation with limit_number=1 when cypher raises 404
    entity_align.clear_kg_lookup_cache()
    relation_calls = []

    def failing_cypher(cypher, parameters=None):
        raise RuntimeError("404 Client Error: Not Found for url /v1/cypher")

    def fake_relation(**kwargs):
        relation_calls.append(kwargs)
        assert kwargs["limit_number"] == 1
        src_probe = kwargs["source_entity_set"]
        if "Niclosamide" in src_probe:
            return pd.DataFrame([
                {
                    "path.0.id": "CHEBI:34886",
                    "path.0.name": "Niclosamide",
                    "path.0.type": "Chemical",
                }
            ])
        if "Doxycycline" in src_probe:
            return pd.DataFrame([
                {
                    "path.0.id": "CHEBI:50845",
                    "path.0.name": "Doxycycline",
                    "path.0.type": "Chemical",
                }
            ])
        return pd.DataFrame()

    res3 = entity_align.batch_lookup_kg_entities(
        ["niclosamide", "doxycycline"],
        entity_type_hint="Chemical",
        cypher_fn=failing_cypher,
        relation_fn=fake_relation,
    )
    assert res3["niclosamide"]["id"] == "CHEBI:34886"
    assert res3["doxycycline"]["id"] == "CHEBI:50845"
    assert len(relation_calls) == 2

    # Cached hits should prevent subsequent relation_fn calls even across casing for Chemical
    res4 = entity_align.batch_lookup_kg_entities(
        ["Niclosamide"],
        entity_type_hint="Chemical",
        cypher_fn=failing_cypher,
        relation_fn=fake_relation,
    )
    assert res4["Niclosamide"]["id"] == "CHEBI:34886"
    assert len(relation_calls) == 2

    # Transient relation_fn errors degrade gracefully without crashing
    def broken_relation(**kwargs):
        raise RuntimeError("503 Service Unavailable")

    res5 = entity_align.batch_lookup_kg_entities(
        ["NewCompound"],
        entity_type_hint="Chemical",
        cypher_fn=failing_cypher,
        relation_fn=broken_relation,
    )
    assert res5 == {}


def test_batch_lookup_cypher_lower_names_greek_hyphen_comma_and_tier_b_dedupe():
    def cypher_strict_lower(cypher, parameters=None):
        kg = pd.DataFrame([
            {"id": "GENE:3091", "name": "HIF-1alpha", "labels": ["Gene"]},
            {"id": "CL:0000084", "name": "T-cells", "labels": ["Cell"]},
            {"id": "DOID:1793", "name": "Carcinoma, Pancreatic", "labels": ["Disease"]},
            {"id": "DOID:9119", "name": "Leukemia, Myeloid, Acute", "labels": ["Disease"]},
            {"id": "DOID:9352", "name": "Diabetes Mellitus, Type 2", "labels": ["Disease"]},
        ])
        return kg[
            kg["name"].isin(parameters["names"])
            | kg["name"].str.lower().isin(parameters["lower_names"])
        ]

    res = entity_align.batch_lookup_kg_entities(
        ["HIF-1α", "T cell", "pancreatic carcinoma", "Acute Myeloid Leukemia", "Type 2 Diabetes Mellitus"],
        cypher_fn=cypher_strict_lower,
    )
    assert res["HIF-1α"]["id"] == "GENE:3091"
    assert res["T cell"]["id"] == "CL:0000084"
    assert res["pancreatic carcinoma"]["id"] == "DOID:1793"
    assert res["Acute Myeloid Leukemia"]["id"] == "DOID:9119"
    assert res["Type 2 Diabetes Mellitus"]["id"] == "DOID:9352"

    # Tier B deduplicates case-equivalent Chemical names before calling relation_fn
    entity_align.clear_kg_lookup_cache()
    relation_calls = []

    def failing_cypher(cypher, parameters=None):
        raise RuntimeError("404")

    def fake_relation(**kwargs):
        relation_calls.append(kwargs)
        return pd.DataFrame([
            {
                "path.0.id": "CHEBI:34886",
                "path.0.name": "Niclosamide",
                "path.0.type": "Chemical",
            }
        ])

    res_dedupe = entity_align.batch_lookup_kg_entities(
        ["niclosamide", "Niclosamide"],
        entity_type_hint="Chemical",
        cypher_fn=failing_cypher,
        relation_fn=fake_relation,
    )
    assert len(relation_calls) == 1
    assert res_dedupe["niclosamide"]["id"] == "CHEBI:34886"
    assert res_dedupe["Niclosamide"]["id"] == "CHEBI:34886"


def test_merge_case_equivalent_nodes_other_symbol_guard_canonical_type_and_evidence_keys():
    # "Other"-typed symbol-like nodes must NOT merge across case, while ordinary phrases do
    df_other = pd.DataFrame([
        {"path.0.id": "1", "path.0.name": "TP53", "path.0.type": "Other"},
        {"path.0.id": "2", "path.0.name": "Tp53", "path.0.type": "Other"},
        {"path.0.id": "3", "path.0.name": "SHH", "path.0.type": "Other"},
        {"path.0.id": "4", "path.0.name": "Shh", "path.0.type": "Other"},
        {"path.0.id": "5", "path.0.name": "ARHGAP11A", "path.0.type": "Other"},
        {"path.0.id": "6", "path.0.name": "Arhgap11a", "path.0.type": "Other"},
        {"path.0.id": "7", "path.0.name": "NK CELL", "path.0.type": "Other"},
        {"path.0.id": "8", "path.0.name": "NK cell", "path.0.type": "Other"},
        {"path.0.id": "WEB_ENTITY:Other:pancreatic_cancer", "path.0.name": "pancreatic cancer", "path.0.type": "Other"},
        {"path.0.id": "DOID:1793", "path.0.name": "Pancreatic cancer", "path.0.type": "Other"},
    ])
    merged_other = entity_align.merge_case_equivalent_nodes(df_other)
    assert len(merged_other) == 8
    assert set(merged_other["path.0.name"]) == {
        "TP53",
        "Tp53",
        "SHH",
        "Shh",
        "ARHGAP11A",
        "Arhgap11a",
        "NK CELL",
        "Pancreatic cancer",
    }

    # Canonicalize unified type ("drug" + "Chemical" -> "Chemical") and preserve distinct empty-URL evidence rows
    df_ev = pd.DataFrame([
        {
            "path.0.id": "CHEBI:34886",
            "path.0.name": "Niclosamide",
            "path.0.type": "drug",
            "path.1.relation": "pharmaco_effect_on",
            "path.2.id": "DOID:1793",
            "path.2.name": "pancreatic cancer",
            "path.2.type": "Disease",
            "evidence.origin": "pubmed",
            "evidence.url": "",
            "evidence.pub_year": "2020",
            "evidence.pmid": "11111",
            "evidence.snippet": "Snippet A",
            "query.stage": "web_supplement",
        },
        {
            "path.0.id": "WEB_ENTITY:Chemical:niclosamide",
            "path.0.name": "niclosamide",
            "path.0.type": "Chemical",
            "path.1.relation": "pharmaco_effect_on",
            "path.2.id": "DOID:1793",
            "path.2.name": "Pancreatic cancer",
            "path.2.type": "Disease",
            "evidence.origin": "pubmed",
            "evidence.url": "",
            "evidence.pub_year": "2024",
            "evidence.pmid": "22222",
            "evidence.snippet": "Snippet B",
            "query.stage": "web_bridge",
        },
        {
            "path.0.id": "CHEBI:34886",
            "path.0.name": "Niclosamide",
            "path.0.type": "Chemical",
            "path.1.relation": "pharmaco_effect_on",
            "path.2.id": "DOID:1793",
            "path.2.name": "Pancreatic cancer",
            "path.2.type": "Disease",
            "evidence.origin": "pubmed",
            "evidence.url": "",
            "evidence.pub_year": "2020",
            "evidence.pmid": "11111",
            "evidence.snippet": "Snippet C",
            "query.stage": "web_supplement",
        },
    ])
    merged_ev = entity_align.merge_case_equivalent_nodes(df_ev)
    assert len(merged_ev) == 3
    assert set(merged_ev["path.0.type"]) == {"Chemical"}
    assert set(merged_ev["path.0.id"]) == {"CHEBI:34886"}


def test_expand_case_variants_protects_protein_hgvs_and_gt_rsid():
    protected = [
        "rs7756992 T>C",
        "rs7756992 A/G",
        "rs7756992 -/A",
        "rs7756992-A",
        "rs7756992(A;G)",
        "p.V600E",
        "p.Gly12Asp",
        "p.R175H",
        "p.(Val600Glu)",
        "p.(V600E)",
        "c.123A>G",
        "c.(123A>G)",
        "NC_000010.11:g.112988738=",
    ]
    assert entity_align.expand_case_variants(protected, "Disease") == protected
    # Normal organism/disease name with space or without space after period is still expandable
    assert entity_align.expand_case_variants(["C. difficile"], "Disease") == ["C. difficile", "c. difficile"]
    assert entity_align.expand_case_variants(["C.albicans"], "Disease") == ["C.albicans", "c.albicans"]


def test_cautions_ndarray_whitespace_polarity_and_multicomma_mesh():
    assert entity_align.is_noise_evidence_row({"cautions": np.array(["RETRACTED", "FAILED_ENDPOINT"])}) is True
    assert entity_align.is_negative_polarity_row({"cautions": np.array(["RETRACTED", "FAILED_ENDPOINT"])}) is True
    assert entity_align.is_negative_polarity_row({"path.1.condition": "clinical; polarity = negative"}) is True
    assert entity_align.is_negative_polarity_row({"condition": "positive assay on antagonistic enzyme"}) is False
    assert entity_align.is_negative_polarity_row({"condition": "NON-ANTAGONISTIC assay"}) is False
    assert entity_align.is_negative_polarity_row({"condition": "NO ANTAGONISTIC effect"}) is False
    assert entity_align.is_negative_polarity_row({"condition": "Phase II [ANTAGONISTIC]"}) is True
    assert entity_align.is_negative_polarity_row({"condition": "clinical; ANTAGONISTIC"}) is True

    aml_mesh = entity_align.entity_match_variants("Leukemia, Myeloid, Acute")
    aml_plain = entity_align.entity_match_variants("Acute Myeloid Leukemia")
    assert "acute myeloid leukemia" in aml_mesh
    assert set(aml_mesh) & set(aml_plain)
