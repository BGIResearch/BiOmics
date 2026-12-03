import math
import sys
import unittest
from pathlib import Path
from unittest.mock import patch

import pandas as pd
import requests


ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "scripts"
sys.path.insert(0, str(SCRIPTS))

import rankgraph


def query_frame():
    return pd.DataFrame(
        {
            "path.0.id": ["S1", "S2", "S3"],
            "path.0.name": ["SOURCE1", "SOURCE2", "SOURCE3"],
            "path.0.type": ["SourceType"] * 3,
            "path.1.relation": ["related_to"] * 3,
            "path.2.id": ["T1", "T1", "T2"],
            "path.2.name": ["Target One", "Target One", "Target Two"],
            "path.2.type": ["TargetType"] * 3,
        }
    )


def reverse_rows(include_second=True):
    rows = [
        {
            "path.0.id": "T1",
            "path.0.name": "Target One",
            "path.1.relation": "related_to",
            "path.1.info_source": ["E1"],
            "path.2.id": "B1",
            "path.2.name": "Background One",
        },
        {
            "path.0.id": "T1",
            "path.0.name": "Target One",
            "path.1.relation": "related_to",
            "path.1.info_source": ["E2"],
            "path.2.id": "B2",
            "path.2.name": "Background Two",
        },
        {
            "path.0.id": "T1",
            "path.0.name": "Target One",
            "path.1.relation": "related_to",
            "path.1.info_source": ["E3"],
            "path.2.id": "B3",
            "path.2.name": "Background Three",
        },
    ]
    rows.append(dict(rows[0]))  # exact transport duplicate; must count once
    if include_second:
        rows.append(
            {
                "path.0.id": "T2",
                "path.0.name": "Target Two",
                "path.1.relation": "related_to",
                "path.1.info_source": ["E4"],
                "path.2.id": "B4",
                "path.2.name": "Background Four",
            }
        )
    return pd.DataFrame(rows)


class RelationBackgroundTests(unittest.TestCase):
    def test_query_subset_degraded_is_local_and_explicitly_labeled(self):
        with (
            patch.object(
                rankgraph,
                "query_cypher",
                side_effect=AssertionError("degraded mode must not call Cypher"),
            ),
            patch.object(
                rankgraph,
                "_query_relation_single_batch",
                side_effect=AssertionError("degraded mode must not call live relation API"),
            ),
        ):
            result = rankgraph.enrich(
                query_frame(),
                background_method="query_subset_degraded",
            )

        by_id = result.set_index("path.2.id")
        self.assertEqual(int(by_id.loc["T1", "path.2.background_count"]), 2)
        self.assertEqual(int(by_id.loc["T2", "path.2.background_count"]), 1)
        self.assertTrue(
            result["path.2.background_method"]
            .eq("query_subset_degraded_not_kg_wide")
            .all()
        )
        self.assertTrue(
            result["path.2.enrichment_status"]
            .eq("degraded_query_subset_not_kg_wide")
            .all()
        )
        self.assertTrue(
            result["path.2.enrich_fdr_status"]
            .eq("degraded_query_subset_all_targets")
            .all()
        )

    def test_kg_wide_targets_are_queried_individually(self):
        calls = []

        def fake_relation(**kwargs):
            calls.append(kwargs)
            self.assertEqual(len(kwargs["source_entity_set"]), 1)
            target_id = kwargs["source_entity_set"][0]
            target_name = "Target One" if target_id == "T1" else "Target Two"
            background_count = 2 if target_id == "T1" else 1
            return pd.DataFrame(
                [
                    {
                        "path.0.id": target_id,
                        "path.0.name": target_name,
                        "path.1.relation": "related_to",
                        "path.2.id": f"B-{target_id}-{index}",
                        "path.2.name": f"Background {index}",
                    }
                    for index in range(background_count)
                ]
            )

        with patch.object(rankgraph, "_query_relation_single_batch", side_effect=fake_relation):
            result = rankgraph.enrich(
                query_frame(),
                background_method="relation",
                relation_batch_size=10,
                relation_workers=1,
                relation_retries=0,
            )

        self.assertEqual(len(calls), 2)
        self.assertEqual([call["source_entity_set"] for call in calls], [["T1"], ["T2"]])
        self.assertTrue(all(call["limit_number"] == 10001 for call in calls))
        self.assertTrue(
            result["path.2.background_method"]
            .str.startswith("relation_id_target_relations_kg_wide")
            .all()
        )

    def test_each_target_uses_only_its_observed_relation_signature(self):
        frame = pd.DataFrame(
            {
                "path.0.id": ["S1", "S2"],
                "path.0.name": ["SOURCE1", "SOURCE2"],
                "path.0.type": ["SourceType", "SourceType"],
                "path.1.relation": ["relation_a", "relation_b"],
                "path.2.id": ["T1", "T2"],
                "path.2.name": ["Target One", "Target Two"],
                "path.2.type": ["TargetType", "TargetType"],
            }
        )
        calls = []

        def fake_relation(**kwargs):
            calls.append(kwargs)
            target_id = kwargs["source_entity_set"][0]
            target_name = "Target One" if target_id == "T1" else "Target Two"
            background_id = "B1" if target_id == "T1" else "B2"
            return pd.DataFrame(
                [
                    {
                        "path.0.id": target_id,
                        "path.0.name": target_name,
                        "path.1.relation": kwargs["relation"][0],
                        "path.2.id": background_id,
                        "path.2.name": "Background",
                    }
                ]
            )

        with patch.object(rankgraph, "_query_relation_single_batch", side_effect=fake_relation):
            result = rankgraph.enrich(
                frame,
                background_method="relation",
                relation_batch_size=10,
                relation_workers=1,
            )

        self.assertEqual(len(calls), 2)
        by_target = {call["source_entity_set"][0]: call["relation"] for call in calls}
        self.assertEqual(by_target, {"T1": ("relation_a",), "T2": ("relation_b",)})
        self.assertTrue(
            result["path.2.background_method"]
            .str.startswith("relation_id_target_relations")
            .all()
        )

    def test_transient_timeout_is_retried_and_audited(self):
        timeout = requests.Timeout("temporary KG timeout")

        calls = []

        def fake_relation(**kwargs):
            calls.append(kwargs)
            if len(calls) == 1:
                raise timeout
            target_id = kwargs["source_entity_set"][0]
            background_count = 2 if target_id == "T1" else 1
            return pd.DataFrame(
                [
                    {
                        "path.0.id": target_id,
                        "path.0.name": "Target One" if target_id == "T1" else "Target Two",
                        "path.1.relation": "related_to",
                        "path.2.id": f"B-{target_id}-{index}",
                        "path.2.name": f"Background {index}",
                    }
                    for index in range(background_count)
                ]
            )

        with (
            patch.object(
                rankgraph,
                "_query_relation_single_batch",
                side_effect=fake_relation,
            ) as relation_call,
            patch.object(rankgraph.time, "sleep"),
        ):
            result = rankgraph.enrich(
                query_frame(),
                background_method="relation",
                relation_batch_size=10,
                relation_workers=1,
                relation_retries=1,
            )

        self.assertEqual(relation_call.call_count, 3)
        by_id = result.set_index("path.2.id")
        self.assertIn("transport_retry_1", by_id.loc["T1", "path.2.background_method"])
        self.assertNotIn("transport_retry_1", by_id.loc["T2", "path.2.background_method"])

    def test_nontransient_http_error_is_not_retried(self):
        response = requests.Response()
        response.status_code = 400
        invalid_request = requests.HTTPError(response=response)
        with patch.object(
            rankgraph,
            "_query_relation_single_batch",
            side_effect=invalid_request,
        ) as relation_call:
            with self.assertRaises(requests.HTTPError):
                rankgraph.enrich(
                    query_frame(),
                    background_method="relation",
                    relation_batch_size=10,
                    relation_workers=1,
                    relation_retries=2,
                )

        self.assertEqual(relation_call.call_count, 1)

    def test_same_label_targets_remain_separate_by_stable_id(self):
        frame = pd.DataFrame(
            {
                "path.0.id": ["S1", "S2"],
                "path.0.name": ["SOURCE1", "SOURCE2"],
                "path.0.type": ["SourceType", "SourceType"],
                "path.1.relation": ["related_to", "related_to"],
                "path.2.id": ["T1", "T2"],
                "path.2.name": ["Shared Label", "Shared Label"],
                "path.2.type": ["TargetType", "TargetType"],
            }
        )
        with patch.object(
            rankgraph,
            "_query_relation_single_batch",
            return_value=reverse_rows(include_second=True),
        ):
            result = rankgraph.enrich(
                frame,
                background_method="relation",
                relation_batch_size=10,
                relation_workers=1,
            )

        self.assertEqual(set(result["path.2.id"]), {"T1", "T2"})
        self.assertEqual(len(result), 2)

    def test_exact_bound_screen_skips_targets_that_cannot_pass(self):
        calls = []

        def fake_relation(**kwargs):
            calls.append(kwargs)
            return reverse_rows(include_second=False)

        with patch.object(rankgraph, "_query_relation_single_batch", side_effect=fake_relation):
            result = rankgraph.enrich(
                query_frame(),
                background_method="relation",
                pvalue_cutoff=1e-4,
                relation_batch_size=10,
                relation_workers=1,
            )

        by_id = result.set_index("path.2.id")
        self.assertEqual(len(calls), 1)
        self.assertEqual(calls[0]["source_entity_set"], ["T1"])
        self.assertEqual(int(by_id.loc["T1", "path.2.background_count"]), 3)
        self.assertEqual(by_id.loc["T1", "path.2.enrichment_status"], "exact")
        self.assertTrue(math.isnan(by_id.loc["T2", "path.2.enrich_pvalue"]))
        self.assertEqual(
            by_id.loc["T2", "path.2.enrichment_status"],
            "screened_exact_bound",
        )
        self.assertEqual(
            by_id.loc["T2", "path.2.background_method"],
            "not_queried_exact_bound",
        )

    def test_kg_wide_failure_bound_has_no_pseudo_pvalue(self):
        frame = query_frame().loc[lambda value: value["path.2.id"] == "T1"]
        source_n = frame["path.0.id"].nunique()
        threshold = rankgraph._background_failure_threshold(2, source_n, 1e-4)
        calls = []

        def fake_relation(**kwargs):
            calls.append(kwargs)
            return pd.DataFrame(
                [
                    {
                        "path.0.id": "T1",
                        "path.0.name": "Target One",
                        "path.1.relation": "related_to",
                        "path.2.id": f"B{i}",
                        "path.2.name": f"Background {i}",
                    }
                    for i in range(threshold)
                ]
            )

        with patch.object(rankgraph, "_query_relation_single_batch", side_effect=fake_relation):
            result = rankgraph.enrich(
                frame,
                background_method="relation",
                pvalue_cutoff=1e-4,
                relation_workers=1,
            )

        row = result.iloc[0]
        self.assertEqual(calls[0]["limit_number"], threshold)
        self.assertEqual(row["path.2.enrichment_status"], "screened_kg_wide_failure_bound")
        self.assertTrue(math.isnan(row["path.2.enrich_pvalue"]))

    def test_server_cap_is_excluded_as_hub_not_treated_as_exact(self):
        frame = query_frame().loc[lambda value: value["path.2.id"] == "T1"]

        def fake_relation(**kwargs):
            return pd.DataFrame(
                [
                    {
                        "path.0.id": "T1",
                        "path.0.name": "Target One",
                        "path.1.relation": "related_to",
                        "path.2.id": f"B{i}",
                        "path.2.name": f"Background {i}",
                    }
                    for i in range(5)
                ]
            )

        with patch.object(rankgraph, "_query_relation_single_batch", side_effect=fake_relation):
            result = rankgraph.enrich(
                frame,
                background_method="relation",
                pvalue_cutoff=1e-4,
                relation_workers=1,
                relation_server_row_cap=5,
            )

        row = result.iloc[0]
        self.assertEqual(row["path.2.enrichment_status"], "excluded_kg_wide_saturated_hub")
        self.assertTrue(math.isnan(row["path.2.enrich_pvalue"]))
        self.assertIn("server_cap_5", row["path.2.background_method"])

    def test_auto_falls_back_only_for_missing_cypher_endpoint(self):
        response = requests.Response()
        response.status_code = 404
        missing_endpoint = requests.HTTPError(response=response)

        with (
            patch.object(rankgraph, "query_cypher", side_effect=missing_endpoint),
            patch.object(
                rankgraph,
                "_query_relation_single_batch",
                return_value=reverse_rows(include_second=True),
            ),
        ):
            result = rankgraph.enrich(
                query_frame(),
                background_method="auto",
                relation_batch_size=10,
                relation_workers=1,
            )

        by_id = result.set_index("path.2.id")
        self.assertEqual(int(by_id.loc["T1", "path.2.background_count"]), 3)
        self.assertEqual(int(by_id.loc["T2", "path.2.background_count"]), 1)
        self.assertTrue(by_id["path.2.enrich_pvalue"].notna().all())
        self.assertTrue(by_id["path.2.enrich_fdr"].notna().all())

    def test_incomplete_live_background_is_a_hard_failure(self):
        frame = query_frame().loc[lambda value: value["path.2.id"] == "T1"]
        with patch.object(
            rankgraph,
            "_query_relation_single_batch",
            return_value=pd.DataFrame(),
        ):
            with self.assertRaisesRegex(RuntimeError, "background is incomplete"):
                rankgraph.enrich(
                    frame,
                    background_method="relation",
                    relation_batch_size=10,
                    relation_workers=1,
                )


class RankNoiseNegativeAndAlignmentTests(unittest.TestCase):
    def test_rank_filters_noise_rows_retracted_and_reagent(self):
        frame = pd.DataFrame(
            [
                {
                    "path.0.id": "G1",
                    "path.0.name": "TP53",
                    "path.0.type": "Gene",
                    "path.1.relation": "interact_with",
                    "path.1.info_source": "['DrugBank']",
                    "path.1.info_source_length": 1,
                    "path.1.relation_confidence": 0.9,
                    "path.1.condition": "2024",
                    "path.2.id": "D1",
                    "path.2.name": "pancreatic cancer",
                    "path.2.type": "Disease",
                },
                {
                    "path.0.id": "G2",
                    "path.0.name": "KRAS",
                    "path.0.type": "Gene",
                    "path.1.relation": "co_mentioned",
                    "path.1.info_source": "['WebSearch:PubMed']",
                    "path.1.info_source_length": 1,
                    "path.1.relation_confidence": 0.9,
                    "path.1.condition": "[RETRACTED] withdrawn trial",
                    "path.2.id": "D1",
                    "path.2.name": "pancreatic cancer",
                    "path.2.type": "Disease",
                    "evidence.origin": "web_literature",
                },
                {
                    "path.0.id": "G3",
                    "path.0.name": "EGFR",
                    "path.0.type": "Gene",
                    "path.1.relation": "co_mentioned",
                    "path.1.info_source": "['WebSearch:EuropePMC']",
                    "path.1.info_source_length": 1,
                    "path.1.relation_confidence": 0.85,
                    "path.1.condition": "2023",
                    "cautions": "['REAGENT_INDUCIBLE_SYSTEM']",
                    "path.2.id": "D2",
                    "path.2.name": "Noise Only Target",
                    "path.2.type": "Disease",
                    "evidence.origin": "web_literature",
                },
            ]
        )

        ranked = rankgraph.rank(frame)
        self.assertEqual(list(ranked["path.2.id"]), ["D1"])
        self.assertEqual(int(ranked.iloc[0]["path.2.match_count"]), 1)
        self.assertEqual(int(ranked.iloc[0]["path.2.info_source_count"]), 1)
        self.assertEqual(int(ranked.iloc[0]["negative_evidence_count"]), 0)

    def test_rank_excludes_negative_polarity_from_positive_metrics_and_counts_risk(self):
        frame = pd.DataFrame(
            [
                # Positive target T_MIX (1 positive row, 2 negative rows)
                {
                    "path.0.id": "G1",
                    "path.0.name": "TP53",
                    "path.0.type": "Gene",
                    "path.1.relation": "pharmaco_effect_on",
                    "path.1.info_source": "['DrugBank']",
                    "path.1.info_source_length": 2,
                    "path.1.relation_confidence": 0.9,
                    "path.1.condition": "undef",
                    "path.2.id": "D_MIX",
                    "path.2.name": "Mixed Target",
                    "path.2.type": "Disease",
                    "evidence.polarity": "positive",
                },
                {
                    "path.0.id": "G2",
                    "path.0.name": "KRAS",
                    "path.0.type": "Gene",
                    "path.1.relation": "co_mentioned",
                    "path.1.info_source": "['WebSearch:PubMed']",
                    "path.1.info_source_length": 5,
                    "path.1.relation_confidence": 0.95,
                    "path.1.condition": "[polarity=negative] no survival benefit",
                    "path.2.id": "D_MIX",
                    "path.2.name": "Mixed Target",
                    "path.2.type": "Disease",
                    "evidence.polarity": "negative",
                },
                {
                    "path.0.id": "G3",
                    "path.0.name": "BRCA1",
                    "path.0.type": "Gene",
                    "path.1.relation": "co_mentioned",
                    "path.1.info_source": "['WebSearch:ClinicalTrials']",
                    "path.1.info_source_length": 3,
                    "path.1.relation_confidence": 0.95,
                    "path.1.condition": "[FAILED_ENDPOINT]",
                    "path.2.id": "D_MIX",
                    "path.2.name": "Mixed Target",
                    "path.2.type": "Disease",
                    "evidence.polarity": "negative",
                },
                # Negative-only target D_NEG (0 positive rows, 1 negative row)
                {
                    "path.0.id": "G1",
                    "path.0.name": "TP53",
                    "path.0.type": "Gene",
                    "path.1.relation": "co_mentioned",
                    "path.1.info_source": "['WebSearch:PubMed']",
                    "path.1.info_source_length": 4,
                    "path.1.relation_confidence": 0.99,
                    "path.1.condition": "[ANTAGONISTIC]",
                    "path.2.id": "D_NEG",
                    "path.2.name": "Negative Only Target",
                    "path.2.type": "Disease",
                    "evidence.polarity": "negative",
                },
            ]
        )

        ranked = rankgraph.rank(frame)
        self.assertEqual(list(ranked["path.2.id"]), ["D_MIX", "D_NEG"])

        pos_only_ranked = rankgraph.rank(frame.iloc[[0]].copy())
        mix_row = ranked.iloc[0]
        self.assertEqual(int(mix_row["path.2.match_count"]), 1)
        self.assertEqual(int(mix_row["path.2.info_source_count"]), 2)
        self.assertAlmostEqual(
            float(mix_row["path.2.evidence_quality_count"]),
            float(pos_only_ranked.iloc[0]["path.2.evidence_quality_count"]),
            places=6,
        )
        self.assertEqual(int(mix_row["negative_evidence_count"]), 2)

        neg_row = ranked.iloc[1]
        self.assertEqual(int(neg_row["path.2.match_count"]), 0)
        self.assertEqual(int(neg_row["path.2.info_source_count"]), 0)
        self.assertEqual(float(neg_row["path.2.match_probability"]), 0.0)
        self.assertEqual(float(neg_row["path.2.info_source_probability"]), 0.0)
        self.assertEqual(float(neg_row["path.2.evidence_quality_count"]), 0.0)
        self.assertEqual(int(neg_row["negative_evidence_count"]), 1)

    def test_rank_handles_all_negative_all_noise_and_empty_inputs(self):
        all_neg = pd.DataFrame(
            [
                {
                    "path.0.id": "G1",
                    "path.0.name": "TP53",
                    "path.0.type": "Gene",
                    "path.1.relation": "co_mentioned",
                    "path.1.info_source": "['WebSearch:PubMed']",
                    "path.1.info_source_length": 2,
                    "path.1.relation_confidence": 0.9,
                    "path.1.condition": "[polarity=negative]",
                    "path.2.id": "D_NEG",
                    "path.2.name": "Negative Disease",
                    "path.2.type": "Disease",
                    "evidence.polarity": "negative",
                }
            ]
        )
        res_neg = rankgraph.rank(all_neg)
        self.assertEqual(len(res_neg), 1)
        self.assertEqual(int(res_neg.iloc[0]["path.2.match_count"]), 0)
        self.assertEqual(int(res_neg.iloc[0]["path.2.info_source_count"]), 0)
        self.assertEqual(float(res_neg.iloc[0]["path.2.match_probability"]), 0.0)
        self.assertEqual(float(res_neg.iloc[0]["path.2.info_source_probability"]), 0.0)
        self.assertEqual(float(res_neg.iloc[0]["path.2.evidence_quality_count"]), 0.0)
        self.assertEqual(int(res_neg.iloc[0]["negative_evidence_count"]), 1)

        all_noise = all_neg.copy()
        all_noise["path.1.condition"] = "[RETRACTED]"
        all_noise["evidence.polarity"] = "positive"
        res_noise = rankgraph.rank(all_noise)
        self.assertTrue(res_noise.empty)
        self.assertIn("negative_evidence_count", res_noise.columns)
        self.assertIn("path.2.rank_voting", res_noise.columns)

        res_empty = rankgraph.rank(pd.DataFrame())
        self.assertTrue(res_empty.empty)
        self.assertIn("negative_evidence_count", res_empty.columns)

    def test_rank_merges_case_equivalent_non_gene_targets_and_preserves_gene_and_homonyms(self):
        frame = pd.DataFrame(
            [
                {
                    "path.0.id": "G1",
                    "path.0.name": "STAT3",
                    "path.0.type": "Gene",
                    "path.1.relation": "interact_with",
                    "path.1.info_source": "['DrugBank']",
                    "path.1.info_source_length": 1,
                    "path.1.relation_confidence": 0.9,
                    "path.2.id": "CHEMBL1448",
                    "path.2.name": "Niclosamide",
                    "path.2.type": "Chemical",
                },
                {
                    "path.0.id": "G2",
                    "path.0.name": "WNT1",
                    "path.0.type": "Gene",
                    "path.1.relation": "co_mentioned",
                    "path.1.info_source": "['WebSearch:PubMed']",
                    "path.1.info_source_length": 1,
                    "path.1.relation_confidence": 0.8,
                    "path.2.id": "WEB_ENTITY:Chemical:niclosamide",
                    "path.2.name": "niclosamide",
                    "path.2.type": "Chemical",
                },
            ]
        )
        merged_rank = rankgraph.rank(frame, metrics=["match_count"])
        self.assertEqual(len(merged_rank), 1)
        self.assertEqual(merged_rank.iloc[0]["path.2.id"], "CHEMBL1448")
        self.assertEqual(int(merged_rank.iloc[0]["path.2.match_count"]), 2)

        gene_frame = pd.DataFrame(
            [
                {
                    "path.0.id": "D1",
                    "path.0.name": "glioblastoma",
                    "path.0.type": "Disease",
                    "path.1.relation": "associated_with",
                    "path.1.info_source": "['ClinVar']",
                    "path.1.info_source_length": 1,
                    "path.2.id": "GENE:HUMAN:TP53",
                    "path.2.name": "TP53",
                    "path.2.type": "Gene",
                },
                {
                    "path.0.id": "D1",
                    "path.0.name": "glioblastoma",
                    "path.0.type": "Disease",
                    "path.1.relation": "associated_with",
                    "path.1.info_source": "['MGI']",
                    "path.1.info_source_length": 1,
                    "path.2.id": "GENE:MOUSE:Tp53",
                    "path.2.name": "Tp53",
                    "path.2.type": "Gene",
                },
            ]
        )
        gene_rank = rankgraph.rank(gene_frame, metrics=["match_count"])
        self.assertEqual(set(gene_rank["path.2.name"]), {"TP53", "Tp53"})
        self.assertEqual(len(gene_rank), 2)

        homonym_frame = pd.DataFrame(
            [
                {
                    "path.0.id": "G1",
                    "path.0.name": "GENE1",
                    "path.0.type": "Gene",
                    "path.1.relation": "interact_with",
                    "path.1.info_source": "['DrugBank']",
                    "path.1.info_source_length": 1,
                    "path.2.id": "CHEM:1",
                    "path.2.name": "Shared label",
                    "path.2.type": "Chemical",
                },
                {
                    "path.0.id": "G2",
                    "path.0.name": "GENE2",
                    "path.0.type": "Gene",
                    "path.1.relation": "interact_with",
                    "path.1.info_source": "['CHEBI']",
                    "path.1.info_source_length": 1,
                    "path.2.id": "CHEM:2",
                    "path.2.name": "Shared label",
                    "path.2.type": "Chemical",
                },
            ]
        )
        homonym_rank = rankgraph.rank(homonym_frame, metrics=["match_count"])
        self.assertEqual(set(homonym_rank["path.2.id"]), {"CHEM:1", "CHEM:2"})
        self.assertEqual(len(homonym_rank), 2)

    def test_rank_multihop_target_index_with_noise_and_negative(self):
        frame = pd.DataFrame(
            [
                {
                    "path.0.id": "G1",
                    "path.0.name": "GeneA",
                    "path.0.type": "Gene",
                    "path.1.relation": "interact_with",
                    "path.1.info_source": "['BioGRID']",
                    "path.1.info_source_length": 1,
                    "path.1.condition": "2024",
                    "path.2.id": "P1",
                    "path.2.name": "ProteinB",
                    "path.2.type": "Protein",
                    "path.3.relation": "participate_in",
                    "path.3.condition": "2024",
                    "path.4.id": "PW1",
                    "path.4.name": "PathwayPositive",
                    "path.4.type": "Pathway",
                },
                {
                    "path.0.id": "G2",
                    "path.0.name": "GeneB",
                    "path.0.type": "Gene",
                    "path.1.relation": "interact_with",
                    "path.1.info_source": "['WebSearch:PubMed']",
                    "path.1.info_source_length": 1,
                    "path.1.condition": "2024",
                    "path.2.id": "P2",
                    "path.2.name": "ProteinC",
                    "path.2.type": "Protein",
                    "path.3.relation": "participate_in",
                    "path.3.condition": "[polarity=negative]",
                    "path.4.id": "PW1",
                    "path.4.name": "PathwayPositive",
                    "path.4.type": "Pathway",
                },
                {
                    "path.0.id": "G3",
                    "path.0.name": "GeneC",
                    "path.0.type": "Gene",
                    "path.1.relation": "interact_with",
                    "path.1.info_source": "['WebSearch:PubMed']",
                    "path.1.info_source_length": 1,
                    "path.1.condition": "2024",
                    "path.2.id": "P3",
                    "path.2.name": "ProteinD",
                    "path.2.type": "Protein",
                    "path.3.relation": "participate_in",
                    "path.3.condition": "[RETRACTED]",
                    "path.4.id": "PW2",
                    "path.4.name": "PathwayRetracted",
                    "path.4.type": "Pathway",
                },
            ]
        )

        ranked = rankgraph.rank(frame, target_index="auto")
        self.assertEqual(list(ranked["path.2.id"]), ["PW1"])
        self.assertEqual(int(ranked.iloc[0]["path.2.match_count"]), 1)
        self.assertEqual(int(ranked.iloc[0]["negative_evidence_count"]), 1)

    def test_enrich_excludes_web_bridge_and_noise_rows(self):
        frame = pd.DataFrame(
            [
                {
                    "path.0.id": "S1",
                    "path.0.name": "SOURCE1",
                    "path.0.type": "SourceType",
                    "path.1.relation": "related_to",
                    "path.1.info_source": "['ClinVar']",
                    "path.1.condition": "2024",
                    "path.2.id": "T1",
                    "path.2.name": "Target One",
                    "path.2.type": "TargetType",
                    "query.stage": "kg",
                },
                {
                    "path.0.id": "S2",
                    "path.0.name": "SOURCE2",
                    "path.0.type": "SourceType",
                    "path.1.relation": "co_mentioned",
                    "path.1.info_source": "['WebSearch:PubMed']",
                    "path.1.condition": "2025",
                    "path.2.id": "WEB_ENTITY:TargetType:bridge_target",
                    "path.2.name": "Bridge Target",
                    "path.2.type": "TargetType",
                    "query.stage": "web_bridge",
                },
                {
                    "path.0.id": "S3",
                    "path.0.name": "SOURCE3",
                    "path.0.type": "SourceType",
                    "path.1.relation": "related_to",
                    "path.1.info_source": "['ClinVar']",
                    "path.1.condition": "[RETRACTED]",
                    "path.2.id": "T_NOISE",
                    "path.2.name": "Retracted KG Target",
                    "path.2.type": "TargetType",
                    "query.stage": "kg",
                },
            ]
        )

        enriched = rankgraph.enrich(frame, background_method="query_subset_degraded")
        self.assertEqual(list(enriched["path.2.id"]), ["T1"])

        only_web_bridge = frame.iloc[[1]].copy()
        with self.assertRaisesRegex(ValueError, "external web_supplement rows"):
            rankgraph.enrich(only_web_bridge, background_method="query_subset_degraded")

    def test_rank_with_preaggregated_target_group_df_and_mixed_noise_negative(self):
        frame = pd.DataFrame(
            [
                {
                    "path.0.id": "G1",
                    "path.0.name": "TP53",
                    "path.0.type": "Gene",
                    "path.1.relation": "interact_with",
                    "path.1.info_source": "['DrugBank']",
                    "path.1.info_source_length": 1,
                    "path.1.relation_confidence": 0.9,
                    "path.1.condition": "2024",
                    "path.2.id": "D_MIX",
                    "path.2.name": "Mixed Target",
                    "path.2.type": "Disease",
                    "evidence.polarity": "positive",
                },
                {
                    "path.0.id": "G2",
                    "path.0.name": "KRAS",
                    "path.0.type": "Gene",
                    "path.1.relation": "co_mentioned",
                    "path.1.info_source": "['WebSearch:PubMed']",
                    "path.1.info_source_length": 3,
                    "path.1.relation_confidence": 0.9,
                    "path.1.condition": "[RETRACTED]",
                    "path.2.id": "D_MIX",
                    "path.2.name": "Mixed Target",
                    "path.2.type": "Disease",
                    "evidence.polarity": "positive",
                },
                {
                    "path.0.id": "G3",
                    "path.0.name": "MYC",
                    "path.0.type": "Gene",
                    "path.1.relation": "co_mentioned",
                    "path.1.info_source": "['WebSearch:PubMed']",
                    "path.1.info_source_length": 2,
                    "path.1.relation_confidence": 0.9,
                    "path.1.condition": "[polarity=negative]",
                    "path.2.id": "D_MIX",
                    "path.2.name": "Mixed Target",
                    "path.2.type": "Disease",
                    "evidence.polarity": "negative",
                },
            ]
        )
        # Pre-aggregated table built BEFORE filtering (contains mixed lists)
        pre_grouped = rankgraph._query_df2count_df(frame)
        ranked = rankgraph.rank(frame, target_group_df=pre_grouped)
        self.assertEqual(len(ranked), 1)
        self.assertEqual(int(ranked.iloc[0]["path.2.match_count"]), 1)
        self.assertEqual(int(ranked.iloc[0]["path.2.info_source_count"]), 1)
        self.assertEqual(int(ranked.iloc[0]["negative_evidence_count"]), 1)

    def test_rank_preserves_homonyms_when_case_variant_exists(self):
        frame = pd.DataFrame(
            [
                {
                    "path.0.id": "G1",
                    "path.0.name": "GENE1",
                    "path.0.type": "Gene",
                    "path.1.relation": "interact_with",
                    "path.1.info_source": "['DrugBank']",
                    "path.1.info_source_length": 1,
                    "path.2.id": "CHEM:1",
                    "path.2.name": "Shared label",
                    "path.2.type": "Chemical",
                },
                {
                    "path.0.id": "G2",
                    "path.0.name": "GENE2",
                    "path.0.type": "Gene",
                    "path.1.relation": "interact_with",
                    "path.1.info_source": "['CHEBI']",
                    "path.1.info_source_length": 1,
                    "path.2.id": "CHEM:2",
                    "path.2.name": "Shared label",
                    "path.2.type": "Chemical",
                },
                {
                    "path.0.id": "G3",
                    "path.0.name": "GENE3",
                    "path.0.type": "Gene",
                    "path.1.relation": "co_mentioned",
                    "path.1.info_source": "['WebSearch:PubMed']",
                    "path.1.info_source_length": 1,
                    "path.2.id": "CHEM:2",
                    "path.2.name": "shared label",
                    "path.2.type": "Chemical",
                },
            ]
        )

        ranked = rankgraph.rank(frame, metrics=["match_count"]).set_index("path.2.id")
        self.assertEqual(set(ranked.index), {"CHEM:1", "CHEM:2"})
        self.assertEqual(int(ranked.loc["CHEM:1", "path.2.match_count"]), 1)
        self.assertEqual(int(ranked.loc["CHEM:2", "path.2.match_count"]), 2)

    def test_rank_mixed_one_hop_and_two_hop_with_target_index_auto(self):
        import numpy as np

        frame = pd.DataFrame(
            [
                {
                    "path.0.id": "G1",
                    "path.0.name": "GeneA",
                    "path.0.type": "Gene",
                    "path.1.relation": "interact_with",
                    "path.1.info_source": "['BioGRID']",
                    "path.1.info_source_length": 1,
                    "path.1.condition": "2024",
                    "path.2.id": "P1",
                    "path.2.name": "ProteinB",
                    "path.2.type": "Protein",
                    "path.3.relation": "participate_in",
                    "path.3.condition": "2024",
                    "path.4.id": "PW1",
                    "path.4.name": "HIF1A pathway",
                    "path.4.type": "Pathway",
                },
                {
                    "path.0.id": "G2",
                    "path.0.name": "GeneB",
                    "path.0.type": "Gene",
                    "path.1.relation": "co_mentioned",
                    "path.1.info_source": "['WebSearch:PubMed']",
                    "path.1.info_source_length": 1,
                    "path.1.condition": "2025",
                    "path.2.id": "PW2",
                    "path.2.name": "VEGF signaling",
                    "path.2.type": "Pathway",
                    "path.3.relation": np.nan,
                    "path.3.condition": np.nan,
                    "path.4.id": np.nan,
                    "path.4.name": np.nan,
                    "path.4.type": np.nan,
                },
            ]
        )

        ranked = rankgraph.rank(frame, target_index="auto")
        self.assertFalse(ranked["path.2.id"].isna().any())
        self.assertFalse(ranked["path.2.name"].isna().any())
        self.assertEqual(set(ranked["path.2.id"]), {"PW1", "PW2"})
        self.assertEqual(set(ranked["path.2.name"]), {"HIF1A pathway", "VEGF signaling"})

        explicit_p4 = rankgraph.rank(frame, target_index="path.4")
        self.assertEqual(list(explicit_p4["path.2.id"]), ["PW1"])

    def test_rank_target_group_df_positional_cautions_mixed_valid_and_retracted(self):
        frame = pd.DataFrame(
            [
                {
                    "path.0.id": "G1",
                    "path.0.name": "TP53",
                    "path.0.type": "Gene",
                    "path.1.relation": "interact_with",
                    "path.1.info_source": "['DrugBank']",
                    "path.1.info_source_length": 1,
                    "path.1.condition": "2024",
                    "cautions": "",
                    "path.2.id": "D_MIX",
                    "path.2.name": "Mixed Target",
                    "path.2.type": "Disease",
                },
                {
                    "path.0.id": "G2",
                    "path.0.name": "KRAS",
                    "path.0.type": "Gene",
                    "path.1.relation": "co_mentioned",
                    "path.1.info_source": "['WebSearch:PubMed']",
                    "path.1.info_source_length": 3,
                    "path.1.condition": "[RETRACTED]",
                    "cautions": "['RETRACTED']",
                    "path.2.id": "D_MIX",
                    "path.2.name": "Mixed Target",
                    "path.2.type": "Disease",
                },
            ]
        )
        target_group_df = pd.DataFrame(
            [
                {
                    "path.0.name": ["TP53", "KRAS"],
                    "path.0.id": ["G1", "G2"],
                    "path.1.condition": ["2024", "[RETRACTED]"],
                    "cautions": ["", "['RETRACTED']"],
                    "path.1.info_source_length": [1, 3],
                    "path.2.id": "D_MIX",
                    "path.2.name": "Mixed Target",
                    "path.2.type": "Disease",
                },
                {
                    "path.0.name": ["MYC", "EGFR"],
                    "path.0.id": ["G3", "G4"],
                    "path.1.condition": ["[RETRACTED]", "2024"],
                    "cautions": ["", "['REAGENT_INDUCIBLE_SYSTEM']"],
                    "path.1.info_source_length": [2, 2],
                    "path.2.id": "D_ALL_NOISE",
                    "path.2.name": "Noise Target",
                    "path.2.type": "Disease",
                },
            ]
        )

        ranked = rankgraph.rank(frame, target_group_df=target_group_df)
        self.assertEqual(list(ranked["path.2.id"]), ["D_MIX"])
        self.assertEqual(int(ranked.iloc[0]["path.2.match_count"]), 1)
        self.assertEqual(int(ranked.iloc[0]["path.2.info_source_count"]), 1)

    def test_rank_match_count_coalesces_nan_source_ids(self):
        import numpy as np

        frame = pd.DataFrame(
            [
                {
                    "path.0.id": np.nan,
                    "path.0.name": "KRAS",
                    "path.0.type": "Gene",
                    "path.1.relation": "associated_with",
                    "path.1.info_source": "['ClinVar']",
                    "path.1.info_source_length": 1,
                    "path.2.id": "D1",
                    "path.2.name": "pancreatic cancer",
                    "path.2.type": "Disease",
                },
                {
                    "path.0.id": np.nan,
                    "path.0.name": "KRAS",
                    "path.0.type": "Gene",
                    "path.1.relation": "co_mentioned",
                    "path.1.info_source": "['WebSearch:PubMed']",
                    "path.1.info_source_length": 1,
                    "path.2.id": "D1",
                    "path.2.name": "pancreatic cancer",
                    "path.2.type": "Disease",
                },
                {
                    "path.0.id": np.nan,
                    "path.0.name": "TP53",
                    "path.0.type": "Gene",
                    "path.1.relation": "associated_with",
                    "path.1.info_source": "['OMIM']",
                    "path.1.info_source_length": 1,
                    "path.2.id": "D2",
                    "path.2.name": "lung cancer",
                    "path.2.type": "Disease",
                },
                {
                    "path.0.id": np.nan,
                    "path.0.name": "EGFR",
                    "path.0.type": "Gene",
                    "path.1.relation": "associated_with",
                    "path.1.info_source": "['OMIM']",
                    "path.1.info_source_length": 1,
                    "path.2.id": "D2",
                    "path.2.name": "lung cancer",
                    "path.2.type": "Disease",
                },
            ]
        )

        ranked = rankgraph.rank(frame, metrics=["match_count"]).set_index("path.2.id")
        self.assertEqual(int(ranked.loc["D1", "path.2.match_count"]), 1)
        self.assertEqual(int(ranked.loc["D2", "path.2.match_count"]), 2)

    def test_rank_preserves_homonyms_when_any_row_has_nan_target_id(self):
        import numpy as np

        base_rows = [
            {
                "path.0.id": "G1",
                "path.0.name": "GENE1",
                "path.0.type": "Gene",
                "path.1.relation": "interact_with",
                "path.1.info_source": "['DrugBank']",
                "path.1.info_source_length": 1,
                "path.2.id": "CHEM:1",
                "path.2.name": "Shared label",
                "path.2.type": "Chemical",
            },
            {
                "path.0.id": "G2",
                "path.0.name": "GENE2",
                "path.0.type": "Gene",
                "path.1.relation": "interact_with",
                "path.1.info_source": "['CHEBI']",
                "path.1.info_source_length": 1,
                "path.2.id": "CHEM:2",
                "path.2.name": "Shared label",
                "path.2.type": "Chemical",
            },
            {
                "path.0.id": "G3",
                "path.0.name": "GENE3",
                "path.0.type": "Gene",
                "path.1.relation": "co_mentioned",
                "path.1.info_source": "['WebSearch:PubMed']",
                "path.1.info_source_length": 1,
                "path.2.id": "CHEM:2",
                "path.2.name": "shared label",
                "path.2.type": "Chemical",
            },
        ]

        # Variant A: NaN-ID case variant alongside homonyms
        frame_same_label = pd.DataFrame(
            base_rows
            + [
                {
                    "path.0.id": "G4",
                    "path.0.name": "GENE4",
                    "path.0.type": "Gene",
                    "path.1.relation": "co_mentioned",
                    "path.1.info_source": "['WebSearch:PubMed']",
                    "path.1.info_source_length": 1,
                    "path.2.id": np.nan,
                    "path.2.name": "shared label",
                    "path.2.type": "Chemical",
                }
            ]
        )
        ranked_a = rankgraph.rank(frame_same_label)
        self.assertFalse(any(c.startswith("_m3a_") for c in ranked_a.columns))
        self.assertEqual(len(ranked_a), 3)
        by_id_a = ranked_a.dropna(subset=["path.2.id"]).set_index("path.2.id")
        self.assertEqual(set(by_id_a.index), {"CHEM:1", "CHEM:2"})
        self.assertEqual(int(by_id_a.loc["CHEM:1", "path.2.match_count"]), 1)
        self.assertEqual(int(by_id_a.loc["CHEM:2", "path.2.match_count"]), 2)
        nan_row_a = ranked_a[ranked_a["path.2.id"].isna()]
        self.assertEqual(len(nan_row_a), 1)
        self.assertEqual(int(nan_row_a.iloc[0]["path.2.match_count"]), 1)

        # Variant B: Unrelated NaN-ID target row must not collapse CHEM:1 / CHEM:2
        frame_unrelated_nan = pd.DataFrame(
            base_rows
            + [
                {
                    "path.0.id": "G4",
                    "path.0.name": "GENE4",
                    "path.0.type": "Gene",
                    "path.1.relation": "co_mentioned",
                    "path.1.info_source": "['WebSearch:PubMed']",
                    "path.1.info_source_length": 1,
                    "path.2.id": np.nan,
                    "path.2.name": "Aspirin",
                    "path.2.type": "Chemical",
                }
            ]
        )
        ranked_b = rankgraph.rank(frame_unrelated_nan)
        self.assertEqual(len(ranked_b), 3)
        by_id_b = ranked_b.dropna(subset=["path.2.id"]).set_index("path.2.id")
        self.assertEqual(set(by_id_b.index), {"CHEM:1", "CHEM:2"})
        self.assertEqual(int(by_id_b.loc["CHEM:1", "path.2.match_count"]), 1)
        self.assertEqual(int(by_id_b.loc["CHEM:2", "path.2.match_count"]), 2)
        aspirin_row = ranked_b[ranked_b["path.2.name"] == "Aspirin"]
        self.assertEqual(len(aspirin_row), 1)
        self.assertEqual(int(aspirin_row.iloc[0]["path.2.match_count"]), 1)

        # Variant C: Pre-aggregated target_group_df also preserves homonyms + NaN-ID row
        pre_grouped = rankgraph._query_df2count_df(frame_unrelated_nan)
        ranked_c = rankgraph.rank(frame_unrelated_nan, target_group_df=pre_grouped)
        self.assertEqual(len(ranked_c), 3)
        by_id_c = ranked_c.dropna(subset=["path.2.id"]).set_index("path.2.id")
        self.assertEqual(int(by_id_c.loc["CHEM:1", "path.2.match_count"]), 1)
        self.assertEqual(int(by_id_c.loc["CHEM:2", "path.2.match_count"]), 2)

    def test_rank_info_source_length_handles_nonfinite_strings_and_bools(self):
        import numpy as np

        frame = pd.DataFrame(
            [
                {
                    "path.0.id": "G1",
                    "path.0.name": "TP53",
                    "path.0.type": "Gene",
                    "path.1.relation": "associated_with",
                    "path.1.info_source": "['ClinVar']",
                    "path.1.info_source_length": 2,
                    "path.2.id": "D1",
                    "path.2.name": "pancreatic cancer",
                    "path.2.type": "Disease",
                },
                {
                    "path.0.id": "G2",
                    "path.0.name": "KRAS",
                    "path.0.type": "Gene",
                    "path.1.relation": "co_mentioned",
                    "path.1.info_source": "['WebSearch:PubMed']",
                    "path.1.info_source_length": "NaN",
                    "path.2.id": "D1",
                    "path.2.name": "pancreatic cancer",
                    "path.2.type": "Disease",
                },
                {
                    "path.0.id": "G3",
                    "path.0.name": "EGFR",
                    "path.0.type": "Gene",
                    "path.1.relation": "co_mentioned",
                    "path.1.info_source": "['WebSearch:PubMed']",
                    "path.1.info_source_length": "inf",
                    "path.2.id": "D1",
                    "path.2.name": "pancreatic cancer",
                    "path.2.type": "Disease",
                },
                {
                    "path.0.id": "G4",
                    "path.0.name": "BRAF",
                    "path.0.type": "Gene",
                    "path.1.relation": "co_mentioned",
                    "path.1.info_source": "['WebSearch:PubMed']",
                    "path.1.info_source_length": np.bool_(True),
                    "path.2.id": "D1",
                    "path.2.name": "pancreatic cancer",
                    "path.2.type": "Disease",
                },
            ]
        )

        ranked = rankgraph.rank(frame)
        self.assertEqual(len(ranked), 1)
        self.assertEqual(int(ranked.iloc[0]["path.2.info_source_count"]), 2)
        self.assertTrue(np.isfinite(float(ranked.iloc[0]["path.2.info_source_probability"])))
        self.assertAlmostEqual(float(ranked.iloc[0]["path.2.info_source_probability"]), 0.25, places=6)

    def test_rank_mixed_nan_and_populated_source_ids_consistent_across_metrics(self):
        import numpy as np

        frame = pd.DataFrame(
            [
                {
                    "path.0.id": "3845",
                    "path.0.name": "KRAS",
                    "path.0.type": "Gene",
                    "path.1.relation": "associated_with",
                    "path.1.info_source": "['ClinVar']",
                    "path.1.info_source_length": 2,
                    "path.2.id": "D1",
                    "path.2.name": "pancreatic cancer",
                    "path.2.type": "Disease",
                },
                {
                    "path.0.id": np.nan,
                    "path.0.name": "KRAS",
                    "path.0.type": "Gene",
                    "path.1.relation": "co_mentioned",
                    "path.1.info_source": "['WebSearch:PubMed']",
                    "path.1.info_source_length": np.nan,
                    "path.2.id": "D1",
                    "path.2.name": "pancreatic cancer",
                    "path.2.type": "Disease",
                },
                # Ambiguous homonym source names must stay distinct
                {
                    "path.0.id": "ID:1",
                    "path.0.name": "SharedSrc",
                    "path.0.type": "Gene",
                    "path.1.relation": "associated_with",
                    "path.1.info_source": "['ClinVar']",
                    "path.1.info_source_length": 1,
                    "path.2.id": "D2",
                    "path.2.name": "lung cancer",
                    "path.2.type": "Disease",
                },
                {
                    "path.0.id": "ID:2",
                    "path.0.name": "SharedSrc",
                    "path.0.type": "Gene",
                    "path.1.relation": "associated_with",
                    "path.1.info_source": "['OMIM']",
                    "path.1.info_source_length": 1,
                    "path.2.id": "D2",
                    "path.2.name": "lung cancer",
                    "path.2.type": "Disease",
                },
                {
                    "path.0.id": np.nan,
                    "path.0.name": "SharedSrc",
                    "path.0.type": "Gene",
                    "path.1.relation": "co_mentioned",
                    "path.1.info_source": "['WebSearch:PubMed']",
                    "path.1.info_source_length": 1,
                    "path.2.id": "D2",
                    "path.2.name": "lung cancer",
                    "path.2.type": "Disease",
                },
            ]
        )

        # Single-target consistency check for ("3845", "KRAS") + (np.nan, "KRAS")
        d1_only = rankgraph.rank(frame.iloc[:2].copy()).iloc[0]
        self.assertEqual(int(d1_only["path.2.match_count"]), 1)
        self.assertAlmostEqual(float(d1_only["path.2.match_probability"]), 1.0, places=6)
        self.assertEqual(int(d1_only["path.2.info_source_count"]), 2)
        self.assertAlmostEqual(float(d1_only["path.2.info_source_probability"]), 1.0, places=6)

        # Multi-target check: D1 has 1 source (KRAS), D2 has 3 distinct sources (ID:1, ID:2, name:SharedSrc)
        ranked = rankgraph.rank(frame).set_index("path.2.id")
        self.assertEqual(int(ranked.loc["D1", "path.2.match_count"]), 1)
        self.assertEqual(int(ranked.loc["D2", "path.2.match_count"]), 3)
        self.assertAlmostEqual(float(ranked.loc["D1", "path.2.match_probability"]), 0.25, places=6)
        self.assertAlmostEqual(float(ranked.loc["D2", "path.2.match_probability"]), 0.75, places=6)


if __name__ == "__main__":
    unittest.main()
