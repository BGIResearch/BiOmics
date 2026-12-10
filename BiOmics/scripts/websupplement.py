"""Keyless web and biomedical literature supplement engine for ``brick qr``.

Provides zero-API-key external evidence retrieval to complement BiOmics-KG when
graph coverage is sparse, missing, or potentially outdated:
- ``pubmed``: NCBI E-utilities (esearch + efetch XML) with abstract, MeSH,
  chemical substances, publication year, and retraction status.
- ``clinicaltrials``: ClinicalTrials.gov REST API v2 with structured conditions,
  interventions, trial status, phase, and termination reasons.
- ``europepmc``: Europe PMC REST API (core JSON) as complementary literature
  source with DOI/PMID, full abstract, MeSH, and retraction flags.
- ``ddg`` / ``bing``: Keyless general web search (DuckDuckGo Lite + Bing Web)
  for preprints, recent findings, variant annotations, and long-tail QA context.

All external rows are formatted to align with ``brick qr`` ``path.0 / path.1 /
path.2`` columns while carrying explicit ``evidence.origin != "kg"`` metadata so
downstream enrichment (``brick rk --enrich``) and evidence packets
(``evidence_packet.py``) preserve strict statistical and E0-E3 boundaries.
"""

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime, timezone
import html
import json
import os
import re
import threading
import time
from typing import Any, Callable, Dict, Iterable, List, Mapping, Optional, Sequence, Tuple
import urllib.parse
import xml.etree.ElementTree as ET

import pandas as pd
import requests

try:
    import entity_align
except ImportError:  # pragma: no cover - package-relative fallback
    from . import entity_align  # type: ignore[no-redef]

WEB_MODE_CHOICES = ("off", "on-sparse", "always", "auto")
WEB_PROXY_CHOICES = ("auto", "env", "direct")
KNOWN_WEB_PROVIDERS = ("pubmed", "clinicaltrials", "europepmc", "ddg", "bing")

DEFAULT_WEB_MODE = os.getenv("BRICK_WEB_MODE", "on-sparse")
DEFAULT_WEB_PROVIDERS = os.getenv("BRICK_WEB_PROVIDERS", "auto")
DEFAULT_WEB_MAX_ENTITIES = int(os.getenv("BRICK_WEB_MAX_ENTITIES", "5"))
DEFAULT_WEB_MAX_RESULTS = int(os.getenv("BRICK_WEB_MAX_RESULTS", "5"))
DEFAULT_WEB_MIN_KG_STRONG = int(os.getenv("BRICK_WEB_MIN_STRONG", "1"))
DEFAULT_WEB_TIMEOUT = float(os.getenv("BRICK_WEB_TIMEOUT", "12.0"))
DEFAULT_WEB_PROXY_MODE = os.getenv("BRICK_WEB_PROXY_MODE", "auto")

EUROPEPMC_MAX_TIMEOUT = 4.5
EUROPEPMC_CB_THRESHOLD = int(os.getenv("BRICK_EUROPEPMC_CB_THRESHOLD", "2"))
EUROPEPMC_CB_COOLDOWN_SECONDS = float(os.getenv("BRICK_EUROPEPMC_CB_COOLDOWN", "120.0"))
_EUROPEPMC_CB_LOCK = threading.Lock()
_EUROPEPMC_CB_STATE: Dict[str, Any] = {
    "consecutive_failures": 0,
    "open_until": 0.0,
    "last_reason": "",
    "trip_count": 0,
}


def reset_europepmc_circuit_breaker() -> None:
    """Reset Europe PMC circuit-breaker state (primarily for tests/diagnostics)."""
    with _EUROPEPMC_CB_LOCK:
        _EUROPEPMC_CB_STATE["consecutive_failures"] = 0
        _EUROPEPMC_CB_STATE["open_until"] = 0.0
        _EUROPEPMC_CB_STATE["last_reason"] = ""
        _EUROPEPMC_CB_STATE["trip_count"] = 0


def get_europepmc_circuit_breaker_state() -> Dict[str, Any]:
    """Return a snapshot of the Europe PMC circuit-breaker state."""
    with _EUROPEPMC_CB_LOCK:
        now = time.monotonic()
        return {
            **_EUROPEPMC_CB_STATE,
            "is_open": now < float(_EUROPEPMC_CB_STATE["open_until"]),
        }

USER_AGENT = (
    "Mozilla/5.0 (X11; Linux x86_64) AppleWebKit/537.36 "
    "(KHTML, like Gecko) Chrome/124.0.0.0 Safari/537.36 BiOmics-BRICK/0.2"
)

STRONG_CURATED_RELATIONS = {
    "causally_related_to",
    "disease_relation",
    "pharmaco_effect_on",
    "regulated",
    "produce",
    "participate_in",
    "interact_with",
    "functionally_related_to",
    "develope_into",
    "is_a",
}

BROAD_FALLBACK_STAGES = {
    "fallback_drop_target",
    "fallback_drop_target_no_relation",
}

RELATION_INFERENCE_RULES: List[Tuple[str, str]] = [
    (r"\b(?:sensitiz\w*|sensitivit\w*|chemosensitiv\w*|treats?|treated|therapeutic|efficacy|clinical\s+trial|remission|synerg\w*|repurpos\w*)\b", "pharmaco_effect_on"),
    (r"\b(?:activat\w*|inhibit\w*|suppress\w*|repress\w*|upregulat\w*|downregulat\w*|phosphorylat\w*|regulat\w*)\b", "regulated"),
    (r"\b(?:binds?|binding|interacts?\s+with|physical\s+interaction|complex\s+with|co-immunoprecipitat\w*)\b", "interact_with"),
    (r"\b(?:marker\s+of|canonical\s+marker|specifically\s+expressed\s+in|secreted\s+by|produced\s+by)\b", "produce"),
    (r"\b(?:differentiates?\s+into|develops?\s+into|progenitor\s+of|gives?\s+rise\s+to|lineage)\b", "develope_into"),
    (r"\b(?:causes?|causal\w*|pathogenic|predispos\w*|susceptibil\w*|loss-of-function|missense\s+variant)\b", "causally_related_to"),
    (r"\b(?:pathway|signaling\s+cascade|participates?\s+in|mediates?|involved\s+in)\b", "participate_in"),
]

POSITIVE_CUE_RE = re.compile(
    r"\b("
    r"associat\w*|correlat\w*|caus\w*|induc\w*|inhibit\w*|activat\w*|regulat\w*|"
    r"express\w*|marker|biomarker|target\w*|treat\w*|therap\w*|sensitiz\w*|synerg\w*|"
    r"bind\w*|interact\w*|mutat\w*|variant|risk|predict\w*|mediat\w*|suppress\w*|"
    r"upregulat\w*|downregulat\w*|differenti\w*|progenitor|efficacy|effective"
    r")\b",
    flags=re.I,
)

NEGATIVE_OR_CAUTION_PATTERNS: List[Tuple[str, str]] = [
    (r"\bretract(?:ed|ion)\b", "RETRACTED"),
    (r"\bexpression\s+of\s+concern\b", "EXPRESSION_OF_CONCERN"),
    (r"\bno\s+(?:statistically\s+)?(?:significant\s+)?(?:survival\s+)?(?:benefit|advantage|association|efficacy|effect|difference|improvement|reduction|activity)\b", "NO_EFFECT_OR_ASSOCIATION"),
    (r"\bshowed\s+no\s+(?:statistically\s+)?(?:significant\s+)?(?:improvement|benefit|efficacy|advantage|difference|effect|reduction|activity)\b", "NO_EFFECT_OR_ASSOCIATION"),
    (r"\bdo(?:es)?\s+not\s+support\s+(?:[a-z]+ing\b|(?:the\s+)?(?:use|clinical\s+use|routine\s+use|efficacy|utilization|administration|treatment))\b", "NOT_SUPPORTED"),
    (r"\bnot\s+(?:statistically\s+)?(?:significantly\s+)?(?:associated|related|correlated|effective|beneficial)\b", "NOT_ASSOCIATED"),
    (r"\bfailed\s+to\s+(?:show|demonstrate|improve|inhibit|achieve|reach|extend|prolong|meet|reduce|increase|confer|yield|provide)\b", "FAILED_ENDPOINT"),
    (r"\b(?:was|were|is|are)\s+not\s+shown\s+to\s+(?:significantly\s+)?(?:improve|prolong|extend|reduce|inhibit|benefit|prevent|increase|decrease|confer)\b", "FAILED_ENDPOINT"),
    (r"\bdid\s+not\s+(?:statistically\s+)?(?:significantly\s+)?(?:improve|prolong|extend|reduce|benefit|prevent|achieve|meet|reach|demonstrate|show|shorten|increase|confer|yield|provide)\b", "FAILED_ENDPOINT"),
    (r"\bdid\s+not\s+result\s+in\s+(?:a\s+)?(?:lower|higher|better|greater|improved|faster|shorter|significant)\b", "FAILED_ENDPOINT"),
    (r"\b(?:associated\s+with|resulted\s+in|caused)\s+(?:poorer|worse|worsened|worsening|inferior)\s+(?:[a-z-]+\s+){0,3}(?:outcomes?|cognition|cognitive|functioning|survival)\b", "FAILED_ENDPOINT"),
    (r"\black(?:ed|s)?\s+of\s+(?:efficacy|association|activity|benefit|improvement)\b", "LACK_OF_EFFICACY"),
    (r"\bunfavorable\s+risk[- ]benefit\b", "LACK_OF_EFFICACY"),
    (r"\bantagonis(?:m|tic)\b", "ANTAGONISTIC"),
    (r"\b(?:trials?|studies|study)\b[^.;]{0,90}\b(?:was|were)\s+(?:terminated|withdrawn|halted|stopped(?:\s+early)?|discontinued\s+early)\b|\b(?:trial|study)\s+(?:terminated|withdrawn|halted|stopped\s+early)\b", "TRIAL_STOPPED"),
]

_REAGENT_PHARM_BLOCK = (
    r"(?:apoptosis|cytotoxicity|toxicity|cell\s+death|death|damage|injury|"
    r"necrosis|ferroptosis|autophagy|inflammation|fibrosis|senescence|arrest)"
)
_REAGENT_PREP_BLOCK = r"(?:in|of|by|with|to|from|after|during|via|through|against)"
_REAGENT_TOOL_TERMS = (
    r"(?:shrna|sirna|rnai|crispr|cas9|knockdown|silencing|overexpress(?:ion|ing)|"
    r"expression|transgene|promoter|vector|system|recombination|deletion|"
    r"excision|depletion|reporter|switch|knock-?in|knock-?out)"
)
REAGENT_INDUCIBLE_RE = re.compile(
    rf"\b(?:doxycycline|tetracycline|tamoxifen)[-\s]+(?:inducible|regulated|controlled|dependent|responsive|activatable)\b"
    rf"|\btet-?(?:on|off|r)\b|\brtta(?:[0-9][A-Za-z0-9]*)?\b|(?:\b|[A-Za-z0-9])cre-?ert2?\b|\bcre-?er\b|\bcre\s*/\s*loxp?\b"
    rf"|\b[a-z][a-z0-9]{{1,8}}(?:iko|cko)\b"
    rf"|\binducible\s+['\"]?(?:allelic\s+)?switch['\"]?\b"
    rf"|\badministered\s+(?:corn\s+oil\s+or\s+)?(?:doxycycline|tetracycline|tamoxifen)\s+to\s+induce\b"
    rf"|\b(?:doxycycline|tetracycline|tamoxifen)[-\s]+induced\s+"
    rf"(?!{_REAGENT_PHARM_BLOCK}\b)"
    rf"(?:(?!{_REAGENT_PHARM_BLOCK}\b|{_REAGENT_PREP_BLOCK}\b)[A-Za-z0-9_./+-]+\s+){{0,3}}"
    rf"{_REAGENT_TOOL_TERMS}\b",
    flags=re.I,
)

DOMAIN_ENTITY_SYNONYMS: Dict[str, Tuple[str, ...]] = {
    "non alcoholic steatohepatitis": (
        "nonalcoholic steatohepatitis",
        "metabolic dysfunction-associated steatohepatitis",
        "nash",
        "mash",
    ),
    "nonalcoholic steatohepatitis": (
        "non-alcoholic steatohepatitis",
        "metabolic dysfunction-associated steatohepatitis",
        "nash",
        "mash",
    ),
    "metabolic dysfunction associated steatohepatitis": (
        "non-alcoholic steatohepatitis",
        "nonalcoholic steatohepatitis",
        "mash",
        "nash",
    ),
    "non small cell lung cancer": ("non-small-cell lung cancer", "nsclc"),
    "triple negative breast cancer": ("tnbc",),
    "pancreatic adenocarcinoma": ("pancreatic ductal adenocarcinoma", "pancreatic cancer", "pdac"),
    "pancreatic cancer": ("pancreatic adenocarcinoma", "pancreatic ductal adenocarcinoma", "pdac"),
    "glioblastoma": ("glioblastoma multiforme", "gbm"),
    "chronic obstructive pulmonary disease": ("copd",),
    "diabetes mellitus type 2": ("type 2 diabetes", "type 2 diabetes mellitus", "t2dm", "t2d"),
    "type 2 diabetes mellitus": ("type 2 diabetes", "diabetes mellitus, type 2", "t2dm", "t2d"),
    "diabetes mellitus": ("diabetes",),
    "alzheimer disease": ("alzheimer's disease", "alzheimers disease"),
    "myocardial infarction": ("acute myocardial infarction", "ami"),
    "dimethyl sulfoxide": ("dmso",),
    "carbon tetrachloride": ("ccl4",),
    "ccl4": ("carbon tetrachloride",),
    "lipopolysaccharide": ("lps",),
    "dextran sulfate sodium": ("dss",),
    "streptozotocin": ("stz",),
    "sotorasib": ("amg 510", "amg510"),
    "zongertinib": ("bi 1810631",),
    "suzetrigine": ("vx-548", "vx548"),
    "ivonescimab": ("ak112", "ak-112"),
    "resmetirom": ("mgl-3196",),
    "slc30a8": ("znt8", "zinc transporter 8"),
    "erbb2": ("her2", "her-2"),
    "cd274": ("pd-l1", "pdl1"),
    "pdcd1": ("pd-1", "pd1"),
    "scn10a": ("nav1.8", "na v 1.8"),
}

COMMON_ENGLISH_GENE_HOMONYMS = {
    "IMPACT", "REST", "CAT", "MARS", "WARS", "CARS", "BAD", "BID", "CAD",
    "MAX", "JUN", "MET", "KIT", "RET", "SRC", "YES", "REL", "SON", "ICE",
    "AGE", "ACHE", "ACE", "APP", "COMP", "PROC", "SET", "WAS", "RAN",
    "GEM", "GC", "CS", "FH", "PC", "SI", "TG", "TF", "CP", "C3", "F2",
}

NON_GENE_ACRONYM_EXPANSION_WORDS = {
    "test", "assessment", "score", "scores", "scale", "questionnaire", "survey",
    "inventory", "index", "tomography", "scan", "trial", "study", "cohort",
    "registry", "therapy", "treatment", "clinic", "clinical", "committee",
    "consortium", "catheter", "ablation", "hospital", "criteria", "guideline",
    "experience", "experiences", "childhood", "adverse", "syndrome", "disease",
    "disorder", "equivalent", "equivalents", "task", "exercise", "acid", "acids",
    "lysophosphatidic", "branch", "artery", "atheromatous", "dilatation",
    "history", "trauma", "abuse", "exposure", "institute", "estimator", "richness",
}

MOLECULAR_ACRONYM_EXPANSION_WORDS = {
    "catalase", "protein", "gene", "factor", "receptor", "kinase", "enzyme",
    "transferase", "transporter", "synthase", "dehydrogenase", "oxidase",
    "reductase", "phosphatase", "channel", "antigen", "silencing", "transcription",
}

DISEASE_MODEL_CHEMICALS = {
    "streptozotocin", "stz", "alloxan", "mptp", "6-hydroxydopamine", "6-ohda",
    "dextran sulfate sodium", "dss", "trinitrobenzenesulfonic acid", "tnbs", "bleomycin",
    "carbon tetrachloride", "ccl4", "thioacetamide", "monocrotaline",
    "pilocarpine", "kainic acid", "cuprizone", "imiquimod", "ovalbumin",
    "lipopolysaccharide", "lps", "endotoxin",
}

IATROGENIC_TOXICITY_TARGETS = {
    "agranulocytosis", "myocarditis", "pneumonitis", "hepatotoxicity",
    "nephrotoxicity", "cardiotoxicity", "neurotoxicity", "ototoxicity",
    "parkinsonism", "tardive dyskinesia", "stevens-johnson syndrome",
    "toxic epidermal necrolysis", "rhabdomyolysis", "torsades de pointes",
    "phocomelia", "congenital limb deformities",
}

LAB_VEHICLE_OR_SELECTION_REAGENTS = {
    "dimethyl sulfoxide", "dmso", "puromycin", "hygromycin", "hygromycin b",
    "blasticidin", "geneticin", "g418", "polybrene", "lipofectamine", "matrigel",
}

BROAD_MESH_SUBSTANCE_CLASS_RE = re.compile(
    r"\b(?:"
    r"agents?|inhibitors?|antibodies|immunoglobulins|modulators?|agonists?|antagonists?|"
    r"biomarkers?|antigens?|receptors?|factors?|proteins?|peptides|enzymes|kinases|"
    r"proteomes?|phosphoproteins?|ribonucleoproteins?|lipoproteins?|apolipoproteins?|"
    r"glycoproteins?|metalloproteins?|selenoproteins?|flavoproteins?|nucleoproteins?|"
    r"inflammasomes?|proteasomes?|ribosomes?|exosomes?|gasdermins?|"
    r"adipokines?|cytokines?|chemokines?|interleukins?|interferons?|"
    r"lysophospholipids?|phospholipids?|sphingolipids?|glycolipids?|"
    r"carriers?|media|buffers?|solvents?|indicators?|reagents?|dyes?|stains?|"
    r"benzamides|benzimidazoles|carbamates|phthalazines|piperazines|indazoles|"
    r"androstenes|acrylamides|sulfonylureas|thiazolidinediones|meglitinides|"
    r"heterocyclic\s+compounds|antineoplastic|analgesics|antibiotics|antiviral|"
    r"hypoglycemic|glucocorticoids|lipids|steroids|placebos?|vitamins"
    r")\b",
    flags=re.I,
)

SPECIFIC_MESH_PROTEIN_RE = re.compile(
    r"^([A-Za-z0-9-]+?)\s+(?:protein|proteins)(?:\s*,\s*(?:human|mouse|rat))?$",
    flags=re.I,
)

COMMON_NON_GENE_UPPER = {
    "DNA", "RNA", "MRNA", "SIRNA", "SHRNA", "MIRNA", "LNCRNA", "SCRNA", "SNRNA",
    "PCR", "QPCR", "RTPCR", "WB", "IHC", "IF", "ELISA", "FACS", "HPLC", "LCMS",
    "DMSO", "PBS", "FBS", "EDTA", "SDS", "PAGE", "ATP", "ADP", "AMP", "GTP", "NAD", "NADPH", "ROS",
    "IC50", "EC50", "GI50", "AUC", "ROC", "AUROC", "FDR", "LFC", "LOGFC", "SEM", "SD", "CI", "HR", "OR", "RR",
    "OS", "PFS", "DFS", "ORR", "CR", "PR", "AE", "SAE", "MTD", "PK", "PD", "BBB", "CSF", "CNS",
    "USA", "FDA", "EMA", "NIH", "NCI", "WHO", "BMI", "T2D", "T1D", "CAD", "GBM", "PDAC", "CRC", "NSCLC",
    "HCC", "AML", "CLL", "COVID", "SARS", "HIV", "HBV", "HCV", "HPV", "EBV", "II", "III", "IV",
    "GO", "KEGG", "DOID", "MESH", "HPO", "OMIM", "PMID", "NCT", "DOI", "UMAP", "PCA", "PAGA", "KNN",
}

GENERIC_MESH_BLACKLIST = {
    "humans", "animals", "mice", "rats", "male", "female", "adult", "aged", "middle aged",
    "young adult", "child", "adolescent", "cell line", "cell line, tumor", "cells, cultured",
    "models, biological", "models, animal", "mice, inbred c57bl", "mice, nude", "xenograft model antitumor assays",
    "treatment outcome", "prognosis", "survival analysis", "dose-response relationship, drug",
    "drug therapy, combination", "antineoplastic combined chemotherapy protocols",
    "signal transduction", "gene expression regulation, neoplastic", "gene expression profiling",
    "rna, messenger", "proteins", "neoplasm proteins", "transcription factors", "water",
    "molecular sequence data", "mutation", "polymorphism, single nucleotide", "time factors",
    "retrospective studies", "prospective studies", "clinical trials as topic",
    "disease models, animal", "genetic predisposition to disease", "disease outbreaks",
    "disease progression", "disease-free survival", "tumor microenvironment",
    "neoplasm metastasis", "neoplasm recurrence, local", "neoplasm invasiveness",
    "antigens, neoplasm", "biomarkers, tumor", "genes, neoplasm",
    "dna, neoplasm", "rna, neoplasm", "proteins, neoplasm",
}

DISEASE_KEYWORDS_RE = re.compile(
    r"\b("
    r"cancer|carcinoma|adenocarcinoma|sarcoma|lymphoma|leukemia|melanoma|glioblastoma|glioma|"
    r"blastoma|myeloma|tumor|tumour|neoplasm\w*|metastas\w*|disease\w*|syndrome\w*|disorder\w*|"
    r"diabetes|obesity|hypertension|ischemia|infarction|fibrosis|cirrhosis|hepatitis|nephritis|"
    r"colitis|arthritis|asthma|alzheimer\w*|parkinson\w*|sclerosis|dystrophy|neuropathy|ataxia|"
    r"epilepsy|seizure\w*|infection|malaria|sepsis|anemia|cardiomyopathy"
    r")\b",
    flags=re.I,
)

CELL_KEYWORDS_RE = re.compile(
    r"\b("
    r"(?:(?:pancreatic|hepatic|renal|pulmonary|cardiac|neural|vascular|intestinal|colonic|gastric|"
    r"alveolar|bronchial|glomerular|tubular|follicular|stromal|immune|myeloid|lymphoid|hematopoietic|"
    r"mesenchymal|neural\s+crest|glioma|leukemia|embryonic|induced\s+pluripotent)\s+)?"
    r"(?:stellate|acinar|ductal|beta|alpha|delta|pp|islet|stem|progenitor|dendritic|"
    r"natural\s+killer|nk|cd4\+?\s*t|cd8\+?\s*t|regulatory\s+t|helper\s+t|t|b|mast|plasma|"
    r"myeloid|stromal|immune|goblet|paneth|kupffer|schwann|glial|endothelial|epithelial|"
    r"mesothelial|neuroendocrine|basal|luminal|parietal|granulosa|sertoli|leydig|germ|"
    r"granule|pyramidal|purkinje|photoreceptor|retinal|trophoblast|syncytiotrophoblast)\s+cells?(?![-\s]+surface\b)|"
    r"(?:(?:tumor-associated|alveolar|peritoneal|hepatic|splenic|m1|m2)\s+)?macrophages?|"
    r"myeloid-derived\s+suppressor\s+cells?|"
    r"(?:cancer-associated\s+)?fibroblasts?|"
    r"monocytes?|neutrophils?|eosinophils?|basophils?|lymphocytes?|"
    r"hepatocytes?|cardiomyocytes?|neurons?|astrocytes?|microglia|oligodendrocytes?|"
    r"podocytes?|keratinocytes?|pericytes?|adipocytes?|chondrocytes?|osteoblasts?|"
    r"osteoclasts?|melanocytes?|thymocytes?|splenocytes?|erythrocytes?|platelets?|"
    r"megakaryocytes?|myoblasts?|myocytes?|cholangiocytes?|enterocytes?|colonocytes?|"
    r"pneumocytes?|trophoblasts?"
    r")\b",
    flags=re.I,
)

PATHWAY_KEYWORDS_RE = re.compile(
    r"\b("
    r"[A-Za-z0-9α-ωΑ-Ω/+-]+(?:\s+[A-Za-z0-9α-ωΑ-Ω/+-]+){0,3}\s+(?:signaling\s+pathway|pathway|cascade|axis)|"
    r"glycolysis|oxidative\s+phosphorylation|autophagy|apoptosis|ferroptosis|pyroptosis|"
    r"angiogenesis|cell\s+cycle|dna\s+repair|emt|epithelial-mesenchymal\s+transition|"
    r"hypoxia|immune\s+response|inflammation|phagocytosis|endocytosis|wnt\s+signaling"
    r")\b",
    flags=re.I,
)

_CELL_NON_BIO_MODIFIERS = {
    "are", "is", "was", "were", "be", "been", "being", "am",
    "the", "a", "an", "this", "that", "these", "those", "such", "same", "other", "another",
    "each", "every", "per", "all", "both", "many", "few", "most", "some", "any", "no",
    "single", "dual", "multiple", "several", "various", "certain",
    "dead", "live", "living", "viable", "non-viable", "apoptotic", "necrotic", "senescent",
    "primary", "secondary", "host", "normal", "healthy", "whole", "intact", "sorted",
    "isolated", "cultured", "treated", "untreated", "vehicle-treated", "control", "mock",
    "target", "parental", "resistant", "sensitive", "malignant", "benign", "adjacent",
    "neighboring", "surrounding", "remaining", "floating", "adherent", "surviving",
    "proliferating", "infected", "transfected", "transduced", "human", "mouse", "mice",
    "rat", "rats", "murine", "patient", "patients", "cancer", "tumor", "tumour",
    "inhibit", "inhibits", "induce", "induces", "reduce", "reduces", "suppress", "suppresses",
    "promote", "promotes", "mediate", "mediates", "regulate", "regulates", "block", "blocks",
    "high", "low", "more", "less", "new", "old", "their", "our", "its", "your",
}

_PATHWAY_BOUNDARY_WORDS = (
    r"via|through|by|in|on|at|to|from|into|of|for|with|and|or|as|that|which|"
    r"the|a|an|this|that|these|those|its|their|our|such|"
    r"inhibits?|inhibited|inhibiting|activates?|activated|activating|"
    r"suppresses?|suppressed|suppressing|regulates?|regulated|regulating|"
    r"modulates?|modulated|modulating|mediates?|mediated|mediating|"
    r"blocks?|blocked|blocking|promotes?|promoted|promoting|"
    r"induces?|induced|inducing|drives?|driven|driving|targets?|targeted|targeting|"
    r"disrupts?|disrupted|attenuates?|attenuated|stimulates?|stimulated|"
    r"triggers?|triggered|enhances?|enhanced|reduces?|reduced|prevents?|prevented|"
    r"alters?|altered|affects?|affected|dysregulates?|dysregulated|"
    r"overactivates?|overactivated|repairs?|restores?|rescues?"
)
_PATHWAY_SPLIT_RE = re.compile(rf"(?:^|\s)(?:{_PATHWAY_BOUNDARY_WORDS})\s+", flags=re.I)
_PATHWAY_SUFFIX_RE = re.compile(r"^(.*?)\s+(signaling\s+pathway|pathway|cascade|axis)$", flags=re.I)
_PATHWAY_GENERIC_PREFIXES = {
    "novel", "new", "key", "major", "main", "primary", "secondary", "alternative",
    "common", "different", "multiple", "several", "various", "other", "another",
    "same", "similar", "specific", "certain", "important", "critical", "essential",
    "potential", "putative", "canonical", "non-canonical", "classical", "intrinsic",
    "extrinsic", "metabolic", "cellular", "molecular", "biological", "biochemical",
    "physiological", "pathological", "downstream", "upstream", "dependent", "independent",
    "mediated", "associated", "related", "induced", "regulated", "targeted", "activated",
    "inhibited", "suppressed", "signaling", "signal", "single", "dual", "this", "that",
    "these", "those", "such", "target", "disease", "additional", "distinct", "shared", "parallel", "redundant",
}
_PATHWAY_DISEASE_TAIL_RE = re.compile(
    r"\b(?:cancer|carcinoma|adenocarcinoma|sarcoma|lymphoma|leukemia|melanoma|"
    r"glioblastoma|glioma|blastoma|myeloma|tumor|tumour|neoplasm\w*|"
    r"disease\w*|syndrome\w*|disorder\w*|diabetes|fibrosis|asthma)\s*$",
    flags=re.I,
)


def _strip_outer_punct(text: str) -> str:
    """Strip outer punctuation and unwrap only fully enclosing or dangling brackets."""
    s = _clean_ws(text).strip(" ,;:.")
    pairs = {"(": ")", "[": "]", "{": "}"}
    closing_to_open = {")": "(", "]": "[", "}": "{"}
    while len(s) >= 2 and s[0] in pairs and s[-1] == pairs[s[0]]:
        open_ch, close_ch = s[0], s[-1]
        depth = 0
        wraps_all = True
        for idx, ch in enumerate(s):
            if ch == open_ch:
                depth += 1
            elif ch == close_ch:
                depth -= 1
                if depth == 0 and idx < len(s) - 1:
                    wraps_all = False
                    break
        if wraps_all and depth == 0:
            s = s[1:-1].strip(" ,;:.")
        else:
            break
    while s and s[0] in pairs and s.count(s[0]) > s.count(pairs[s[0]]):
        s = s[1:].strip(" ,;:.")
    while s and s[-1] in closing_to_open and s.count(s[-1]) > s.count(closing_to_open[s[-1]]):
        s = s[:-1].strip(" ,;:.")
    return s


def _is_valid_cell_phrase(raw_phrase: str) -> bool:
    clean = _strip_outer_punct(raw_phrase)
    if not clean or len(clean) < 4:
        return False
    low = clean.casefold()
    if low in {"cell", "cells"}:
        return False
    parts = low.split()
    if len(parts) >= 2 and parts[-1] in {"cell", "cells"}:
        if parts[0] in _CELL_NON_BIO_MODIFIERS:
            return False
        if len(parts) == 2 and parts[0].endswith(("ing", "ed", "ly")):
            return False
    return bool(CELL_KEYWORDS_RE.fullmatch(clean))


def _sanitize_pathway_phrase(
    raw_phrase: str,
    *,
    source: str = "",
    target: Optional[str] = None,
) -> Optional[str]:
    clean = _strip_outer_punct(raw_phrase)
    if not clean or len(clean) < 3:
        return None
    while True:
        matches = list(_PATHWAY_SPLIT_RE.finditer(clean))
        if not matches:
            break
        clean = clean[matches[-1].end():].strip()
    if not clean or len(clean) < 3:
        return None
    m_suf = _PATHWAY_SUFFIX_RE.match(clean)
    if m_suf:
        prefix = _clean_ws(m_suf.group(1))
        if not prefix or len(prefix) < 2:
            return None
        prefix_words = prefix.split()
        while prefix_words and prefix_words[0].casefold() in _PATHWAY_GENERIC_PREFIXES:
            prefix_words.pop(0)
        if not prefix_words:
            return None
        prefix = " ".join(prefix_words)
        clean = f"{prefix} {m_suf.group(2)}"
        if prefix.casefold() in _PATHWAY_GENERIC_PREFIXES:
            return None
        if _PATHWAY_DISEASE_TAIL_RE.search(prefix):
            return None
        if source and _entity_variants_overlap(prefix, source):
            return None
        if target and _entity_variants_overlap(prefix, target):
            return None
    elif clean.casefold() in {"pathway", "pathways", "signaling", "cascade", "axis"}:
        return None
    return clean if len(clean) >= 3 else None


def normalize_web_mode(web_mode: Optional[str], web_supplement: bool = False) -> str:
    """Resolve CLI/API web supplement mode."""
    if web_supplement and (web_mode is None or str(web_mode).strip().lower() == "off"):
        return "on-sparse"
    raw = str(web_mode if web_mode is not None else "off").strip().lower().replace("_", "-")
    if raw in {"0", "false", "no", "none", "disabled", "off"}:
        return "off"
    if raw in {"1", "true", "yes", "on", "auto", "sparse", "on-sparse"}:
        return "on-sparse"
    if raw in {"always", "all", "force"}:
        return "always"
    raise ValueError(f"Unsupported web_mode={web_mode!r}; choose from off, on-sparse, always")


def _has_env_proxy() -> bool:
    for key in ("HTTPS_PROXY", "https_proxy", "HTTP_PROXY", "http_proxy", "ALL_PROXY", "all_proxy"):
        if os.getenv(key, "").strip():
            return True
    return False


def _http_request(
    url: str,
    *,
    method: str = "GET",
    params: Optional[Dict[str, Any]] = None,
    data: Optional[Dict[str, Any]] = None,
    timeout: float = DEFAULT_WEB_TIMEOUT,
    proxy_mode: str = DEFAULT_WEB_PROXY_MODE,
    prefer_direct: bool = False,
    max_total_timeout: Optional[float] = None,
) -> requests.Response:
    """Perform HTTP request with automatic proxy/direct fallback."""
    mode = str(proxy_mode or "auto").strip().lower()
    if mode not in WEB_PROXY_CHOICES:
        mode = "auto"

    if mode == "direct":
        trust_order = [False]
    elif mode == "env":
        trust_order = [True]
    else:
        if prefer_direct or not _has_env_proxy():
            trust_order = [False, True] if _has_env_proxy() else [False]
        else:
            trust_order = [True, False]

    budget = max(0.2, float(max_total_timeout)) if max_total_timeout is not None else None
    deadline = (time.monotonic() + budget) if budget is not None else None

    last_exc: Optional[Exception] = None
    headers = {"User-Agent": USER_AGENT, "Accept": "*/*"}
    for idx, trust_env in enumerate(trust_order):
        step_timeout = timeout if len(trust_order) == 1 or idx > 0 else min(timeout, 8.0)
        if deadline is not None:
            remaining = deadline - time.monotonic()
            if remaining <= 0.05:
                if last_exc is not None:
                    break
                raise requests.Timeout(f"Request timeout budget exhausted ({budget:.2f}s)")
            if len(trust_order) > 1 and idx == 0:
                step_timeout = min(step_timeout, max(0.1, remaining * 0.5))
            else:
                step_timeout = min(step_timeout, remaining)

        session = requests.Session()
        session.trust_env = trust_env
        try:
            if method.upper() == "POST":
                resp = session.post(url, params=params, data=data, headers=headers, timeout=step_timeout)
            else:
                resp = session.get(url, params=params, headers=headers, timeout=step_timeout)
            resp.raise_for_status()
            return resp
        except Exception as exc:
            last_exc = exc
            continue
    assert last_exc is not None
    raise last_exc


_http_request._supports_total_timeout = True  # type: ignore[attr-defined]


def resolve_web_providers(
    providers: Optional[str],
    source_type: Optional[str] = None,
    target_type: Optional[str] = None,
    relation: Optional[Any] = None,
    task: Optional[str] = None,
    question: Optional[str] = None,
) -> List[str]:
    """Select active keyless search providers for the current query."""
    raw = str(providers or "auto").strip().lower()
    if raw and raw != "auto":
        chosen = [p.strip().lower() for p in raw.split(",") if p.strip()]
        valid = [p for p in chosen if p in KNOWN_WEB_PROVIDERS]
        if not valid:
            raise ValueError(
                f"No valid --web-providers in {providers!r}; supported: {', '.join(KNOWN_WEB_PROVIDERS)}"
            )
        return valid

    types_norm = {
        str(x).strip().lower()
        for x in (source_type, target_type)
        if x and str(x).strip()
    }
    rel_text = " ".join(relation) if isinstance(relation, (list, tuple, set)) else str(relation or "")
    context_text = f"{rel_text} {task or ''} {question or ''}".lower()

    selected: List[str] = ["pubmed"]
    clinical_trigger = (
        bool(types_norm & {"chemical", "disease", "phenotype"})
        or any(k in context_text for k in ("drug", "pharmaco", "trial", "therap", "treat", "repurpos", "clinical"))
    )
    if clinical_trigger:
        selected.append("clinicaltrials")
    selected.extend(["ddg", "bing"])
    return selected


def _clean_ws(text: Any) -> str:
    if text is None:
        return ""
    value = html.unescape(str(text))
    value = re.sub(r"<[^>]+>", " ", value)
    return re.sub(r"\s+", " ", value).strip()


def _entity_matches_text(entity: str, text: str) -> bool:
    ent = _clean_ws(entity)
    hay = _clean_ws(text).casefold()
    if not ent or not hay:
        return False

    def _bounded_hit(needle: str, target_hay: str) -> bool:
        n = needle.strip()
        if not n:
            return False
        # Build whitespace/hyphen/apostrophe-tolerant regex with alphanumeric boundaries
        tokens = [re.escape(tok) for tok in re.split(r"[\s\-_/,'’]+", n) if tok]
        if not tokens:
            return False
        sep = r"[\s\-_/,'’]*" if len(tokens) > 1 else ""
        pat = rf"(?<![a-z0-9]){sep.join(tokens) if sep else tokens[0]}(?![a-z0-9])"
        return bool(re.search(pat, target_hay, flags=re.I))

    if _bounded_hit(ent.casefold(), hay):
        return True

    # Match Greek/hyphen normalized forms (e.g. HIF-1α <-> HIF-1alpha <-> HIF1alpha)
    norm_ent = entity_align._greek_ascii(ent).casefold()
    norm_hay = entity_align._greek_ascii(hay).casefold()
    if _bounded_hit(norm_ent, norm_hay):
        return True

    # Also check MeSH comma-inverted variants ("Carcinoma, Pancreatic" <-> "pancreatic carcinoma")
    for variant in entity_align.entity_match_variants(ent):
        if " " in variant and _bounded_hit(variant, norm_hay):
            return True
    return False


def select_entities_for_web_supplement(
    source_entities: Sequence[str],
    kg_df: Optional[pd.DataFrame],
    *,
    target_entities: Optional[Sequence[str]] = None,
    web_mode: str = "on-sparse",
    min_kg_strong: int = 1,
    max_entities: int = 5,
) -> Tuple[List[str], Dict[str, Any]]:
    """Determine which source entities require external web supplementation."""
    mode = normalize_web_mode(web_mode)
    if mode == "off" or max_entities <= 0 or not source_entities:
        return [], {"mode": mode, "selected_entities": [], "entity_strong_counts": {}}

    strong_counts: Dict[str, int] = {src: 0 for src in source_entities}
    target_list = [str(t).strip() for t in (target_entities or []) if str(t).strip()]

    if kg_df is not None and not kg_df.empty and "path.0.name" in kg_df.columns:
        rel_col = "path.1.relation" if "path.1.relation" in kg_df.columns else None
        stage_col = "query.stage" if "query.stage" in kg_df.columns else None
        tgt_col = "path.2.name" if "path.2.name" in kg_df.columns else None

        for _, row in kg_df.iterrows():
            row_src = _clean_ws(row.get("path.0.name", ""))
            if not row_src:
                continue
            rel = _clean_ws(row.get(rel_col, "")).casefold() if rel_col else ""
            stage = _clean_ws(row.get(stage_col, "")) if stage_col else ""
            row_tgt = _clean_ws(row.get(tgt_col, "")) if tgt_col else ""

            is_strong = rel in STRONG_CURATED_RELATIONS and stage not in BROAD_FALLBACK_STAGES
            if is_strong and target_list:
                # When explicit targets were queried, count strong evidence only if it matches a requested target.
                is_strong = any(
                    _entity_matches_text(req_t, row_tgt) or _entity_matches_text(row_tgt, req_t)
                    for req_t in target_list
                )
            if not is_strong:
                continue
            for src in source_entities:
                if src.casefold() == row_src.casefold() or _entity_matches_text(src, row_src):
                    strong_counts[src] = strong_counts.get(src, 0) + 1

    if mode == "always":
        # Prioritize entities with fewer KG strong hits while preserving original order on ties.
        indexed = list(enumerate(source_entities))
        indexed.sort(key=lambda item: (strong_counts.get(item[1], 0), item[0]))
        chosen = [ent for _, ent in indexed[:max_entities]]
    else:
        sparse = [ent for ent in source_entities if strong_counts.get(ent, 0) < max(1, int(min_kg_strong))]
        chosen = sparse[:max_entities]

    return chosen, {
        "mode": mode,
        "selected_entities": chosen,
        "entity_strong_counts": strong_counts,
        "min_kg_strong": int(min_kg_strong),
        "max_entities": int(max_entities),
    }


def _extract_scope_keywords(question: Optional[str], exclude: Iterable[str]) -> List[str]:
    if not question:
        return []
    excl = { _clean_ws(x).casefold() for x in exclude if _clean_ws(x) }
    stopwords = {
        "what", "which", "where", "when", "who", "how", "does", "is", "are", "was", "were",
        "can", "could", "would", "should", "may", "might", "will", "shall", "the", "and",
        "for", "with", "from", "into", "that", "this", "these", "those", "between", "among",
        "via", "through", "using", "used", "about", "under", "over", "after", "before",
        "during", "within", "without", "against", "toward", "towards", "across", "upon",
        "please", "list", "identify", "predict", "interpret", "explain", "whether", "potential",
        "evaluate", "evaluates", "evaluating", "evaluated", "assess", "assessing",
        "sensitize", "sensitizes", "sensitizing", "sensitized", "sensitivity", "sensitization",
        "inhibit", "inhibits", "inhibiting", "inhibited", "inhibition",
        "activate", "activates", "activating", "activated", "activation",
        "suppress", "suppresses", "suppressing", "suppressed", "suppression",
        "regulate", "regulates", "regulating", "regulated", "regulation",
        "mediate", "mediates", "mediating", "mediated",
        "modulate", "modulates", "modulating", "modulated",
        "induce", "induces", "inducing", "induced",
        "block", "blocks", "blocking", "blocked",
        "promote", "promotes", "promoting", "promoted",
        "enhance", "enhances", "enhancing", "enhanced",
        "prevent", "prevents", "preventing", "prevented",
        "reduce", "reduces", "reducing", "reduced",
        "improve", "improves", "improving", "improved",
        "decrease", "decreases", "increase", "increases",
        "treat", "treats", "treating", "treated", "treatment", "therapy", "therapies", "therapeutic",
        "target", "targets", "targeting", "targeted",
        "cause", "causes", "causing", "caused", "show", "shows", "shown",
        "strategy", "feasible", "feasibility", "disease", "diseases", "gene", "genes",
        "protein", "proteins", "cell", "cells", "type", "types", "associated", "related",
        "role", "roles", "effect", "effects", "efficacy", "activity", "outcome", "outcomes",
        "progression", "proliferation", "survival", "response", "responses", "resistance", "resistant",
        "combination", "combined", "combine", "mechanism", "mechanisms", "pathway", "pathways",
        "signaling", "expression", "express", "expressed", "level", "levels", "status",
        "clinical", "preclinical", "patient", "patients", "study", "studies", "trial", "trials",
        "model", "models", "cancer", "cancers", "tumor", "tumors", "tumour", "tumours",
        "data", "analysis", "results", "drug", "drugs", "agent", "agents", "compound", "compounds",
        "chemical", "chemicals", "phenotype", "phenotypes", "biomarker", "biomarkers",
        "marker", "markers", "synergy", "synergistic", "antagonistic", "interaction", "interactions",
        "association", "associations", "relationship", "relationships", "function", "functions",
    }
    tokens: List[str] = []
    for match in re.finditer(r"\b[A-Za-z0-9][A-Za-z0-9α-ωΑ-Ω+/-]{2,24}\b", question):
        tok = match.group(0).strip("+-/")
        low = tok.casefold()
        if len(tok) < 3 or low in stopwords or low in excl:
            continue
        if any(low in ex or ex in low for ex in excl if len(ex) >= 4):
            continue
        if tok not in tokens:
            tokens.append(tok)
    return tokens[:4]


def _type_query_hint(target_type: Optional[str], relation: Optional[Any]) -> str:
    tt = str(target_type or "").strip().lower()
    rel = (" ".join(relation) if isinstance(relation, (list, tuple, set)) else str(relation or "")).lower()
    if tt == "cell" or "produce" in rel or "marker" in rel:
        return '("cell type" OR marker OR expressed)'
    if tt == "chemical" or "pharmaco" in rel:
        return '(drug OR inhibitor OR treatment OR therapy)'
    if tt in {"disease", "phenotype"} or "disease" in rel or "causal" in rel:
        return '(disease OR cancer OR syndrome OR phenotype)'
    if tt in {"pathway", "process", "function"}:
        return '(pathway OR signaling OR mechanism OR function)'
    if tt in {"gene", "protein"} or "interact" in rel or "regulat" in rel:
        return '(interacts OR regulates OR activates OR inhibits)'
    return ""


def _split_sentences(text: str) -> List[str]:
    cleaned = _clean_ws(text)
    if not cleaned:
        return []
    # Protect common abbreviations before splitting
    protected = re.sub(r"\b(et\s+al|Fig|Figs|vs|approx|ca|e\.g|i\.e|Dr|Prof|No|vol|pp)\.", r"\1<DOT>", cleaned, flags=re.I)
    parts = re.split(r"(?<=[.!?])\s+(?=[A-Z0-9\[(])", protected)
    return [p.replace("<DOT>", ".").strip() for p in parts if len(p.strip()) >= 20]


def _extract_inline_abbreviations(text: str, entity: str) -> List[str]:
    """Find inline parenthetical abbreviations defined for ``entity`` (e.g. 'Doxycycline (DXC)')."""
    aliases: List[str] = []
    ent = _clean_ws(entity)
    if not ent or not text:
        return aliases
    pattern = re.compile(
        rf"\b{re.escape(ent)}\w*\s*\(([A-Za-z][A-Za-z0-9-]{{1,8}})\)",
        flags=re.I,
    )
    for match in pattern.finditer(text):
        abbr = match.group(1).strip()
        if abbr and abbr not in aliases:
            aliases.append(abbr)
    return aliases


def _entity_or_alias_matches(entity: str, aliases: Sequence[str], text: str) -> bool:
    if _entity_matches_text(entity, text):
        return True
    for abbr in aliases:
        if re.search(rf"\b{re.escape(abbr)}\b", text):
            return True
    return False


def _entity_synonyms_for_grounding(entity: str) -> List[str]:
    ent = _clean_ws(entity)
    if not ent:
        return []
    out: List[str] = [ent]
    seen: set[str] = {ent.casefold()}
    norm_key = entity_align.normalize_entity_key(ent)
    for syn in DOMAIN_ENTITY_SYNONYMS.get(norm_key, ()):
        if syn.casefold() not in seen:
            seen.add(syn.casefold())
            out.append(syn)
    for var in entity_align.entity_match_variants(ent):
        if " " in var and var.casefold() not in seen:
            seen.add(var.casefold())
            out.append(var)
            for syn in DOMAIN_ENTITY_SYNONYMS.get(var, ()):
                if syn.casefold() not in seen:
                    seen.add(syn.casefold())
                    out.append(syn)
    return out


_AA3_MAP = {
    "A": "Ala", "C": "Cys", "D": "Asp", "E": "Glu", "F": "Phe",
    "G": "Gly", "H": "His", "I": "Ile", "K": "Lys", "L": "Leu",
    "M": "Met", "N": "Asn", "P": "Pro", "Q": "Gln", "R": "Arg",
    "S": "Ser", "T": "Thr", "V": "Val", "W": "Trp", "Y": "Tyr",
    "*": "Ter",
}


def _verify_mutation_tokens_in_text(entity: str, entity_type: Optional[str], text: str) -> bool:
    ent = _clean_ws(entity)
    ctype = entity_align.canonicalize_entity_type(entity_type) if entity_type else ""
    rs_tokens = re.findall(r"\brs\d+\b", ent, flags=re.I)
    aa_sub_tokens = re.findall(r"\b([A-Z])(\d{2,5})([A-Z*])\b", ent)
    hgvs_tokens = re.findall(r"\b[cgmnpr]\.[0-9A-Za-z_*+>-]{3,}\b", ent, flags=re.I)
    if ctype != "Mutation" and not (rs_tokens or aa_sub_tokens or hgvs_tokens):
        return True
    if not text:
        return False
    for rs in rs_tokens:
        if not re.search(rf"\b{re.escape(rs)}\b", text, flags=re.I):
            return False
    for hg in hgvs_tokens:
        if not re.search(rf"(?<![A-Za-z0-9]){re.escape(hg)}(?![A-Za-z0-9])", text, flags=re.I):
            return False
    for ref_aa, pos, alt_aa in aa_sub_tokens:
        short_tok = f"{ref_aa}{pos}{alt_aa}"
        hit = bool(re.search(rf"\b(?:p\.)?{re.escape(short_tok)}\b", text, flags=re.I))
        if not hit and ref_aa in _AA3_MAP and alt_aa in _AA3_MAP:
            long_tok = f"{_AA3_MAP[ref_aa]}{pos}{_AA3_MAP[alt_aa]}"
            hit = bool(re.search(rf"\b(?:p\.)?{re.escape(long_tok)}\b", text, flags=re.I))
        if not hit:
            return False
    # If a gene symbol prefix precedes the variant (e.g. "BRAF V600E"), require the gene too
    parts = ent.split()
    if len(parts) >= 2 and re.fullmatch(r"[A-Za-z][A-Za-z0-9-]{1,10}", parts[0]) and not parts[0].lower().startswith("rs"):
        if not _entity_matches_text(parts[0], text):
            return False
    return True


def _verify_gene_homonym_disambiguated(
    entity: str,
    entity_type: Optional[str],
    full_text: str,
    rec: Mapping[str, Any],
) -> bool:
    ctype = entity_align.canonicalize_entity_type(entity_type) if entity_type else ""
    if ctype not in {"Gene", "Protein"}:
        return True
    sym = _clean_ws(entity)
    if not re.fullmatch(r"[A-Za-z]{2,6}", sym):
        return True
    sym_upper = sym.upper()
    needs_strict = sym_upper in COMMON_ENGLISH_GENE_HOMONYMS or (sym == sym_upper and len(sym) <= 5)
    if not needs_strict:
        return True

    # Check structured protein/gene entries in MeSH / ChemicalList first
    for item_list in (rec.get("chemicals") or [], rec.get("mesh_terms") or []):
        for item in item_list:
            iname = str(item[0] if isinstance(item, (list, tuple)) else item)
            if re.search(
                rf"\b{re.escape(sym_upper)}\s+(?:protein|proteins|gene|kinase|receptor|transferase|enzyme)\b",
                iname,
                flags=re.I,
            ) or (sym_upper == "CAT" and re.search(r"\bcatalase\b", iname, flags=re.I)):
                return True

    # Strip uppercase structured abstract section headers ("IMPACT:", "REST:", "BACKGROUND:")
    cleaned_body = re.sub(r"\b[A-Z]{3,16}\s*:", " ", full_text)
    rodent_title_ok = (
        sym_upper not in COMMON_ENGLISH_GENE_HOMONYMS
        and len(sym_upper) >= 4
        and bool(re.search(rf"\b{re.escape(sym_upper[0] + sym_upper[1:].lower())}\b", cleaned_body))
    )
    if not re.search(rf"\b{re.escape(sym_upper)}\b", cleaned_body) and not rodent_title_ok:
        return False

    specific_gene_cue = bool(
        re.search(
            rf"\b{re.escape(sym_upper)}\s+(?:gene|genes|mRNA|protein|proteins|kinase|receptor|enzyme|polymorphisms?|genotypes?|alleles?|promoters?|expression|variants?|mutations?|knockout|knockdown|overexpression)\b"
            rf"|\b(?:expression|knockdown|knockout|silencing|mutation|mutations|polymorphisms?|variants?)\s+of\s+(?:the\s+)?{re.escape(sym_upper)}\b",
            cleaned_body,
            flags=re.I,
        )
        or (sym_upper == "CAT" and re.search(r"\bcatalase\b", cleaned_body, flags=re.I))
        or (sym_upper == "ACE" and re.search(r"\bangiotensin[- ]converting\s+enzyme\b", cleaned_body, flags=re.I))
        or (sym_upper == "LPA" and re.search(r"\blipoprotein\s*\(\s*a\s*\)|\bapolipoprotein\s*\(\s*a\s*\)", cleaned_body, flags=re.I))
        or (sym_upper == "WAS" and re.search(r"\bWASp\b|\bwiskott[- ]aldrich\s+syndrome\s+protein\b", cleaned_body))
    )

    # Inspect inline parenthetical expansions like "COPD Assessment Test (CAT)" or "Adverse childhood experiences (ACEs)"
    bad_expansion = False
    good_expansion = False
    for m in re.finditer(rf"([A-Za-z][A-Za-z0-9 ,/'-]{{4,85}})\(\s*{re.escape(sym_upper)}s?\s*\)", cleaned_body):
        phrase_words = {w.casefold() for w in re.findall(r"[A-Za-z]+", m.group(1))[-7:]}
        if phrase_words & MOLECULAR_ACRONYM_EXPANSION_WORDS:
            good_expansion = True
        elif phrase_words & NON_GENE_ACRONYM_EXPANSION_WORDS:
            bad_expansion = True
    if bad_expansion and not good_expansion and not specific_gene_cue:
        return False

    if not specific_gene_cue:
        if re.search(rf"\b{re.escape(sym_upper)}s\b", cleaned_body):
            return False
        if re.search(
            rf"\b{re.escape(sym_upper)}\s+(?:scores?|questionnaires?|tests?|scales?|scans?|history|exposure|boys|patients|cases|cohort|index|indices)\b"
            rf"|\bdiagnosis\s+of\s+{re.escape(sym_upper)}\b",
            cleaned_body,
            flags=re.I,
        ):
            return False
        if sym_upper == "ACE" and re.search(r"\bchao-?1\b|\brichness\s*\([^)]*\bACE\b", cleaned_body, flags=re.I):
            return False
        if sym_upper == "LPA" and re.search(r"\binjection\s+of\s+LPA\b|\blysophosphatidic\s+acid\b", cleaned_body, flags=re.I):
            return False
    return True


def _verify_entity_grounded_in_record(
    entity: Optional[str],
    entity_type: Optional[str],
    rec: Mapping[str, Any],
    *,
    role: str = "any",
) -> bool:
    ent = _clean_ws(entity)
    if not ent:
        return True

    ctype = entity_align.canonicalize_entity_type(entity_type) if entity_type else ""
    title = _clean_ws(rec.get("title", ""))
    abstract = _clean_ws(rec.get("abstract", ""))
    snip = _clean_ws(rec.get("snippet_hint", ""))
    struct_parts: List[str] = []
    ct_primary_parts: List[str] = [title] if title else []
    if str(rec.get("provider", "")) == "ClinicalTrials":
        for cond in rec.get("conditions") or []:
            struct_parts.append(_clean_ws(cond))
        ct_intrs = rec.get("drug_interventions") if "drug_interventions" in rec else rec.get("interventions")
        for intr in ct_intrs or []:
            ic = _clean_ws(intr)
            if ic.casefold() not in {"antibiotics", "chemotherapy", "placebo", "drug", "medication"} or ic.casefold() == ent.casefold():
                struct_parts.append(ic)
                ct_primary_parts.append(ic)

    prose_text = ". ".join(x for x in (title, abstract, snip) if x)
    # Require prose (title/abstract/snippet) grounding for literature & general web records so invisible
    # full-text Methods footnote tags in PubMed <ChemicalList>/<MeshHeadingList> cannot fabricate edges.
    full_haystack = ". ".join(x for x in [prose_text] + struct_parts if x)

    # Guard against solvate salt false-positives (e.g. "Trametinib Dimethyl Sulfoxide" when querying "Dimethyl sulfoxide")
    if ent.casefold() in {"dimethyl sulfoxide", "dmso"}:
        full_haystack = re.sub(r"\b[A-Za-z0-9-]{4,}\s+dimethyl\s+sulfoxide\b", " ", full_haystack, flags=re.I)
        prose_text = re.sub(r"\b[A-Za-z0-9-]{4,}\s+dimethyl\s+sulfoxide\b", " ", prose_text, flags=re.I)

    # Guard against capitalized institutional/registry affiliation names falsely grounding a Disease/Phenotype
    # (e.g. "Immunology, Asthma, and Allergy Research Institute registry" when the paper never studies asthma).
    if ctype in {"Disease", "Phenotype"}:
        inst_re = re.compile(
            r"\b(?:[A-Z][A-Za-z&'-]+(?:,\s*(?:and\s+)?|\s+(?:and|of|for)\s+|\s+)){1,7}"
            r"(?:Research\s+Institute|Institute|Hospital|Medical\s+Center|Center|Centre|University|Foundation|Society|Academy|Association|Department|Division|Ministry)"
            r"(?:\s+registry)?\b"
        )
        full_haystack = inst_re.sub(" ", full_haystack)

    if not _verify_mutation_tokens_in_text(ent, entity_type, full_haystack):
        return False
    if not _verify_gene_homonym_disambiguated(ent, entity_type, prose_text, rec):
        return False

    synonyms = _entity_synonyms_for_grounding(ent)
    aliases: List[str] = []
    for syn in synonyms:
        for ab in _extract_inline_abbreviations(prose_text, syn):
            if ab not in aliases:
                aliases.append(ab)

    # For ClinicalTrials records when querying a Chemical source, require the queried chemical
    # (or its domain synonym) to appear in the trial title or interventions—never merely as an
    # animal-model or background footnote inside briefSummary.
    if role == "source" and str(rec.get("provider", "")) == "ClinicalTrials" and ctype == "Chemical":
        ct_primary_haystack = ". ".join(x for x in ct_primary_parts if x)
        if not any(_entity_or_alias_matches(syn, [], ct_primary_haystack) for syn in synonyms):
            return False

    return any(_entity_or_alias_matches(syn, aliases, full_haystack) for syn in synonyms)


def _detect_special_cautions(
    full_text: str,
    *,
    source: str,
    target: Optional[str],
    source_type: Optional[str],
    target_type: Optional[str],
    src_aliases: Sequence[str],
    tgt_aliases: Sequence[str],
) -> Tuple[List[str], bool]:
    """Detect disease-inducing animal models, adverse toxicity inversion, and lab reagent/vehicle usage."""
    extra_cautions: List[str] = []
    extra_reagent = False
    st_canon = entity_align.canonicalize_entity_type(source_type) if source_type else ""
    tt_canon = entity_align.canonicalize_entity_type(target_type) if target_type else ""
    src_low = _clean_ws(source).casefold()
    tgt_low = _clean_ws(target).casefold() if target else ""
    low_text = full_text.casefold()

    # 1. Inducible knock-in / knock-out / Cre-loxP mouse switch triggered by tamoxifen/doxycycline/tetracycline
    if src_low in {"tamoxifen", "4-hydroxytamoxifen", "doxycycline", "tetracycline"}:
        if re.search(
            r"\b(?:knock-?in|knock-?out|allelic\s+switch|inducible\s+['\"]?switch['\"]?|flox(?:ed)?|cre-?er(?:t2?)?|cre\s*/\s*loxp?|[a-z][a-z0-9]{1,8}(?:iko|cko))\b",
            low_text,
        ) and re.search(
            rf"\b{re.escape(src_low)}\s+(?:administration|injection|treatment|induction|chow|diet|gavage)\b|\bafter\s+{re.escape(src_low)}\b",
            low_text,
        ):
            extra_reagent = True

    # 2. Lab vehicle / lentiviral selection / 3D matrix reagents & endogenous "<reagent>-sensitive aminopeptidase" collision
    if st_canon in {"", "Chemical"} and src_low in LAB_VEHICLE_OR_SELECTION_REAGENTS:
        no_clinical_repurpose = not re.search(
            rf"\b(?:clinical\s+trial|phase\s+[123i]+|repurpos\w*\s+{re.escape(src_low)}|therapeutic\s+efficacy\s+of\s+{re.escape(src_low)})\b",
            low_text,
        )
        if re.search(rf"\b{re.escape(src_low)}[-\s]+sensitive\s+aminopeptidase\b", low_text):
            extra_cautions.append("EXPERIMENTAL_REAGENT_OR_VEHICLE")
        elif src_low == "matrigel" and no_clinical_repurpose:
            extra_cautions.append("EXPERIMENTAL_REAGENT_OR_VEHICLE")
        elif re.search(
            r"\b(?:lentivir\w*|retrovir\w*|shrna|sirna|crispr|cas9|knock-?out|knock-?down|"
            r"genetic\s+(?:silencing|disruption)|puromycin\s+incorporation|stably\s+overexpress\w*|"
            r"transfect\w*|transduc\w*|vehicle\s+control|0\.1%\s*dmso|disaggregating\s+agent|"
            r"dmso\s+addition|culture\s+media|microraman|spheroid\w*|organoid\w*|"
            r"suspension\s+cultures?|culture\s+system|3d\s+culture|transwell|boyden|"
            r"basement\s+membrane|extracellular\s+matrix)\b",
            low_text,
        ) and no_clinical_repurpose:
            extra_cautions.append("EXPERIMENTAL_REAGENT_OR_VEHICLE")

    # 3. Concomitant bacterial abscess / antimicrobial MIC / analytical sensor interference on non-infectious tumor/neuro target
    if st_canon in {"", "Chemical"} and tgt_low and re.search(
        r"\b(?:cancer|carcinoma|adenocarcinoma|glioblastoma|glioma|sarcoma|lymphoma|leukemia|melanoma|alzheimer|parkinson)\b",
        tgt_low,
    ):
        if src_low in {"amoxicillin", "ampicillin", "penicillin", "piperacillin", "ceftriaxone", "meropenem", "vancomycin", "clindamycin"}:
            if re.search(
                r"\b(?:brain\s+abscess|cerebral\s+abscess|actinomycosis|listeria|propionibacterium|"
                r"minimum\s+inhibitory\s+concentration|antimicrobial\s+susceptibility|post-?surgery\s+.*?abscess|"
                r"photoelectrochemical|multi-electrode|sensing\s+platform|detection\s+limit)\b",
                low_text,
            ):
                extra_cautions.append("EXPERIMENTAL_REAGENT_OR_VEHICLE")

    # 4. Experimental animal disease-inducing model chemical (e.g. Streptozotocin/CCl4/Bleomycin/LPS/MPTP/DSS models)
    if st_canon in {"", "Chemical"}:
        src_syns = _entity_synonyms_for_grounding(source)
        src_terms = list(dict.fromkeys(
            [re.escape(s.casefold()) for s in src_syns if len(s) >= 2]
            + [re.escape(a.casefold()) for a in src_aliases if len(a) >= 2]
        )) or [re.escape(src_low)]
        src_pat = "(?:" + "|".join(src_terms) + ")"
        is_model_chem = any(s.casefold() in DISEASE_MODEL_CHEMICALS for s in src_syns) or src_low in DISEASE_MODEL_CHEMICALS
        if is_model_chem or re.search(
            rf"\b{src_pat}[-\s]+induced\s+(?:[a-z0-9-]+\s+){{0,2}}(?:diabetic|diabetes|hyperglycemia|parkinson\w*|colitis|fibrosis|injury|sepsis|endotoxemia|epilepsy|asthma|arthritis)\s+(?:models?|mice|rats|dogs|animals|rodents)\b",
            low_text,
        ):
            if src_low in {"lipopolysaccharide", "lps", "endotoxin"} and re.search(
                r"\b(?:sepsis|septic\s+shock|endotoxemia)\b",
                low_text,
            ):
                extra_cautions.append("DISEASE_INDUCING_MODEL")
            elif re.search(
                rf"\b(?:{src_pat}(?:\s*\([a-z0-9-]+\))?(?:\s+and\s+cecal\s+ligation\s+and\s+puncture)?[-\s]+induced\s+(?:[a-z0-9-]+\s+){{0,3}}(?:diabetic|diabetes|hyperglycemia|parkinson\w*|colitis|fibrosis|injury|sepsis|endotoxemia|epilepsy|asthma|arthritis|demyelination)|"
                rf"induc(?:e|ed|ing|tion)\s+of\s+(?:[a-z0-9-]+\s+){{0,3}}(?:diabetes|hyperglycemia|colitis|fibrosis|parkinson\w*|sepsis|injury).*?\b(?:using|with|by)\b.*?{src_pat}|"
                rf"(?:diabetes|hyperglycemia|colitis|fibrosis|parkinson\w*|sepsis|injury)\s+(?:(?:was|were)\s+)?induced\s+(?:[^.;]{{0,45}}\b)?(?:using|with|by)\s+{src_pat}|"
                rf"{src_pat}\b[^.;]{{0,40}}\bto\s+induce\s+(?:[a-z0-9-]+\s+){{0,3}}(?:diabetes|hyperglycemia|colitis|fibrosis|parkinson\w*|sepsis|injury)|"
                rf"model\s+of\s+(?:[a-z0-9-]+\s+){{0,3}}(?:diabetes|colitis|fibrosis|parkinson\w*|sepsis).*?{src_pat}|"
                rf"(?:the\s+)?{src_pat}\s+(?:animal\s+|mouse\s+|rat\s+|rodent\s+)?models?\b|"
                rf"(?:mice|rats|animals|rodents)\s+were\s+(?:treated|injected|challenged|administered)\s+with\s+(?:[^.;]{{0,45}}\b)?{src_pat}\b|"
                rf"{src_pat}[-\s]+(?:treated|injected|challenged)\s+(?:diabetic\s+|fibrotic\s+|septic\s+|colitic\s+)?(?:mice|rats|animals|rodents)\b|"
                rf"(?:mouse|rat|rodent|animal)\s+models?\s+of\s+(?:[a-z0-9-]+\s+){{0,2}}(?:fibrosis|colitis|diabetes|parkinson\w*|sepsis)\b|"
                rf"{src_pat}\s+(?:is|are)\s+(?:an\s+\w+\s+that\s+produces\s+.*?|widely\s+used\s+to\s+(?:induce|produce)))",
                low_text,
            ):
                extra_cautions.append("DISEASE_INDUCING_MODEL")

    # 5. Drug-induced adverse event / toxicity / increased disease risk (polarity -> negative)
    if st_canon in {"", "Chemical"} and tt_canon in {"", "Disease", "Phenotype"} and tgt_low and "DISEASE_INDUCING_MODEL" not in extra_cautions:
        src_syns = _entity_synonyms_for_grounding(source)
        src_terms = list(dict.fromkeys(
            [re.escape(s.casefold()) for s in src_syns if len(s) >= 2]
            + [re.escape(a.casefold()) for a in src_aliases if len(a) >= 2]
        )) or [re.escape(src_low)]
        tgt_syns = _entity_synonyms_for_grounding(target or "")
        tgt_terms = list(dict.fromkeys(
            [re.escape(t.casefold()) for t in tgt_syns if len(t) >= 3]
            + [re.escape(a.casefold()) for a in tgt_aliases if len(a) >= 2]
        ))
        src_pat = "(?:" + "|".join(src_terms) + ")"
        tgt_pat = "(?:" + "|".join(tgt_terms) + ")" if tgt_terms else re.escape(tgt_low)
        therapeutic_indication_cue = bool(
            re.search(
                rf"\b(?:first-line\s+|second-line\s+|neoadjuvant\s+|adjuvant\s+)?treatment\s+(?:of|for)\s+(?:[^.;]{{0,90}})?\b{tgt_pat}\b"
                rf"|\b{src_pat}\s+(?:plus|added\s+to|combined\s+with|versus|with)\s+[^.;]{{0,70}}\bin\s+(?:previously\s+(?:treated|untreated)\s+)?(?:patients\s+with\s+)?(?:[^.;]{{0,70}})?\b{tgt_pat}\b(?!\s+events?\b)"
                rf"|\b{src_pat}\s+in\s+(?:previously\s+(?:treated|untreated)\s+)?(?:patients\s+with\s+|adults\s+with\s+|persons\s+with\s+)?[a-z0-9 ,/-]{{0,70}}\b{tgt_pat}\b(?!\s+events?\b)"
                rf"|\befficacy\s+and\s+safety\s+of\s+{src_pat}\b[^.;]{{0,120}}\b{tgt_pat}\b",
                low_text,
            )
        )
        protective_cue = therapeutic_indication_cue or bool(
            re.search(
                rf"\b(?:attenuat\w*|prevent\w*|protect\w*|ameliorat\w*|improv\w*|alleviat\w*|reliev\w*|reduc\w*\s+risk|lower\w*\s+risk)\b[^.;]{{0,80}}\b{tgt_pat}\b"
                rf"|\b(?:apoptosis|ferroptosis|cytotoxicity)\s+(?:suppress\w*|inhibit\w*)\s+{tgt_pat}\b"
                rf"|\bsignificantly\s+reduc\w*\s+{tgt_pat}\s+(?:tumor\s+)?growth\b",
                low_text,
            )
            and not re.search(r"\b(?:pharmacovigilance|vigibase|case\s+report|ror\s*=)\b", low_text)
        )
        if not protective_cue:
            adverse_adj = r"(?:(?:acute|severe|fulminant|fatal|chronic|autoimmune|immune-mediated|immune|reversible|new-onset|life-threatening|clinical|subclinical|symptomatic)\s+){0,2}"
            adverse_hit = bool(
                re.search(rf"\b(?:{src_pat}|drug|antipsychotic|neuroleptic|medication)[-\s]+(?:induced|associated|related|triggered)\s+{adverse_adj}{tgt_pat}\b", low_text)
                or re.search(rf"\b{tgt_pat}\s+(?:by\s+{src_pat}|exacerbation\s+associated\s+with\s+{src_pat})\b", low_text)
                or re.search(rf"\b{tgt_pat}\b[^.;]{{0,90}}\bafter\s+(?:a\s+)?(?:single\s+)?(?:administration|dose|infusion|initiation)\s+of\s+{src_pat}\b", low_text)
                or re.search(rf"\b(?:developed|diagnosed\s+with|onset\s+of|fatal)\s+{adverse_adj}{tgt_pat}\b[^.]*\bafter\s+(?:a\s+single\s+administration\s+of\s+|receiving\s+|treatment\s+with\s+)?{src_pat}\b", low_text)
                or re.search(rf"\bafter\s+(?:a\s+single\s+administration\s+of\s+|receiving\s+)?{src_pat}\b[^.]*\b(?:developed|onset\s+of|fatal)\s+{adverse_adj}{tgt_pat}\b", low_text)
                or re.search(rf"\b(?:known\s+|adverse\s+|extrapyramidal\s+)?side\s+effects?\s+of\s+{src_pat}\b", low_text)
                or (
                    re.search(
                        r"\b(?:immune-related\s+adverse\s+events?|iraes?|(?:treatment|drug)[-\s]+related\s+(?:adverse\s+events?|deaths?|toxicit\w*)|"
                        r"adverse\s+drug\s+(?:events?|reactions?)|(?:known\s+)?safety\s+issues?|"
                        r"pharmacovigilance|vigibase|disproportionality\s+analysis|cardio-?vascular\s+(?:toxicity|safety|risk|events?)|"
                        r"cardiotoxicity|hepatotoxicity|nephrotoxicity|black\s+box\s+warning)\b",
                        low_text,
                    )
                    and re.search(rf"\b{tgt_pat}\b", low_text)
                )
                or re.search(
                    rf"\b(?:associated\s+with\s+(?:a\s+|an\s+|the\s+)?)?(?:increased|higher|highest|high|elevated|greater|excess)\s+"
                    rf"(?:incidence\s+of\s+|rates?\s+of\s+)?(?:risk\s+of\s+)?(?:reporting\s+|developing\s+|incident\s+)?{tgt_pat}\b",
                    low_text,
                )
                or re.search(rf"\bincidence\s+of\s+{tgt_pat}\s+was\s+(?:lower\b[^.]*\bthan\s+[^.]*\b{src_pat}|higher\b[^.]*\b{src_pat})\b", low_text)
                or re.search(rf"\brisk\s+of\s+(?:reporting\s+|developing\s+|incident\s+)?(?:dementia|{tgt_pat})\s+(?:for|with|on|in\s+patients|hospitalization)\b", low_text)
                or (
                    tgt_low in IATROGENIC_TOXICITY_TARGETS
                    and (
                        len(low_text.strip()) < 80
                        or bool(re.search(r"\b(?:safety|adverse|side\s+effects?|extrapyramidal|toxicity|monitoring|discontinu\w*|stopped|withdrawn)\b", low_text))
                    )
                )
            )
            if adverse_hit:
                extra_cautions.append("ADVERSE_OR_TOXICITY")

    return extra_cautions, extra_reagent


def _analyze_text_evidence(
    title: str,
    body: str,
    *,
    source: str,
    target: Optional[str] = None,
    source_type: Optional[str] = None,
    target_type: Optional[str] = None,
    origin: str = "",
    has_results: bool = False,
    scope_terms: Optional[Sequence[str]] = None,
    pub_types: Optional[Sequence[str]] = None,
    trial_status: str = "",
) -> Dict[str, Any]:
    """Select the most informative sentence and infer relation, polarity, and cautions."""
    clean_title = _clean_ws(title)
    clean_body = _clean_ws(body)
    full_text = ". ".join(x for x in [clean_title, clean_body] if x)
    sentences = _split_sentences(clean_body)
    if clean_title:
        sentences = [clean_title] + sentences

    src_aliases = _extract_inline_abbreviations(full_text, source)
    tgt_aliases = _extract_inline_abbreviations(full_text, target) if target else []
    src_syns = _entity_synonyms_for_grounding(source)
    tgt_syns = _entity_synonyms_for_grounding(target) if target else []

    def _matches_src(txt: str) -> bool:
        return any(_entity_or_alias_matches(s, src_aliases, txt) for s in src_syns)

    def _matches_tgt(txt: str) -> bool:
        return bool(target) and any(_entity_or_alias_matches(t, tgt_aliases, txt) for t in tgt_syns)

    best_sentence = clean_title or full_text[:320]
    best_score = -1.0
    scope_list = list(scope_terms or [])
    negative_sentences: List[Tuple[float, str, List[str]]] = []

    st_canon = entity_align.canonicalize_entity_type(source_type) if source_type else ""
    _clause_split_re = re.compile(
        r";\s*|\s*,\s*(?:whereas|while|although|though|however|but)\b|\b(?:whereas|while|however)\b",
        flags=re.I,
    )
    _chem_anaphora_re = re.compile(
        r"\b(?:treatment|therapy|administration|infusion|dosing|regimen|intervention|exposure|drug|agent|medication|compound|monotherapy|combination|clinical\s+use|routine\s+use)\b",
        flags=re.I,
    )
    _gene_anaphora_re = re.compile(
        r"\b(?:the|this)\s+(?:gene|protein|variant|polymorphism|mutation|snp|allele|genotype|locus)\b",
        flags=re.I,
    )
    _clinical_outcome_anaphora_re = re.compile(
        r"\b(?:treatment|therapy|administration|infusion|dosing|regimen|intervention|combination|monotherapy|drug|agent|medication|compound|"
        r"clinical\s+use|routine\s+use|survival\s+(?:benefit|advantage)|overall\s+survival|progression-free\s+survival|"
        r"primary\s+endpoint|secondary\s+endpoint|efficacy|placebo|between\s+(?:the\s+)?(?:two\s+|treatment\s+)?(?:groups|arms))\b",
        flags=re.I,
    )
    _generic_assoc_neg_re = re.compile(
        r"\bnot\s+(?:statistically\s+)?(?:significantly\s+)?(?:associated|related|correlated)\b"
        r"|\bno\s+(?:statistically\s+)?(?:significant\s+)?association\b"
        r"|\black(?:ed|s)?\s+of\s+association\b",
        flags=re.I,
    )
    _other_covariate_subj_re = re.compile(
        r"\b(?:age|sex|gender|race|ethnicity|bmi|body\s+mass\s+index|smoking)\b[^,;]{0,25}"
        r"\b(?:did\s+not|was\s+not|were\s+not|showed\s+no|failed\s+to)\b",
        flags=re.I,
    )

    def _clause_negation_applies(clause: str, label: str, *, full_sent: str) -> bool:
        if label in {"RETRACTED", "EXPRESSION_OF_CONCERN", "TRIAL_STOPPED"}:
            return True
        if _matches_src(clause):
            return True
        if label == "NOT_SUPPORTED":
            return bool(
                not target
                or _matches_tgt(full_sent)
                or re.search(r"\b(?:use|clinical\s+use|routine\s+use|treatment|therapy|administration|utilization)\b", clause, flags=re.I)
            )
        # Generic association negations ("metabolic/mTOR alterations were not associated with glioma classification")
        # must mention the queried source (checked above) or an explicit anaphoric reference to the queried entity.
        if label == "NOT_ASSOCIATED" or (label in {"NO_EFFECT_OR_ASSOCIATION", "LACK_OF_EFFICACY"} and _generic_assoc_neg_re.search(clause)):
            if re.search(r"\bnot\s+(?:statistically\s+)?(?:significantly\s+)?(?:effective|beneficial)\b", clause, flags=re.I):
                return bool(_chem_anaphora_re.search(clause) or _clinical_outcome_anaphora_re.search(clause))
            if st_canon in {"Gene", "Protein", "Mutation"}:
                return bool(_gene_anaphora_re.search(clause))
            return bool(_chem_anaphora_re.search(clause))
        if label == "ANTAGONISTIC":
            return False
        if _other_covariate_subj_re.search(clause):
            return False
        return bool(_clinical_outcome_anaphora_re.search(clause))

    def _collect_applicable_cautions(sent: str) -> List[str]:
        found: List[str] = []
        if not sent:
            return found
        clauses = [c.strip() for c in _clause_split_re.split(sent) if c and c.strip()] or [sent]
        for pat, label in NEGATIVE_OR_CAUTION_PATTERNS:
            if label in found or not re.search(pat, sent, flags=re.I):
                continue
            matching_clauses = [c for c in clauses if re.search(pat, c, flags=re.I)] or [sent]
            if any(_clause_negation_applies(c, label, full_sent=sent) for c in matching_clauses):
                found.append(label)
        return found

    for idx, sent in enumerate(sentences):
        score = 0.0
        src_hit = _matches_src(sent)
        tgt_hit = _matches_tgt(sent)
        if src_hit:
            score += 3.0
        if tgt_hit:
            score += 3.5
        for term in scope_list:
            if _entity_matches_text(term, sent):
                score += 1.2
        if POSITIVE_CUE_RE.search(sent):
            score += 2.0
        sent_cautions = _collect_applicable_cautions(sent)
        if sent_cautions:
            score += 2.5
            # Track negative/conclusion sentences mentioning source, target, or explicit conclusions
            neg_rank = (3.0 if src_hit else 0.0) + (3.0 if tgt_hit else 0.0) + (1.5 if idx >= max(1, len(sentences) - 3) else 0.0) + len(sent_cautions)
            negative_sentences.append((neg_rank, sent, sent_cautions))
        if 40 <= len(sent) <= 380:
            score += 0.5
        if score > best_score:
            best_score = score
            best_sentence = sent

    cautions: List[str] = []
    pub_type_str = " ".join(str(x) for x in (pub_types or [])).lower()
    if "retract" in pub_type_str or re.match(r"^\s*\[?retract(?:ed|ion)\b", clean_title, flags=re.I):
        cautions.append("RETRACTED")
    if "expression of concern" in pub_type_str:
        cautions.append("EXPRESSION_OF_CONCERN")
    status_upper = str(trial_status or "").strip().upper()
    if status_upper in {"TERMINATED", "WITHDRAWN", "SUSPENDED"}:
        cautions.append(f"TRIAL_{status_upper}")

    # Detect inducible experimental tool-reagent usage, animal disease models, vehicles, and adverse toxicity
    reagent_only = bool(REAGENT_INDUCIBLE_RE.search(full_text))
    special_cautions, extra_reagent = _detect_special_cautions(
        full_text,
        source=source,
        target=target,
        source_type=source_type,
        target_type=target_type,
        src_aliases=src_aliases,
        tgt_aliases=tgt_aliases,
    )
    if extra_reagent:
        reagent_only = True
    for sc in special_cautions:
        if sc not in cautions:
            cautions.append(sc)

    # Surface the strongest negative/caution conclusion sentence from the abstract even if the title won tie-break
    if negative_sentences:
        negative_sentences.sort(key=lambda item: -item[0])
        top_neg_rank, top_neg_sent, top_neg_labels = negative_sentences[0]
        if top_neg_rank >= 2.5:
            for lbl in top_neg_labels:
                if lbl not in cautions:
                    cautions.append(lbl)
            if top_neg_sent not in best_sentence:
                if best_sentence == clean_title and len(best_sentence) + len(top_neg_sent) <= 440:
                    best_sentence = f"{best_sentence} | {top_neg_sent}"
                else:
                    best_sentence = top_neg_sent

    if len(best_sentence) > 460:
        best_sentence = best_sentence[:457].rstrip() + "..."

    inspect_window = f"{clean_title} {best_sentence}"
    for seg in (clean_title, best_sentence):
        for label in _collect_applicable_cautions(seg):
            if label not in cautions:
                cautions.append(label)

    inferred_relation = "co_mentioned"
    if "ADVERSE_OR_TOXICITY" in cautions:
        inferred_relation = "causally_related_to"
    else:
        src_bound_sents = [s for s in [clean_title, best_sentence] if s and _matches_src(s)]
        rel_window = " ".join(src_bound_sents)
        if rel_window:
            for pat, rel_name in RELATION_INFERENCE_RULES:
                if re.search(pat, rel_window, flags=re.I):
                    inferred_relation = rel_name
                    break

    # ClinicalTrials protocol registrations without posted negative/terminated flags are unverified trial protocols
    is_protocol_only = False
    if origin == "web_clinical_trial" and not cautions and not has_results:
        cautions.append("TRIAL_PROTOCOL_ONLY")
        is_protocol_only = True
    elif origin == "web_clinical_trial" and not cautions and has_results:
        # Even when hasResults=True, briefSummary only holds pre-trial protocol hypotheses unless outcome text is fetched
        cautions.append("TRIAL_PROTOCOL_ONLY")
        is_protocol_only = True

    has_cue = bool(POSITIVE_CUE_RE.search(inspect_window)) or inferred_relation != "co_mentioned"
    neg_or_noise_cautions = [c for c in cautions if c != "TRIAL_PROTOCOL_ONLY"]
    if neg_or_noise_cautions:
        polarity = "negative"
    elif is_protocol_only:
        polarity = "neutral"
    else:
        polarity = "positive"

    return {
        "snippet": best_sentence,
        "inferred_relation": inferred_relation,
        "has_relation_cue": has_cue,
        "polarity": polarity,
        "cautions": cautions,
        "reagent_only": reagent_only,
        "source_in_snippet": _matches_src(inspect_window),
        "target_in_snippet": _matches_tgt(inspect_window),
    }


def _normalize_mesh_term(term: str) -> str:
    cleaned = _clean_ws(term)
    # Convert inverted MeSH headings like "Neoplasms, Pancreatic" only when unambiguous;
    # keep established ontology labels like "Diabetes Mellitus, Type 2".
    if "," in cleaned and not re.search(r"\bType\s+[0-9IVX]+\b", cleaned, flags=re.I):
        parts = [p.strip() for p in cleaned.split(",", 1)]
        if len(parts) == 2 and len(parts[1].split()) <= 2 and parts[0].lower() in {"neoplasms", "carcinoma", "adenocarcinoma", "diseases"}:
            return f"{parts[1]} {parts[0]}".strip()
    return cleaned


_NON_DRUG_INTERVENTION_RE = re.compile(
    r"^(?:placebo\b|vehicle\b|saline\b|normal\s+saline\b|sham\b|control\b|"
    r"standard\s+of\s+care\b|best\s+supportive\s+care\b|usual\s+care\b|active\s+comparator\b|"
    r"no\s+intervention\b|no\s+treatment\b|observation\b|watchful\s+waiting\b|"
    r"cohort\b|group\s+[a-z0-9ivx]+\b|arm\s+[a-z0-9ivx]+\b|"
    r"biopsy\b|biospecimen\b|blood\s+(?:draw|sample|collection)\b|"
    r"questionnaire\b|survey\b|counseling\b|dietary\b|exercise\b)|"
    r"\b(?:campaign|procedure|surgery|resection|radiotherapy|radiation\s+therapy|"
    r"diagnostic\s+test|questionnaire|placebo|culture\s+media|hydrogels?)\b",
    flags=re.I,
)

_NON_CHEM_SUBSTANCE_RE = re.compile(
    r"\b(?:"
    r"compounds?|transporters?|channels?|phosphatases?|transferases?|synthases?|"
    r"dehydrogenases?|oxidases?|reductases?|proteases?|polymerases?|nucleases?|"
    r"dismutases?|autoantibodies|autoantigens?|[a-z]{4,}ases?|"
    r"catalase|chromatin|histones?|dna|rna|mrna|sirna|shrna|mirna|"
    r"glucose|water|oxygen|sodium\s+chloride"
    r")\b",
    flags=re.I,
)


def _clean_structured_substance_name(raw_name: str) -> str:
    s = _clean_ws(raw_name)
    if not s:
        return ""
    s = re.sub(
        r"^(?:drug|biological|procedure|device|behavioral|genetic|radiation|dietary\s+supplement|combination\s+product|diagnostic\s+test|other)\s*:\s*",
        "",
        s,
        flags=re.I,
    ).strip()
    if "(" in s and ")" not in s:
        s = s.split("(", 1)[0].strip()
    if ")" in s and "(" not in s:
        s = s.split(")", 1)[0].strip()
    s = re.sub(
        r"\(\s*\d+(?:\.\d+)?\s*(?:mg|mcg|ug|g|ml|iu|units?|mmol|%)\b[^)]*\)",
        "",
        s,
        flags=re.I,
    ).strip()
    s = re.sub(
        r"\s+\d+(?:\.\d+)?\s*(?:mg|mcg|ug|g|ml|iu|units?|mmol)(?:/m2|/m\^2|/kg|/day|/d|/wk)?\b.*$",
        "",
        s,
        flags=re.I,
    ).strip()
    s = re.sub(r"\s+oral\s+(?:tablet|capsule|solution|suspension)s?$", "", s, flags=re.I).strip()
    return _strip_outer_punct(s)


def _classify_structured_substance(raw_name: str) -> Tuple[str, Optional[str]]:
    clean = _clean_structured_substance_name(raw_name)
    if not clean or len(clean) < 2 or len(clean) > 85:
        return clean, None
    if clean.casefold() in GENERIC_MESH_BLACKLIST:
        return clean, None
    prot_m = SPECIFIC_MESH_PROTEIN_RE.match(clean)
    if prot_m:
        sym = prot_m.group(1).strip(" -")
        if (
            re.fullmatch(r"[A-Za-z][A-Za-z0-9-]{1,10}", sym)
            and sym.upper() not in COMMON_NON_GENE_UPPER
            and (any(c.isdigit() for c in sym) or sym.upper() == sym)
        ):
            return sym, "Gene"
        return clean, None
    if (
        BROAD_MESH_SUBSTANCE_CLASS_RE.search(clean)
        or _NON_DRUG_INTERVENTION_RE.search(clean)
        or _NON_CHEM_SUBSTANCE_RE.search(clean)
    ):
        return clean, None
    return clean, "Chemical"


_MESH_NON_PATHWAY_ENTITY_RE = re.compile(
    r"\b(?:proteins?|receptors?|genes?|enzymes?|factors?|inhibitors?|antigens?|antibodies|kinases?|channels?)\b",
    flags=re.I,
)


def _extract_open_targets_from_record(
    record: Dict[str, Any],
    *,
    source: str,
    target_type: Optional[str],
    max_targets: int = 2,
) -> List[Tuple[str, str, str]]:
    """Extract (target_name, target_type, target_id) candidates when no explicit target was supplied."""
    tt = str(target_type or "").strip()
    tt_low = tt.lower()
    out: List[Tuple[str, str, str]] = []
    seen: set[str] = set()
    prose_pool = ". ".join(
        _clean_ws(record.get(k, ""))
        for k in ("title", "abstract", "snippet_hint")
        if _clean_ws(record.get(k, ""))
    )

    def add_candidate(name: str, inferred_type: str, cid: str = "", *, require_prose: bool = False) -> None:
        clean_name = _strip_outer_punct(name)
        if not clean_name or len(clean_name) < 2 or len(clean_name) > 90:
            return
        low = clean_name.casefold()
        if low in GENERIC_MESH_BLACKLIST:
            return
        if _entity_matches_text(source, clean_name) and len(clean_name) <= len(source) + 4:
            return
        if require_prose and prose_pool and not any(
            _entity_matches_text(syn, prose_pool) for syn in _entity_synonyms_for_grounding(clean_name)
        ):
            return
        if low in seen:
            return
        seen.add(low)
        resolved_type = entity_align.canonicalize_entity_type(tt or inferred_type or "Other")
        resolved_id = cid if cid.startswith("WEB_CTX:") else entity_align.make_web_entity_id(resolved_type, clean_name)
        out.append((clean_name, resolved_type, resolved_id))

    # 1. ClinicalTrials structured fields
    if record.get("provider") == "ClinicalTrials":
        if tt_low in {"", "disease", "phenotype"}:
            for cond in record.get("conditions", []) or []:
                add_candidate(cond, "Disease")
        if tt_low in {"", "chemical"}:
            ct_intrs = record.get("drug_interventions") if "drug_interventions" in record else record.get("interventions")
            for intr in ct_intrs or []:
                sub_name, sub_type = _classify_structured_substance(str(intr or ""))
                if sub_type == "Chemical":
                    add_candidate(sub_name, "Chemical")

    # 2. PubMed / EuropePMC structured Chemicals & MeSH (require prose grounding so invisible index tags never leak)
    req_lit_prose = record.get("provider") != "ClinicalTrials"
    if tt_low in {"", "chemical", "gene", "protein"}:
        for chem_name, chem_id in record.get("chemicals", []) or []:
            sub_name, sub_type = _classify_structured_substance(str(chem_name or ""))
            if not sub_type:
                continue
            if tt_low == "chemical" and sub_type == "Chemical":
                add_candidate(sub_name, "Chemical", chem_id, require_prose=req_lit_prose)
            elif tt_low in {"gene", "protein"} and sub_type == "Gene":
                add_candidate(sub_name, tt or "Gene", chem_id, require_prose=req_lit_prose)
            elif not tt_low:
                add_candidate(sub_name, sub_type, chem_id, require_prose=req_lit_prose)

    for mesh_name, mesh_id in record.get("mesh_terms", []) or []:
        norm_mesh = _normalize_mesh_term(mesh_name)
        if norm_mesh.casefold() in GENERIC_MESH_BLACKLIST:
            continue
        is_valid_pathway_mesh = bool(PATHWAY_KEYWORDS_RE.search(norm_mesh) and not _MESH_NON_PATHWAY_ENTITY_RE.search(norm_mesh))
        if tt_low == "disease":
            if DISEASE_KEYWORDS_RE.search(norm_mesh):
                add_candidate(norm_mesh, "Disease", mesh_id, require_prose=req_lit_prose)
        elif tt_low == "cell":
            if CELL_KEYWORDS_RE.search(norm_mesh):
                add_candidate(norm_mesh, "Cell", mesh_id, require_prose=req_lit_prose)
        elif tt_low in {"pathway", "process", "function"}:
            if is_valid_pathway_mesh:
                add_candidate(norm_mesh, tt or "Pathway", mesh_id, require_prose=req_lit_prose)
        elif not tt_low:
            inferred = "Disease" if DISEASE_KEYWORDS_RE.search(norm_mesh) else ("Cell" if CELL_KEYWORDS_RE.search(norm_mesh) else ("Pathway" if is_valid_pathway_mesh else "Other"))
            if inferred != "Other":
                add_candidate(norm_mesh, inferred, mesh_id, require_prose=req_lit_prose)

    if len(out) >= max_targets:
        return out[:max_targets]

    # 3. Unindexed / 2025+ paper & web text extraction fallback
    text_pool = f"{record.get('title', '')}. {record.get('snippet_hint', '') or record.get('abstract', '')[:500]}"
    if tt_low in {"disease", "phenotype"}:
        for match in re.finditer(
            r"\b(?:[A-Za-z0-9-]+\s+){0,3}(?:cancer|carcinoma|adenocarcinoma|glioblastoma|glioma|sarcoma|lymphoma|leukemia|melanoma|diabetes(?:\s+mellitus)?|malaria|syndrome|disease|fibrosis|asthma)\b",
            text_pool,
            flags=re.I,
        ):
            phrase = match.group(0).strip()
            phrase = re.sub(
                r"^(?:(?:the|a|an|and|or|in|on|of|for|with|to|by|from|vs|versus|human|mouse|patients|untreated|treated|advanced|metastatic|primary|recurrent|relapsed|refractory)\s+)+",
                "",
                phrase,
                flags=re.I,
            ).strip()
            if len(phrase) >= 4:
                add_candidate(phrase, tt or "Disease")
                if len(out) >= max_targets:
                    break
    elif tt_low == "cell":
        for match in CELL_KEYWORDS_RE.finditer(text_pool):
            phrase = match.group(0).strip()
            if _is_valid_cell_phrase(phrase):
                add_candidate(phrase, "Cell")
                if len(out) >= max_targets:
                    break
    elif tt_low in {"pathway", "process", "function"}:
        for match in PATHWAY_KEYWORDS_RE.finditer(text_pool):
            phrase = _sanitize_pathway_phrase(match.group(0).strip(), source=source)
            if phrase:
                add_candidate(phrase, tt or "Pathway")
                if len(out) >= max_targets:
                    break
    elif tt_low in {"gene", "protein"}:
        for tok in re.findall(r"\b[A-Z][A-Z0-9-]{1,9}(?:α|β|γ|1|2|3)?\b", text_pool):
            clean_tok = tok.strip("-")
            if (
                len(clean_tok) >= 3
                and clean_tok.upper() not in COMMON_NON_GENE_UPPER
                and clean_tok.upper() not in _MECH_UPPER_STOPWORDS
                and not clean_tok.isdigit()
                and not re.match(r"^(?:NCT|PMID|19|20)\d+$", clean_tok)
            ):
                add_candidate(clean_tok, tt or "Gene")
                if len(out) >= max_targets:
                    break

    return out[:max_targets]


def search_pubmed(
    query: str,
    *,
    max_results: int = 5,
    year_from: Optional[int] = None,
    timeout: float = DEFAULT_WEB_TIMEOUT,
    proxy_mode: str = DEFAULT_WEB_PROXY_MODE,
) -> List[Dict[str, Any]]:
    """Query NCBI PubMed E-utilities without an API key."""
    esearch_url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
    params: Dict[str, Any] = {
        "db": "pubmed",
        "term": query,
        "retmax": max(1, min(int(max_results), 15)),
        "sort": "relevance",
        "retmode": "json",
    }
    if year_from:
        params["mindate"] = str(int(year_from))
        params["maxdate"] = "3000"
        params["datetype"] = "pdat"

    es_resp = _http_request(esearch_url, params=params, timeout=timeout, proxy_mode=proxy_mode)
    id_list = (es_resp.json().get("esearchresult") or {}).get("idlist") or []
    if not id_list:
        return []

    efetch_url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
    ef_resp = _http_request(
        efetch_url,
        params={"db": "pubmed", "id": ",".join(id_list), "retmode": "xml"},
        timeout=timeout,
        proxy_mode=proxy_mode,
    )
    root = ET.fromstring(ef_resp.text)
    records: List[Dict[str, Any]] = []

    for article in root.findall(".//PubmedArticle"):
        pmid = _clean_ws(article.findtext(".//MedlineCitation/PMID"))
        title_el = article.find(".//ArticleTitle")
        title = _clean_ws("".join(title_el.itertext())) if title_el is not None else ""
        abs_parts: List[str] = []
        for ab in article.findall(".//Abstract/AbstractText"):
            label = ab.attrib.get("Label")
            txt = _clean_ws("".join(ab.itertext()))
            if txt:
                abs_parts.append(f"{label}: {txt}" if label and label.upper() not in {"UNLABELLED", "ABSTRACT"} else txt)
        abstract = " ".join(abs_parts)
        journal = _clean_ws(article.findtext(".//Journal/Title") or article.findtext(".//MedlineJournalInfo/MedlineTA"))
        year_raw = (
            article.findtext(".//JournalIssue/PubDate/Year")
            or article.findtext(".//ArticleDate/Year")
            or article.findtext(".//JournalIssue/PubDate/MedlineDate")
            or ""
        )
        year_match = re.search(r"\b(19|20)\d{2}\b", year_raw)
        pub_year = year_match.group(0) if year_match else ""
        pub_types = [_clean_ws(pt.text) for pt in article.findall(".//PublicationTypeList/PublicationType") if _clean_ws(pt.text)]

        mesh_terms: List[Tuple[str, str]] = []
        for mh in article.findall(".//MeshHeadingList/MeshHeading/DescriptorName"):
            m_name = _clean_ws(mh.text)
            m_ui = _clean_ws(mh.attrib.get("UI", ""))
            if m_name:
                mesh_terms.append((m_name, f"MESH:{m_ui}" if m_ui else ""))

        chemicals: List[Tuple[str, str]] = []
        for ch in article.findall(".//ChemicalList/Chemical/NameOfSubstance"):
            c_name = _clean_ws(ch.text)
            c_ui = _clean_ws(ch.attrib.get("UI", ""))
            if c_name:
                chemicals.append((c_name, f"MESH:{c_ui}" if c_ui else ""))

        records.append(
            {
                "provider": "PubMed",
                "origin": "web_literature",
                "external_id": f"PMID:{pmid}" if pmid else "",
                "url": f"https://pubmed.ncbi.nlm.nih.gov/{pmid}/" if pmid else "",
                "title": title,
                "abstract": abstract,
                "journal": journal,
                "pub_year": pub_year,
                "pub_types": pub_types,
                "mesh_terms": mesh_terms,
                "chemicals": chemicals,
                "query": query,
            }
        )
    return records


def _is_europepmc_breaker_error(exc: Exception) -> bool:
    if isinstance(exc, (requests.Timeout, TimeoutError)):
        return True
    if isinstance(exc, requests.HTTPError):
        resp = getattr(exc, "response", None)
        if getattr(resp, "status_code", None) == 503:
            return True
        if "503" in str(exc):
            return True
    msg = str(exc).casefold()
    return any(tok in msg for tok in ("timed out", "timeout", "503 service unavailable"))


def search_europepmc(
    query: str,
    *,
    max_results: int = 5,
    year_from: Optional[int] = None,
    timeout: float = DEFAULT_WEB_TIMEOUT,
    proxy_mode: str = DEFAULT_WEB_PROXY_MODE,
) -> List[Dict[str, Any]]:
    """Query Europe PMC REST API (core JSON) without an API key."""
    with _EUROPEPMC_CB_LOCK:
        if time.monotonic() < float(_EUROPEPMC_CB_STATE["open_until"]):
            return []

    epmc_query = f"({query}) AND FIRST_PDATE:[{int(year_from)}-01-01 TO 3000-12-31]" if year_from else query
    url = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"
    epmc_timeout = max(0.5, min(float(timeout or DEFAULT_WEB_TIMEOUT), float(EUROPEPMC_MAX_TIMEOUT)))
    req_kwargs: Dict[str, Any] = {
        "params": {
            "query": epmc_query,
            "resultType": "core",
            "pageSize": max(1, min(int(max_results), 15)),
            "format": "json",
        },
        "timeout": epmc_timeout,
        "proxy_mode": proxy_mode,
    }
    if getattr(_http_request, "_supports_total_timeout", False):
        req_kwargs["max_total_timeout"] = epmc_timeout

    try:
        resp = _http_request(url, **req_kwargs)
    except Exception as exc:
        if _is_europepmc_breaker_error(exc):
            with _EUROPEPMC_CB_LOCK:
                _EUROPEPMC_CB_STATE["consecutive_failures"] += 1
                _EUROPEPMC_CB_STATE["last_reason"] = f"{type(exc).__name__}: {exc}"
                if _EUROPEPMC_CB_STATE["consecutive_failures"] >= max(1, int(EUROPEPMC_CB_THRESHOLD)):
                    _EUROPEPMC_CB_STATE["open_until"] = time.monotonic() + float(EUROPEPMC_CB_COOLDOWN_SECONDS)
                    _EUROPEPMC_CB_STATE["trip_count"] += 1
        raise

    with _EUROPEPMC_CB_LOCK:
        _EUROPEPMC_CB_STATE["consecutive_failures"] = 0
        _EUROPEPMC_CB_STATE["open_until"] = 0.0
        _EUROPEPMC_CB_STATE["last_reason"] = ""

    items = ((resp.json().get("resultList") or {}).get("result")) or []
    records: List[Dict[str, Any]] = []
    for item in items:
        pmid = _clean_ws(item.get("pmid"))
        pmcid = _clean_ws(item.get("pmcid"))
        doi = _clean_ws(item.get("doi"))
        ext_id = f"PMID:{pmid}" if pmid else (pmcid or (f"DOI:{doi}" if doi else _clean_ws(item.get("id"))))
        if pmid:
            art_url = f"https://pubmed.ncbi.nlm.nih.gov/{pmid}/"
        elif doi:
            art_url = f"https://doi.org/{doi}"
        else:
            art_url = f"https://europepmc.org/article/{item.get('source', 'MED')}/{item.get('id', '')}"

        pub_types = [
            _clean_ws(pt)
            for pt in ((item.get("pubTypeList") or {}).get("pubType") or [])
            if _clean_ws(pt)
        ]
        mesh_terms: List[Tuple[str, str]] = []
        for mh in ((item.get("meshHeadingList") or {}).get("meshHeading") or []):
            m_name = _clean_ws(mh.get("descriptorName"))
            if m_name:
                mesh_terms.append((m_name, ""))

        chemicals: List[Tuple[str, str]] = []
        for ch in ((item.get("chemicalList") or {}).get("chemical") or []):
            c_name = _clean_ws(ch.get("name"))
            reg = _clean_ws(ch.get("registryNumber"))
            if c_name:
                chemicals.append((c_name, reg if reg and reg != "0" else ""))

        records.append(
            {
                "provider": "EuropePMC",
                "origin": "web_literature",
                "external_id": ext_id,
                "url": art_url,
                "title": _clean_ws(item.get("title")),
                "abstract": _clean_ws(item.get("abstractText")),
                "journal": _clean_ws(item.get("journalTitle") or item.get("bookOrReportDetails", {}).get("publisher")),
                "pub_year": _clean_ws(item.get("pubYear")),
                "pub_types": pub_types,
                "mesh_terms": mesh_terms,
                "chemicals": chemicals,
                "query": epmc_query,
            }
        )
    return records


def search_clinicaltrials(
    source: str,
    *,
    target: Optional[str] = None,
    source_type: Optional[str] = None,
    target_type: Optional[str] = None,
    max_results: int = 4,
    timeout: float = DEFAULT_WEB_TIMEOUT,
    proxy_mode: str = DEFAULT_WEB_PROXY_MODE,
) -> List[Dict[str, Any]]:
    """Query ClinicalTrials.gov API v2 without an API key."""
    url = "https://clinicaltrials.gov/api/v2/studies"
    st_low = str(source_type or "").strip().lower()
    tt_low = str(target_type or "").strip().lower()

    param_attempts: List[Dict[str, Any]] = []
    base = {"pageSize": max(1, min(int(max_results), 10)), "format": "json"}

    if target:
        if st_low == "chemical" and tt_low in {"", "disease", "phenotype"}:
            param_attempts.append({**base, "query.intr": source, "query.cond": target})
        elif st_low in {"disease", "phenotype"} and tt_low == "chemical":
            param_attempts.append({**base, "query.cond": source, "query.intr": target})
        param_attempts.append({**base, "query.term": f'"{source}" AND "{target}"'})
    else:
        if st_low == "chemical":
            param_attempts.append({**base, "query.intr": source})
        elif st_low in {"disease", "phenotype"}:
            param_attempts.append({**base, "query.cond": source})
        else:
            param_attempts.append({**base, "query.term": f'"{source}"'})

    studies: List[Dict[str, Any]] = []
    used_params: Dict[str, Any] = {}
    for params in param_attempts:
        resp = _http_request(url, params=params, timeout=timeout, proxy_mode=proxy_mode)
        studies = resp.json().get("studies") or []
        used_params = params
        if studies:
            break

    records: List[Dict[str, Any]] = []
    for study in studies[:max_results]:
        ps = study.get("protocolSection") or {}
        ident = ps.get("identificationModule") or {}
        status_mod = ps.get("statusModule") or {}
        design_mod = ps.get("designModule") or {}
        desc_mod = ps.get("descriptionModule") or {}
        cond_mod = ps.get("conditionsModule") or {}
        arms_mod = ps.get("armsInterventionsModule") or {}

        nct_id = _clean_ws(ident.get("nctId"))
        title = _clean_ws(ident.get("briefTitle") or ident.get("officialTitle"))
        overall_status = _clean_ws(status_mod.get("overallStatus"))
        why_stopped = _clean_ws(status_mod.get("whyStopped"))
        start_date = _clean_ws((status_mod.get("startDateStruct") or {}).get("date"))
        year_match = re.search(r"\b(19|20)\d{2}\b", start_date)
        pub_year = year_match.group(0) if year_match else ""
        phases = [str(p) for p in (design_mod.get("phases") or []) if p]
        conditions = [_clean_ws(c) for c in (cond_mod.get("conditions") or []) if _clean_ws(c)]

        interventions: List[str] = []
        drug_interventions: List[str] = []
        for intr in arms_mod.get("interventions") or []:
            iname = _clean_ws(intr.get("name"))
            itype = _clean_ws(intr.get("type")).upper()
            if iname:
                if itype in {"DRUG", "BIOLOGICAL", "COMBINATION_PRODUCT"}:
                    interventions.insert(0, iname)
                    if not _NON_DRUG_INTERVENTION_RE.search(iname):
                        drug_interventions.append(iname)
                elif itype == "DIETARY_SUPPLEMENT":
                    interventions.insert(0, iname)
                else:
                    interventions.append(iname)

        summary_bits = []
        if phases:
            summary_bits.append(f"Phase: {','.join(phases)}")
        if overall_status:
            summary_bits.append(f"Status: {overall_status}")
        if why_stopped:
            summary_bits.append(f"Why stopped: {why_stopped}")
        if conditions:
            summary_bits.append(f"Conditions: {', '.join(conditions[:4])}")
        if interventions:
            summary_bits.append(f"Interventions: {', '.join(interventions[:4])}")
        brief_summary = _clean_ws(desc_mod.get("briefSummary"))
        if brief_summary:
            summary_bits.append(brief_summary)

        records.append(
            {
                "provider": "ClinicalTrials",
                "origin": "web_clinical_trial",
                "external_id": nct_id,
                "url": f"https://clinicaltrials.gov/study/{nct_id}" if nct_id else "",
                "title": title,
                "abstract": ". ".join(summary_bits),
                "journal": f"ClinicalTrials.gov ({','.join(phases) or 'Study'}; {overall_status or 'UNKNOWN'})",
                "pub_year": pub_year,
                "pub_types": ["Clinical Trial"],
                "trial_status": overall_status,
                "has_results": bool(study.get("hasResults")),
                "conditions": conditions,
                "interventions": interventions,
                "drug_interventions": drug_interventions,
                "mesh_terms": [],
                "chemicals": [],
                "query": json.dumps(used_params, ensure_ascii=False),
            }
        )
    return records


def _unwrap_ddg_url(href: str) -> str:
    href = html.unescape(href or "").strip()
    if "uddg=" in href:
        parsed = urllib.parse.urlparse(href)
        qs = urllib.parse.parse_qs(parsed.query)
        if qs.get("uddg"):
            return urllib.parse.unquote(qs["uddg"][0])
    if href.startswith("//"):
        return "https:" + href
    return href


def search_ddg_lite(
    query: str,
    *,
    max_results: int = 4,
    timeout: float = DEFAULT_WEB_TIMEOUT,
    proxy_mode: str = DEFAULT_WEB_PROXY_MODE,
) -> List[Dict[str, Any]]:
    """Query DuckDuckGo Lite HTML without an API key."""
    resp = _http_request(
        "https://lite.duckduckgo.com/lite/",
        method="POST",
        data={"q": query},
        timeout=timeout,
        proxy_mode=proxy_mode,
    )
    page = resp.text
    links = re.findall(
        r'<a[^>]+href=["\']([^"\']+)["\'][^>]*class=["\'][^"\']*result-link[^"\']*["\'][^>]*>(.*?)</a>'
        r'|<a[^>]+class=["\'][^"\']*result-link[^"\']*["\'][^>]+href=["\']([^"\']+)["\'][^>]*>(.*?)</a>',
        page,
        flags=re.I | re.S,
    )
    snippets = re.findall(
        r'<td[^>]+class=["\'][^"\']*result-snippet[^"\']*["\'][^>]*>(.*?)</td>',
        page,
        flags=re.I | re.S,
    )

    records: List[Dict[str, Any]] = []
    for idx, match in enumerate(links):
        raw_url = match[0] or match[2]
        raw_title = match[1] or match[3]
        url = _unwrap_ddg_url(raw_url)
        title = _clean_ws(raw_title)
        snippet = _clean_ws(snippets[idx]) if idx < len(snippets) else ""
        if not title or not url or "duckduckgo.com" in url:
            continue
        domain = urllib.parse.urlparse(url).netloc
        year_m = re.search(r"\b(20[12]\d|199\d)\b", f"{title} {snippet}")
        records.append(
            {
                "provider": "DDG",
                "origin": "web_general",
                "external_id": domain or "Web",
                "url": url,
                "title": title,
                "abstract": snippet,
                "snippet_hint": snippet,
                "journal": domain,
                "pub_year": year_m.group(0) if year_m else "",
                "pub_types": ["Web Page"],
                "mesh_terms": [],
                "chemicals": [],
                "query": query,
            }
        )
        if len(records) >= max_results:
            break
    return records


def search_bing_web(
    query: str,
    *,
    max_results: int = 4,
    timeout: float = DEFAULT_WEB_TIMEOUT,
    proxy_mode: str = DEFAULT_WEB_PROXY_MODE,
) -> List[Dict[str, Any]]:
    """Query Bing Web HTML (fallback when DDG is unreachable) without an API key."""
    resp = _http_request(
        "https://cn.bing.com/search",
        params={"q": query, "ensearch": "1"},
        timeout=timeout,
        proxy_mode=proxy_mode,
        prefer_direct=True,
    )
    page = resp.text
    blocks = re.findall(r'<li[^>]+class=["\'][^"\']*b_algo[^"\']*["\'][^>]*>(.*?)</li>', page, flags=re.I | re.S)
    records: List[Dict[str, Any]] = []
    for block in blocks:
        h2 = re.search(r'<h2[^>]*>.*?<a[^>]+href=["\']([^"\']+)["\'][^>]*>(.*?)</a>.*?</h2>', block, flags=re.I | re.S)
        if not h2:
            continue
        url = html.unescape(h2.group(1)).strip()
        title = _clean_ws(h2.group(2))
        cap = re.search(r'<p[^>]*>(.*?)</p>', block, flags=re.I | re.S)
        snippet = _clean_ws(cap.group(1)) if cap else ""
        if not url.startswith("http") or not title:
            continue
        domain = urllib.parse.urlparse(url).netloc
        year_m = re.search(r"\b(20[12]\d|199\d)\b", f"{title} {snippet}")
        records.append(
            {
                "provider": "Bing",
                "origin": "web_general",
                "external_id": domain or "Web",
                "url": url,
                "title": title,
                "abstract": snippet,
                "snippet_hint": snippet,
                "journal": domain,
                "pub_year": year_m.group(0) if year_m else "",
                "pub_types": ["Web Page"],
                "mesh_terms": [],
                "chemicals": [],
                "query": query,
            }
        )
        if len(records) >= max_results:
            break
    return records


def _fetch_entity_web_records(
    source: str,
    *,
    targets: Optional[Sequence[str]],
    source_type: Optional[str],
    target_type: Optional[str],
    relation: Optional[Any],
    question: Optional[str],
    providers: Sequence[str],
    max_results: int,
    year_from: Optional[int],
    timeout: float,
    proxy_mode: str,
    providers_explicit: bool = False,
    warnings_out: Optional[List[Dict[str, Any]]] = None,
) -> Tuple[List[Dict[str, Any]], List[Dict[str, Any]], Dict[str, int]]:
    """Run configured keyless providers for a single source entity (and optional targets).

    Fast structured biomedical APIs (pubmed, clinicaltrials, europepmc) execute
    concurrently in Stage A. General web scrapers (ddg, bing) execute in Stage B
    only when Stage A returns 0 records (or when the caller explicitly requested
    specific providers).
    """
    scope_terms = _extract_scope_keywords(question, exclude=[source] + list(targets or []))
    type_hint = _type_query_hint(target_type, relation)

    st_canon = entity_align.canonicalize_entity_type(source_type) if source_type else ""
    clean_src = _clean_ws(source)
    gene_ctx = ""
    if st_canon in {"Gene", "Protein"} and re.fullmatch(r"[A-Za-z]{2,6}", clean_src):
        gene_ctx = " AND (gene OR protein OR mRNA OR expression OR mutation OR kinase OR receptor OR transcription OR polymorphism)"

    src_syns = _entity_synonyms_for_grounding(clean_src)
    src_or_group = "(" + " OR ".join(f'"{s}"' for s in src_syns[:4]) + ")" if len(src_syns) > 1 else f'"{clean_src}"'

    target_list = [str(t).strip() for t in (targets or []) if str(t).strip()]
    pair_targets: List[Optional[str]] = list(target_list[:6]) if target_list else [None]

    all_records: List[Dict[str, Any]] = []
    errors: List[Dict[str, Any]] = []
    timings_ms: Dict[str, int] = {}

    for tgt in pair_targets:
        scope_or = " OR ".join(f'"{t}"' for t in scope_terms[:3])
        scope_space = " ".join(scope_terms[:2])
        fallback_lit_queries: List[str] = []
        if tgt:
            clean_tgt = _clean_ws(tgt)
            tgt_syns = _entity_synonyms_for_grounding(clean_tgt)
            tgt_or_group = "(" + " OR ".join(f'"{s}"' for s in tgt_syns[:4]) + ")" if len(tgt_syns) > 1 else f'"{clean_tgt}"'
            base_quoted_pair = f'"{clean_src}" AND "{clean_tgt}"{gene_ctx}'
            lit_query = base_quoted_pair + (f" AND ({scope_or})" if scope_or else "")
            if scope_or:
                fallback_lit_queries.append(base_quoted_pair)
            if len(src_syns) > 1 or len(tgt_syns) > 1:
                syn_q = f"{src_or_group} AND {tgt_or_group}{gene_ctx}"
                if syn_q not in fallback_lit_queries and syn_q != lit_query:
                    fallback_lit_queries.append(syn_q)
            web_query = f'"{clean_src}" "{clean_tgt}" {scope_space}'.strip()
        else:
            lit_query = f'"{clean_src}"{gene_ctx}'
            if scope_or:
                lit_query += f" AND ({scope_or})"
                fallback_lit_queries.append(f'"{clean_src}"{gene_ctx}' + (f" AND {type_hint}" if type_hint else ""))
            elif type_hint:
                lit_query += f" AND {type_hint}"
            if len(src_syns) > 1:
                syn_open_q = f"{src_or_group}{gene_ctx}" + (f" AND {type_hint}" if type_hint else "")
                if syn_open_q not in fallback_lit_queries and syn_open_q != lit_query:
                    fallback_lit_queries.append(syn_open_q)
            web_query = f'"{clean_src}" {scope_space or (target_type or "")}'.strip()

        provider_set = list(providers)

        def call_provider(prov: str) -> Tuple[List[Dict[str, Any]], int]:
            t0 = time.monotonic()
            if prov == "pubmed":
                recs = search_pubmed(
                    lit_query,
                    max_results=max_results,
                    year_from=year_from,
                    timeout=timeout,
                    proxy_mode=proxy_mode,
                )
                last_q = lit_query
                for fb_q in fallback_lit_queries:
                    if recs:
                        break
                    last_q = fb_q
                    recs = search_pubmed(
                        fb_q,
                        max_results=max_results,
                        year_from=year_from,
                        timeout=timeout,
                        proxy_mode=proxy_mode,
                    )
                if not recs and "europepmc" not in provider_set:
                    try:
                        recs = search_europepmc(
                            last_q,
                            max_results=max_results,
                            year_from=year_from,
                            timeout=timeout,
                            proxy_mode=proxy_mode,
                        )
                    except Exception as epmc_exc:
                        errors.append(
                            {
                                "source": source,
                                "target": tgt,
                                "provider": "europepmc",
                                "error": f"{type(epmc_exc).__name__}: {epmc_exc}",
                            }
                        )
                        recs = []
                return recs, int((time.monotonic() - t0) * 1000)
            if prov == "europepmc":
                recs = search_europepmc(
                    lit_query,
                    max_results=max_results,
                    year_from=year_from,
                    timeout=timeout,
                    proxy_mode=proxy_mode,
                )
                for fb_q in fallback_lit_queries:
                    if recs:
                        break
                    recs = search_europepmc(
                        fb_q,
                        max_results=max_results,
                        year_from=year_from,
                        timeout=timeout,
                        proxy_mode=proxy_mode,
                    )
                return recs, int((time.monotonic() - t0) * 1000)
            if prov == "clinicaltrials":
                recs = search_clinicaltrials(
                    source,
                    target=tgt,
                    source_type=source_type,
                    target_type=target_type,
                    max_results=max(2, max_results),
                    timeout=timeout,
                    proxy_mode=proxy_mode,
                )
                return recs, int((time.monotonic() - t0) * 1000)
            if prov == "ddg":
                recs = search_ddg_lite(
                    web_query,
                    max_results=max(3, max_results),
                    timeout=timeout,
                    proxy_mode=proxy_mode,
                )
                return recs, int((time.monotonic() - t0) * 1000)
            if prov == "bing":
                recs = search_bing_web(
                    web_query,
                    max_results=max(3, max_results),
                    timeout=timeout,
                    proxy_mode=proxy_mode,
                )
                return recs, int((time.monotonic() - t0) * 1000)
            return [], 0

        stage_a = [p for p in provider_set if p in {"pubmed", "clinicaltrials", "europepmc"}]
        stage_b = [p for p in provider_set if p in {"ddg", "bing"}]
        pair_records: List[Dict[str, Any]] = []

        if stage_a:
            with ThreadPoolExecutor(max_workers=min(3, len(stage_a))) as pool:
                fut_map = {pool.submit(call_provider, prov): prov for prov in stage_a}
                for fut in as_completed(fut_map):
                    prov = fut_map[fut]
                    try:
                        recs, ms = fut.result()
                        timings_ms[prov] = timings_ms.get(prov, 0) + ms
                        for r in recs:
                            r["_queried_target"] = tgt
                            r["_scope_terms"] = scope_terms
                        pair_records.extend(recs)
                    except Exception as exc:
                        errors.append({"source": source, "target": tgt, "provider": prov, "error": f"{type(exc).__name__}: {exc}"})

        # Stage B (general web scrapers): run only when Stage A returned 0 hits or caller explicitly requested providers
        need_stage_b = bool(stage_b) and (providers_explicit or len(pair_records) == 0)
        if need_stage_b:
            web_first = [p for p in stage_b if not (p == "bing" and "ddg" in stage_b)]
            ddg_ok = False
            with ThreadPoolExecutor(max_workers=len(web_first)) as pool:
                fut_map = {pool.submit(call_provider, prov): prov for prov in web_first}
                for fut in as_completed(fut_map):
                    prov = fut_map[fut]
                    try:
                        recs, ms = fut.result()
                        timings_ms[prov] = timings_ms.get(prov, 0) + ms
                        if not recs and warnings_out is not None:
                            warnings_out.append(
                                {
                                    "source": source,
                                    "target": tgt,
                                    "provider": prov,
                                    "warning": "empty_or_unparseable_serp_response",
                                }
                            )
                        for r in recs:
                            r["_queried_target"] = tgt
                            r["_scope_terms"] = scope_terms
                        pair_records.extend(recs)
                        if prov == "ddg" and recs:
                            ddg_ok = True
                    except Exception as exc:
                        errors.append({"source": source, "target": tgt, "provider": prov, "error": f"{type(exc).__name__}: {exc}"})
            if "bing" in stage_b and "ddg" in stage_b and not ddg_ok:
                try:
                    recs, ms = call_provider("bing")
                    timings_ms["bing"] = timings_ms.get("bing", 0) + ms
                    if not recs and warnings_out is not None:
                        warnings_out.append(
                            {
                                "source": source,
                                "target": tgt,
                                "provider": "bing",
                                "warning": "empty_or_unparseable_serp_response",
                            }
                        )
                    for r in recs:
                        r["_queried_target"] = tgt
                        r["_scope_terms"] = scope_terms
                    pair_records.extend(recs)
                except Exception as exc:
                    errors.append({"source": source, "target": tgt, "provider": "bing", "error": f"{type(exc).__name__}: {exc}"})

        all_records.extend(pair_records)

    return all_records, errors, timings_ms


def _canonical_ref_key(rec: Dict[str, Any]) -> str:
    """Canonical cross-provider reference key (deduplicates PubMed/NCT links returned via DDG/Bing)."""
    url = _clean_ws(rec.get("url", ""))
    ext = _clean_ws(rec.get("external_id", ""))
    pmid_match = re.search(r"pubmed\.ncbi\.nlm\.nih\.gov/(\d+)", url, flags=re.I) or re.search(r"PMID:(\d+)", ext, flags=re.I)
    if pmid_match:
        return f"pmid:{pmid_match.group(1)}"
    nct_match = re.search(r"(NCT\d{6,})", f"{ext} {url}", flags=re.I)
    if nct_match:
        return f"nct:{nct_match.group(1).upper()}"
    return (ext or url or rec.get("provider", "web")).casefold()


_CELL_LINE_BLACKLIST = {
    "u251", "u87", "u87mg", "hela", "hek293", "hek293t", "mcf7", "mcf-7",
    "a549", "panc1", "panc-1", "bxpc3", "bxpc-3", "mia paca-2", "hepg2",
    "huh7", "jurkat", "thp1", "thp-1", "raw264.7", "nih3t3", "3t3",
    "mda-mb-231", "mda-mb-468", "ht29", "ht-29", "sw480", "hct116", "pc3", "lncap",
}
_MECH_UPPER_STOPWORDS = {
    "AND", "THE", "FOR", "VIA", "WITH", "FROM", "INTO", "THAT", "THIS",
    "CELL", "CELLS", "MICE", "RATS", "PHASE", "TRIAL", "STUDY", "MODEL",
    "MODELS", "CONTROL", "VEHICLE", "GROUP", "GROUPS", "PATIENT", "PATIENTS",
    "TUMOR", "TUMORS", "CANCER", "SURVIVAL", "DATA", "FIG", "FIGS", "TABLE",
    "GIC", "IJMS", "PLOS", "BMC", "JAMA", "NEJM", "LANCET", "NATURE", "SCIENCE",
    "PLACEBO", "SALINE", "STANDARD", "FACTOR", "COHORT", "COHORTS", "ARM", "ARMS",
    "DZHK", "MB", "COV", "CS",
}
_GENERIC_SCOPE_BLACKLIST = {
    "sensitivity", "sensitization", "resistance", "survival", "response", "responses",
    "activity", "mechanism", "mechanisms", "combination", "combined", "combine",
    "metabolic", "therapy", "therapies", "therapeutic", "treatment", "orthotopic", "xenograft",
    "inhibit", "inhibits", "inhibiting", "inhibited", "inhibition",
    "activate", "activates", "activating", "activated", "activation",
    "suppress", "suppresses", "suppressing", "suppressed", "suppression",
    "sensitize", "sensitizes", "sensitizing", "sensitized",
    "evaluate", "evaluates", "evaluating", "evaluated",
    "regulate", "regulates", "regulating", "regulated", "regulation",
    "mediate", "mediates", "mediating", "mediated",
    "modulate", "modulates", "modulating", "modulated",
    "expression", "express", "expressed", "patients", "patient", "clinical",
    "preclinical", "effect", "effects", "efficacy", "study", "studies", "trial", "trials",
    "progression", "proliferation", "pathway", "pathways", "role", "roles",
    "via", "through", "between", "among", "against", "without", "within",
}
_NON_CHEM_ENGLISH_WORDS = _GENERIC_SCOPE_BLACKLIST | {
    "control", "protocol", "symbol", "tool", "pool", "cool", "school", "goal", "coal",
    "whole", "sole", "pole", "hole", "mole", "enroll", "scroll", "patrol", "cholesterol",
    "alone", "none", "bone", "one", "done", "gone", "stone", "tone", "zone", "phone",
    "clone", "prone", "anyone", "everyone", "someone", "hormone", "backbone", "milestone",
    "provide", "provides", "inside", "outside", "aside", "beside", "divide", "decide",
    "guide", "slide", "wide", "side", "coincide", "reside", "preside", "subside",
    "override", "collide", "hide", "ride", "tide", "pride", "stride", "worldwide",
    "nationwide", "determine", "examine", "baseline", "medicine", "vaccine", "decline",
    "define", "imagine", "outline", "routine", "doctrine", "discipline", "engine",
    "machine", "magazine", "marine", "genuine", "famine", "destine", "online", "offline",
    "pipeline", "timeline", "guideline", "deadline", "headline", "borderline", "streamline",
    "underline", "interline", "endocrine", "exocrine", "paracrine", "autocrine",
    "murine", "porcine", "bovine", "canine", "feline", "equine", "ovine", "saline", "urine",
    "indicate", "indicates", "create", "creates", "state", "states", "rate", "rates",
    "date", "gate", "plate", "fate", "mate", "relate", "separate", "generate", "operate",
    "calculate", "demonstrate", "validate", "investigate", "associate", "participate",
    "differentiate", "proliferate", "upregulate", "downregulate", "phosphorylate",
    "stimulate", "mitigate", "alleviate", "aggravate", "potentiate", "attenuate",
    "abrogate", "ameliorate", "exacerbate", "eliminate", "eradicate", "candidate",
    "substrate", "aggregate", "correlate", "replicate", "duplicate", "triplicate",
    "infiltrate", "conjugate", "concentrate", "collaborate", "incorporate", "facilitate",
    "accelerate", "coordinate", "integrate", "translate", "radiate", "initiate",
    "propagate", "mutate", "locate", "rotate", "isolate", "annotate", "curate",
    "debate", "update", "elevate", "tolerate", "degenerate", "regenerate", "prostate",
    "vertebrate", "invertebrate", "primate", "climate", "estimate", "ultimate",
    "intimate", "adequate", "inadequate", "approximate", "appropriate", "inappropriate",
    "accurate", "inaccurate", "moderate", "alternate", "elaborate",
    "cytokine", "chemokine", "lymphokine", "monokine", "adipokine", "myokine",
    "juxtacrine", "intracrine", "intestine", "germline", "alkaline", "crystalline",
    "hyaline", "pristine", "combine", "confine", "refine", "redefine", "undermine", "quarantine",
    "peptide", "polypeptide", "oligopeptide", "neuropeptide", "glycopeptide", "lipopeptide",
    "dipeptide", "tripeptide", "nucleotide", "oligonucleotide", "dinucleotide", "polynucleotide",
    "nucleoside", "deoxynucleotide", "ribonucleotide", "polysaccharide", "monosaccharide",
    "disaccharide", "suicide",
    "prohormone", "pheromone", "histone", "chaperone", "subclone", "postpone", "undergone",
    "outdone", "overdone", "standalone", "cornerstone", "keystone", "monotone", "timezone",
    "telephone", "smartphone", "microphone", "cyclone",
    "alcohol", "aerosol", "cytosol", "nucleosol", "capitol", "pistol", "petrol", "parasol",
    "steroid", "lipid", "glycoprotein", "intron", "exon", "codon",
    "frontline", "midline", "bloodline", "sideline",
    "stool", "fool", "wool", "spool", "drool", "footstool", "whirlpool",
    "bedside", "upside", "downside", "backside", "roadside", "countryside", "underside", "flipside",
    "reexamine", "intertwine", "subdivide",
    "thermostat", "hemostat", "cryostat", "cytostat", "photostat", "rheostat",
    "humidistat", "barostat", "chemostat", "turbidostat", "clinostat", "aerostat", "microstat", "manostat",
    # Endogenous peptide -statin proteins (not small-molecule statins)
    "somatostatin", "myostatin", "angiostatin", "follistatin", "endostatin",
    "cystatin", "vasostatin", "cortistatin", "canstatin", "tumstatin", "oncostatin",
    # Bare INN suffixes that could match general -ine/-ide/-amide patterns
    "lutamide", "cycline", "citabine", "arabine", "poside", "dipine",
}
_HYPHEN_ADJECTIVE_MODIFIER_RE = re.compile(
    r"-(?:associated|derived|related|induced|mediated|driven|specific|dependent|"
    r"resistant|sensitive|modifying|like|rich|free|positive|negative|"
    r"infiltrating|bearing|promoting|targeting|suppressive|suppressing|inhibiting|"
    r"activating|causing|fighting|prone|naive|treated|exposed|challenged|stimulated|"
    r"depleted|enriched|restricted|directed|based|responsive|inducible|refractory|"
    r"expressing|producing|secreting|binding|forming)$",
    flags=re.I,
)
_HYPHEN_PREFIX_MODIFIER_RE = re.compile(
    r"^(?:anti|non|pre|post|pro|pan|peri|sub|intra|extra|inter|trans|para|pseudo)-",
    flags=re.I,
)
_NON_CHEM_ENGLISH_SUFFIX_RE = re.compile(
    r"^(?:"
    r"(?:.*-)?(?:front|mid|blood|side|base|out|on|off|pipe|time|guide|dead|head|"
    r"border|stream|under|inter|germ|sky|by|air|coast|date|eye|flat|hair|hard|"
    r"hot|land|life|main|neck|punch|red|shore|story|tight|trend|waist|water|work|"
    r"first|second|third|fourth|late|early|next|multi|sub|cell|micro|macro)line|"
    r"[a-z-]*(?<!o)side|"
    r"[a-z-]*ool|"
    r"[a-z-]*wide|"
    r"(?:.*-)?(?:thermo|hemo|cryo|cyto|photo|rheo|humidi|baro|chemo|turbido|clino|aero|micro|mano)stat"
    r")$",
    flags=re.I,
)
_NON_CHEM_ATE_VERB_RE = re.compile(
    r"(?:evalu|activ|regul|medi|indic|stimul|modul|calcul|accumul|gener|oper|valid|"
    r"investig|associ|particip|differenti|prolifer|collabor|concentr|demonstr|facilit|"
    r"acceler|coordin|integr|transl|initi|propag|isol|annot|cur|deb|upd|elev|toler|"
    r"mitig|allevi|aggrav|potenti|attenu|abrog|amelior|exacerb|elimin|eradic|"
    r"replic|duplic|triplic|conjug|infiltr)ate$",
    flags=re.I,
)
_CHEM_STRONG_SUFFIX_RE = re.compile(
    r"^(?:"
    r"[a-z0-9-]*[a-z]{2,}(?:"
    r"sartan|parib|zomib|ciclib|lutamide|prazole|setron|lukast|"
    r"gliptin|gliflozin|citabine|arabine|platin|rubicin|taxel|poside|"
    r"cycline|mycin|cillin|statin|dronate|trexate|xifen"
    r")|"
    r"[a-z0-9-]*[a-z]{3,}(?:"
    r"nib|mab|vir|stat|pril|azole|limus|fenib|tinib|coxib|profen|formin|"
    r"navir|previr|buvir|dipine|olol|afil|amide|imine|olone"
    r")"
    r")$",
    flags=re.I,
)
_CHEM_SUFFIX_RE = re.compile(
    r"^[a-z0-9-]*[a-z]{3,}(?:one|ide|ine|ol)$",
    flags=re.I,
)


def _lookup_local_kg(
    name: str,
    local_index: Mapping[str, Dict[str, str]],
) -> Optional[Dict[str, str]]:
    for vkey in entity_align.entity_match_variants(name):
        if vkey in local_index:
            return local_index[vkey]
    return None


def _entity_variants_overlap(a: Optional[str], b: Optional[str]) -> bool:
    if not a or not b:
        return False
    va = set(entity_align.entity_match_variants(a))
    if not va:
        return False
    return bool(va & set(entity_align.entity_match_variants(b)))


def _infer_scope_entity_type(term: str) -> Optional[str]:
    clean = _clean_ws(term)
    if not clean:
        return None
    low = clean.casefold()
    if low in _GENERIC_SCOPE_BLACKLIST:
        return None
    if _HYPHEN_ADJECTIVE_MODIFIER_RE.search(clean):
        return None
    if " " not in clean and _HYPHEN_PREFIX_MODIFIER_RE.search(clean):
        return None
    if CELL_KEYWORDS_RE.fullmatch(clean) and _is_valid_cell_phrase(clean):
        return "Cell"
    if DISEASE_KEYWORDS_RE.search(clean):
        if (
            "-" not in clean
            or " " in clean
            or low in {"covid-19", "sars-cov-2"}
            or DISEASE_KEYWORDS_RE.search(clean.rsplit("-", 1)[-1])
        ):
            return "Disease"
    if PATHWAY_KEYWORDS_RE.search(clean) and _sanitize_pathway_phrase(clean):
        return "Pathway"
    if re.match(r"^[A-Z][A-Za-z0-9-]{1,12}(?:α|β|γ|δ|κ|alpha|beta|gamma|delta|kappa)?$", clean):
        if (
            sum(1 for c in clean if c.isupper()) >= 2
            or any(c.isdigit() for c in clean)
            or "-" in clean
            or any(g in clean for g in "αβγδκ")
        ):
            if (
                not re.match(
                    r"^(?:COVID|SARS|COV|PHASE|TYPE|GRADE|STAGE|FIG|TABLE|PAGE|IC|EC|GI|FACTOR|COHORT|GROUP|ARM|"
                    r"LIGAND|RECEPTOR|SUBUNIT|DOMAIN|CHAIN|ANTIGEN|KINASE|PROTEIN|"
                    r"FIRE|CHECKMATE|KEYNOTE|TROPION|DESTINY|CODEBREAK|HARMONI|MAESTRO|EMERALD|INDIGO|IDENTITY|CRYSTAL|TRAILBLAZER|"
                    r"VX|AMG|AZD|BMS|MK|PF|BI|BAY|GSK|RO)-",
                    clean,
                    flags=re.I,
                )
                and clean.upper() not in COMMON_NON_GENE_UPPER
                and clean.upper() not in _MECH_UPPER_STOPWORDS
            ):
                return "Gene"
    last_seg = low.rsplit("-", 1)[-1]
    if (
        (_CHEM_STRONG_SUFFIX_RE.search(clean) or _CHEM_SUFFIX_RE.search(clean))
        and low not in _NON_CHEM_ENGLISH_WORDS
        and last_seg not in _NON_CHEM_ENGLISH_WORDS
        and not _NON_CHEM_ATE_VERB_RE.search(last_seg)
        and not _NON_CHEM_ENGLISH_SUFFIX_RE.search(low)
    ):
        if _CHEM_STRONG_SUFFIX_RE.search(clean) or len(clean) >= 5:
            return "Chemical"
    return None


def _extract_mechanism_entities(
    record: Dict[str, Any],
    *,
    source: str,
    target: Optional[str] = None,
    source_type: Optional[str] = None,
    target_type: Optional[str] = None,
    snippet: str = "",
    scope_terms: Sequence[str] = (),
    max_entities: int = 2,
) -> List[Tuple[str, str]]:
    """Extract high-precision intermediate mechanism entities for bridge fusion."""
    if max_entities <= 0:
        return []

    title = _clean_ws(record.get("title", ""))
    abstract = _clean_ws(record.get("abstract", ""))
    snip = _clean_ws(snippet or record.get("snippet_hint", ""))
    full_text = ". ".join(x for x in (title, snip, abstract) if x)
    text_pool = ". ".join(x for x in (title, snip, abstract[:700]) if x)
    st_canon = entity_align.canonicalize_entity_type(source_type) if source_type else ""
    tt_canon = entity_align.canonicalize_entity_type(target_type) if target_type else ""

    excluded_abbrs = {
        abbr.casefold()
        for abbr in (
            _extract_inline_abbreviations(full_text, source)
            + (_extract_inline_abbreviations(full_text, target) if target else [])
        )
    }
    source_syns = {s.casefold() for s in _entity_synonyms_for_grounding(source)}
    target_syns = {s.casefold() for s in _entity_synonyms_for_grounding(target)} if target else set()

    out: List[Tuple[str, str]] = []
    seen_keys: set[str] = set()

    def add_mech(raw_name: str, raw_type: str) -> None:
        if len(out) >= max_entities:
            return
        clean_name = _strip_outer_punct(raw_name)
        if not clean_name or len(clean_name) < 3 or len(clean_name) > 80:
            return
        low = clean_name.casefold()
        up = clean_name.upper()
        if (
            low in GENERIC_MESH_BLACKLIST
            or low in _CELL_LINE_BLACKLIST
            or low in _GENERIC_SCOPE_BLACKLIST
            or low in excluded_abbrs
            or low in source_syns
            or low in target_syns
            or up in COMMON_NON_GENE_UPPER
            or up in _MECH_UPPER_STOPWORDS
        ):
            return
        if re.match(r"^(?:NCT|PMID|DOI|19|20)\d+$", up):
            return
        if _entity_variants_overlap(clean_name, source) or _entity_variants_overlap(clean_name, target):
            return
        variants = set(entity_align.entity_match_variants(clean_name))
        norm_key = entity_align.normalize_entity_key(clean_name)
        if not norm_key or norm_key in seen_keys or (variants & seen_keys):
            return
        seen_keys.add(norm_key)
        seen_keys.update(variants)
        out.append((clean_name, entity_align.canonicalize_entity_type(raw_type)))

    # 1. Structured chemicals / proteins / interventions
    # When source_type is Chemical, do not pull unrequested comparator/co-drugs as mechanism intermediaries
    # (explicitly queried co-drugs in scope_terms are still captured in Step 6).
    for chem_item in record.get("chemicals", []) or []:
        chem_name = chem_item[0] if isinstance(chem_item, (list, tuple)) else chem_item
        sub_name, sub_type = _classify_structured_substance(str(chem_name or ""))
        if sub_type == "Gene":
            add_mech(sub_name, "Gene")
        elif sub_type == "Chemical" and st_canon != "Chemical":
            add_mech(sub_name, "Chemical")
        if len(out) >= max_entities:
            return out

    if record.get("provider") == "ClinicalTrials" and st_canon != "Chemical":
        ct_intrs = record.get("drug_interventions") if "drug_interventions" in record else record.get("interventions")
        for intr in ct_intrs or []:
            sub_name, sub_type = _classify_structured_substance(str(intr or ""))
            if sub_type == "Chemical":
                add_mech(sub_name, "Chemical")
            if len(out) >= max_entities:
                return out

    # 2. Structured MeSH terms
    for mesh_item in record.get("mesh_terms", []) or []:
        mesh_name = mesh_item[0] if isinstance(mesh_item, (list, tuple)) else mesh_item
        norm_mesh = _normalize_mesh_term(str(mesh_name or ""))
        if not norm_mesh or norm_mesh.casefold() in GENERIC_MESH_BLACKLIST:
            continue
        if PATHWAY_KEYWORDS_RE.search(norm_mesh) and not _MESH_NON_PATHWAY_ENTITY_RE.search(norm_mesh):
            add_mech(norm_mesh, "Pathway")
        elif CELL_KEYWORDS_RE.search(norm_mesh):
            add_mech(norm_mesh, "Cell")
        elif DISEASE_KEYWORDS_RE.search(norm_mesh) and tt_canon not in {"Disease", "Phenotype"} and not (target and DISEASE_KEYWORDS_RE.search(target)):
            add_mech(norm_mesh, "Disease")
        if len(out) >= max_entities:
            return out

    # 3. High-precision gene/protein extraction from title/snippet/abstract lead
    # 3.0 Canonical ion-channel protein aliases (e.g., NaV1.8 -> SCN10A, NaV1.7 -> SCN9A)
    if re.search(r"\bNa\s*V\s*1\.8\b", text_pool, flags=re.I):
        add_mech("SCN10A", "Gene")
        if len(out) >= max_entities:
            return out
    if re.search(r"\bNa\s*V\s*1\.7\b", text_pool, flags=re.I):
        add_mech("SCN9A", "Gene")
        if len(out) >= max_entities:
            return out

    _non_gene_hyphen_prefix_re = re.compile(
        r"^(?:COVID|SARS|COV|PHASE|TYPE|GRADE|STAGE|FIG|TABLE|PAGE|IC|EC|GI|FACTOR|COHORT|GROUP|ARM|DZHK|MB|CS|"
        r"LIGAND|RECEPTOR|SUBUNIT|DOMAIN|CHAIN|ANTIGEN|KINASE|PROTEIN|"
        r"FIRE|CHECKMATE|KEYNOTE|TROPION|DESTINY|CODEBREAK|HARMONI|MAESTRO|EMERALD|INDIGO|IDENTITY|CRYSTAL|TRAILBLAZER|"
        r"VX|AMG|AZD|BMS|MK|PF|BI|BAY|GSK|RO)-",
        flags=re.I,
    )

    # 3a. Hyphenated/Greek gene/protein symbols (e.g., HIF-1α, HIF-1alpha, NF-κB, MMP-9, PD-L1, c-Myc)
    for match in re.finditer(
        r"(?<![A-Za-z0-9-])([A-Za-z][A-Za-z0-9]{1,7}-(?:\d+[αβγδκ]?|[αβγδκ]|alpha|beta|gamma|delta|kappa)|"
        r"[A-Z]{2,6}[αβγδκ]|(?:c|v|N|L)-[A-Z][a-z0-9]{2,6})(?![A-Za-z0-9αβγδκ]|\.[0-9]|-[A-Za-z0-9αβγδκ])",
        text_pool,
    ):
        tok = match.group(1).strip("-")
        if not _non_gene_hyphen_prefix_re.match(tok):
            add_mech(tok, "Gene")
            if len(out) >= max_entities:
                return out

    # 3b. Mechanistic verb + uppercase bio-symbol (case-sensitive symbol capture)
    for match in re.finditer(
        r"(?i:\b(?:inhibit|activat|suppress|upregulat|downregulat|bind|target|phosphorylat|mediat|modulat|degrad|stabiliz|block)\w*\s+(?:of\s+)?)"
        r"([A-Z][A-Za-z0-9-]{2,10}(?:α|β|γ|δ|κ)?)(?![A-Za-z0-9αβγδκ]|\.[0-9])",
        text_pool,
    ):
        tok = match.group(1).strip("-")
        if (
            not _non_gene_hyphen_prefix_re.match(tok)
            and (
                sum(1 for c in tok if c.isupper()) >= 2
                or any(c.isdigit() for c in tok)
                or "-" in tok
                or any(g in tok for g in "αβγδκ")
            )
        ):
            add_mech(tok, "Gene")
            if len(out) >= max_entities:
                return out

    # 4. Named pathways in text (before single-word scope_terms)
    for match in PATHWAY_KEYWORDS_RE.finditer(text_pool):
        phrase = _sanitize_pathway_phrase(match.group(0), source=source, target=target)
        if phrase:
            add_mech(phrase, "Pathway")
            if len(out) >= max_entities:
                return out

    # 5. Specific cell types (excluding generic/copula/assay phrases; before scope_terms)
    for match in CELL_KEYWORDS_RE.finditer(text_pool):
        phrase = match.group(0).strip()
        if _is_valid_cell_phrase(phrase):
            add_mech(phrase, "Cell")
            if len(out) >= max_entities:
                return out

    # 6. Matched scope terms (e.g., gemcitabine, HIF-1alpha)
    for term in scope_terms or ():
        clean_term = _clean_ws(term)
        if not clean_term or not _entity_matches_text(clean_term, text_pool):
            continue
        inferred_t = _infer_scope_entity_type(clean_term)
        if inferred_t:
            if any(
                existing_t == inferred_t
                and re.search(rf"\b{re.escape(clean_term)}\b", existing_n, flags=re.I)
                for existing_n, existing_t in out
            ):
                continue
            add_mech(clean_term, inferred_t)
            if len(out) >= max_entities:
                return out

    return out[:max_entities]


def _infer_bridge_relation(text_pool: str, mech_name: str, default_rel: str) -> str:
    relevant = [s for s in _split_sentences(text_pool) if _entity_matches_text(mech_name, s)]
    inspect_txt = " ".join(relevant) if relevant else text_pool
    for pat, rel_name in RELATION_INFERENCE_RULES:
        if re.search(pat, inspect_txt, flags=re.I):
            return rel_name
    return default_rel if default_rel and default_rel != "co_mentioned" else "participate_in"


def _records_to_brick_rows(
    source: str,
    source_type: Optional[str],
    source_id_hint: str,
    target_type: Optional[str],
    records: Sequence[Dict[str, Any]],
    *,
    max_results: int = 5,
    extract_mechanism_bridges: bool = True,
    _include_bridge_pair_id: bool = False,
) -> Tuple[List[Dict[str, Any]], List[Dict[str, Any]]]:
    """Convert raw provider records into brick qr path.0/1/2 rows + rich sidecar cards."""
    candidates: List[Tuple[float, Dict[str, Any], Dict[str, Any], Dict[str, Any]]] = []
    seen_dedup: set[Tuple[str, str, str]] = set()
    # Process structured literature/clinical records before general web pages so richer metadata wins dedup
    origin_priority = {"web_literature": 0, "web_clinical_trial": 1, "web_general": 2}
    ordered_records = sorted(records, key=lambda r: origin_priority.get(str(r.get("origin", "web_general")), 9))
    canon_src_type = entity_align.canonicalize_entity_type(source_type) if source_type else "Other"
    resolved_source_id = source_id_hint or entity_align.make_web_entity_id(canon_src_type, source)

    for rec in ordered_records:
        queried_target = rec.get("_queried_target")
        scope_terms = rec.get("_scope_terms") or []

        # Mandatory Dual-Entity Grounding across ALL providers (PubMed, EuropePMC, ClinicalTrials, DDG, Bing)
        if not _verify_entity_grounded_in_record(source, source_type, rec, role="source"):
            continue
        if queried_target and not _verify_entity_grounded_in_record(queried_target, target_type, rec, role="target"):
            continue

        analysis = _analyze_text_evidence(
            rec.get("title", ""),
            rec.get("abstract", ""),
            source=source,
            target=queried_target,
            source_type=source_type,
            target_type=target_type,
            origin=str(rec.get("origin", "")),
            has_results=bool(rec.get("has_results")),
            scope_terms=scope_terms,
            pub_types=rec.get("pub_types"),
            trial_status=rec.get("trial_status", ""),
        )

        # Require at least source mention in snippet for general web hits
        if rec.get("origin") == "web_general" and not analysis["source_in_snippet"]:
            continue
        if queried_target and rec.get("origin") == "web_general" and not (
            analysis["target_in_snippet"] or _entity_matches_text(queried_target, rec.get("abstract", ""))
        ):
            continue

        if queried_target:
            canon_tgt_type = entity_align.canonicalize_entity_type(target_type) if target_type else "Other"
            extracted_targets = [
                (
                    queried_target,
                    canon_tgt_type,
                    entity_align.make_web_entity_id(canon_tgt_type, queried_target),
                )
            ]
        else:
            rec_with_hint = {**rec, "snippet_hint": analysis["snippet"]}
            extracted_targets = _extract_open_targets_from_record(
                rec_with_hint,
                source=source,
                target_type=target_type,
                max_targets=2,
            )

        provider = rec.get("provider", "Web")
        info_source_tag = f"WebSearch:{provider}"
        origin = rec.get("origin", "web_general")
        is_reagent = bool(analysis.get("reagent_only")) and str(source_type or "").strip().lower() in {"", "chemical"}
        base_conf = 0.68 if origin == "web_literature" else (0.70 if origin == "web_clinical_trial" else 0.45)
        if analysis["has_relation_cue"]:
            base_conf += 0.06
        if queried_target and analysis["source_in_snippet"] and analysis["target_in_snippet"]:
            base_conf += 0.05
        if analysis["cautions"]:
            base_conf = min(base_conf, 0.55)
        if analysis["polarity"] == "neutral":
            base_conf = min(base_conf, 0.52)
        if is_reagent or any(
            c in analysis["cautions"] for c in ("DISEASE_INDUCING_MODEL", "EXPERIMENTAL_REAGENT_OR_VEHICLE")
        ):
            base_conf = min(base_conf, 0.30)
        confidence = round(min(0.78, max(0.25, base_conf)), 3)

        cond_parts: List[str] = []
        if is_reagent:
            cond_parts.append("[REAGENT_INDUCIBLE_SYSTEM]")
        if analysis["cautions"]:
            cond_parts.extend(f"[{c}]" for c in analysis["cautions"])
        if rec.get("pub_year"):
            cond_parts.append(str(rec["pub_year"]))
        if rec.get("journal"):
            cond_parts.append(str(rec["journal"])[:60])
        if analysis["polarity"] == "negative":
            cond_parts.append("polarity=negative")
        elif analysis["polarity"] == "neutral":
            cond_parts.append("polarity=neutral")
        condition_str = "; ".join(cond_parts) or "web_supplement"

        ref_badge = rec.get("external_id") or rec.get("url") or provider
        canon_ref = _canonical_ref_key(rec)
        snippet_text = analysis["snippet"]
        if ref_badge and ref_badge not in snippet_text:
            original_relation = f"{snippet_text} [{ref_badge}]"
        else:
            original_relation = snippet_text

        for tgt_name, tgt_type, tgt_id in extracted_targets:
            dedup_key = (source.casefold(), tgt_name.casefold(), canon_ref)
            if dedup_key in seen_dedup:
                continue
            seen_dedup.add(dedup_key)

            rank_score = confidence
            if origin in {"web_literature", "web_clinical_trial"}:
                rank_score += 0.25
            if analysis["source_in_snippet"]:
                rank_score += 0.15
            if _entity_matches_text(tgt_name, snippet_text):
                rank_score += 0.20
            if analysis["cautions"] and analysis["polarity"] == "negative":
                # Keep real negative/safety/retraction studies prominently surfaced alongside positive findings
                rank_score += 0.12
            elif analysis["polarity"] == "neutral":
                rank_score -= 0.08
            if is_reagent or any(
                c in analysis["cautions"] for c in ("DISEASE_INDUCING_MODEL", "EXPERIMENTAL_REAGENT_OR_VEHICLE")
            ):
                rank_score -= 0.45
            if rec.get("pub_year", "").isdigit():
                rank_score += min(0.10, max(0.0, (int(rec["pub_year"]) - 2018) * 0.012))

            resolved_tgt_type = entity_align.canonicalize_entity_type(tgt_type or target_type or "Other")
            row = {
                "path.0.id": resolved_source_id,
                "path.0.name": source,
                "path.0.type": canon_src_type,
                # Use co_mentioned on path.1.relation so BiOmics E0-E3 contract treats
                # web rows as snippet-reviewed E2/E1 rather than E3 curated database facts.
                "path.1.relation": "co_mentioned",
                "path.1.info_source": f"['{info_source_tag}']",
                "path.1.info_source_length": 1,
                "path.1.relation_confidence": confidence,
                "path.1.condition": condition_str,
                "path.1.original_relation": original_relation,
                "path.2.id": tgt_id,
                "path.2.name": tgt_name,
                "path.2.type": resolved_tgt_type,
                "query.stage": "web_supplement",
                "evidence.origin": origin,
                "evidence.url": rec.get("url", ""),
                "evidence.pub_year": rec.get("pub_year", ""),
                "evidence.inferred_relation": analysis["inferred_relation"],
                "evidence.polarity": analysis["polarity"],
            }
            card = {
                "source": source,
                "target": tgt_name,
                "provider": provider,
                "origin": origin,
                "external_id": rec.get("external_id", ""),
                "url": rec.get("url", ""),
                "title": rec.get("title", ""),
                "pub_year": rec.get("pub_year", ""),
                "journal": rec.get("journal", ""),
                "inferred_relation": analysis["inferred_relation"],
                "polarity": analysis["polarity"],
                "cautions": list(analysis["cautions"]),
                "selected_snippet": snippet_text,
                "abstract_preview": _clean_ws(rec.get("abstract", ""))[:3000],
                "query": rec.get("query", ""),
                "mechanism_entities": [],
            }
            if is_reagent and "REAGENT_INDUCIBLE_SYSTEM" not in card["cautions"]:
                card["cautions"].append("REAGENT_INDUCIBLE_SYSTEM")
            rec_ctx = {
                "rec": rec,
                "analysis": analysis,
                "scope_terms": scope_terms,
                "queried_target": queried_target,
                "tgt_name": tgt_name,
                "tgt_type": resolved_tgt_type,
                "tgt_id": tgt_id,
                "is_reagent": is_reagent,
                "confidence": confidence,
                "condition_str": condition_str,
                "original_relation": original_relation,
                "canon_ref": canon_ref,
                "info_source_tag": info_source_tag,
                "origin": origin,
                "snippet_text": snippet_text,
            }
            candidates.append((rank_score, row, card, rec_ctx))

    candidates.sort(key=lambda item: -item[0])
    selected = candidates[: max(1, int(max_results))]

    rows_out: List[Dict[str, Any]] = []
    cards_out: List[Dict[str, Any]] = []
    seen_row_keys: set[Tuple[str, ...]] = set()

    def _append_row(row_item: Dict[str, Any], canon_ref: str) -> None:
        s_key = entity_align.normalize_entity_key(row_item.get("path.0.name", ""))
        d_key = entity_align.normalize_entity_key(row_item.get("path.2.name", ""))
        if not s_key or not d_key or s_key == d_key:
            return
        r_key = (
            s_key,
            d_key,
            str(row_item.get("path.1.relation", "")),
            str(row_item.get("path.1.info_source", "")),
            canon_ref,
            str(row_item.get("evidence.polarity", "")),
            str(row_item.get("query.stage", "")),
        )
        if r_key in seen_row_keys:
            return
        seen_row_keys.add(r_key)
        rows_out.append(row_item)

    for rec_idx, (_, row, card, ctx) in enumerate(selected):
        _append_row(row, ctx["canon_ref"])

        analysis = ctx["analysis"]
        can_bridge = (
            extract_mechanism_bridges
            and not ctx["is_reagent"]
            and not entity_align.is_noise_evidence_row(row)
            and analysis["polarity"] == "positive"
        )
        if can_bridge:
            bridge_target = ctx["queried_target"] or (
                None if str(ctx["tgt_id"]).startswith("WEB_CTX:") else ctx["tgt_name"]
            )
            mechs = _extract_mechanism_entities(
                ctx["rec"],
                source=source,
                target=bridge_target,
                source_type=source_type,
                target_type=ctx["tgt_type"],
                snippet=ctx["snippet_text"],
                scope_terms=ctx["scope_terms"],
                max_entities=2,
            )
            if mechs:
                card["mechanism_entities"] = [
                    {"name": m_name, "type": m_type} for m_name, m_type in mechs
                ]
                bridge_conf = round(max(0.25, ctx["confidence"] - 0.04), 3)
                bridge_cond = f"[web_bridge]; {ctx['condition_str']}"
                text_pool = f"{ctx['rec'].get('title', '')}. {ctx['snippet_text']}. {ctx['rec'].get('abstract', '')[:700]}"
                has_paired_target = bool(ctx["tgt_name"] and not str(ctx["tgt_id"]).startswith("WEB_CTX:"))
                for mech_idx, (mech_name, mech_type) in enumerate(mechs):
                    mech_id = entity_align.make_web_entity_id(mech_type, mech_name)
                    hop_rel = _infer_bridge_relation(text_pool, mech_name, analysis["inferred_relation"])
                    pair_id = f"{rec_idx}:{mech_idx}" if (_include_bridge_pair_id and has_paired_target) else None

                    hop1 = {
                        "path.0.id": resolved_source_id,
                        "path.0.name": source,
                        "path.0.type": canon_src_type,
                        "path.1.relation": "co_mentioned",
                        "path.1.info_source": f"['{ctx['info_source_tag']}']",
                        "path.1.info_source_length": 1,
                        "path.1.relation_confidence": bridge_conf,
                        "path.1.condition": bridge_cond,
                        "path.1.original_relation": ctx["original_relation"],
                        "path.2.id": mech_id,
                        "path.2.name": mech_name,
                        "path.2.type": mech_type,
                        "query.stage": "web_bridge",
                        "evidence.origin": ctx["origin"],
                        "evidence.url": ctx["rec"].get("url", ""),
                        "evidence.pub_year": ctx["rec"].get("pub_year", ""),
                        "evidence.inferred_relation": hop_rel,
                        "evidence.polarity": analysis["polarity"],
                    }
                    if pair_id is not None:
                        hop1["_bridge_pair_id"] = pair_id
                    _append_row(hop1, ctx["canon_ref"])

                    if has_paired_target:
                        hop2 = {
                            "path.0.id": mech_id,
                            "path.0.name": mech_name,
                            "path.0.type": mech_type,
                            "path.1.relation": "co_mentioned",
                            "path.1.info_source": f"['{ctx['info_source_tag']}']",
                            "path.1.info_source_length": 1,
                            "path.1.relation_confidence": bridge_conf,
                            "path.1.condition": bridge_cond,
                            "path.1.original_relation": ctx["original_relation"],
                            "path.2.id": ctx["tgt_id"],
                            "path.2.name": ctx["tgt_name"],
                            "path.2.type": ctx["tgt_type"],
                            "query.stage": "web_bridge",
                            "evidence.origin": ctx["origin"],
                            "evidence.url": ctx["rec"].get("url", ""),
                            "evidence.pub_year": ctx["rec"].get("pub_year", ""),
                            "evidence.inferred_relation": analysis["inferred_relation"],
                            "evidence.polarity": analysis["polarity"],
                        }
                        if pair_id is not None:
                            hop2["_bridge_pair_id"] = pair_id
                        _append_row(hop2, ctx["canon_ref"])

        cards_out.append(card)

    return rows_out, cards_out


def get_raw_web_df(source: Any) -> pd.DataFrame:
    """Build a DataFrame of unfiltered web rows from a merged DataFrame or diagnostics payload."""
    if isinstance(source, pd.DataFrame):
        rows = source.attrs.get("raw_web_rows") or []
    elif isinstance(source, Mapping):
        rows = source.get("raw_web_rows") or []
    else:
        rows = []
    return pd.DataFrame([dict(r) for r in rows]) if rows else pd.DataFrame()


def supplement_kg_results(
    source_entities: Sequence[str],
    kg_df: Optional[pd.DataFrame],
    *,
    target_entities: Optional[Sequence[str]] = None,
    relation: Optional[Any] = None,
    source_entity_type: Optional[str] = None,
    target_entity_type: Optional[str] = None,
    question: Optional[str] = None,
    task: Optional[str] = None,
    web_mode: str = "off",
    web_supplement: bool = False,
    web_providers: Optional[str] = "auto",
    web_max_entities: int = DEFAULT_WEB_MAX_ENTITIES,
    web_max_results: int = DEFAULT_WEB_MAX_RESULTS,
    web_min_kg_strong: int = DEFAULT_WEB_MIN_KG_STRONG,
    web_year_from: Optional[int] = None,
    web_timeout: float = DEFAULT_WEB_TIMEOUT,
    web_proxy_mode: str = DEFAULT_WEB_PROXY_MODE,
    kg_cypher_fn: Optional[Callable[..., pd.DataFrame]] = None,
    kg_relation_fn: Optional[Callable[..., pd.DataFrame]] = None,
    enable_kg_lookup: bool = True,
    extract_mechanism_bridges: bool = True,
) -> Tuple[pd.DataFrame, Dict[str, Any]]:
    """Run gated keyless web supplementation and merge rows with ``kg_df``."""
    base_df = kg_df.copy() if (kg_df is not None and not kg_df.empty) else pd.DataFrame()
    if not base_df.empty and "evidence.origin" not in base_df.columns:
        base_df["evidence.origin"] = "kg"

    resolved_mode = normalize_web_mode(web_mode, web_supplement=web_supplement)
    if resolved_mode == "off":
        base_df.attrs["raw_web_rows"] = []
        return base_df, {
            "web_mode": "off",
            "web_triggered": False,
            "web_rows_added": 0,
            "bridge_rows_added": 0,
            "kg_lookup_hits": 0,
            "filtered_noise_count": 0,
            "raw_web_rows_count": 0,
            "selected_entities": [],
            "providers": [],
            "cards": [],
            "filtered_noise_cards": [],
            "raw_web_rows": [],
            "errors": [],
            "warnings": [],
        }

    chosen_entities, gate_info = select_entities_for_web_supplement(
        source_entities=source_entities,
        kg_df=base_df,
        target_entities=target_entities,
        web_mode=resolved_mode,
        min_kg_strong=web_min_kg_strong,
        max_entities=web_max_entities,
    )
    providers = resolve_web_providers(
        web_providers,
        source_type=source_entity_type,
        target_type=target_entity_type,
        relation=relation,
        task=task,
        question=question,
    )

    if not chosen_entities:
        base_df.attrs["raw_web_rows"] = []
        return base_df, {
            "web_mode": resolved_mode,
            "web_triggered": False,
            "reason": "sufficient_kg_strong_evidence",
            "web_rows_added": 0,
            "bridge_rows_added": 0,
            "kg_lookup_hits": 0,
            "filtered_noise_count": 0,
            "raw_web_rows_count": 0,
            "selected_entities": [],
            "entity_strong_counts": gate_info.get("entity_strong_counts", {}),
            "providers": providers,
            "cards": [],
            "filtered_noise_cards": [],
            "raw_web_rows": [],
            "errors": [],
            "warnings": [],
        }

    # Tier 1: Index ALL local KG subgraph nodes across path.{0,2,4,6,...}
    local_kg_index = entity_align.collect_kg_node_index(base_df)

    web_t0 = time.monotonic()
    raw_web_rows: List[Dict[str, Any]] = []
    web_cards: List[Dict[str, Any]] = []
    all_errors: List[Dict[str, Any]] = []
    all_warnings: List[Dict[str, Any]] = []
    provider_timings_ms: Dict[str, int] = {}
    providers_explicit = bool(web_providers and str(web_providers).strip().lower() != "auto")

    for ent_idx, ent in enumerate(chosen_entities):
        call_kwargs: Dict[str, Any] = {
            "targets": target_entities,
            "source_type": source_entity_type,
            "target_type": target_entity_type,
            "relation": relation,
            "question": question,
            "providers": providers,
            "max_results": web_max_results,
            "year_from": web_year_from,
            "timeout": web_timeout,
            "proxy_mode": web_proxy_mode,
            "providers_explicit": providers_explicit,
        }
        if _fetch_entity_web_records is globals().get("_fetch_entity_web_records"):
            try:
                fetched = _fetch_entity_web_records(ent, warnings_out=all_warnings, **call_kwargs)
            except TypeError:
                fetched = _fetch_entity_web_records(ent, **call_kwargs)
        else:
            fetched = _fetch_entity_web_records(ent, **call_kwargs)
        if len(fetched) == 3:
            recs, errs, ent_timings = fetched
            for prov_name, ms in (ent_timings or {}).items():
                provider_timings_ms[prov_name] = provider_timings_ms.get(prov_name, 0) + int(ms)
        else:
            recs, errs = fetched
        all_errors.extend(errs)
        local_src = _lookup_local_kg(ent, local_kg_index)
        ent_rows, ent_cards = _records_to_brick_rows(
            source=ent,
            source_type=source_entity_type,
            source_id_hint=local_src["id"] if local_src else "",
            target_type=target_entity_type,
            records=recs,
            max_results=web_max_results,
            extract_mechanism_bridges=extract_mechanism_bridges,
            _include_bridge_pair_id=True,
        )
        for ent_row in ent_rows:
            if ent_row.get("_bridge_pair_id"):
                ent_row["_bridge_pair_id"] = f"{ent_idx}:{ent_row['_bridge_pair_id']}"
        raw_web_rows.extend(ent_rows)
        web_cards.extend(ent_cards)

    # 3-Tier Alignment across all path.0 and path.2 nodes in raw_web_rows
    resolved_nodes: Dict[Tuple[str, str], Dict[str, str]] = {}
    seen_unmatched: set[Tuple[str, str]] = set()
    unmatched_by_type: Dict[str, List[str]] = {}
    unmatched_keys_order: List[Tuple[str, str, str]] = []  # (name, canon_type, lookup_type)

    def _register_node(raw_name: Any, raw_type: Any, raw_id: Any) -> None:
        name = _clean_ws(raw_name)
        id_str = _clean_ws(raw_id)
        if not name or id_str.startswith("WEB_CTX:"):
            return
        ctype = entity_align.canonicalize_entity_type(str(raw_type or ""))
        nkey = (name, ctype)
        if nkey in resolved_nodes or nkey in seen_unmatched:
            return
        local_hit = _lookup_local_kg(name, local_kg_index)
        if local_hit:
            resolved_type = local_hit["type"] if local_hit["type"] != "Other" else ctype
            resolved_nodes[nkey] = {
                "id": local_hit["id"],
                "name": local_hit["name"],
                "type": resolved_type,
            }
            return
        if len(unmatched_keys_order) < 25:
            seen_unmatched.add(nkey)
            lookup_type = "" if ctype == "Other" else ctype
            unmatched_keys_order.append((name, ctype, lookup_type))
            bucket = unmatched_by_type.setdefault(lookup_type, [])
            if name not in bucket:
                bucket.append(name)

    for row in raw_web_rows:
        _register_node(row.get("path.0.name"), row.get("path.0.type"), row.get("path.0.id"))
        _register_node(row.get("path.2.name"), row.get("path.2.type"), row.get("path.2.id"))

    # Tier 2: Lightweight batch KG API lookup for unmatched Web targets & intermediate entities
    kg_lookup_hits = 0
    if enable_kg_lookup and unmatched_by_type:
        per_run_cache: Dict[Tuple[str, str], Optional[Dict[str, str]]] = {}
        lookup_hits_by_group: Dict[Tuple[str, str], Dict[str, str]] = {}
        for lookup_type, group_names in unmatched_by_type.items():
            try:
                hits = entity_align.batch_lookup_kg_entities(
                    group_names,
                    entity_type_hint=lookup_type or None,
                    cypher_fn=kg_cypher_fn,
                    relation_fn=kg_relation_fn,
                    cache=per_run_cache,
                )
            except Exception:
                hits = {}
            for qname, hit in (hits or {}).items():
                lookup_hits_by_group[(qname, lookup_type)] = hit
        for name, ctype, lookup_type in unmatched_keys_order:
            hit = lookup_hits_by_group.get((name, lookup_type))
            if hit and (name, ctype) not in resolved_nodes:
                resolved_type = hit.get("type", "Other")
                if resolved_type == "Other":
                    resolved_type = ctype
                resolved_nodes[(name, ctype)] = {
                    "id": hit["id"],
                    "name": hit["name"],
                    "type": resolved_type,
                }
                kg_lookup_hits += 1

    # Tier 3: Deterministic unified WEB_ENTITY:<Type>:<slug> for remaining KG-unlisted entities
    for row in raw_web_rows:
        for prefix in ("path.0", "path.2"):
            nid = _clean_ws(row.get(f"{prefix}.id", ""))
            nname = _clean_ws(row.get(f"{prefix}.name", ""))
            ntype = entity_align.canonicalize_entity_type(str(row.get(f"{prefix}.type", "")))
            if not nname or nid.startswith("WEB_CTX:"):
                continue
            aligned = resolved_nodes.get((nname, ntype))
            if not aligned:
                aligned = {
                    "id": entity_align.make_web_entity_id(ntype, nname),
                    "name": nname,
                    "type": ntype,
                }
                resolved_nodes[(nname, ntype)] = aligned
            row[f"{prefix}.id"] = aligned["id"]
            row[f"{prefix}.name"] = aligned["name"]
            row[f"{prefix}.type"] = aligned["type"]

    # Drop any post-alignment self-loops (and both halves of any broken bridge pair) and deduplicate cleanly
    broken_pair_ids: set[str] = set()
    non_self_loop_pair_counts: Dict[str, int] = {}
    row_validity: List[Tuple[Dict[str, Any], bool, Optional[str]]] = []
    for row in raw_web_rows:
        pair_id = row.pop("_bridge_pair_id", None)
        src_id = _clean_ws(row.get("path.0.id", ""))
        dst_id = _clean_ws(row.get("path.2.id", ""))
        src_norm = entity_align.normalize_entity_key(row.get("path.0.name", ""))
        dst_norm = entity_align.normalize_entity_key(row.get("path.2.name", ""))
        is_self_loop = (not src_norm or not dst_norm or src_id == dst_id or src_norm == dst_norm)
        if pair_id:
            if is_self_loop:
                broken_pair_ids.add(pair_id)
            else:
                non_self_loop_pair_counts[pair_id] = non_self_loop_pair_counts.get(pair_id, 0) + 1
        row_validity.append((row, is_self_loop, pair_id))

    for pid, cnt in non_self_loop_pair_counts.items():
        if cnt < 2:
            broken_pair_ids.add(pid)

    aligned_raw_rows: List[Dict[str, Any]] = []
    seen_aligned_keys: set[Tuple[str, ...]] = set()
    for row, is_self_loop, pair_id in row_validity:
        if is_self_loop or (pair_id and pair_id in broken_pair_ids):
            continue
        src_id = _clean_ws(row.get("path.0.id", ""))
        dst_id = _clean_ws(row.get("path.2.id", ""))
        dedup_tuple = (
            src_id,
            dst_id,
            str(row.get("path.1.relation", "")),
            str(row.get("path.1.info_source", "")),
            str(row.get("evidence.url", "")),
            str(row.get("evidence.polarity", "")),
            str(row.get("query.stage", "")),
        )
        if dedup_tuple in seen_aligned_keys:
            continue
        seen_aligned_keys.add(dedup_tuple)
        aligned_raw_rows.append(row)
    raw_web_rows = aligned_raw_rows

    # R2.1: Exclude [RETRACTED] and [REAGENT_INDUCIBLE_SYSTEM] from fused subgraph while keeping in audit outputs
    valid_web_rows = [r for r in raw_web_rows if not entity_align.is_noise_evidence_row(r)]
    filtered_noise_rows = [r for r in raw_web_rows if entity_align.is_noise_evidence_row(r)]
    filtered_noise_cards = [c for c in web_cards if entity_align.is_noise_evidence_row(c)]

    if valid_web_rows:
        web_df = pd.DataFrame(valid_web_rows)
        if base_df.empty:
            merged_df = web_df
        else:
            for col in ("evidence.url", "evidence.pub_year", "evidence.inferred_relation", "evidence.polarity"):
                if col not in base_df.columns:
                    base_df[col] = ""
            merged_df = pd.concat([base_df, web_df], ignore_index=True)
    else:
        merged_df = base_df

    merged_df.attrs["raw_web_rows"] = [dict(r) for r in raw_web_rows]

    bridge_rows_added = sum(1 for r in valid_web_rows if r.get("query.stage") == "web_bridge")
    payload = {
        "generated_at": datetime.now(timezone.utc).replace(microsecond=0).isoformat().replace("+00:00", "Z"),
        "web_mode": resolved_mode,
        "web_triggered": True,
        "elapsed_seconds": round(time.monotonic() - web_t0, 3),
        "provider_timings_ms": provider_timings_ms,
        "providers": providers,
        "selected_entities": chosen_entities,
        "entity_strong_counts": gate_info.get("entity_strong_counts", {}),
        "kg_rows": int(len(base_df)),
        "web_rows_added": int(len(valid_web_rows)),
        "bridge_rows_added": int(bridge_rows_added),
        "kg_lookup_hits": int(kg_lookup_hits),
        "filtered_noise_count": int(len(filtered_noise_rows)),
        "raw_web_rows_count": int(len(raw_web_rows)),
        "total_rows": int(len(merged_df)),
        "errors": all_errors,
        "warnings": all_warnings,
        "cards": web_cards,
        "filtered_noise_cards": filtered_noise_cards,
        "raw_web_rows": raw_web_rows,
    }
    return merged_df, payload
