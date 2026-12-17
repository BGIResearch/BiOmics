"""Shared entity alignment, canonical ID, case-variant, noise, and polarity helpers."""

from __future__ import annotations

import ast
from collections import Counter
from concurrent.futures import ThreadPoolExecutor, as_completed
import hashlib
import json
import re
from typing import Any, Callable, Dict, Iterable, List, Mapping, Optional, Sequence, Tuple
import unicodedata

import pandas as pd

GREEK_TO_ASCII: Dict[str, str] = {
    "α": "alpha",
    "β": "beta",
    "γ": "gamma",
    "δ": "delta",
    "ε": "epsilon",
    "ζ": "zeta",
    "η": "eta",
    "θ": "theta",
    "ι": "iota",
    "κ": "kappa",
    "λ": "lambda",
    "μ": "mu",
    "µ": "mu",
    "ν": "nu",
    "ξ": "xi",
    "ο": "omicron",
    "π": "pi",
    "ρ": "rho",
    "σ": "sigma",
    "ς": "sigma",
    "τ": "tau",
    "υ": "upsilon",
    "φ": "phi",
    "χ": "chi",
    "ψ": "psi",
    "ω": "omega",
    "Α": "alpha",
    "Β": "beta",
    "Γ": "gamma",
    "Δ": "delta",
    "Ε": "epsilon",
    "Ζ": "zeta",
    "Η": "eta",
    "Θ": "theta",
    "Ι": "iota",
    "Κ": "kappa",
    "Λ": "lambda",
    "Μ": "mu",
    "Ν": "nu",
    "Ξ": "xi",
    "Ο": "omicron",
    "Π": "pi",
    "Ρ": "rho",
    "Σ": "sigma",
    "Τ": "tau",
    "Υ": "upsilon",
    "Φ": "phi",
    "Χ": "chi",
    "Ψ": "psi",
    "Ω": "omega",
}

CANONICAL_ENTITY_TYPES: Dict[str, str] = {
    "gene": "Gene",
    "protein": "Protein",
    "chemical": "Chemical",
    "drug": "Chemical",
    "compound": "Chemical",
    "disease": "Disease",
    "phenotype": "Phenotype",
    "pathway": "Pathway",
    "cell": "Cell",
    "cell_type": "Cell",
    "cell type": "Cell",
    "tissue": "Tissue",
    "process": "Process",
    "function": "Function",
    "mutation": "Mutation",
    "variant": "Mutation",
    "species": "Species",
    "other": "Other",
    "cell_component": "Cell_Component",
    "cell component": "Cell_Component",
    "stage": "Stage",
}

CASE_EXPANDABLE_TYPES = {
    "Chemical",
    "Disease",
    "Cell",
    "Phenotype",
    "Tissue",
    "Process",
    "Pathway",
    "Function",
}
CASE_SENSITIVE_TYPES = {"Gene", "Protein", "Mutation", "Species"}

NOISE_CAUTION_MARKERS = (
    "RETRACTED",
    "REAGENT_INDUCIBLE_SYSTEM",
    "DISEASE_INDUCING_MODEL",
    "EXPERIMENTAL_REAGENT_OR_VEHICLE",
)

NEGATIVE_CAUTION_MARKERS = (
    "NO_EFFECT_OR_ASSOCIATION",
    "NOT_SUPPORTED",
    "NOT_ASSOCIATED",
    "FAILED_ENDPOINT",
    "LACK_OF_EFFICACY",
    "ANTAGONISTIC",
    "ADVERSE_OR_TOXICITY",
    "TRIAL_TERMINATED",
    "TRIAL_WITHDRAWN",
    "TRIAL_STOPPED",
    "TRIAL_SUSPENDED",
)

NEUTRAL_CAUTION_MARKERS = (
    "TRIAL_PROTOCOL_ONLY",
)

SYNTHETIC_ID_PREFIXES = (
    "WEB_ENTITY:",
    "WEB:",
    "WEB_SRC:",
    "WEB_TARGET:",
    "WEB_CTX:",
)

_ONTOLOGY_ID_RE = re.compile(
    r"^(?:[A-Za-z][A-Za-z0-9_.-]*:\S+|(?:CHEMBL|NCT|CID|DB|ENSG|ENSMUSG|XM_|NM_|NR_|NP_|XP_)\d+[A-Za-z0-9_.-]*)$",
    flags=re.I,
)
_RSID_RE = re.compile(r"^rs\d+(?:\s*\([ACGTacgt/>;,\s-]+\)|[\s_-]+[ACGTacgt/>;-]+)*$", flags=re.I)
_HGVS_RE = re.compile(
    r"(?::[cgmnprCGMNPR]\.|^[cgmnpr]\.\(?(?:[\d*+?=()-]|[A-Z]|[a-z]+\d)|^[CGMNPR]\.\(?(?:[\d*+?=()-]|[A-Za-z]+\d))"
)

_KG_LOOKUP_CACHE: Dict[Tuple[str, str], Optional[Dict[str, str]]] = {}


def clear_kg_lookup_cache() -> None:
    """Clear the process-local KG entity lookup cache."""
    _KG_LOOKUP_CACHE.clear()


def _clean_scalar(value: Any) -> str:
    if value is None:
        return ""
    if not isinstance(value, (list, tuple, dict, set)):
        try:
            na = pd.isna(value)
            if isinstance(na, bool) and na:
                return ""
            if hasattr(na, "item") and bool(na.item()):
                return ""
        except Exception:
            pass
    text = str(value).strip()
    if text.casefold() in {"", "nan", "none", "null"}:
        return ""
    return text


def _greek_ascii(text: str) -> str:
    norm = unicodedata.normalize("NFKD", text)
    stripped = "".join(ch for ch in norm if not unicodedata.combining(ch))
    return "".join(GREEK_TO_ASCII.get(ch, ch) for ch in stripped)


def canonicalize_entity_type(entity_type: Optional[str]) -> str:
    """Map an entity type string onto the canonical BiOmics KG type vocabulary."""
    cleaned = _clean_scalar(entity_type)
    if not cleaned:
        return "Other"
    key = cleaned.casefold().replace("-", "_")
    return CANONICAL_ENTITY_TYPES.get(key, CANONICAL_ENTITY_TYPES.get(key.replace("_", " "), "Other"))


def canonical_slug(text: str) -> str:
    """Build a deterministic lowercase ASCII slug capped at 60 characters."""
    raw = _clean_scalar(text)
    if not raw:
        return "unknown"
    ascii_text = _greek_ascii(raw).lower()
    slug = re.sub(r"[^a-z0-9]+", "_", ascii_text).strip("_")
    if not slug:
        digest = hashlib.sha1(raw.encode("utf-8")).hexdigest()[:8]
        return f"entity_{digest}"
    if len(slug) > 60:
        digest = hashlib.sha1(slug.encode("utf-8")).hexdigest()[:8]
        prefix = slug[:51].rstrip("_") or "entity"
        slug = f"{prefix}_{digest}"
    return slug


def make_web_entity_id(entity_type: Optional[str], name: str) -> str:
    """Create a deterministic cross-source synthetic ID for unmapped web entities."""
    ctype = canonicalize_entity_type(entity_type)
    return f"WEB_ENTITY:{ctype}:{canonical_slug(name)}"


def normalize_entity_key(name: str) -> str:
    """Normalize an entity name for case/Greek/punctuation-insensitive matching."""
    raw = _clean_scalar(name)
    if not raw:
        return ""
    folded = _greek_ascii(raw).casefold()
    return re.sub(r"[^a-z0-9]+", " ", folded).strip()


def entity_match_variants(name: str) -> List[str]:
    """Generate ordered normalized match keys including compact, MeSH inversion, and stems."""
    raw = _clean_scalar(name)
    base = normalize_entity_key(raw)
    if not base:
        return []

    out: List[str] = []
    seen: set[str] = set()
    base_phrases: List[str] = []

    def add_form(phrase: str, *, record_base: bool = False) -> None:
        norm = normalize_entity_key(phrase)
        if not norm:
            return
        if record_base and norm not in base_phrases:
            base_phrases.append(norm)
        if norm not in seen:
            seen.add(norm)
            out.append(norm)
        compact = norm.replace(" ", "")
        if len(compact) >= 4 and compact not in seen:
            seen.add(compact)
            out.append(compact)

    add_form(base, record_base=True)

    deposs = re.sub(r"\b([A-Za-z]{3,})['’]s\b", r"\1", raw)
    if deposs != raw:
        add_form(deposs, record_base=True)

    # Bidirectional MeSH comma inversion ("Carcinoma, Pancreatic" <-> "pancreatic carcinoma",
    # and multi-comma terms like "Leukemia, Myeloid, Acute" <-> "acute myeloid leukemia").
    if "," in raw:
        parts = [part.strip() for part in raw.split(",") if part.strip()]
        left, right = [part.strip() for part in raw.split(",", 1)]
        if left and right:
            add_form(f"{right} {left}", record_base=True)
        if len(parts) >= 3:
            add_form(" ".join(reversed(parts)), record_base=True)
    else:
        tokens = base.split()
        if len(tokens) == 2:
            w1, w2 = tokens
            if len(w1) >= 3 and len(w2) >= 3 and not w1.isdigit() and not w2.isdigit():
                add_form(f"{w2} {w1}", record_base=True)

    # Singular/plural morphological stems while preserving all-caps gene/protein symbols.
    raw_upper_tokens = {
        tok.casefold()
        for tok in re.findall(r"[A-Za-z0-9]+", raw)
        if any(c.isalpha() for c in tok) and tok.isupper()
    }
    for phrase in list(base_phrases):
        words = phrase.split()
        if not words:
            continue
        last = words[-1]
        if last in raw_upper_tokens or any(ch.isdigit() for ch in last):
            continue

        stemmed = last
        if len(last) >= 5 and last.endswith("ies"):
            stemmed = last[:-3] + "y"
        elif len(last) >= 7 and last.endswith(("tases", "lyses")):
            stemmed = last[:-2] + "is"
        elif len(last) >= 5 and last.endswith(("sses", "xes", "ches", "shes")):
            stemmed = last[:-2]
        elif len(last) >= 5 and last.endswith("s") and not last.endswith(("ss", "us", "is", "as", "os", "ies")):
            stemmed = last[:-1]

        if stemmed != last:
            add_form(" ".join(words[:-1] + [stemmed]))

        if len(last) >= 4 and not last.endswith(("s", "x", "z", "ch", "sh", "y")):
            add_form(" ".join(words[:-1] + [last + "s"]))

    return out


def _even_path_indices(columns: Iterable[Any]) -> List[int]:
    indices = {0, 2, 4, 6}
    for col in columns:
        match = re.match(r"^path\.(\d+)\.(?:id|name|type)$", str(col))
        if match:
            idx = int(match.group(1))
            if idx % 2 == 0:
                indices.add(idx)
    return sorted(indices)


def _condition_columns(columns: Iterable[Any]) -> List[str]:
    cols = ["condition", "path.1.condition", "path.3.condition", "path.5.condition"]
    seen = set(cols)
    for col in columns:
        name = str(col)
        if name not in seen and re.match(r"^path\.\d+\.condition$", name):
            cols.append(name)
            seen.add(name)
    return cols


def collect_kg_node_index(df: Optional[pd.DataFrame]) -> Dict[str, Dict[str, str]]:
    """Index all KG nodes across path.{0,2,4,6,...}.{id,name,type} columns."""
    if df is None or df.empty:
        return {}

    even_indices = _even_path_indices(df.columns)
    index: Dict[str, Dict[str, str]] = {}
    priorities: Dict[str, Tuple[int, int]] = {}

    for row in df.to_dict("records"):
        for idx in even_indices:
            nid = _clean_scalar(row.get(f"path.{idx}.id"))
            nname = _clean_scalar(row.get(f"path.{idx}.name"))
            ntype = _clean_scalar(row.get(f"path.{idx}.type"))
            if not nid or not nname:
                continue
            is_real = 0 if nid.startswith(SYNTHETIC_ID_PREFIXES) else 1
            entry = {
                "id": nid,
                "name": nname,
                "type": canonicalize_entity_type(ntype) if ntype else "Other",
            }
            variants = entity_match_variants(nname)
            for pos, key in enumerate(variants):
                prio = (is_real, 1 if pos == 0 else 0)
                if key not in index or prio > priorities[key]:
                    index[key] = entry
                    priorities[key] = prio
    return index


def _row_lookup(row_or_mapping: Any, key: str, default: Any = None) -> Any:
    if row_or_mapping is None:
        return default
    if isinstance(row_or_mapping, Mapping):
        return row_or_mapping.get(key, default)
    if isinstance(row_or_mapping, pd.Series):
        return row_or_mapping[key] if key in row_or_mapping.index else default
    getter = getattr(row_or_mapping, "get", None)
    if callable(getter):
        return getter(key, default)
    return getattr(row_or_mapping, key, default)


def _extract_caution_tokens(row_or_mapping: Any) -> List[str]:
    raw = _row_lookup(row_or_mapping, "cautions")
    if raw is None:
        return []
    items: List[Any]
    if isinstance(raw, (list, tuple, set)):
        items = list(raw)
    elif hasattr(raw, "__iter__") and not isinstance(raw, (str, bytes, bytearray, Mapping)):
        if getattr(raw, "ndim", 1) == 0 and hasattr(raw, "item"):
            items = [raw.item()]
        else:
            items = list(raw)
    else:
        text = _clean_scalar(raw)
        if not text:
            return []
        parsed = None
        if text.startswith("[") and text.endswith("]"):
            try:
                parsed = ast.literal_eval(text)
            except Exception:
                parsed = None
        if isinstance(parsed, (list, tuple, set)):
            items = list(parsed)
        else:
            items = re.split(r"[,;|]+", text)

    tokens: List[str] = []
    for item in items:
        tok = _clean_scalar(item).strip("[]").strip()
        if tok:
            tokens.append(tok.upper())
    return tokens


def _extract_condition_texts(row_or_mapping: Any) -> str:
    cols: List[str]
    if isinstance(row_or_mapping, pd.Series):
        cols = _condition_columns(row_or_mapping.index)
    elif isinstance(row_or_mapping, Mapping):
        cols = _condition_columns(row_or_mapping.keys())
    else:
        cols = _condition_columns([])

    parts: List[str] = []
    for col in cols:
        val = _clean_scalar(_row_lookup(row_or_mapping, col))
        if val:
            parts.append(val)
    return " ; ".join(parts)


def is_noise_evidence_row(row_or_mapping: Any) -> bool:
    """Return True if a row/card is marked [RETRACTED] or [REAGENT_INDUCIBLE_SYSTEM]."""
    if row_or_mapping is None:
        return False
    cond_lower = _extract_condition_texts(row_or_mapping).casefold()
    for marker in NOISE_CAUTION_MARKERS:
        if f"[{marker.casefold()}]" in cond_lower:
            return True
    caution_tokens = set(_extract_caution_tokens(row_or_mapping))
    return any(marker in caution_tokens for marker in NOISE_CAUTION_MARKERS)


def is_negative_polarity_row(row_or_mapping: Any) -> bool:
    """Return True for valid negative-polarity evidence rows (excluding retracted-only)."""
    if row_or_mapping is None:
        return False
    for key in ("evidence.polarity", "evidence_polarity", "polarity"):
        if _clean_scalar(_row_lookup(row_or_mapping, key)).casefold() == "negative":
            return True

    cond_raw = _extract_condition_texts(row_or_mapping)
    cond_lower = cond_raw.casefold()
    if re.search(r"\bpolarity\s*=\s*negative\b", cond_lower):
        return True
    for marker in NEGATIVE_CAUTION_MARKERS:
        marker_lower = marker.casefold()
        if f"[{marker_lower}]" in cond_lower:
            return True
        if "_" in marker and marker_lower in cond_lower:
            return True
        for match in re.finditer(
            rf"(?<![A-Za-z0-9_-]){re.escape(marker)}(?![A-Za-z0-9_])",
            cond_raw,
        ):
            prefix = cond_lower[: match.start()].rstrip()
            if not re.search(r"(?:^|[\s;,(/\[])(?:no|non|not|without|lack\s+of)$", prefix):
                return True

    caution_tokens = set(_extract_caution_tokens(row_or_mapping))
    return any(marker in caution_tokens for marker in NEGATIVE_CAUTION_MARKERS)


def is_neutral_polarity_row(row_or_mapping: Any) -> bool:
    """Return True for neutral / unverified clinical-trial protocol rows."""
    if row_or_mapping is None:
        return False
    for key in ("evidence.polarity", "evidence_polarity", "polarity"):
        if _clean_scalar(_row_lookup(row_or_mapping, key)).casefold() == "neutral":
            return True
    cond_lower = _extract_condition_texts(row_or_mapping).casefold()
    if re.search(r"\bpolarity\s*=\s*neutral\b", cond_lower):
        return True
    for marker in NEUTRAL_CAUTION_MARKERS:
        marker_lower = marker.casefold()
        if f"[{marker_lower}]" in cond_lower or marker_lower in cond_lower:
            return True
    caution_tokens = set(_extract_caution_tokens(row_or_mapping))
    return any(marker in caution_tokens for marker in NEUTRAL_CAUTION_MARKERS)


def _should_skip_case_expand(entity: str) -> bool:
    if len(entity) < 3:
        return True
    if any(ch.isalpha() for ch in entity) and entity == entity.upper():
        return True
    return bool(_ONTOLOGY_ID_RE.match(entity) or _RSID_RE.match(entity) or _HGVS_RE.search(entity))


def expand_case_variants(
    entities: Sequence[str] | str,
    entity_type: Optional[str] = None,
) -> List[str]:
    """Expand capitalized/lowercase variants for safe non-gene/non-symbol entity types."""
    raw_items = [entities] if isinstance(entities, str) else list(entities or [])
    clean_entities: List[str] = []
    seen_clean: set[str] = set()
    for item in raw_items:
        text = _clean_scalar(item)
        if text and text not in seen_clean:
            seen_clean.add(text)
            clean_entities.append(text)

    if not clean_entities or not _clean_scalar(entity_type):
        return clean_entities

    raw_types = [tok.strip() for tok in re.split(r"[|,]", str(entity_type)) if tok.strip()]
    canon_types = [canonicalize_entity_type(tok) for tok in raw_types]
    if not canon_types:
        return clean_entities
    if any(t in CASE_SENSITIVE_TYPES for t in canon_types):
        return clean_entities
    if any(t not in CASE_EXPANDABLE_TYPES for t in canon_types):
        return clean_entities

    out: List[str] = []
    seen: set[str] = set()

    def push(val: str) -> None:
        if val and val not in seen:
            seen.add(val)
            out.append(val)

    for ent in clean_entities:
        push(ent)
        if _should_skip_case_expand(ent):
            continue
        cap = (ent[0].upper() + ent[1:].lower()) if ent[0].isalpha() else ent
        low = ent.lower()
        push(cap)
        push(low)
    return out


def _is_mergeable_node(name: str, ntype: str) -> Tuple[bool, str]:
    ctype = canonicalize_entity_type(ntype) if ntype else ""
    if ctype in CASE_SENSITIVE_TYPES:
        return False, ""
    if (not ntype or ctype == "Other") and not any(ch.isspace() for ch in name) and len(name) <= 12 and (
        any(ch.isupper() for ch in name[1:])
        or (any(ch.isalpha() for ch in name) and name == name.upper())
    ):
        return False, ""
    return True, ctype.casefold() if ctype else ""


def _make_hashable(value: Any) -> Any:
    try:
        hash(value)
        if isinstance(value, float) and pd.isna(value):
            return "__NAN__"
        return value
    except TypeError:
        return json.dumps(value, sort_keys=True, ensure_ascii=False, default=str)


def merge_case_equivalent_nodes(df: Optional[pd.DataFrame]) -> pd.DataFrame:
    """Merge case-equivalent non-gene/non-symbol nodes across path.{0,2,4,6} columns."""
    if df is None:
        return pd.DataFrame()
    if df.empty:
        return df.copy()

    even_indices = _even_path_indices(df.columns)
    present_indices = [
        idx
        for idx in even_indices
        if f"path.{idx}.name" in df.columns or f"path.{idx}.id" in df.columns
    ]
    if not present_indices:
        return df.copy()

    records = df.to_dict("records")
    group_counts: Dict[Tuple[str, str], Counter[Tuple[str, str, str]]] = {}
    first_seen: Dict[Tuple[Tuple[str, str], Tuple[str, str, str]], int] = {}
    occ_idx = 0

    for row in records:
        for idx in present_indices:
            nname = _clean_scalar(row.get(f"path.{idx}.name"))
            if not nname:
                continue
            nid = _clean_scalar(row.get(f"path.{idx}.id"))
            ntype = _clean_scalar(row.get(f"path.{idx}.type"))
            mergeable, type_bucket = _is_mergeable_node(nname, ntype)
            if not mergeable:
                continue
            canonical_ntype = canonicalize_entity_type(ntype) if ntype else ""
            gkey = (type_bucket, nname.casefold())
            rep = (nid, nname, canonical_ntype)
            group_counts.setdefault(gkey, Counter())[rep] += 1
            if (gkey, rep) not in first_seen:
                first_seen[(gkey, rep)] = occ_idx
            occ_idx += 1

    canonical_map: Dict[Tuple[str, str], Tuple[str, str, str]] = {}
    for gkey, counter in group_counts.items():
        best_rep = max(
            counter.keys(),
            key=lambda rep: (
                1 if (rep[0] and not rep[0].startswith(SYNTHETIC_ID_PREFIXES)) else 0,
                1 if rep[0] else 0,
                1 if rep[2] else 0,
                counter[rep],
                -first_seen[(gkey, rep)],
            ),
        )
        canonical_map[gkey] = best_rep

    out = df.copy()
    for idx in present_indices:
        id_col = f"path.{idx}.id"
        name_col = f"path.{idx}.name"
        type_col = f"path.{idx}.type"
        if name_col not in out.columns:
            continue
        new_ids = list(out[id_col]) if id_col in out.columns else None
        new_names = list(out[name_col])
        new_types = list(out[type_col]) if type_col in out.columns else None
        changed = False

        for row_i in range(len(out)):
            nname = _clean_scalar(new_names[row_i])
            if not nname:
                continue
            ntype = _clean_scalar(new_types[row_i]) if new_types is not None else ""
            mergeable, type_bucket = _is_mergeable_node(nname, ntype)
            if not mergeable:
                continue
            rep = canonical_map.get((type_bucket, nname.casefold()))
            if not rep:
                continue
            cid, cname, ctype = rep
            if cname and new_names[row_i] != cname:
                new_names[row_i] = cname
                changed = True
            if new_ids is not None and cid and new_ids[row_i] != cid:
                new_ids[row_i] = cid
                changed = True
            if new_types is not None and ctype and new_types[row_i] != ctype:
                new_types[row_i] = ctype
                changed = True

        if changed:
            out[name_col] = new_names
            if new_ids is not None:
                out[id_col] = new_ids
            if new_types is not None:
                out[type_col] = new_types

    key_cols = [
        col
        for col in out.columns
        if re.match(
            r"^path\.\d+\.(?:id|name|relation|info_source|relation_confidence|original_relation|condition)$",
            str(col),
        )
    ]
    for ev_col in (
        "evidence.origin",
        "evidence.url",
        "evidence.pub_year",
        "evidence.pmid",
        "evidence.polarity",
        "evidence.inferred_relation",
        "evidence.snippet",
        "query.stage",
    ):
        if ev_col in out.columns:
            key_cols.append(ev_col)
    if key_cols:
        keys = out[key_cols].copy()
        for col in key_cols:
            keys[col] = keys[col].map(_make_hashable)
        out = out.loc[~keys.duplicated()].reset_index(drop=True)

    return out


def _extract_label_type(val: Any) -> str:
    if isinstance(val, (list, tuple, set)):
        items = list(val)
    elif hasattr(val, "__iter__") and not isinstance(val, (str, bytes, bytearray, Mapping)):
        if getattr(val, "ndim", 1) == 0 and hasattr(val, "item"):
            items = [val.item()]
        else:
            items = list(val)
    else:
        text = _clean_scalar(val)
        if not text:
            return "Other"
        if text.startswith("[") and text.endswith("]"):
            try:
                parsed = ast.literal_eval(text)
                items = list(parsed) if isinstance(parsed, (list, tuple, set)) else [text]
            except Exception:
                items = [text]
        else:
            items = [part.strip() for part in re.split(r"[,;|]+", text) if part.strip()]

    for item in items:
        canon = canonicalize_entity_type(str(item))
        if canon != "Other":
            return canon
    return "Other"


def _first_present(row: Mapping[str, Any], candidates: Sequence[str]) -> Any:
    for key in candidates:
        if key in row and _clean_scalar(row.get(key)):
            return row.get(key)
    return None


def _lookup_cache_key(valid_hint: str, name: str) -> Tuple[str, str]:
    if valid_hint in CASE_EXPANDABLE_TYPES:
        return (valid_hint.casefold(), normalize_entity_key(name) or name.casefold())
    return (valid_hint.casefold(), name.strip())


def _cypher_lower_forms(qname: str) -> set[str]:
    forms: set[str] = {qname.casefold()}
    greek_folded = _greek_ascii(qname).casefold()
    if greek_folded:
        forms.add(greek_folded)
        forms.add(re.sub(r"\s+", "-", greek_folded))
    for variant in entity_match_variants(qname):
        forms.add(variant)
        if " " in variant:
            forms.add(re.sub(r"\s+", "-", variant))
            parts = variant.split()
            if len(parts) == 2:
                forms.add(f"{parts[0]}, {parts[1]}")
                forms.add(f"{parts[1]}, {parts[0]}")
            elif len(parts) >= 3:
                for split_idx in range(1, min(len(parts), 7)):
                    forms.add(f"{' '.join(parts[split_idx:])}, {' '.join(parts[:split_idx])}")
                forms.add(f"{parts[0]}, {' '.join(parts[1:])}")
                forms.add(", ".join(reversed(parts)))
    return {form for form in forms if form}


def batch_lookup_kg_entities(
    names: Sequence[str],
    entity_type_hint: Optional[str] = None,
    cypher_fn: Optional[Callable[..., pd.DataFrame]] = None,
    relation_fn: Optional[Callable[..., pd.DataFrame]] = None,
    *,
    cache: Optional[Dict[Tuple[str, str], Optional[Dict[str, str]]]] = None,
) -> Dict[str, Dict[str, str]]:
    """Resolve entity names against the KG via batched /v1/cypher or /v1/relation fallback."""
    unique_names: List[str] = []
    seen_names: set[str] = set()
    for raw in names or []:
        cleaned = _clean_scalar(raw)
        if cleaned and cleaned not in seen_names:
            seen_names.add(cleaned)
            unique_names.append(cleaned)
    if not unique_names:
        return {}

    active_cache = cache if cache is not None else _KG_LOOKUP_CACHE
    hint_canon = canonicalize_entity_type(entity_type_hint) if _clean_scalar(entity_type_hint) else ""
    valid_hint = hint_canon if hint_canon and hint_canon != "Other" else ""

    results: Dict[str, Dict[str, str]] = {}
    pending: List[str] = []
    pending_groups: Dict[Tuple[str, str], List[str]] = {}
    for qname in unique_names:
        ckey = _lookup_cache_key(valid_hint, qname)
        if ckey in active_cache:
            cached = active_cache[ckey]
            if cached:
                results[qname] = dict(cached)
        else:
            pending.append(qname)
            pending_groups.setdefault(ckey, []).append(qname)

    if not pending:
        return results

    # Tier A: Batched /v1/cypher lookup
    resolved_cypher_fn = cypher_fn
    if resolved_cypher_fn is None:
        try:
            from querygraph import query_cypher as _default_query_cypher

            resolved_cypher_fn = _default_query_cypher
        except Exception:
            resolved_cypher_fn = None

    cypher_ok = False
    if resolved_cypher_fn is not None:
        label_clause = (
            f":{valid_hint}"
            if valid_hint and re.fullmatch(r"[A-Za-z_][A-Za-z0-9_]*", valid_hint)
            else ""
        )
        lower_names = sorted(
            {form for qname in pending for form in _cypher_lower_forms(qname)}
        )
        cypher = (
            f"MATCH (n{label_clause}) "
            "WHERE n.name IN $names OR toLower(n.name) IN $lower_names "
            "RETURN n.id AS id, n.name AS name, labels(n) AS labels"
        )
        try:
            cdf = resolved_cypher_fn(
                cypher,
                parameters={"names": pending, "lower_names": lower_names},
            )
            cypher_ok = True
            variant_index: Dict[str, Dict[str, str]] = {}
            variant_prios: Dict[str, Tuple[int, int]] = {}
            if cdf is not None and not cdf.empty:
                for row in cdf.to_dict("records"):
                    nid = _clean_scalar(_first_present(row, ("id", "n.id", "path.0.id")))
                    nname = _clean_scalar(_first_present(row, ("name", "n.name", "path.0.name")))
                    if not nid or not nname:
                        continue
                    raw_type = _first_present(row, ("type", "n.type", "path.0.type", "labels", "labels(n)"))
                    ntype = _extract_label_type(raw_type)
                    if ntype == "Other" and valid_hint:
                        ntype = valid_hint
                    entry = {"id": nid, "name": nname, "type": ntype}
                    is_real = 0 if nid.startswith(SYNTHETIC_ID_PREFIXES) else 1
                    for pos, vkey in enumerate(entity_match_variants(nname)):
                        prio = (is_real, 1 if pos == 0 else 0)
                        if vkey not in variant_index or prio > variant_prios[vkey]:
                            variant_index[vkey] = entry
                            variant_prios[vkey] = prio

            for ckey, qgroup in pending_groups.items():
                matched: Optional[Dict[str, str]] = None
                for qname in qgroup:
                    for vkey in entity_match_variants(qname):
                        if vkey in variant_index:
                            matched = variant_index[vkey]
                            break
                    if matched:
                        break
                active_cache[ckey] = dict(matched) if matched else None
                if matched:
                    for qname in qgroup:
                        results[qname] = dict(matched)
        except Exception:
            cypher_ok = False

    if cypher_ok:
        return results

    # Tier B: Per-entity /v1/relation fallback with limit_number=1 to avoid hub starvation.
    resolved_relation_fn = relation_fn
    if resolved_relation_fn is None:
        try:
            from querygraph import _query_relation_single_batch as _default_relation_fn

            resolved_relation_fn = _default_relation_fn
        except Exception:
            resolved_relation_fn = None

    if resolved_relation_fn is None:
        return results

    def _lookup_one_group(
        ckey: Tuple[str, str], qgroup: List[str]
    ) -> Tuple[Tuple[str, str], List[str], Optional[Dict[str, str]], bool]:
        probe = expand_case_variants(qgroup, valid_hint or None)
        try:
            rdf = resolved_relation_fn(
                source_entity_set=probe,
                target_entity_set=None,
                relation=None,
                multi_hop=1,
                directed=False,
                source_entity_type=valid_hint or None,
                target_entity_type=None,
                query_attribution="name",
                limit_number=1,
                return_type="dataframe",
            )
        except Exception:
            return ckey, qgroup, None, False

        if rdf is None or rdf.empty:
            return ckey, qgroup, None, True

        idx_map = collect_kg_node_index(rdf)
        for qname in qgroup:
            for vkey in entity_match_variants(qname):
                if vkey in idx_map:
                    return ckey, qgroup, dict(idx_map[vkey]), True
        return ckey, qgroup, None, True

    group_list = list(pending_groups.items())
    if len(group_list) == 1:
        ckey, qgroup, matched, clean_miss_ok = _lookup_one_group(*group_list[0])
        if clean_miss_ok:
            active_cache[ckey] = dict(matched) if matched else None
        if matched:
            for qname in qgroup:
                results[qname] = dict(matched)
    else:
        with ThreadPoolExecutor(max_workers=min(4, len(group_list))) as pool:
            futures = [pool.submit(_lookup_one_group, ckey, qgroup) for ckey, qgroup in group_list]
            for fut in as_completed(futures):
                ckey, qgroup, matched, clean_miss_ok = fut.result()
                if clean_miss_ok:
                    active_cache[ckey] = dict(matched) if matched else None
                if matched:
                    for qname in qgroup:
                        results[qname] = dict(matched)

    return results
