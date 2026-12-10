import argparse
import ast
from collections.abc import Mapping
import io
from pathlib import Path
import re
import sys
import tokenize

import pandas as pd
import networkx as nx
from scipy import sparse
import scanpy as sc
import numpy as np

try:
    import entity_align
except ImportError:  # pragma: no cover - fallback when loaded via importlib or outside scripts/
    try:
        from . import entity_align
    except ImportError:
        _scripts_dir = str(Path(__file__).resolve().parent)
        if _scripts_dir not in sys.path:
            sys.path.insert(0, _scripts_dir)
        import entity_align


def _coerce_gene_list(value):
    """Normalize a scalar or list-like cell from CSV into clean non-empty entity names."""
    is_list, raw_items = _parse_group_cell_items(value)
    if not is_list:
        scalar = raw_items[0] if raw_items else None
        token = entity_align._clean_scalar(scalar)
        return [token] if token else []

    cleaned = []
    for item in raw_items:
        token = entity_align._clean_scalar(item)
        if token:
            cleaned.append(token)
    return cleaned


def _coerce_slot_list(value):
    """Normalize a scalar or list-like cell while preserving positional slots."""
    is_list, raw_items = _parse_group_cell_items(value)
    if not is_list:
        scalar = raw_items[0] if raw_items else None
        token = entity_align._clean_scalar(scalar)
        return [token] if token else []
    return [entity_align._clean_scalar(item) for item in raw_items]


def _coerce_type_list(value):
    """Normalize path.0.type while preserving positional slots (empty/None/NaN -> 'Gene')."""
    is_list, raw_items = _parse_group_cell_items(value)
    if not is_list:
        scalar = raw_items[0] if raw_items else None
        token = entity_align._clean_scalar(scalar)
        return [token] if token else []
    return [entity_align._clean_scalar(item) or "Gene" for item in raw_items]


def _is_list_like_cell(value):
    is_list, _ = _parse_group_cell_items(value)
    return is_list


_NONFINITE_LITERAL_NAMES = frozenset({"nan", "inf"})


def _sanitize_nonfinite_literals(text):
    tokens = list(tokenize.generate_tokens(io.StringIO(text).readline))
    out_tokens = []
    replaced = False
    prev_sig = None
    i = 0
    n = len(tokens)
    skip_trivia = {
        tokenize.NL,
        tokenize.NEWLINE,
        tokenize.COMMENT,
        tokenize.INDENT,
        tokenize.DEDENT,
        tokenize.ENDMARKER,
    }
    while i < n:
        tok = tokens[i]
        if (
            tok.type == tokenize.OP
            and tok.string in {"+", "-"}
            and (
                prev_sig is None
                or (prev_sig.type == tokenize.OP and prev_sig.string in {"[", "(", "{", ",", ":"})
            )
        ):
            j = i + 1
            while j < n and tokens[j].type in {tokenize.NL, tokenize.NEWLINE, tokenize.COMMENT}:
                j += 1
            if (
                j < n
                and tokens[j].type == tokenize.NAME
                and tokens[j].string.lower() in _NONFINITE_LITERAL_NAMES
            ):
                replaced = True
                i += 1
                continue
        if tok.type == tokenize.NAME and tok.string.lower() in _NONFINITE_LITERAL_NAMES:
            out_tokens.append((tokenize.NAME, "None"))
            replaced = True
            prev_sig = tok
        else:
            out_tokens.append((tok.type, tok.string))
            if tok.type not in skip_trivia:
                prev_sig = tok
        i += 1
    if not replaced:
        return None
    return tokenize.untokenize(out_tokens)


def _parse_group_cell_items(value):
    if isinstance(value, (list, tuple, set)):
        return True, list(value)
    if hasattr(value, "__iter__") and not isinstance(value, (str, bytes, bytearray, Mapping)):
        if getattr(value, "ndim", 1) == 0 and hasattr(value, "item"):
            return False, [value.item()]
        return True, list(value)
    if isinstance(value, str):
        text = value.strip()
        if (text.startswith("[") and text.endswith("]")) or (
            text.startswith("(") and text.endswith(")")
        ):
            try:
                parsed = ast.literal_eval(text)
                if isinstance(parsed, (list, tuple, set)):
                    return True, list(parsed)
            except Exception:
                try:
                    sanitized = _sanitize_nonfinite_literals(text)
                    if sanitized is not None:
                        parsed = ast.literal_eval(sanitized)
                        if isinstance(parsed, (list, tuple, set)):
                            return True, list(parsed)
                except Exception:
                    pass
    return False, [value]


def _extract_group_check_columns(row):
    cols = list(row.index) if isinstance(row, pd.Series) else list(row.keys())
    cond_cols = [
        c for c in cols
        if str(c) == "condition" or re.match(r"^path\.\d+\.condition$", str(c))
    ]
    pol_cols = [c for c in ("evidence.polarity", "evidence_polarity", "polarity") if c in cols]
    check_cols = cond_cols + (["cautions"] if "cautions" in cols else []) + pol_cols

    parsed_cols = []
    has_list = False
    max_len = 0
    for col in check_cols:
        is_list, items = _parse_group_cell_items(entity_align._row_lookup(row, col, None))
        parsed_cols.append((col, is_list, items))
        if is_list:
            has_list = True
            if len(items) > max_len:
                max_len = len(items)
    return parsed_cols, has_list, max_len


def _slot_is_noise_or_negative(parsed_cols, idx):
    edge_row = {}
    for col, is_list, items in parsed_cols:
        if is_list:
            edge_row[col] = items[idx] if idx < len(items) else ""
        elif items:
            edge_row[col] = items[0]
    return bool(
        edge_row
        and (
            entity_align.is_noise_evidence_row(edge_row)
            or entity_align.is_negative_polarity_row(edge_row)
            or (hasattr(entity_align, "is_neutral_polarity_row") and entity_align.is_neutral_polarity_row(edge_row))
        )
    )


def _is_noise_or_negative_row(row, *, count_mode=False):
    """Return True if a row should be excluded from embedding graph construction."""
    if not count_mode:
        return bool(
            entity_align.is_noise_evidence_row(row)
            or entity_align.is_negative_polarity_row(row)
            or (hasattr(entity_align, "is_neutral_polarity_row") and entity_align.is_neutral_polarity_row(row))
        )

    neg_cnt = entity_align._row_lookup(row, "negative_evidence_count", 0)
    try:
        neg_cnt_val = float(neg_cnt) if neg_cnt is not None and not pd.isna(neg_cnt) else 0.0
    except Exception:
        neg_cnt_val = 0.0
    if neg_cnt_val > 0 and not _coerce_gene_list(entity_align._row_lookup(row, "path.0.name", None)):
        return True

    parsed_cols, has_list, max_len = _extract_group_check_columns(row)

    if not has_list:
        return bool(
            entity_align.is_noise_evidence_row(row)
            or entity_align.is_negative_polarity_row(row)
            or (hasattr(entity_align, "is_neutral_polarity_row") and entity_align.is_neutral_polarity_row(row))
        )

    if max_len == 0:
        scalar_row = {
            col: items[0]
            for col, is_list, items in parsed_cols
            if not is_list and items
        }
        return bool(
            scalar_row
            and (
                entity_align.is_noise_evidence_row(scalar_row)
                or entity_align.is_negative_polarity_row(scalar_row)
                or (hasattr(entity_align, "is_neutral_polarity_row") and entity_align.is_neutral_polarity_row(scalar_row))
            )
        )

    for idx in range(max_len):
        if not _slot_is_noise_or_negative(parsed_cols, idx):
            return False
    return True


def _filter_valid_positive_rows(df, *, count_mode=False):
    if df is None:
        return pd.DataFrame()
    if df.empty:
        return df.copy()
    drop_mask = df.apply(lambda r: _is_noise_or_negative_row(r, count_mode=count_mode), axis=1).astype(bool)
    return df.loc[~drop_mask].copy() if drop_mask.any() else df.copy()


def _node_type_rank(node_type):
    text = str(node_type or "")
    if text.startswith("KG_") and text != "KG_Other":
        return 2
    if text == "Gene":
        return 1
    return 0


def _add_typed_node(nxg, name, raw_type, *, default_type="Other"):
    clean_type = entity_align._clean_scalar(raw_type) or default_type
    node_type = "Gene" if clean_type == "Gene" else f"KG_{clean_type}"
    if nxg.has_node(name):
        existing_type = nxg.nodes[name].get("type", "")
        if _node_type_rank(node_type) < _node_type_rank(existing_type):
            node_type = existing_type
    nxg.add_node(name, type=node_type)


def query_df2nxg(df, directed=False, reverse_direct=False):
    """
    Converts a query result DataFrame (`df`) into a NetworkX graph (`nx.Graph` or `nx.DiGraph`).

    Filters out noise ([RETRACTED]/[REAGENT_INDUCIBLE_SYSTEM]) and negative-polarity
    rows, supports multi-hop paths (path.0/2/4/6), and handles missing/NaN types safely.
    """
    nxg = nx.DiGraph() if directed else nx.Graph()
    df = _filter_valid_positive_rows(df, count_mode=False)
    if df.empty:
        return nxg

    even_indices = [
        idx for idx in entity_align._even_path_indices(df.columns)
        if f"path.{idx}.name" in df.columns
    ]
    hop_pairs = [
        (even_indices[i], even_indices[i + 1])
        for i in range(len(even_indices) - 1)
        if even_indices[i + 1] == even_indices[i] + 2
    ]
    if not hop_pairs and {"path.0.name", "path.2.name"}.issubset(df.columns):
        hop_pairs = [(0, 2)]

    for _, row in df.iterrows():
        for src_idx, dst_idx in hop_pairs:
            src_name = entity_align._clean_scalar(row.get(f"path.{src_idx}.name"))
            dst_name = entity_align._clean_scalar(row.get(f"path.{dst_idx}.name"))
            if not src_name or not dst_name:
                continue

            _add_typed_node(nxg, src_name, row.get(f"path.{src_idx}.type"), default_type="Other")
            _add_typed_node(nxg, dst_name, row.get(f"path.{dst_idx}.type"), default_type="Other")

            u, v = src_name, dst_name
            rev_val = row.get(f"path.{src_idx + 1}.reversed")
            if rev_val is not None and str(rev_val).strip().lower() in ("true", "1", "yes"):
                u, v = v, u
            if reverse_direct:
                u, v = v, u
            nxg.add_edge(u, v)
    return nxg


def count_df2nxg(df, directed=False, reverse_direct=False):
    """
    Converts a count DataFrame (`df`) into a NetworkX graph (`nx.Graph` or `nx.DiGraph`).

    Filters out noise, negative-polarity, and empty gene-list rows before adding nodes/edges.
    """
    nxg = nx.DiGraph() if directed else nx.Graph()
    df = _filter_valid_positive_rows(df, count_mode=True)
    if df.empty:
        return nxg

    for _, row in df.iterrows():
        raw_genes = _coerce_slot_list(row.get("path.0.name"))
        target = entity_align._clean_scalar(row.get("path.2.name"))
        if not any(raw_genes) or not target:
            continue

        raw_src_types = _coerce_type_list(row.get("path.0.type"))
        parsed_cols, has_list, _ = _extract_group_check_columns(row)

        valid_entries = []
        for idx, g in enumerate(raw_genes):
            if not g:
                continue
            if has_list and _slot_is_noise_or_negative(parsed_cols, idx):
                continue
            if len(raw_src_types) == len(raw_genes):
                g_type = raw_src_types[idx] or "Gene"
            elif len(raw_src_types) == 1:
                g_type = raw_src_types[0] or "Gene"
            else:
                g_type = "Gene"
            valid_entries.append((g, g_type))

        if not valid_entries:
            continue

        _add_typed_node(nxg, target, row.get("path.2.type"), default_type="Other")
        for g, g_type in valid_entries:
            _add_typed_node(nxg, g, g_type, default_type="Gene")
            if reverse_direct:
                nxg.add_edge(target, g)
            else:
                nxg.add_edge(g, target)
    return nxg


def df2nxg(df, directed=False, reverse_direct=False):
    """
    Converts a query result DataFrame (`df`) into a NetworkX graph (`nx.Graph` or `nx.DiGraph`).
    """
    if df is None or df.empty:
        return nx.DiGraph() if directed else nx.Graph()
    if any(_is_list_like_cell(v) for v in df["path.0.name"]):
        return count_df2nxg(df, directed=directed, reverse_direct=reverse_direct)
    return query_df2nxg(df, directed=directed, reverse_direct=reverse_direct)


def adata2nxg(adata, directed=False, reverse_direct=False, cell_neighbor=False):
    """
    Converts an AnnData (`adata`) object into a NetworkX graph (`nx.Graph` or `nx.DiGraph`).

    This function constructs a network representation of single-cell transcriptomics data, including:
    - Cell-gene expression relationships (extracted from `adata.X`).
    - Optional cell-cell adjacency relationships (extracted from `adata.obsp['connectivities']` if `cell_neighbor=True`).

    Args:
        adata (AnnData): A single-cell data object that must contain:
            - `adata.X`: Cell-gene expression matrix (in sparse matrix format).
            - `adata.obs_names`: Cell names.
            - `adata.var_names`: Gene names.
            - `adata.obsp['connectivities']` (optional): Cell adjacency matrix (used when `cell_neighbor=True`).
        directed (bool, optional): Whether to create a directed graph. Defaults to `False` (undirected graph).
        reverse_direct (bool, optional): If `directed=True`, this parameter determines whether to reverse
                                         the edge direction (making the endpoint point to the start point).
                                         Defaults to `False`.
        cell_neighbor (bool, optional): Whether to add cell-cell adjacency relationships based on
                                        `adata.obsp['connectivities']`. Defaults to `False`.

    Returns:
        networkx.Graph or networkx.DiGraph: A NetworkX graph representing the single-cell data.
    """
    if sparse.issparse(adata.X):
        expr = adata.X.tocoo()
    else:
        expr = sparse.coo_array(adata.X)
        print('adata.X seems not a sparse matrix, please check whether the adata.X is raw count or log normalized count')
    Omics_edges = []
    Omics_nodes = {}

    celllist = adata.obs_names
    genelist = adata.var_names

    for x in genelist:
        Omics_nodes[x] = {'type': 'Gene'}

    for x in celllist:
        Omics_nodes[x] = {'type': 'Omics_Cell'}

    for x, y in zip(expr.row, expr.col):
        Omics_edges.append([celllist[x], genelist[y]])

    if cell_neighbor:
        if 'connectivities' in adata.obsp:
            neighbor = adata.obsp['connectivities'].tocoo()
            for x, y in zip(neighbor.row, neighbor.col):
                Omics_edges.append([celllist[x], celllist[y]])
        else:
            print('the adata must run sc.pp.neighbor first when cell_neighbor=True, skipping cell neighbor edges')

    Omics_nodes = [[x, y] for x, y in Omics_nodes.items()]
    if directed:
        nxg = nx.DiGraph()
    else:
        nxg = nx.Graph()
    #nxg = nx.Graph()
    nxg.add_nodes_from(Omics_nodes)
    if reverse_direct:
        nxg.add_edges_from(Omics_edges)
    else:
        nxg.add_edges_from([x[::-1] for x in Omics_edges])
    return nxg


def combine_graph(adata, df, directed=False, omics_reverse_direct=False, kg_reverse_direct=False, cell_neighbor=False):
    """
    Constructs an integrated network graph by combining single-cell omics data (`adata`) and a knowledge graph (`df`).

    This function merges single-cell transcriptomics data with knowledge graph data to create a unified `networkx` graph
    for further analysis and visualization.

    Args:
        adata (AnnData): An `AnnData` object containing single-cell transcriptomics data.
        df (pandas.DataFrame): A DataFrame containing edge data from a knowledge graph.
        directed (bool, optional): Whether to create a directed graph. Defaults to `False`.
        omics_reverse_direct (bool, optional): Whether to reverse the edge direction in the omics network. Defaults to `False`.
        kg_reverse_direct (bool, optional): Whether to reverse the edge direction in the knowledge graph network. Defaults to `False`.
        cell_neighbor (bool, optional): Whether to include cell-cell adjacency information (adds edges between neighboring cells). Defaults to `False`.

    Returns:
        networkx.Graph or networkx.DiGraph: An integrated network graph combining single-cell data and the knowledge graph.
    """
    Omics_Graph = adata2nxg(adata, directed=directed, reverse_direct=omics_reverse_direct, cell_neighbor=cell_neighbor)
    KG_Graph = df2nxg(df, directed=directed, reverse_direct=kg_reverse_direct)
    return nx.compose(Omics_Graph, KG_Graph)


def _cell_has_gene_type(value):
    return any(token.casefold() == "gene" for token in _coerce_type_list(value))


def _valid_count_row_genes(row):
    raw_genes = _coerce_slot_list(entity_align._row_lookup(row, "path.0.name", None))
    if not any(raw_genes):
        return []
    parsed_cols, has_list, _ = _extract_group_check_columns(row)
    valid = []
    for idx, g in enumerate(raw_genes):
        if not g:
            continue
        if has_list and _slot_is_noise_or_negative(parsed_cols, idx):
            continue
        valid.append(g)
    return valid


def _prepare_integrated_graph(adata_sub_path, query_df_path, cell_neighbor=False):
    """Load inputs, retain query genes present in AnnData, and compose the graph."""
    adata = sc.read(adata_sub_path)
    df = pd.read_csv(query_df_path)
    is_count_mode = (
        "path.0.name" in df.columns
        and any(_is_list_like_cell(v) for v in df["path.0.name"])
    )
    is_rank_or_count_df = is_count_mode or any(
        col in df.columns
        for col in (
            "path.2.match_count",
            "path.2.rank_voting",
            "path.2.info_source_count",
            "path.2.enrich_pvalue",
        )
    )
    if (
        "path.0.type" not in df.columns
        and is_rank_or_count_df
        and {"path.0.name", "path.2.name", "path.2.type"}.issubset(df.columns)
    ):
        df["path.0.type"] = "Gene"

    required_columns = {"path.0.name", "path.0.type", "path.2.name", "path.2.type"}
    missing_columns = sorted(required_columns - set(df.columns))
    if missing_columns:
        raise ValueError(
            "The query CSV is missing required columns: " + ", ".join(missing_columns)
        )
    if df.empty:
        raise ValueError("The query CSV contains no rows.")

    df = _filter_valid_positive_rows(df, count_mode=is_count_mode)
    if df.empty:
        raise ValueError(
            "No valid positive evidence rows remain after filtering noise "
            "([RETRACTED]/[REAGENT_INDUCIBLE_SYSTEM]) and negative-polarity edges."
        )

    # gene subset progress
    h5ad_gene_list = list(adata.var_names)
    h5ad_gene_set = set(h5ad_gene_list)

    if is_count_mode:
        row_source_genes = df.apply(_valid_count_row_genes, axis=1)
    else:
        row_source_genes = df["path.0.name"].apply(_coerce_gene_list)

    delete_row = set()
    if "path.0.type" in df:
        source_gene_missing = (
            df["path.0.type"].apply(_cell_has_gene_type)
            & (~row_source_genes.apply(lambda genes: any(g in h5ad_gene_set for g in genes)))
        )
        for x in df.loc[source_gene_missing].index:
            delete_row.add(x)

    if "path.2.type" in df:
        target_gene_missing = (
            df["path.2.type"].apply(_cell_has_gene_type)
            & (~df["path.2.name"].apply(lambda value: any(g in h5ad_gene_set for g in _coerce_gene_list(value))))
        )
        for x in df.loc[target_gene_missing].index:
            delete_row.add(x)

    df_sub = df.loc[[x for x in df.index if x not in delete_row]]
    if df_sub.empty:
        raise ValueError("No query rows contain genes present in the AnnData var_names.")

    validate_gene_set = set()

    for genes in row_source_genes.loc[df_sub.index]:
        for y in genes:
            validate_gene_set.add(y)

    for x in df_sub.loc[df_sub["path.2.type"].apply(_cell_has_gene_type), "path.2.name"]:
        for y in _coerce_gene_list(x):
            validate_gene_set.add(y)

    # Preserve AnnData variable order for deterministic graph construction.
    validate_gene_list = [x for x in h5ad_gene_list if x in validate_gene_set]
    if not validate_gene_list:
        raise ValueError("No query genes were found in the AnnData var_names.")
    adata_sub = adata[:, validate_gene_list].copy()
    nxg = combine_graph(adata_sub, df_sub, cell_neighbor=cell_neighbor)
    if nxg.number_of_edges() == 0:
        raise ValueError("No valid positive KG-omics edges remain after filtering.")
    return adata_sub, nxg


def _graph_obs(nxg):
    node_names = list(nxg.nodes)
    obs = pd.DataFrame(
        {
            "entity_type": [str(nxg.nodes[node].get("type", "Unknown")) for node in node_names],
            "entity_name": [str(node) for node in node_names],
        },
        index=pd.Index(node_names, dtype=str),
    )
    return node_names, obs


def _pairwise_distance(left, right, metric="euclidean"):
    left = np.asarray(left, dtype=np.float64)
    right = np.asarray(right, dtype=np.float64)
    if metric == "euclidean":
        left_squared = np.sum(left * left, axis=1, keepdims=True)
        right_squared = np.sum(right * right, axis=1, keepdims=True).T
        return np.sqrt(
            np.maximum(left_squared + right_squared - 2.0 * (left @ right.T), 0.0)
        )
    if metric == "cosine":
        left_norm = np.linalg.norm(left, axis=1, keepdims=True)
        right_norm = np.linalg.norm(right, axis=1, keepdims=True)
        left_unit = np.divide(left, left_norm, out=np.zeros_like(left), where=left_norm > 0)
        right_unit = np.divide(right, right_norm, out=np.zeros_like(right), where=right_norm > 0)
        return np.clip(1.0 - left_unit @ right_unit.T, 0.0, 2.0)
    raise ValueError("distance metric must be 'euclidean' or 'cosine'.")


def _add_kg_omics_distance(adata_graph, embedding_key, metric):
    entity_types = adata_graph.obs["entity_type"].astype(str)
    kg_mask = entity_types.str.startswith("KG_")
    omics_mask = entity_types.str.startswith("Omics_")
    if not kg_mask.any():
        raise ValueError("The integrated graph contains no KG entity nodes.")
    if not omics_mask.any():
        raise ValueError("The integrated graph contains no omics cell nodes.")

    representation = np.asarray(adata_graph.obsm[embedding_key], dtype=np.float64)
    kg_representation = representation[np.asarray(kg_mask)]
    omics_representation = representation[np.asarray(omics_mask)]
    distances = _pairwise_distance(kg_representation, omics_representation, metric=metric)
    adata_graph.uns["KG_Omics_distance"] = pd.DataFrame(
        distances.T,
        index=adata_graph.obs_names[omics_mask],
        columns=adata_graph.obs_names[kg_mask],
    )


def _copy_omics_obs(adata_graph, adata_sub):
    for column in adata_sub.obs.columns:
        values = adata_sub.obs[column].reindex(adata_graph.obs_names)
        adata_graph.obs[column] = values.to_numpy()


def UMAP_graph(adata_sub_path, query_df_path, cell_neighbor=False, distance_metric="euclidean"):
    """Build the legacy adjacency/PCA/UMAP integrated graph embedding."""
    adata_sub, nxg = _prepare_integrated_graph(
        adata_sub_path,
        query_df_path,
        cell_neighbor=cell_neighbor,
    )

    # Build adjacency matrix from the merged graph.
    node_names, obs = _graph_obs(nxg)
    adj_matrix = sparse.csr_matrix(nx.adjacency_matrix(nxg, nodelist=node_names))

    adata_graph = sc.AnnData(adj_matrix, obs=obs, var=obs)
    sc.pp.pca(adata_graph)
    adata_graph.obsp['connectivities'] = adj_matrix
    adata_graph.obsp["distances"] = adj_matrix
    adata_graph.uns["neighbors"] = {'connectivities_key': 'connectivities',
                                    'distances_key': 'distances',
                                    'params': {'n_neighbors': int(len(adj_matrix.data) / adj_matrix.shape[0]),
                                    'method': 'umap',
                                    'random_state': 0,
                                    'metric': 'euclidean'}}
    sc.tl.umap(adata_graph)
    _add_kg_omics_distance(adata_graph, "X_pca", metric=distance_metric)
    _copy_omics_obs(adata_graph, adata_sub)
    adata_graph.uns["brick_embedding"] = {
        "method": "umap",
        "embedding_key": "X_pca",
        "distance_metric": distance_metric,
        "node_count": int(nxg.number_of_nodes()),
        "edge_count": int(nxg.number_of_edges()),
        "cell_neighbor": bool(cell_neighbor),
    }
    return adata_graph


def GRACE_graph(
    adata_sub_path,
    query_df_path,
    *,
    cell_neighbor=False,
    distance_metric="cosine",
    hidden_dim=32,
    num_layers=2,
    learning_rate=0.0001,
    epochs=300,
    edge_drop_rate=0.3,
    feature_mask_rate=0.3,
    temperature=0.2,
    feature_mode="projected_identity",
    feature_dim=64,
    identity_max_nodes=4096,
    max_nodes=5000,
    device="auto",
    seed=20241204,
    verbose=True,
):
    """Build an integrated graph and learn a GRACE contrastive embedding."""
    from grace import train_grace

    adata_sub, nxg = _prepare_integrated_graph(
        adata_sub_path,
        query_df_path,
        cell_neighbor=cell_neighbor,
    )
    result = train_grace(
        nxg,
        hidden_dim=hidden_dim,
        num_layers=num_layers,
        learning_rate=learning_rate,
        epochs=epochs,
        edge_drop_rate=edge_drop_rate,
        feature_mask_rate=feature_mask_rate,
        temperature=temperature,
        feature_mode=feature_mode,
        feature_dim=feature_dim,
        identity_max_nodes=identity_max_nodes,
        max_nodes=max_nodes,
        device=device,
        seed=seed,
        verbose=verbose,
    )

    node_names, obs = _graph_obs(nxg)
    adata_graph = sc.AnnData(X=result.embedding.copy(), obs=obs)
    adata_graph.obsm["X_grace"] = result.embedding
    adjacency = sparse.csr_matrix(nx.adjacency_matrix(nxg, nodelist=node_names))
    adata_graph.obsp["integrated_adjacency"] = adjacency

    if adata_graph.n_obs < 3:
        raise ValueError("GRACE UMAP requires an integrated graph with at least 3 nodes.")
    neighbor_count = min(15, adata_graph.n_obs - 1)
    sc.pp.neighbors(
        adata_graph,
        n_neighbors=neighbor_count,
        use_rep="X_grace",
        random_state=seed,
    )
    sc.tl.umap(adata_graph, random_state=seed)
    _add_kg_omics_distance(adata_graph, "X_grace", metric=distance_metric)
    _copy_omics_obs(adata_graph, adata_sub)

    grace_metadata = dict(result.metadata)
    grace_metadata["losses"] = np.asarray(result.losses, dtype=np.float32)
    grace_metadata["distance_metric"] = distance_metric
    grace_metadata["cell_neighbor"] = bool(cell_neighbor)
    adata_graph.uns["grace"] = grace_metadata
    adata_graph.uns["brick_embedding"] = {
        "method": "grace",
        "embedding_key": "X_grace",
        "distance_metric": distance_metric,
        "node_count": int(nxg.number_of_nodes()),
        "edge_count": int(nxg.number_of_edges()),
        "cell_neighbor": bool(cell_neighbor),
        "seed": int(seed),
    }
    return adata_graph


def embed_graph(adata_path, query_path, method="umap", **kwargs):
    """Dispatch to the requested integrated graph embedding method."""
    if method == "umap":
        allowed = {"cell_neighbor", "distance_metric"}
        return UMAP_graph(
            adata_path,
            query_path,
            **{key: value for key, value in kwargs.items() if key in allowed},
        )
    if method == "grace":
        return GRACE_graph(adata_path, query_path, **kwargs)
    raise ValueError("method must be 'umap' or 'grace'.")

def _cli_main():
    """CLI entry point for brick emb command."""
    parser = argparse.ArgumentParser(
        description=(
            "brick emb - Build an integrated omics/KG graph and embed it with "
            "the legacy PCA/UMAP path or GRACE graph contrastive learning"
        ),
        usage=(
            "brick emb -a <adata.h5ad> -i <query.csv/rank.csv> "
            "[-m umap|grace] -o <adata_graph.h5ad>"
        ),
    )

    parser.add_argument(
        "-a",
        "--adata",
        required=True,
        help="Input AnnData file (.h5ad)",
    )
    parser.add_argument(
        "-i",
        "--input",
        required=True,
        help="Input CSV file from brick qr or brick rk (query.csv or rank.csv)",
    )
    parser.add_argument(
        "-o",
        "--output",
        required=True,
        help="Output integrated AnnData file",
    )
    parser.add_argument(
        "-m",
        "--method",
        choices=("umap", "grace"),
        default="umap",
        help="Embedding method (default: umap; use grace for graph contrastive learning)",
    )
    parser.add_argument(
        "--cell-neighbor",
        action="store_true",
        help="Include adata.obsp['connectivities'] cell-cell edges when available",
    )
    parser.add_argument(
        "--distance-metric",
        choices=("euclidean", "cosine"),
        default=None,
        help="KG-to-omics distance (default: euclidean for umap, cosine for grace)",
    )
    grace = parser.add_argument_group("GRACE options")
    grace.add_argument("--grace-epochs", type=int, default=300)
    grace.add_argument("--grace-hidden-dim", type=int, default=32)
    grace.add_argument("--grace-layers", type=int, default=2)
    grace.add_argument("--grace-learning-rate", type=float, default=0.0001)
    grace.add_argument("--grace-edge-drop", type=float, default=0.3)
    grace.add_argument("--grace-feature-mask", type=float, default=0.3)
    grace.add_argument("--grace-temperature", type=float, default=0.2)
    grace.add_argument(
        "--grace-feature-mode",
        choices=("projected_identity", "identity"),
        default="projected_identity",
        help="Scalable projected identity (default) or upstream dense one-hot identity",
    )
    grace.add_argument("--grace-feature-dim", type=int, default=64)
    grace.add_argument("--grace-identity-max-nodes", type=int, default=4096)
    grace.add_argument(
        "--grace-max-nodes",
        type=int,
        default=5000,
        help="Safety cap for the all-node contrastive objective; 0 disables the cap",
    )
    grace.add_argument(
        "--grace-device",
        choices=("auto", "cpu", "cuda", "mps"),
        default="auto",
    )
    grace.add_argument("--seed", type=int, default=20241204)
    grace.add_argument("--quiet", action="store_true", help="Hide GRACE epoch progress")

    args = parser.parse_args()

    try:
        print(f"Loading AnnData: {args.adata}")
        print(f"Loading query CSV: {args.input}")
        distance_metric = args.distance_metric or (
            "cosine" if args.method == "grace" else "euclidean"
        )
        print(f"Embedding method: {args.method}")
        adata_graph = embed_graph(
            args.adata,
            args.input,
            method=args.method,
            cell_neighbor=args.cell_neighbor,
            distance_metric=distance_metric,
            hidden_dim=args.grace_hidden_dim,
            num_layers=args.grace_layers,
            learning_rate=args.grace_learning_rate,
            epochs=args.grace_epochs,
            edge_drop_rate=args.grace_edge_drop,
            feature_mask_rate=args.grace_feature_mask,
            temperature=args.grace_temperature,
            feature_mode=args.grace_feature_mode,
            feature_dim=args.grace_feature_dim,
            identity_max_nodes=args.grace_identity_max_nodes,
            max_nodes=args.grace_max_nodes,
            device=args.grace_device,
            seed=args.seed,
            verbose=not args.quiet,
        )

        adata_graph.write(args.output)
        print(f"Saved graph AnnData to {args.output}")

    except FileNotFoundError as e:
        print(f"Error: File not found - {e}", file=sys.stderr)
        sys.exit(1)
    except ValueError as e:
        print(f"Error: {e}", file=sys.stderr)
        sys.exit(1)
    except Exception as e:
        print(f"Error: {e}", file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    _cli_main()
