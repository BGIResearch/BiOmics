import math

import numpy as np
from pyvis.network import Network


def _clean_pyvis_scalar(val):
    """Coerce numpy/pandas scalar values to JSON-safe Python primitives, or None to drop."""
    if val is None:
        return None
    if isinstance(val, (bool, np.bool_)):
        return bool(val)
    if isinstance(val, (int, np.integer)):
        return int(val)
    if isinstance(val, (float, np.floating)):
        fval = float(val)
        return None if (math.isnan(fval) or math.isinf(fval)) else fval
    if isinstance(val, (list, tuple, set)):
        return str(list(val))
    if isinstance(val, str):
        text = val.strip()
        if text.casefold() in {"", "nan", "none", "null"}:
            return None
        return text
    return str(val)


def _is_negative_or_dashed_edge(edata):
    style = str(edata.get("style", "") or "").strip().lower()
    if style in ("dashed", "--", "dotted", ":"):
        return True
    for bkey in ("dashes", "conflict"):
        bval = edata.get(bkey)
        if isinstance(bval, (bool, np.bool_)) and bool(bval):
            return True
        if isinstance(bval, str) and bval.strip().lower() in ("true", "1", "yes"):
            return True
    for pkey in ("polarity", "evidence_polarity", "evidence.polarity"):
        if str(edata.get(pkey, "") or "").strip().lower() == "negative":
            return True
    return False


def _build_edge_tooltip(edata, is_negative=False):
    parts = []
    if is_negative:
        parts.append("Conflict / Negative Evidence")
    for key in ("inferred_relation", "relation", "info_source", "condition", "evidence_pub_year", "evidence_url"):
        val = _clean_pyvis_scalar(edata.get(key))
        if val is not None and str(val).casefold() != "undef":
            text = str(val)
            if key == "condition" and len(text) > 120:
                text = text[:117] + "..."
            parts.append(text)
    return " | ".join(parts) if parts else ("Conflict / Negative Evidence" if is_negative else None)


def interact_visualize_network(nxg, node_label = 'name',
                               width = 500, height = 500, notebook=True, directed=True, save='nx.html'):
    """
    Visualizes a given NetworkX graph as an interactive network diagram.

    Args:
        nxg (networkx.Graph): The NetworkX graph object to be visualized.
        width (int, optional): The width of the visualization interface in pixels. Defaults to 500.
        height (int, optional): The height of the visualization interface in pixels. Defaults to 500.
        notebook (bool, optional): Whether to display the visualization in a Jupyter Notebook environment. Defaults to True.
        directed (bool, optional): Whether the graph is directed. Defaults to True.
        save (str, optional): The filename to save the visualization output. Defaults to 'nx.html'.

    Returns:
        object: The generated visualization object.
    """
    plot_graph = nxg.copy()

    for n in list(plot_graph.nodes()):
        ndata = plot_graph.nodes[n]
        for k in list(ndata.keys()):
            cleaned = _clean_pyvis_scalar(ndata[k])
            if cleaned is None:
                del ndata[k]
            else:
                ndata[k] = cleaned
        resolved = None
        for cand_key in (node_label, "label", "name"):
            cand_val = _clean_pyvis_scalar(ndata.get(cand_key))
            if cand_val is not None:
                resolved = str(cand_val)
                break
        ndata["label"] = resolved if resolved is not None else str(n)

    if plot_graph.is_multigraph():
        edge_iter = list(plot_graph.edges(keys=True, data=True))
    else:
        edge_iter = [(u, v, None, d) for u, v, d in plot_graph.edges(data=True)]

    for _u, _v, _k, edata in edge_iter:
        for ek in list(edata.keys()):
            cleaned = _clean_pyvis_scalar(edata[ek])
            if cleaned is None:
                del edata[ek]
            else:
                edata[ek] = cleaned

        if _is_negative_or_dashed_edge(edata):
            edata["color"] = "red"
            edata["dashes"] = True
            edata["style"] = "dashed"
            if not _clean_pyvis_scalar(edata.get("title")):
                tooltip = _build_edge_tooltip(edata, is_negative=True)
                if tooltip:
                    edata["title"] = tooltip
        else:
            if "dashes" in edata:
                dval = edata["dashes"]
                if isinstance(dval, str) and dval.strip().lower() in ("false", "0", "no"):
                    edata["dashes"] = False
            if not _clean_pyvis_scalar(edata.get("title")):
                tooltip = _build_edge_tooltip(edata, is_negative=False)
                if tooltip:
                    edata["title"] = tooltip

    nt = Network(f'{height}px', f'{width}px', notebook=notebook, directed=directed)
    nt.from_nx(plot_graph)
    if notebook:
        nt.show(save)
    else:
        nt.write_html(save)
    return nt
