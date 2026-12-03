from collections import Counter, defaultdict
import os

import networkx as nx
import numpy as np
import matplotlib
import matplotlib.pyplot as plt
from matplotlib.patches import RegularPolygon, Ellipse
from matplotlib.lines import Line2D
from matplotlib.patches import FancyArrowPatch

# Use a non-interactive backend to support environments without a GUI
matplotlib.use('Agg')


def _is_arrow_enabled(edge_data, edge_arrow_key='arrows'):
    """Return True if an edge carries a directed/verified arrow indicator."""
    if not edge_data:
        return False
    val = edge_data.get(edge_arrow_key, edge_data.get('arrows', 'none'))
    if isinstance(val, (bool, np.bool_)):
        return bool(val)
    return str(val).strip().lower() in ('to', 'true', '1', 'yes')


def _is_negative_or_dashed(edge_data):
    """Return True for negative-polarity, conflict, or dashed edges."""
    if not edge_data:
        return False
    style = str(edge_data.get('style', '') or '').strip().lower()
    if style in ('dashed', '--', 'dotted', ':'):
        return True
    for bkey in ('dashes', 'conflict'):
        bval = edge_data.get(bkey)
        if isinstance(bval, (bool, np.bool_)) and bool(bval):
            return True
        if isinstance(bval, str) and bval.strip().lower() in ('true', '1', 'yes'):
            return True
    for pkey in ('polarity', 'evidence_polarity', 'evidence.polarity'):
        if str(edge_data.get(pkey, '') or '').strip().lower() == 'negative':
            return True
    return False


def _resolve_edge_style_and_color(edge_data, edge_color_key, default_edge_color):
    """Resolve (color, linestyle, is_negative_or_dashed) for one edge."""
    is_neg_dashed = _is_negative_or_dashed(edge_data)
    raw_style = str(edge_data.get('style', '') or '').strip().lower()
    if is_neg_dashed:
        estyle = 'dashed'
    elif raw_style in ('solid', 'dashed', 'dotted', 'dashdot', '-', '--', ':', '-.'):
        estyle = raw_style
    else:
        estyle = 'solid'

    raw_color = edge_data.get(edge_color_key)
    if raw_color is None or (isinstance(raw_color, float) and np.isnan(raw_color)) or not str(raw_color).strip():
        ecolor = 'red' if is_neg_dashed else default_edge_color
    else:
        ecolor = str(raw_color).strip()
    return ecolor, estyle, is_neg_dashed


def _safe_float(val, default=1.0):
    try:
        if val is None or isinstance(val, (bool, np.bool_)):
            return float(default)
        fval = float(val)
        return float(default) if not np.isfinite(fval) else fval
    except (TypeError, ValueError):
        return float(default)


def _sanitize_numeric_weights(graph):
    """Return a shallow graph copy with numeric float edge weights for layout/MST."""
    copy_graph = graph.copy()
    if isinstance(copy_graph, (nx.MultiGraph, nx.MultiDiGraph)):
        for _u, _v, _k, data in copy_graph.edges(keys=True, data=True):
            if "weight" in data:
                data["weight"] = _safe_float(data["weight"], 1.0)
    else:
        for _u, _v, data in copy_graph.edges(data=True):
            if "weight" in data:
                data["weight"] = _safe_float(data["weight"], 1.0)
    return copy_graph

def compute_node_levels(G, root):
    """
    Compute the depth level of each node in a directed graph starting from a given root.

    This function performs a breadth-first traversal of the graph, assigning a depth 
    level to each node based on its distance from the root node.

    Args:
        G (networkx.DiGraph): The directed graph in which node levels are computed.
        root (hashable): The root node from which the levels are determined.

    Returns:
        dict: A dictionary mapping each node to its depth level, where the root 
              has a level of 0, and deeper nodes have increasing level values.
    """
    if root is None or root not in G:
        return {n: 0 for n in G.nodes()}
    levels = {}
    queue = [(root, 0)]

    while queue:
        node, level = queue.pop(0)
        if node in levels:
            continue
        levels[node] = level
        neighbors = G.successors(node) if G.is_directed() else G.neighbors(node)
        for child in neighbors:
            if child not in levels:
                queue.append((child, level + 1))

    for node in G.nodes():
        if node not in levels:
            levels[node] = 0

    return levels

def _auto_change_line(s, max_length=16):
    """
    Automatically inserts line breaks in a string if its length exceeds a specified limit.

    This function splits the input string by spaces and joins the words with newline characters
    if the total length of the string exceeds `max_length`. Otherwise, it returns the original string.

    Args:
        s (str): The input string to process.
        max_length (int, optional): The maximum allowed length before inserting line breaks. Defaults to 16.

    Returns:
        str: The processed string with line breaks if necessary.
    """
    if len(s) > max_length:
        words = s.split(' ')
        lines = []
        current_line = words[0]
        for word in words[1:]:
            if len(current_line) + 1 + len(word) <= max_length:
                current_line += ' ' + word
            else:
                lines.append(current_line)
                current_line = word
        lines.append(current_line)
        return '\n'.join(lines)
    else:
        return s

def bezier_curve(p0, p1, p2, p3, num_points=100):
    """
    Generate points along a cubic Bezier curve.

    Args:
        p0: Start point.
        p1: First control point.
        p2: Second control point.
        p3: End point.
        num_points: Number of points to generate along the curve.
    """
    t = np.linspace(0, 1, num_points)
    curve = (1-t)**3 * p0[:, None] + 3*(1-t)**2*t * p1[:, None] + 3*(1-t)*t**2 * p2[:, None] + t**3 * p3[:, None]
    return curve.T 

def compute_node_positions(G, root):
    """Compute a position for every node so nodes at the same level share one horizontal line."""
    if G.number_of_nodes() == 0:
        return {}, {}
    levels = compute_node_levels(G, root)
    max_level = max(levels.values()) if levels else 0
    
    level_counts = {}
    for node, level in levels.items():
        if level not in level_counts:
            level_counts[level] = 0
        level_counts[level] += 1

    node_positions = {}
    for level in range(max_level + 1):
        nodes_in_level = [node for node, lvl in levels.items() if lvl == level]
        num_nodes = len(nodes_in_level)
        x_positions = np.linspace(0, num_nodes, num_nodes, endpoint=False) 
        x_positions -= np.mean(x_positions)  
        for i, node in enumerate(nodes_in_level):
            node_positions[node] = (x_positions[i], -level) 

    return node_positions, levels

def draw_tree(ax, node_positions, node_levels, final_G, node_colors, node_shapes, node_sizes, default_node_color, edge_colors, node_scale_factor, edge_styles=None):
    # Tree layout uses large coordinate ranges; boost node size so shapes remain visible
    tree_scale = 4.0
    for node_name, (x, y) in node_positions.items():
        if final_G.is_directed():
            num_children = sum(1 for _ in final_G.successors(node_name))
        else:
            num_children = sum(1 for _ in final_G.neighbors(node_name))
        text_y = y + 0.5 if num_children >= 3 else y - 0.35

        color = node_colors.get(node_name, default_node_color)
        shape = node_shapes.get(node_name, 'circle')
        size = _safe_float(node_sizes.get(node_name, 10), 10.0) / node_scale_factor * tree_scale

        if shape == 'circle':
            plt.scatter(x, y, s=200, color=color, zorder=2)
        elif shape == 'hexagon':
            hexagon = RegularPolygon((x, y), numVertices=6, radius=size, color=color, zorder=2)
            ax.add_patch(hexagon)
        elif shape == 'ellipse':
            ellipse = Ellipse((x, y), width=size * 1.5, height=size, color=color, zorder=2)
            ax.add_patch(ellipse)
        else:
            plt.scatter(x, y, s=200, color=color, zorder=2)

        plt.text(x, text_y, _auto_change_line(str(node_name)), fontsize=9, ha='center', va='top', zorder=4)

    if isinstance(final_G, (nx.MultiGraph, nx.MultiDiGraph)):
        tree_edges = [(u, v, d) for u, v, _k, d in final_G.edges(keys=True, data=True)]
    else:
        tree_edges = [(u, v, d) for u, v, d in final_G.edges(data=True)]

    pair_counts = Counter(tuple(sorted((str(u), str(v)))) for u, v, _d in tree_edges)
    pair_seen = defaultdict(int)

    for i, (parent, child, edata) in enumerate(tree_edges):
        if parent in node_positions and child in node_positions:
            p0 = np.array(node_positions[parent], dtype=float)
            p3 = np.array(node_positions[child], dtype=float)

            is_verified = _is_arrow_enabled(edata)
            ecolor, estyle_default, _ = _resolve_edge_style_and_color(edata, 'color', 'black')
            edge_color = edge_colors[i] if i < len(edge_colors) else ecolor
            edge_style = edge_styles[i] if (edge_styles is not None and i < len(edge_styles)) else estyle_default

            pair = tuple(sorted((str(parent), str(child))))
            total = pair_counts[pair]
            k_idx = pair_seen[pair]
            pair_seen[pair] += 1

            if node_levels.get(parent, 0) == node_levels.get(child, 0):
                mid_x = (p0[0] + p3[0]) / 2
                mid_y = p0[1] + (0.5 + 0.15 * k_idx) * tree_scale
                p1 = np.array([mid_x, mid_y])
                p2 = np.array([mid_x, mid_y])

                curve = bezier_curve(p0, p1, p2, p3)
                plt.plot(curve[:, 0], curve[:, 1], color=edge_color, linewidth=2, linestyle=edge_style)

                if is_verified:
                    arrow = FancyArrowPatch(
                        (curve[-2, 0], curve[-2, 1]),
                        (curve[-1, 0], curve[-1, 1]),
                        arrowstyle='-|>', mutation_scale=20, color=edge_color, linestyle=edge_style, zorder=3
                    )
                    ax.add_patch(arrow)
            else:
                conn_style = "arc3,rad=0.0"
                if total > 1 and parent != child:
                    rad = 0.15 * ((k_idx // 2) + 1) * (1 if k_idx % 2 == 0 else -1)
                    conn_style = f"arc3,rad={rad}"
                if is_verified:
                    arrowstyle = '-|>' if edge_style == 'dashed' else 'wedge'
                    mut_scale = 12 if edge_style == 'dashed' else 8
                    arrow = FancyArrowPatch(
                        p0, p3,
                        arrowstyle=arrowstyle,
                        mutation_scale=mut_scale,
                        color=edge_color,
                        linestyle=edge_style,
                        connectionstyle=conn_style,
                        zorder=3,
                    )
                    ax.add_patch(arrow)
                elif total > 1 and parent != child:
                    arrow = FancyArrowPatch(
                        p0, p3,
                        arrowstyle='-',
                        linewidth=2,
                        color=edge_color,
                        linestyle=edge_style,
                        connectionstyle=conn_style,
                        zorder=3,
                    )
                    ax.add_patch(arrow)
                else:
                    plt.plot([p0[0], p3[0]], [p0[1], p3[1]], color=edge_color, linewidth=2, linestyle=edge_style)

    # Preserve equal aspect so hexagons/circles are not stretched
    ax.set_aspect('equal', adjustable='datalim')
    plt.axis("off")

def create_label(nxg, pos, default_node_color, node_shape, default_edge_color):
    node_legend_items = []
    drawn_nodes = set(pos.keys())
    for n in nxg.nodes:
        if n not in drawn_nodes:
            continue

        color = nxg.nodes[n].get('color', default_node_color)
        label = nxg.nodes[n].get('label', n)
        shape = nxg.nodes[n].get(node_shape, 'o') 
        
        marker = 'h' if shape == 'hexagon' else 'o'
        
        node_legend_items.append(
            plt.plot([], [], color=color, marker=marker, markersize=10, linestyle='None', label=label)[0]
        )
    edge_legend_items = []
    edge_styles = {}

    if isinstance(nxg, (nx.MultiGraph, nx.MultiDiGraph)):
        edge_iter = (nxg[u][v][k] for u, v, k in nxg.edges(keys=True))
    else:
        edge_iter = (nxg[u][v] for u, v in nxg.edges)

    for edge_data in edge_iter:
        ecolor, estyle, is_neg_dashed = _resolve_edge_style_and_color(edge_data, 'color', default_edge_color)
        edge_arrows = 'to' if _is_arrow_enabled(edge_data) else 'none'
        key = (ecolor, edge_arrows, estyle)
        if key not in edge_styles:
            if estyle == 'dashed' or is_neg_dashed:
                edge_styles[key] = "Conflict / Negative Evidence"
            else:
                edge_styles[key] = f"{'Verified' if edge_arrows == 'to' else 'Unverified'} Edge"

    for (color, _arrows, line_style), label in edge_styles.items():
        edge_item = Line2D(
            [0], [1],
            color=color,
            lw=2,
            linestyle=line_style,
            label=label
        )
        edge_legend_items.append(edge_item)

    if node_legend_items or edge_legend_items:
        plt.legend(
            handles=node_legend_items + edge_legend_items,
            loc='center left', bbox_to_anchor=(1, 0.5),
            title="Node and Edge Legend"
        )

def static_visualize_network(nxg=None, figsize=(14, 10), layout='spring', node_color='color', node_size='size', node_shape='shape',
    edge_color='color', edge_width='weight', edge_arrow='arrows', label=True, save_path=None, node_scale_factor=300,
    edge_scale_factor=5, default_node_color='gray', default_edge_color='black', frameon = True, **kwargs):

    if nxg is None:
        raise ValueError("No graph provided to visualize.")
    
    node_sizes = {
        n: _safe_float(nxg.nodes[n].get(node_size, 10), 10.0) * 20
        if nxg.nodes[n].get(node_shape, 'circle') == 'circle'
        else _safe_float(nxg.nodes[n].get(node_size, 10), 10.0)
        for n in nxg.nodes
    }
    node_shapes = {n: nxg.nodes[n].get(node_shape, 'circle') for n in nxg.nodes}
    node_colors = {n: nxg.nodes[n].get(node_color, default_node_color) for n in nxg.nodes}

    if isinstance(nxg, (nx.MultiGraph, nx.MultiDiGraph)):
        edge_list = list(nxg.edges(keys=True))
        edge_datas = [nxg[u][v][k] for u, v, k in edge_list]
    else:
        edge_list = list(nxg.edges)
        edge_datas = [nxg.edges[e] for e in edge_list]

    edge_colors = []
    edge_styles = []
    edge_widths = []
    edge_arrows = []
    for edata in edge_datas:
        ecolor, estyle, _ = _resolve_edge_style_and_color(edata, edge_color, default_edge_color)
        edge_colors.append(ecolor)
        edge_styles.append(estyle)
        edge_widths.append(_safe_float(edata.get(edge_width, 1.0), 1.0) / edge_scale_factor)
        edge_arrows.append(_is_arrow_enabled(edata, edge_arrow))

    if layout == 'spring':
        pos = nx.spring_layout(_sanitize_numeric_weights(nxg))
    elif layout == 'circular':
        pos = nx.circular_layout(nxg)
    elif layout == 'kamada_kawai':
        pos = nx.kamada_kawai_layout(_sanitize_numeric_weights(nxg))
    elif layout == 'shell':
        pos = nx.shell_layout(nxg)
    elif layout == 'spectral':
        pos = nx.spectral_layout(nxg)
    elif layout == 'tree':
        try:
            root = kwargs.get('root')
            if root is None:
                if nxg.is_directed():
                    roots = [n for n, d in nxg.in_degree() if d == 0]
                    if not roots:
                        raise ValueError("No root node (in_degree == 0) found in directed graph")
                    root = roots[0]
                else:
                    if nxg.number_of_nodes() == 0:
                        root = None
                    else:
                        raise ValueError("Undirected graph requires spanning tree conversion")
            elif root not in nxg:
                raise ValueError(f"Root node not found in graph: {root}")
            pos, node_levels = compute_node_positions(nxg, root=root)
        except ValueError as e:
            print(f"Error: {e}. Attempting to convert the graph to a tree.")
            if nxg.is_directed():
                root = kwargs.get('root')
                if root not in nxg:
                    root = next((n for n, d in nxg.in_degree() if d == 0), next(iter(nxg.nodes()), None))
                tree = nx.bfs_tree(nxg, source=root) if root is not None else nxg
            else:
                root = kwargs.get('root')
                if root not in nxg:
                    root = next(iter(nxg.nodes()), None)
                tree = nx.minimum_spanning_tree(_sanitize_numeric_weights(nxg))
            pos, node_levels = compute_node_positions(tree, root=root)

    plt.figure(figsize=figsize)
    ax = plt.gca()
    
    if layout != 'tree':
        for n, (x, y) in pos.items():
            shape = node_shapes[n]
            color = node_colors[n]
            size = node_sizes[n] / node_scale_factor

            if color == default_node_color:
                ax.text(
                    x, y, str(n),
                    fontsize=8,
                    ha='center',
                    va='center',
                    zorder=3,
                    bbox=dict(facecolor='white', edgecolor='none', alpha=0.6)
                )
            
            if shape == 'circle':
                plt.scatter(x, y, s=node_sizes[n], c=color, zorder=2, edgecolor='k')
            elif shape == 'hexagon':
                hexagon = RegularPolygon((x, y), numVertices=6, radius=size, color=color, zorder=2)
                ax.add_patch(hexagon)
            elif shape == 'ellipse':
                ellipse = Ellipse((x, y), width=size * 1.5, height=size, color=color, zorder=2)
                ax.add_patch(ellipse)
            else:
                plt.scatter(x, y, s=size, c=color, zorder=2, edgecolor='k')

        pair_counts = Counter(tuple(sorted((str(e[0]), str(e[1])))) for e in edge_list)
        pair_seen = defaultdict(int)

        for i, edge in enumerate(edge_list):
            u, v = edge[0], edge[1]
            pair = tuple(sorted((str(u), str(v))))
            total = pair_counts[pair]
            k_idx = pair_seen[pair]
            pair_seen[pair] += 1

            conn_style = "arc3,rad=0.0"
            if total > 1 and u != v:
                rad = 0.15 * ((k_idx // 2) + 1) * (1 if k_idx % 2 == 0 else -1)
                conn_style = f"arc3,rad={rad}"

            draw_kwargs = {
                "edgelist": [edge],
                "edge_color": edge_colors[i],
                "width": edge_widths[i],
                "style": edge_styles[i],
            }
            if edge_arrows[i]:
                draw_kwargs.update(
                    {
                        "arrows": True,
                        "arrowstyle": "-|>",
                        "arrowsize": 10,
                        "connectionstyle": conn_style,
                    }
                )
            elif nxg.is_directed() or (total > 1 and u != v):
                draw_kwargs.update(
                    {
                        "arrows": True,
                        "arrowstyle": "-",
                        "connectionstyle": conn_style,
                    }
                )
            else:
                draw_kwargs["arrows"] = False

            nx.draw_networkx_edges(nxg, pos, **draw_kwargs)
    else:
        draw_tree(
            ax,
            pos,
            node_levels,
            nxg,
            node_colors,
            node_shapes,
            node_sizes,
            default_node_color,
            edge_colors,
            node_scale_factor,
            edge_styles=edge_styles,
        )
    
    if label:
        create_label(nxg, pos, default_node_color, node_shape, default_edge_color)
    
    if not frameon:
        ax.set_axis_off()

    plt.tight_layout()

    if save_path is not None:
        fmt = os.path.splitext(save_path)[-1].lstrip(".").lower() or "png"
        plt.savefig(save_path, format=fmt)
        print(f"Graph saved to {save_path}")

    plt.close()
