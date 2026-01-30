#!/usr/bin/env python3
"""
Export gene co-citation network to DOT format.

Usage:
    python 5_export_dot.py <network_data.json>
"""
import sys
import json
from pathlib import Path
from utils import GENE_PUBMED_DB, get_db_connection, get_gene_symbol


def load_network_data(json_path: Path) -> dict:
    """Load network data from JSON file"""
    with open(json_path, 'r') as f:
        return json.load(f)


def get_color_from_gradient(value: float, min_val: float, max_val: float,
                            gradient_colors: list) -> str:
    """
    Get color from a gradient based on value position between min and max.
    gradient_colors should be a list of RGB tuples.
    """
    if max_val == min_val:
        return gradient_colors[0]

    # Normalize value to 0-1 range
    normalized = (value - min_val) / (max_val - min_val)

    # Find which segment of the gradient we're in
    num_colors = len(gradient_colors)
    segment_size = 1.0 / (num_colors - 1)
    segment_idx = min(int(normalized / segment_size), num_colors - 2)

    # Get the two colors to interpolate between
    color1 = gradient_colors[segment_idx]
    color2 = gradient_colors[segment_idx + 1]

    # Calculate position within segment (0-1)
    segment_pos = (normalized - segment_idx * segment_size) / segment_size

    # Interpolate RGB values
    r = int(color1[0] + (color2[0] - color1[0]) * segment_pos)
    g = int(color1[1] + (color2[1] - color1[1]) * segment_pos)
    b = int(color1[2] + (color2[2] - color1[2]) * segment_pos)

    return f"#{r:02x}{g:02x}{b:02x}"


def export_to_dot(network_data: dict, output_path: Path):
    """Export network to DOT format with color gradients"""
    metadata = network_data['metadata']
    nodes = network_data.get('nodes', [])
    edges = network_data['edges']

    # Handle old format (genes) or new format (nodes)
    if not nodes and 'genes' in network_data:
        # Convert old format to new
        conn = get_db_connection(GENE_PUBMED_DB)
        nodes = []
        for gene_id, pmids in network_data['genes'].items():
            symbol = get_gene_symbol(conn, int(gene_id))
            nodes.append({
                'gene_id': int(gene_id),
                'symbol': symbol,
                'total_count': len(pmids)
            })
        conn.close()

    # Calculate ranges for color scaling
    if nodes:
        max_papers = max(node['total_count'] for node in nodes)
        min_papers = min(node['total_count'] for node in nodes)

    # Edge weight range
    if edges:
        edge_weights = [e['weight'] for e in edges]
        max_edge_weight = max(edge_weights)
        min_edge_weight = min(edge_weights)

    # Define color gradients (5 steps)
    # Node gradient: light blue to dark blue
    node_gradient = [
        (173, 216, 230),  # lightblue
        (135, 206, 250),  # lightskyblue
        (100, 149, 237),  # cornflowerblue
        (65, 105, 225),   # royalblue
        (0, 0, 139)       # darkblue
    ]

    # Edge gradient: light gray to black
    edge_gradient = [
        (211, 211, 211),  # lightgray
        (169, 169, 169),  # darkgray
        (128, 128, 128),  # gray
        (64, 64, 64),     # dark gray
        (0, 0, 0)         # black
    ]

    # Write DOT file
    with open(output_path, 'w') as f:
        # Header
        f.write("graph gene_network {\n")

        # Determine network type (MeSH-based or gene-based)
        if "mesh_term" in metadata:
            network_title = f'{metadata["mesh_term"]} Gene Co-citation Network'
        elif "starting_gene" in metadata:
            network_title = f'{metadata["starting_gene"]} Gene Interaction Network'
        else:
            network_title = "Gene Co-citation Network"

        f.write(f'  label="{network_title}\\n')
        f.write(f'{metadata["year_start"]}-{metadata["year_end"]} ({metadata["organism_mode"]})";\n')
        f.write('  labelloc="t";\n')
        f.write('  fontsize=20;\n')
        f.write('  overlap=false;\n')
        f.write('  splines=true;\n')
        f.write('  node [shape=circle, style=filled];\n\n')

        # Nodes - color based on number of papers
        f.write("  // Genes (color intensity reflects total papers)\n")
        for node in nodes:
            gene_id = node['gene_id']
            symbol = node['symbol']
            paper_count = node['total_count']
            gene_file = f"gene_{gene_id}.html"

            # Get color based on paper count
            node_color = get_color_from_gradient(
                paper_count, min_papers, max_papers, node_gradient
            )

            f.write(f'  gene_{gene_id} [label="{symbol}\\n({paper_count})", ')
            f.write(f'fillcolor="{node_color}", ')
            f.write(f'fontcolor="white", ')  # White text for better contrast on dark blue
            f.write(f'URL="{gene_file}", ')
            f.write(f'tooltip="{symbol}: {paper_count} papers"];\n')

        # Edges - color based on shared papers
        f.write("\n  // Co-citations (color intensity reflects shared papers)\n")
        for edge in edges:
            gene1 = edge['gene1']
            gene2 = edge['gene2']
            weight = edge['weight']
            edge_file = f"edge_{gene1}_{gene2}.html"

            # Get color based on edge weight
            edge_color = get_color_from_gradient(
                weight, min_edge_weight, max_edge_weight, edge_gradient
            )

            f.write(f'  gene_{gene1} -- gene_{gene2} [label="{weight}", ')
            f.write(f'color="{edge_color}", ')
            f.write(f'URL="{edge_file}", ')
            f.write(f'tooltip="{weight} shared papers", ')
            f.write(f'penwidth=2];\n')

        f.write("}\n")

    print(f"DOT file created: {output_path}")
    print(f"  Node colors: light blue (min: {min_papers}) → dark blue (max: {max_papers})")
    if edges:
        print(f"  Edge colors: light gray (min: {min_edge_weight}) → black (max: {max_edge_weight})")


def main():
    if len(sys.argv) != 2:
        print("Usage: python 5_export_dot.py <network_data.json>")
        sys.exit(1)

    json_path = Path(sys.argv[1])
    if not json_path.exists():
        print(f"Error: File not found: {json_path}")
        sys.exit(1)

    # Load network data
    network_data = load_network_data(json_path)

    # Output DOT file
    output_path = json_path.parent / "network.dot"
    export_to_dot(network_data, output_path)


if __name__ == "__main__":
    main()
