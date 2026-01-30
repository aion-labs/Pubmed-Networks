#!/usr/bin/env python3
"""
Export multi-entity co-citation network to DOT format for visualization with Graphviz.

Supports genes, cells, and drugs with color-coded nodes and weighted edges.
Includes filtering options to create focused visualizations.

Usage:
    python 7_export_dot.py <network_data.json> [options]

Examples:
    # Export full network
    python 7_export_dot.py /results/Psoriasis_all_years_multi_entity/network_data.json

    # Filter nodes with at least 10 papers and edges with 5+ shared papers
    python 7_export_dot.py network_data.json --min-papers 10 --min-edge-weight 5

    # Show only genes with relevance >= 5%
    python 7_export_dot.py network_data.json --entity-types gene --min-relevance 0.05

    # Show top 10 genes, top 5 cells, and top 10 drugs by relevance
    python 7_export_dot.py network_data.json --top-genes 10 --top-cells 5 --top-drugs 10

    # Then visualize with Graphviz:
    dot -Tpng network.dot -o network.png
    dot -Tsvg network.dot -o network.svg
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
                'total_count': len(pmids),
                'entity_type': 'gene'
            })
        conn.close()

    # Ensure entity_type and paper_count fields exist
    for node in nodes:
        if 'entity_type' not in node:
            node['entity_type'] = 'gene'
        if 'total_count' not in node and 'paper_count' in node:
            node['total_count'] = node['paper_count']

    # Calculate ranges for color scaling (per entity type)
    entity_types = set(node.get('entity_type', 'gene') for node in nodes)

    ranges_by_type = {}
    for entity_type in entity_types:
        type_nodes = [n for n in nodes if n.get('entity_type') == entity_type]
        if type_nodes:
            ranges_by_type[entity_type] = {
                'max': max(n['total_count'] for n in type_nodes),
                'min': min(n['total_count'] for n in type_nodes)
            }

    # Edge weight range
    if edges:
        edge_weights = [e['weight'] for e in edges]
        max_edge_weight = max(edge_weights)
        min_edge_weight = min(edge_weights)

    # Define color gradients (5 steps) for each entity type
    # Gene gradient: light blue to dark blue
    gene_gradient = [
        (173, 216, 230),  # lightblue
        (135, 206, 250),  # lightskyblue
        (100, 149, 237),  # cornflowerblue
        (65, 105, 225),   # royalblue
        (0, 0, 139)       # darkblue
    ]

    # Cell gradient: light red/pink to dark red
    cell_gradient = [
        (255, 182, 193),  # lightpink
        (255, 105, 180),  # hotpink
        (220, 20, 60),    # crimson
        (178, 34, 34),    # firebrick
        (139, 0, 0)       # darkred
    ]

    # Drug gradient: light green to dark green
    drug_gradient = [
        (144, 238, 144),  # lightgreen
        (102, 205, 170),  # mediumaquamarine
        (60, 179, 113),   # mediumseagreen
        (34, 139, 34),    # forestgreen
        (0, 100, 0)       # darkgreen
    ]

    gradient_map = {
        'gene': gene_gradient,
        'cell': cell_gradient,
        'drug': drug_gradient
    }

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
        f.write("graph network {\n")

        # Determine network type (MeSH-based, gene-based, or multi-entity)
        if "mesh_term" in metadata:
            if 'entity_types' in metadata and len(metadata['entity_types']) > 1:
                network_title = f'{metadata["mesh_term"]} Multi-Entity Co-citation Network'
            else:
                network_title = f'{metadata["mesh_term"]} Gene Co-citation Network'
        elif "starting_gene" in metadata:
            network_title = f'{metadata["starting_gene"]} Gene Interaction Network'
        else:
            network_title = "Co-citation Network"

        f.write(f'  label="{network_title}\\n')

        # Handle year_start and year_end that might be "all"
        year_start = metadata.get("year_start", "all")
        year_end = metadata.get("year_end", "all")
        organism_mode = metadata.get("organism_mode", "multi-entity")

        if year_start != "all" and year_end != "all":
            f.write(f'{year_start}-{year_end} ({organism_mode})";\n')
        else:
            f.write(f'All years ({organism_mode})";\n')

        f.write('  labelloc="t";\n')
        f.write('  fontsize=20;\n')
        f.write('  overlap=false;\n')
        f.write('  splines=true;\n')
        f.write('  node [shape=circle, style=filled];\n\n')

        # Group nodes by entity type
        nodes_by_type = {}
        for node in nodes:
            entity_type = node.get('entity_type', 'gene')
            if entity_type not in nodes_by_type:
                nodes_by_type[entity_type] = []
            nodes_by_type[entity_type].append(node)

        # Render nodes by type
        type_labels = {'gene': 'Genes', 'cell': 'Cells', 'drug': 'Drugs'}

        for entity_type in ['gene', 'cell', 'drug']:
            if entity_type not in nodes_by_type:
                continue

            type_nodes = nodes_by_type[entity_type]
            gradient = gradient_map.get(entity_type, gene_gradient)
            ranges = ranges_by_type.get(entity_type, {'min': 0, 'max': 100})

            f.write(f"  // {type_labels[entity_type]} (color intensity reflects total papers)\n")

            for node in type_nodes:
                # Handle both old (gene_id) and new (entity_id) formats
                entity_id = node.get('entity_id', node.get('gene_id', 'unknown'))

                # Use name for cells and drugs (more readable), symbol for genes
                if entity_type in ['cell', 'drug']:
                    display_label = node['name']
                else:
                    display_label = node['symbol']

                paper_count = node['total_count']
                entity_file = f"{entity_type}_{entity_id}.html"

                # Get color based on paper count
                node_color = get_color_from_gradient(
                    paper_count, ranges['min'], ranges['max'], gradient
                )

                # Sanitize entity_id for DOT format (replace special chars with underscores)
                safe_id = str(entity_id).replace(':', '_').replace(' ', '_')

                f.write(f'  {entity_type}_{safe_id} [label="{display_label}\\n({paper_count})", ')
                f.write(f'fillcolor="{node_color}", ')
                f.write(f'fontcolor="white", ')  # White text for better contrast
                f.write(f'URL="{entity_file}", ')
                f.write(f'tooltip="{display_label}: {paper_count} papers"];\n')

            f.write('\n')

        # Edges - color based on shared papers
        f.write("  // Co-citations (color intensity reflects shared papers)\n")
        for edge in edges:
            # Handle both old format (gene1/gene2) and new format (entity1/entity2)
            entity1_id = edge.get('entity1', edge.get('gene1', 'unknown'))
            entity2_id = edge.get('entity2', edge.get('gene2', 'unknown'))
            entity1_type = edge.get('entity1_type', 'gene')
            entity2_type = edge.get('entity2_type', 'gene')
            weight = edge['weight']

            # Sanitize IDs for DOT format
            safe_id1 = str(entity1_id).replace(':', '_').replace(' ', '_')
            safe_id2 = str(entity2_id).replace(':', '_').replace(' ', '_')

            edge_file = f"edge_{entity1_type}_{safe_id1}_{entity2_type}_{safe_id2}.html"

            # Get color based on edge weight
            edge_color = get_color_from_gradient(
                weight, min_edge_weight, max_edge_weight, edge_gradient
            )

            f.write(f'  {entity1_type}_{safe_id1} -- {entity2_type}_{safe_id2} [label="{weight}", ')
            f.write(f'color="{edge_color}", ')
            f.write(f'URL="{edge_file}", ')
            f.write(f'tooltip="{weight} shared papers", ')
            f.write(f'penwidth=2];\n')

        f.write("}\n")

    print(f"DOT file created: {output_path}")

    # Print color legend for each entity type
    for entity_type in entity_types:
        if entity_type in ranges_by_type:
            ranges = ranges_by_type[entity_type]
            type_label = type_labels.get(entity_type, entity_type.capitalize())
            color_desc = {
                'gene': 'light blue → dark blue',
                'cell': 'light red → dark red',
                'drug': 'light green → dark green'
            }.get(entity_type, 'gradient')
            print(f"  {type_label}: {color_desc} (min: {ranges['min']} → max: {ranges['max']} papers)")

    if edges:
        print(f"  Edges: light gray → black (min: {min_edge_weight} → max: {max_edge_weight} shared papers)")


def filter_network_data(network_data: dict, min_papers: int = None,
                        min_relevance: float = None, min_edge_weight: int = None,
                        entity_types: list = None, top_genes: int = None,
                        top_cells: int = None, top_drugs: int = None) -> dict:
    """Filter network data based on thresholds

    Args:
        network_data: Original network data
        min_papers: Minimum paper count for nodes (default: no filter)
        min_relevance: Minimum relevance score for nodes (default: no filter)
        min_edge_weight: Minimum shared papers for edges (default: no filter)
        entity_types: List of entity types to include (default: all)
        top_genes: Keep only top N genes by relevance score (default: all)
        top_cells: Keep only top N cells by relevance score (default: all)
        top_drugs: Keep only top N drugs by relevance score (default: all)

    Returns:
        Filtered network data dictionary
    """
    import copy
    filtered = copy.deepcopy(network_data)

    # Filter nodes
    original_nodes = filtered['nodes']
    filtered_nodes = []
    kept_node_ids = set()

    for node in original_nodes:
        # Apply entity type filter
        if entity_types and node['entity_type'] not in entity_types:
            continue

        # Apply paper count filter
        if min_papers and node.get('paper_count', 0) < min_papers:
            continue

        # Apply relevance filter
        if min_relevance and node.get('relevance_score', 0) < min_relevance:
            continue

        filtered_nodes.append(node)

    # Apply top-N filtering per entity type
    if top_genes or top_cells or top_drugs:
        # Group nodes by entity type
        nodes_by_type = {'gene': [], 'cell': [], 'drug': []}
        for node in filtered_nodes:
            entity_type = node.get('entity_type', 'gene')
            if entity_type in nodes_by_type:
                nodes_by_type[entity_type].append(node)

        # Sort each type by relevance score (descending), then by total_count
        for entity_type in nodes_by_type:
            nodes_by_type[entity_type].sort(
                key=lambda n: (n.get('relevance_score', 0), n.get('total_count', 0)),
                reverse=True
            )

        # Keep only top N of each type
        top_n_map = {
            'gene': top_genes,
            'cell': top_cells,
            'drug': top_drugs
        }

        filtered_nodes = []
        for entity_type, nodes in nodes_by_type.items():
            limit = top_n_map.get(entity_type)
            if limit is not None and limit > 0:
                filtered_nodes.extend(nodes[:limit])
            else:
                filtered_nodes.extend(nodes)

    # Build set of kept node IDs
    for node in filtered_nodes:
        kept_node_ids.add(node['entity_id'])

    filtered['nodes'] = filtered_nodes

    # Filter edges - only keep edges where both nodes are kept
    original_edges = filtered.get('edges', [])
    filtered_edges = []

    for edge in original_edges:
        entity1_id = edge.get('entity1')
        entity2_id = edge.get('entity2')
        edge_weight = edge.get('weight', 0)

        # Skip if either node was filtered out
        if entity1_id not in kept_node_ids or entity2_id not in kept_node_ids:
            continue

        # Apply edge weight filter
        if min_edge_weight and edge_weight < min_edge_weight:
            continue

        filtered_edges.append(edge)

    filtered['edges'] = filtered_edges

    # Update metadata
    filtered['metadata']['num_entities'] = len(filtered_nodes)
    filtered['metadata']['num_edges'] = len(filtered_edges)

    # Update entity type counts
    entity_counts = {}
    for node in filtered_nodes:
        entity_type = node['entity_type']
        entity_counts[entity_type] = entity_counts.get(entity_type, 0) + 1

    filtered['metadata']['num_genes'] = entity_counts.get('gene', 0)
    filtered['metadata']['num_cells'] = entity_counts.get('cell', 0)
    filtered['metadata']['num_drugs'] = entity_counts.get('drug', 0)

    return filtered


def main():
    import argparse

    parser = argparse.ArgumentParser(
        description="Export multi-entity network to Graphviz DOT format with filtering options",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  # Export full network
  python 7_export_dot.py network_data.json

  # Filter nodes with at least 10 papers
  python 7_export_dot.py network_data.json --min-papers 10

  # Filter by relevance score (>= 5%)
  python 7_export_dot.py network_data.json --min-relevance 0.05

  # Filter edges with at least 5 shared papers
  python 7_export_dot.py network_data.json --min-edge-weight 5

  # Show only genes and drugs
  python 7_export_dot.py network_data.json --entity-types gene drug

  # Combine filters for focused network
  python 7_export_dot.py network_data.json --min-papers 20 --min-edge-weight 10

  # Show top 10 genes, top 5 cells, and top 10 drugs by relevance
  python 7_export_dot.py network_data.json --top-genes 10 --top-cells 5 --top-drugs 10
"""
    )

    parser.add_argument('json_file', help='Path to network_data.json file')
    parser.add_argument('--min-papers', type=int, default=None,
                       help='Minimum paper count for nodes (default: no filter)')
    parser.add_argument('--min-relevance', type=float, default=None,
                       help='Minimum relevance score for nodes (0.0-1.0) (default: no filter)')
    parser.add_argument('--min-edge-weight', type=int, default=None,
                       help='Minimum shared papers for edges (default: no filter)')
    parser.add_argument('--entity-types', nargs='+',
                       choices=['gene', 'cell', 'drug'],
                       default=None,
                       help='Entity types to include (default: all)')
    parser.add_argument('--top-genes', type=int, default=None,
                       help='Keep only top N genes by relevance score (default: all)')
    parser.add_argument('--top-cells', type=int, default=None,
                       help='Keep only top N cells by relevance score (default: all)')
    parser.add_argument('--top-drugs', type=int, default=None,
                       help='Keep only top N drugs by relevance score (default: all)')
    parser.add_argument('--output', '-o', default=None,
                       help='Output DOT file path (default: network.dot in same directory)')

    args = parser.parse_args()

    json_path = Path(args.json_file)
    if not json_path.exists():
        print(f"Error: File not found: {json_path}")
        sys.exit(1)

    # Load network data
    print(f"Loading network data from: {json_path}")
    network_data = load_network_data(json_path)

    original_nodes = len(network_data.get('nodes', []))
    original_edges = len(network_data.get('edges', []))

    # Apply filters if any specified
    if (args.min_papers or args.min_relevance or args.min_edge_weight or args.entity_types or
        args.top_genes or args.top_cells or args.top_drugs):
        print("\nApplying filters:")
        if args.min_papers:
            print(f"  - Minimum papers per node: {args.min_papers}")
        if args.min_relevance:
            print(f"  - Minimum relevance score: {args.min_relevance:.4f}")
        if args.min_edge_weight:
            print(f"  - Minimum edge weight: {args.min_edge_weight}")
        if args.entity_types:
            print(f"  - Entity types: {', '.join(args.entity_types)}")
        if args.top_genes:
            print(f"  - Top genes: {args.top_genes}")
        if args.top_cells:
            print(f"  - Top cells: {args.top_cells}")
        if args.top_drugs:
            print(f"  - Top drugs: {args.top_drugs}")

        network_data = filter_network_data(
            network_data,
            min_papers=args.min_papers,
            min_relevance=args.min_relevance,
            min_edge_weight=args.min_edge_weight,
            entity_types=args.entity_types,
            top_genes=args.top_genes,
            top_cells=args.top_cells,
            top_drugs=args.top_drugs
        )

        filtered_nodes = len(network_data.get('nodes', []))
        filtered_edges = len(network_data.get('edges', []))

        print(f"\nFiltering results:")
        print(f"  Nodes: {original_nodes} → {filtered_nodes} ({filtered_nodes/original_nodes*100:.1f}% kept)")
        print(f"  Edges: {original_edges} → {filtered_edges} ({filtered_edges/original_edges*100 if original_edges > 0 else 0:.1f}% kept)")

    # Output DOT file
    if args.output:
        output_path = Path(args.output)
    else:
        output_path = json_path.parent / "network.dot"

    print(f"\nExporting to DOT format...")
    export_to_dot(network_data, output_path)


if __name__ == "__main__":
    main()
