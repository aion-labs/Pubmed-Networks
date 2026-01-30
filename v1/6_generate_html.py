#!/usr/bin/env python3
"""
Generate a single-file HTML visualization for gene co-citation network.

Usage:
    python 6_generate_html_single.py <network_data.json>
"""
import sys
import json
from pathlib import Path


def load_network_data(json_path: Path) -> dict:
    """Load network data from JSON file"""
    with open(json_path, 'r') as f:
        return json.load(f)


def pmids_to_pubmed_url(pmids: list) -> str:
    """Convert list of PMIDs to PubMed search URL"""
    # PubMed search URL with comma-separated PMIDs
    pmid_str = ','.join(map(str, pmids))
    return f"https://pubmed.ncbi.nlm.nih.gov/?term={pmid_str}"


def generate_single_html(network_data: dict, output_path: Path):
    """Generate a single HTML file with network data"""
    metadata = network_data['metadata']
    nodes = network_data.get('nodes', [])
    edges = network_data['edges']

    # Determine network type and title
    if "mesh_term" in metadata:
        network_title = f"{metadata['mesh_term']} Gene Co-citation Network"
        network_type_label = "MeSH Term"
        network_type_value = metadata['mesh_term']
    elif "starting_gene" in metadata:
        network_title = f"{metadata['starting_gene']} Gene Interaction Network"
        network_type_label = "Starting Gene"
        network_type_value = f"{metadata['starting_gene']} (ID: {metadata['starting_gene_id']})"
        if 'num_seed_papers' in metadata:
            network_type_value += f" - {metadata['num_seed_papers']} seed papers"
    else:
        network_title = "Gene Co-citation Network"
        network_type_label = "Network"
        network_type_value = "Unknown"

    # Sort nodes by total count
    sorted_nodes = sorted(nodes, key=lambda x: x['total_count'], reverse=True)

    # Sort edges by weight
    sorted_edges = sorted(edges, key=lambda x: x['weight'], reverse=True)

    # Build gene ID to symbol mapping for edges
    gene_symbols = {node['gene_id']: node['symbol'] for node in nodes}

    html = f"""<!DOCTYPE html>
<html>
<head>
    <meta charset="UTF-8">
    <title>{network_title}</title>
    <style>
        body {{
            font-family: Arial, sans-serif;
            margin: 20px;
            background-color: #f5f5f5;
        }}
        .container {{
            max-width: 1400px;
            margin: 0 auto;
            background-color: white;
            padding: 30px;
            border-radius: 8px;
            box-shadow: 0 2px 4px rgba(0,0,0,0.1);
        }}
        h1 {{
            color: #333;
            border-bottom: 3px solid #4CAF50;
            padding-bottom: 10px;
        }}
        h2 {{
            color: #444;
            margin-top: 30px;
            border-bottom: 2px solid #ddd;
            padding-bottom: 8px;
        }}
        .info {{
            background: #e3f2fd;
            padding: 20px;
            margin: 20px 0;
            border-radius: 5px;
            border-left: 4px solid #2196F3;
        }}
        .info p {{
            margin: 8px 0;
        }}
        .stats {{
            display: grid;
            grid-template-columns: repeat(auto-fit, minmax(200px, 1fr));
            gap: 20px;
            margin: 20px 0;
        }}
        .stat-box {{
            background: #f0f0f0;
            padding: 20px;
            text-align: center;
            border-radius: 5px;
            border-top: 4px solid #4CAF50;
        }}
        .stat-value {{
            font-size: 2.5em;
            font-weight: bold;
            color: #4CAF50;
            margin: 10px 0;
        }}
        .stat-label {{
            color: #666;
            font-size: 1.1em;
        }}
        table {{
            border-collapse: collapse;
            width: 100%;
            margin: 20px 0;
            box-shadow: 0 2px 3px rgba(0,0,0,0.1);
        }}
        th {{
            background-color: #4CAF50;
            color: white;
            padding: 12px;
            text-align: left;
            font-weight: bold;
            position: sticky;
            top: 0;
        }}
        td {{
            border: 1px solid #ddd;
            padding: 10px;
        }}
        tr:nth-child(even) {{
            background-color: #f9f9f9;
        }}
        tr:hover {{
            background-color: #f0f0f0;
        }}
        a {{
            color: #2196F3;
            text-decoration: none;
            font-weight: 500;
        }}
        a:hover {{
            text-decoration: underline;
            color: #1976D2;
        }}
        .paper-link {{
            display: inline-block;
            padding: 4px 8px;
            background: #e3f2fd;
            border-radius: 3px;
            margin: 2px;
        }}
        .paper-link:hover {{
            background: #bbdefb;
        }}
        .ortholog-link {{
            background: #fff3e0;
        }}
        .ortholog-link:hover {{
            background: #ffe0b2;
        }}
        .total-link {{
            background: #e8f5e9;
            font-weight: bold;
        }}
        .total-link:hover {{
            background: #c8e6c9;
        }}
        .section {{
            margin: 40px 0;
        }}
        .gene-symbol {{
            font-weight: bold;
            color: #1976D2;
        }}
        .note {{
            background: #fff9c4;
            padding: 15px;
            margin: 20px 0;
            border-radius: 5px;
            border-left: 4px solid #FFC107;
            font-style: italic;
        }}
    </style>
</head>
<body>
    <div class="container">
        <h1>{network_title}</h1>

        <div class="info">
            <p><strong>{network_type_label}:</strong> {network_type_value}</p>
            <p><strong>Year Range:</strong> {metadata['year_start']} - {metadata['year_end']}</p>
            <p><strong>Organism Mode:</strong> {metadata['organism_mode']}</p>
        </div>

        <div class="stats">
            <div class="stat-box">
                <div class="stat-value">{len(nodes)}</div>
                <div class="stat-label">Genes</div>
            </div>
            <div class="stat-box">
                <div class="stat-value">{len(edges)}</div>
                <div class="stat-label">Co-citation Links</div>
            </div>
        </div>

        <div class="note">
            <strong>How to use:</strong> Click on any paper count to open all those papers in PubMed.
            Green numbers = all papers, Blue numbers = human genes only, Orange numbers = ortholog genes.
        </div>

        <div class="section">
            <h2>Genes in Network</h2>
            <table>
                <thead>
                    <tr>
                        <th>Rank</th>
                        <th>Gene Symbol</th>
                        <th>Gene ID</th>
                        <th>Gene Name</th>
                        <th>Total Papers</th>
                        <th>Human Papers</th>
                        <th>Ortholog Papers</th>
                    </tr>
                </thead>
                <tbody>
"""

    # Add gene rows
    for idx, node in enumerate(sorted_nodes, 1):
        gene_id = node['gene_id']
        symbol = node['symbol']
        name = node['name']
        total_count = node['total_count']
        human_count = node['human_count']
        ortholog_count = node['ortholog_count']

        total_pmids = node['total_pmids']
        human_pmids = node['human_pmids']
        ortholog_pmids = node['ortholog_pmids']

        # Create PubMed URLs
        total_url = pmids_to_pubmed_url(total_pmids)
        human_url = pmids_to_pubmed_url(human_pmids) if human_pmids else "#"
        ortholog_url = pmids_to_pubmed_url(ortholog_pmids) if ortholog_pmids else "#"

        html += f"""                    <tr>
                        <td>{idx}</td>
                        <td class="gene-symbol">{symbol}</td>
                        <td>{gene_id}</td>
                        <td>{name}</td>
                        <td><a href="{total_url}" target="_blank" class="paper-link total-link">{total_count}</a></td>
                        <td>"""

        if human_count > 0:
            html += f'<a href="{human_url}" target="_blank" class="paper-link">{human_count}</a>'
        else:
            html += '0'

        html += "</td>\n                        <td>"

        if ortholog_count > 0:
            html += f'<a href="{ortholog_url}" target="_blank" class="paper-link ortholog-link">{ortholog_count}</a>'
        else:
            html += '0'

        html += "</td>\n                    </tr>\n"

    html += """                </tbody>
            </table>
        </div>

        <div class="section">
            <h2>Gene Co-citations (Edges)</h2>
            <table>
                <thead>
                    <tr>
                        <th>Rank</th>
                        <th>Gene 1</th>
                        <th>Gene 2</th>
                        <th>Shared Papers</th>
                    </tr>
                </thead>
                <tbody>
"""

    # Add edge rows
    for idx, edge in enumerate(sorted_edges, 1):
        gene1_id = edge['gene1']
        gene2_id = edge['gene2']
        gene1_symbol = gene_symbols.get(gene1_id, f"Gene_{gene1_id}")
        gene2_symbol = gene_symbols.get(gene2_id, f"Gene_{gene2_id}")
        weight = edge['weight']
        shared_pmids = edge['shared_pmids']

        # Create PubMed URL for shared papers
        shared_url = pmids_to_pubmed_url(shared_pmids)

        html += f"""                    <tr>
                        <td>{idx}</td>
                        <td class="gene-symbol">{gene1_symbol}</td>
                        <td class="gene-symbol">{gene2_symbol}</td>
                        <td><a href="{shared_url}" target="_blank" class="paper-link total-link">{weight}</a></td>
                    </tr>
"""

    html += """                </tbody>
            </table>
        </div>

        <div class="section">
            <h2>Download Files</h2>
            <p>
                <a href="network_data.json" download>Download network data (JSON)</a> |
                <a href="nodes.csv" download>Download nodes (CSV)</a> |
                <a href="edges.csv" download>Download edges (CSV)</a>
"""

    # Add DOT file link if it exists
    dot_file = output_path.parent / "network.dot"
    if dot_file.exists():
        html += """ | <a href="network.dot" download>Download DOT file</a>"""

    html += """
            </p>
        </div>
    </div>
</body>
</html>
"""

    # Write HTML file
    with open(output_path, 'w') as f:
        f.write(html)

    print(f"Single-file HTML created: {output_path}")


def main():
    if len(sys.argv) != 2:
        print("Usage: python 6_generate_html_single.py <network_data.json>")
        sys.exit(1)

    json_path = Path(sys.argv[1])
    if not json_path.exists():
        print(f"Error: File not found: {json_path}")
        sys.exit(1)

    print("Generating single-file HTML...")

    # Load network data
    network_data = load_network_data(json_path)
    output_dir = json_path.parent

    # Generate HTML
    output_path = output_dir / "index.html"
    generate_single_html(network_data, output_path)

    print(f"\nHTML generation complete!")
    print(f"Open {output_path} in a browser")


if __name__ == "__main__":
    main()
