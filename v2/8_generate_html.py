#!/usr/bin/env python3
"""
Generate HTML visualization for multi-entity co-citation network.

Creates an interactive HTML page with tables for nodes and edges,
color-coded by entity type and relevance score.

Usage:
    python 8_generate_html.py <network_data.json>

Example:
    python 8_generate_html.py /results/Psoriasis_all_years_multi_entity/network_data.json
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
    pmid_str = ','.join(map(str, pmids[:100]))  # Limit to 100 PMIDs
    return f"https://pubmed.ncbi.nlm.nih.gov/?term={pmid_str}"


def generate_html(network_data: dict, output_path: Path):
    """Generate HTML visualization for multi-entity network"""
    metadata = network_data['metadata']
    nodes = network_data.get('nodes', [])
    edges = network_data.get('edges', [])

    # Network title
    mesh_term = metadata.get('mesh_term', 'Unknown')
    network_title = f"{mesh_term} Multi-Entity Co-citation Network"

    # Group nodes by entity type
    genes = [n for n in nodes if n['entity_type'] == 'gene']
    cells = [n for n in nodes if n['entity_type'] == 'cell']
    drugs = [n for n in nodes if n['entity_type'] == 'drug']

    # Calculate unique paper counts
    gene_pmids = set()
    for gene in genes:
        gene_pmids.update(gene.get('pmids', []))

    cell_pmids = set()
    for cell in cells:
        cell_pmids.update(cell.get('pmids', []))

    drug_pmids = set()
    for drug in drugs:
        drug_pmids.update(drug.get('pmids', []))

    # Total unique papers across all entities
    all_pmids = gene_pmids | cell_pmids | drug_pmids
    total_unique_papers = len(all_pmids)

    html = f"""<!DOCTYPE html>
<html>
<head>
    <meta charset="UTF-8">
    <title>{network_title}</title>
    <style>
        body {{
            font-family: 'Segoe UI', Tahoma, Geneva, Verdana, sans-serif;
            margin: 0;
            padding: 20px;
            background-color: #f5f7fa;
            color: #333;
        }}
        .container {{
            max-width: 1400px;
            margin: 0 auto;
            background-color: white;
            padding: 40px;
            border-radius: 12px;
            box-shadow: 0 4px 6px rgba(0,0,0,0.1);
        }}
        h1 {{
            color: #2c3e50;
            margin-bottom: 10px;
            border-bottom: 4px solid #3498db;
            padding-bottom: 15px;
        }}
        .subtitle {{
            color: #7f8c8d;
            font-size: 1.1em;
            margin-bottom: 30px;
        }}
        .metadata {{
            background: #ecf0f1;
            padding: 20px;
            border-radius: 8px;
            margin-bottom: 30px;
        }}
        .metadata table {{
            width: 100%;
        }}
        .metadata td {{
            padding: 8px 15px;
        }}
        .metadata td:first-child {{
            font-weight: bold;
            width: 200px;
            color: #2c3e50;
        }}
        h2 {{
            color: #2c3e50;
            margin-top: 40px;
            margin-bottom: 20px;
            padding-bottom: 10px;
            border-bottom: 2px solid #bdc3c7;
        }}
        .section-summary {{
            background: #e8f4f8;
            padding: 15px;
            border-radius: 6px;
            margin-bottom: 20px;
            font-size: 0.95em;
        }}
        table {{
            width: 100%;
            border-collapse: collapse;
            margin-bottom: 40px;
            font-size: 0.9em;
        }}
        th {{
            background: #34495e;
            color: white;
            padding: 12px;
            text-align: left;
            font-weight: 600;
        }}
        td {{
            padding: 10px 12px;
            border-bottom: 1px solid #ecf0f1;
        }}
        tr:hover {{
            background-color: #f8f9fa;
        }}
        .entity-gene {{ background-color: #e3f2fd; }}
        .entity-cell {{ background-color: #fce4ec; }}
        .entity-drug {{ background-color: #e8f5e9; }}

        .color-box {{
            display: inline-block;
            width: 20px;
            height: 20px;
            border-radius: 3px;
            margin-right: 8px;
            vertical-align: middle;
            border: 1px solid #ddd;
        }}
        a {{
            color: #3498db;
            text-decoration: none;
        }}
        a:hover {{
            text-decoration: underline;
        }}
        .badge {{
            display: inline-block;
            padding: 3px 8px;
            border-radius: 12px;
            font-size: 0.85em;
            font-weight: 600;
            margin: 0 3px;
        }}
        .badge-gene {{ background: #2196F3; color: white; }}
        .badge-cell {{ background: #E91E63; color: white; }}
        .badge-drug {{ background: #4CAF50; color: white; }}

        .stats-grid {{
            display: grid;
            grid-template-columns: repeat(auto-fit, minmax(250px, 1fr));
            gap: 20px;
            margin: 30px 0;
        }}
        .stat-card {{
            background: linear-gradient(135deg, #667eea 0%, #764ba2 100%);
            color: white;
            padding: 25px;
            border-radius: 10px;
            text-align: center;
            box-shadow: 0 4px 6px rgba(0,0,0,0.1);
        }}
        .stat-card.gene {{ background: linear-gradient(135deg, #2196F3 0%, #1976D2 100%); }}
        .stat-card.cell {{ background: linear-gradient(135deg, #E91E63 0%, #C2185B 100%); }}
        .stat-card.drug {{ background: linear-gradient(135deg, #4CAF50 0%, #388E3C 100%); }}
        .stat-card.edge {{ background: linear-gradient(135deg, #FF9800 0%, #F57C00 100%); }}

        .stat-number {{
            font-size: 3em;
            font-weight: bold;
            margin: 10px 0;
        }}
        .stat-label {{
            font-size: 1.1em;
            opacity: 0.9;
        }}
        .stat-sublabel {{
            font-size: 0.9em;
            opacity: 0.8;
            margin-top: 5px;
        }}
    </style>
</head>
<body>
    <div class="container">
        <h1>{network_title}</h1>
        <div class="subtitle">Co-citation network analysis from PubMed literature</div>

        <div class="metadata">
            <table>
                <tr>
                    <td>MeSH Term:</td>
                    <td><strong>{metadata.get('mesh_term', 'N/A')}</strong></td>
                </tr>
                <tr>
                    <td>Year Range:</td>
                    <td>{metadata.get('year_start', 'all')} - {metadata.get('year_end', 'all')}</td>
                </tr>
                <tr>
                    <td>Entity Types:</td>
                    <td>{', '.join(metadata.get('entity_types', ['gene', 'cell', 'drug']))}</td>
                </tr>
                <tr>
                    <td>Gene Organism Mode:</td>
                    <td>{metadata.get('organism_mode', 'map_to_human')}</td>
                </tr>
                <tr>
                    <td>Total Entities:</td>
                    <td>{metadata.get('num_entities', len(nodes))}</td>
                </tr>
                <tr>
                    <td>Total Edges:</td>
                    <td>{metadata.get('num_edges', len(edges))}</td>
                </tr>
                <tr>
                    <td>Total Unique Papers:</td>
                    <td><strong>{total_unique_papers}</strong></td>
                </tr>
            </table>
        </div>

        <div class="stats-grid">
            <div class="stat-card gene">
                <div class="stat-label">Genes</div>
                <div class="stat-number">{len(genes)}</div>
                <div class="stat-sublabel">{len(gene_pmids)} unique papers</div>
            </div>
            <div class="stat-card cell">
                <div class="stat-label">Cell Types</div>
                <div class="stat-number">{len(cells)}</div>
                <div class="stat-sublabel">{len(cell_pmids)} unique papers</div>
            </div>
            <div class="stat-card drug">
                <div class="stat-label">Drugs</div>
                <div class="stat-number">{len(drugs)}</div>
                <div class="stat-sublabel">{len(drug_pmids)} unique papers</div>
            </div>
            <div class="stat-card edge">
                <div class="stat-label">Connections</div>
                <div class="stat-number">{len(edges)}</div>
            </div>
        </div>
"""

    # Genes table
    if genes:
        organism_mode = metadata.get('organism_mode', 'map_to_human')
        summary_text = f"Human genes associated with {mesh_term}. Relevance score indicates specificity (papers with term / total gene papers)."
        if organism_mode == 'map_to_human':
            summary_text += " <strong>Ortholog mapping enabled:</strong> Papers from non-human orthologs (mouse, rat, etc.) are mapped to human genes."

        # Check if we have ortholog data
        has_ortholog_data = any(node.get('human_count') is not None for node in genes)

        html += f"""
        <h2>Genes ({len(genes)})</h2>
        <div class="section-summary">
            {summary_text}
        </div>
        <table>
            <tr>
                <th>Gene Symbol</th>
                <th>Name</th>
                <th>Papers</th>"""

        if has_ortholog_data:
            html += """
                <th>Human</th>
                <th>Ortholog</th>"""

        html += """
                <th>Total Papers</th>
                <th>Relevance</th>
                <th>Color</th>
                <th>PubMed</th>
            </tr>
"""
        for node in genes[:100]:  # Limit to top 100
            pubmed_url = pmids_to_pubmed_url(node.get('pmids', []))
            html += f"""
            <tr class="entity-gene">
                <td><strong>{node['symbol']}</strong></td>
                <td>{node['name']}</td>
                <td>{node['paper_count']}</td>"""

            if has_ortholog_data:
                human_count = node.get('human_count', 0)
                ortholog_count = node.get('ortholog_count', 0)
                html += f"""
                <td>{human_count}</td>
                <td>{ortholog_count}</td>"""

            html += f"""
                <td>{node['total_papers']}</td>
                <td>{node['relevance_score']:.4f}</td>
                <td><span class="color-box" style="background-color: {node['color']};"></span></td>
                <td><a href="{pubmed_url}" target="_blank">View papers →</a></td>
            </tr>
"""
        html += "</table>\n"

    # Cells table
    if cells:
        html += f"""
        <h2>Cell Types ({len(cells)})</h2>
        <div class="section-summary">
            Cell types associated with {mesh_term}, mapped from MeSH terms to Cell Ontology.
        </div>
        <table>
            <tr>
                <th>Cell Ontology ID</th>
                <th>Cell Type</th>
                <th>Papers</th>
                <th>Total Papers</th>
                <th>Relevance</th>
                <th>Color</th>
                <th>PubMed</th>
            </tr>
"""
        for node in cells:
            pubmed_url = pmids_to_pubmed_url(node.get('pmids', []))
            html += f"""
            <tr class="entity-cell">
                <td>{node['symbol']}</td>
                <td><strong>{node['name']}</strong></td>
                <td>{node['paper_count']}</td>
                <td>{node['total_papers']}</td>
                <td>{node['relevance_score']:.4f}</td>
                <td><span class="color-box" style="background-color: {node['color']};"></span></td>
                <td><a href="{pubmed_url}" target="_blank">View papers →</a></td>
            </tr>
"""
        html += "</table>\n"

    # Drugs table
    if drugs:
        html += f"""
        <h2>Drugs ({len(drugs)})</h2>
        <div class="section-summary">
            Drugs associated with {mesh_term}, with their known target genes.
        </div>
        <table>
            <tr>
                <th>Drug Name</th>
                <th>Papers</th>
                <th>Total Papers</th>
                <th>Relevance</th>
                <th>Target Genes</th>
                <th>Color</th>
                <th>PubMed</th>
            </tr>
"""
        for node in drugs[:100]:  # Limit to top 100
            pubmed_url = pmids_to_pubmed_url(node.get('pmids', []))
            targets = node.get('target_genes', '')
            html += f"""
            <tr class="entity-drug">
                <td><strong>{node['name']}</strong></td>
                <td>{node['paper_count']}</td>
                <td>{node['total_papers']}</td>
                <td>{node['relevance_score']:.4f}</td>
                <td><small>{targets}</small></td>
                <td><span class="color-box" style="background-color: {node['color']};"></span></td>
                <td><a href="{pubmed_url}" target="_blank">View papers →</a></td>
            </tr>
"""
        html += "</table>\n"

    # Edges table (top connections)
    if edges:
        sorted_edges = sorted(edges, key=lambda x: x['weight'], reverse=True)
        html += f"""
        <h2>Top Co-Citation Connections ({min(50, len(edges))} of {len(edges)})</h2>
        <div class="section-summary">
            Entity pairs that frequently appear together in the same publications.
        </div>
        <table>
            <tr>
                <th>Entity 1</th>
                <th>Type</th>
                <th>Entity 2</th>
                <th>Type</th>
                <th>Shared Papers</th>
                <th>PubMed</th>
            </tr>
"""
        for edge in sorted_edges[:50]:
            type1_badge = f'<span class="badge badge-{edge["entity1_type"]}">{edge["entity1_type"]}</span>'
            type2_badge = f'<span class="badge badge-{edge["entity2_type"]}">{edge["entity2_type"]}</span>'
            pubmed_url = pmids_to_pubmed_url(edge.get('shared_pmids', []))
            html += f"""
            <tr>
                <td><strong>{edge['entity1_symbol']}</strong></td>
                <td>{type1_badge}</td>
                <td><strong>{edge['entity2_symbol']}</strong></td>
                <td>{type2_badge}</td>
                <td>{edge['weight']}</td>
                <td><a href="{pubmed_url}" target="_blank">View papers →</a></td>
            </tr>
"""
        html += "</table>\n"

    # Footer
    html += """
        <div style="margin-top: 50px; padding-top: 20px; border-top: 1px solid #ddd; color: #7f8c8d; text-align: center;">
            <p>Generated with Multi-Entity Network Analysis Pipeline</p>
            <p><small>Data source: PubMed, NCBI Gene, Cell Ontology, DrugBank</small></p>
        </div>
    </div>
</body>
</html>
"""

    with open(output_path, 'w') as f:
        f.write(html)

    print(f"HTML visualization saved to: {output_path}")


def main():
    if len(sys.argv) < 2:
        print("Usage: python 8_generate_html.py <network_data.json>")
        print("\nExample:")
        print("  python 8_generate_html.py /results/Psoriasis_all_years_multi_entity/network_data.json")
        sys.exit(1)

    json_path = Path(sys.argv[1])
    if not json_path.exists():
        print(f"Error: File not found: {json_path}")
        sys.exit(1)

    # Output to same directory as input
    output_dir = json_path.parent
    output_path = output_dir / "index.html"

    print(f"Loading network data from: {json_path}")
    network_data = load_network_data(json_path)

    print("Generating HTML visualization...")
    generate_html(network_data, output_path)

    print("\nDone! Open the HTML file in your browser:")
    print(f"  file://{output_path.absolute()}")


if __name__ == "__main__":
    main()
