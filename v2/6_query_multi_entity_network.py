#!/usr/bin/env python3
"""
Build multi-entity co-citation network (genes, cells, drugs) for a given MeSH term.

This script queries the multi-entity databases to find genes, cells, and drugs
associated with a MeSH term and builds a co-citation network based on shared papers.

Usage:
    python 4_build_multi_entity_network.py --mesh "Psoriasis" --entity-types gene cell drug
    python 4_build_multi_entity_network.py --mesh "Psoriasis" --year-start 2014 --year-end 2024
"""
import sys
import argparse
import json
import csv
import sqlite3
import os
import tempfile
from pathlib import Path
from collections import defaultdict
from typing import Dict, Set, List, Tuple, Any
from utils import RESULTS_DIR, SCRATCH_DIR

# Set temp directory for SQLite
os.environ['TMPDIR'] = str(SCRATCH_DIR)
tempfile.tempdir = str(SCRATCH_DIR)
SCRATCH_DIR.mkdir(exist_ok=True)

# Database paths - Check multiple possible locations
def get_db_path(filename):
    """Get database path, checking multiple locations"""
    # List of possible locations in priority order
    locations = [
        Path('/data/pubmed_multientity_dec_2023') / filename,  # Mounted data location
        Path('/results/databases') / filename,                  # Build output location
        Path('/data') / filename,                               # Alternative data location
        Path('/results/database') / filename,                   # Legacy location
    ]

    for path in locations:
        if path.exists():
            return path

    # Return first location for error messages (most likely correct location)
    return locations[0]

MESH_DB_PATH = get_db_path('mesh_pubmed_multi_entity.db')
GENE_DB_PATH = get_db_path('gene_pubmed.db')
CELL_DB_PATH = get_db_path('cell_pubmed.db')
DRUG_DB_PATH = get_db_path('drug_pubmed.db')


def validate_mesh_term(mesh_term: str) -> bool:
    """Check if the exact MeSH term exists in the database"""
    conn = sqlite3.connect(f'file:{MESH_DB_PATH}?mode=ro&immutable=1', uri=True)

    result = conn.execute(
        "SELECT COUNT(*) FROM mesh_pubmed WHERE mesh_term = ?",
        (mesh_term,)
    ).fetchone()

    conn.close()
    return result[0] > 0


def get_similar_mesh_terms(mesh_term: str, limit: int = 10) -> list:
    """Find similar MeSH terms for suggestions"""
    conn = sqlite3.connect(f'file:{MESH_DB_PATH}?mode=ro&immutable=1', uri=True)

    # Try case-insensitive partial match
    similar = conn.execute(
        """SELECT DISTINCT mesh_term FROM mesh_pubmed
           WHERE LOWER(mesh_term) LIKE ?
           LIMIT ?""",
        (f'%{mesh_term.lower()}%', limit)
    ).fetchall()

    conn.close()
    return [row[0] for row in similar]


def get_pmids_for_mesh(mesh_term: str, year_start: int = None, year_end: int = None) -> Set[int]:
    """Get all PMIDs for a MeSH term within date range (or all years if not specified)"""
    conn = sqlite3.connect(f'file:{MESH_DB_PATH}?mode=ro&immutable=1', uri=True)

    if year_start is None or year_end is None:
        # No year filter - get all PMIDs for this MeSH term
        query = """
            SELECT DISTINCT pmid
            FROM mesh_pubmed
            WHERE mesh_term = ?
        """
        cursor = conn.execute(query, (mesh_term,))
    else:
        # Filter by year range
        query = """
            SELECT DISTINCT m.pmid
            FROM mesh_pubmed m
            JOIN pubmed_articles p ON m.pmid = p.pmid
            WHERE m.mesh_term = ?
              AND p.year >= ?
              AND p.year <= ?
        """
        cursor = conn.execute(query, (mesh_term, year_start, year_end))

    pmids = {row[0] for row in cursor.fetchall()}
    conn.close()

    return pmids


def get_genes_for_pmids(pmids: Set[int], min_papers: int, min_relevance: float = 0.0, top_n: int = None, organism: str = 'map_to_human') -> Dict[int, Dict[str, Any]]:
    """Get genes associated with PMIDs, with at least min_papers and min_relevance

    Args:
        pmids: Set of PMIDs for the query
        min_papers: Minimum absolute number of papers
        min_relevance: Minimum relevance score (query_papers / total_papers)
        top_n: Optional - limit to top N genes by relevance
        organism: 'human_only' or 'map_to_human' (default: map_to_human)
    """
    conn = sqlite3.connect(f'file:{GENE_DB_PATH}?mode=ro&immutable=1', uri=True)

    # Step 1: Get direct human genes
    print("    Getting direct human genes...", flush=True)
    gene_data = {}

    pmid_list = list(pmids)
    batch_size = 5000

    for i in range(0, len(pmid_list), batch_size):
        print(f"      Processing batch {i//batch_size + 1}/{(len(pmid_list)-1)//batch_size + 1}...", flush=True)
        batch = pmid_list[i:i + batch_size]
        placeholders = ','.join(['?' for _ in batch])

        results = conn.execute(f"""
            SELECT g.gene_id, g.symbol, g.name,
                   (SELECT COUNT(DISTINCT pmid) FROM gene_pubmed WHERE gene_id = g.gene_id) as total_papers,
                   gp.pmid
            FROM gene_pubmed gp
            JOIN gene_info g ON gp.gene_id = g.gene_id
            WHERE gp.pmid IN ({placeholders})
                AND g.tax_id = 9606
        """, batch).fetchall()

        for gene_id, symbol, name, total_papers, pmid in results:
            if gene_id not in gene_data:
                gene_data[gene_id] = {
                    'entity_type': 'gene',
                    'symbol': symbol,
                    'name': name,
                    'total_papers': total_papers or 1,  # Avoid division by zero
                    'pmids': set(),
                    'pmids_human': set(),
                    'pmids_ortholog': set()
                }
            gene_data[gene_id]['pmids'].add(pmid)
            gene_data[gene_id]['pmids_human'].add(pmid)

    print(f"      Found {len(gene_data)} human genes", flush=True)

    # Step 2: Map non-human genes to human orthologs (if organism mode is map_to_human)
    if organism == 'map_to_human':
        print("    Getting non-human genes and mapping to human orthologs...", flush=True)

        ortholog_count = 0
        for i in range(0, len(pmid_list), batch_size):
            print(f"      Processing batch {i//batch_size + 1}/{(len(pmid_list)-1)//batch_size + 1}...", flush=True)
            batch = pmid_list[i:i + batch_size]
            placeholders = ','.join(['?' for _ in batch])

            # Get non-human genes
            non_human_genes = conn.execute(f"""
                SELECT DISTINCT gp.gene_id, g.symbol, g.tax_id, gp.pmid
                FROM gene_pubmed gp
                JOIN gene_info g ON gp.gene_id = g.gene_id
                WHERE gp.pmid IN ({placeholders})
                    AND g.tax_id != 9606
            """, batch).fetchall()

            for gene_id, symbol, tax_id, pmid in non_human_genes:
                # Find human ortholog
                human_orthologs = conn.execute("""
                    SELECT o.gene_id, h.symbol, h.name
                    FROM gene_orthologs o
                    JOIN gene_info h ON o.gene_id = h.gene_id AND o.tax_id = h.tax_id
                    WHERE o.other_gene_id = ?
                        AND o.other_tax_id = ?
                        AND o.tax_id = 9606
                        AND o.relationship = 'Ortholog'
                    LIMIT 1
                """, (gene_id, tax_id)).fetchone()

                if human_orthologs:
                    human_gene_id, human_symbol, human_name = human_orthologs

                    if human_gene_id not in gene_data:
                        # Get total papers for this gene
                        total_papers = conn.execute(
                            "SELECT COUNT(DISTINCT pmid) FROM gene_pubmed WHERE gene_id = ?",
                            (human_gene_id,)
                        ).fetchone()[0]

                        gene_data[human_gene_id] = {
                            'entity_type': 'gene',
                            'symbol': human_symbol,
                            'name': human_name,
                            'total_papers': total_papers or 1,
                            'pmids': set(),
                            'pmids_human': set(),
                            'pmids_ortholog': set()
                        }
                        ortholog_count += 1

                    gene_data[human_gene_id]['pmids'].add(pmid)
                    gene_data[human_gene_id]['pmids_ortholog'].add(pmid)

        print(f"      Mapped to {ortholog_count} additional human genes via orthologs", flush=True)

    # Calculate relevance scores and filter
    filtered_genes = {}
    for gid, data in gene_data.items():
        query_papers = len(data['pmids'])
        total_papers = data['total_papers']
        relevance = query_papers / total_papers if total_papers > 0 else 0.0

        # Apply filters: minimum papers AND minimum relevance
        if query_papers >= min_papers and relevance >= min_relevance:
            data['relevance_score'] = relevance
            filtered_genes[gid] = data

    # Sort by relevance (descending), then by query papers (descending)
    sorted_genes = sorted(filtered_genes.items(),
                         key=lambda x: (x[1]['relevance_score'], len(x[1]['pmids'])),
                         reverse=True)

    # Apply top-N limit if specified
    if top_n is not None and len(sorted_genes) > top_n:
        sorted_genes = sorted_genes[:top_n]
        print(f"      Limited to top {top_n} genes by relevance")

    gene_data = dict(sorted_genes)

    print(f"      Found {len(gene_data)} genes (>= {min_papers} papers, >= {min_relevance:.1%} relevance)")

    conn.close()
    return gene_data


def get_cells_for_pmids(pmids: Set[int], min_papers: int, min_relevance: float = 0.0, top_n: int = None) -> Dict[str, Dict[str, Any]]:
    """Get cell types associated with PMIDs, with at least min_papers and min_relevance

    Args:
        pmids: Set of PMIDs for the query
        min_papers: Minimum absolute number of papers
        min_relevance: Minimum relevance score (query_papers / total_papers)
        top_n: Optional - limit to top N cells by relevance
    """
    conn = sqlite3.connect(f'file:{CELL_DB_PATH}?mode=ro&immutable=1', uri=True)

    print("    Getting cell types...", flush=True)
    cell_data = {}

    pmid_list = list(pmids)
    batch_size = 5000

    for i in range(0, len(pmid_list), batch_size):
        print(f"      Processing batch {i//batch_size + 1}/{(len(pmid_list)-1)//batch_size + 1}...", flush=True)
        batch = pmid_list[i:i + batch_size]
        placeholders = ','.join(['?' for _ in batch])

        results = conn.execute(f"""
            SELECT cp.cell_id, ci.cl_label, ci.mesh_name, ci.total_papers, cp.pmid
            FROM cell_pubmed cp
            JOIN cell_info ci ON cp.cell_id = ci.cell_id
            WHERE cp.pmid IN ({placeholders})
        """, batch).fetchall()

        for cell_id, cl_label, mesh_name, total_papers, pmid in results:
            if cell_id not in cell_data:
                cell_data[cell_id] = {
                    'entity_type': 'cell',
                    'symbol': cell_id,
                    'name': cl_label or mesh_name,
                    'total_papers': total_papers or 1,  # Avoid division by zero
                    'pmids': set()
                }
            cell_data[cell_id]['pmids'].add(pmid)

    # Calculate relevance scores and filter
    filtered_cells = {}
    for cid, data in cell_data.items():
        query_papers = len(data['pmids'])
        total_papers = data['total_papers']
        relevance = query_papers / total_papers if total_papers > 0 else 0.0

        # Apply filters: minimum papers AND minimum relevance
        if query_papers >= min_papers and relevance >= min_relevance:
            data['relevance_score'] = relevance
            filtered_cells[cid] = data

    # Sort by relevance (descending), then by query papers (descending)
    sorted_cells = sorted(filtered_cells.items(),
                         key=lambda x: (x[1]['relevance_score'], len(x[1]['pmids'])),
                         reverse=True)

    # Apply top-N limit if specified
    if top_n is not None and len(sorted_cells) > top_n:
        sorted_cells = sorted_cells[:top_n]
        print(f"      Limited to top {top_n} cells by relevance")

    cell_data = dict(sorted_cells)

    print(f"      Found {len(cell_data)} cell types (>= {min_papers} papers, >= {min_relevance:.1%} relevance)")

    conn.close()
    return cell_data


def get_drugs_for_pmids(pmids: Set[int], min_papers: int, min_relevance: float = 0.0, top_n: int = None) -> Dict[str, Dict[str, Any]]:
    """Get drugs associated with PMIDs, with at least min_papers and min_relevance

    Args:
        pmids: Set of PMIDs for the query
        min_papers: Minimum absolute number of papers
        min_relevance: Minimum relevance score (query_papers / total_papers)
        top_n: Optional - limit to top N drugs by relevance
    """
    conn = sqlite3.connect(f'file:{DRUG_DB_PATH}?mode=ro&immutable=1', uri=True)

    print("    Getting drugs...", flush=True)
    drug_data = {}

    pmid_list = list(pmids)
    batch_size = 5000

    for i in range(0, len(pmid_list), batch_size):
        print(f"      Processing batch {i//batch_size + 1}/{(len(pmid_list)-1)//batch_size + 1}...", flush=True)
        batch = pmid_list[i:i + batch_size]
        placeholders = ','.join(['?' for _ in batch])

        results = conn.execute(f"""
            SELECT dp.drug_id, di.drug_name, di.target_genes, di.total_papers, dp.pmid
            FROM drug_pubmed dp
            JOIN drug_info di ON dp.drug_id = di.drug_id
            WHERE dp.pmid IN ({placeholders})
        """, batch).fetchall()

        for drug_id, drug_name, target_genes, total_papers, pmid in results:
            if drug_id not in drug_data:
                drug_data[drug_id] = {
                    'entity_type': 'drug',
                    'symbol': drug_id,
                    'name': drug_name,
                    'target_genes': target_genes or '',
                    'total_papers': total_papers or 1,  # Avoid division by zero
                    'pmids': set()
                }
            drug_data[drug_id]['pmids'].add(pmid)

    # Calculate relevance scores and filter
    filtered_drugs = {}
    for did, data in drug_data.items():
        query_papers = len(data['pmids'])
        total_papers = data['total_papers']
        relevance = query_papers / total_papers if total_papers > 0 else 0.0

        # Apply filters: minimum papers AND minimum relevance
        if query_papers >= min_papers and relevance >= min_relevance:
            data['relevance_score'] = relevance
            filtered_drugs[did] = data

    # Sort by relevance (descending), then by query papers (descending)
    sorted_drugs = sorted(filtered_drugs.items(),
                         key=lambda x: (x[1]['relevance_score'], len(x[1]['pmids'])),
                         reverse=True)

    # Apply top-N limit if specified
    if top_n is not None and len(sorted_drugs) > top_n:
        sorted_drugs = sorted_drugs[:top_n]
        print(f"      Limited to top {top_n} drugs by relevance")

    drug_data = dict(sorted_drugs)

    print(f"      Found {len(drug_data)} drugs (>= {min_papers} papers, >= {min_relevance:.1%} relevance)")

    conn.close()
    return drug_data


def build_cooccurrence_network(all_entities: Dict[str, Dict[str, Any]],
                                min_shared_papers: int) -> List[Tuple[str, str, Set[int], str, str]]:
    """
    Build network edges based on shared papers across all entity types.

    Returns: List of (entity1_id, entity2_id, shared_pmids, type1, type2)
    """
    edges = []
    entity_list = list(all_entities.keys())

    print(f"    Building edges from {len(entity_list)} entities...")

    for i in range(len(entity_list)):
        for j in range(i + 1, len(entity_list)):
            entity1_id = entity_list[i]
            entity2_id = entity_list[j]

            pmids1 = all_entities[entity1_id]['pmids']
            pmids2 = all_entities[entity2_id]['pmids']

            shared = pmids1 & pmids2

            if len(shared) >= min_shared_papers:
                type1 = all_entities[entity1_id]['entity_type']
                type2 = all_entities[entity2_id]['entity_type']
                edges.append((entity1_id, entity2_id, shared, type1, type2))

    return edges


def save_network_data(output_dir: Path, all_entities: Dict[str, Dict[str, Any]],
                      edges: List[Tuple[str, str, Set[int], str, str]],
                      mesh_term: str, year_start: int, year_end: int,
                      entity_types: List[str], organism: str = 'map_to_human'):
    """Save multi-entity network data to JSON and CSV files"""

    def relevance_to_color(relevance: float) -> str:
        """Convert relevance score to hex color (green gradient)

        Low relevance (0.02): Light green #90EE90
        Medium relevance (0.10): Medium green #32CD32
        High relevance (0.50+): Dark green #006400
        """
        # Clamp relevance between 0.02 and 0.50 for color mapping
        clamped = max(0.02, min(0.50, relevance))
        # Normalize to 0-1 range
        normalized = (clamped - 0.02) / (0.50 - 0.02)

        # Interpolate from light green to dark green
        # Light green: RGB(144, 238, 144)
        # Dark green: RGB(0, 100, 0)
        r = int(144 * (1 - normalized))
        g = int(238 - 138 * normalized)
        b = int(144 * (1 - normalized))

        return f'#{r:02x}{g:02x}{b:02x}'

    # Prepare node data
    nodes = []
    for entity_id, data in all_entities.items():
        pmids_list = list(data['pmids'])
        relevance = data.get('relevance_score', 0.0)

        node = {
            'entity_id': entity_id,
            'entity_type': data['entity_type'],
            'symbol': data['symbol'],
            'name': data['name'],
            'pmids': pmids_list,
            'paper_count': len(pmids_list),
            'total_papers': data.get('total_papers', 0),
            'relevance_score': round(relevance, 4),
            'color': relevance_to_color(relevance)
        }

        # Add entity-specific fields
        if data['entity_type'] == 'gene':
            # Add ortholog tracking for genes
            human_pmids = list(data.get('pmids_human', set()))
            ortholog_pmids = list(data.get('pmids_ortholog', set()))
            node['human_pmids'] = human_pmids
            node['ortholog_pmids'] = ortholog_pmids
            node['human_count'] = len(human_pmids)
            node['ortholog_count'] = len(ortholog_pmids)

        if data['entity_type'] == 'drug' and 'target_genes' in data:
            node['target_genes'] = data['target_genes']

        nodes.append(node)

    # Sort nodes by relevance score (descending), then by paper count
    nodes.sort(key=lambda x: (-x['relevance_score'], -x['paper_count']))

    # Prepare edge data
    edge_list = []
    for entity1, entity2, shared_pmids, type1, type2 in edges:
        edge_list.append({
            'entity1': entity1,
            'entity1_type': type1,
            'entity1_symbol': all_entities[entity1]['symbol'],
            'entity2': entity2,
            'entity2_type': type2,
            'entity2_symbol': all_entities[entity2]['symbol'],
            'shared_pmids': list(shared_pmids),
            'weight': len(shared_pmids)
        })

    # Sort edges by weight
    edge_list.sort(key=lambda x: -x['weight'])

    # Count entity types
    entity_type_counts = defaultdict(int)
    for node in nodes:
        entity_type_counts[node['entity_type']] += 1

    # Create network data structure
    network_data = {
        "metadata": {
            "mesh_term": mesh_term,
            "year_start": year_start if year_start is not None else "all",
            "year_end": year_end if year_end is not None else "all",
            "entity_types": entity_types,
            "organism_mode": organism,
            "num_entities": len(all_entities),
            "num_genes": entity_type_counts.get('gene', 0),
            "num_cells": entity_type_counts.get('cell', 0),
            "num_drugs": entity_type_counts.get('drug', 0),
            "num_edges": len(edges)
        },
        "nodes": nodes,
        "edges": edge_list
    }

    # Save JSON
    output_file = output_dir / "network_data.json"
    with open(output_file, 'w') as f:
        json.dump(network_data, f, indent=2)
    print(f"  Saved network data: {output_file}")

    # Save nodes CSV
    nodes_csv = output_dir / "nodes.csv"
    with open(nodes_csv, 'w', newline='') as csvfile:
        fieldnames = ['entity_id', 'entity_type', 'symbol', 'name', 'paper_count',
                     'total_papers', 'relevance_score', 'color', 'human_count', 'ortholog_count', 'target_genes']
        writer = csv.DictWriter(csvfile, fieldnames=fieldnames)
        writer.writeheader()
        for node in nodes:
            writer.writerow({
                'entity_id': node['entity_id'],
                'entity_type': node['entity_type'],
                'symbol': node['symbol'],
                'name': node['name'],
                'paper_count': node['paper_count'],
                'total_papers': node['total_papers'],
                'relevance_score': node['relevance_score'],
                'color': node['color'],
                'human_count': node.get('human_count', ''),
                'ortholog_count': node.get('ortholog_count', ''),
                'target_genes': node.get('target_genes', '')
            })
    print(f"  Saved nodes CSV: {nodes_csv}")

    # Save edges CSV
    edges_csv = output_dir / "edges.csv"
    with open(edges_csv, 'w', newline='') as csvfile:
        fieldnames = ['entity1_id', 'entity1_type', 'entity1_symbol',
                     'entity2_id', 'entity2_type', 'entity2_symbol', 'shared_papers']
        writer = csv.DictWriter(csvfile, fieldnames=fieldnames)
        writer.writeheader()
        for edge in edge_list:
            writer.writerow({
                'entity1_id': edge['entity1'],
                'entity1_type': edge['entity1_type'],
                'entity1_symbol': edge['entity1_symbol'],
                'entity2_id': edge['entity2'],
                'entity2_type': edge['entity2_type'],
                'entity2_symbol': edge['entity2_symbol'],
                'shared_papers': edge['weight']
            })
    print(f"  Saved edges CSV: {edges_csv}")


def main():
    parser = argparse.ArgumentParser(
        description="Build multi-entity co-citation network (genes, cells, drugs) for a MeSH term"
    )
    parser.add_argument("--mesh", required=True, help="MeSH term (e.g., 'Psoriasis')")
    parser.add_argument("--year-start", type=int, default=None,
                       help="Start year (optional, uses all years if not specified)")
    parser.add_argument("--year-end", type=int, default=None,
                       help="End year (optional, uses all years if not specified)")
    parser.add_argument("--entity-types", nargs='+',
                       default=['gene', 'cell', 'drug'],
                       choices=['gene', 'cell', 'drug'],
                       help="Entity types to include (default: gene cell drug)")
    parser.add_argument("--min-papers-per-entity", type=int, default=5,
                       help="Minimum absolute papers per entity (default: 5)")
    parser.add_argument("--min-relevance-gene", type=float, default=0.02,
                       help="Minimum relevance score for genes (default: 0.02 = 2%%)")
    parser.add_argument("--min-relevance-cell", type=float, default=0.02,
                       help="Minimum relevance score for cells (default: 0.02 = 2%%)")
    parser.add_argument("--min-relevance-drug", type=float, default=0.02,
                       help="Minimum relevance score for drugs (default: 0.02 = 2%%)")
    parser.add_argument("--top-genes", type=int, default=None,
                       help="Optional: limit to top N genes by relevance")
    parser.add_argument("--top-cells", type=int, default=None,
                       help="Optional: limit to top N cells by relevance")
    parser.add_argument("--top-drugs", type=int, default=None,
                       help="Optional: limit to top N drugs by relevance")
    parser.add_argument("--min-papers-per-edge", type=int, default=3,
                       help="Minimum shared papers per edge (default: 3)")
    parser.add_argument("--organism", default="map_to_human",
                       choices=["human_only", "map_to_human"],
                       help="Gene organism mode: 'human_only' (only human genes) or 'map_to_human' (include non-human orthologs mapped to human genes) (default: map_to_human)")

    args = parser.parse_args()

    print("Building multi-entity co-citation network...", flush=True)
    print(f"  MeSH term: {args.mesh}", flush=True)
    if args.year_start is not None and args.year_end is not None:
        print(f"  Year range: {args.year_start}-{args.year_end}", flush=True)
    else:
        print(f"  Year range: All years", flush=True)
    print(f"  Entity types: {', '.join(args.entity_types)}", flush=True)
    if 'gene' in args.entity_types:
        print(f"  Gene organism mode: {args.organism}", flush=True)
    print(f"  Min papers/entity: {args.min_papers_per_entity}", flush=True)
    print(f"  Min papers/edge: {args.min_papers_per_edge}", flush=True)
    print(flush=True)

    # Validate MeSH term exists
    print("Validating MeSH term...", flush=True)
    if not validate_mesh_term(args.mesh):
        print(f"\n✗ Error: MeSH term '{args.mesh}' not found in database")

        # Try to find similar terms
        similar_terms = get_similar_mesh_terms(args.mesh, limit=10)
        if similar_terms:
            print(f"\nDid you mean one of these?")
            for term in similar_terms:
                print(f"  - {term}")
        else:
            print(f"\nNo similar MeSH terms found. Please check the exact MeSH term spelling.")

        sys.exit(1)

    print(f"  ✓ MeSH term validated")

    # Get PMIDs for MeSH term
    print("\nStep 1: Getting PMIDs for MeSH term...", flush=True)
    pmids = get_pmids_for_mesh(args.mesh, args.year_start, args.year_end)
    print(f"  Found {len(pmids):,} papers")

    if len(pmids) == 0:
        print("\n✗ Error: No papers found for this MeSH term and year range")
        sys.exit(1)

    # Get entities
    print("\nStep 2: Getting entities...", flush=True)
    all_entities = {}

    if 'gene' in args.entity_types:
        gene_data = get_genes_for_pmids(pmids, args.min_papers_per_entity,
                                        args.min_relevance_gene, args.top_genes, args.organism)
        all_entities.update(gene_data)

    if 'cell' in args.entity_types:
        cell_data = get_cells_for_pmids(pmids, args.min_papers_per_entity,
                                        args.min_relevance_cell, args.top_cells)
        all_entities.update(cell_data)

    if 'drug' in args.entity_types:
        drug_data = get_drugs_for_pmids(pmids, args.min_papers_per_entity,
                                        args.min_relevance_drug, args.top_drugs)
        all_entities.update(drug_data)

    print(f"  Total entities: {len(all_entities):,}")

    if len(all_entities) == 0:
        print(f"\n✗ Error: No entities found with filters applied")
        sys.exit(1)

    # Build network
    print("\nStep 3: Building co-occurrence network...", flush=True)
    edges = build_cooccurrence_network(all_entities, args.min_papers_per_edge)
    print(f"  Created {len(edges):,} edges")

    # Create output directory
    clean_mesh = args.mesh.replace(' ', '_').replace('/', '_')
    if args.year_start is not None and args.year_end is not None:
        dir_name = f"{clean_mesh}_{args.year_start}_{args.year_end}_multi_entity"
    else:
        dir_name = f"{clean_mesh}_all_years_multi_entity"
    output_dir = RESULTS_DIR / dir_name
    output_dir.mkdir(exist_ok=True, parents=True)

    # Save network data
    print("\nStep 4: Saving network data...", flush=True)
    save_network_data(output_dir, all_entities, edges, args.mesh,
                     args.year_start, args.year_end, args.entity_types, args.organism)

    print(f"\n✓ Network saved to: {output_dir}")
    print("\nSummary:")
    print(f"  Entities: {len(all_entities):,}")
    if 'gene' in args.entity_types:
        num_genes = sum(1 for e in all_entities.values() if e['entity_type'] == 'gene')
        print(f"    Genes: {num_genes:,}")
    if 'cell' in args.entity_types:
        num_cells = sum(1 for e in all_entities.values() if e['entity_type'] == 'cell')
        print(f"    Cells: {num_cells:,}")
    if 'drug' in args.entity_types:
        num_drugs = sum(1 for e in all_entities.values() if e['entity_type'] == 'drug')
        print(f"    Drugs: {num_drugs:,}")
    print(f"  Edges: {len(edges):,}")


if __name__ == "__main__":
    main()
