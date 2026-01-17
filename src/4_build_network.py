#!/usr/bin/env python3
"""
Build gene co-citation network for a given MeSH term with filtering options.

Usage:
    python 4_build_network.py --mesh "Chordoma" --year-start 2014 --year-end 2024 --organism human_only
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
from typing import Dict, Set, List, Tuple
from utils import (
    DATA_DIR, MESH_PUBMED_DB, GENE_PUBMED_DB, RESULTS_DIR, SCRATCH_DIR,
    get_db_connection, TAX_IDS, create_result_directory
)

# Set temp directory for SQLite
os.environ['TMPDIR'] = str(SCRATCH_DIR)
tempfile.tempdir = str(SCRATCH_DIR)
SCRATCH_DIR.mkdir(exist_ok=True)

# Database paths - use the actual locations in /data
MESH_DB_PATH = Path('/data/mesh_gene_db_Dec2023/mesh_pubmed.db')
GENE_DB_PATH = Path('/data/mesh_gene_db_Dec2023/gene_pubmed.db')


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
    # Use read-only immutable connection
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


def get_genes_for_pmids_human_only(pmids: Set[int]) -> Dict[int, Set[int]]:
    """Get gene->pmid mapping for human genes only"""
    conn = get_db_connection(GENE_PUBMED_DB)
    cursor = conn.cursor()

    gene_pmids = defaultdict(set)

    # Query in batches
    pmid_list = list(pmids)
    batch_size = 1000

    for i in range(0, len(pmid_list), batch_size):
        batch = pmid_list[i:i + batch_size]
        placeholders = ','.join(['?' for _ in batch])

        query = f"""
            SELECT gene_id, pmid
            FROM gene_pubmed
            WHERE pmid IN ({placeholders})
              AND tax_id = 9606
        """

        cursor.execute(query, batch)
        for gene_id, pmid in cursor.fetchall():
            gene_pmids[gene_id].add(pmid)

    conn.close()
    return dict(gene_pmids)


def get_genes_for_pmids_with_orthologs(pmids: Set[int]) -> Dict[int, Dict[str, Set[int]]]:
    """
    Get gene->pmid mapping with ortholog tracking.
    Returns: {gene_id: {'pmids_human': set(), 'pmids_ortholog': set(), 'symbol': str, 'name': str}}
    """
    # Open database in read-only immutable mode
    conn = sqlite3.connect(f'file:{GENE_DB_PATH}?mode=ro&immutable=1', uri=True)

    pmid_str = ','.join(map(str, pmids))

    # Step 1: Get human genes directly
    print("    Getting direct human genes...")
    direct_genes = conn.execute(f"""
        SELECT g.gene_id, g.symbol, g.name, gp.pmid
        FROM gene_pubmed gp
        JOIN gene_info g ON gp.gene_id = g.gene_id
        WHERE gp.pmid IN ({pmid_str})
            AND g.tax_id = 9606
    """).fetchall()

    gene_data = {}
    for gene_id, symbol, name, pmid in direct_genes:
        if gene_id not in gene_data:
            gene_data[gene_id] = {
                'symbol': symbol,
                'name': name,
                'pmids_human': set(),
                'pmids_ortholog': set()
            }
        gene_data[gene_id]['pmids_human'].add(pmid)

    print(f"      Found {len(gene_data)} human genes")

    # Step 2: Get non-human genes and map to human orthologs
    print("    Getting non-human genes and mapping to human orthologs...")
    non_human_genes = conn.execute(f"""
        SELECT DISTINCT gp.gene_id, g.symbol, g.tax_id, gp.pmid
        FROM gene_pubmed gp
        JOIN gene_info g ON gp.gene_id = g.gene_id
        WHERE gp.pmid IN ({pmid_str})
            AND g.tax_id != 9606
    """).fetchall()

    print(f"      Found {len(non_human_genes)} non-human gene-paper associations")

    ortholog_count = 0
    for gene_id, symbol, tax_id, pmid in non_human_genes:
        # Find human ortholog (table has human -> other species)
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
                gene_data[human_gene_id] = {
                    'symbol': human_symbol,
                    'name': human_name,
                    'pmids_human': set(),
                    'pmids_ortholog': set()
                }
                ortholog_count += 1

            gene_data[human_gene_id]['pmids_ortholog'].add(pmid)

    print(f"      Mapped to {ortholog_count} additional human genes via orthologs")

    conn.close()
    return gene_data


def filter_genes_by_paper_count(gene_data: Dict[int, Dict], min_papers: int) -> Dict[int, Dict]:
    """Filter genes by minimum total paper count"""
    filtered = {}
    for gene_id, data in gene_data.items():
        total_pmids = len(data['pmids_human'] | data['pmids_ortholog'])
        if total_pmids >= min_papers:
            filtered[gene_id] = data
    return filtered


def build_cooccurrence_network(gene_data: Dict[int, Dict],
                                min_shared_papers: int) -> List[Tuple[int, int, Set[int]]]:
    """Build network edges based on shared papers"""
    edges = []
    gene_list = list(gene_data.keys())

    for i in range(len(gene_list)):
        for j in range(i + 1, len(gene_list)):
            gene1 = gene_list[i]
            gene2 = gene_list[j]

            # Get total PMIDs for each gene
            pmids1 = gene_data[gene1]['pmids_human'] | gene_data[gene1]['pmids_ortholog']
            pmids2 = gene_data[gene2]['pmids_human'] | gene_data[gene2]['pmids_ortholog']

            shared = pmids1 & pmids2

            if len(shared) >= min_shared_papers:
                edges.append((gene1, gene2, shared))

    return edges


def save_network_data(output_dir: Path, gene_data: Dict[int, Dict],
                      edges: List[Tuple[int, int, Set[int]]],
                      mesh_term: str, year_start: int, year_end: int,
                      organism_mode: str):
    """Save network data to JSON file and CSV files"""

    # Prepare node data
    nodes = []
    for gene_id, data in gene_data.items():
        total_pmids = list(data['pmids_human'] | data['pmids_ortholog'])
        human_pmids = list(data['pmids_human'])
        ortholog_pmids = list(data['pmids_ortholog'])

        nodes.append({
            'gene_id': gene_id,
            'symbol': data['symbol'],
            'name': data['name'],
            'total_pmids': total_pmids,
            'human_pmids': human_pmids,
            'ortholog_pmids': ortholog_pmids,
            'total_count': len(total_pmids),
            'human_count': len(human_pmids),
            'ortholog_count': len(ortholog_pmids)
        })

    # Sort nodes by total count
    nodes.sort(key=lambda x: (-x['total_count'], x['symbol']))

    # Convert sets to lists for JSON serialization
    network_data = {
        "metadata": {
            "mesh_term": mesh_term,
            "year_start": year_start if year_start is not None else "all",
            "year_end": year_end if year_end is not None else "all",
            "organism_mode": organism_mode,
            "num_genes": len(gene_data),
            "num_edges": len(edges)
        },
        "nodes": nodes,
        "edges": [
            {
                "gene1": e[0],
                "gene2": e[1],
                "shared_pmids": list(e[2]),
                "weight": len(e[2])
            }
            for e in edges
        ]
    }

    # Save JSON
    output_file = output_dir / "network_data.json"
    with open(output_file, 'w') as f:
        json.dump(network_data, f, indent=2)
    print(f"  Saved network data: {output_file}")

    # Save nodes CSV
    nodes_csv = output_dir / "nodes.csv"
    with open(nodes_csv, 'w', newline='') as csvfile:
        fieldnames = ['gene_id', 'symbol', 'name', 'total_pmids', 'human_pmids', 'ortholog_pmids']
        writer = csv.DictWriter(csvfile, fieldnames=fieldnames)
        writer.writeheader()
        for node in nodes:
            writer.writerow({
                'gene_id': node['gene_id'],
                'symbol': node['symbol'],
                'name': node['name'],
                'total_pmids': node['total_count'],
                'human_pmids': node['human_count'],
                'ortholog_pmids': node['ortholog_count']
            })
    print(f"  Saved nodes CSV: {nodes_csv}")

    # Save edges CSV
    edges_csv = output_dir / "edges.csv"
    with open(edges_csv, 'w', newline='') as csvfile:
        fieldnames = ['gene1_id', 'gene1_symbol', 'gene2_id', 'gene2_symbol', 'shared_papers']
        writer = csv.DictWriter(csvfile, fieldnames=fieldnames)
        writer.writeheader()
        for gene1_id, gene2_id, shared_pmids in edges:
            writer.writerow({
                'gene1_id': gene1_id,
                'gene1_symbol': gene_data[gene1_id]['symbol'],
                'gene2_id': gene2_id,
                'gene2_symbol': gene_data[gene2_id]['symbol'],
                'shared_papers': len(shared_pmids)
            })
    print(f"  Saved edges CSV: {edges_csv}")


def main():
    parser = argparse.ArgumentParser(description="Build gene co-citation network")
    parser.add_argument("--mesh", required=True, help="MeSH term (e.g., 'Chordoma')")
    parser.add_argument("--year-start", type=int, default=None, help="Start year (optional, uses all years if not specified)")
    parser.add_argument("--year-end", type=int, default=None, help="End year (optional, uses all years if not specified)")
    parser.add_argument("--organism", default="map_to_human",
                        choices=["human_only", "map_to_human"],
                        help="Organism filtering mode (default: map_to_human)")
    parser.add_argument("--min-papers-per-gene", type=int, default=5,
                        help="Minimum papers per gene (default: 5)")
    parser.add_argument("--min-papers-per-edge", type=int, default=3,
                        help="Minimum shared papers per edge (default: 3)")

    args = parser.parse_args()

    print("Building gene co-citation network...")
    print(f"  MeSH term: {args.mesh}")
    if args.year_start is not None and args.year_end is not None:
        print(f"  Year range: {args.year_start}-{args.year_end}")
    else:
        print(f"  Year range: All years")
    print(f"  Organism mode: {args.organism}")
    print(f"  Min papers/gene: {args.min_papers_per_gene}")
    print(f"  Min papers/edge: {args.min_papers_per_edge}")
    print()

    # Validate MeSH term exists
    print("Validating MeSH term...")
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
    print("\nStep 1: Getting PMIDs for MeSH term...")
    pmids = get_pmids_for_mesh(args.mesh, args.year_start, args.year_end)
    print(f"  Found {len(pmids):,} papers")

    # Get genes
    print("Step 2: Getting genes...")
    if args.organism == "human_only":
        # For human_only mode, we need to adapt the old function to return the new format
        gene_pmids_old = get_genes_for_pmids_human_only(pmids)

        # Convert to new format
        conn = sqlite3.connect(f'file:{GENE_DB_PATH}?mode=ro&immutable=1', uri=True)
        gene_data = {}
        for gene_id, pmid_set in gene_pmids_old.items():
            result = conn.execute(
                "SELECT symbol, name FROM gene_info WHERE gene_id = ?",
                (gene_id,)
            ).fetchone()
            if result:
                symbol, name = result
                gene_data[gene_id] = {
                    'symbol': symbol,
                    'name': name,
                    'pmids_human': pmid_set,
                    'pmids_ortholog': set()
                }
        conn.close()
    else:
        gene_data = get_genes_for_pmids_with_orthologs(pmids)

    print(f"  Found {len(gene_data):,} genes")

    # Filter by paper count
    print("Step 3: Filtering genes by paper count...")
    gene_data = filter_genes_by_paper_count(gene_data, args.min_papers_per_gene)
    print(f"  After filtering: {len(gene_data):,} genes")

    # Build network
    print("Step 4: Building co-occurrence network...")
    edges = build_cooccurrence_network(gene_data, args.min_papers_per_edge)
    print(f"  Created {len(edges):,} edges")

    # Create output directory
    year_start_str = args.year_start if args.year_start is not None else "all"
    year_end_str = args.year_end if args.year_end is not None else "all"

    # Create directory name
    clean_mesh = args.mesh.replace(' ', '_').replace('/', '_')
    if args.year_start is not None and args.year_end is not None:
        dir_name = f"{clean_mesh}_{args.year_start}_{args.year_end}_{args.organism}"
    else:
        dir_name = f"{clean_mesh}_all_years_{args.organism}"
    output_dir = RESULTS_DIR / dir_name
    output_dir.mkdir(exist_ok=True, parents=True)

    # Save network data
    print("Step 5: Saving network data...")
    save_network_data(output_dir, gene_data, edges, args.mesh,
                     args.year_start, args.year_end, args.organism)

    print(f"\nNetwork saved to: {output_dir}")


if __name__ == "__main__":
    main()
