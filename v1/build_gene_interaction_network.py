#!/usr/bin/env python3
"""
Build gene interaction network starting from a single gene using PubMed co-citations.

This script:
1. Takes a starting gene (e.g., IL17A)
2. Finds all PMIDs associated with that gene
3. Finds all other genes co-cited in those papers
4. Builds a co-citation network based on shared PMIDs

Usage:
    python build_gene_interaction_network.py --gene IL17A --year-start 2014 --year-end 2024 --organism map_to_human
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
from typing import Dict, Set, List, Tuple, Optional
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


def get_gene_id_from_symbol(gene_symbol: str) -> Optional[int]:
    """Get gene ID from gene symbol (searches human genes first)"""
    conn = sqlite3.connect(f'file:{GENE_DB_PATH}?mode=ro&immutable=1', uri=True)

    # Try exact match for human first
    result = conn.execute(
        "SELECT gene_id FROM gene_info WHERE symbol = ? AND tax_id = 9606",
        (gene_symbol,)
    ).fetchone()

    if result:
        conn.close()
        return result[0]

    # Try case-insensitive match for human
    result = conn.execute(
        "SELECT gene_id FROM gene_info WHERE LOWER(symbol) = LOWER(?) AND tax_id = 9606",
        (gene_symbol,)
    ).fetchone()

    conn.close()
    return result[0] if result else None


def get_gene_info(gene_id: int) -> Optional[Tuple[str, str, int]]:
    """Get gene symbol, name, and tax_id for a gene ID"""
    conn = sqlite3.connect(f'file:{GENE_DB_PATH}?mode=ro&immutable=1', uri=True)

    result = conn.execute(
        "SELECT symbol, name, tax_id FROM gene_info WHERE gene_id = ?",
        (gene_id,)
    ).fetchone()

    conn.close()
    return result if result else None


def get_similar_gene_symbols(gene_symbol: str, limit: int = 10) -> list:
    """Find similar gene symbols for suggestions"""
    conn = sqlite3.connect(f'file:{GENE_DB_PATH}?mode=ro&immutable=1', uri=True)

    # Try case-insensitive partial match for human genes
    similar = conn.execute(
        """SELECT DISTINCT symbol, name FROM gene_info
           WHERE LOWER(symbol) LIKE ? AND tax_id = 9606
           LIMIT ?""",
        (f'%{gene_symbol.lower()}%', limit)
    ).fetchall()

    conn.close()
    return similar


def get_pmids_for_gene(gene_id: int, year_start: int = None, year_end: int = None) -> Set[int]:
    """Get all PMIDs for a gene within date range (or all years if not specified)"""
    conn = sqlite3.connect(f'file:{GENE_DB_PATH}?mode=ro&immutable=1', uri=True)

    if year_start is None or year_end is None:
        # No year filter - get all PMIDs for this gene
        query = """
            SELECT DISTINCT pmid
            FROM gene_pubmed
            WHERE gene_id = ?
        """
        cursor = conn.execute(query, (gene_id,))
    else:
        # Filter by year range - need to join with mesh_pubmed database for year info
        conn.close()

        # Open mesh database for year filtering
        mesh_conn = sqlite3.connect(f'file:{MESH_DB_PATH}?mode=ro&immutable=1', uri=True)
        gene_conn = sqlite3.connect(f'file:{GENE_DB_PATH}?mode=ro&immutable=1', uri=True)

        # Get all PMIDs for the gene
        all_pmids = gene_conn.execute(
            "SELECT DISTINCT pmid FROM gene_pubmed WHERE gene_id = ?",
            (gene_id,)
        ).fetchall()
        all_pmids = {row[0] for row in all_pmids}

        # Filter by year from mesh database
        pmids = set()
        if all_pmids:
            pmid_str = ','.join(map(str, all_pmids))
            year_filtered = mesh_conn.execute(f"""
                SELECT DISTINCT pmid
                FROM pubmed_articles
                WHERE pmid IN ({pmid_str})
                  AND year >= ?
                  AND year <= ?
            """, (year_start, year_end)).fetchall()
            pmids = {row[0] for row in year_filtered}

        mesh_conn.close()
        gene_conn.close()
        return pmids

    pmids = {row[0] for row in cursor.fetchall()}
    conn.close()
    return pmids


def get_genes_for_pmids_with_orthologs(pmids: Set[int], exclude_gene_id: int = None) -> Dict[int, Dict[str, Set[int]]]:
    """
    Get gene->pmid mapping with ortholog tracking.
    Returns: {gene_id: {'pmids_human': set(), 'pmids_ortholog': set(), 'symbol': str, 'name': str}}
    Optionally excludes a specific gene ID (the starting gene).
    """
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
        # Skip the starting gene if specified
        if exclude_gene_id and gene_id == exclude_gene_id:
            continue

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

            # Skip the starting gene if specified
            if exclude_gene_id and human_gene_id == exclude_gene_id:
                continue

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


def get_genes_for_pmids_human_only(pmids: Set[int], exclude_gene_id: int = None) -> Dict[int, Dict[str, Set[int]]]:
    """Get gene->pmid mapping for human genes only"""
    conn = sqlite3.connect(f'file:{GENE_DB_PATH}?mode=ro&immutable=1', uri=True)

    pmid_str = ','.join(map(str, pmids))

    direct_genes = conn.execute(f"""
        SELECT g.gene_id, g.symbol, g.name, gp.pmid
        FROM gene_pubmed gp
        JOIN gene_info g ON gp.gene_id = g.gene_id
        WHERE gp.pmid IN ({pmid_str})
            AND g.tax_id = 9606
    """).fetchall()

    gene_data = {}
    for gene_id, symbol, name, pmid in direct_genes:
        # Skip the starting gene if specified
        if exclude_gene_id and gene_id == exclude_gene_id:
            continue

        if gene_id not in gene_data:
            gene_data[gene_id] = {
                'symbol': symbol,
                'name': name,
                'pmids_human': set(),
                'pmids_ortholog': set()
            }
        gene_data[gene_id]['pmids_human'].add(pmid)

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
                      starting_gene: str, starting_gene_id: int,
                      year_start: int, year_end: int,
                      organism_mode: str, num_seed_papers: int):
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
            "starting_gene": starting_gene,
            "starting_gene_id": starting_gene_id,
            "num_seed_papers": num_seed_papers,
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
    parser = argparse.ArgumentParser(description="Build gene interaction network from a starting gene")
    parser.add_argument("--gene", required=True, help="Starting gene symbol (e.g., 'IL17A')")
    parser.add_argument("--year-start", type=int, default=None, help="Start year (optional, uses all years if not specified)")
    parser.add_argument("--year-end", type=int, default=None, help="End year (optional, uses all years if not specified)")
    parser.add_argument("--organism", default="map_to_human",
                        choices=["human_only", "map_to_human"],
                        help="Organism filtering mode (default: map_to_human)")
    parser.add_argument("--min-papers-per-gene", type=int, default=5,
                        help="Minimum papers per gene (default: 5)")
    parser.add_argument("--min-papers-per-edge", type=int, default=3,
                        help="Minimum shared papers per edge (default: 3)")
    parser.add_argument("--exclude-seed", action="store_true",
                        help="Exclude the starting gene from the network (default: False, gene is included)")

    args = parser.parse_args()

    print("Building gene interaction network...")
    print(f"  Starting gene: {args.gene}")
    if args.year_start is not None and args.year_end is not None:
        print(f"  Year range: {args.year_start}-{args.year_end}")
    else:
        print(f"  Year range: All years")
    print(f"  Organism mode: {args.organism}")
    print(f"  Min papers/gene: {args.min_papers_per_gene}")
    print(f"  Min papers/edge: {args.min_papers_per_edge}")
    print(f"  Exclude seed gene: {args.exclude_seed}")
    print()

    # Get gene ID from symbol
    print("Looking up gene ID...")
    gene_id = get_gene_id_from_symbol(args.gene)

    if gene_id is None:
        print(f"\n✗ Error: Gene symbol '{args.gene}' not found in human genes")

        # Try to find similar symbols
        similar_genes = get_similar_gene_symbols(args.gene, limit=10)
        if similar_genes:
            print(f"\nDid you mean one of these?")
            for symbol, name in similar_genes:
                print(f"  - {symbol}: {name}")
        else:
            print(f"\nNo similar gene symbols found. Please check the exact gene symbol.")

        sys.exit(1)

    # Get gene info
    gene_info = get_gene_info(gene_id)
    if gene_info:
        symbol, name, tax_id = gene_info
        print(f"  ✓ Found gene: {symbol} (ID: {gene_id})")
        print(f"    Name: {name}")
        print(f"    Tax ID: {tax_id}")

    # Get PMIDs for starting gene
    print("\nStep 1: Getting PMIDs for starting gene...")
    pmids = get_pmids_for_gene(gene_id, args.year_start, args.year_end)
    print(f"  Found {len(pmids):,} papers")

    if len(pmids) == 0:
        print(f"\n✗ Error: No papers found for gene '{args.gene}'")
        sys.exit(1)

    # Get genes co-cited in those papers
    print("Step 2: Getting genes co-cited in these papers...")
    exclude_gene = gene_id if args.exclude_seed else None

    if args.organism == "human_only":
        gene_data = get_genes_for_pmids_human_only(pmids, exclude_gene_id=exclude_gene)
    else:
        gene_data = get_genes_for_pmids_with_orthologs(pmids, exclude_gene_id=exclude_gene)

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
    if args.year_start is not None and args.year_end is not None:
        dir_name = f"gene_{args.gene}_{args.year_start}_{args.year_end}_{args.organism}"
    else:
        dir_name = f"gene_{args.gene}_all_years_{args.organism}"
    output_dir = RESULTS_DIR / dir_name
    output_dir.mkdir(exist_ok=True, parents=True)

    # Save network data
    print("Step 5: Saving network data...")
    save_network_data(output_dir, gene_data, edges, args.gene, gene_id,
                     args.year_start, args.year_end, args.organism, len(pmids))

    print(f"\nNetwork saved to: {output_dir}")


if __name__ == "__main__":
    main()
