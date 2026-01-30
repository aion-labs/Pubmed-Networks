#!/usr/bin/env python3
"""
Build cell_pubmed.db from MeSH-to-Cell Ontology mappings.

This script:
1. Reads MeSH_CL_Comparison_Report.csv (cell type mappings)
2. Queries mesh_pubmed_multi_entity.db for PMIDs associated with each cell MeSH term
3. Creates cell_pubmed.db with:
   - cell_pubmed table: (cell_id, pmid) pairs
   - cell_info table: cell metadata
"""
import sys
import csv
import sqlite3
from pathlib import Path
from collections import defaultdict
from utils import RESULTS_DIR, get_db_connection
from tqdm import tqdm


def load_cell_mappings(csv_path, exclude_generic=True):
    """Load MeSH to Cell Ontology mappings from CSV

    Args:
        csv_path: Path to MeSH_CL_Comparison_Report.csv
        exclude_generic: If True, exclude overly generic cell terms

    Returns:
        dict: {mesh_name: [(cl_id, cl_label, mesh_id, mesh_tree), ...]}
    """
    print(f"Loading cell mappings from {csv_path}...")

    # Generic terms to exclude (too broad, not informative)
    generic_terms = {
        'Cells, Cultured',
        'Cells',
        'Cell Line',
        'Cell-Free System'
    }

    mesh_to_cells = defaultdict(list)
    excluded_count = 0

    with open(csv_path) as f:
        reader = csv.DictReader(f)
        for row in reader:
            mesh_name = row['MeSH Name']

            # Skip generic terms
            if exclude_generic and mesh_name in generic_terms:
                excluded_count += 1
                continue

            cl_id = row['CL ID']
            cl_label = row['CL Label']
            mesh_id = row['MeSH ID']
            mesh_tree = row.get('MeSH Tree', '')  # May not exist in all rows

            mesh_to_cells[mesh_name].append({
                'cl_id': cl_id,
                'cl_label': cl_label,
                'mesh_id': mesh_id,
                'mesh_tree': mesh_tree
            })

    print(f"  Loaded {len(mesh_to_cells)} unique MeSH terms (excluded {excluded_count} generic terms)")
    print(f"  Mapping to {sum(len(v) for v in mesh_to_cells.values())} CL entries")

    if exclude_generic:
        print(f"  Excluded generic terms: {', '.join(sorted(generic_terms))}")

    return mesh_to_cells


def create_cell_database(db_path):
    """Create cell_pubmed.db with required tables"""
    print(f"\nCreating database: {db_path}")
    conn = get_db_connection(db_path)
    cursor = conn.cursor()

    # Table for cell-PMID associations
    cursor.execute("""
        CREATE TABLE IF NOT EXISTS cell_pubmed (
            cell_id TEXT,
            pmid INTEGER,
            PRIMARY KEY (cell_id, pmid)
        )
    """)

    # Table for cell metadata
    cursor.execute("""
        CREATE TABLE IF NOT EXISTS cell_info (
            cell_id TEXT PRIMARY KEY,
            cl_label TEXT,
            mesh_id TEXT,
            mesh_name TEXT,
            mesh_tree TEXT,
            total_papers INTEGER DEFAULT 0
        )
    """)

    # Create indexes
    cursor.execute("CREATE INDEX IF NOT EXISTS idx_cell_id ON cell_pubmed(cell_id)")
    cursor.execute("CREATE INDEX IF NOT EXISTS idx_cell_pmid ON cell_pubmed(pmid)")

    conn.commit()
    return conn


def build_cell_pubmed_database(mesh_pubmed_db, cell_mappings_csv, output_db, exclude_generic=True):
    """Build cell_pubmed.db from mesh_pubmed and cell mappings

    Args:
        mesh_pubmed_db: Path to mesh_pubmed_multi_entity.db
        cell_mappings_csv: Path to MeSH_CL_Comparison_Report.csv
        output_db: Path to output cell_pubmed.db
        exclude_generic: If True, exclude generic cell terms
    """
    print("="*70)
    print("Building cell_pubmed database")
    print("="*70)

    # Load cell mappings
    mesh_to_cells = load_cell_mappings(cell_mappings_csv, exclude_generic=exclude_generic)

    # Open mesh_pubmed database (read-only)
    print(f"\nOpening mesh_pubmed database: {mesh_pubmed_db}")
    mesh_conn = sqlite3.connect(f"file:{mesh_pubmed_db}?mode=ro&immutable=1", uri=True)
    mesh_cursor = mesh_conn.cursor()

    # Create cell database
    cell_conn = create_cell_database(output_db)
    cell_cursor = cell_conn.cursor()

    # Step 1: Count PMIDs per cell to calculate 99th percentile cutoff
    print("\nStep 1: Counting PMIDs per cell type to calculate 99th percentile cutoff...")
    cell_pmid_counts = {}  # {cl_id: pmid_count}

    for mesh_name, cell_entries in tqdm(mesh_to_cells.items(), desc="Counting PMIDs"):
        # Query mesh_pubmed for all PMIDs with this MeSH term
        mesh_cursor.execute("""
            SELECT COUNT(DISTINCT pmid)
            FROM mesh_pubmed
            WHERE mesh_term = ?
        """, (mesh_name,))

        pmid_count = mesh_cursor.fetchone()[0]

        if pmid_count == 0:
            continue

        # For each CL mapping, track the count
        for cell_entry in cell_entries:
            cl_id = cell_entry['cl_id']
            if cl_id not in cell_pmid_counts:
                cell_pmid_counts[cl_id] = 0
            cell_pmid_counts[cl_id] += pmid_count

    # Calculate 99th percentile cutoff
    import numpy as np
    if cell_pmid_counts:
        counts = list(cell_pmid_counts.values())
        cutoff = np.percentile(counts, 99)
        excluded_cells = sum(1 for c in counts if c > cutoff)
        print(f"  Total cells: {len(counts):,}")
        print(f"  99th percentile cutoff: {cutoff:.1f} PMIDs")
        print(f"  Cells to exclude (top 1%): {excluded_cells:,}")

        # Filter out cells above cutoff
        filtered_mesh_to_cells = {}
        excluded_mesh_names = set()
        for mesh_name, cell_entries in mesh_to_cells.items():
            filtered_entries = []
            for cell_entry in cell_entries:
                cl_id = cell_entry['cl_id']
                if cell_pmid_counts.get(cl_id, 0) <= cutoff:
                    filtered_entries.append(cell_entry)
                else:
                    excluded_mesh_names.add(f"{mesh_name} ({cl_id})")
            if filtered_entries:
                filtered_mesh_to_cells[mesh_name] = filtered_entries

        mesh_to_cells = filtered_mesh_to_cells
        print(f"  After filtering: {len(mesh_to_cells):,} MeSH terms with cells")
        if excluded_mesh_names and len(excluded_mesh_names) <= 10:
            print(f"  Excluded cells: {', '.join(list(excluded_mesh_names)[:10])}")

    # Step 2: Build cell-PMID associations for filtered cells
    print("\nStep 2: Building cell-PMID associations...")
    total_cell_pmid_pairs = 0
    cell_info_entries = {}  # {cell_id: info_dict}

    for mesh_name, cell_entries in tqdm(mesh_to_cells.items(), desc="Processing cell types"):
        # Query mesh_pubmed for all PMIDs with this MeSH term
        mesh_cursor.execute("""
            SELECT DISTINCT pmid
            FROM mesh_pubmed
            WHERE mesh_term = ?
        """, (mesh_name,))

        pmids = [row[0] for row in mesh_cursor.fetchall()]

        if not pmids:
            continue  # No PMIDs found for this MeSH term

        # For each CL mapping, create cell-PMID associations
        for cell_entry in cell_entries:
            cl_id = cell_entry['cl_id']
            cl_label = cell_entry['cl_label']
            mesh_id = cell_entry['mesh_id']
            mesh_tree = cell_entry['mesh_tree']

            # Insert cell-PMID pairs
            cell_pmid_pairs = [(cl_id, pmid) for pmid in pmids]
            cell_cursor.executemany(
                "INSERT OR IGNORE INTO cell_pubmed (cell_id, pmid) VALUES (?, ?)",
                cell_pmid_pairs
            )
            total_cell_pmid_pairs += len(cell_pmid_pairs)

            # Store cell info (only once per cell_id)
            if cl_id not in cell_info_entries:
                cell_info_entries[cl_id] = {
                    'cl_label': cl_label,
                    'mesh_id': mesh_id,
                    'mesh_name': mesh_name,
                    'mesh_tree': mesh_tree
                }

    # Insert cell info
    print("\nInserting cell metadata...")
    cell_info_rows = [
        (cl_id, info['cl_label'], info['mesh_id'], info['mesh_name'], info['mesh_tree'])
        for cl_id, info in cell_info_entries.items()
    ]
    cell_cursor.executemany(
        "INSERT OR IGNORE INTO cell_info (cell_id, cl_label, mesh_id, mesh_name, mesh_tree) VALUES (?, ?, ?, ?, ?)",
        cell_info_rows
    )

    cell_conn.commit()

    # Compute total papers for each cell
    print("\nComputing total papers per cell type...")
    cell_cursor.execute("""
        UPDATE cell_info
        SET total_papers = (
            SELECT COUNT(DISTINCT pmid)
            FROM cell_pubmed
            WHERE cell_pubmed.cell_id = cell_info.cell_id
        )
    """)
    cell_conn.commit()
    print("  Total papers computed")

    # Print statistics
    print("\n" + "="*70)
    print("Database build complete!")
    print("="*70)

    cell_cursor.execute("SELECT COUNT(DISTINCT cell_id) FROM cell_pubmed")
    unique_cells = cell_cursor.fetchone()[0]

    cell_cursor.execute("SELECT COUNT(*) FROM cell_pubmed")
    total_pairs = cell_cursor.fetchone()[0]

    cell_cursor.execute("SELECT COUNT(DISTINCT pmid) FROM cell_pubmed")
    unique_pmids = cell_cursor.fetchone()[0]

    print(f"\nDatabase statistics:")
    print(f"  Output database: {output_db}")
    print(f"  Unique cell types: {unique_cells:,}")
    print(f"  Unique PMIDs: {unique_pmids:,}")
    print(f"  Total cell-PMID pairs: {total_pairs:,}")

    # Show some examples
    print(f"\nSample cell types:")
    cell_cursor.execute("""
        SELECT c.cell_id, c.cl_label, c.mesh_name, COUNT(cp.pmid) as pmid_count
        FROM cell_info c
        JOIN cell_pubmed cp ON c.cell_id = cp.cell_id
        GROUP BY c.cell_id
        ORDER BY pmid_count DESC
        LIMIT 10
    """)

    print(f"  {'Cell ID':<15} {'Label':<30} {'MeSH Term':<30} {'PMIDs':>10}")
    print(f"  {'-'*15} {'-'*30} {'-'*30} {'-'*10}")
    for row in cell_cursor.fetchall():
        cell_id, cl_label, mesh_name, pmid_count = row
        print(f"  {cell_id:<15} {cl_label[:30]:<30} {mesh_name[:30]:<30} {pmid_count:>10,}")

    # Close connections
    mesh_conn.close()
    cell_conn.close()

    print(f"\nCell database saved to: {output_db}")


def main():
    """Main entry point"""
    import argparse

    parser = argparse.ArgumentParser(description='Build cell_pubmed database')
    parser.add_argument('--mesh-db', type=str,
                       default='results/mesh_pubmed_multi_entity_test.db',
                       help='Path to mesh_pubmed database (default: test db)')
    parser.add_argument('--cell-csv', type=str,
                       default='MeSH_CL_Comparison_Report.csv',
                       help='Path to cell mappings CSV')
    parser.add_argument('--output', type=str,
                       default='results/cell_pubmed_test.db',
                       help='Output database path')
    parser.add_argument('--include-generic', action='store_true',
                       help='Include generic cell terms (Cells, Cultured, etc.)')

    args = parser.parse_args()

    mesh_db = Path(args.mesh_db)
    cell_csv = Path(args.cell_csv)
    output_db = Path(args.output)

    # Validate inputs
    if not mesh_db.exists():
        print(f"Error: MeSH database not found: {mesh_db}", file=sys.stderr)
        return 1

    if not cell_csv.exists():
        print(f"Error: Cell mappings CSV not found: {cell_csv}", file=sys.stderr)
        return 1

    build_cell_pubmed_database(mesh_db, cell_csv, output_db, exclude_generic=not args.include_generic)

    return 0


if __name__ == "__main__":
    sys.exit(main())
