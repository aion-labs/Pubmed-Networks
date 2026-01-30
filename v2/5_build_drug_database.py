
#!/usr/bin/env python3
"""
Build drug_pubmed.db from drug-target-MeSH mappings.

This script:
1. Reads drug.target.interaction_with_mesh.tsv (drug-MeSH mappings)
2. Maps MESH_ID → MeSH term names using desc2026.xml
3. Queries mesh_pubmed_multi_entity.db for PMIDs associated with each drug MeSH term
4. Creates drug_pubmed.db with:
   - drug_pubmed table: (drug_id, pmid) pairs
   - drug_info table: drug metadata including target genes
"""
import sys
import csv
import sqlite3
import xml.etree.ElementTree as ET
from pathlib import Path
from collections import defaultdict
from utils import RESULTS_DIR, DATA_DIR, get_db_connection
from tqdm import tqdm


def load_mesh_id_to_name_mapping(desc_xml_path):
    """Load mapping from MeSH ID to MeSH term name from desc2026.xml

    Returns:
        dict: {mesh_id: mesh_name}
    """
    print(f"Loading MeSH ID to name mapping from {desc_xml_path}...")
    mesh_id_to_name = {}

    try:
        context = ET.iterparse(desc_xml_path, events=('start', 'end'))
        context = iter(context)

        for event, elem in context:
            if event == 'end' and elem.tag == 'DescriptorRecord':
                # Extract DescriptorUI (MeSH ID)
                ui_elem = elem.find('DescriptorUI')
                name_elem = elem.find('DescriptorName/String')

                if ui_elem is not None and name_elem is not None:
                    mesh_id = ui_elem.text
                    mesh_name = name_elem.text
                    mesh_id_to_name[mesh_id] = mesh_name

                elem.clear()
    except Exception as e:
        print(f"Error parsing MeSH descriptor file: {e}", file=sys.stderr)
        return {}

    print(f"  Loaded {len(mesh_id_to_name):,} MeSH ID→name mappings")
    return mesh_id_to_name


def load_drug_mappings(drug_tsv_path, mesh_id_to_name, filter_d_category=False):
    """Load drug to MeSH mappings from drug.target.interaction_with_mesh.tsv

    Args:
        drug_tsv_path: Path to drug.target.interaction_with_mesh.tsv
        mesh_id_to_name: Dict mapping MeSH ID to name
        filter_d_category: If True, only include D-category (therapeutic) drugs

    Returns:
        dict: {mesh_name: {drug_id: {drug_name, mesh_id, mesh_tree, target_genes}}}
    """
    print(f"Loading drug mappings from {drug_tsv_path}...")

    mesh_to_drugs = defaultdict(lambda: defaultdict(lambda: {
        'drug_name': None,
        'mesh_id': None,
        'mesh_tree': None,
        'target_genes': set()
    }))

    drugs_without_mesh = 0
    filtered_non_d_category = 0

    with open(drug_tsv_path) as f:
        reader = csv.DictReader(f, delimiter='\t')
        for row in reader:
            drug_name = row['DRUG_NAME']
            mesh_id = row['MESH_ID'] if row['MESH_ID'] else None
            mesh_tree = row['MESH_TREE'] if row['MESH_TREE'] else None
            gene = row['GENE'] if row['GENE'] else None

            # Skip drugs without MeSH mapping
            if not mesh_id:
                drugs_without_mesh += 1
                continue

            # Filter to D-category if requested
            if filter_d_category and mesh_tree:
                if not any(tree.startswith('D') for tree in mesh_tree.split(';')):
                    filtered_non_d_category += 1
                    continue

            # Map MeSH ID to name
            mesh_name = mesh_id_to_name.get(mesh_id)
            if not mesh_name:
                continue  # Skip if we can't find the MeSH name

            # Normalize drug name for drug_id (lowercase, replace spaces with underscores)
            drug_id = drug_name.lower().replace(' ', '_').replace('/', '_').replace('(', '').replace(')', '')

            # Store drug info
            drug_entry = mesh_to_drugs[mesh_name][drug_id]
            drug_entry['drug_name'] = drug_name
            drug_entry['mesh_id'] = mesh_id
            drug_entry['mesh_tree'] = mesh_tree
            if gene:
                drug_entry['target_genes'].add(gene)

    # Convert target_genes sets to comma-separated strings
    for mesh_name in mesh_to_drugs:
        for drug_id in mesh_to_drugs[mesh_name]:
            genes = mesh_to_drugs[mesh_name][drug_id]['target_genes']
            mesh_to_drugs[mesh_name][drug_id]['target_genes'] = ','.join(sorted(genes))

    total_mesh_terms = len(mesh_to_drugs)
    total_drugs = sum(len(drugs) for drugs in mesh_to_drugs.values())

    print(f"  Loaded {total_drugs:,} unique drugs")
    print(f"  Mapping to {total_mesh_terms:,} unique MeSH terms")
    print(f"  Drugs without MeSH ID: {drugs_without_mesh:,}")
    if filter_d_category:
        print(f"  Filtered non-D-category drugs: {filtered_non_d_category:,}")

    return mesh_to_drugs


def create_drug_database(db_path):
    """Create drug_pubmed.db with required tables"""
    print(f"\nCreating database: {db_path}")
    conn = get_db_connection(db_path)
    cursor = conn.cursor()

    # Table for drug-PMID associations
    cursor.execute("""
        CREATE TABLE IF NOT EXISTS drug_pubmed (
            drug_id TEXT,
            pmid INTEGER,
            PRIMARY KEY (drug_id, pmid)
        )
    """)

    # Table for drug metadata
    cursor.execute("""
        CREATE TABLE IF NOT EXISTS drug_info (
            drug_id TEXT PRIMARY KEY,
            drug_name TEXT,
            mesh_id TEXT,
            mesh_tree TEXT,
            target_genes TEXT,
            total_papers INTEGER DEFAULT 0
        )
    """)

    # Create indexes
    cursor.execute("CREATE INDEX IF NOT EXISTS idx_drug_id ON drug_pubmed(drug_id)")
    cursor.execute("CREATE INDEX IF NOT EXISTS idx_drug_pmid ON drug_pubmed(pmid)")

    conn.commit()
    return conn


def build_drug_pubmed_database(mesh_pubmed_db, drug_tsv_path, desc_xml_path, output_db, filter_d_category=False):
    """Build drug_pubmed.db from mesh_pubmed and drug mappings

    Args:
        mesh_pubmed_db: Path to mesh_pubmed_multi_entity.db
        drug_tsv_path: Path to drug.target.interaction_with_mesh.tsv
        desc_xml_path: Path to desc2026.xml (for MeSH ID→name mapping)
        output_db: Path to output drug_pubmed.db
        filter_d_category: If True, only include D-category drugs
    """
    print("="*70)
    print("Building drug_pubmed database")
    print("="*70)

    # Load MeSH ID to name mapping
    mesh_id_to_name = load_mesh_id_to_name_mapping(desc_xml_path)

    # Load drug mappings
    mesh_to_drugs = load_drug_mappings(drug_tsv_path, mesh_id_to_name, filter_d_category)

    # Open mesh_pubmed database (read-only)
    print(f"\nOpening mesh_pubmed database: {mesh_pubmed_db}")
    mesh_conn = sqlite3.connect(f"file:{mesh_pubmed_db}?mode=ro&immutable=1", uri=True)
    mesh_cursor = mesh_conn.cursor()

    # Create drug database
    drug_conn = create_drug_database(output_db)
    drug_cursor = drug_conn.cursor()

    # Step 1: Count PMIDs per drug to calculate 99th percentile cutoff
    print("\nStep 1: Counting PMIDs per drug to calculate 99th percentile cutoff...")
    drug_pmid_counts = {}  # {drug_id: pmid_count}

    for mesh_name, drugs_dict in tqdm(mesh_to_drugs.items(), desc="Counting PMIDs"):
        # Query mesh_pubmed for all PMIDs with this MeSH term
        mesh_cursor.execute("""
            SELECT COUNT(DISTINCT pmid)
            FROM mesh_pubmed
            WHERE mesh_term = ?
        """, (mesh_name,))

        pmid_count = mesh_cursor.fetchone()[0]

        if pmid_count == 0:
            continue

        # For each drug mapping, track the count
        for drug_id in drugs_dict.keys():
            if drug_id not in drug_pmid_counts:
                drug_pmid_counts[drug_id] = 0
            drug_pmid_counts[drug_id] += pmid_count

    # Calculate 99th percentile cutoff
    import numpy as np
    if drug_pmid_counts:
        counts = list(drug_pmid_counts.values())
        cutoff = np.percentile(counts, 99)
        excluded_drugs = sum(1 for c in counts if c > cutoff)
        print(f"  Total drugs: {len(counts):,}")
        print(f"  99th percentile cutoff: {cutoff:.1f} PMIDs")
        print(f"  Drugs to exclude (top 1%): {excluded_drugs:,}")

        # Filter out drugs above cutoff
        filtered_mesh_to_drugs = {}
        excluded_drug_names = set()
        for mesh_name, drugs_dict in mesh_to_drugs.items():
            filtered_drugs = {}
            for drug_id, drug_info in drugs_dict.items():
                if drug_pmid_counts.get(drug_id, 0) <= cutoff:
                    filtered_drugs[drug_id] = drug_info
                else:
                    excluded_drug_names.add(drug_info['drug_name'])
            if filtered_drugs:
                filtered_mesh_to_drugs[mesh_name] = filtered_drugs

        mesh_to_drugs = filtered_mesh_to_drugs
        print(f"  After filtering: {len(mesh_to_drugs):,} MeSH terms with drugs")
        if excluded_drug_names and len(excluded_drug_names) <= 10:
            print(f"  Excluded drugs: {', '.join(list(excluded_drug_names)[:10])}")

    # Step 2: Build drug-PMID associations for filtered drugs
    print("\nStep 2: Building drug-PMID associations...")
    total_drug_pmid_pairs = 0
    drug_info_entries = {}  # {drug_id: info_dict}

    for mesh_name, drugs_dict in tqdm(mesh_to_drugs.items(), desc="Processing drug MeSH terms"):
        # Query mesh_pubmed for all PMIDs with this MeSH term
        mesh_cursor.execute("""
            SELECT DISTINCT pmid
            FROM mesh_pubmed
            WHERE mesh_term = ?
        """, (mesh_name,))

        pmids = [row[0] for row in mesh_cursor.fetchall()]

        if not pmids:
            continue  # No PMIDs found for this MeSH term

        # For each drug mapping, create drug-PMID associations
        for drug_id, drug_info in drugs_dict.items():
            # Insert drug-PMID pairs
            drug_pmid_pairs = [(drug_id, pmid) for pmid in pmids]
            drug_cursor.executemany(
                "INSERT OR IGNORE INTO drug_pubmed (drug_id, pmid) VALUES (?, ?)",
                drug_pmid_pairs
            )
            total_drug_pmid_pairs += len(drug_pmid_pairs)

            # Store drug info (only once per drug_id)
            if drug_id not in drug_info_entries:
                drug_info_entries[drug_id] = {
                    'drug_name': drug_info['drug_name'],
                    'mesh_id': drug_info['mesh_id'],
                    'mesh_tree': drug_info['mesh_tree'],
                    'target_genes': drug_info['target_genes']
                }

    # Insert drug info
    print("\nInserting drug metadata...")
    drug_info_rows = [
        (drug_id, info['drug_name'], info['mesh_id'], info['mesh_tree'], info['target_genes'])
        for drug_id, info in drug_info_entries.items()
    ]
    drug_cursor.executemany(
        "INSERT OR IGNORE INTO drug_info (drug_id, drug_name, mesh_id, mesh_tree, target_genes) VALUES (?, ?, ?, ?, ?)",
        drug_info_rows
    )

    drug_conn.commit()

    # Compute total papers for each drug
    print("\nComputing total papers per drug...")
    drug_cursor.execute("""
        UPDATE drug_info
        SET total_papers = (
            SELECT COUNT(DISTINCT pmid)
            FROM drug_pubmed
            WHERE drug_pubmed.drug_id = drug_info.drug_id
        )
    """)
    drug_conn.commit()
    print("  Total papers computed")

    # Print statistics
    print("\n" + "="*70)
    print("Database build complete!")
    print("="*70)

    drug_cursor.execute("SELECT COUNT(DISTINCT drug_id) FROM drug_pubmed")
    unique_drugs = drug_cursor.fetchone()[0]

    drug_cursor.execute("SELECT COUNT(*) FROM drug_pubmed")
    total_pairs = drug_cursor.fetchone()[0]

    drug_cursor.execute("SELECT COUNT(DISTINCT pmid) FROM drug_pubmed")
    unique_pmids = drug_cursor.fetchone()[0]

    print(f"\nDatabase statistics:")
    print(f"  Output database: {output_db}")
    print(f"  Unique drugs: {unique_drugs:,}")
    print(f"  Unique PMIDs: {unique_pmids:,}")
    print(f"  Total drug-PMID pairs: {total_pairs:,}")

    # Show some examples
    print(f"\nSample drugs:")
    drug_cursor.execute("""
        SELECT d.drug_id, d.drug_name, d.target_genes, COUNT(dp.pmid) as pmid_count
        FROM drug_info d
        JOIN drug_pubmed dp ON d.drug_id = dp.drug_id
        GROUP BY d.drug_id
        ORDER BY pmid_count DESC
        LIMIT 10
    """)

    print(f"  {'Drug ID':<25} {'Drug Name':<25} {'Target Genes':<30} {'PMIDs':>10}")
    print(f"  {'-'*25} {'-'*25} {'-'*30} {'-'*10}")
    for row in drug_cursor.fetchall():
        drug_id, drug_name, target_genes, pmid_count = row
        target_str = target_genes[:30] if target_genes else 'N/A'
        print(f"  {drug_id[:25]:<25} {drug_name[:25]:<25} {target_str:<30} {pmid_count:>10,}")

    # Close connections
    mesh_conn.close()
    drug_conn.close()

    print(f"\nDrug database saved to: {output_db}")


def main():
    """Main entry point"""
    import argparse

    parser = argparse.ArgumentParser(description='Build drug_pubmed database')
    parser.add_argument('--mesh-db', type=str,
                       default='results/mesh_pubmed_multi_entity_test.db',
                       help='Path to mesh_pubmed database (default: test db)')
    parser.add_argument('--drug-tsv', type=str,
                       default='data/drug.target.interaction_with_mesh.tsv',
                       help='Path to drug mappings TSV')
    parser.add_argument('--desc-xml', type=str,
                       default='desc2026.xml',
                       help='Path to MeSH descriptors XML')
    parser.add_argument('--output', type=str,
                       default='results/drug_pubmed_test.db',
                       help='Output database path')
    parser.add_argument('--filter-d-category', action='store_true',
                       help='Only include D-category (therapeutic) drugs')

    args = parser.parse_args()

    mesh_db = Path(args.mesh_db)
    drug_tsv = Path(args.drug_tsv)
    desc_xml = Path(args.desc_xml)
    output_db = Path(args.output)

    # Validate inputs
    if not mesh_db.exists():
        print(f"Error: MeSH database not found: {mesh_db}", file=sys.stderr)
        return 1

    if not drug_tsv.exists():
        print(f"Error: Drug mappings TSV not found: {drug_tsv}", file=sys.stderr)
        return 1

    if not desc_xml.exists():
        print(f"Error: MeSH descriptors XML not found: {desc_xml}", file=sys.stderr)
        return 1

    build_drug_pubmed_database(mesh_db, drug_tsv, desc_xml, output_db, args.filter_d_category)

    return 0


if __name__ == "__main__":
    sys.exit(main())
