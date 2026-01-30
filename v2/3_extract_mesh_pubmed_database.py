#!/usr/bin/env python3
"""
Multi-entity extraction of MeSH term to PubMed ID mappings.

Strategy:
1. Load gene PMIDs + cell/drug MeSH terms before parsing
2. Parse each XML file with smart filter: include if gene-associated OR has cell/drug MeSH term
3. Write to individual TSV files
4. Bulk load all TSV files into SQLite database

This captures papers mentioning genes, cells, or drugs while avoiding processing all 30M PMIDs.
"""
import sys
import gzip
import csv
import xml.etree.ElementTree as ET
from pathlib import Path
from utils import (
    DATA_DIR, RESULTS_DIR, get_db_connection, ensure_directories,
    parse_pubmed_xml_pmid, parse_pubmed_xml_year, parse_pubmed_xml_title,
    parse_pubmed_xml_mesh, format_file_size
)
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


def load_multi_entity_filter():
    """
    Load two filter sets BEFORE parsing XML:
    1. gene_pmid_set: PMIDs with mammalian gene associations (from human_centric_pmids.txt)
    2. mesh_term_set: MeSH terms for cells and drugs to watch for

    Returns: (gene_pmid_set, mesh_term_set)
    """
    print("Loading multi-entity filter...")

    # 1. Load gene-associated PMIDs (existing filter)
    gene_pmid_set = set()
    gene_pmid_file = RESULTS_DIR / "human_centric_pmids.txt"
    if gene_pmid_file.exists():
        print(f"  Loading gene PMIDs from {gene_pmid_file}...")
        with open(gene_pmid_file) as f:
            gene_pmid_set = {int(line.strip()) for line in f if line.strip()}
        print(f"    Loaded {len(gene_pmid_set):,} gene-associated PMIDs")
    else:
        print(f"  WARNING: {gene_pmid_file} not found - will include all PMIDs with cell/drug MeSH terms")

    # 2. Load cell type MeSH terms from MeSH_CL_Comparison_Report.csv
    cell_mesh_terms = set()
    cell_report = Path("MeSH_CL_Comparison_Report.csv")
    if cell_report.exists():
        print(f"  Loading cell MeSH terms from {cell_report}...")
        with open(cell_report) as f:
            reader = csv.DictReader(f)
            for row in reader:
                if 'MeSH Name' in row and row['MeSH Name']:
                    cell_mesh_terms.add(row['MeSH Name'])
        print(f"    Loaded {len(cell_mesh_terms):,} unique cell MeSH terms")
    else:
        print(f"  WARNING: {cell_report} not found - no cell types will be included")

    # 3. Load drug MeSH terms from drug.target.interaction_with_mesh.tsv
    # Map MESH_ID → MeSH term name using desc2026.xml
    drug_mesh_ids = set()
    drug_file = DATA_DIR / "drug.target.interaction_with_mesh.tsv"
    if drug_file.exists():
        print(f"  Loading drug MeSH IDs from {drug_file}...")
        with open(drug_file) as f:
            next(f)  # Skip header
            for line in f:
                parts = line.strip().split('\t')
                if len(parts) >= 21 and parts[20]:  # MESH_ID column (0-indexed = column 20)
                    drug_mesh_ids.add(parts[20])
        print(f"    Loaded {len(drug_mesh_ids):,} unique drug MeSH IDs")

        # Map MeSH IDs to names
        desc_xml = Path("desc2026.xml")
        if desc_xml.exists():
            mesh_id_to_name = load_mesh_id_to_name_mapping(desc_xml)
            drug_mesh_terms = {mesh_id_to_name[mesh_id] for mesh_id in drug_mesh_ids if mesh_id in mesh_id_to_name}
            print(f"    Mapped to {len(drug_mesh_terms):,} drug MeSH term names")
        else:
            print(f"  WARNING: {desc_xml} not found - cannot map drug MeSH IDs to names")
            drug_mesh_terms = set()
    else:
        print(f"  WARNING: {drug_file} not found - no drugs will be included")
        drug_mesh_terms = set()

    # Combine cell and drug MeSH terms
    mesh_term_set = cell_mesh_terms | drug_mesh_terms

    print(f"\nFilter summary:")
    print(f"  Gene PMIDs: {len(gene_pmid_set):,}")
    print(f"  Cell MeSH terms: {len(cell_mesh_terms):,}")
    print(f"  Drug MeSH terms: {len(drug_mesh_terms):,}")
    print(f"  Total MeSH terms to watch: {len(mesh_term_set):,}")

    return gene_pmid_set, mesh_term_set


def parse_xml_to_tsv(xml_file: Path, temp_dir: Path, gene_pmid_set: set, mesh_term_set: set):
    """Parse a single PubMed XML file with multi-entity filter

    Single-pass XML parsing with smart filter logic:
    For each PubMed article record:
      1. Extract PMID
      2. Check: Is PMID in gene_pmid_set?
         → YES: Save this record (gene-associated paper)
         → NO: Continue to step 3
      3. Extract all MeSH terms from this record
      4. Check: Does any MeSH term appear in mesh_term_set?
         → YES: Save this record (cell/drug paper)
         → NO: Skip this record

    Args:
        xml_file: Path to PubMed XML file
        temp_dir: Directory to write temporary TSV files
        gene_pmid_set: Set of gene-associated PMIDs
        mesh_term_set: Set of cell/drug MeSH terms to watch for

    Returns:
        tuple: (articles_file, mesh_file, num_articles, num_mesh_mappings) or (None, None, 0, 0) if no matches
    """
    # Check if already processed (for resume capability)
    base_name = xml_file.stem.replace('.xml', '')
    articles_file = temp_dir / f"{base_name}_articles.tsv"
    mesh_file = temp_dir / f"{base_name}_mesh.tsv"

    if articles_file.exists() and mesh_file.exists():
        # Already processed, count lines
        with open(articles_file, 'r') as f:
            article_count = sum(1 for _ in f)
        with open(mesh_file, 'r') as f:
            mesh_count = sum(1 for _ in f)
        return articles_file, mesh_file, article_count, mesh_count

    article_data = []
    mesh_data = []

    try:
        with gzip.open(xml_file, 'rt', encoding='utf-8') as f:
            context = ET.iterparse(f, events=('start', 'end'))
            context = iter(context)

            for event, elem in context:
                if event == 'end' and elem.tag == 'PubmedArticle':
                    # Extract PMID
                    pmid = parse_pubmed_xml_pmid(elem)
                    if pmid is None:
                        elem.clear()
                        continue

                    # Decision point: Should we save this record?
                    save_record = False

                    # Check 1: Is it gene-associated?
                    if pmid in gene_pmid_set:
                        save_record = True
                    else:
                        # Check 2: Does it have cell/drug MeSH terms?
                        mesh_terms = parse_pubmed_xml_mesh(elem)
                        if any(mesh_term in mesh_term_set for mesh_term in mesh_terms):
                            save_record = True

                    # If either condition is true, save the record
                    if save_record:
                        year = parse_pubmed_xml_year(elem)
                        title = parse_pubmed_xml_title(elem)

                        # Store article metadata
                        year_str = str(year) if year is not None else ''
                        title_str = (title or '').replace('\t', ' ').replace('\n', ' ')
                        article_data.append(f"{pmid}\t{year_str}\t{title_str}\n")

                        # Save ALL MeSH terms for this record (not just cell/drug ones)
                        mesh_terms = parse_pubmed_xml_mesh(elem)
                        for mesh_term in mesh_terms:
                            mesh_term_clean = mesh_term.replace('\t', ' ').replace('\n', ' ')
                            mesh_data.append(f"{mesh_term_clean}\t{pmid}\n")

                    # Clear element to save memory
                    elem.clear()

    except ET.ParseError as e:
        print(f"Warning: Parse error in {xml_file.name}: {e}", file=sys.stderr)
        return None, None, 0, 0
    except Exception as e:
        print(f"Warning: Error processing {xml_file.name}: {e}", file=sys.stderr)
        return None, None, 0, 0

    # If no articles found, return None (skip file creation)
    if not article_data:
        return None, None, 0, 0

    # Write data to files
    with open(articles_file, 'w') as af:
        af.writelines(article_data)

    with open(mesh_file, 'w') as mf:
        mf.writelines(mesh_data)

    return articles_file, mesh_file, len(article_data), len(mesh_data)


def create_database(db_path):
    """Create the mesh_pubmed database with required tables"""
    conn = get_db_connection(db_path)
    cursor = conn.cursor()

    # Table for article metadata
    cursor.execute("""
        CREATE TABLE IF NOT EXISTS pubmed_articles (
            pmid INTEGER PRIMARY KEY,
            year INTEGER,
            title TEXT
        )
    """)

    # Table for MeSH term to PMID mapping
    cursor.execute("""
        CREATE TABLE IF NOT EXISTS mesh_pubmed (
            mesh_term TEXT,
            pmid INTEGER,
            PRIMARY KEY (mesh_term, pmid)
        )
    """)

    # Create indexes
    cursor.execute("CREATE INDEX IF NOT EXISTS idx_year ON pubmed_articles(year)")
    cursor.execute("CREATE INDEX IF NOT EXISTS idx_mesh_term ON mesh_pubmed(mesh_term)")

    conn.commit()
    return conn


def bulk_load_tsv_files(conn, articles_files, mesh_files):
    """Bulk load TSV files into database

    Args:
        conn: Database connection
        articles_files: List of article TSV files
        mesh_files: List of MeSH TSV files
    """
    cursor = conn.cursor()

    print("\nLoading articles into database...")
    article_count = 0
    for articles_file in tqdm(articles_files, desc="Loading articles"):
        if not articles_file or not articles_file.exists():
            continue

        batch = []
        with open(articles_file, 'r') as f:
            for line in f:
                parts = line.rstrip('\n').split('\t')
                if len(parts) >= 3:
                    pmid = int(parts[0])
                    year = int(parts[1]) if parts[1] else None
                    title = parts[2] if len(parts) > 2 else None
                    batch.append((pmid, year, title))

        if batch:
            cursor.executemany(
                "INSERT OR IGNORE INTO pubmed_articles (pmid, year, title) VALUES (?, ?, ?)",
                batch
            )
            article_count += len(batch)
            conn.commit()

    print(f"Loaded {article_count:,} articles")

    print("Loading MeSH mappings into database...")
    mesh_count = 0
    for mesh_file in tqdm(mesh_files, desc="Loading MeSH mappings"):
        if not mesh_file or not mesh_file.exists():
            continue

        batch = []
        with open(mesh_file, 'r') as f:
            for line in f:
                parts = line.rstrip('\n').split('\t')
                if len(parts) >= 2:
                    mesh_term = parts[0]
                    pmid = int(parts[1])
                    batch.append((mesh_term, pmid))

        if batch:
            cursor.executemany(
                "INSERT OR IGNORE INTO mesh_pubmed (mesh_term, pmid) VALUES (?, ?)",
                batch
            )
            mesh_count += len(batch)
            conn.commit()

    print(f"Loaded {mesh_count:,} MeSH mappings")


def extract_pubmed_files(xml_files, output_db_path, start_from=1):
    """Extract MeSH and article data from specified PubMed XML files

    Args:
        xml_files: List of XML files to process
        output_db_path: Path to output database
        start_from: File number to start from (for logging purposes)
    """
    print(f"Starting multi-entity PubMed XML extraction...")
    print(f"Processing {len(xml_files)} XML files")
    if start_from > 1:
        print(f"Resuming from file {start_from:04d}")

    # Load multi-entity filter
    gene_pmid_set, mesh_term_set = load_multi_entity_filter()

    # Create directory for TSV files in results (persistent for resume)
    temp_dir = RESULTS_DIR / "pubmed_multi_entity_tsv"
    temp_dir.mkdir(parents=True, exist_ok=True)
    print(f"Using TSV directory: {temp_dir}")

    # Count existing TSV files for resume info
    existing_tsv = len(list(temp_dir.glob("*_articles.tsv")))
    if existing_tsv > 0:
        print(f"Found {existing_tsv} existing TSV files (will be reused if present)")

    try:
        # Phase 1: Parse XML files sequentially
        print(f"\n{'='*70}")
        print("Phase 1: Parsing XML files (sequential)")
        print(f"{'='*70}")

        articles_files = []
        mesh_files = []
        total_articles = 0
        total_mesh_mappings = 0
        skipped_count = 0
        reused_count = 0

        # Custom progress bar with file numbers
        import re
        for i, xml_file in enumerate(tqdm(xml_files, desc="Parsing XML files", unit="file")):
            # Extract file number for display
            match = re.search(r'pubmed23n(\d+)\.xml\.gz', xml_file.name)
            file_num_str = match.group(1) if match else "????"

            # Check if already processed
            base_name = xml_file.stem.replace('.xml', '')
            articles_file_check = temp_dir / f"{base_name}_articles.tsv"
            was_reused = articles_file_check.exists()

            articles_file, mesh_file, article_count, mesh_count = parse_xml_to_tsv(
                xml_file, temp_dir, gene_pmid_set, mesh_term_set
            )

            if articles_file is None:
                # No PMIDs matched filter for this file
                skipped_count += 1
                tqdm.write(f"  File {file_num_str}: Skipped (no matches)")
                continue

            if was_reused:
                reused_count += 1

            articles_files.append(articles_file)
            mesh_files.append(mesh_file)
            total_articles += article_count
            total_mesh_mappings += mesh_count

            # Periodic progress update every 50 files
            if (i + 1) % 50 == 0:
                tqdm.write(f"  Progress: {i+1}/{len(xml_files)} files | "
                          f"{total_articles:,} articles | "
                          f"{total_mesh_mappings:,} mappings | "
                          f"{reused_count} reused | "
                          f"{skipped_count} skipped")

        print(f"\nPhase 1 complete!")
        print(f"  Processed {len(xml_files):,} XML files")
        print(f"  Reused {reused_count:,} files (already processed)")
        print(f"  Skipped {skipped_count:,} files (no matching PMIDs)")
        print(f"  Extracted {total_articles:,} articles")
        print(f"  Extracted {total_mesh_mappings:,} MeSH mappings")

        # Phase 2: Bulk load into database
        print(f"\n{'='*70}")
        print("Phase 2: Loading data into database")
        print(f"{'='*70}")

        ensure_directories()
        conn = create_database(output_db_path)

        try:
            bulk_load_tsv_files(conn, articles_files, mesh_files)
        finally:
            conn.close()

        print(f"\nExtraction complete!")
        print(f"  Database: {output_db_path}")

        # Print database statistics
        conn = get_db_connection(output_db_path)
        cursor = conn.cursor()

        cursor.execute("SELECT COUNT(DISTINCT pmid) FROM pubmed_articles")
        unique_pmids = cursor.fetchone()[0]

        cursor.execute("SELECT COUNT(DISTINCT mesh_term) FROM mesh_pubmed")
        unique_mesh = cursor.fetchone()[0]

        cursor.execute("SELECT MIN(year), MAX(year) FROM pubmed_articles WHERE year IS NOT NULL")
        year_range = cursor.fetchone()

        conn.close()

        print(f"\nDatabase statistics:")
        print(f"  Unique PMIDs: {unique_pmids:,}")
        print(f"  Unique MeSH terms: {unique_mesh:,}")
        if year_range[0] and year_range[1]:
            print(f"  Year range: {year_range[0]} - {year_range[1]}")

        # Show database file size
        if output_db_path.exists():
            db_size = output_db_path.stat().st_size
            print(f"  Database size: {format_file_size(db_size)}")
        print(f"  TSV files kept in: {temp_dir}")

    except Exception as e:
        print(f"Error during extraction: {e}", file=sys.stderr)
        raise


def main():
    """Main entry point"""
    import argparse

    parser = argparse.ArgumentParser(description='Extract MeSH-PubMed mappings with multi-entity filter')
    parser.add_argument('--test', action='store_true', help='Test mode: only process XML files 1000-1010')
    parser.add_argument('--output', type=str, default='results/mesh_pubmed_multi_entity.db',
                       help='Output database path (default: results/mesh_pubmed_multi_entity.db)')
    parser.add_argument('--start-from', type=int, default=1,
                       help='Resume from file number N (1-1166, default: 1)')

    args = parser.parse_args()

    # Find XML files
    pubmed_dir = DATA_DIR / "pubmed-Dec-2023"
    if not pubmed_dir.exists():
        print(f"Error: PubMed directory not found: {pubmed_dir}", file=sys.stderr)
        return 1

    if args.test:
        # Test mode: only files 1000-1010
        print("TEST MODE: Processing only XML files 1000-1010")
        xml_files = []
        for i in range(1000, 1011):
            pattern = f"pubmed23n{i:04d}.xml.gz"
            matches = list(pubmed_dir.glob(pattern))
            if matches:
                xml_files.extend(matches)
        xml_files = sorted(xml_files)
        output_db = Path(args.output)
    else:
        # Production mode: all files or subset based on --start-from
        all_xml_files = sorted(pubmed_dir.glob("pubmed*.xml.gz"))

        # Filter files based on --start-from
        if args.start_from > 1:
            # Extract file numbers and filter
            filtered_files = []
            for xml_file in all_xml_files:
                # Extract number from filename like pubmed23n0001.xml.gz
                import re
                match = re.search(r'pubmed23n(\d+)\.xml\.gz', xml_file.name)
                if match:
                    file_num = int(match.group(1))
                    if file_num >= args.start_from:
                        filtered_files.append(xml_file)
            xml_files = filtered_files
            print(f"Resuming from file {args.start_from:04d} - will process {len(xml_files)} files")
        else:
            xml_files = all_xml_files

        output_db = Path(args.output)

    if not xml_files:
        print(f"Error: No PubMed XML files found in {pubmed_dir}", file=sys.stderr)
        return 1

    print(f"Found {len(xml_files)} PubMed XML files")

    # Validate start-from parameter
    if not args.test and args.start_from > len(xml_files):
        print(f"Error: --start-from {args.start_from} exceeds available files ({len(xml_files)})",
              file=sys.stderr)
        return 1

    extract_pubmed_files(xml_files, output_db, start_from=args.start_from)

    return 0


if __name__ == "__main__":
    sys.exit(main())
