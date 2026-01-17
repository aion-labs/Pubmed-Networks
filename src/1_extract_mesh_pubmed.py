#!/usr/bin/env python3
"""
Extract MeSH term to PubMed ID mappings from PubMed XML files.
Also extracts publication year and title for each article.

Output: /results/mesh_pubmed.db (SQLite database)
"""
import sys
import gzip
import xml.etree.ElementTree as ET
from pathlib import Path
from utils import (
    DATA_DIR, RESULTS_DIR, MESH_PUBMED_DB, get_db_connection, ensure_directories,
    parse_pubmed_xml_pmid, parse_pubmed_xml_year, parse_pubmed_xml_title,
    parse_pubmed_xml_mesh, progress_bar, format_file_size, finalize_database
)


def create_database():
    """Create the mesh_pubmed database with required tables"""
    conn = get_db_connection(MESH_PUBMED_DB)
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


def parse_pubmed_xml_file(xml_file: Path, conn, pmid_filter: set = None):
    """Parse a single PubMed XML file and insert data into database

    Args:
        xml_file: Path to PubMed XML file
        conn: Database connection
        pmid_filter: Optional set of PMIDs to include (if None, include all)
    """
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

                    # Apply PMID filter if provided
                    if pmid_filter is not None and pmid not in pmid_filter:
                        elem.clear()
                        continue

                    # Extract year and title
                    year = parse_pubmed_xml_year(elem)
                    title = parse_pubmed_xml_title(elem)

                    # Store article metadata
                    article_data.append((pmid, year, title))

                    # Extract MeSH terms
                    mesh_terms = parse_pubmed_xml_mesh(elem)
                    for mesh_term in mesh_terms:
                        mesh_data.append((mesh_term, pmid))

                    # Clear element to save memory
                    elem.clear()

    except ET.ParseError as e:
        print(f"Warning: Parse error in {xml_file.name}: {e}", file=sys.stderr)
        return 0, 0
    except Exception as e:
        print(f"Warning: Error processing {xml_file.name}: {e}", file=sys.stderr)
        return 0, 0

    # Insert data in batches
    if article_data:
        cursor = conn.cursor()
        cursor.executemany(
            "INSERT OR IGNORE INTO pubmed_articles (pmid, year, title) VALUES (?, ?, ?)",
            article_data
        )

    if mesh_data:
        cursor = conn.cursor()
        cursor.executemany(
            "INSERT OR IGNORE INTO mesh_pubmed (mesh_term, pmid) VALUES (?, ?)",
            mesh_data
        )

    conn.commit()

    return len(article_data), len(mesh_data)


def load_pmid_filter():
    """Load PMID filter set from file if it exists"""
    filter_path = RESULTS_DIR / "human_centric_pmids.txt"
    if not filter_path.exists():
        print("No PMID filter found - will process all articles")
        return None

    print(f"Loading PMID filter from {filter_path}...")
    pmid_filter = set()
    with open(filter_path, 'r') as f:
        for line in f:
            try:
                pmid = int(line.strip())
                pmid_filter.add(pmid)
            except ValueError:
                continue

    print(f"  Loaded {len(pmid_filter):,} PMIDs to include")
    return pmid_filter


def extract_all_pubmed_files():
    """Extract MeSH and article data from all PubMed XML files"""
    print("Starting PubMed XML extraction...")
    print(f"Looking for XML files in: {DATA_DIR / 'pubmed-Dec-2023'}")

    # Find all XML files
    pubmed_dir = DATA_DIR / "pubmed-Dec-2023"
    if not pubmed_dir.exists():
        print(f"Error: PubMed directory not found: {pubmed_dir}", file=sys.stderr)
        return

    xml_files = sorted(pubmed_dir.glob("pubmed*.xml.gz"))
    if not xml_files:
        print(f"Error: No PubMed XML files found in {pubmed_dir}", file=sys.stderr)
        return

    print(f"Found {len(xml_files)} PubMed XML files")

    # Load PMID filter
    pmid_filter = load_pmid_filter()

    # Create database
    ensure_directories()
    conn = create_database()

    # Process each file
    total_articles = 0
    total_mesh_mappings = 0

    try:
        for xml_file in progress_bar(xml_files, desc="Processing XML files"):
            articles, mesh_mappings = parse_pubmed_xml_file(xml_file, conn, pmid_filter)
            total_articles += articles
            total_mesh_mappings += mesh_mappings

            # Print progress every 100 files
            if (xml_files.index(xml_file) + 1) % 100 == 0:
                print(f"  Processed {xml_files.index(xml_file) + 1}/{len(xml_files)} files: "
                      f"{total_articles:,} articles, {total_mesh_mappings:,} MeSH mappings")

    finally:
        conn.close()

    print(f"\nExtraction complete!")
    print(f"  Total articles: {total_articles:,}")
    print(f"  Total MeSH-PMID mappings: {total_mesh_mappings:,}")
    print(f"  Database: {MESH_PUBMED_DB}")

    # Print database statistics
    conn = get_db_connection(MESH_PUBMED_DB)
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
    db_size = MESH_PUBMED_DB.stat().st_size
    print(f"  Database size: {format_file_size(db_size)}")

    # Finalize database - set proper permissions
    finalize_database(MESH_PUBMED_DB)


def main():
    """Main entry point"""
    extract_all_pubmed_files()


if __name__ == "__main__":
    main()
