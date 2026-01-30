#!/usr/bin/env python3
"""
Parse gene data files and populate the gene_pubmed database.

Parses:
- gene2pubmed.gz: Gene ID to PubMed ID mapping
- gene_info.gz: Gene information (symbols, names)
- gene_orthologs.gz: Ortholog relationships

Output: /results/gene_pubmed.db (SQLite database)
"""
import sys
import gzip
from pathlib import Path
from utils import (
    DATA_DIR, RESULTS_DIR, GENE_PUBMED_DB, get_db_connection, ensure_directories,
    progress_bar, format_file_size, finalize_database
)


def get_gene_data_path(filename):
    """Get path to gene data file, checking both /results/temp_downloads and /data"""
    # First check /results/temp_downloads (runtime downloads)
    results_path = RESULTS_DIR / "temp_downloads" / filename
    if results_path.exists():
        return results_path

    # Fall back to /data (pre-existing data)
    data_path = DATA_DIR / filename
    if data_path.exists():
        return data_path

    raise FileNotFoundError(f"Could not find {filename} in /results/temp_downloads or /data")


def create_database():
    """Create the gene_pubmed database with required tables"""
    conn = get_db_connection(GENE_PUBMED_DB)
    cursor = conn.cursor()

    # Table for gene to PubMed mapping
    cursor.execute("""
        CREATE TABLE IF NOT EXISTS gene_pubmed (
            tax_id INTEGER,
            gene_id INTEGER,
            pmid INTEGER,
            PRIMARY KEY (gene_id, pmid)
        )
    """)

    # Table for gene information
    cursor.execute("""
        CREATE TABLE IF NOT EXISTS gene_info (
            gene_id INTEGER PRIMARY KEY,
            tax_id INTEGER,
            symbol TEXT,
            name TEXT,
            total_papers INTEGER DEFAULT 0
        )
    """)

    # Table for gene orthologs
    cursor.execute("""
        CREATE TABLE IF NOT EXISTS gene_orthologs (
            tax_id INTEGER,
            gene_id INTEGER,
            other_tax_id INTEGER,
            other_gene_id INTEGER,
            relationship TEXT,
            PRIMARY KEY (gene_id, other_gene_id)
        )
    """)

    # Create indexes
    cursor.execute("CREATE INDEX IF NOT EXISTS idx_gene_id ON gene_pubmed(gene_id)")
    cursor.execute("CREATE INDEX IF NOT EXISTS idx_pmid ON gene_pubmed(pmid)")
    cursor.execute("CREATE INDEX IF NOT EXISTS idx_tax_id ON gene_pubmed(tax_id)")
    cursor.execute("CREATE INDEX IF NOT EXISTS idx_gene_info_tax_id ON gene_info(tax_id)")
    cursor.execute("CREATE INDEX IF NOT EXISTS idx_gene_orthologs_gene ON gene_orthologs(gene_id)")
    cursor.execute("CREATE INDEX IF NOT EXISTS idx_gene_orthologs_other ON gene_orthologs(other_gene_id)")

    conn.commit()
    return conn


def load_gene_filter():
    """Load gene filter set from file if it exists"""
    filter_path = RESULTS_DIR / "human_centric_genes.txt"
    if not filter_path.exists():
        print("No gene filter found - will process all genes")
        return None

    print(f"Loading gene filter from {filter_path}...")
    gene_filter = set()
    with open(filter_path, 'r') as f:
        for line in f:
            try:
                gene_id = int(line.strip())
                gene_filter.add(gene_id)
            except ValueError:
                continue

    print(f"  Loaded {len(gene_filter):,} genes to include")
    return gene_filter


def parse_gene2pubmed(conn, gene_filter=None):
    """Parse gene2pubmed.gz file

    Args:
        conn: Database connection
        gene_filter: Optional set of gene IDs to include (if None, include all)
    """
    try:
        file_path = get_gene_data_path("gene2pubmed.gz")
    except FileNotFoundError:
        print(f"Error: gene2pubmed.gz not found. Run 2_download_gene_data.py first.", file=sys.stderr)
        return

    print(f"Parsing gene2pubmed.gz...")
    file_size = format_file_size(file_path.stat().st_size)
    print(f"  File size: {file_size}")

    data = []
    batch_size = 50000

    with gzip.open(file_path, 'rt', encoding='utf-8') as f:
        # Skip header
        header = next(f)
        print(f"  Header: {header.strip()}")

        line_count = 0
        filtered_count = 0
        for line in f:
            line = line.strip()
            if not line or line.startswith('#'):
                continue

            fields = line.split('\t')
            if len(fields) >= 3:
                try:
                    tax_id = int(fields[0])
                    gene_id = int(fields[1])
                    pmid = int(fields[2])

                    # Apply gene filter if provided
                    if gene_filter is not None and gene_id not in gene_filter:
                        continue

                    data.append((tax_id, gene_id, pmid))
                    filtered_count += 1

                    line_count += 1

                    # Insert in batches
                    if len(data) >= batch_size:
                        cursor = conn.cursor()
                        cursor.executemany(
                            "INSERT OR IGNORE INTO gene_pubmed (tax_id, gene_id, pmid) VALUES (?, ?, ?)",
                            data
                        )
                        conn.commit()
                        print(f"    Processed {line_count:,} lines, kept {filtered_count:,}...")
                        data = []

                except (ValueError, IndexError):
                    continue

    # Insert remaining data
    if data:
        cursor = conn.cursor()
        cursor.executemany(
            "INSERT OR IGNORE INTO gene_pubmed (tax_id, gene_id, pmid) VALUES (?, ?, ?)",
            data
        )
        conn.commit()

    if gene_filter is not None:
        print(f"  Complete: {filtered_count:,} gene-pubmed mappings (filtered from {line_count:,})\n")
    else:
        print(f"  Complete: {line_count:,} gene-pubmed mappings\n")


def parse_gene_info(conn, gene_filter=None):
    """Parse gene_info.gz file

    Args:
        conn: Database connection
        gene_filter: Optional set of gene IDs to include (if None, include all)
    """
    try:
        file_path = get_gene_data_path("gene_info.gz")
    except FileNotFoundError:
        print(f"Error: gene_info.gz not found. Run 2_download_gene_data.py first.", file=sys.stderr)
        return

    print(f"Parsing gene_info.gz...")
    file_size = format_file_size(file_path.stat().st_size)
    print(f"  File size: {file_size}")

    data = []
    batch_size = 50000

    with gzip.open(file_path, 'rt', encoding='utf-8') as f:
        # Skip header
        header = next(f)
        print(f"  Columns: tax_id, GeneID, Symbol, ...")

        line_count = 0
        filtered_count = 0
        for line in f:
            line = line.strip()
            if not line or line.startswith('#'):
                continue

            fields = line.split('\t')
            # Format: tax_id, GeneID, Symbol, LocusTag, Synonyms, dbXrefs, chromosome,
            #         map_location, description, type_of_gene, Symbol_from_nomenclature_authority,
            #         Full_name_from_nomenclature_authority, ...
            if len(fields) >= 9:
                try:
                    tax_id = int(fields[0])
                    gene_id = int(fields[1])

                    # Apply gene filter if provided
                    if gene_filter is not None and gene_id not in gene_filter:
                        continue

                    symbol = fields[2] if fields[2] != '-' else ''
                    # description is at index 8
                    name = fields[8] if len(fields) > 8 and fields[8] != '-' else ''

                    data.append((gene_id, tax_id, symbol, name))
                    filtered_count += 1

                    line_count += 1

                    # Insert in batches
                    if len(data) >= batch_size:
                        cursor = conn.cursor()
                        cursor.executemany(
                            "INSERT OR REPLACE INTO gene_info (gene_id, tax_id, symbol, name) VALUES (?, ?, ?, ?)",
                            data
                        )
                        conn.commit()
                        print(f"    Processed {line_count:,} lines, kept {filtered_count:,}...")
                        data = []

                except (ValueError, IndexError):
                    continue

    # Insert remaining data
    if data:
        cursor = conn.cursor()
        cursor.executemany(
            "INSERT OR REPLACE INTO gene_info (gene_id, tax_id, symbol, name) VALUES (?, ?, ?, ?)",
            data
        )
        conn.commit()

    if gene_filter is not None:
        print(f"  Complete: {filtered_count:,} gene info records (filtered from {line_count:,})\n")
    else:
        print(f"  Complete: {line_count:,} gene info records\n")


def parse_gene_orthologs(conn):
    """Parse gene_orthologs.gz file"""
    try:
        file_path = get_gene_data_path("gene_orthologs.gz")
    except FileNotFoundError:
        print(f"Error: gene_orthologs.gz not found. Run 2_download_gene_data.py first.", file=sys.stderr)
        return

    print(f"Parsing gene_orthologs.gz...")
    file_size = format_file_size(file_path.stat().st_size)
    print(f"  File size: {file_size}")

    data = []
    batch_size = 50000

    with gzip.open(file_path, 'rt', encoding='utf-8') as f:
        # Skip header
        header = next(f)
        print(f"  Header: {header.strip()}")

        line_count = 0
        for line in f:
            line = line.strip()
            if not line or line.startswith('#'):
                continue

            fields = line.split('\t')
            # Format: tax_id, GeneID, relationship, Other_tax_id, Other_GeneID
            if len(fields) >= 5:
                try:
                    tax_id = int(fields[0])
                    gene_id = int(fields[1])
                    relationship = fields[2]
                    other_tax_id = int(fields[3])
                    other_gene_id = int(fields[4])

                    data.append((tax_id, gene_id, other_tax_id, other_gene_id, relationship))

                    line_count += 1

                    # Insert in batches
                    if len(data) >= batch_size:
                        cursor = conn.cursor()
                        cursor.executemany(
                            "INSERT OR IGNORE INTO gene_orthologs "
                            "(tax_id, gene_id, other_tax_id, other_gene_id, relationship) "
                            "VALUES (?, ?, ?, ?, ?)",
                            data
                        )
                        conn.commit()
                        print(f"    Processed {line_count:,} lines...")
                        data = []

                except (ValueError, IndexError):
                    continue

    # Insert remaining data
    if data:
        cursor = conn.cursor()
        cursor.executemany(
            "INSERT OR IGNORE INTO gene_orthologs "
            "(tax_id, gene_id, other_tax_id, other_gene_id, relationship) "
            "VALUES (?, ?, ?, ?, ?)",
            data
        )
        conn.commit()

    print(f"  Complete: {line_count:,} ortholog relationships\n")


def compute_total_papers(conn):
    """Compute and update total_papers for each gene"""
    print("Computing total papers per gene...")
    cursor = conn.cursor()

    # Calculate total papers per gene
    cursor.execute("""
        UPDATE gene_info
        SET total_papers = (
            SELECT COUNT(DISTINCT pmid)
            FROM gene_pubmed
            WHERE gene_pubmed.gene_id = gene_info.gene_id
        )
    """)
    conn.commit()

    # Get statistics
    cursor.execute("SELECT COUNT(*) FROM gene_info WHERE total_papers > 0")
    genes_with_papers = cursor.fetchone()[0]
    print(f"  Updated total_papers for {genes_with_papers:,} genes\n")


def print_database_statistics(conn):
    """Print summary statistics for the database"""
    cursor = conn.cursor()

    print("=" * 70)
    print("Database Statistics:")
    print("=" * 70)

    # Gene-PubMed mappings
    cursor.execute("SELECT COUNT(*) FROM gene_pubmed")
    total_mappings = cursor.fetchone()[0]
    print(f"Gene-PubMed mappings: {total_mappings:,}")

    cursor.execute("SELECT COUNT(DISTINCT gene_id) FROM gene_pubmed")
    unique_genes = cursor.fetchone()[0]
    print(f"Unique genes: {unique_genes:,}")

    cursor.execute("SELECT COUNT(DISTINCT pmid) FROM gene_pubmed")
    unique_pmids = cursor.fetchone()[0]
    print(f"Unique PMIDs: {unique_pmids:,}")

    cursor.execute("SELECT COUNT(DISTINCT tax_id) FROM gene_pubmed")
    unique_species = cursor.fetchone()[0]
    print(f"Unique species: {unique_species:,}")

    # Gene info
    cursor.execute("SELECT COUNT(*) FROM gene_info")
    gene_info_count = cursor.fetchone()[0]
    print(f"\nGene info records: {gene_info_count:,}")

    # Orthologs
    cursor.execute("SELECT COUNT(*) FROM gene_orthologs")
    ortholog_count = cursor.fetchone()[0]
    print(f"Ortholog relationships: {ortholog_count:,}")

    # Human-specific stats
    cursor.execute("SELECT COUNT(DISTINCT gene_id) FROM gene_pubmed WHERE tax_id = 9606")
    human_genes = cursor.fetchone()[0]
    print(f"\nHuman genes with publications: {human_genes:,}")

    # Database size
    db_size = GENE_PUBMED_DB.stat().st_size
    print(f"\nDatabase size: {format_file_size(db_size)}")
    print("=" * 70)


def main():
    """Main entry point"""
    print("=" * 70)
    print("Parsing Gene Data Files")
    print("=" * 70)
    print()

    ensure_directories()

    # Load gene filter
    gene_filter = load_gene_filter()

    # Create database
    conn = create_database()

    try:
        # Parse each file
        parse_gene2pubmed(conn, gene_filter)
        parse_gene_info(conn, gene_filter)
        parse_gene_orthologs(conn)

        # Compute total papers for each gene
        compute_total_papers(conn)

        # Print statistics
        print_database_statistics(conn)

    finally:
        conn.close()

    # Finalize database - set proper permissions
    finalize_database(GENE_PUBMED_DB)

    print(f"\nDatabase created: {GENE_PUBMED_DB}")


if __name__ == "__main__":
    main()
