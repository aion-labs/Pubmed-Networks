"""
Utility functions for PubMed gene network analysis
"""
import sqlite3
import os
import gzip
from pathlib import Path
from typing import Optional, Dict, List, Set, Tuple
import xml.etree.ElementTree as ET


# Folder paths
DATA_DIR = Path("/data")
SCRATCH_DIR = Path("/scratch")
RESULTS_DIR = Path("/results")
CODE_DIR = Path("/code")

# Database paths - write to /results for Code Ocean persistence
MESH_PUBMED_DB = RESULTS_DIR / "mesh_pubmed.db"
GENE_PUBMED_DB = RESULTS_DIR / "gene_pubmed.db"

# Common taxonomy IDs
TAX_IDS = {
    "human": 9606,
    "mouse": 10090,
    "rat": 10116,
    "zebrafish": 7955,
    "fly": 7227,
    "worm": 6239,
    "yeast": 4932
}


def ensure_directories():
    """Ensure all required directories exist"""
    SCRATCH_DIR.mkdir(exist_ok=True)
    RESULTS_DIR.mkdir(exist_ok=True)
    (RESULTS_DIR / "partial_extracts").mkdir(exist_ok=True)
    (RESULTS_DIR / "temp_downloads").mkdir(exist_ok=True)


def get_db_connection(db_path: Path) -> sqlite3.Connection:
    """Get a database connection with optimizations"""
    conn = sqlite3.connect(str(db_path))
    conn.execute("PRAGMA journal_mode=WAL")
    conn.execute("PRAGMA synchronous=NORMAL")
    conn.execute("PRAGMA cache_size=-64000")  # 64MB cache

    # Set file permissions to be readable by all
    try:
        os.chmod(str(db_path), 0o644)
    except Exception:
        pass  # Ignore permission errors

    return conn


def finalize_database(db_path: Path):
    """
    Finalize database after creation - set proper permissions and clean up WAL files.
    Call this after closing the database connection.
    """
    # Set database file permissions to be readable by all
    try:
        os.chmod(str(db_path), 0o644)
        print(f"✓ Set permissions on {db_path.name} to be readable by all users")
    except Exception as e:
        print(f"⚠ Could not set permissions on {db_path.name}: {e}")

    # Also set permissions on WAL and SHM files if they exist
    for suffix in ['-wal', '-shm']:
        wal_file = Path(str(db_path) + suffix)
        if wal_file.exists():
            try:
                os.chmod(str(wal_file), 0o644)
            except Exception:
                pass


def parse_pubmed_xml_year(article: ET.Element) -> Optional[int]:
    """
    Extract publication year from PubMed XML article element.
    Tries multiple date fields in order of preference.
    """
    # Try JournalIssue PubDate first
    journal_issue = article.find(".//JournalIssue/PubDate")
    if journal_issue is not None:
        year_elem = journal_issue.find("Year")
        if year_elem is not None and year_elem.text:
            try:
                return int(year_elem.text)
            except ValueError:
                pass

        # Try MedlineDate (e.g., "2020 Jan-Feb")
        medline_date = journal_issue.find("MedlineDate")
        if medline_date is not None and medline_date.text:
            try:
                year = int(medline_date.text.split()[0])
                return year
            except (ValueError, IndexError):
                pass

    # Try ArticleDate
    article_date = article.find(".//ArticleDate")
    if article_date is not None:
        year_elem = article_date.find("Year")
        if year_elem is not None and year_elem.text:
            try:
                return int(year_elem.text)
            except ValueError:
                pass

    # Try DateCompleted as fallback
    date_completed = article.find(".//DateCompleted")
    if date_completed is not None:
        year_elem = date_completed.find("Year")
        if year_elem is not None and year_elem.text:
            try:
                return int(year_elem.text)
            except ValueError:
                pass

    return None


def parse_pubmed_xml_title(article: ET.Element) -> str:
    """Extract article title from PubMed XML"""
    title_elem = article.find(".//ArticleTitle")
    if title_elem is not None:
        # Get text including any inline elements
        title = ''.join(title_elem.itertext()).strip()
        return title if title else "No title available"
    return "No title available"


def parse_pubmed_xml_mesh(article: ET.Element) -> List[str]:
    """Extract MeSH terms from PubMed XML article"""
    mesh_terms = []
    mesh_heading_list = article.find(".//MeshHeadingList")

    if mesh_heading_list is not None:
        for mesh_heading in mesh_heading_list.findall("MeshHeading"):
            descriptor = mesh_heading.find("DescriptorName")
            if descriptor is not None and descriptor.text:
                mesh_terms.append(descriptor.text)

    return mesh_terms


def parse_pubmed_xml_pmid(article: ET.Element) -> Optional[int]:
    """Extract PMID from PubMed XML article"""
    pmid_elem = article.find(".//PMID")
    if pmid_elem is not None and pmid_elem.text:
        try:
            return int(pmid_elem.text)
        except ValueError:
            pass
    return None


def parse_gz_file(file_path: Path, delimiter: str = '\t',
                  skip_header: bool = True) -> List[List[str]]:
    """Parse a gzipped tab-delimited file"""
    data = []
    with gzip.open(file_path, 'rt', encoding='utf-8') as f:
        if skip_header:
            next(f)  # Skip header line
        for line in f:
            line = line.strip()
            if line and not line.startswith('#'):
                fields = line.split(delimiter)
                data.append(fields)
    return data


def batch_insert(conn: sqlite3.Connection, table: str, columns: List[str],
                 data: List[Tuple], batch_size: int = 10000):
    """Efficiently insert data in batches"""
    placeholders = ','.join(['?' for _ in columns])
    columns_str = ','.join(columns)
    query = f"INSERT OR IGNORE INTO {table} ({columns_str}) VALUES ({placeholders})"

    cursor = conn.cursor()
    for i in range(0, len(data), batch_size):
        batch = data[i:i + batch_size]
        cursor.executemany(query, batch)
    conn.commit()


def get_gene_symbol(conn: sqlite3.Connection, gene_id: int) -> str:
    """Get gene symbol from gene_info table, fallback to gene ID"""
    cursor = conn.cursor()
    cursor.execute("SELECT symbol FROM gene_info WHERE gene_id = ?", (gene_id,))
    result = cursor.fetchone()
    if result and result[0]:
        return result[0]
    return f"Gene_{gene_id}"


def get_gene_name(conn: sqlite3.Connection, gene_id: int) -> str:
    """Get gene name from gene_info table"""
    cursor = conn.cursor()
    cursor.execute("SELECT name FROM gene_info WHERE gene_id = ?", (gene_id,))
    result = cursor.fetchone()
    if result and result[0]:
        return result[0]
    return ""


def get_gene_tax_id(conn: sqlite3.Connection, gene_id: int) -> Optional[int]:
    """Get taxonomy ID for a gene"""
    cursor = conn.cursor()
    cursor.execute("SELECT tax_id FROM gene_info WHERE gene_id = ?", (gene_id,))
    result = cursor.fetchone()
    if result:
        return result[0]
    return None


def get_tax_name(tax_id: int) -> str:
    """Get common name for taxonomy ID"""
    tax_name_map = {v: k for k, v in TAX_IDS.items()}
    return tax_name_map.get(tax_id, f"tax_{tax_id}")


def format_file_size(size_bytes: int) -> str:
    """Format bytes as human-readable file size"""
    for unit in ['B', 'KB', 'MB', 'GB']:
        if size_bytes < 1024.0:
            return f"{size_bytes:.1f} {unit}"
        size_bytes /= 1024.0
    return f"{size_bytes:.1f} TB"


def create_result_directory(mesh_term: str, year_start: int, year_end: int,
                            organism_mode: str) -> Path:
    """Create and return result directory for this analysis"""
    # Clean mesh term for filesystem
    clean_mesh = mesh_term.replace(' ', '_').replace('/', '_')
    dir_name = f"{clean_mesh}_{year_start}_{year_end}_{organism_mode}"
    result_dir = RESULTS_DIR / dir_name
    result_dir.mkdir(exist_ok=True, parents=True)
    return result_dir


def pubmed_url(pmid: int) -> str:
    """Generate PubMed URL for a given PMID"""
    return f"https://pubmed.ncbi.nlm.nih.gov/{pmid}/"


def progress_bar(iterable, total: Optional[int] = None, desc: str = "Processing"):
    """Simple progress indicator"""
    try:
        from tqdm import tqdm
        return tqdm(iterable, total=total, desc=desc)
    except ImportError:
        # Fallback if tqdm not available
        return iterable
