#!/usr/bin/env python3
"""
Download gene-related data files from NCBI FTP.

Downloads:
- gene2pubmed.gz: Gene ID to PubMed ID mapping
- gene_info.gz: Gene information (symbols, names)
- gene_orthologs.gz: Ortholog relationships between genes

Output: Files saved to /results/temp_downloads/
"""
import sys
import urllib.request
import urllib.error
from pathlib import Path
from utils import DATA_DIR, RESULTS_DIR, ensure_directories, format_file_size


# NCBI FTP URLs
NCBI_GENE_FTP = "https://ftp.ncbi.nih.gov/gene/DATA/"
NCBI_GENE_INFO_MAMMALIA = "https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/Mammalia/All_Mammalia.gene_info.gz"
FILES_TO_DOWNLOAD = {
    "gene2pubmed.gz": NCBI_GENE_FTP + "gene2pubmed.gz",
    "gene_info.gz": NCBI_GENE_INFO_MAMMALIA,  # Use mammalian-only gene info
    "gene_orthologs.gz": NCBI_GENE_FTP + "gene_orthologs.gz"
}


def download_file(url: str, output_path: Path, chunk_size: int = 8192):
    """Download a file with progress indication"""
    print(f"Downloading: {url}")
    print(f"  -> {output_path}")

    try:
        with urllib.request.urlopen(url) as response:
            total_size = int(response.headers.get('content-length', 0))
            downloaded = 0

            with open(output_path, 'wb') as f:
                while True:
                    chunk = response.read(chunk_size)
                    if not chunk:
                        break
                    f.write(chunk)
                    downloaded += len(chunk)

                    # Print progress every 10MB
                    if downloaded % (10 * 1024 * 1024) == 0 or downloaded == total_size:
                        if total_size > 0:
                            percent = (downloaded / total_size) * 100
                            print(f"  Progress: {format_file_size(downloaded)} / "
                                  f"{format_file_size(total_size)} ({percent:.1f}%)")
                        else:
                            print(f"  Downloaded: {format_file_size(downloaded)}")

        final_size = output_path.stat().st_size
        print(f"  Complete: {format_file_size(final_size)}\n")
        return True

    except urllib.error.URLError as e:
        print(f"  Error downloading {url}: {e}", file=sys.stderr)
        if output_path.exists():
            output_path.unlink()
        return False
    except Exception as e:
        print(f"  Unexpected error: {e}", file=sys.stderr)
        if output_path.exists():
            output_path.unlink()
        return False


def download_all_files(force: bool = False):
    """Download all required gene data files"""
    ensure_directories()

    print("=" * 70)
    print("Downloading NCBI Gene Data Files")
    print("=" * 70)
    print()

    success_count = 0
    skip_count = 0

    # Download to /results/temp_downloads
    download_dir = RESULTS_DIR / "temp_downloads"

    for filename, url in FILES_TO_DOWNLOAD.items():
        output_path = download_dir / filename

        # Check if file already exists
        if output_path.exists() and not force:
            file_size = output_path.stat().st_size
            print(f"File already exists: {filename} ({format_file_size(file_size)})")
            print(f"  Skipping download. Use --force to re-download.\n")
            skip_count += 1
            continue

        # Download the file
        if download_file(url, output_path):
            success_count += 1
        else:
            print(f"Failed to download {filename}\n", file=sys.stderr)

    # Summary
    print("=" * 70)
    print(f"Download Summary:")
    print(f"  Successfully downloaded: {success_count}")
    print(f"  Skipped (already exist): {skip_count}")
    print(f"  Failed: {len(FILES_TO_DOWNLOAD) - success_count - skip_count}")
    print("=" * 70)

    # List all downloaded files with sizes
    print("\nFiles in download directory:")
    for filename in FILES_TO_DOWNLOAD.keys():
        file_path = download_dir / filename
        if file_path.exists():
            size = format_file_size(file_path.stat().st_size)
            print(f"  {filename}: {size}")
        else:
            print(f"  {filename}: NOT FOUND")


def main():
    """Main entry point"""
    # Check for --force flag
    force = "--force" in sys.argv or "-f" in sys.argv

    if force:
        print("Force mode enabled: Will re-download existing files\n")

    download_all_files(force=force)


if __name__ == "__main__":
    main()
