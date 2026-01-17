#!/usr/bin/env python3
"""
Master script for PubMed gene co-citation network analysis.

This script handles both initial setup and regular network generation.

Usage:
    # First time setup (creates databases)
    python run_analysis.py --setup

    # Generate network for a MeSH term
    python run_analysis.py --mesh "Chordoma" --year-start 2014 --year-end 2024

    # With custom parameters
    python run_analysis.py --mesh "Breast Neoplasms" --year-start 2010 --year-end 2023 \
        --organism map_to_human --min-papers-per-gene 3 --min-papers-per-edge 2
"""
import sys
import argparse
import subprocess
from pathlib import Path
from datetime import datetime

# Import utilities
from utils import (
    DATA_DIR, MESH_PUBMED_DB, GENE_PUBMED_DB, RESULTS_DIR,
    ensure_directories
)


def check_gene_file_exists(filename):
    """Check if a gene data file exists in either /results/temp_downloads or /data"""
    results_path = RESULTS_DIR / "temp_downloads" / filename
    data_path = DATA_DIR / filename
    return results_path.exists() or data_path.exists()


def check_setup_complete():
    """Check if initial setup has been completed"""
    mesh_db_exists = MESH_PUBMED_DB.exists()
    gene_db_exists = GENE_PUBMED_DB.exists()

    gene_files_exist = all([
        check_gene_file_exists("gene2pubmed.gz"),
        check_gene_file_exists("gene_info.gz"),
        check_gene_file_exists("gene_orthologs.gz")
    ])

    return {
        "mesh_db": mesh_db_exists,
        "gene_db": gene_db_exists,
        "gene_files": gene_files_exist,
        "complete": mesh_db_exists and gene_db_exists and gene_files_exist
    }


def run_command(script_name, args=None, description=""):
    """Run a Python script and handle errors"""
    cmd = [sys.executable, str(Path(__file__).parent / script_name)]
    if args:
        cmd.extend(args)

    print("\n" + "=" * 70)
    print(f"Running: {script_name}")
    if description:
        print(f"Description: {description}")
    print("=" * 70)

    try:
        result = subprocess.run(cmd, check=True)
        print(f"✓ {script_name} completed successfully")
        return True
    except subprocess.CalledProcessError as e:
        print(f"✗ Error running {script_name}: {e}", file=sys.stderr)
        return False
    except Exception as e:
        print(f"✗ Unexpected error: {e}", file=sys.stderr)
        return False


def run_setup(force=False):
    """Run initial setup: extract PubMed data and download/parse gene data"""
    print("\n" + "=" * 70)
    print("INITIAL SETUP")
    print("=" * 70)

    ensure_directories()

    setup_status = check_setup_complete()

    if setup_status["complete"] and not force:
        print("\n✓ Setup already complete!")
        print(f"  - MeSH database: {MESH_PUBMED_DB}")
        print(f"  - Gene database: {GENE_PUBMED_DB}")
        print("\nUse --force-setup to recreate databases.")
        return True

    if force:
        print("\nForce setup enabled: Will recreate all databases")

    # Step 0: Download gene data (needed for filter building)
    if not setup_status["gene_files"] or force:
        print("\n[Step 1/4] Downloading gene data from NCBI...")
        args = ["--force"] if force else []
        if not run_command("2_download_gene_data.py", args,
                          description="Download gene2pubmed, gene_info, gene_orthologs"):
            print("\n✗ Setup failed at Step 1")
            return False
    else:
        print("\n[Step 1/4] Gene files already exist, skipping...")

    # Step 1: Build gene and PMID filters
    print("\n[Step 2/4] Building human-centric gene and PMID filters...")
    if not run_command("0_build_gene_pmid_filter.py",
                      description="Create filtered gene and PMID sets"):
        print("\n✗ Setup failed at Step 2")
        return False

    # Step 2: Extract MeSH-PubMed mappings (using PMID filter)
    if not setup_status["mesh_db"] or force:
        print("\n[Step 3/4] Extracting MeSH-PubMed mappings...")
        if not run_command("1_extract_mesh_pubmed.py",
                          description="Parse PubMed XML files with gene-based filtering"):
            print("\n✗ Setup failed at Step 3")
            return False
    else:
        print("\n[Step 3/4] MeSH database already exists, skipping...")

    # Step 3: Parse gene data (using gene filter)
    if not setup_status["gene_db"] or force:
        print("\n[Step 4/4] Parsing gene data...")
        if not run_command("3_parse_gene_data.py",
                          description="Create gene database with human-centric filtering"):
            print("\n✗ Setup failed at Step 4")
            return False
    else:
        print("\n[Step 4/4] Gene database already exists, skipping...")

    print("\n" + "=" * 70)
    print("✓ SETUP COMPLETE!")
    print("=" * 70)
    print(f"\nDatabases created:")
    print(f"  - {MESH_PUBMED_DB}")
    print(f"  - {GENE_PUBMED_DB}")
    print(f"\nFiltering strategy:")
    print(f"  - Included only human genes and genes with human orthologs")
    print(f"  - Extracted only PubMed articles referencing these genes")
    print(f"\nYou can now run network analyses.")

    return True


def run_analysis(mesh_term, year_start, year_end, organism_mode,
                min_papers_per_gene, min_papers_per_edge):
    """Run complete network analysis pipeline"""

    # Check if setup is complete
    setup_status = check_setup_complete()
    if not setup_status["complete"]:
        print("\n✗ Error: Setup not complete!", file=sys.stderr)
        print("\nMissing components:", file=sys.stderr)
        if not setup_status["mesh_db"]:
            print("  - MeSH database", file=sys.stderr)
        if not setup_status["gene_db"]:
            print("  - Gene database", file=sys.stderr)
        if not setup_status["gene_files"]:
            print("  - Gene data files", file=sys.stderr)
        print("\nRun with --setup flag first:", file=sys.stderr)
        print("  python run_analysis.py --setup", file=sys.stderr)
        return False

    print("\n" + "=" * 70)
    print("GENE CO-CITATION NETWORK ANALYSIS")
    print("=" * 70)
    print(f"\nParameters:")
    print(f"  MeSH term: {mesh_term}")
    print(f"  Year range: {year_start}-{year_end}")
    print(f"  Organism mode: {organism_mode}")
    print(f"  Min papers per gene: {min_papers_per_gene}")
    print(f"  Min papers per edge: {min_papers_per_edge}")

    # Step 4: Build network
    print("\n[Step 1/3] Building network...")
    network_args = [
        "--mesh", mesh_term,
        "--year-start", str(year_start),
        "--year-end", str(year_end),
        "--organism", organism_mode,
        "--min-papers-per-gene", str(min_papers_per_gene),
        "--min-papers-per-edge", str(min_papers_per_edge)
    ]

    if not run_command("4_build_network.py", network_args,
                      description="Build co-citation network"):
        print("\n✗ Analysis failed at Step 1")
        return False

    # Determine output directory
    clean_mesh = mesh_term.replace(' ', '_').replace('/', '_')
    result_dir = RESULTS_DIR / f"{clean_mesh}_{year_start}_{year_end}_{organism_mode}"
    network_json = result_dir / "network_data.json"

    if not network_json.exists():
        print(f"\n✗ Error: Network data not found at {network_json}", file=sys.stderr)
        return False

    # Step 5: Export to DOT
    print("\n[Step 2/3] Exporting to DOT format...")
    if not run_command("5_export_dot.py", [str(network_json)],
                      description="Generate DOT file"):
        print("\n✗ Analysis failed at Step 2")
        return False

    # Step 6: Generate HTML
    print("\n[Step 3/3] Generating HTML visualization...")
    if not run_command("6_generate_html.py", [str(network_json)],
                      description="Create interactive HTML pages"):
        print("\n✗ Analysis failed at Step 3")
        return False

    # Success!
    print("\n" + "=" * 70)
    print("✓ ANALYSIS COMPLETE!")
    print("=" * 70)
    print(f"\nOutput directory: {result_dir}")
    print(f"\nGenerated files:")
    print(f"  - network_data.json  (Network data)")
    print(f"  - network.dot        (DOT format for visualization)")
    print(f"  - index.html         (Main page - open this in a browser)")
    print(f"  - gene_*.html        (Per-gene paper lists)")
    print(f"  - edge_*.html        (Per-edge shared papers)")

    print(f"\nTo view results:")
    print(f"  Open in browser: {result_dir / 'index.html'}")

    return True


def main():
    parser = argparse.ArgumentParser(
        description="PubMed Gene Co-citation Network Analysis",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  # First time setup
  python run_analysis.py --setup

  # Generate network (after setup)
  python run_analysis.py --mesh "Chordoma" --year-start 2014 --year-end 2024

  # With custom parameters
  python run_analysis.py --mesh "Breast Neoplasms" --year-start 2010 --year-end 2023 \\
      --organism map_to_human --min-papers-per-gene 3 --min-papers-per-edge 2

  # Check setup status
  python run_analysis.py --check-setup
        """
    )

    # Setup options
    parser.add_argument("--setup", action="store_true",
                       help="Run initial setup (extract PubMed data, download gene data)")
    parser.add_argument("--force-setup", action="store_true",
                       help="Force re-run setup even if databases exist")
    parser.add_argument("--check-setup", action="store_true",
                       help="Check if setup is complete")

    # Analysis parameters
    parser.add_argument("--mesh", type=str,
                       help="MeSH term (e.g., 'Chordoma', 'Breast Neoplasms')")
    parser.add_argument("--year-start", type=int,
                       help="Start year for publications")
    parser.add_argument("--year-end", type=int,
                       help="End year for publications")
    parser.add_argument("--organism", default="human_only",
                       choices=["human_only", "map_to_human"],
                       help="Organism filtering mode (default: human_only)")
    parser.add_argument("--min-papers-per-gene", type=int, default=2,
                       help="Minimum papers per gene (default: 2)")
    parser.add_argument("--min-papers-per-edge", type=int, default=2,
                       help="Minimum shared papers per edge (default: 2)")

    args = parser.parse_args()

    # Check if no arguments provided
    if len(sys.argv) == 1:
        parser.print_help()
        sys.exit(0)

    # Handle check-setup
    if args.check_setup:
        print("\nChecking setup status...")
        status = check_setup_complete()
        print(f"\nMeSH database: {'✓' if status['mesh_db'] else '✗'} {MESH_PUBMED_DB}")
        print(f"Gene database: {'✓' if status['gene_db'] else '✗'} {GENE_PUBMED_DB}")
        print(f"Gene files: {'✓' if status['gene_files'] else '✗'} (gene2pubmed.gz, gene_info.gz, gene_orthologs.gz)")

        if status['complete']:
            print("\n✓ Setup is complete! You can run analyses.")
        else:
            print("\n✗ Setup is incomplete. Run with --setup flag:")
            print("  python run_analysis.py --setup")
        sys.exit(0 if status['complete'] else 1)

    # Handle setup
    if args.setup or args.force_setup:
        success = run_setup(force=args.force_setup)
        sys.exit(0 if success else 1)

    # Handle analysis
    if args.mesh and args.year_start and args.year_end:
        success = run_analysis(
            mesh_term=args.mesh,
            year_start=args.year_start,
            year_end=args.year_end,
            organism_mode=args.organism,
            min_papers_per_gene=args.min_papers_per_gene,
            min_papers_per_edge=args.min_papers_per_edge
        )
        sys.exit(0 if success else 1)

    # If we get here, required arguments are missing
    print("\n✗ Error: Missing required arguments for analysis", file=sys.stderr)
    print("\nFor analysis, you must provide:", file=sys.stderr)
    print("  --mesh <term>", file=sys.stderr)
    print("  --year-start <year>", file=sys.stderr)
    print("  --year-end <year>", file=sys.stderr)
    print("\nRun with --help for more information", file=sys.stderr)
    sys.exit(1)


if __name__ == "__main__":
    main()
