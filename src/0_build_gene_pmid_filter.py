#!/usr/bin/env python3
"""
Build filtered sets of genes and PMIDs for human-centric analysis.

This script:
1. Identifies human genes (tax_id 9606)
2. Identifies non-human genes that have orthologs mapping to human genes
3. Extracts PMIDs associated with these genes
4. Saves the filtered gene and PMID sets for use in subsequent steps

Output:
- /results/human_centric_genes.txt: Gene IDs to include
- /results/human_centric_pmids.txt: PMIDs to include
"""
import sys
import gzip
from pathlib import Path
from utils import DATA_DIR, RESULTS_DIR, ensure_directories, format_file_size

HUMAN_TAX_ID = 9606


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


def load_human_genes():
    """Load all human gene IDs from gene_info"""
    print("Loading human genes from gene_info.gz (Mammalia)...")
    human_genes = set()

    gene_info_path = get_gene_data_path("gene_info.gz")
    with gzip.open(gene_info_path, 'rt', encoding='utf-8') as f:
        next(f)  # Skip header
        for line in f:
            fields = line.strip().split('\t')
            if len(fields) >= 2:
                try:
                    tax_id = int(fields[0])
                    if tax_id == HUMAN_TAX_ID:
                        gene_id = int(fields[1])
                        human_genes.add(gene_id)
                except (ValueError, IndexError):
                    continue

    print(f"  Found {len(human_genes):,} human genes")
    return human_genes


def load_mammalian_tax_ids():
    """Load all mammalian taxonomy IDs from gene_info (to restrict orthologs)"""
    print("Loading mammalian taxonomy IDs from gene_info.gz...")
    mammalian_tax_ids = set()

    gene_info_path = get_gene_data_path("gene_info.gz")
    with gzip.open(gene_info_path, 'rt', encoding='utf-8') as f:
        next(f)  # Skip header
        for line in f:
            fields = line.strip().split('\t')
            if len(fields) >= 1:
                try:
                    tax_id = int(fields[0])
                    mammalian_tax_ids.add(tax_id)
                except (ValueError, IndexError):
                    continue

    print(f"  Found {len(mammalian_tax_ids):,} mammalian taxonomy IDs")
    return mammalian_tax_ids


def load_genes_with_human_orthologs(human_genes, mammalian_tax_ids):
    """
    Load non-human mammalian genes that have orthologs to human genes.

    Strategy: Only include non-human genes if:
    1. They are from a mammalian organism (in mammalian_tax_ids)
    2. They map to a human gene that exists in our human_genes set

    This ensures we only include mammalian genes relevant for human-centric analysis.
    """
    print("\nLoading mammalian genes with human orthologs from gene_orthologs.gz...")
    ortholog_genes = set()
    skipped_non_mammalian = 0

    orthologs_path = get_gene_data_path("gene_orthologs.gz")
    with gzip.open(orthologs_path, 'rt', encoding='utf-8') as f:
        next(f)  # Skip header
        for line in f:
            fields = line.strip().split('\t')
            if len(fields) >= 5:
                try:
                    tax_id = int(fields[0])
                    gene_id = int(fields[1])
                    other_tax_id = int(fields[3])
                    other_gene_id = int(fields[4])

                    # CRITICAL: Only process lines where tax_id is 9606 OR other_tax_id is 9606
                    # This ensures we only consider human-involved ortholog relationships
                    if tax_id != HUMAN_TAX_ID and other_tax_id != HUMAN_TAX_ID:
                        continue  # Skip non-human to non-human relationships

                    # Case 1: Human gene (primary) → Non-human gene (ortholog)
                    if tax_id == HUMAN_TAX_ID and other_tax_id != HUMAN_TAX_ID:
                        # ONLY include if the non-human organism is mammalian
                        if other_tax_id not in mammalian_tax_ids:
                            skipped_non_mammalian += 1
                            continue
                        # Verify the human gene exists in our set
                        if gene_id in human_genes:
                            ortholog_genes.add(other_gene_id)

                    # Case 2: Non-human gene (primary) → Human gene (ortholog)
                    elif tax_id != HUMAN_TAX_ID and other_tax_id == HUMAN_TAX_ID:
                        # ONLY include if the non-human organism is mammalian
                        if tax_id not in mammalian_tax_ids:
                            skipped_non_mammalian += 1
                            continue
                        # Verify the human ortholog exists in our set
                        if other_gene_id in human_genes:
                            ortholog_genes.add(gene_id)

                except (ValueError, IndexError):
                    continue

    print(f"  Found {len(ortholog_genes):,} mammalian genes with human orthologs")
    print(f"  Skipped {skipped_non_mammalian:,} non-mammalian ortholog relationships")
    return ortholog_genes


def count_human_genes_per_paper():
    """
    Count the number of human genes (tax_id 9606) associated with each paper.
    Returns a dictionary mapping PMID -> gene count.
    """
    print("\nCounting human genes per paper from gene2pubmed.gz...")
    pmid_gene_counts = {}

    gene2pubmed_path = get_gene_data_path("gene2pubmed.gz")
    with gzip.open(gene2pubmed_path, 'rt', encoding='utf-8') as f:
        next(f)  # Skip header
        for line in f:
            fields = line.strip().split('\t')
            if len(fields) >= 3:
                try:
                    tax_id = int(fields[0])
                    pmid = int(fields[2])

                    # Only count human genes
                    if tax_id == HUMAN_TAX_ID:
                        if pmid not in pmid_gene_counts:
                            pmid_gene_counts[pmid] = 0
                        pmid_gene_counts[pmid] += 1

                except (ValueError, IndexError):
                    continue

    print(f"  Found {len(pmid_gene_counts):,} papers with human gene associations")
    return pmid_gene_counts


def calculate_percentile_cutoff(pmid_gene_counts, percentile=99):
    """
    Calculate the cutoff at the given percentile of gene counts.
    Returns the cutoff value and statistics.
    """
    print(f"\nCalculating {percentile}th percentile cutoff...")

    # Get all counts as a sorted list
    counts = sorted(pmid_gene_counts.values())

    if not counts:
        print("  Warning: No gene counts found")
        return None, {}

    # Calculate percentile
    import numpy as np
    cutoff = np.percentile(counts, percentile)

    # Calculate statistics
    stats = {
        "total_papers": len(counts),
        "min_count": min(counts),
        "max_count": max(counts),
        "median_count": np.median(counts),
        "mean_count": np.mean(counts),
        "percentile": percentile,
        "cutoff": cutoff,
        "papers_above_cutoff": sum(1 for c in counts if c > cutoff),
        "papers_below_or_equal_cutoff": sum(1 for c in counts if c <= cutoff)
    }

    print(f"  Statistics:")
    print(f"    Total papers with human genes: {stats['total_papers']:,}")
    print(f"    Min genes per paper: {stats['min_count']}")
    print(f"    Median genes per paper: {stats['median_count']:.1f}")
    print(f"    Mean genes per paper: {stats['mean_count']:.1f}")
    print(f"    Max genes per paper: {stats['max_count']}")
    print(f"    {percentile}th percentile cutoff: {cutoff:.1f}")
    print(f"    Papers to exclude (>{cutoff:.1f} genes): {stats['papers_above_cutoff']:,}")
    print(f"    Papers to keep (≤{cutoff:.1f} genes): {stats['papers_below_or_equal_cutoff']:,}")

    return cutoff, stats


def extract_pmids_for_genes(all_genes, pmid_gene_counts, cutoff):
    """
    Extract PMIDs associated with the filtered gene set.
    Also filters out papers with too many human genes (above cutoff).
    """
    print(f"\nExtracting PMIDs for {len(all_genes):,} genes from gene2pubmed.gz...")
    pmids = set()
    gene_pmid_count = 0
    filtered_by_gene_count = 0

    gene2pubmed_path = get_gene_data_path("gene2pubmed.gz")
    with gzip.open(gene2pubmed_path, 'rt', encoding='utf-8') as f:
        next(f)  # Skip header
        for line in f:
            fields = line.strip().split('\t')
            if len(fields) >= 3:
                try:
                    gene_id = int(fields[1])
                    pmid = int(fields[2])

                    if gene_id in all_genes:
                        # Check if this paper is above the cutoff
                        if pmid in pmid_gene_counts and pmid_gene_counts[pmid] > cutoff:
                            filtered_by_gene_count += 1
                            continue

                        pmids.add(pmid)
                        gene_pmid_count += 1

                except (ValueError, IndexError):
                    continue

    print(f"  Found {len(pmids):,} unique PMIDs from {gene_pmid_count:,} gene-PMID mappings")
    print(f"  Filtered out {filtered_by_gene_count:,} gene-PMID associations from papers with >{cutoff:.1f} human genes")
    return pmids


def save_gene_set(genes, output_path):
    """Save gene set to file"""
    print(f"\nSaving {len(genes):,} genes to {output_path}...")
    with open(output_path, 'w') as f:
        for gene_id in sorted(genes):
            f.write(f"{gene_id}\n")

    size = format_file_size(output_path.stat().st_size)
    print(f"  Saved: {size}")


def save_pmid_set(pmids, output_path):
    """Save PMID set to file"""
    print(f"\nSaving {len(pmids):,} PMIDs to {output_path}...")
    with open(output_path, 'w') as f:
        for pmid in sorted(pmids):
            f.write(f"{pmid}\n")

    size = format_file_size(output_path.stat().st_size)
    print(f"  Saved: {size}")


def main():
    """Main entry point"""
    print("=" * 70)
    print("Building Human-Centric Mammalian Gene and PMID Filter")
    print("=" * 70)
    print()

    ensure_directories()

    # Step 1: Load mammalian taxonomy IDs
    mammalian_tax_ids = load_mammalian_tax_ids()

    # Step 2: Load human genes
    human_genes = load_human_genes()

    # Step 3: Load mammalian genes with human orthologs
    ortholog_genes = load_genes_with_human_orthologs(human_genes, mammalian_tax_ids)

    # Step 4: Combine gene sets
    all_genes = human_genes | ortholog_genes
    print(f"\nTotal genes to include: {len(all_genes):,}")
    print(f"  - Human genes: {len(human_genes):,}")
    print(f"  - Mammalian genes with human orthologs: {len(ortholog_genes):,}")

    # Step 5: Count human genes per paper and calculate 99th percentile cutoff
    pmid_gene_counts = count_human_genes_per_paper()
    cutoff, stats = calculate_percentile_cutoff(pmid_gene_counts, percentile=99)

    # Step 6: Extract PMIDs with filtering
    pmids = extract_pmids_for_genes(all_genes, pmid_gene_counts, cutoff)

    # Step 7: Save filtered sets to /results for Code Ocean persistence
    gene_output = RESULTS_DIR / "human_centric_genes.txt"
    pmid_output = RESULTS_DIR / "human_centric_pmids.txt"

    save_gene_set(all_genes, gene_output)
    save_pmid_set(pmids, pmid_output)

    # Save statistics as well
    import json
    stats_output = RESULTS_DIR / "gene_count_statistics.json"
    with open(stats_output, 'w') as f:
        json.dump(stats, f, indent=2)
    print(f"\nSaved statistics to {stats_output}")

    print("\n" + "=" * 70)
    print("Filter Creation Complete!")
    print("=" * 70)
    print(f"\nThese files will be used to filter:")
    print(f"  1. MeSH extraction: Only PMIDs in {pmid_output.name}")
    print(f"  2. Gene parsing: Only genes in {gene_output.name}")
    print(f"\nPapers with >{cutoff:.1f} human genes have been excluded from the filter.")


if __name__ == "__main__":
    main()
