# Database Filtering Strategy

## Overview

The database generation has been optimized to focus on human-centric gene analysis by filtering both gene and PubMed data. This significantly reduces database size and processing time while maintaining all relevant information for human gene network analysis.

## Filtering Approach

### 1. Gene Filtering (`0_build_gene_pmid_filter.py`)

**Genes Included:**
- All human genes (taxonomy ID 9606): ~193,762 genes
- All non-human genes with human orthologs: ~9,549,631 genes
- **Total genes: ~9.74 million**

**PMIDs Included:**
- All PubMed articles that reference any of the filtered genes
- **Total PMIDs: ~1.27 million** (from ~17.9 million gene-PMID mappings)

**Output Files:**
- `/data/human_centric_genes.txt` (92.5 MB)
- `/data/human_centric_pmids.txt` (10.8 MB)

### 2. MeSH Extraction (`1_extract_mesh_pubmed.py`)

The script now:
1. Loads the PMID filter from `human_centric_pmids.txt`
2. Only extracts articles whose PMID is in the filter set
3. Stores MeSH terms and metadata only for these filtered articles

**Benefits:**
- Processes only ~1.27M articles instead of all ~36M in PubMed
- Dramatically reduces database size
- Faster query performance

### 3. Gene Data Parsing (`3_parse_gene_data.py`)

The script now:
1. Loads the gene filter from `human_centric_genes.txt`
2. Only stores gene-PMID mappings for filtered genes
3. Only stores gene info records for filtered genes

**Benefits:**
- Reduces gene database size
- Focuses on genes relevant to human biology

## Database Statistics

After filtering:
- **MeSH database**: Only articles with gene references
- **Gene database**: Only human genes and genes with human orthologs
- **Coverage**: Complete coverage of human gene literature

## Network Analysis

When running network analyses:
- All genes in the network will be either human genes or have known human orthologs
- Can use `--organism human_only` to restrict to human genes
- Can use `--organism map_to_human` to map orthologs to their human counterparts

## Rationale

This filtering strategy ensures:
1. **Relevance**: Only includes literature relevant to human gene biology
2. **Efficiency**: Reduces processing time from days to hours
3. **Completeness**: No loss of relevant information for human-focused analyses
4. **Flexibility**: Ortholog information preserved for cross-species studies
