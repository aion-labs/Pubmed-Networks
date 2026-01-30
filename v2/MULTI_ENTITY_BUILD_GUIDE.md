# Multi-Entity Database Build Guide

This guide explains how to build the complete multi-entity database infrastructure for gene-cell-drug co-citation network analysis.

## Overview

The multi-entity system extends the existing gene-only network to include **cell types** and **drugs**, enabling comprehensive analysis of co-citations across all three entity types.

### Architecture

```
PubMed XML files (1,167 files, Dec 2023)
    ↓
Smart Filtering: Include if (gene-associated) OR (has cell/drug MeSH term)
    ↓
mesh_pubmed_multi_entity.db
    ├── Gene PMIDs (1.24M from human_centric_pmids.txt)
    ├── Cell PMIDs (papers mentioning 208 cell type MeSH terms)
    └── Drug PMIDs (papers mentioning 1,313 drug MeSH terms)
    ↓
┌──────────────┬───────────────┬──────────────┐
│              │               │              │
cell_pubmed.db  gene_pubmed.db  drug_pubmed.db
266 cell types  (existing)      1,073 drugs
```

## Prerequisites

### Required Files

1. **PubMed XML files**: `data/pubmed-Dec-2023/` (1,167 compressed XML files)
2. **Drug mappings**: `data/drug.target.interaction_with_mesh.tsv` (1,313 unique MeSH drug terms)
3. **MeSH descriptors**: `desc2026.xml` or `data/desc2026.xml`
4. **Cell Ontology**: `cl.owl` or `data/cl.owl`
5. **Gene PMID filter**: `data/human_centric_pmids.txt` (1.24M gene-associated PMIDs)

### Python Dependencies

- Python 3.7+
- tqdm
- xml.etree.ElementTree
- sqlite3

## Quick Start

### Test Mode (Recommended First)

Process only XML files 1000-1010 to validate the setup:

```bash
cd /root/capsule
./code/build_multi_entity_databases.sh --test
```

**Expected Results:**
- mesh_pubmed_multi_entity_test.db: 44,559 PMIDs, 54.7 MB
- cell_pubmed_test.db: 266 cell types, 20,031 PMIDs
- drug_pubmed_test.db: 1,073 drugs, 26,752 PMIDs

**Duration:** ~3-5 minutes

### Production Mode

Process all 1,167 XML files:

```bash
cd /root/capsule
./code/build_multi_entity_databases.sh
```

**Expected Results:**
- mesh_pubmed_multi_entity.db: ~1.3-1.5M PMIDs, ~6-8 GB
- cell_pubmed.db: ~266 cell types, ~200K-500K PMIDs
- drug_pubmed.db: ~1,073 drugs, ~300K-600K PMIDs

**Duration:** ~5-6 hours (based on test timing: 13.65 sec/file × 1,167 files)

## Manual Step-by-Step Build

If you prefer to run each step manually:

### Step 1: Generate Cell Type Mappings

```bash
cd /root/capsule

# Create symlinks if needed
ln -sf data/desc2026.xml desc2026.xml
ln -sf data/cl.owl cl.owl

# Run mapping script
python code/mesh_cl_matcher.py
```

**Output:** `MeSH_CL_Comparison_Report.csv` (208 unique MeSH cell terms → 298 CL mappings)

### Step 2: Build mesh_pubmed_multi_entity.db

```bash
# Test mode (files 1000-1010)
python code/1_extract_mesh_pubmed_multi_entity.py --test

# Production mode (all files)
python code/1_extract_mesh_pubmed_multi_entity.py
```

**Features:**
- Smart filtering: Include PMIDs if (gene-associated) OR (has cell/drug MeSH term)
- Single-pass XML parsing for efficiency
- Resume capability (TSV files kept in `/results/pubmed_multi_entity_tsv`)

### Step 3: Build cell_pubmed.db

```bash
# Test mode
python code/build_cell_pubmed_db.py \
    --mesh-db results/mesh_pubmed_multi_entity_test.db \
    --cell-csv MeSH_CL_Comparison_Report.csv \
    --output results/cell_pubmed_test.db

# Production mode
python code/build_cell_pubmed_db.py \
    --mesh-db results/mesh_pubmed_multi_entity.db \
    --cell-csv MeSH_CL_Comparison_Report.csv \
    --output results/cell_pubmed.db
```

**Features:**
- Excludes generic terms: "Cells, Cultured", "Cells", "Cell Line", "Cell-Free System"
- Handles one-to-many MeSH→CL mappings
- Indexed for fast queries

**Options:**
- `--include-generic`: Include generic cell terms (not recommended)

### Step 4: Build drug_pubmed.db

```bash
# Test mode
python code/build_drug_pubmed_db.py \
    --mesh-db results/mesh_pubmed_multi_entity_test.db \
    --drug-tsv data/drug.target.interaction_with_mesh.tsv \
    --desc-xml desc2026.xml \
    --output results/drug_pubmed_test.db

# Production mode
python code/build_drug_pubmed_db.py \
    --mesh-db results/mesh_pubmed_multi_entity.db \
    --drug-tsv data/drug.target.interaction_with_mesh.tsv \
    --desc-xml desc2026.xml \
    --output results/drug_pubmed.db
```

**Features:**
- Maps MESH_ID → MeSH term names automatically
- Aggregates target genes for each drug
- Indexed for fast queries

**Options:**
- `--filter-d-category`: Only include D-category (therapeutic) drugs

## Database Schemas

### mesh_pubmed_multi_entity.db

```sql
-- Article metadata
CREATE TABLE pubmed_articles (
    pmid INTEGER PRIMARY KEY,
    year INTEGER,
    title TEXT
);

-- MeSH term to PMID mappings
CREATE TABLE mesh_pubmed (
    mesh_term TEXT,
    pmid INTEGER,
    PRIMARY KEY (mesh_term, pmid)
);
```

### cell_pubmed.db

```sql
-- Cell type to PMID mappings
CREATE TABLE cell_pubmed (
    cell_id TEXT,        -- Cell Ontology ID (e.g., "CL_0000084")
    pmid INTEGER,
    PRIMARY KEY (cell_id, pmid)
);

-- Cell type metadata
CREATE TABLE cell_info (
    cell_id TEXT PRIMARY KEY,
    cl_label TEXT,       -- Cell Ontology label
    mesh_id TEXT,        -- MeSH ID
    mesh_name TEXT,      -- MeSH descriptor name
    mesh_tree TEXT       -- MeSH tree numbers
);
```

### drug_pubmed.db

```sql
-- Drug to PMID mappings
CREATE TABLE drug_pubmed (
    drug_id TEXT,        -- Normalized drug name
    pmid INTEGER,
    PRIMARY KEY (drug_id, pmid)
);

-- Drug metadata
CREATE TABLE drug_info (
    drug_id TEXT PRIMARY KEY,
    drug_name TEXT,      -- Original drug name
    mesh_id TEXT,        -- MeSH ID
    mesh_tree TEXT,      -- MeSH tree numbers
    target_genes TEXT    -- Comma-separated target gene symbols
);
```

## Performance Optimization

### Resume Capability

If the extraction is interrupted, simply re-run the script. It will skip already-processed XML files by checking for existing TSV files in `/results/pubmed_multi_entity_tsv/`.

### Parallel Processing

The current implementation uses single-threaded processing for simplicity. For faster extraction, you could modify `1_extract_mesh_pubmed_multi_entity.py` to use multiprocessing, but be aware of:
- Increased memory usage
- Database locking issues
- Complexity in error handling

### Memory Usage

Expected peak memory usage:
- Gene PMID set: ~50 MB (1.24M integers)
- MeSH term set: ~100 KB (1,521 strings)
- XML parsing: ~100-200 MB per file
- Total: ~200-300 MB

## Troubleshooting

### Error: "human_centric_pmids.txt not found"

```bash
# Copy from data directory
cp data/human_centric_pmids.txt /results/
```

Or let the script run without it (will include all PMIDs with cell/drug MeSH terms).

### Error: "desc2026.xml not found"

```bash
# Create symlink
ln -sf data/desc2026.xml desc2026.xml
```

### Error: "cl.owl not found"

```bash
# Create symlink
ln -sf data/cl.owl cl.owl
```

### Database is very large

The production database can be 6-8 GB. To reduce size:
- Only process specific XML files (modify script to select file ranges)
- Use `--filter-d-category` for drugs (reduces drug count)
- Increase minimum paper thresholds in network building

### Slow performance

Expected timing:
- ~13.65 seconds per XML file
- 1,167 files × 13.65 sec = ~4.4 hours
- Plus database loading time (~30-60 minutes)
- Total: ~5-6 hours

## Next Steps

After building the databases, you can:

1. **Build multi-entity networks**:
   ```bash
   python code/4_build_multi_entity_network.py \
       --mesh "Psoriasis" \
       --year-start 2014 \
       --year-end 2024 \
       --entity-types gene cell drug
   ```

2. **Query databases directly**:
   ```python
   import sqlite3

   # Find all drugs for a condition
   conn = sqlite3.connect('results/drug_pubmed.db')
   cursor = conn.execute("""
       SELECT d.drug_name, COUNT(dp.pmid) as pmid_count
       FROM drug_info d
       JOIN drug_pubmed dp ON d.drug_id = dp.drug_id
       GROUP BY d.drug_id
       ORDER BY pmid_count DESC
       LIMIT 10
   """)
   ```

3. **Export for visualization**:
   ```bash
   python code/5_export_dot.py
   python code/6_generate_html_multi_entity.py
   ```

## Files Created

### Scripts
- `code/1_extract_mesh_pubmed_multi_entity.py` - Multi-entity MeSH extraction
- `code/build_cell_pubmed_db.py` - Cell database builder
- `code/build_drug_pubmed_db.py` - Drug database builder
- `code/build_multi_entity_databases.sh` - Automated build script
- `code/mesh_cl_matcher.py` - Cell type mapping (existing)

### Data Files
- `MeSH_CL_Comparison_Report.csv` - Cell type mappings (208 unique terms)
- `MeSH_CL_Comparison_Report.md` - Human-readable mapping report

### Databases (Test Mode)
- `results/mesh_pubmed_multi_entity_test.db` - Test MeSH-PubMed database
- `results/cell_pubmed_test.db` - Test cell database
- `results/drug_pubmed_test.db` - Test drug database

### Databases (Production Mode)
- `results/mesh_pubmed_multi_entity.db` - Production MeSH-PubMed database
- `results/cell_pubmed.db` - Production cell database
- `results/drug_pubmed.db` - Production drug database

### Intermediate Files
- `results/pubmed_multi_entity_tsv/` - TSV files for resume capability

## Key Design Decisions

### Generic Term Exclusion for Cells

The following cell terms are excluded by default as they are too broad:
- "Cells, Cultured"
- "Cells"
- "Cell Line"
- "Cell-Free System"

To include them: `--include-generic` flag

### Drug Filtering

Drugs without MeSH mappings are excluded (6,480 out of 19,379 total).
Remaining 1,331 drugs map to 1,313 unique MeSH terms.

Optional D-category filtering (therapeutic agents only) can further reduce the list.

### Smart PMID Filtering

The script uses a two-level filter:
1. **Gene PMID set**: Fast O(1) lookup for known gene-associated papers
2. **MeSH term set**: For non-gene papers, check if any MeSH term matches cell/drug list

This avoids processing all 30 million PubMed records while capturing all relevant papers.

## Support

For issues or questions:
- Check the main README: `code/README_GENE_NETWORK.md`
- Review the plan: `/root/.claude/plans/nifty-questing-nygaard.md`
- Check existing networks in: `results/*/network_data.json`
