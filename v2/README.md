# Multi-Entity PubMed Network Analysis

Build and query co-citation networks from PubMed literature for genes, cells, and drugs associated with MeSH terms (diseases, conditions, biological processes).

## Overview

This pipeline extracts multi-entity relationships from PubMed literature by:
1. Building databases that link genes, cell types, and drugs to PubMed articles
2. Querying these databases to find entities associated with a MeSH term
3. Creating co-citation networks showing which entities are frequently studied together

## Quick Start

### 1. Build Databases (one-time setup)

```bash
./build_databases.sh
```

This creates four databases in `/results/database/`:
- `mesh_pubmed_multi_entity.db` - MeSH term to PubMed mappings
- `gene_pubmed.db` - Gene to PubMed mappings
- `cell_pubmed.db` - Cell type to PubMed mappings
- `drug_pubmed.db` - Drug to PubMed mappings

**Note:** In Code Ocean, databases from `/results/database/` are automatically moved to `/data/` for reuse.

### 2. Query Multi-Entity Network

```bash
python 6_query_multi_entity_network.py --mesh "Psoriasis"
```

This finds all genes, cells, and drugs associated with Psoriasis and builds a co-citation network.

## Workflow Scripts

The pipeline consists of numbered scripts that run in sequence:

### 0. Build MeSH-Cell Mapping
**Script:** `0_build_mesh_cell_mapping.py`

Maps MeSH terms to Cell Ontology (CL) identifiers to enable cell type queries.

**Input:**
- `/data/desc2026.xml` - MeSH descriptor file
- `/data/cl.owl` - Cell Ontology file

**Output:**
- `MeSH_CL_Comparison_Report.csv` - MeSH to Cell Ontology mappings

### 1. Download Gene Data
**Script:** `1_download_gene_data.py`

Downloads gene data files from NCBI FTP server (gene2pubmed, gene_info, gene_orthologs).

**Input:**
- Downloads from NCBI FTP

**Output:**
- `/results/temp_downloads/gene2pubmed.gz` (~237 MB)
- `/results/temp_downloads/gene_info.gz` (~150 MB)
- `/results/temp_downloads/gene_orthologs.gz` (~108 MB)

### 2. Parse Gene Data
**Script:** `2_parse_gene_data.py`

Parses gene data files and builds the gene database with human genes only.

**Input:**
- `/results/temp_downloads/gene2pubmed.gz`
- `/results/temp_downloads/gene_info.gz`
- `/results/temp_downloads/gene_orthologs.gz`
- `/data/human_centric_genes.txt` (optional filter)

**Output:**
- `/results/database/gene_pubmed.db` (3.4 GB)

### 3. Extract MeSH-PubMed Database
**Script:** `3_extract_mesh_pubmed_database.py`

Extracts MeSH terms and article metadata from PubMed XML files. Uses smart filtering to include papers that mention genes (from `human_centric_pmids.txt`), cell types, or drugs.

**Input:**
- `/data/pubmed-Dec-2023/` - PubMed XML files (1,166 files)
- `/data/human_centric_pmids.txt` - List of gene-associated PMIDs

**Output:**
- `/results/database/mesh_pubmed_multi_entity.db` (9.1 GB)

### 4. Build Cell Database
**Script:** `4_build_cell_database.py`

Queries the MeSH database for cell type terms and creates cell-specific mappings.

**Input:**
- `/results/database/mesh_pubmed_multi_entity.db`
- `MeSH_CL_Comparison_Report.csv`

**Output:**
- `/results/database/cell_pubmed.db` (424 MB)

### 5. Build Drug Database
**Script:** `5_build_drug_database.py`

Queries the MeSH database for drug terms and creates drug-specific mappings.

**Input:**
- `/results/database/mesh_pubmed_multi_entity.db`
- `/data/drug.target.interaction_with_mesh.tsv`
- `/data/desc2026.xml`

**Output:**
- `/results/database/drug_pubmed.db` (507 MB)

### 6. Query Multi-Entity Network
**Script:** `6_query_multi_entity_network.py`

Queries all databases to find entities associated with a MeSH term and builds a co-citation network.

**Input:**
- `/data/mesh_pubmed_multi_entity.db` (or `/results/database/`)
- `/data/gene_pubmed.db` (or `/results/database/`)
- `/data/cell_pubmed.db` (or `/results/database/`)
- `/data/drug_pubmed.db` (or `/results/database/`)

**Output:**
- `/results/{MeSH_term}_multi_entity/network_data.json`
- `/results/{MeSH_term}_multi_entity/nodes.csv`
- `/results/{MeSH_term}_multi_entity/edges.csv`

### 7. Export DOT Format
**Script:** `7_export_dot.py`

Exports the network to Graphviz DOT format for visualization.

**Input:**
- `/results/{MeSH_term}_multi_entity/network_data.json`

**Output:**
- `/results/{MeSH_term}_multi_entity/network.dot`

**Usage:**
```bash
python 7_export_dot.py /results/Psoriasis_all_years_multi_entity/network_data.json

# Then visualize with Graphviz:
dot -Tpng network.dot -o network.png
dot -Tsvg network.dot -o network.svg
```

### 8. Generate HTML Visualization
**Script:** `8_generate_html.py`

Creates an interactive HTML page with tables for nodes and edges, color-coded by entity type.

**Input:**
- `/results/{MeSH_term}_multi_entity/network_data.json`

**Output:**
- `/results/{MeSH_term}_multi_entity/index.html`

**Usage:**
```bash
python 8_generate_html.py /results/Psoriasis_all_years_multi_entity/network_data.json
```

## Usage Examples

### Basic Query
```bash
python 6_query_multi_entity_network.py --mesh "Psoriasis"
```

### Query with Date Range
```bash
python 6_query_multi_entity_network.py \
    --mesh "Psoriasis" \
    --year-start 2014 \
    --year-end 2024
```

### Query Specific Entity Types
```bash
# Only genes and drugs
python 6_query_multi_entity_network.py \
    --mesh "Psoriasis" \
    --entity-types gene drug

# Only cells
python 6_query_multi_entity_network.py \
    --mesh "Psoriasis" \
    --entity-types cell
```

### Adjust Filtering Thresholds
```bash
python 6_query_multi_entity_network.py \
    --mesh "Psoriasis" \
    --min-papers-per-entity 10 \
    --min-relevance-gene 0.05 \
    --min-papers-per-edge 5
```

### Limit Number of Entities
```bash
python 6_query_multi_entity_network.py \
    --mesh "Psoriasis" \
    --top-genes 100 \
    --top-cells 50 \
    --top-drugs 50
```

## Output Format

### network_data.json
Complete network data including:
- **metadata**: Query parameters and summary statistics
- **nodes**: Array of entities with:
  - `entity_id`: Unique identifier (gene ID, cell ID, or drug ID)
  - `entity_type`: "gene", "cell", or "drug"
  - `symbol`: Entity symbol/name
  - `paper_count`: Number of papers in query
  - `total_papers`: Total papers mentioning entity
  - `relevance_score`: paper_count / total_papers
  - `color`: Color based on relevance score
  - `pmids`: Array of PubMed IDs
- **edges**: Array of co-citation relationships with:
  - `entity1`, `entity2`: Connected entities
  - `shared_pmids`: Papers citing both entities
  - `weight`: Number of shared papers

### nodes.csv
Tab-separated file with entity information (one row per entity).

### edges.csv
Tab-separated file with edge information (one row per entity pair).

## Filtering Logic

### Entity Filtering
Entities must meet both criteria:
- **Minimum papers**: Default 5 papers
- **Minimum relevance**: Default 2% (entity_papers / total_papers)

Relevance score ensures we find entities specifically relevant to the query, not just highly-cited entities.

### Edge Filtering
Edges are created when two entities share at least 3 papers (default).

## Database Locations

### During Build
All databases are created in `/results/database/`

### During Query
The query script looks for databases in this order:
1. `/data/` (Code Ocean production)
2. `/results/database/` (local testing)

This allows the same script to work in both Code Ocean (where `/results/database/` → `/data/`) and local development.

## Requirements

### Data Files
- PubMed XML files (Dec 2023 baseline)
- Gene database (`gene_pubmed.db` in `/results/database/`)
- MeSH descriptor file (`desc2026.xml`)
- Cell Ontology file (`cl.owl`)
- Drug-target interaction file (`drug.target.interaction_with_mesh.tsv`)
- Human-centric PMIDs filter (`human_centric_pmids.txt`)

### Python Packages
- sqlite3
- tqdm
- Standard library: xml, csv, json, pathlib, collections

## Architecture

The system uses four separate SQLite databases:

1. **mesh_pubmed_multi_entity.db**
   - MeSH term → PMID mappings
   - Filtered to include gene-associated, cell, and drug papers
   - Tables: `mesh_pubmed`, `pubmed_articles`

2. **gene_pubmed.db**
   - Gene ID → PMID mappings
   - Human genes only (tax_id = 9606)
   - Tables: `gene_pubmed`, `gene_info`

3. **cell_pubmed.db**
   - Cell Ontology ID → PMID mappings
   - Derived from MeSH database
   - Tables: `cell_pubmed`, `cell_info`

4. **drug_pubmed.db**
   - Drug ID → PMID mappings
   - Derived from MeSH database
   - Tables: `drug_pubmed`, `drug_info`

## Archived Code

Old scripts and development code have been moved to `/scratch/archive/old_code/`:
- Gene-only network scripts
- Test and investigation scripts
- Alternative implementations
- Migration utilities

## Documentation

- `MULTI_ENTITY_BUILD_GUIDE.md` - Detailed build process documentation
- `USAGE_GUIDE.md` - Additional usage examples and tips

## Support

For issues or questions, refer to the documentation files or review the original gene-only network code in `/scratch/pubmed-gene-network/`.
