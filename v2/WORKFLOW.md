# Multi-Entity Database Build Workflow

Complete workflow for building and querying multi-entity PubMed networks.

## Build Order

The `build_databases.sh` script runs these steps in sequence:

### Step 1: MeSH-Cell Ontology Mapping
```bash
python 0_build_mesh_cell_mapping.py
```
- Maps MeSH terms to Cell Ontology (CL) identifiers
- Output: `MeSH_CL_Comparison_Report.csv`

### Step 2-3: Gene Database
```bash
python 1_download_gene_data.py  # Downloads from NCBI FTP
python 2_parse_gene_data.py     # Builds gene_pubmed.db
```
- Downloads: gene2pubmed.gz, gene_info.gz, gene_orthologs.gz
- Output: `/results/database/gene_pubmed.db` (3.4 GB)
- Contains human genes with symbols and names

### Step 4: MeSH-PubMed Database
```bash
python 3_extract_mesh_pubmed_database.py
```
- Extracts MeSH terms from PubMed XML files
- Filters using `human_centric_pmids.txt` (gene-associated papers)
- Output: `/results/database/mesh_pubmed_multi_entity.db` (9.1 GB)

### Step 5: Cell Database
```bash
python 4_build_cell_database.py
```
- Derives cell type mappings from MeSH database
- Output: `/results/database/cell_pubmed.db` (424 MB)

### Step 6: Drug Database
```bash
python 5_build_drug_database.py
```
- Derives drug mappings from MeSH database
- Output: `/results/database/drug_pubmed.db` (507 MB)

## Query Networks

```bash
python 6_query_multi_entity_network.py --mesh "Psoriasis"
```

Queries all four databases to build co-citation networks.

## Database Locations

**Build output:** `/results/database/`
- gene_pubmed.db
- mesh_pubmed_multi_entity.db
- cell_pubmed.db
- drug_pubmed.db

**Query reads from:**
1. `/data/` (Code Ocean production - where `/results/database/` is moved)
2. `/results/database/` (local testing fallback)

## Complete Build Command

```bash
./build_databases.sh
```

This runs all steps 1-6 automatically.

## File Structure

```
code/
├── 0_build_mesh_cell_mapping.py      # MeSH → Cell Ontology
├── 1_download_gene_data.py           # Download from NCBI
├── 2_parse_gene_data.py              # Build gene_pubmed.db
├── 3_extract_mesh_pubmed_database.py # Extract MeSH database
├── 4_build_cell_database.py          # Build cell_pubmed.db
├── 5_build_drug_database.py          # Build drug_pubmed.db
├── 6_query_multi_entity_network.py   # Query networks
├── build_databases.sh                # Main build script
├── utils.py                          # Shared utilities
├── README.md                         # Usage guide
├── MULTI_ENTITY_BUILD_GUIDE.md       # Detailed documentation
└── USAGE_GUIDE.md                    # Additional examples
```

## Archive

Old scripts moved to `/scratch/archive/old_code/`:
- Gene-only network scripts (old 0-6 series)
- Test and investigation scripts
- Alternative implementations
