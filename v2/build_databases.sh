#!/bin/bash
#
# Build Multi-Entity Databases for Gene-Cell-Drug Network Analysis
#
# This script builds all required databases for multi-entity network analysis:
# 1. mesh_pubmed_multi_entity.db - MeSH-PubMed mappings with smart filtering
# 2. cell_pubmed.db - Cell type to PubMed mappings
# 3. drug_pubmed.db - Drug to PubMed mappings
#
# Usage:
#   ./build_multi_entity_databases.sh [--test]
#
# Options:
#   --test    Run in test mode (only process XML files 1000-1010)
#

set -e  # Exit on error
set -u  # Exit on undefined variable

# Color output
RED='\033[0;31m'
GREEN='\033[0;32m'
YELLOW='\033[1;33m'
BLUE='\033[0;34m'
NC='\033[0m' # No Color

# Function to print colored messages
info() {
    echo -e "${BLUE}[INFO]${NC} $1"
}

success() {
    echo -e "${GREEN}[SUCCESS]${NC} $1"
}

warning() {
    echo -e "${YELLOW}[WARNING]${NC} $1"
}

error() {
    echo -e "${RED}[ERROR]${NC} $1"
}

# Parse arguments
TEST_MODE=false
START_FROM=1
if [[ $# -gt 0 ]]; then
    while [[ $# -gt 0 ]]; do
        case $1 in
            --test)
                TEST_MODE=true
                warning "Running in TEST MODE - processing only files 1000-1010"
                shift
                ;;
            --start-from)
                START_FROM="$2"
                if [[ ! "$START_FROM" =~ ^[0-9]+$ ]] || [[ "$START_FROM" -lt 1 ]] || [[ "$START_FROM" -gt 1166 ]]; then
                    error "Invalid --start-from value: $START_FROM (must be 1-1166)"
                    exit 1
                fi
                info "Will resume processing from file $(printf '%04d' $START_FROM)"
                shift 2
                ;;
            *)
                error "Unknown option: $1"
                echo "Usage: $0 [--test] [--start-from N]"
                echo "  --test         Run in test mode (files 1000-1010 only)"
                echo "  --start-from N Resume from file number N (1-1166)"
                exit 1
                ;;
        esac
    done
fi

# Change to capsule root directory
cd /root/capsule

# Create databases output directory
DB_OUTPUT_DIR="/results/databases"
mkdir -p "$DB_OUTPUT_DIR"

echo "========================================================================"
echo "  Multi-Entity Database Builder"
echo "========================================================================"
echo ""
info "Starting database build process..."
info "Databases will be saved to: $DB_OUTPUT_DIR"
echo ""

# Step 0: Check prerequisites
info "Step 0: Checking prerequisites..."

# Check for required files
REQUIRED_FILES=(
    "/data/pubmed-Dec-2023"
    "/data/drug.target.interaction_with_mesh.tsv"
    "/data/desc2026.xml"
)

for file in "${REQUIRED_FILES[@]}"; do
    if [[ ! -e "$file" ]]; then
        error "Required file/directory not found: $file"
        exit 1
    fi
done

# Check for gene PMID filter
if [[ ! -f "/results/human_centric_pmids.txt" ]]; then
    warning "Gene PMID filter not found at /results/human_centric_pmids.txt"
    if [[ -f "/data/human_centric_pmids.txt" ]]; then
        info "Copying from data/human_centric_pmids.txt..."
        cp /data/human_centric_pmids.txt /results/
        success "Gene PMID filter copied"
    else
        warning "No gene filter found - will include all PMIDs with cell/drug MeSH terms"
    fi
fi

# Check Python packages
python -c "import tqdm" 2>/dev/null || {
    error "Required Python package 'tqdm' not found"
    exit 1
}

success "Prerequisites check complete"
echo ""

# Step 1: Generate MeSH-Cell Ontology mapping (if not exists)
info "Step 1: Checking MeSH-Cell Ontology mapping..."

if [[ -f "/root/capsule/MeSH_CL_Comparison_Report.csv" ]]; then
    success "MeSH_CL_Comparison_Report.csv already exists"
    # Show stats
    CELL_COUNT=$(tail -n +2 /root/capsule/MeSH_CL_Comparison_Report.csv | wc -l)
    info "  Found $CELL_COUNT cell type mappings"
else
    info "Generating MeSH-Cell Ontology mapping..."

    # Check for required files
    if [[ ! -L "/root/capsule/desc2026.xml" ]]; then
        ln -s /data/desc2026.xml /root/capsule/desc2026.xml
    fi
    if [[ ! -L "/root/capsule/cl.owl" ]]; then
        if [[ -f "/data/cl.owl" ]]; then
            ln -s /data/cl.owl /root/capsule/cl.owl
        else
            error "Cell Ontology file cl.owl not found"
            exit 1
        fi
    fi

    python /root/capsule/code/0_build_mesh_cell_mapping.py
    success "MeSH-Cell Ontology mapping complete"
fi
echo ""

# Step 2: Download gene data from NCBI
info "Step 2: Downloading gene data from NCBI..."

GENE_DB_PATH="$DB_OUTPUT_DIR/gene_pubmed.db"

if [[ -f "$GENE_DB_PATH" ]]; then
    success "gene_pubmed.db already exists at $GENE_DB_PATH"
    DB_SIZE=$(du -h "$GENE_DB_PATH" | cut -f1)
    info "  Database size: $DB_SIZE"

    if command -v sqlite3 &> /dev/null; then
        GENE_COUNT=$(sqlite3 "$GENE_DB_PATH" "SELECT COUNT(*) FROM gene_info WHERE tax_id = 9606;" 2>/dev/null || echo "0")
        info "  Human genes: $(printf "%'d" $GENE_COUNT)"
    fi
else
    info "Downloading gene data files (gene2pubmed, gene_info, gene_orthologs)..."
    python /root/capsule/code/1_download_gene_data.py
    success "Gene data download complete"

    # Step 3: Parse gene data
    info "Step 3: Parsing gene data and building gene_pubmed.db..."
    python /root/capsule/code/2_parse_gene_data.py
    success "gene_pubmed.db build complete"

    # Show database stats
    if [[ -f "$GENE_DB_PATH" ]]; then
        DB_SIZE=$(du -h "$GENE_DB_PATH" | cut -f1)
        info "  Database size: $DB_SIZE"

        if command -v sqlite3 &> /dev/null; then
            GENE_COUNT=$(sqlite3 "$GENE_DB_PATH" "SELECT COUNT(*) FROM gene_info WHERE tax_id = 9606;")
            PMID_COUNT=$(sqlite3 "$GENE_DB_PATH" "SELECT COUNT(DISTINCT pmid) FROM gene_pubmed WHERE tax_id = 9606;")
            info "  Human genes: $(printf "%'d" $GENE_COUNT)"
            info "  Unique PMIDs: $(printf "%'d" $PMID_COUNT)"
        fi
    fi
fi
echo ""

# Step 4: Build mesh_pubmed_multi_entity.db
info "Step 4: Building mesh_pubmed_multi_entity.db..."

if [[ "$TEST_MODE" == true ]]; then
    MESH_DB_PATH="$DB_OUTPUT_DIR/mesh_pubmed_multi_entity_test.db"
    info "Test mode: Building $MESH_DB_PATH"
    python /root/capsule/code/3_extract_mesh_pubmed_database.py --test --output "$MESH_DB_PATH"
else
    MESH_DB_PATH="$DB_OUTPUT_DIR/mesh_pubmed_multi_entity.db"
    info "Production mode: Building $MESH_DB_PATH"
    info "This will process 1,166 XML files..."

    if [[ "$START_FROM" -gt 1 ]]; then
        info "Resuming from file $(printf '%04d' $START_FROM)"
        info "TSV files from previous runs will be reused if they exist"
    else
        info "Starting full extraction automatically..."
    fi

    python /root/capsule/code/3_extract_mesh_pubmed_database.py --output "$MESH_DB_PATH" --start-from "$START_FROM"
fi

success "mesh_pubmed_multi_entity.db build complete"

# Show database stats
if [[ -f "$MESH_DB_PATH" ]]; then
    DB_SIZE=$(du -h "$MESH_DB_PATH" | cut -f1)
    info "  Database size: $DB_SIZE"

    # Query database for stats (if sqlite3 is available)
    if command -v sqlite3 &> /dev/null; then
        PMID_COUNT=$(sqlite3 "$MESH_DB_PATH" "SELECT COUNT(DISTINCT pmid) FROM pubmed_articles;")
        MESH_COUNT=$(sqlite3 "$MESH_DB_PATH" "SELECT COUNT(DISTINCT mesh_term) FROM mesh_pubmed;")
        info "  Unique PMIDs: $(printf "%'d" $PMID_COUNT)"
        info "  Unique MeSH terms: $(printf "%'d" $MESH_COUNT)"
    fi
fi
echo ""

# Step 5: Build cell_pubmed.db
info "Step 5: Building cell_pubmed.db..."

if [[ "$TEST_MODE" == true ]]; then
    CELL_DB_PATH="$DB_OUTPUT_DIR/cell_pubmed_test.db"
    python /root/capsule/code/4_build_cell_database.py \
        --mesh-db "$MESH_DB_PATH" \
        --cell-csv "/root/capsule/MeSH_CL_Comparison_Report.csv" \
        --output "$CELL_DB_PATH"
else
    CELL_DB_PATH="$DB_OUTPUT_DIR/cell_pubmed.db"
    python /root/capsule/code/4_build_cell_database.py \
        --mesh-db "$MESH_DB_PATH" \
        --cell-csv "/root/capsule/MeSH_CL_Comparison_Report.csv" \
        --output "$CELL_DB_PATH"
fi

success "cell_pubmed.db build complete"

# Show database stats
if [[ -f "$CELL_DB_PATH" ]]; then
    DB_SIZE=$(du -h "$CELL_DB_PATH" | cut -f1)
    info "  Database size: $DB_SIZE"

    if command -v sqlite3 &> /dev/null; then
        CELL_COUNT=$(sqlite3 "$CELL_DB_PATH" "SELECT COUNT(DISTINCT cell_id) FROM cell_pubmed;")
        PMID_COUNT=$(sqlite3 "$CELL_DB_PATH" "SELECT COUNT(DISTINCT pmid) FROM cell_pubmed;")
        info "  Unique cell types: $(printf "%'d" $CELL_COUNT)"
        info "  Unique PMIDs: $(printf "%'d" $PMID_COUNT)"
    fi
fi
echo ""

# Step 6: Build drug_pubmed.db
info "Step 6: Building drug_pubmed.db..."

if [[ "$TEST_MODE" == true ]]; then
    DRUG_DB_PATH="$DB_OUTPUT_DIR/drug_pubmed_test.db"
    python /root/capsule/code/5_build_drug_database.py \
        --mesh-db "$MESH_DB_PATH" \
        --drug-tsv "/data/drug.target.interaction_with_mesh.tsv" \
        --desc-xml "/root/capsule/desc2026.xml" \
        --output "$DRUG_DB_PATH"
else
    DRUG_DB_PATH="$DB_OUTPUT_DIR/drug_pubmed.db"
    python /root/capsule/code/5_build_drug_database.py \
        --mesh-db "$MESH_DB_PATH" \
        --drug-tsv "/data/drug.target.interaction_with_mesh.tsv" \
        --desc-xml "/root/capsule/desc2026.xml" \
        --output "$DRUG_DB_PATH"
fi

success "drug_pubmed.db build complete"

# Show database stats
if [[ -f "$DRUG_DB_PATH" ]]; then
    DB_SIZE=$(du -h "$DRUG_DB_PATH" | cut -f1)
    info "  Database size: $DB_SIZE"

    if command -v sqlite3 &> /dev/null; then
        DRUG_COUNT=$(sqlite3 "$DRUG_DB_PATH" "SELECT COUNT(DISTINCT drug_id) FROM drug_pubmed;")
        PMID_COUNT=$(sqlite3 "$DRUG_DB_PATH" "SELECT COUNT(DISTINCT pmid) FROM drug_pubmed;")
        info "  Unique drugs: $(printf "%'d" $DRUG_COUNT)"
        info "  Unique PMIDs: $(printf "%'d" $PMID_COUNT)"
    fi
fi
echo ""

# Final summary
echo "========================================================================"
echo "  Database Build Complete!"
echo "========================================================================"
echo ""
success "All databases have been successfully built in: $DB_OUTPUT_DIR"
echo ""
echo "  1. gene_pubmed.db - Gene to PubMed mappings (human genes)"
echo "     Location: $GENE_DB_PATH"
echo ""
echo "  2. mesh_pubmed_multi_entity.db - MeSH-PubMed mappings"
echo "     Location: $MESH_DB_PATH"
echo ""
echo "  3. cell_pubmed.db - Cell type mappings (with top 1% filtered)"
echo "     Location: $CELL_DB_PATH"
echo ""
echo "  4. drug_pubmed.db - Drug mappings (with top 1% filtered)"
echo "     Location: $DRUG_DB_PATH"
echo ""
info "Database filtering applied:"
echo "  - Genes: Human genes (tax_id=9606) with symbols and names"
echo "  - Cells: Top 1% (cells with >99th percentile papers) excluded"
echo "  - Drugs: Top 1% (drugs with >99th percentile papers) excluded"
echo ""
info "To save as Code Ocean asset:"
echo "  The $DB_OUTPUT_DIR folder contains all files needed for downstream analysis"
echo ""
info "Next steps:"
echo "  - Use these databases to build multi-entity networks"
echo "  - Example: python code/6_query_multi_entity_network.py --mesh 'Psoriasis'"
echo ""

if [[ "$TEST_MODE" == true ]]; then
    warning "TEST MODE: Databases built from files 1000-1010 only"
    info "To build full databases, run: /root/capsule/code/build_multi_entity_databases.sh"
fi

exit 0
