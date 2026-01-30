#!/bin/bash
#
# Multi-Entity Network Analysis Pipeline
#
# This script runs the complete workflow:
# 1. Generate multi-entity co-citation network
# 2. Export to DOT format for Graphviz
# 3. Generate HTML visualization
#
# Usage:
#   ./run_multi_entity_analysis.sh "MeSH Term" [OPTIONS]
#
# Examples:
#   ./run_multi_entity_analysis.sh "Psoriasis"
#   ./run_multi_entity_analysis.sh "Psoriasis" --year-start 2014 --year-end 2024
#   ./run_multi_entity_analysis.sh "Psoriasis" --organism human_only
#   ./run_multi_entity_analysis.sh "Psoriasis" --entity-types gene cell
#

set -e  # Exit on error

# Colors for output
RED='\033[0;31m'
GREEN='\033[0;32m'
YELLOW='\033[1;33m'
BLUE='\033[0;34m'
NC='\033[0m' # No Color

# Default values
YEAR_START=""
YEAR_END=""
ORGANISM="map_to_human"
ENTITY_TYPES="gene cell drug"
MIN_PAPERS_PER_ENTITY=5
MIN_RELEVANCE_GENE=0.02
MIN_RELEVANCE_CELL=0.02
MIN_RELEVANCE_DRUG=0.02
MIN_PAPERS_PER_EDGE=3
TOP_GENES=""
TOP_CELLS=""
TOP_DRUGS=""

# Check if MeSH term is provided
if [ $# -lt 1 ]; then
    echo -e "${RED}Error: MeSH term is required${NC}"
    echo ""
    echo "Usage: $0 \"MeSH Term\" [OPTIONS]"
    echo ""
    echo "Options:"
    echo "  --year-start YEAR         Start year (optional)"
    echo "  --year-end YEAR           End year (optional)"
    echo "  --organism MODE           Gene organism mode: human_only or map_to_human (default: map_to_human)"
    echo "  --entity-types TYPE...    Entity types to include: gene, cell, drug (default: gene cell drug)"
    echo "  --min-papers-per-entity N Minimum papers per entity (default: 5)"
    echo "  --min-relevance-gene N    Minimum relevance for genes (default: 0.02)"
    echo "  --min-relevance-cell N    Minimum relevance for cells (default: 0.02)"
    echo "  --min-relevance-drug N    Minimum relevance for drugs (default: 0.02)"
    echo "  --min-papers-per-edge N   Minimum shared papers per edge (default: 3)"
    echo "  --top-genes N             Limit to top N genes by relevance"
    echo "  --top-cells N             Limit to top N cells by relevance"
    echo "  --top-drugs N             Limit to top N drugs by relevance"
    echo ""
    echo "Examples:"
    echo "  $0 \"Psoriasis\""
    echo "  $0 \"Psoriasis\" --year-start 2014 --year-end 2024"
    echo "  $0 \"Psoriasis\" --organism human_only"
    echo "  $0 \"Psoriasis\" --entity-types gene cell --top-genes 50"
    exit 1
fi

MESH_TERM="$1"
shift

# Parse arguments
while [[ $# -gt 0 ]]; do
    case $1 in
        --year-start)
            YEAR_START="$2"
            shift 2
            ;;
        --year-end)
            YEAR_END="$2"
            shift 2
            ;;
        --organism)
            ORGANISM="$2"
            shift 2
            ;;
        --entity-types)
            ENTITY_TYPES=""
            shift
            while [[ $# -gt 0 ]] && [[ ! "$1" =~ ^-- ]]; do
                ENTITY_TYPES="$ENTITY_TYPES $1"
                shift
            done
            ENTITY_TYPES=$(echo "$ENTITY_TYPES" | xargs)  # Trim whitespace
            ;;
        --min-papers-per-entity)
            MIN_PAPERS_PER_ENTITY="$2"
            shift 2
            ;;
        --min-relevance-gene)
            MIN_RELEVANCE_GENE="$2"
            shift 2
            ;;
        --min-relevance-cell)
            MIN_RELEVANCE_CELL="$2"
            shift 2
            ;;
        --min-relevance-drug)
            MIN_RELEVANCE_DRUG="$2"
            shift 2
            ;;
        --min-papers-per-edge)
            MIN_PAPERS_PER_EDGE="$2"
            shift 2
            ;;
        --top-genes)
            TOP_GENES="$2"
            shift 2
            ;;
        --top-cells)
            TOP_CELLS="$2"
            shift 2
            ;;
        --top-drugs)
            TOP_DRUGS="$2"
            shift 2
            ;;
        *)
            echo -e "${RED}Unknown option: $1${NC}"
            exit 1
            ;;
    esac
done

# Get script directory
SCRIPT_DIR="$( cd "$( dirname "${BASH_SOURCE[0]}" )" && pwd )"

echo -e "${BLUE}========================================${NC}"
echo -e "${BLUE}Multi-Entity Network Analysis Pipeline${NC}"
echo -e "${BLUE}========================================${NC}"
echo ""
echo -e "${GREEN}MeSH Term:${NC} $MESH_TERM"
if [ -n "$YEAR_START" ] && [ -n "$YEAR_END" ]; then
    echo -e "${GREEN}Year Range:${NC} $YEAR_START - $YEAR_END"
else
    echo -e "${GREEN}Year Range:${NC} All years"
fi
echo -e "${GREEN}Entity Types:${NC} $ENTITY_TYPES"
if [[ "$ENTITY_TYPES" == *"gene"* ]]; then
    echo -e "${GREEN}Gene Organism Mode:${NC} $ORGANISM"
fi
echo ""

# Build command for step 1
CMD="python $SCRIPT_DIR/6_query_multi_entity_network.py --mesh \"$MESH_TERM\""

if [ -n "$YEAR_START" ]; then
    CMD="$CMD --year-start $YEAR_START"
fi

if [ -n "$YEAR_END" ]; then
    CMD="$CMD --year-end $YEAR_END"
fi

CMD="$CMD --organism $ORGANISM"
CMD="$CMD --entity-types $ENTITY_TYPES"
CMD="$CMD --min-papers-per-entity $MIN_PAPERS_PER_ENTITY"
CMD="$CMD --min-relevance-gene $MIN_RELEVANCE_GENE"
CMD="$CMD --min-relevance-cell $MIN_RELEVANCE_CELL"
CMD="$CMD --min-relevance-drug $MIN_RELEVANCE_DRUG"
CMD="$CMD --min-papers-per-edge $MIN_PAPERS_PER_EDGE"

if [ -n "$TOP_GENES" ]; then
    CMD="$CMD --top-genes $TOP_GENES"
fi

if [ -n "$TOP_CELLS" ]; then
    CMD="$CMD --top-cells $TOP_CELLS"
fi

if [ -n "$TOP_DRUGS" ]; then
    CMD="$CMD --top-drugs $TOP_DRUGS"
fi

# Step 1: Generate network
echo -e "${YELLOW}Step 1: Generating multi-entity network...${NC}"
echo -e "${BLUE}Command:${NC} $CMD"
echo ""

eval $CMD

if [ $? -ne 0 ]; then
    echo -e "${RED}✗ Network generation failed${NC}"
    exit 1
fi

# Determine output directory
CLEAN_MESH=$(echo "$MESH_TERM" | sed 's/ /_/g' | sed 's/\//_/g')
if [ -n "$YEAR_START" ] && [ -n "$YEAR_END" ]; then
    OUTPUT_DIR="/results/${CLEAN_MESH}_${YEAR_START}_${YEAR_END}_multi_entity"
else
    OUTPUT_DIR="/results/${CLEAN_MESH}_all_years_multi_entity"
fi

NETWORK_JSON="$OUTPUT_DIR/network_data.json"

if [ ! -f "$NETWORK_JSON" ]; then
    echo -e "${RED}✗ Network data file not found: $NETWORK_JSON${NC}"
    exit 1
fi

echo ""
echo -e "${GREEN}✓ Network generation complete${NC}"
echo ""

# Step 2: Export to DOT
echo -e "${YELLOW}Step 2: Exporting to DOT format...${NC}"
python "$SCRIPT_DIR/7_export_dot.py" "$NETWORK_JSON"

if [ $? -ne 0 ]; then
    echo -e "${RED}✗ DOT export failed${NC}"
    exit 1
fi

echo -e "${GREEN}✓ DOT export complete${NC}"
echo ""

# Step 3: Generate HTML
echo -e "${YELLOW}Step 3: Generating HTML visualization...${NC}"
python "$SCRIPT_DIR/8_generate_html.py" "$NETWORK_JSON"

if [ $? -ne 0 ]; then
    echo -e "${RED}✗ HTML generation failed${NC}"
    exit 1
fi

echo -e "${GREEN}✓ HTML visualization complete${NC}"
echo ""

# Summary
echo -e "${BLUE}========================================${NC}"
echo -e "${GREEN}✓ Analysis Complete${NC}"
echo -e "${BLUE}========================================${NC}"
echo ""
echo -e "${GREEN}Output Directory:${NC} $OUTPUT_DIR"
echo ""
echo "Files generated:"
echo "  - network_data.json    Network data (nodes and edges)"
echo "  - nodes.csv           Node list with metadata"
echo "  - edges.csv           Edge list with shared papers"
echo "  - network.dot         Graphviz DOT file"
echo "  - index.html          Interactive HTML visualization"
echo ""
echo "To view the HTML visualization:"
echo "  Open: $OUTPUT_DIR/index.html"
echo ""
echo "To generate network image with Graphviz:"
echo "  cd $OUTPUT_DIR"
echo "  dot -Tpng network.dot -o network.png"
echo "  dot -Tsvg network.dot -o network.svg"
echo ""
