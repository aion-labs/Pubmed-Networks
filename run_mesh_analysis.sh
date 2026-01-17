#!/bin/bash
# End-to-end script for MeSH-based network analysis
# This script runs the complete pipeline from network building to visualization

set -e  # Exit on error

# Default parameters
MESH_TERM=""
YEAR_START="2014"
YEAR_END="2024"
ORGANISM="human_only"
MIN_PAPERS_GENE="3"
MIN_PAPERS_EDGE="2"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/src"

# Color codes for output
GREEN='\033[0;32m'
BLUE='\033[0;34m'
YELLOW='\033[1;33m'
RED='\033[0;31m'
NC='\033[0m' # No Color

# Function to print colored output
print_info() {
    echo -e "${BLUE}[INFO]${NC} $1"
}

print_success() {
    echo -e "${GREEN}[SUCCESS]${NC} $1"
}

print_warning() {
    echo -e "${YELLOW}[WARNING]${NC} $1"
}

print_error() {
    echo -e "${RED}[ERROR]${NC} $1"
}

# Function to print usage
usage() {
    cat << EOF
Usage: $0 --mesh "MESH_TERM" [OPTIONS]

Required:
    --mesh TERM              MeSH term to analyze (e.g., "Chordoma", "Breast Neoplasms")

Optional:
    --year-start YEAR        Start year for publications (default: 2014)
    --year-end YEAR          End year for publications (default: 2024)
    --organism MODE          Organism mode: human_only or map_to_human (default: human_only)
    --min-papers-gene N      Minimum papers per gene (default: 3)
    --min-papers-edge N      Minimum shared papers per edge (default: 2)
    --skip-dot              Skip DOT file generation
    --skip-html             Skip HTML generation
    -h, --help              Show this help message

Examples:
    # Basic usage
    $0 --mesh "Chordoma"

    # With custom parameters
    $0 --mesh "Breast Neoplasms" --year-start 2020 --year-end 2024 --organism map_to_human

    # Skip visualizations (only generate network data)
    $0 --mesh "Chordoma" --skip-dot --skip-html
EOF
    exit 1
}

# Parse arguments
SKIP_DOT=false
SKIP_HTML=false

while [[ $# -gt 0 ]]; do
    case $1 in
        --mesh)
            MESH_TERM="$2"
            shift 2
            ;;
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
        --min-papers-gene)
            MIN_PAPERS_GENE="$2"
            shift 2
            ;;
        --min-papers-edge)
            MIN_PAPERS_EDGE="$2"
            shift 2
            ;;
        --skip-dot)
            SKIP_DOT=true
            shift
            ;;
        --skip-html)
            SKIP_HTML=true
            shift
            ;;
        -h|--help)
            usage
            ;;
        *)
            print_error "Unknown option: $1"
            usage
            ;;
    esac
done

# Validate required parameters
if [ -z "$MESH_TERM" ]; then
    print_error "MeSH term is required"
    usage
fi

# Print header
echo "======================================================================"
echo "  PubMed Gene Co-citation Network Analysis - MeSH-based"
echo "======================================================================"
echo ""
print_info "Configuration:"
echo "  MeSH Term:              $MESH_TERM"
echo "  Year Range:             $YEAR_START - $YEAR_END"
echo "  Organism Mode:          $ORGANISM"
echo "  Min Papers per Gene:    $MIN_PAPERS_GENE"
echo "  Min Papers per Edge:    $MIN_PAPERS_EDGE"
echo ""

# Check if setup is complete
print_info "Checking database setup status..."
python "$SCRIPT_DIR/run_analysis.py" --check-setup
if [ $? -ne 0 ]; then
    print_error "Database setup is incomplete!"
    print_info "Please run setup first with: python $SCRIPT_DIR/run_analysis.py --setup"
    exit 1
fi
print_success "Database setup verified"
echo ""

# Step 1: Build network
echo "======================================================================"
print_info "Step 1/3: Building network..."
echo "======================================================================"
echo ""

python "$SCRIPT_DIR/4_build_network.py" \
    --mesh "$MESH_TERM" \
    --year-start "$YEAR_START" \
    --year-end "$YEAR_END" \
    --organism "$ORGANISM" \
    --min-papers-per-gene "$MIN_PAPERS_GENE" \
    --min-papers-per-edge "$MIN_PAPERS_EDGE"

if [ $? -ne 0 ]; then
    print_error "Network building failed!"
    exit 1
fi

# Determine output directory
SAFE_MESH=$(echo "$MESH_TERM" | sed 's/ /_/g')
OUTPUT_DIR="/results/${SAFE_MESH}_${YEAR_START}_${YEAR_END}_${ORGANISM}"
NETWORK_JSON="$OUTPUT_DIR/network_data.json"

print_success "Network built successfully"
print_info "Output directory: $OUTPUT_DIR"
echo ""

# Step 2: Generate DOT file
if [ "$SKIP_DOT" = false ]; then
    echo "======================================================================"
    print_info "Step 2/3: Generating DOT file for Graphviz..."
    echo "======================================================================"
    echo ""

    python "$SCRIPT_DIR/5_export_dot.py" "$NETWORK_JSON"

    if [ $? -eq 0 ]; then
        print_success "DOT file generated: $OUTPUT_DIR/network.dot"
        print_info "To create a visualization, run:"
        echo "    dot -Tsvg $OUTPUT_DIR/network.dot -o $OUTPUT_DIR/network.svg"
        echo "    dot -Tpng $OUTPUT_DIR/network.dot -o $OUTPUT_DIR/network.png"
    else
        print_warning "DOT file generation failed (continuing anyway)"
    fi
    echo ""
else
    print_info "Skipping DOT file generation (--skip-dot specified)"
    echo ""
fi

# Step 3: Generate HTML
if [ "$SKIP_HTML" = false ]; then
    echo "======================================================================"
    print_info "Step 3/3: Generating interactive HTML visualization..."
    echo "======================================================================"
    echo ""

    python "$SCRIPT_DIR/6_generate_html.py" "$NETWORK_JSON"

    if [ $? -eq 0 ]; then
        print_success "HTML visualization generated: $OUTPUT_DIR/index.html"
    else
        print_warning "HTML generation failed (continuing anyway)"
    fi
    echo ""
else
    print_info "Skipping HTML generation (--skip-html specified)"
    echo ""
fi

# Final summary
echo "======================================================================"
print_success "Analysis complete!"
echo "======================================================================"
echo ""
print_info "Output files in: $OUTPUT_DIR"
echo ""
echo "  network_data.json    - Complete network data"
echo "  nodes.csv           - Gene list with paper counts"
echo "  edges.csv           - Network edges with shared papers"
if [ "$SKIP_DOT" = false ]; then
    echo "  network.dot         - Graphviz DOT file"
fi
if [ "$SKIP_HTML" = false ]; then
    echo "  index.html          - Interactive visualization"
fi
echo ""
if [ "$SKIP_HTML" = false ]; then
    print_info "To view results: open $OUTPUT_DIR/index.html in your browser"
fi
echo ""
