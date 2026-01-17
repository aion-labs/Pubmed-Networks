
#!/bin/bash
# Example usage script for PubMed Gene Co-citation Network Analysis
# This demonstrates how to use the pipeline

echo "======================================================================"
echo "PubMed Gene Co-citation Network Analysis - Example Usage"
echo "======================================================================"
echo ""

# Check if setup is complete
echo "Checking setup status..."
python /code/run_analysis.py --check-setup

if [ $? -ne 0 ]; then
    echo ""
    echo "Setup is incomplete. Running setup now..."
    echo "This will take several hours for the initial database creation."
    echo ""
    read -p "Press Enter to continue or Ctrl+C to cancel..."

    python /code/run_analysis.py --setup

    if [ $? -ne 0 ]; then
        echo "Setup failed. Please check error messages above."
        exit 1
    fi
fi

echo ""
echo "======================================================================"
echo "Example 1: Chordoma Network (Last 10 years, Human only)"
echo "======================================================================"
echo ""

python /code/run_analysis.py \
    --mesh "Chordoma" \
    --year-start 2014 \
    --year-end 2024 \
    --organism human_only \
    --min-papers-per-gene 2 \
    --min-papers-per-edge 2

echo ""
echo "Example 1 complete!"
echo "Results: /results/Chordoma_2014_2024_human_only/index.html"
echo ""

# Optionally run a second example
read -p "Run Example 2 (Breast Neoplasms with ortholog mapping)? [y/N] " -n 1 -r
echo ""

if [[ $REPLY =~ ^[Yy]$ ]]; then
    echo ""
    echo "======================================================================"
    echo "Example 2: Breast Neoplasms (Last 10 years, Map to human orthologs)"
    echo "======================================================================"
    echo ""

    python /code/run_analysis.py \
        --mesh "Breast Neoplasms" \
        --year-start 2014 \
        --year-end 2024 \
        --organism map_to_human \
        --min-papers-per-gene 3 \
        --min-papers-per-edge 2

    echo ""
    echo "Example 2 complete!"
    echo "Results: /results/Breast_Neoplasms_2014_2024_map_to_human/index.html"
fi

echo ""
echo "======================================================================"
echo "All examples complete!"
echo "======================================================================"
echo ""
echo "To view results:"
echo "  1. Navigate to /results/ directory"
echo "  2. Open index.html files in a web browser"
echo ""
echo "To generate more networks:"
echo "  python /code/run_analysis.py --mesh \"Disease Name\" --year-start YYYY --year-end YYYY"
echo ""
echo "For help:"
echo "  python /code/run_analysis.py --help"
echo ""
