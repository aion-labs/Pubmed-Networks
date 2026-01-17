# Quick Start Guide

Get started with PubMed Gene Network Analysis in just a few steps!

## Prerequisites

- Python 3.6 or higher
- PubMed XML data files (see download instructions below)
- At least 500GB free disk space (for PubMed XML files and databases)
- 8GB+ RAM recommended (16GB+ for faster processing)

## Installation

### Step 1: Clone Repository

```bash
# Clone or download the repository
cd pubmed-gene-network

# Install dependencies (optional, mainly for progress bars)
pip install -r requirements.txt

# Create required directories
mkdir -p /data /results /scratch
```

### Step 2: Download PubMed XML Data

**This is a required step before running setup!**

Download the PubMed baseline XML files:

```bash
# Create directory for PubMed data
mkdir -p /data/pubmed-baseline

# Download all baseline files (this will take time - large download!)
# Option A: Using wget (recommended)
cd /data/pubmed-baseline
wget -r -nc -np -nd -A "*.xml.gz" https://ftp.ncbi.nlm.nih.gov/pubmed/baseline/

# Option B: Using lftp (faster, parallel downloads)
lftp -c "mirror --parallel=5 https://ftp.ncbi.nlm.nih.gov/pubmed/baseline/ /data/pubmed-baseline"

# Option C: Manual download
# Visit https://ftp.ncbi.nlm.nih.gov/pubmed/baseline/
# Download all .xml.gz files to /data/pubmed-baseline/
```

**Important Notes:**
- This downloads ~1000+ files (several hundred GB)
- Ensure you have sufficient disk space before starting
- Download may take several hours depending on connection speed
- If you place files in a different location, update the path in `src/utils.py`

### Step 3: Verify Download

```bash
# Check that XML files are present
ls /data/pubmed-baseline/*.xml.gz | wc -l
# Should show ~1000+ files
```

## First Time Setup (One-time, ~2-3 hours)

Before analyzing networks, you need to set up the databases:

```bash
python src/run_analysis.py --setup
```

This will:
1. Build gene and PMID filters
2. Extract MeSH-PubMed mappings from XML files (~2-3 hours)
3. Download NCBI gene data files
4. Parse gene data into databases

**Note**: This only needs to be done once. The databases can be reused for all subsequent analyses.

## Verify Setup

Check that setup completed successfully:

```bash
python src/run_analysis.py --check-setup
```

## Running Your First Analysis

### Option 1: MeSH-based Network (Disease/Topic Focus)

Use the convenient wrapper script:

```bash
./run_mesh_analysis.sh --mesh "Chordoma"
```

Or use the master script directly:

```bash
python src/run_analysis.py \
    --mesh "Chordoma" \
    --year-start 2014 \
    --year-end 2024 \
    --organism human_only
```

### Option 2: Gene-based Network (Gene Interaction Focus)

Use the convenient wrapper script:

```bash
./run_gene_analysis.sh --gene IL17A
```

Or call the script directly:

```bash
python src/build_gene_interaction_network.py \
    --gene IL17A \
    --year-start 2014 \
    --year-end 2024 \
    --organism map_to_human
```

## View Results

Results are saved to `/results/`. Open the `index.html` file in your browser:

```bash
# For MeSH-based network
open /results/Chordoma_2014_2024_human_only/index.html

# For gene-based network
open /results/gene_IL17A_2014_2024_map_to_human/index.html
```

The HTML visualization includes:
- Network statistics and metadata
- Sortable table of genes with paper counts
- Sortable table of edges with shared papers
- **Clickable PubMed links** - Click any paper count to view papers

## Common Use Cases

### Explore Disease-Gene Associations

```bash
./run_mesh_analysis.sh --mesh "Alzheimer Disease" --year-start 2015 --year-end 2024
```

### Find Gene Interaction Partners

```bash
./run_gene_analysis.sh --gene TP53 --min-papers-gene 10 --min-papers-edge 5
```

### Focus on Recent Human Studies

```bash
./run_gene_analysis.sh \
    --gene VEGFA \
    --year-start 2020 \
    --year-end 2024 \
    --organism human_only \
    --min-papers-gene 15
```

### Include Model Organism Data

```bash
./run_gene_analysis.sh \
    --gene IL6 \
    --organism map_to_human \
    --min-papers-gene 5
```

## Understanding Parameters

### Year Filters
- `--year-start YEAR` - Only papers from this year onwards
- `--year-end YEAR` - Only papers up to this year
- Omit both for all available years

### Organism Modes
- `human_only` - Only human genes (tax_id=9606)
  - More specific, clinical focus
- `map_to_human` - Include all species, map to human orthologs
  - More comprehensive, includes model organisms

### Quality Thresholds
- `--min-papers-per-gene N` - Filter out rarely-mentioned genes
  - Low (2-5): Larger networks, more exploratory
  - High (10-20): Smaller networks, high-confidence genes
- `--min-papers-per-edge N` - Require minimum co-citations
  - Low (2-3): More edges, potential weak associations
  - High (5-10): Fewer edges, strong co-citations only

## Visualizing Networks

### Interactive HTML (Recommended for Exploration)

Generated automatically by the wrapper scripts, or:

```bash
python src/6_generate_html.py /results/{your_network}/network_data.json
```

### Graphviz DOT (Publication-Quality Graphics)

Generated automatically by the wrapper scripts, or:

```bash
python src/5_export_dot.py /results/{your_network}/network_data.json

# Then create visualization
dot -Tsvg /results/{your_network}/network.dot -o network.svg
dot -Tpng /results/{your_network}/network.dot -o network.png
dot -Tpdf /results/{your_network}/network.dot -o network.pdf
```

## Tips for Best Results

1. **Start broad**: Use default parameters first, then adjust
2. **Increase thresholds**: For large networks, increase min-papers filters
3. **Try both modes**: Compare `human_only` vs `map_to_human`
4. **Focus time ranges**: Recent papers may show emerging interactions
5. **Iterate**: Adjust parameters based on initial results

## Common Issues

### "Gene symbol not found"
- Check spelling and capitalization (usually uppercase)
- Try searching NCBI Gene database for correct symbol
- Script will suggest similar symbols if available

### Network too large
- Increase `--min-papers-per-gene` threshold
- Increase `--min-papers-per-edge` threshold
- Use `--organism human_only` instead of `map_to_human`
- Narrow the year range

### Network too small or empty
- Decrease minimum paper thresholds
- Expand year range or remove year filters
- Use `--organism map_to_human` to include more data
- Verify MeSH term or gene symbol is correct

### Setup taking too long
- Normal! First-time setup can take 2-3 hours
- Most time is spent parsing PubMed XML files
- You can monitor progress with the status messages
- Setup only needs to run once

## Next Steps

- Read [docs/README.md](docs/README.md) for detailed documentation
- See [docs/USAGE_GUIDE.md](docs/USAGE_GUIDE.md) for more examples
- Check [examples/example_usage.sh](examples/example_usage.sh) for sample workflows
- Review [docs/FILTERING_STRATEGY.md](docs/FILTERING_STRATEGY.md) for database details

## Getting Help

- Check the full documentation in `docs/` directory
- Review example scripts in `examples/` directory
- Read the troubleshooting section in README.md
- Open an issue if you encounter problems

## Useful Commands Reference

```bash
# Check setup status
python src/run_analysis.py --check-setup

# Run setup
python src/run_analysis.py --setup

# MeSH-based analysis (all-in-one)
./run_mesh_analysis.sh --mesh "TERM" [options]

# Gene-based analysis (all-in-one)
./run_gene_analysis.sh --gene SYMBOL [options]

# Get help
python src/run_analysis.py --help
python src/build_gene_interaction_network.py --help
./run_mesh_analysis.sh --help
./run_gene_analysis.sh --help
```

Happy analyzing! 🧬
