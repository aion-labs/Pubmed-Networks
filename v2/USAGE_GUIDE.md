# Quick Usage Guide: Gene Interaction Network Builder

## Building a Gene Network

### Basic Usage
```bash
python code/build_gene_interaction_network.py --gene IL17A --year-start 2014 --year-end 2024
```

### With Custom Parameters
```bash
python code/build_gene_interaction_network.py \
  --gene TNF \
  --year-start 2020 \
  --year-end 2024 \
  --organism human_only \
  --min-papers-per-gene 10 \
  --min-papers-per-edge 5
```

## Generating Visualizations

### 1. Generate Interactive HTML (Recommended)
```bash
python code/6_generate_html.py /results/gene_IL17A_2014_2024_map_to_human/network_data.json
```

**Features:**
- Single HTML file with all data
- Click paper counts to open papers in PubMed
- Color-coded links (green=total, blue=human, orange=ortholog)
- Sortable tables with genes and edges

### 2. Generate DOT file for Graphviz
```bash
python code/5_export_dot.py /results/gene_IL17A_2014_2024_map_to_human/network_data.json
```

Then visualize with:
```bash
dot -Tpng network.dot -o network.png
# or
dot -Tsvg network.dot -o network.svg
```

## Understanding the Output

### Output Directory Structure
```
/results/gene_IL17A_2014_2024_map_to_human/
├── network_data.json    # Complete network data
├── nodes.csv           # Gene list with paper counts
├── edges.csv           # Network edges with shared papers
├── index.html          # Interactive visualization (after running 6_generate_html.py)
└── network.dot         # Graphviz file (after running 5_export_dot.py)
```

### Key Metrics

**Nodes (Genes):**
- **Total Papers**: All papers mentioning the gene (human + ortholog)
- **Human Papers**: Papers with human genes only
- **Ortholog Papers**: Papers with non-human orthologs mapped to human

**Edges (Co-citations):**
- **Shared Papers**: Papers mentioning both genes together
- **Weight**: Number of shared papers (determines edge thickness in DOT)

## Common Workflows

### Workflow 1: Explore a Gene's Interaction Network
```bash
# Build network
python code/build_gene_interaction_network.py --gene IL17A --year-start 2014 --year-end 2024

# Generate HTML
python code/6_generate_html.py /results/gene_IL17A_2014_2024_map_to_human/network_data.json

# Open index.html in browser
```

### Workflow 2: Focus on Recent, High-Confidence Interactions
```bash
# Use strict filters for recent papers
python code/build_gene_interaction_network.py \
  --gene VEGFA \
  --year-start 2020 \
  --year-end 2024 \
  --min-papers-per-gene 15 \
  --min-papers-per-edge 10 \
  --organism human_only
```

### Workflow 3: Create Publication-Ready Network Diagram
```bash
# Generate DOT file
python code/5_export_dot.py /results/gene_IL17A_2014_2024_map_to_human/network_data.json

# Create high-quality SVG
dot -Tsvg network.dot -o network.svg

# Or PDF for publications
dot -Tpdf network.dot -o network.pdf
```

## Tips for Parameter Selection

### Year Range
- **Recent research (2020-2024)**: Show emerging interactions
- **Historical (2010-2024)**: Comprehensive view, more edges
- **No year filter**: Maximum coverage, may include older paradigms

### Organism Mode
- **`map_to_human`** (default):
  - More comprehensive
  - Includes model organism studies
  - Better for well-studied genes

- **`human_only`**:
  - More specific
  - Focus on direct human studies
  - Better for clinical genes

### Paper Thresholds
- **Low thresholds** (min-papers-per-gene=3, min-papers-per-edge=2):
  - Larger networks
  - Include emerging interactions
  - May have noise

- **High thresholds** (min-papers-per-gene=10, min-papers-per-edge=5):
  - Focused networks
  - High-confidence interactions
  - May miss novel biology

## Examples by Gene Type

### Cytokines (IL17A, TNF, IL6)
```bash
python code/build_gene_interaction_network.py \
  --gene IL17A \
  --year-start 2014 \
  --year-end 2024 \
  --min-papers-per-gene 5 \
  --min-papers-per-edge 3
```
**Expected**: 20-40 genes, many immune-related interactions

### Growth Factors (VEGFA, EGF)
```bash
python code/build_gene_interaction_network.py \
  --gene VEGFA \
  --year-start 2020 \
  --year-end 2024 \
  --min-papers-per-gene 15 \
  --min-papers-per-edge 10
```
**Expected**: Focused network with receptors and signaling molecules

### Transcription Factors (TP53, MYC)
```bash
python code/build_gene_interaction_network.py \
  --gene TP53 \
  --year-start 2020 \
  --year-end 2024 \
  --min-papers-per-gene 20 \
  --min-papers-per-edge 10
```
**Expected**: Large network, many cancer-related genes (use high thresholds)

## Troubleshooting

### "Gene symbol not found"
- Check spelling and case (usually uppercase: IL17A not il17a)
- Try searching PubMed or NCBI Gene to verify symbol
- Script will suggest similar gene symbols if found

### "No papers found for gene"
- Gene may not have papers in specified year range
- Try removing year filters or expanding the range
- Check if gene is newly discovered (post-2023)

### Network too large
- Increase `--min-papers-per-gene` (try 10 or 15)
- Increase `--min-papers-per-edge` (try 5 or 10)
- Use `--organism human_only` instead of `map_to_human`
- Narrow year range to recent papers

### Network too small
- Decrease `--min-papers-per-gene` (try 3)
- Decrease `--min-papers-per-edge` (try 2)
- Use `--organism map_to_human` to include orthologs
- Expand year range or remove year filters

## PubMed Links

The HTML visualization creates PubMed search URLs with comma-separated PMIDs:
```
https://pubmed.ncbi.nlm.nih.gov/?term=12345678,23456789,34567890
```

This opens all papers at once in PubMed, where you can:
- Save the search
- Export citations
- Create bibliographies
- Send to analysis tools

**Note**: PubMed has a URL length limit (~2000 characters). For genes with >150 papers, the link may not work. In that case, use the CSV files to get PMIDs.
