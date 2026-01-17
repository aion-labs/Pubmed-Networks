# Project Summary

## PubMed Gene Co-citation Network Analysis Tool

This repository contains a complete pipeline for building and visualizing gene co-citation networks from PubMed literature.

### What This Tool Does

Analyzes biomedical literature to discover gene relationships by:
1. Extracting gene mentions from PubMed articles
2. Building networks where genes are connected if they appear in the same papers
3. Generating interactive visualizations and publication-quality graphics

### Key Capabilities

**Two Network Building Modes:**
- **MeSH-based**: Start from a disease/topic (e.g., "Chordoma", "Alzheimer Disease")
- **Gene-based**: Start from a specific gene (e.g., "IL17A", "TP53", "VEGFA")

**Smart Filtering:**
- Human-centric database (focuses on human genes and their orthologs)
- Year range filtering (e.g., only papers from 2020-2024)
- Organism filtering (human-only or include model organisms)
- Threshold filtering (minimum papers per gene/edge)

**Multiple Output Formats:**
- JSON data files with complete network information
- Interactive HTML pages with clickable PubMed links
- DOT files for Graphviz (publication-quality graphics)
- CSV files for further analysis

### Repository Structure

```
pubmed-gene-network/
├── README.md                       # Main documentation
├── QUICKSTART.md                   # Quick start guide
├── PROJECT_SUMMARY.md              # This file
├── CONTRIBUTING.md                 # Contribution guidelines
├── LICENSE                         # MIT License
├── requirements.txt                # Python dependencies
│
├── run_mesh_analysis.sh           # End-to-end MeSH network script
├── run_gene_analysis.sh           # End-to-end gene network script
│
├── src/                           # Source code
│   ├── utils.py                   # Shared utilities
│   ├── run_analysis.py            # Master setup/analysis script
│   ├── 0_build_gene_pmid_filter.py      # Build filtering lists
│   ├── 1_extract_mesh_pubmed.py         # Parse PubMed XML
│   ├── 2_download_gene_data.py          # Download NCBI data
│   ├── 3_parse_gene_data.py             # Parse gene data
│   ├── 4_build_network.py               # Build MeSH networks
│   ├── 5_export_dot.py                  # Export to DOT format
│   ├── 6_generate_html.py               # Generate HTML viz
│   ├── build_gene_interaction_network.py # Build gene networks
│   └── query_notochord.py               # Query utility
│
├── docs/                          # Detailed documentation
│   ├── README.md                  # Complete pipeline docs
│   ├── USAGE_GUIDE.md             # Usage examples
│   ├── README_GENE_NETWORK.md     # Gene network details
│   └── FILTERING_STRATEGY.md      # Database filtering
│
└── examples/                      # Example scripts
    └── example_usage.sh           # Sample workflows
```

### Quick Usage

**One-time setup (~2-3 hours):**
```bash
python src/run_analysis.py --setup
```

**Build a disease network:**
```bash
./run_mesh_analysis.sh --mesh "Chordoma"
```

**Build a gene network:**
```bash
./run_gene_analysis.sh --gene IL17A
```

**View results:**
Open `/results/{network_name}/index.html` in your browser

### Key Features

1. **Comprehensive**: Analyzes entire PubMed literature corpus
2. **Fast**: Optimized databases reduce processing time by ~97%
3. **Flexible**: Multiple filtering options for customized networks
4. **Interactive**: HTML visualizations with clickable PubMed links
5. **Publication-ready**: Export to Graphviz for high-quality graphics
6. **Well-documented**: Extensive documentation and examples

### Data Sources

- **PubMed baseline XML files**: https://ftp.ncbi.nlm.nih.gov/pubmed/baseline/
- **NCBI Gene database**: Downloaded automatically
- **MeSH terms**: Extracted from PubMed XML
- **Gene-PMID mappings**: From NCBI gene2pubmed
- **Ortholog data**: From NCBI gene_orthologs

### System Requirements

- Python 3.6+
- 500GB+ disk space (for PubMed XML and databases)
- 8GB+ RAM (16GB recommended)
- Linux/macOS/Windows with Python

### Use Cases

**Biomedical Research:**
- Identify genes associated with diseases
- Discover potential drug targets
- Find gene interaction partners
- Explore literature-based gene relationships

**Bioinformatics:**
- Build knowledge graphs from literature
- Generate gene interaction networks
- Validate computational predictions with literature
- Create training data for machine learning

**Literature Analysis:**
- Quantify gene co-occurrence in literature
- Track research trends over time
- Identify emerging gene associations
- Create publication-quality network diagrams

### Output Examples

Each analysis produces:
- `network_data.json` - Complete network with all metadata
- `nodes.csv` - Gene list with paper counts
- `edges.csv` - Gene pairs with shared paper counts
- `index.html` - Interactive visualization
- `network.dot` - Graphviz file for graphics

### Performance

- **Setup time**: 2-3 hours (one-time)
- **Network building**: Minutes to hours (depends on size)
- **Database size**: ~10GB (with human-centric filtering)
- **Query speed**: Fast (indexed SQLite databases)

### Data Coverage

- **PubMed articles**: ~36 million (full PubMed corpus)
- **Filtered articles**: ~1.27 million (human gene-related)
- **Genes tracked**: ~9.74 million (human + orthologs)
- **Human genes**: ~194,000
- **Time range**: Complete PubMed history

### Technologies Used

- **Python 3**: Core implementation
- **SQLite**: Database storage
- **XML parsing**: PubMed data extraction
- **Graphviz**: Network visualization
- **HTML/JavaScript**: Interactive visualizations

### Documentation

- [README.md](README.md) - Main documentation
- [QUICKSTART.md](QUICKSTART.md) - Quick start guide
- [docs/README.md](docs/README.md) - Detailed pipeline documentation
- [docs/USAGE_GUIDE.md](docs/USAGE_GUIDE.md) - Usage examples
- [docs/README_GENE_NETWORK.md](docs/README_GENE_NETWORK.md) - Gene network specifics
- [docs/FILTERING_STRATEGY.md](docs/FILTERING_STRATEGY.md) - Database optimization
- [CONTRIBUTING.md](CONTRIBUTING.md) - How to contribute

### Getting Started

1. **Read** [QUICKSTART.md](QUICKSTART.md)
2. **Download** PubMed XML files
3. **Run** setup script
4. **Build** your first network
5. **Explore** results in browser

### Support

- Documentation in `docs/` directory
- Example scripts in `examples/` directory
- Troubleshooting in README.md
- Open issues for bugs or questions

### License

MIT License - See [LICENSE](LICENSE) file

### Citation

If you use this tool in your research, please cite appropriately and acknowledge the data sources:
- NCBI PubMed: https://pubmed.ncbi.nlm.nih.gov/
- NCBI Gene: https://www.ncbi.nlm.nih.gov/gene
- MeSH: https://www.nlm.nih.gov/mesh/

### Contributing

Contributions welcome! See [CONTRIBUTING.md](CONTRIBUTING.md) for guidelines.

### Version

Version 1.0 (Initial Release)

### Contact

[Add your contact information or link to repository issues]

---

**Ready to explore gene networks? Start with [QUICKSTART.md](QUICKSTART.md)!**
