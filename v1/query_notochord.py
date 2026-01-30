#!/usr/bin/env python3
"""
Query for genes linked to the MeSH term "notochord" through PubMed articles.
"""
import sqlite3
import os
import tempfile
import csv

# Database paths - read-only databases from data directory
mesh_db = '/data/mesh_gene_db_Dec2023/mesh_pubmed.db'
gene_db = '/data/mesh_gene_db_Dec2023/gene_pubmed.db'

# Scratch directory for any temporary files
scratch_dir = '/scratch'

# Set temp directory for SQLite
os.environ['TMPDIR'] = scratch_dir
tempfile.tempdir = scratch_dir
if not os.path.exists(scratch_dir):
    os.makedirs(scratch_dir, exist_ok=True)

print("=" * 80)
print("QUERYING: MeSH term 'notochord' → PubMed IDs → Human Genes + Orthologs")
print("=" * 80)

# Step 1: Find PubMed IDs associated with "notochord" MeSH term
print("\nStep 1: Finding PubMed IDs for MeSH term 'notochord'...")

# Open database in read-only immutable mode
# immutable=1 tells SQLite the database won't change, reducing locking overhead
mesh_conn = sqlite3.connect(f'file:{mesh_db}?mode=ro&immutable=1', uri=True)
print(f"  Connected to: {mesh_db}")

# Search for notochord (case-insensitive)
pmids = mesh_conn.execute("""
    SELECT DISTINCT pmid
    FROM mesh_pubmed
    WHERE LOWER(mesh_term) LIKE '%notochord%'
""").fetchall()

pmid_list = [row[0] for row in pmids]
print(f"  Found {len(pmid_list)} unique PubMed IDs with 'notochord' MeSH term")

if len(pmid_list) == 0:
    print("\n⚠ No PubMed IDs found for 'notochord'. Checking available MeSH terms...")
    sample_terms = mesh_conn.execute("""
        SELECT DISTINCT mesh_term
        FROM mesh_pubmed
        WHERE LOWER(mesh_term) LIKE '%noch%'
        LIMIT 10
    """).fetchall()
    print(f"  Similar terms: {[t[0] for t in sample_terms]}")
    mesh_conn.close()
    exit(0)

# Show sample PMIDs
print(f"  Sample PMIDs: {pmid_list[:5]}")

mesh_conn.close()

# Step 2: Find human genes directly linked to these PMIDs
print("\nStep 2: Finding human genes linked to these PubMed IDs...")

# Open gene database in read-only immutable mode
gene_conn = sqlite3.connect(f'file:{gene_db}?mode=ro&immutable=1', uri=True)
print(f"  Connected to: {gene_db}")

# Create a temporary table approach or use IN clause with batching
pmid_str = ','.join(map(str, pmid_list))

# Query for human genes (tax_id = 9606) directly linked to these PMIDs
# Store as dict with gene_id -> {symbol, name, pmids_from_human, pmids_from_orthologs}
direct_genes = gene_conn.execute(f"""
    SELECT g.gene_id, g.symbol, g.name, gp.pmid
    FROM gene_pubmed gp
    JOIN gene_info g ON gp.gene_id = g.gene_id
    WHERE gp.pmid IN ({pmid_str})
        AND g.tax_id = 9606
""").fetchall()

# Build gene dictionary with human PMIDs
gene_data = {}
for gene_id, symbol, name, pmid in direct_genes:
    if gene_id not in gene_data:
        gene_data[gene_id] = {
            'symbol': symbol,
            'name': name,
            'pmids_human': set(),
            'pmids_ortholog': set()
        }
    gene_data[gene_id]['pmids_human'].add(pmid)

print(f"  Found {len(gene_data)} human genes directly linked to 'notochord' papers")

# Step 3: Find human orthologs of non-human genes linked to these PMIDs
print("\nStep 3: Finding human orthologs of non-human genes in these papers...")

# First get non-human genes from these papers
non_human_genes = gene_conn.execute(f"""
    SELECT DISTINCT gp.gene_id, g.symbol, g.tax_id, gp.pmid
    FROM gene_pubmed gp
    JOIN gene_info g ON gp.gene_id = g.gene_id
    WHERE gp.pmid IN ({pmid_str})
        AND g.tax_id != 9606
""").fetchall()

print(f"  Found {len(non_human_genes)} non-human gene-paper associations")

# Now find human orthologs for these genes
# The ortholog table has human (tax_id=9606) -> other species (other_tax_id)
# So: non_human_gene matches (other_gene_id, other_tax_id) -> get (gene_id) as human ortholog
ortholog_genes_added = 0

for gene_id, symbol, tax_id, pmid in non_human_genes:
    # Find human ortholog
    human_orthologs = gene_conn.execute("""
        SELECT o.gene_id, h.symbol, h.name
        FROM gene_orthologs o
        JOIN gene_info h ON o.gene_id = h.gene_id AND o.tax_id = h.tax_id
        WHERE o.other_gene_id = ?
            AND o.other_tax_id = ?
            AND o.tax_id = 9606
            AND o.relationship = 'Ortholog'
        LIMIT 1
    """, (gene_id, tax_id)).fetchone()

    if human_orthologs:
        human_gene_id, human_symbol, human_name = human_orthologs

        # Add to gene_data (or create if doesn't exist)
        if human_gene_id not in gene_data:
            gene_data[human_gene_id] = {
                'symbol': human_symbol,
                'name': human_name,
                'pmids_human': set(),
                'pmids_ortholog': set()
            }
            ortholog_genes_added += 1

        # Add this PMID to the ortholog set
        gene_data[human_gene_id]['pmids_ortholog'].add(pmid)

print(f"  Found {ortholog_genes_added} additional human genes via orthologs (not already in direct set)")

# Step 4: Prepare results - convert gene_data to list format
print(f"\n  Total unique human genes: {len(gene_data)}")

# Count genes by source
genes_with_human_only = sum(1 for g in gene_data.values() if g['pmids_human'] and not g['pmids_ortholog'])
genes_with_ortholog_only = sum(1 for g in gene_data.values() if not g['pmids_human'] and g['pmids_ortholog'])
genes_with_both = sum(1 for g in gene_data.values() if g['pmids_human'] and g['pmids_ortholog'])

print(f"    - {genes_with_human_only} genes with only direct human papers")
print(f"    - {genes_with_ortholog_only} genes with only ortholog papers")
print(f"    - {genes_with_both} genes with both direct and ortholog papers")

# Convert to list for sorting and display
results = []
for gene_id, data in gene_data.items():
    total_pmids = len(data['pmids_human'] | data['pmids_ortholog'])
    human_pmids = len(data['pmids_human'])
    ortholog_pmids = len(data['pmids_ortholog'])

    results.append({
        'gene_id': gene_id,
        'symbol': data['symbol'],
        'name': data['name'],
        'total_pmids': total_pmids,
        'human_pmids': human_pmids,
        'ortholog_pmids': ortholog_pmids
    })

# Sort by total PMIDs (descending), then symbol
results.sort(key=lambda x: (-x['total_pmids'], x['symbol']))

# Export to CSV
csv_filename = os.path.join(scratch_dir, 'notochord_genes.csv')
print(f"\n  Writing results to CSV: {csv_filename}")
with open(csv_filename, 'w', newline='') as csvfile:
    fieldnames = ['gene_id', 'symbol', 'name', 'total_pmids', 'human_pmids', 'ortholog_pmids']
    writer = csv.DictWriter(csvfile, fieldnames=fieldnames)

    writer.writeheader()
    for gene_data in results:
        writer.writerow({
            'gene_id': gene_data['gene_id'],
            'symbol': gene_data['symbol'],
            'name': gene_data['name'],
            'total_pmids': gene_data['total_pmids'],
            'human_pmids': gene_data['human_pmids'],
            'ortholog_pmids': gene_data['ortholog_pmids']
        })

print(f"  ✓ Saved {len(results)} genes to {csv_filename}")

# Step 5: Display results table
print("\n" + "=" * 80)
print("RESULTS: Human Genes Associated with 'notochord' MeSH Term")
print("=" * 80)
print()
print(f"{'Gene ID':<12} {'Symbol':<15} {'Total':<8} {'Human':<8} {'Ortholog':<10} {'Gene Name'}")
print("-" * 80)

for gene_data in results:
    gene_id = gene_data['gene_id']
    symbol = gene_data['symbol']
    name = gene_data['name']
    total = gene_data['total_pmids']
    human = gene_data['human_pmids']
    ortholog = gene_data['ortholog_pmids']

    # Truncate name if too long
    display_name = name if len(name) <= 28 else name[:25] + "..."
    print(f"{gene_id:<12} {symbol:<15} {total:<8} {human:<8} {ortholog:<10} {display_name}")

print("-" * 80)
print(f"Total: {len(results)} human genes")
print()

# Summary statistics
if results:
    total_gene_pmid_assoc = sum(gene['total_pmids'] for gene in results)
    avg_pmids = total_gene_pmid_assoc / len(results)
    max_pmids = max(gene['total_pmids'] for gene in results)

    total_human_pmids = sum(gene['human_pmids'] for gene in results)
    total_ortholog_pmids = sum(gene['ortholog_pmids'] for gene in results)

    print(f"Summary Statistics:")
    print(f"  Total gene-PMID associations: {total_gene_pmid_assoc}")
    print(f"    - From human genes: {total_human_pmids}")
    print(f"    - From orthologs: {total_ortholog_pmids}")
    print(f"  Average PMIDs per gene: {avg_pmids:.1f}")
    print(f"  Maximum PMIDs for a single gene: {max_pmids}")
    print(f"  Genes with only human papers: {genes_with_human_only}")
    print(f"  Genes with only ortholog papers: {genes_with_ortholog_only}")
    print(f"  Genes with both: {genes_with_both}")
    print()

    # Top 10 genes
    print(f"Top 10 Genes by Publication Count:")
    for i, gene_data in enumerate(results[:10], 1):
        h = gene_data['human_pmids']
        o = gene_data['ortholog_pmids']
        t = gene_data['total_pmids']
        breakdown = f"({h}H+{o}O)" if h > 0 and o > 0 else f"({h}H)" if h > 0 else f"({o}O)"
        print(f"  {i:2}. {gene_data['symbol']:<10} ({gene_data['gene_id']}) - {t} PMIDs {breakdown}")

gene_conn.close()

print("\n" + "=" * 80)
print("Query completed successfully!")
print("=" * 80)
