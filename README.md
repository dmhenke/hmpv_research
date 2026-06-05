# Human Metapneumovirus (hMPV) Genomic Surveillance & Research Project

Welcome to the **Human Metapneumovirus (hMPV) Genomic Surveillance & Research Project** repository. This workspace contains comprehensive documentation, bioinformatics resources, and scripts to initialize the genomic study of hMPV, an important pathogen responsible for acute upper and lower respiratory tract infections worldwide.

## Project Structure

This directory has been bootstrapped with the following resources:
*   [README.md](file:///Users/Morgan/Documents/Claude/Projects/hmpv_research/README.md) - This project landing page.
*   [docs/briefing_document.md](file:///Users/Morgan/Documents/Claude/Projects/hmpv_research/docs/briefing_document.md) - A comprehensive scientific briefing on hMPV genetics, lineages, evolution, clinical manifestations, and databases.
*   [docs/gene_functions.md](file:///Users/Morgan/Documents/Claude/Projects/hmpv_research/docs/gene_functions.md) - Detailed functional annotations, host interactions, and replication roles for all eight hMPV genes.
*   [docs/annotation_guide.md](file:///Users/Morgan/Documents/Claude/Projects/hmpv_research/docs/annotation_guide.md) - A specialized guide outlining genome assembly, annotation pipelines, and handling hypervariable regions (such as the G glycoprotein gene).
*   [scripts/fetch_genomes.py](file:///Users/Morgan/Documents/Claude/Projects/hmpv_research/scripts/fetch_genomes.py) - A Python script to automate fetching representative GenBank annotated genomes from NCBI E-utilities.

---

## Quick Start

### 1. Download Representative Reference Genomes
Run the provided python script to download the annotated GenBank files for the representative strains of the four major hMPV subgroups (**A1, A2, B1, B2**) into the `data/reference_genomes` folder:

```bash
python3 scripts/fetch_genomes.py
```

### 2. Standard References Used
The project targets the following reference strains from the NCBI database:

| Subgroup | Strain | Accession | Purpose |
|---|---|---|---|
| **A1** | 00-1 | `NC_039199` | RefSeq Standard / Prototype |
| **A2** | NL/00/17 | `FJ168779` | High-quality A2 reference |
| **B1** | NL/1/99 | `AY525843` | High-quality B1 reference |
| **B2** | NL/94/01 | `FJ168778` | High-quality B2 reference |

---

## Next Steps for Analysis
1.  **Phylogenetic Classification**: Align your own clinical samples against the reference genomes using `Nextclade` (utilizing the hMPV dataset) or toolchains like `MAFFT` and `IQ-TREE`.
2.  **Structural Inferences**: Analyze insertions/deletions and duplications in the attachment (G) glycoprotein gene, focusing on contemporary 180-nt and 111-nt duplications.
3.  **Visualization**: Use [Nextstrain](https://nextstrain.org/hmpv) to overlay geographical and chronological trends on top of your local sequence typing results.
