# Bioinformatics Guide: hMPV Genome Assembly & Annotation

This guide provides practical protocols for researchers assembling, aligning, and annotating newly sequenced Human Metapneumovirus (hMPV) genomes, with a specific focus on handling the variable Attachment Glycoprotein (G) gene.

---

## 1. Quality Control and Assembly

Raw sequencing reads (from Illumina or Oxford Nanopore platforms) must undergo quality control and assembly before downstream analysis.

### Standard Pipeline Steps
1.  **Read Trimming:** Use `fastp` or `Trimmomatic` to remove low-quality bases (Q < 20) and adapter sequences.
2.  **Host Depletion:** Map reads to the human reference genome (e.g., GRCh38) using `minimap2` (for Nanopore) or `Bowtie2` (for Illumina). Retain the unmapped reads for viral assembly to speed up processing and prevent misassembly.
3.  **De Novo / Reference-Guided Assembly:**
    *   *Reference-Guided:* Map reads to a subgroup-specific reference (e.g., `NC_039199` for A1) using `BWA-MEM` or `minimap2`, then extract the consensus sequence.
    *   *De Novo:* Use `SPAdes` (or `metaSPAdes`) for short-read data, or `Flye` / `Canu` for long-read data. De novo assembly is critical for capturing novel insertions or duplications in the G gene that might fail reference-guided mapping due to high sequence divergence.

---

## 2. Handling the Hypervariable G Gene

The G gene (encoding the attachment glycoprotein) is located between the SH and L genes. It exhibits extreme sequence diversity, length polymorphisms, and repetitive insertions (e.g., 180-nt and 111-nt duplications).

### Diagnostic Duplication Verification
If you suspect your strain belongs to the A2 genotype with a G-gene duplication:
*   **Visualizing Alignments:** When mapping reads against a standard, non-duplicated A2 reference (like `FJ168779`), look for a sudden drop in mapping coverage or a high rate of soft-clipped reads at the C-terminus of the G gene.
*   **De Novo Validation:** Always cross-reference your mapped consensus with a de novo assembled scaffold in this region to ensure the assembly has not collapsed or omitted the duplication.
*   **PCR Primers for Duplication Verification:**
    In literature, the forward and reverse primers targeting the G gene flank the duplication site. You can perform in silico PCR using tools like `ipcress` (from the Exonerate package) to verify the expected amplicon sizes (e.g., ~500bp for wild-type vs. ~680bp for 180-nt duplication).

### Codon-Aware Alignments
Standard nucleotide alignment algorithms (like standard Needleman-Wunsch or muscle) will often introduce gaps that break the reading frame of the G protein when dealing with insertions.
*   **Tool:** Use `MAFFT` with the `--adjustdirection` and `--amino` options, or use `TranslatorX`.
*   **Methodology:**
    1.  Translate the nucleotide sequences to amino acids.
    2.  Align the amino acid sequences.
    3.  Map the nucleotide sequences back onto the amino acid alignment (codon-guided alignment).
    This ensures that gaps are introduced in multiples of three, preserving the open reading frame.

---

## 3. Automated Annotation with Nextclade

The fastest and most robust tool for classifying and annotating contemporary hMPV genomes is **Nextclade**.

### Running Nextclade CLI
You can run Nextclade locally to classify and annotate your sequences. First, install the Nextclade CLI via npm or conda, then fetch the hMPV dataset and run the pipeline:

```bash
# Install Nextclade
npm install -g @neherlab/nextclade

# Fetch the hMPV dataset
nextclade dataset get --name 'hmpv' --output-dir 'data/nextclade_hmpv'

# Run alignment, clade assignment, and annotation
nextclade run \
  --input-dataset data/nextclade_hmpv \
  --output-all=output/ \
  my_genomes.fasta
```

### Outputs Generated
Nextclade will produce:
*   `nextclade.tsv` / `nextclade.csv`: Contains clade assignments, alignment statistics, and mutation/insertion/deletion reports.
*   `nextclade.aligned.fasta`: The aligned nucleotide sequences.
*   `nextclade.gene.G.translation.fasta`: The aligned amino acid translation of the G gene, allowing rapid validation of duplications or novel frameshifts.

---

## 4. Subgroup Classification and Lineage Typing

Once aligned, you can type your genomes using specific thresholds of sequence identity:

```
                  ┌─── Group A (F-gene identity ~95% within group)
                  │      ├── Subgroup A1 (Reference: NC_039199)
                  │      └── Subgroup A2 (Reference: FJ168779)
                  │             ├── Clade A2a
hMPV Genotypes ───┤             ├── Clade A2b (often contains G-gene duplications)
                  │             └── Clade A2c
                  │
                  └─── Group B (F-gene identity ~95% within group)
                         ├── Subgroup B1 (Reference: AY525843)
                         └── Subgroup B2 (Reference: FJ168778)
```

For custom phylogenetic tree building:
1.  Extract the **F gene** sequences from your annotations.
2.  Align using `MAFFT`.
3.  Run maximum-likelihood tree reconstruction using `IQ-TREE` with model selection:
    ```bash
    iqtree -s aligned_F_genes.fasta -m MFP -bb 1000 -nt AUTO
    ```
4.  Visualize and annotate the tree using `iTOL` or `FigTree`, overlaying metadata (e.g., collection date, patient age, geographic location).
