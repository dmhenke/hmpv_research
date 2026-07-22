# Human Metapneumovirus (hMPV) Genomic Surveillance & Evolution

A reproducible, QC-gated pipeline for characterizing the human metapneumovirus
(*Metapneumovirus hominis*, formerly *Human metapneumovirus*; family
*Pneumoviridae*) genome, its genotype dynamics, and the insertion–deletion
architecture of the attachment (G) and fusion (F) surface genes.

📄 **Read the article:** <https://dmhenke.github.io/hmpv_research/> — a
manuscript-style write-up of the full analysis (Parts I–III) with all figures.
Source in [`docs/`](docs/); enable via Settings → Pages → `main` / `/docs`.

## Cohort

The analysis is built on all public complete genomes retrieved from NCBI
Nucleotide under the current and legacy taxon names. After QC, the curated set
comprises **1,005 complete genomes (1982–2025)**:

| Genotype | QC-passing complete genomes | Reference strain | Accession |
|---|---|---|---|
| A1 | 15 | 00-1 | `NC_039199` |
| A2 | 573 | NL/00/17 | `FJ168779` |
| B1 | 145 | NL/1/99 | `AY525843` |
| B2 | 272 | NL/94/01 | `FJ168778` |

The G/F indel module additionally draws on **2,370 gene-level records**
(complete genomes plus partial/G-only Sanger entries), since the longer G
duplication alleles are under-represented among complete-genome submissions.

## Key findings

- **A conserved core, a variable surface.** Internal/replication genes
  (N, P, M, M2, L) and the fusion gene F hold ~98–100% amino-acid identity
  across all genotypes and decades; diversity concentrates in G and, to a
  lesser extent, SH. dN/dS is below 1 for every gene, highest at G and SH.
- **G-gene C-terminal duplications.** Two in-frame insertions in the mucin
  domain lengthen the attachment glycoprotein and add Ser/Thr O-glycosylation
  sites: a **111-nt** insertion (+37 aa; G ~219→256 aa in A2) and a **180-nt**
  insertion (+60 aa; G ~219→279 aa in A2), a candidate glycan-shield
  immune-evasion mechanism.
- **No longer A2-restricted.** Duplications predominate in A2 (180-nt peaks
  ~2017; 111-nt dominant from 2019, peaking 2023) but now also arise
  independently in **B1 (111-nt, 2015–2019)** and **B2 (111-/180-nt,
  2023–2025)**. The 180→111 transition is consistent with a
  duplication-then-partial-deletion model (180 − 69 = 111 nt).
- **F is frameshift-free.** Across 2,370 genotyped records F shows zero
  frameshift indels and a stable modal coding length of 1,620 nt, supporting
  its role as a conserved, broadly protective vaccine and monoclonal target —
  and serving as a built-in negative control for the indel pipeline.
- **F variability avoids the functional and antigenic surface.** Per-clade
  site-wise entropy across the F CDS places no hot-spot in the fusion peptide
  (codons 103–127), at the RQSR cleavage site (99–102), at the RGD integrin
  motif (329–331), or at antigenic-site-IV residue 429, in any of A1/A2/B1/B2.
  The highest-entropy positions instead fall in the transmembrane helix
  (A2, codons 502/510) and cytoplasmic tail (B1 534; B2 518–527) — segments not
  exposed on the virion and therefore not visible to neutralising antibody.
  Domain mean entropies span 0.003–0.17 bits against a 2-bit maximum.

## Project structure

```
hmpv_research/
├── README.md                         This file
├── HMPV_Genome_GF_Evolution.pptx     Slide deck (Part I: genome & evolution; Part II: G/F genes)
├── HMPV_Methods.docx                 Methods write-up (acquisition, QC, alignment, indel scoring)
├── Rplots.pdf                        Diagnostic plot output
├── scripts/
│   ├── PLab_misc_processing.R        Main pipeline (base R + Biostrings/seqinr/ggplot2; MAFFT, E-utilities)
│   ├── align_and_analyze.R           Alignment & per-gene characterization
│   ├── cds_analyses.R                ALL per-CDS analyses on the corrected extraction (stops, lengths, indels/duplications, glycosylation, entropy)
│   ├── collapse_F_trees.R            Collapse per-clade F NJ trees to their BS>=900 backbone for slide-legible renders (run on lab server)
│   └── fetch_genomes.py              NCBI E-utilities genome fetch
├── data/
│   ├── reference_genomes/            A1/A2/B1/B2 references (FASTA + GenBank) and PhiX/λ decoys
│   ├── raw_genomes/                  Retrieved per-accession FASTA
│   ├── alignments/                   Per-gene nt/aa alignments + alignment_metrics.csv
│   ├── processed_manifest.csv        Per-genome QC status, genotype, dates, ORF/entropy metrics
│   ├── collection_dates.csv          Collection date, country, host per sample
│   ├── fetch_accessions.txt          Accession manifest pinning the cohort
│   └── sessionInfo.txt               R session/environment record
├── docs/
│   ├── temporal_stratified_report.md Identity, entropy, and dN/dS by genotype × 5-year block
│   └── visualizations/               Figures (composition, identity, characterization, G duplication)
└── results/
    ├── graphics/
    │   ├── Tree_Clade_{A1,A2,B1,B2}.{png,pdf}        Per-clade F CDS NJ trees, BS = 1000
    │   ├── Clade_{A1,A2,B1,B2}_cds_F_entropy_plot.*  Site-wise Shannon entropy + hot-spot bands
    │   ├── Clade_{A1,A2,B1,B2}_cds_F_entropy_table.csv  Per-column entropy, states, gap counts
    │   ├── Clade_{A1,A2,B1,B2}_cds_F_regions.csv     Called hot-spot regions
    │   └── F_hotspot_domain_map.csv                  Hot-spots gap-corrected to codons + F domain (UniProt Q6WB98)
    └── indel_analysis/
        ├── per_sample_GF.csv         Per-record G/F lengths, dup class, glycosylation, frameshift
        ├── G_indels.csv              G-gene indel calls
        ├── G_dup_chronology.csv      G duplication class by year and genotype
        ├── G_glycosylation_by_duptype.csv  G length & O-/N-glyc counts by dup type
        └── F_indels.csv              F-gene indel calls
```

## Pipeline overview

1. **Acquire & curate.** NCBI E-utilities retrieve all 12–15 kb genomes under
   `("Metapneumovirus hominis"[Organism] OR "Human metapneumovirus"[Organism])`;
   collection date, country, and host are harvested per sample via `esummary`.
2. **Genotype & QC.** 6-mer composition assigns A1/A2/B1/B2; longest-ORF,
   decoy (PhiX/λ), and divergence tests reject contamination and non-coding
   records.
3. **Align & characterize.** MAFFT (deterministic FFT-NS-i) aligns genomes and
   per-gene amino acids; codons are reconciled onto the AA alignment. Gap-free
   AA/NT identity, per-site Shannon entropy, and pairwise dN/dS (`seqinr::kaks`)
   are computed per gene and stratified by genotype × fixed 5-year block
   (genotypes never pooled).
4. **Resolve G/F indels.** Anchored ORF-walking plus pairwise alignment to a
   **pre-duplication** A2 reference detects and classifies G duplications
   (111-/180-nt) and verifies F is frameshift-free; glycosylation and net
   charge are scored.

## Reproducing the analysis

The main pipeline is implemented in base R. Run from the project root in an
environment with MAFFT and the Biostrings/seqinr/ggplot2 packages available:

```r
source("scripts/PLab_misc_processing.R")
```

### CDS analyses on the corrected extraction

`scripts/cds_analyses.R` runs every per-CDS analysis against the corrected CDS
written by `align_individual_CDS_fun()`
(`data/alignments/<CDS>_call/RefMap_<Accession>_cds_<CDS>.fasta`). It supersedes
the CDS blocks previously split between `PLab_misc_processing.R` (Step 8) and
`figure_updates.R`, which read the older extraction.

```sh
Rscript scripts/cds_analyses.R          # or: HMPV_PRJ=/path/to/project Rscript scripts/cds_analyses.R
```

Sections: early/premature stop codons, CDS length by subtype, indel and G
duplication classification, glycosylation and charge, site-wise entropy with
hot-spots mapped to F codons and domains. All parameters are in the `CFG` block
at the top of the file.

Tables land in `results/cds_analysis/`, figures in `results/graphics/`.

> **Do not change `CFG$ent_quantile` or `CFG$ent_window` casually.** With
> `window = 15` and a *strict* `>` against the 0.95 quantile, `call_hotspots()`
> reproduces the region starts, ends and peak positions of the lab's
> `mutation_hotspots()` exactly for all four clades on the committed F tables.
> Either value shifts every hot-spot boundary.

Outputs (alignments, manifest, report, figures, and `results/indel_analysis/`)
are cached and keyed to the accession manifest, so a fixed query date pins the
cohort for reproducibility.

## Notes & caveats

- Public genomes over-represent recent years and genotype A2; the 180-nt allele
  is under-sampled among complete genomes (mostly G-only Sanger records), so the
  indel module pools gene-level records to recover it.
- Genotype/sublineage calls are heuristic (F-gene identity); adopting the
  Nextclade hMPV dataset would standardize sublineage assignment.
- Indels are scored against a **pre-duplication** reference; aligning to a
  post-duplication reference silently collapses the signal.

## Data source

Sequences and annotations: NCBI Nucleotide / GenBank
(<https://www.ncbi.nlm.nih.gov/nuccore>), taxon *Metapneumovirus hominis*
(taxid 3048148).
