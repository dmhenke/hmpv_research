# BCM_LabPiedra_IntoAnalysis — Slide Content Guide

> Markdown export of `BCM_LabPiedra_IntoAnalysis.pptx` (17 slides) for editing.
> Each section = one slide. Figure images are noted as `[IMAGE]` placeholders.
> Cohort: *Metapneumovirus hominis* complete genomes, NCBI Nucleotide (1982–2025).

> **Revision note (2026-07-01).** This guide has been updated with a batch of analysis edits, marked **`[UPDATE]`** / **`[NEW SLIDE]`** inline:
> - Slide 6: M2 gene now shown as two overlapping ORFs (M2-1 / M2-2).
> - **New** reference-strains slide and genotype-classification-history slide added after Slide 6.
> - Figure 2 (Slide 8): panel D changed from a dN/dS bar chart to a genotype **counts + %** table (`docs/visualizations/fig2_panelD_counts_table.png`).
> - Figure 3 (Slide 9): re-faceted **by gene** with **collection time on the x-axis** (`docs/visualizations/hmpv_temporal_identity_bygene.png`).
> - GISAID data-expansion note added to Methods (Slide 4) and Caveats (Slide 16).
> - **Part II expansion:** SH gene added to the Part II inquiry scope (Slide 11); Figure 4 (Slide 12) gains a subtype-independence follow-up note and a new graph — G-indel class by time **and** sampling location (`docs/visualizations/G_indel_by_time_and_geography.png`).
> - **Part II analyses:** Figure 5 (Slide 13) regenerated as a **three-subtype A2/B2/B1** comparison; three new slides added — G duplication **insertion location** (14a), **secretory-form / premature-stop** analysis (14b), and per-gene **antigenic/conserved-domain** conservation (14c, with B1 re-fetched from NCBI).
> - Figures regenerated in this session with Python/matplotlib (R was unavailable in the sandbox); an equivalent base-R script is provided at `scripts/figure_updates.R` for the pipeline.

---

## Slide 1 — Title

- **Kicker:** GENOMIC SURVEILLANCE · VIRAL EVOLUTION
- **Title:** The Human Metapneumovirus Genome: Evolution and the G / F Surface Genes
- **Part I** — Genome organization, genotype dynamics, and selection across three decades
- **Part II** — Attachment-glycoprotein (G) duplications and fusion-protein (F) conservation
- **Author:** David Henke M.P.H.
- **Cohort:** *Metapneumovirus hominis* complete genomes, NCBI Nucleotide (1982–2025)

---

## Slide 2 — Background

**Why surveil the HMPV genome and its G and F genes?**

1. **A pervasive respiratory pathogen** — Human metapneumovirus (Pneumoviridae; now *Metapneumovirus hominis*) is a leading cause of acute lower-respiratory infection in infants, older adults, and the immunocompromised, circulating in seasonal winter–spring epidemics.
2. **A compact non-segmented genome** — A ~13.3 kb negative-sense single-stranded RNA genome encodes nine proteins in fixed order (N–P–M–F–M2–SH–G–L). Four genetic subgroups (A1, A2, B1, B2) historically co-circulate.
3. **Defining the surface phenotype: G and F** — The attachment glycoprotein (G) is the most variable protein and drives antigenic change. The fusion protein (F) is highly conserved and is the principal neutralizing-antibody and vaccine target.
4. **Duplications reshape the G antigen** — Predominantly within A2 (sublineage A2.2.2), C-terminal duplications in G (a 180-nt and a 111-nt insertion) lengthen the protein and add O-glycosylation sites → a candidate glycan-shield immune-evasion mechanism.

---

## Slide 3 — Objective

**Aims of the analysis**

Build a reproducible, QC-gated genomic pipeline that:
- (i) characterizes HMPV genome structure, genotype dynamics, and selection over time
- (ii) resolves the insertion–deletion architecture of individual genes (G and F)
- (iii) quantifies the A2.2.2 duplication dynamics and confirms F-gene stability

**Four-step frame:**
1. **Acquire & curate** — Retrieve all public genomes under the current taxon (*Metapneumovirus hominis*) and harvest collection date, country, and host for every sample.
2. **Genotype & QC** — Classify into A1/A2/B1/B2 by 6-mer composition, rejecting contamination, non-coding garbage, and over-divergent records.
3. **Characterize & date** — Compute codon-aware identity, per-site entropy, and dN/dS per gene; stratify by genotype × fixed 5-year block.
4. **Resolve G / F indels** — Detect and classify G duplications (111-/180-nt) against a pre-duplication reference; verify F is frameshift-free.

*Footnote:* A2.2* observed to be the most abundant contemporary clade. (Bendal 2026)

---

## Slide 4 — Methods

**The pipeline**

1. **Acquire** — E-utilities pull all complete genomes (12–15 kb) under *Metapneumovirus hominis* (+ legacy name); collection_date, country and host harvested per sample via esummary.
2. **Genotype & QC** — 6-mer composition assigns A1/A2/B1/B2; longest-ORF, decoy (PhiX/λ) and divergence tests reject garbage and contamination.
3. **Codon-aware align** — MAFFT (deterministic FFT-NS-i) aligns genomes and per-gene amino acids; codons reconciled onto the AA alignment.
4. **Characterize** — Gap-free/included AA & NT identity, per-site Shannon entropy and pairwise dN/dS computed per gene.
5. **InDel module** — Anchored ORF-walking + pairwise alignment to the pre-duplication A2 reference detects and classifies G/F indels; scores glycosylation and charge.
6. **Stratify & plot** — Outputs keyed on genotype × 5-year block.

*Footer:* Every artifact is cached and reproducible; a fixed query date and accession manifest pin the cohort.

**`[UPDATE]` Planned data-source expansion — GISAID.** The current cohort is NCBI-only. GISAID (EpiRSV / the metapneumovirus resource) holds additional HMPV records, especially recent and geographically diverse submissions, that could enlarge the under-sampled 180-nt G-duplication and B-lineage sets. **Integration path (kept separate from the automated NCBI pull):** GISAID's Database Access Agreement prohibits automated/scripted access and scraping, so records are obtained by an authenticated **manual export** (search HMPV → download metadata TSV + FASTA) which is then ingested by the existing QC/genotyping/indel modules exactly as NCBI FASTA are. Deduplicate NCBI↔GISAID by accession/EPI ID and sequence hash, and preserve GISAID isolate acknowledgements/attribution as required by the terms. *No GISAID data has been pulled programmatically for this deck.*

---

## Slide 5 — Part I divider

**The HMPV genome and its evolution**

- Genome organization: nine genes in a fixed ~13.3 kb order.
- Genotype composition through three decades of sampling.
- Genome conservation and drift; identification and selection by gene.

---

## Slide 6 — Part I · Genome

**Organization of the ~13.3 kb HMPV genome**

Gene diagram (3′ → 5′): **N – P – M – F – M2 – SH – G – L**
*Gene order and relative length drawn to scale from the A2 reference (FJ168779). F and G — the surface-protein genes examined in Part II — are highlighted.*

**`[UPDATE]` Depict the M2 gene as two overlapping ORFs.** The single M2 transcription unit encodes **two separate proteins from overlapping reading frames**: **M2-1** (transcription anti-terminator/processivity factor) and **M2-2** (regulator of the RNA-synthesis switch). In the genome graphic, split the M2 box into two stacked/offset sub-boxes (M2-1 above, M2-2 below-right) with a short overlap bracket, rather than a single "M2" block. Measured from the four reference genomes, the coordinates are highly consistent across subgroups:

| Protein | Coding length | Product | ORF overlap with partner |
|---|---|---|---|
| **M2-1** | 564 nt · 187 aa | matrix protein 2-1 | ~53 nt |
| **M2-2** | 216 nt · 71 aa | matrix protein 2-2 | ~53 nt (M2-2 start upstream of M2-1 stop) |

*Both ORFs sit within the ~4.7–5.5 kb M2 unit; M2-2 initiates before M2-1 terminates, so the two frames overlap by ~53 nt. (Coordinates from local GenBank references A1 NC_039199, A2 FJ168779, B1 AY525843, B2 FJ168778.)*

- **Internal genes (N, P, M, M2 [M2-1 + M2-2], & L):** Replication and packaging machinery. Strongly conserved across all subgroups and time. L, the polymerase, is the largest gene (~6 kb).
- **Surface genes (F, SH, & G):** Exposed to the immune system. F mediates fusion and is conserved. SH and especially G are the most variable, carrying the antigenic signal.
- **Four co-circulating subgroups:** A1, A2, B1 and B2 are distinguished genome-wide. A2, host of the G duplications, dominates the contemporary record.

---

## `[NEW SLIDE]` Slide 6a — Part I · The reference strains

**The four subgroup reference genomes anchoring the analysis**

Every identity, dN/dS, and indel call in this study is scored against one of four subgroup reference genomes — the original van den Hoogen isolates from the Netherlands that define A1/A2/B1/B2. Origin metadata and structure are drawn directly from the local GenBank records.

| Subgroup | Strain (isolate) | Accession | Collected | Location | Host | Genome length | G CDS |
|---|---|---|---|---|---|---|---|
| **A1** | 00-1 (prototype) | NC_039199 | c. 2000* | Netherlands | *Homo sapiens* | 13,350 nt | 711 nt / 236 aa |
| **A2** | NL/00/17 | FJ168779 | 02-Apr-2000 | Netherlands | *Homo sapiens* | 13,336 nt | 660 nt / 219 aa |
| **B1** | NL/1/99 | AY525843 | c. 1999* | Netherlands | *Homo sapiens* | 13,293 nt | 675 nt / 224 aa |
| **B2** | NL/94/01 | FJ168778 | 07-Jan-1994 | Netherlands | *Homo sapiens* | 13,282 nt | 711 nt / 236 aa |

\* A1 (NC_039199, RefSeq derived from the 00-1 prototype) and B1 (AY525843) records do not carry an explicit `collection_date` qualifier; dates are inferred from the strain designation and the original description. A2 and B2 dates are taken verbatim from the GenBank `collection_date` field.

**Talking points:**
- **A single geographic/temporal origin.** All four references are Dutch isolates from 1994–2000, sequenced by the group that first described HMPV (van den Hoogen et al., 2001). They are convenient, well-characterized anchors — not a globally representative panel — which is worth stating explicitly.
- **Pre-duplication A2 anchor.** The A2 reference NL/00/17 (FJ168779) carries the **ancestral 219-aa G** with *no* C-terminal duplication; this is exactly why it is used as the pre-duplication reference for the G indel module (Slide 14).
- **Structure is tightly constrained.** Total genome length varies by <70 nt across all four subgroups (13,282–13,350 nt); the visible structural difference between references is concentrated in the G CDS (660–711 nt), foreshadowing the Part II length analysis.

---

## `[NEW SLIDE]` Slide 6b — Part I · How genotypes have historically been classified

**From G/F gene phylogeny to genome-wide, standardized nomenclature**

HMPV genotyping has *not* historically rested on a single gene. The scheme evolved in three broad phases:

1. **Original two-lineage / four-sublineage scheme (2002–2004).** After HMPV was described (van den Hoogen et al., 2001), phylogenetic analysis split it into **two main genetic groups, A and B**, each further divided into two sublineages — **A1, A2, B1, B2** (van den Hoogen et al., 2004). These assignments were built primarily on the **F and G genes** (and supported by N/M/P), *not* the G gene alone.
2. **The role of G vs F.** Genotype grouping is **concordant** whether the F or the G gene is used, but because **G is the most variable gene it gives the best between-lineage discrimination**, so G-gene sequencing became the common surveillance tool. F is more conserved and is used where a stable, alignable target is preferred. So the honest answer to "has classification been only on the G gene?" is **no** — it has been F/G-concordant, with G favored for resolution and F for robustness.
3. **Sublineage expansion and standardization (2006–present).** Later work subdivided A2 into **A2a / A2b** (and further into A2b1/A2b2 and the duplication-bearing **A2.1 / A2.2** clades) using F and N phylogeny. Because different labs used different markers and names, the field is now converging on **whole-genome phylogeny and a standardized reference dataset — the Nextclade hMPV dataset (2025)** — to make sublineage calls reproducible across studies.

**Where this pipeline sits:** genotype calls here are a **heuristic** based on 6-mer composition and F-gene identity to the four references — fast and concordant with the A/B sublineage scheme, but not a formal phylogenetic sublineage assignment. Adopting the Nextclade hMPV dataset (see Caveats) would standardize sublineage naming (e.g., A2.2.1 vs A2.2.2).

---

## Slide 7 — Part I · Figure 1

**Genotype composition through time**

`[IMAGE]` — QC-passing genomes per subgroup in fixed 5-year calendar blocks (genotypes never pooled).

**What it shows:**
- All four subgroups co-circulate; sampling is heavily concentrated in 2015–2024.
- A2 is the most sequenced lineage in every recent block, reflecting both prevalence and sequencing focus.
- B2 rises markedly in 2020–2024; B1 remains a steady minority.
- Sparse pre-2005 sampling means early-era trends should be read with caution.

**Takeaway:** Contemporary surveillance is A2-dominated, the lineage in which the Part II duplications arise.

---

## Slide 8 — Part I · Figure 2

**Genome-wide classification and characterization**

`[IMAGE]` — Four-panel dashboard across all QC-passing genomes (A1/A2/B1/B2).

**What it shows:**
- **A.** QC outcomes: A2 dominates the public record, followed by B2 and B1; A1 is rare.
- **B.** Gap-free AA identity is ~99% for internal genes (N, P, M, F, L) but drops sharply for SH and G.
- **C.** The G gene shows a discrete multi-modal length distribution; A2 carries the longer alleles.
- **D.** `[UPDATE]` **Now a genotype counts + % table** (replaces the former dN/dS bar chart). Composition of the QC-passing complete-genome cohort. New image: `docs/visualizations/fig2_panelD_counts_table.png`.

  | Genotype | Reference strain | Genomes (n) | % of cohort |
  |---|---|---|---|
  | A1 | 00-1 (NC_039199) | 15 | 1.5% |
  | A2 | NL/00/17 (FJ168779) | 573 | 57.0% |
  | B1 | NL/1/99 (AY525843) | 145 | 14.4% |
  | B2 | NL/94/01 (FJ168778) | 272 | 27.1% |
  | **Total** | — | **1,005** | **100.0%** |

  *Note: the dN/dS selection signal formerly in panel D is retained on Slide 8's takeaway and in the Synthesis (Slide 10); if you want to keep it visible, move it to a caption rather than dropping it. Counts are the complete-genome cohort (same denominator as panel A), not the 2,370-record gene-level indel set.*

**Takeaway:** Variation concentrates in the G and SH surface proteins; the internal machinery and F are conserved. A2 alone accounts for **57%** of QC-passing complete genomes, the lineage in which the Part II duplications arise.

---

## Slide 9 — Part I · Figure 3

**Protein conservation across genes and eras**

`[UPDATE]` **Re-faceted by gene, with collection time on the x-axis** (was: one panel per 5-year block, genes on the x-axis). New image: `docs/visualizations/hmpv_temporal_identity_bygene.png` — a 3×3 grid, one panel per gene (N, P, M, F, M2-1, M2-2, SH, G, L); x-axis = 5-year collection block; y-axis = gap-free AA identity (%); one coloured line per subgroup. This reads as a **conservation-through-time trajectory per gene**, making temporal trends directly legible.

**What it shows:**
- Internal genes (N, P, M, M2-1, M2-2, & L) sit at ~95–100% identity across every time block, essentially flat lines.
- **G** shows the clearest downward trajectory over time (A2 and B2 drift from ~90% toward ~77–82% by 2020–2025), and **SH** is the noisiest gene — consistent with sustained antigenic drift on the surface proteins.
- The **F** gene stays tightly conserved across three decades, with no temporal erosion of identity — a near-flat line at ~98–100%.
- Single-point excursions in sparse early blocks (e.g., SH pre-2000) reflect small N, not true diversity.

**Data-cleaning note:** records reporting 0% AA identity for conserved genes in n=1 early blocks are missing-gene artifacts (partial/G-only entries) and were dropped as NA before plotting; "Undated" records are excluded from the time axis.

**Takeaway:** Conservation is temporally stable: F is a durable target, while G shows a genuine downward identity trajectory (rising drift).

---

## Slide 10 — Part I · Synthesis

**How the HMPV genome is evolving**

- **A conserved core, a variable surface** — Replication genes and F hold ~99% amino-acid identity genome-wide; diversity is concentrated in the G and SH surface proteins.
- **Purifying selection dominates** — dN/dS is below 1 for every gene, but is highest at G and SH, marking them as the loci under the strongest diversifying pressure.
- **An A2-dominated present** — Genotype A2 is the most-sequenced lineage of the contemporary era, with B2 rising since 2020.
- **Time-resolved and reproducible** — Genotype × 5-year stratification, now anchored by per-sample collection dates, turns the static record into a measurable temporal trend.

---

## Slide 11 — Part II divider

**The attachment (G), fusion (F), and small hydrophobic (SH) genes** `[UPDATE: SH added]`

- **G** — the most variable protein: C-terminal duplications and a shifting glycan shield.
- **F** — the conserved fusion machinery: frameshift-free and a rational vaccine target.
- **`[UPDATE]` SH** — the small hydrophobic protein: the **second-most variable surface gene** after G (lowest AA identity after G in Figures 2–3, noisiest temporal trajectory). Added to the Part II inquiry to (i) characterize its indel/length variation and premature-stop/truncation patterns, (ii) test whether its diversity tracks G's antigenic drift, and (iii) serve as a second variable-gene contrast to F's conservation. *(Retitle this divider "G, F, and SH surface genes" and add the SH bullet to the deck.)*
- Indels resolved against a pre-duplication reference to avoid misassembly artifacts.

---

## Slide 12 — Part II · Figure 4

**Chronology of the G-gene duplication across genotypes**

`[IMAGE]` — G sequences by collection year, faceted by genotype (A1 / A2 / B1 / B2) and coloured by duplication class (none / 111-nt / 180-nt / minor indel).

**What it shows:**
- A2 G genomes shift from no duplication (purple) to duplication-bearing alleles from ~2015.
- The 180-nt form (green) peaks in A2 ~2017, then persists at low frequency through 2024.
- The 111-nt form (salmon) dominates A2 from 2019, peaks in 2023; consistent with 180→111 partial deletion (180 − 69 = 111 nt).
- No longer A2-restricted: duplications now also arise in B1 (111-nt, 2015–2019) and B2 (111-/180-nt, 2023–2025).

**Takeaway:** The 111-nt allele dominates contemporary A2, and G duplications have now emerged independently in B1 and B2.

**`[UPDATE]` Follow-up — each subtype is analyzed independently.** The chronology above is not pooled across genotypes: each subtype (A1/A2/B1/B2) is faceted separately, and **each major indel set is attributed uniquely to its own subtype**. This matters because the "same" 111-nt or 180-nt length change in different subtypes is *not assumed to be the same event* — the duplications in A2, B1, and B2 are scored against that subtype's own pre-duplication reference and reported as subtype-specific occurrences (A2 180-nt ~2017 → 111-nt from 2019; B1 111-nt 2015–2019; B2 111-/180-nt 2023–2025). Convergent length does not imply shared ancestry; a phylogenetic test (future work) is needed to confirm whether the B1/B2 duplications are independent gains or introgression from A2.

**`[UPDATE]` New graph — G-indel breakdown by time *and* sampling location.** Image: `docs/visualizations/G_indel_by_time_and_geography.png`. A 3×3 small-multiple: one panel per top sampling country (USA, China, Australia, Netherlands, Peru, Kenya, Japan, Greece; remainder + undisclosed = "Other"), x-axis = 5-year collection block, stacked bars = G duplication class (none / 111-nt / 180-nt / minor indel). Built from the 2,370-record gene-level set joined to harvested country metadata (`data/geo_metadata.csv`; geographic coverage 2,370/2,370, collection year 2,243/2,370).

**What the geographic view adds:**
- **Sampling is heavily geographically skewed.** The USA alone contributes ~1,080 G records (and ~470 of the ~654 duplication-bearing alleles); China (521), Australia (223), and the Netherlands (129) follow. Any global claim about duplication frequency is really a claim about these few well-sequenced countries.
- **The 111-nt allele's rise is broad, not local.** 111-nt (salmon) surges from ~2015–2020 across the USA, Australia, Japan, and Greece, and appears in China only in the most recent blocks — a multi-continent expansion rather than a single-country phenomenon.
- **The 180-nt allele is geographically narrow.** 180-nt (green) is essentially confined to the USA, Australia, the Netherlands, and South Africa (in "Other"), consistent with its low overall frequency and under-sampling in complete genomes.
- **Sampling gaps are real caveats.** Peru and Kenya are almost entirely "no dup / minor indel," which likely reflects G-only Sanger sampling and reference/assembly choices as much as true regional absence.

**Takeaway:** Duplication-bearing G alleles concentrate in the most heavily sequenced countries; the 111-nt allele's spread is multi-continental while the 180-nt allele remains geographically restricted.

---

## Slide 13 — Part II · Figure 5

**G length separates duplication-bearing A2 from B1 and B2**

`[UPDATE]` **Now a three-subtype comparison — A2, B2, and B1** (was A2 vs B2 only). Regenerated with correct per-subtype populations. New image: `docs/visualizations/fig5_A2_B2_B1_comparison.png`. Populations (gene-level G/F records): **A2 = 1,284, B2 = 652, B1 = 398.**

**What it shows:**
- **A. Composition** — the three contemporary lineages by record count; A2 dominates, B1 is the smallest.
- **B. Per-gene AA identity** — internal genes and F are high (~97–100%) in all three subtypes; **G is the lowest in every subtype** (A2 ~80%, B1/B2 higher), SH second-lowest. B1 is now shown alongside A2/B2.
- **C. G length distribution** — A2 is clearly **multi-modal** (a pre-duplication peak plus longer duplication-bearing alleles; median 771 nt), whereas **B2 (median 714 nt) and B1 (median 726 nt) are tighter**; dashed lines mark each subtype's reference length (A2 660, B1 675, B2 711 nt).

**Population note:** B2 and B1 carry far fewer duplication-bearing alleles than A2, so their G-length spread is narrower; the A2 second mode is the duplication signal. Panel B's B1 per-gene identities are aggregated from the temporal-stratified report; panel C uses the full gene-level set.

**Takeaway:** Across all three subtypes the duplication is a **discrete length shift**, and it is overwhelmingly an A2 phenomenon; B1/B2 remain close to their unduplicated reference lengths.

---

## Slide 14 — Part II · G Gene

**The G duplication–deletion model and the glycan shield**

Length model (C-terminal mucin-region duplications, predominantly A2):
- **Ancestral G** — 219 aa · no duplication
- **180-nt dup** — 279 aa · +60 aa · peaks 2017
- **111-nt dup** — 256 aa · +37 aa · dominant 2019→

- **A predominantly A2 event** — Both insertions sit in G's C-terminal mucin domain; length rises from 219 aa (none) to 256 aa (111-nt) and 279 aa (180-nt). Once thought A2-restricted, they now also arise independently in B1 (2015–2019) and B2 (2023–2025).
- **A growing glycan shield** — The duplications add many Ser/Thr O-glycosylation sites and net positive charge, plausibly masking neutralizing epitopes (immune-evasion hypothesis).
- **Duplication then deletion** — The 180-nt form preceded the 111-nt form (180 − 69 = 111), consistent with expansion followed by partial deletion rather than two independent gains.
- **Reference choice matters** — Indels are scored against a PRE-duplication A2 reference; aligning to a post-duplication reference silently collapses the signal (documented misassembly).

---

## `[NEW SLIDE]` Slide 14a — Part II · Where do the G duplications insert?

**Insertion location within and between subtypes**

`[IMAGE]` — `docs/visualizations/G_duplication_insertion_location.png`. Each point is the primary (largest) insertion of one duplication-bearing G, plotted at its position along the G protein **relative to that subtype's own pre-duplication reference**; rows = A2 / B1 / B2, colour = duplication class (111-nt salmon, 180-nt green). A domain schematic (cytoplasmic tail / TM anchor / mucin ectodomain) runs beneath each row. Derived from the pipeline's reference-anchored pairwise alignment (`results/indel_analysis/G_indels.csv`, `RefAApos`).

**What it shows — the two-part answer to "same location?":**
- **Within a subtype: yes, tightly clustered.** In A2, the primary insertions concentrate in the **C-terminal mucin ectodomain** (111-nt median ~aa 158, IQR 157–172; 180-nt median ~aa 185). All insertions fall well downstream of the TM anchor (~aa 33–53) — none disrupt the membrane anchor.
- **Between subtypes: not at the identical residue.** In each subtype's own coordinate the anchored insertion point differs (A2 ~158–185; **B1 ~aa 225**; **B2 ~aa 234**), sitting near each subtype's C-terminus. This — together with the independent time-courses (Fig 4) — supports **independent duplication events per subtype**, not one shared ancestral insertion.
- **Caveat:** tandem duplications are intrinsically ambiguous to align (the block can be placed on either copy), so the within-A2 spread partly reflects alignment placement, not true positional diversity. The robust conclusion is *domain-level* co-localization (mucin ectodomain) with subtype-specific anchor points.

**Takeaway:** All G duplications land in the C-terminal mucin ectodomain, but the exact insertion coordinate is subtype-specific — consistent with recurrent, independent gains.

---

## `[NEW SLIDE]` Slide 14b — Part II · Is there a secretory (truncated) form of G?

**Premature stop codons: location by subtype and over time**

`[IMAGE]` — `docs/visualizations/G_stop_codons_by_subtype_time.png`. Panel A: distribution of the G ORF length (= position of the stop codon) by subtype, with the premature-stop/truncated region shaded and reference lengths marked. Panel B: genuine truncated G records (stop >15 aa upstream of the reference end) by collection year. Failed/partial records (<50 aa) were excluded as artifacts.

**What it shows:**
- **Premature stops are uncommon and sporadic.** Truncated G (stop ≥15 aa early) occurs in **~2.5% of A2, ~1.5% of B1, but ~9.9% of B2** (of ≥50-aa records); when present, stops cluster around aa ~150–205 (B2 median ~152; A2 median ~186). No systematic increase over time — the truncated points scatter across years without a trend.
- **Accuracy note — this is *not* evidence of a secreted G.** HMPV G is a **type II membrane glycoprotein**: the membrane anchor (TM ~aa 33–53) sits near the **N-terminus**, upstream of every observed premature stop. A stop in the ectodomain therefore yields a **C-terminally truncated but still membrane-bound** protein — it does **not** release a soluble/secreted ectodomain. A bona fide secreted G (as in RSV, produced from a second internal AUG within the TM) would require **loss of the N-terminal anchor**, which premature stops do not cause. We found no conserved internal-start/anchor-loss signature; the truncations are best read as sporadic loss-of-function or sequencing/assembly noise, concentrated in B2.

**Takeaway:** Early stop codons in G are rare, B2-skewed, and located in the ectodomain — they truncate G but leave it membrane-anchored, so they do **not** constitute a secretory form; a secreted G would need a different (N-terminal) mechanism not seen here.

---

## `[NEW SLIDE]` Slide 14c — Part II · Antigenic sites & conserved domains, per gene and subtype

**Per-residue conservation across G, F, and SH**

`[IMAGE]` — `docs/visualizations/antigenic_conserved_domains_by_gene_subtype.png`. One panel per surface gene (G / F / SH); x-axis = residue position (each subtype in its own reference coordinate); y-axis = per-residue % identity to that subtype's reference (BLOSUM62 pairwise anchoring, 7-aa smoothed); one line per subtype (A2/B2/**B1**). Shaded spans annotate domains/known antigenic regions from protein topology and literature. **B1 sequences were re-fetched from NCBI (40 G / 42 F / 41 SH complete-genome records) and aligned for this figure.**

**What it shows (analyzed per gene independently):**
- **G** — conserved cytoplasmic tail and TM anchor (~100%), then a **highly variable mucin ectodomain** (dropping to 60–90%) that coincides with the O-glycosylation/duplication region — i.e. the putative antigenic surface and glycan-shield zone. Variability is high in all three subtypes.
- **F** — **near-100% conservation across the entire length** in every subtype, with only sparse, narrow dips; the fusion peptide, heptad repeats (HRA/HRB), and antigenic-site-III region are all conserved. This is the structural basis for F as a broadly protective immunogen.
- **SH** — conserved N-terminal cytoplasmic/TM segment, **variable ectodomain** (especially the C-terminus), intermediate between F (conserved) and G (most variable) — supporting SH's addition to the Part II inquiry.

**Method caveat:** conservation is measured *within* each subtype against its own reference (so this maps intra-subtype antigenic variability, not A/B between-lineage distance); N is modest (A2 17, B2 35, B1 40–42), so treat fine features cautiously. Antigenic-site coordinates are approximate literature/topology annotations, not experimentally mapped epitopes for this cohort.

**Takeaway:** F is uniformly conserved (durable vaccine target); G's mucin ectodomain and SH's C-terminal ectodomain carry the antigenic variability, consistent across A2, B1, and B2.

---

## Slide 15 — Part II · F Gene

**The fusion protein: a stable vaccine anchor**

Key stats:
- **~99%** — AA identity to reference, every 5-year block
- **0** — frameshifts across 2,370 genotyped genomes
- **1620 nt** — modal F coding length · no frameshift indels

- **Conserved where G is variable** — Unlike G, the F gene shows no frameshift indels and no temporal drift in identity. Hypothesis: the fusion machinery is under tight functional constraint.
- **The rational immunogen** — F is the dominant neutralizing-antibody target; its stability across subgroups and decades supports broadly protective F-based vaccines and monoclonals.
- **A built-in negative control** — F's stable reading frame also validates the indel pipeline: the same method that flags G duplications reports F as frameshift-free.

---

## Slide 16 — Caveats

**Limitations and future directions**

**Limitations:**
- Sampling bias: public genomes over-represent recent years and A2; 180-nt strains are under-sampled in complete-genome records (mostly G-only fasta entries).
- Clade calls are heuristic (F-gene identity); adoption of a standard format, e.g. the Nextclade hMPV dataset, would standardize sublineage assignment.
- Temporal trends depend on the collection_date qualifier; records lacking a date are retained but excluded from dated trends.

**Future directions:**
- **`[UPDATE]` Expand beyond NCBI to GISAID.** Add GISAID HMPV records (via a terms-compliant authenticated export, not scripted access) to enrich the under-sampled 180-nt and B-lineage sets; deduplicate against NCBI and carry required isolate attributions. This directly mitigates the sampling-bias limitation above.
- Integrate Nextclade typing and phylogenetic dating to place duplications on a time-resolved tree.
- Map new O-/N-glycosylation sites onto G structure to test the glycan-shield hypothesis.
- Introduce antigenic information.
- Correlate G duplication class with collection geography, host and clinical severity (now that country/host are captured).

---

## Slide 17 — Conclusion

**A conserved genome with a fast-moving surface**

Part I shows an HMPV genome held under strong purifying selection, with antigenic change concentrated in the G and SH surface proteins of an A2-dominated population. Part II resolves that change: G is sweeping through successive C-terminal duplications, the 111-nt allele now dominant, while F remains conserved and frameshift-free, anchoring vaccine and therapeutic design.
