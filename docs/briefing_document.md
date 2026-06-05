# Scientific Briefing: Human Metapneumovirus (hMPV) Genetics & Evolution

This briefing document provides a comprehensive, literature-backed overview of the genetic architecture, annotation pipelines, lineage diversity, contemporary evolutionary trends, and clinical profile of Human Metapneumovirus (hMPV).

---

## 1. Genome Architecture & Reference Sequences

Human Metapneumovirus (hMPV) is an enveloped, negative-sense, single-stranded RNA virus belonging to the family *Pneumoviridae* (genus *Metapneumovirus*). Its genome is approximately 13 kilobases (kb) in length and contains eight genes encoding nine proteins, arranged in the following conserved 3' to 5' order:

$$\text{3'-N - P - M - F - M2 - SH - G - L-5'}$$

### Gene Architecture and Protein Functions

1.  **N (Nucleoprotein):** Encapsidates the viral genomic RNA to form the ribonucleoprotein (RNP) complex, protecting the viral RNA from host nucleases and serving as the template for transcription and replication.
2.  **P (Phosphoprotein):** Acts as a cofactor for the viral RNA-dependent RNA polymerase (L), linking the L polymerase to the N-RNA template.
3.  **M (Matrix Protein):** Essential for viral assembly and budding. It forms a structural layer beneath the viral envelope, coordinating interactions between the envelope glycoproteins and the RNP.
4.  **F (Fusion Glycoprotein):** Mediate viral entry by promoting membrane fusion between the viral envelope and the host cell membrane. F is a major target of neutralizing antibodies and is relatively conserved compared to G.
5.  **M2 (M2-1 and M2-2 Proteins):** The M2 gene contains two overlapping open reading frames (ORFs). **M2-1** acts as a transcriptional elongation factor, preventing premature termination. **M2-2** regulates the balance between viral transcription and genome replication.
6.  **SH (Small Hydrophobic Protein):** A viroporin that integrates into cell membranes and is thought to play a role in modulating cell permeability and evading the host's innate immune response.
7.  **G (Attachment Glycoprotein):** Responsible for attachment to host cell surface receptors. It is heavily glycosylated (O-linked and N-linked) and is the most variable gene in the hMPV genome.
8.  **L (Large RNA-dependent RNA Polymerase):** The viral polymerase responsible for genomic replication, mRNA transcription, capping, and polyadenylation.

### Primary Reference Sequences

To pull high-quality reference sequences, query the following accession numbers:

| Genetic Subgroup | Strain | Accession | Database Links | Description |
| :--- | :--- | :--- | :--- | :--- |
| **A1** | 00-1 | **NC_039199** | [NCBI Nucleotide](https://www.ncbi.nlm.nih.gov/nuccore/NC_039199) | RefSeq Standard Prototype |
| **A2** | NL/00/17 | **FJ168779** | [NCBI Nucleotide](https://www.ncbi.nlm.nih.gov/nuccore/FJ168779) | High-quality Group A2 reference |
| **B1** | NL/1/99 | **AY525843** | [NCBI Nucleotide](https://www.ncbi.nlm.nih.gov/nuccore/AY525843) | Original prototype isolate (NL/1/99) |
| **B2** | NL/94/01 | **FJ168778** | [NCBI Nucleotide](https://www.ncbi.nlm.nih.gov/nuccore/FJ168778) | High-quality Group B2 reference |

---

## 2. Genome Annotation Protocols

Annotating hMPV genomes requires specialized pipelines to handle transcription start/stop signals and overlapping ORFs.

### Annotation Pipelines
*   **VIGOR4 (Viral Genome ORF Reader):** A tool optimized for viral genomes, using specialized protein databases to match and annotate ORFs. Available through the BV-BRC (Bacterial and Viral Bioinformatics Resource Center).
*   **NCBI Viral Genome Annotation Pipeline (VADR):** Evaluates sequences against reference models to identify structural abnormalities, framing issues, and correctly annotate proteins.
*   **Nextclade (CLI/Web):** Provides rapid, alignment-based translation and mutation calling against the hMPV reference. Excellent for quick clade determination and amino acid mutation profiling.

### Hypervariable Region Annotation (The G Gene)
The G gene poses substantial alignment challenges due to **hypervariability**, **nucleotide insertions/deletions**, and **length polymorphisms**.
*   **Frame Shift Prevention:** The G gene contains multiple potential start codons (ATGs) and termination codons, which can cause annotation pipelines to misidentify the true open reading frame. It is recommended to perform translation-guided nucleotide alignment (e.g., using `TranslatorX` or standard codon-aware aligners like `MAFFT --amino`) before generating annotation boundaries.
*   **Glycosylation Sites:** The G protein is rich in Serine (S) and Threonine (T) residues, serving as targets for heavy O-linked glycosylation. Annotation should log these regions, as they contribute significantly to antigenic drift and host immune evasion.

---

## 3. Genetic Diversity & Lineage Classification

hMPV is classified into two distinct genetic lineages, **Group A** and **Group B**, which share roughly 80% nucleotide identity across the entire genome, but as little as 30-50% identity in the variable G gene.

### Subgroups and Clades
Groups A and B are further subdivided into subgroups:
*   **Group A:** Subdivided into **A1** and **A2**.
*   **Group B:** Subdivided into **B1** and **B2**.

Within these subgroups, further evolution has led to distinct clades, particularly within A2 (e.g., **A2a**, **A2b**, **A2c**). 

### Molecular Typing Targets
Phylogenetic typing is primarily conducted on two genomic targets:
1.  **F Gene (Fusion Protein):** Due to its structural conservation and lower sequence drift, the F gene is ideal for broad subgroup classification and stable phylogenetic tree construction.
2.  **G Gene (Attachment Protein):** Because of its extreme variability, G gene sequencing is used for fine-grained epidemiological surveillance, tracing transmission chains, and tracking newly emerging lineages.

---

## 4. Contemporary Strains & Evolutionary Trends

hMPV was first isolated in 2001 in the Netherlands by van den Hoogen et al., though retrospective studies showed it has been circulating in humans since at least the late 1950s. Molecular clock analyses suggest it diverged from **Avian Metapneumovirus Type C (AMPV-C)** several hundred years ago.

### G Gene Duplication Events
The most notable contemporary evolutionary shift in hMPV is the emergence of strains carrying large genomic duplications in the attachment (G) glycoprotein gene:
*   **180-Nucleotide (nt) Duplication:** First observed in A2 strains around 2011, this duplication inserts a repetitive sequence into the C-terminal region of the G protein.
*   **111-Nucleotide (nt) Duplication:** A second variant commonly observed in circulating A2 strains.
*   **Duplication-Deletion Model:** Current evolutionary models suggest that the 111-nt duplication variant did not arise independently; instead, it evolved from an ancestor carrying the 180-nt duplication via a subsequent 69-nt deletion event.
*   **Immunological Benefit:** Similar to duplications observed in RSV, these insertions introduce multiple additional O-linked glycosylation sites. This increases the shielding of viral epitopes, allowing the contemporary virus to evade pre-existing host neutralizing antibodies more effectively.

### Genomic Surveillance Tools
*   **Nextstrain (hmpv):** Nextstrain maintains live-updating phylogenies of globally collected hMPV sequences, allowing researchers to track the relative prevalence of subgroups A and B, the displacement of traditional lineages by G-duplication clades, and mutations in the F protein that could affect therapeutic mAb development.
*   **Pathoplexus:** A specialized open-source platform hosting virus sequences and metadata, offering integrated tools for phylogenetic exploration.

---

## 5. Clinical Profiles & Host Risk Factors

### Clinical Manifestations: URTI vs. LRTI

| Feature | Upper Respiratory Tract Infection (URTI) | Lower Respiratory Tract Infection (LRTI) |
| :--- | :--- | :--- |
| **Common Symptoms** | Rhinorrhea, nasal congestion, cough, sore throat, low-grade fever. | Wheezing, dyspnea, severe tachypnea, high fever, retractions. |
| **Clinical Diagnosis** | Common cold, pharyngitis, acute otitis media (secondary). | Bronchiolitis, pneumonia, acute bronchitis, asthma exacerbation. |
| **Localization** | Restricted to the upper airways (nasopharynx). | Spreads to the bronchioles, alveolar space, and lung parenchyma. |
| **Pathophysiology** | Mild mucosal inflammation and mucus production. | Epithelial necrosis, inflammatory cell infiltration, airway obstruction. |

### At-Risk Populations

1.  **Infants and Young Children:** hMPV is a leading cause of pediatric hospitalization for respiratory tract infections, second only to RSV. Almost all children are seroconverted by age 5.
2.  **The Elderly:** Infection in older adults (65+) can cause severe pneumonia, often clinically indistinguishable from influenza or RSV, leading to significant morbidity.
3.  **Immunocompromised Individuals:** Patients undergoing chemotherapy, solid organ transplant recipients, and HIV patients suffer prolonged viral shedding, high rates of lower respiratory tract progression, and elevated mortality.

### Severity and Lineages
Epidemiological studies indicate that all four subgroups (A1, A2, B1, B2) co-circulate, with one subgroup typically dominating in a given season, followed by shift patterns. While some cohort studies have suggested that Group A strains (specifically subgroup A1 or emerging A2 variants with G duplications) may be linked to slightly more severe clinical outcomes or higher viral loads, findings are inconsistent. Host risk factors (age, underlying asthma, immunosuppression) remain the primary drivers of disease severity.
