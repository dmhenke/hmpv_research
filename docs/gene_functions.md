# hMPV Gene Functions & Molecular Interactions

This document compiles detailed functional annotations, interactions, and replication associations for the eight genes within the Human Metapneumovirus (hMPV) genome.

```mermaid
geomap
    title hMPV Genome Layout (3' to 5')
    3'-N (Nucleoprotein) --> P (Phosphoprotein)
    P --> M (Matrix)
    M --> F (Fusion Glycoprotein)
    F --> M2 (M2-1 / M2-2 ORF)
    M2 --> SH (Small Hydrophobic)
    SH --> G (Attachment Glycoprotein)
    G --> L (Large RdRp Polymerase)-5'
```

---

## 1. N (Nucleoprotein)
*   **Approximate Size:** ~1.2 kb (394 amino acids)
*   **Cellular Location:** Cytoplasm (specifically localized in viral replication factories or inclusion bodies).
*   **Replication Role:** 
    *   Coats and encapsidates the single-stranded negative-sense RNA genome and its positive-sense antigenomic replication intermediate.
    *   Creates a protective ribonuclease-resistant helical capsid structure.
    *   Acts as the template for transcription and replication, keeping the genomic RNA in an open, template-ready conformation accessible to the viral RNA-dependent RNA polymerase (RdRp).
*   **Key Associations:** 
    *   Binds directly to viral genomic RNA.
    *   Associates with the **Phosphoprotein (P)**, which keeps N in a soluble, monomeric form ($N_0$) before encapsidation, preventing non-specific binding of cellular RNAs.
    *   Interacts with the **Matrix (M) protein** to drive viral packaging during assembly.

---

## 2. P (Phosphoprotein)
*   **Approximate Size:** ~0.9 kb (294 amino acids)
*   **Cellular Location:** Cytoplasm.
*   **Replication Role:** 
    *   Essential non-catalytic cofactor for transcription and replication.
    *   Serves as a molecular bridge, recruiting the bulky **L polymerase** to the encapsidated **N-RNA** ribonucleoprotein (RNP) template.
    *   Functions as a chaperone for newly synthesized monomeric N ($N_0$) to prevent premature self-aggregation.
*   **Key Associations:** 
    *   Forms tetramers via a central coiled-coil domain.
    *   Directly binds the **N protein** (both monomeric $N_0$ and polymerized nucleocapsid N) and the **L polymerase** protein.

---

## 3. M (Matrix Protein)
*   **Approximate Size:** ~0.8 kb (254 amino acids)
*   **Cellular Location:** Inner face of the host cell plasma membrane.
*   **Replication Role:** 
    *   The primary organizer of viral assembly and budding.
    *   Condenses the viral RNP core, terminating active viral transcription/replication.
    *   Coordinates the transport of the RNP complex to the plasma membrane.
    *   Interacts with the cytoplasmic tails of surface envelope proteins (**F**, **G**, and **SH**) to recruit them to budding microdomains.
*   **Key Associations:** 
    *   Binds host lipid bilayers (specifically phosphatidylinositol 4,5-bisphosphate [$\text{PIP}_2$]) to induce membrane curvature.
    *   Interacts with **N** and the tail of the **F protein**.

---

## 4. F (Fusion Glycoprotein)
*   **Approximate Size:** ~1.6 kb (539 amino acids)
*   **Cellular Location:** Viral envelope / host cell membrane.
*   **Replication Role:** 
    *   Class I viral fusion protein responsible for entry.
    *   Upon binding, the F protein undergoes a dramatic conformational change from a metastable pre-fusion state to a highly stable post-fusion state, pulling the viral and host membranes together to form a fusion pore.
    *   Also promotes cell-to-cell fusion, leading to the formation of multinucleated giant cells (**syncytia**), allowing the virus to spread without exposing itself to extracellular neutralizing antibodies.
*   **Key Associations & Host Receptors:** 
    *   Synthesized as an inactive precursor ($F_0$) that must be cleaved by host proteases (primarily trypsin-like proteases) into active disulfide-linked $F_1$ and $F_2$ subunits.
    *   Binds host receptors: target cells are bound via interactions with **heparan sulfate glycosaminoglycans (GAGs)** and cellular **$\alpha_v$ integrins** (such as $\alpha_v\beta_1$).
    *   **Therapeutic Target:** The main target of neutralizing antibodies; therapeutic monoclonal antibodies targeting F (similar to Palivizumab for RSV) are under development.

---

## 5. M2 (M2-1 and M2-2 Translation Products)
*   **Approximate Size:** ~0.7 kb
*   **Replication Role:** 
    *   The M2 mRNA contains two overlapping open reading frames (ORFs) that are translated via a ribosomal translation readthrough or initiation mechanism.
    *   **M2-1 (187 aa):** A transcriptional elongation factor (antiterminator). It prevents premature termination of the RdRp as it transcribes down the negative-strand template, ensuring the production of full-length mRNAs for downstream genes.
    *   **M2-2 (71 aa):** Controls the switch between viral transcription (mRNA production) and replication (genomic/antigenomic RNA production). Deletion of the M2-2 gene shifts the cycle entirely to transcription, which attenuates viral growth and serves as a major target for live-attenuated vaccine development.
*   **Key Associations:** 
    *   **M2-1** binds RNA and interacts directly with the **P-L complex** to stabilize transcription.

---

## 6. SH (Small Hydrophobic Protein)
*   **Approximate Size:** ~0.5 kb (179-183 amino acids)
*   **Cellular Location:** Host cell membrane and viral envelope.
*   **Replication Role:** 
    *   A type II transmembrane protein that is not strictly essential for viral replication in vitro, but significantly contributes to pathogenesis in vivo.
    *   Acts as a **viroporin**, oligomerizing to form ion-permeable channels that alter host cell calcium homeostasis and membrane permeability.
    *   Assists in evading the host immune response by inhibiting the activation of the NLRP3 inflammasome and preventing host cell apoptosis.
*   **Key Associations:** 
    *   Oligomerizes to form pentameric or hexameric channel-like structures in membranes.

---

## 7. G (Attachment Glycoprotein)
*   **Approximate Size:** ~0.7 kb to 0.9 kb (highly variable, typically 220-240 aa in wild-type, larger in duplicated variants)
*   **Cellular Location:** Viral envelope / host cell membrane.
*   **Replication Role:** 
    *   Mediates initial attachment to target host cells by binding to cell-surface **glycosaminoglycans** (e.g., heparan sulfate).
    *   Acts as a primary shield against host neutralizing antibodies. The extremely high degree of O-linked and N-linked glycosylation forms a "glycan shield," protecting the conserved fusion machinery on the F protein.
*   **Key Associations:** 
    *   Highly variable across genotypes (A vs B). The G protein exhibits significant length and sequence changes due to reading frame shifts, alternative stop codon usage, and large insertions (such as the contemporary 180-nt and 111-nt duplications).

---

## 8. L (Large RNA-Dependent RNA Polymerase)
*   **Approximate Size:** ~6.0 kb (2005 amino acids)
*   **Cellular Location:** Cytoplasm (inclusion bodies).
*   **Replication Role:** 
    *   The catalytic engine of the virus. 
    *   Responsible for transcribing all viral mRNAs, starting from the 3' leader promoter.
    *   Synthesizes full-length positive-strand antigenomes, which then serve as templates for new negative-strand genomes.
    *   Performs transcription processing: caps the 5' end of mRNAs and polyadenylates the 3' end via a transcription-slippage ("stuttering") mechanism on oligo-U tracts.
*   **Key Associations:** 
    *   Contains conserved polymerase, capping (GDP polyribonucleotidyltransferase), and methyltransferase domains.
    *   Binds **P** and the **M2-1** protein.
