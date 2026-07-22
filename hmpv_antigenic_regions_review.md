# Literature Review: Antigenic Regions and Motifs on the Human Metapneumovirus (HMPV) Fusion (F) Protein

This document provides a comprehensive, peer-reviewed literature review of the antigenic landscape of the Human Metapneumovirus (HMPV) Fusion (F) glycoprotein. It extracts the structural and residue-level details from the primary paper [Khalil et al., Nature Communications, 2025](https://www.nature.com/articles/s41467-025-68021-8) and contextualizes them within the broader history of pneumovirus structural biology (comparing HMPV F to RSV F).

---

## Part I: Extraction of Antigenic Motifs from Khalil et al. (2025)

The study titled **"Structural basis for childhood antibody recognition of the human metapneumovirus fusion protein"** isolated five neutralizing monoclonal antibodies (mAbs) from HMPV-infected children: **MPV498, MPV499, MPV510, MPV511, and MPV513**. Through cryo-EM structural determination and competitive biolayer interferometry (BLI) epitope binning, the study defined three distinct structural regions targeted by these pediatric antibodies.

### 1. Antigenic Site VI (Epitope of mAb MPV498)
*   **Structural Region:** The **Heptad Repeat B (HRB) region** located at the C-terminal end of the $F_1$ subunit.
*   **Conformational Preference:** Binds to both pre-fusion and post-fusion conformations, though it shows unique structural interactions on the post-fusion $F$ trimer. 
*   **Binding Footprint:** The heavy chain (HC) of MPV498 grasps the $F$ trimer along its long axis upward, while the light chain (LC) anchors the antibody to the bottom of the trimer (described as a "cradle-like" binding pose).
*   **Key Interacting Residues (hMPV F Numbering):**
    *   **Heavy Chain Contacts:**
        *   **Ser36** (CDR1) forms a hydrogen bond with **Thr49** (at the N-terminus of the $F_2$ subunit).
        *   **Thr111** (CDR3) interacts with **Tyr233** (located centrally in the HRA-HRB loop).
        *   **Ser59 & Asn64** (CDR2) form hydrogen bonds with **Glu431** (HRB).
        *   **Tyr38** (CDR1) interacts with **Gly432** (HRB).
        *   **Ser107 & Arg108** (CDR3) form hydrogen bonds with **Gln434** (HRB).
    *   **Light Chain Contacts:**
        *   **Tyr38** (CDR1) and **Tyr108** (CDR3) form hydrogen bonds with **Arg396** (C-terminal end of the $F_1$ subunit ectodomain, just before the HRB region).

> [!NOTE]
> This site corresponds directly to the membrane-proximal **Antigenic Site VI** on the RSV F protein. Because several residues of this post-fusion epitope are buried or absent in prefusion states (e.g., Glu431, Gly432, and Glu434 are disordered or in different conformations in prefusion constructs), the antibody likely neutralizes HMPV by either preventing the transition from prefusion to postfusion (prefusion binding) or by locking and destabilizing the postfusion trimer (postfusion binding).

---

### 2. Longitudinal Trimer Interface Epitope (Epitopes of mAbs MPV499 and MPV513)
*   **Structural Region:** The **internal trimeric interface** of the pre-fusion HMPV F trimer.
*   **Conformational Preference:** strictly **pre-fusion specific**.
*   **Binding Footprint:** The Fabs bind inside the cavity of the trimeric interface. Unlike previous trimer-interface antibodies that target single local pockets, the epitope of MPV499 and MPV513 is longitudinal, spanning from the top of the interface down to the middle of the $F$ protein.
*   **Key Interacting Residues (hMPV F Numbering):**
    *   **Heavy Chain Contacts:** **Tyr37** (CDR1) and **Asp62** (CDR2) form hydrogen bonds with **Arg248** and **Arg329** (which line the inner trimer interface of $F_1$).
    *   **Light Chain Contacts:** **Leu67** (FR3) and **Ser74** (FR3) form hydrogen bonds with **Asn202** (trimer interface) and **Glu70** (in the $F_2$ subunit).
*   **Comparison with other Trimer Interface mAbs:**
    *   **MPV458:** Targets a localized alpha-helix at the C-terminus of the $F_2$ fragment (residues **66–87**). It shares the **Glu70** contact with MPV513.
    *   **M8C10:** Targets a buried epitope near the HRA region of the trimer interface. It shares the **Arg248** and **Arg329** contacts with MPV513.
    *   **MPV499 / MPV513:** Distinct because they bridge these regions, spanning from **Glu70** to **Asn202**, **Arg248**, and **Arg329**.

---

### 3. Site I / DS7-like Site (Epitope of mAb MPV510)
*   **Structural Region:** The **globular head** of the prefusion $F$ protein.
*   **Conformational Preference:** Prefusion-specific.
*   **Binding Footprint:** Overlaps with the classical **DS7 site (Antigenic Site I)**.
*   **Key Interacting Residues (hMPV F Numbering):**
    *   **Heavy Chain Contacts:** **Ser34** (CDR1) interacts with **Asp331** (close to the DS7 site) and **Gly34** (within the DS7 site); **Asp36** (CDR1) interacts with **Lys20** (DS7 site).
    *   **Light Chain Contacts:** **Tyr55** (FR2) forms a hydrogen bond with **Val436** (HRB).

---

## Part II: Comprehensive Literature Review of HMPV F Antigenic Sites

Pneumovirus fusion ($F$) proteins are structurally conserved class I viral fusion machinery. The antigenic landscape of HMPV F is subdivided into six classical sites (designated Ø and I–V) based on homology with the RSV F protein, alongside non-canonical interface sites.

### Mapped Antigenic Sites of HMPV F

| Antigenic Site | Structural Location | Conformational State | Core Residue Range (hMPV F Numbering) | Key Contact Residues & Epitope Features | Representative mAbs |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **Site Ø (Zero)** | Membrane-distal apex of the trimer head | Prefusion-specific | **54–65** & **170–183** | Highly shielded by N-linked glycans at **Asn57** and **Asn172**. Crucial for prefusion stability. | 4F11 |
| **Site I (DS7 Site)** | Outer margin of the globular head | Prefusion & Postfusion (invariant) | **23–31** & **282–284** | Hydrophobic pocket. Key residues include **Leu24, Ile31, Pro282, Trp284, Lys20, and Gly34**. | DS7, MPV196, MPV510 |
| **Site II** | Side of the globular head ($F_1$ subunit) | Prefusion & Postfusion | **232–252** (helix-loop-helix) | Historically modeled as RSV 254-277. Main contacts in HMPV focus on **Asn233, Thr236, and Ala238**. | M1D2, M1C7s, Palivizumab (weakly cross-reactive) |
| **Site III** | Hinge region connecting head and neck | Prefusion-preferring | **254–277** & **277–281** | Can bridge two adjacent protomers. Highly conserved across pneumoviruses. | MPE8, 25P13 (cross-reactive); MPV364 (HMPV-specific) |
| **Site IV** | Neck region of the trimer, near HRB | Prefusion & Postfusion (invariant) | **391–409** (or **395–405**) | Membrane-proximal. Highly conserved target for cross-reactive mAbs. Binds near **Arg396**. | 101F, 17E10, 3M3, 6F18 |
| **Site V** | Distal head region | Prefusion-specific | **136–156** | Highly conformational. Key residues include **L130, G152, N153, T143, N135, G139, Y233, A138, and G264**. | MPV467 (hybrid II/V), RM 5-1 (Ø/II/V), AM14 (RSV-only) |
| **Site VI** | Base of trimer / HRB domain | Prefusion & Postfusion | **49** (F2) & **410–450** (F1) | Newly defined post-fusion pocket near HRB. Involves **Thr49, Tyr233, Glu431, Gly432, Gln434, and Arg396**. | MPV498 |
| **Trimer Interface** | Internal cavity of prefusion trimer | Prefusion-specific (buried) | **66–87** ($F_2$ helix) & **202–248** ($F_1$) | Buried epitope exposed during trimer "breathing". Involves **Glu70, Asn202, Arg248, and Arg329**. | MPV458 (66-87), M8C10 (HRA), MPV513, MPV499 |

---

## Part III: Comparative Analysis of Antigenic Architecture (RSV vs. HMPV)

The F proteins of RSV and HMPV share approximately 30–35% sequence identity, yet their 3D structures overlay with an RMSD of $<2.0$ Å. This structural conservation allows for cross-reactive antibody recognition but also highlights differences in immune evasion:

### 1. Apex Glycan Shielding (Site Ø and Site V)
In RSV, **Site Ø** and **Site V** at the apex of the prefusion trimer are the primary targets of the host's most potent neutralizing antibodies (e.g., nirsevimab, clesrovimab). However, in HMPV, this apex is heavily shielded by N-linked glycans at residues **Asn57** (located in the $F_2$ subunit) and **Asn172** (located in the $F_1$ subunit). 
*   This glycan shield sterically hinders antibody access, shifting the immunodominant response in humans infected with HMPV toward the **sides** of the F protein (Sites II, III, and IV) and the **trimer interface**, rather than the apex.

### 2. Trimer "Breathing" and Interface Epitopes
Unlike RSV, which is relatively stable in its closed prefusion trimeric form, the HMPV prefusion trimer undergoes a significant "breathing" motion. 
*   This transient opening exposes the **internal trimer interface** (containing the 66-87 helix and residues like Asn202, Arg248, and Arg329).
*   Antibodies targeting these interface epitopes (e.g., MPV458, MPV513, M8C10) are capable of potently neutralizing the virus, likely by disrupting the trimer's structural integrity or locking it in an intermediate state that prevents fusion triggering.

---

## Part IV: Antigenic Regions of HMPV G and SH Glycoproteins

While the Fusion ($F$) protein is the primary vaccine and therapeutic anchor due to its strict structural conservation, HMPV genomes express two other surface glycoproteins: the **Attachment Glycoprotein (G)** and the **Small Hydrophobic (SH)** protein.

### 1. HMPV G Protein
*   **Antigenic Role:** The G protein exhibits high genetic and sequence variability between the genetic lineages (subgroups A1, A2, B1, B2). It is not a major target for neutralizing antibodies; antibodies raised against G generally do not neutralize the virus or protect against infection.
*   **Variable Ectodomain:** The G protein ectodomain is a highly variable mucin-like region (sequence identity dropping to 60–90% within subtypes) that is heavily modified with O-linked and N-linked glycans. This mucin ectodomain acts as a candidate "glycan shield," protecting the F protein from antibody recognition.
*   **Heparan Sulfate Binding Site:** A conserved, positively charged region in the ectodomain contains clusters (e.g., `149-EKKKTRA-155` and `159-QRRGKGKE-166`) that bind to cellular heparan sulfate receptors.

### 2. HMPV SH Protein
*   **Antigenic Role:** Intermediate in conservation between G (most variable) and F (highly conserved). The N-terminal cytoplasmic and transmembrane segments are highly conserved, while the C-terminal ectodomain carries significant variability, contributing to minor subtype-specific antigenic variation.

---

## Peer-Reviewed References
1. **Khalil, A. M., et al. (2025).** "Structural basis for childhood antibody recognition of the human metapneumovirus fusion protein." *Nature Communications*, 17(1). [DOI: 10.1038/s41467-025-68021-8](https://doi.org/10.1038/s41467-025-68021-8)
2. **Miller, R. J., & Mousa, J. J. (2023).** "Structural basis for respiratory syncytial virus and human metapneumovirus neutralization." *Current Opinion in Virology*, 61, 101337. [PMID: 37544710](https://pubmed.ncbi.nlm.nih.gov/37544710/)
3. **Rush, S. A., et al. (2022).** "Characterization of prefusion-F-specific antibodies elicited by natural infection with human metapneumovirus." *Cell Reports*, 40(12), 111399. [PMID: 36130517](https://pubmed.ncbi.nlm.nih.gov/36130517/)
4. **Xiao, X., et al. (2022).** "Profiling of hMPV F-specific antibodies isolated from human memory B cells." *Nature Communications*, 13, 2546. [PMID: 35538099](https://pubmed.ncbi.nlm.nih.gov/35538099/)
5. **Rappazzo, C. G., et al. (2022).** "Potently neutralizing and protective anti-human metapneumovirus antibodies target diverse sites on the fusion glycoprotein." *Immunity*, 55(9), 1710-1724.e8. [PMID: 35944529](https://pubmed.ncbi.nlm.nih.gov/35944529/)
6. **Mousa, J. J., et al. (2018).** "Human antibody recognition of antigenic site IV on Pneumovirus fusion proteins." *PLoS Pathogens*, 14(2), e1006837. [PMID: 29470533](https://pubmed.ncbi.nlm.nih.gov/29470533/)
7. **Bar-Peled, Y., et al. (2019).** "A Potent Neutralizing Site III-Specific Human Antibody Neutralizes Human Metapneumovirus." *Journal of Virology*, 93(19), e00342-19. [PMID: 31292250](https://pubmed.ncbi.nlm.nih.gov/31292250/)
8. **Huang, J., Diaz, D., & Mousa, J. J. (2019).** "Antibody Epitopes of Pneumovirus Fusion Proteins." *Frontiers in Immunology*, 10, 2778. [PMID: 31849961](https://pubmed.ncbi.nlm.nih.gov/31849961/)
9. **Banerjee, A., et al. (2022).** "Structural basis for ultrapotent antibody-mediated neutralization of human metapneumovirus." *Proceedings of the National Academy of Sciences*, 119(25), e2203326119. [PMID: 35696580](https://pubmed.ncbi.nlm.nih.gov/35696580/)
10. **Abu-Shmais, A. A., et al. (2026).** "A potently neutralizing and protective human antibody targeting antigenic site V on RSV and hMPV fusion glycoprotein." *Cell Reports Medicine*, 7(2). [PMID: 41547352](https://pubmed.ncbi.nlm.nih.gov/41547352/)
11. **Shirai, T., et al. (2026).** "Molecular Evolution of the Human Metapneumovirus Genotype B Fusion Gene." *Microorganisms*, 14(2). [PMID: 41753683](https://pubmed.ncbi.nlm.nih.gov/41753683/)
