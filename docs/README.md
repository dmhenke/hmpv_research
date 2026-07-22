# docs/ — GitHub Pages site

`index.html` is a standalone, figure-led narrative article generated from
`HMPV_Genome_GF_Evolution_updated.pptx` — a story told through the deck's 13
figures, with methods, tables, caveats and references collected in an appendix
at the end. It has no build step and no dependencies: all CSS and JS are
inline, and figures are plain PNGs.

```
docs/
├── index.html                    the article
├── .nojekyll                     bypass Jekyll processing
├── figures/                      13 PNGs extracted from the deck (fig01–fig13)
├── visualizations/               earlier figure renders (not referenced by index.html)
└── temporal_stratified_report.md
```

## Enabling the site

1. Commit and push `docs/`.
2. Repository → **Settings** → **Pages**.
3. **Source**: Deploy from a branch. **Branch**: `main`, folder: `/docs`. Save.
4. The site publishes at <https://dmhenke.github.io/hmpv_research/> within a
   minute or two.

## Local preview

```bash
python3 -m http.server 8000 --directory docs
# then open http://localhost:8000
```

## Regenerating figures

Figures were extracted from the deck's embedded media in slide order and
renumbered to match the article. To refresh them after rebuilding the deck:

```bash
unzip -o HMPV_Genome_GF_Evolution_updated.pptx 'ppt/media/*' -d /tmp/deck
# then copy /tmp/deck/ppt/media/image-<slide>-1.png to docs/figures/fig<NN>_*.png
```

| Article figure | Deck slide | File |
|---|---|---|
| 1  | 9  | `fig01_genotype_composition_time.png` |
| 2  | 10 | `fig02_genome_classification.png` |
| 3  | 11 | `fig03_genotype_counts.png` |
| 4  | 12 | `fig04_protein_conservation_time.png` |
| 5  | 15 | `fig05_G_duplication_chronology.png` |
| 6  | 16 | `fig06_G_indel_time_geography.png` |
| 7  | 17 | `fig07_A2_B1_B2_comparison.png` |
| 8  | 19 | `fig08_G_insertion_site.png` |
| 9  | 20 | `fig09_G_premature_stops.png` |
| 10 | 21 | `fig10_antigenic_conserved_domains.png` |
| 11 | 25 | `fig11_F_tree_A1.png` |
| 12 | 26 | `fig12_F_trees_A2_B1_B2.png` |
| 13 | 27 | `fig13_F_entropy.png` |

Tables 1–3 (reference strains, F hot-spots, F domain entropy) are native HTML,
transcribed from slides 7, 28 and 29.
