# figure_updates.R
# Regenerates two revised deck figures for BCM_LabPiedra_IntoAnalysis:
#   (1) Figure 2, Panel D  -> genotype counts + % table (replaces the dN/dS bar)
#   (2) Figure 3           -> per-gene facets with COLLECTION TIME on the x-axis
#                             (replaces the per-time-block faceting)
#
# Base R + ggplot2/gridExtra, consistent with PLab_misc_processing.R.
# Data sources (already produced by the main pipeline):
#   data/processed_manifest.csv            (QC-passing complete genomes)
#   docs/temporal_stratified_report.md     (per Subgroup x TimeBin x Gene identity)
# Run from the project root:  Rscript scripts/figure_updates.R

suppressMessages({
  library(ggplot2); library(gridExtra); library(grid)
})

plot_dir <- file.path("docs", "visualizations")
dir.create(plot_dir, showWarnings = FALSE, recursive = TRUE)

subg_colors <- c("A1" = "#2c7bb6", "A2" = "#5aa9d6", "B1" = "#fdae61", "B2" = "#d7191c")
gene_levels <- c("N", "P", "M", "F", "M2_1", "M2_2", "SH", "G", "L")

## ---- (1) Figure 2, Panel D: counts + % table ------------------------------
man <- read.csv("data/processed_manifest.csv", stringsAsFactors = FALSE)
man <- man[man$Status == "PASS", ]
refs <- c(A1 = "00-1 (NC_039199)", A2 = "NL/00/17 (FJ168779)",
          B1 = "NL/1/99 (AY525843)", B2 = "NL/94/01 (FJ168778)")
cnt <- table(factor(man$Subgroup, levels = c("A1", "A2", "B1", "B2")))
tot <- sum(cnt)
panelD <- data.frame(
  Genotype = names(cnt),
  `Reference strain` = refs[names(cnt)],
  `Genomes (n)` = format(as.integer(cnt), big.mark = ","),
  `% of cohort` = sprintf("%.1f%%", 100 * as.integer(cnt) / tot),
  check.names = FALSE, row.names = NULL)
panelD <- rbind(panelD,
                data.frame(Genotype = "Total", `Reference strain` = "-",
                           `Genomes (n)` = format(tot, big.mark = ","),
                           `% of cohort` = "100.0%", check.names = FALSE))
tt <- ttheme_minimal(core = list(fg_params = list(cex = 0.9)),
                     colhead = list(fg_params = list(cex = 0.95, fontface = "bold")))
p4_table <- tableGrob(panelD, rows = NULL, theme = tt)
ggsave(file.path(plot_dir, "fig2_panelD_counts_table.png"),
       arrangeGrob(p4_table,
                   top = textGrob("D. Genotype composition of QC-passing complete genomes",
                                  gp = gpar(fontface = "bold", cex = 1.05), hjust = 0, x = 0.02)),
       width = 8.6, height = 3, dpi = 200, bg = "white")

## ---- (2) Figure 3: per-gene facets, time on the x-axis ---------------------
# Parse the temporal-stratified report into a long data frame.
lines <- readLines("docs/temporal_stratified_report.md")
geno <- NA_character_; tb <- NA_character_; rows <- list()
for (ln in lines) {
  h <- regmatches(ln, regexec("^### ([AB][0-9]) \\| (.+?)\\s+\\(n = ([0-9]+)\\)", ln))[[1]]
  if (length(h) == 4) { geno <- h[2]; tb <- trimws(h[3]); next }
  r <- regmatches(ln, regexec(
    "^\\| (N|P|M|F|M2_1|M2_2|SH|G|L) \\| ([0-9]+) \\| ([0-9.]+)% \\| ([0-9.]+)%", ln))[[1]]
  if (length(r) == 5 && !is.na(geno))
    rows[[length(rows) + 1]] <- data.frame(Genotype = geno, TimeBin = tb, Gene = r[2],
                                            N = as.integer(r[3]), AA = as.numeric(r[4]),
                                            stringsAsFactors = FALSE)
}
df <- do.call(rbind, rows)
df <- df[df$AA > 0, ]                                   # drop missing-gene artifacts
bin_order <- c("1980-1984","1985-1989","1990-1994","1995-1999","2000-2004",
               "2005-2009","2010-2014","2015-2019","2020-2024","2025-2029")
df <- df[df$TimeBin %in% bin_order, ]                   # drop "Undated" for a time axis
df$TimeBin <- factor(df$TimeBin, levels = bin_order)
df$Gene    <- factor(df$Gene, levels = gene_levels)

pF3 <- ggplot(df, aes(x = TimeBin, y = AA, colour = Genotype, group = Genotype)) +
  geom_line(linewidth = 0.6) +
  geom_point(size = 1.6, stroke = 0.3) +
  facet_wrap(~ Gene, ncol = 3) +
  scale_colour_manual(values = subg_colors) +
  coord_cartesian(ylim = c(50, 100)) +
  labs(title = "Protein conservation over time, per gene",
       x = "Collection period (5-year block)", y = "AA identity (%)",
       caption = "Undated records excluded; early blocks reflect small N.") +
  theme_minimal(base_family = "sans") +
  theme(plot.title = element_text(face = "bold", size = 13),
        axis.text.x = element_text(angle = 45, hjust = 1, size = 7),
        strip.text  = element_text(face = "bold"),
        legend.position = "top")
ggsave(file.path(plot_dir, "hmpv_temporal_identity_bygene.png"), pF3,
       width = 13, height = 9, dpi = 200, bg = "white")

## ---- (3) Figure 4b: G-indel class by time AND sampling location ------------
# Data: results/indel_analysis/per_sample_GF.csv  +  data/geo_metadata.csv
gfd <- read.csv("results/indel_analysis/per_sample_GF.csv", stringsAsFactors = FALSE)
geo <- read.csv("data/geo_metadata.csv", stringsAsFactors = FALSE)
mg  <- merge(gfd, geo[, c("Accession", "GeoRegion")], by = "Accession", all.x = TRUE)
mg  <- mg[!is.na(mg$G_dup_type) & !is.na(mg$CollectionYear), ]
mg$Bin <- paste0((mg$CollectionYear %/% 5) * 5, "-", (mg$CollectionYear %/% 5) * 5 + 4)
gbins  <- paste0(seq(1985, 2025, 5), "-", seq(1989, 2029, 5))
mg <- mg[mg$Bin %in% gbins, ]
mg$Bin <- factor(mg$Bin, levels = gbins)
mg$Region <- ifelse(mg$GeoRegion == "Unknown" | is.na(mg$GeoRegion), "Other", mg$GeoRegion)
top <- names(sort(table(mg$Region[mg$Region != "Other"]), decreasing = TRUE))[1:8]
mg$RegionF <- factor(ifelse(mg$Region %in% top, mg$Region, "Other"),
                     levels = c(top, "Other"))
mg$Dup <- factor(mg$G_dup_type, levels = c("none", "111nt", "180nt", "minor_indel"))
dup_cols <- c(none = "#7b3294", `111nt` = "#f4a582", `180nt` = "#1a9850",
              minor_indel = "#bdbdbd")
pGeo <- ggplot(mg, aes(x = Bin, fill = Dup)) +
  geom_bar(width = 0.85, colour = "white", linewidth = 0.2) +
  facet_wrap(~ RegionF, ncol = 3, scales = "free_y") +
  scale_fill_manual(values = dup_cols,
                    labels = c("No dup", "111-nt", "180-nt", "Minor indel"),
                    name = "G duplication class") +
  labs(title = "G-gene indel class by collection time and sampling location",
       x = "Collection period (5-year block)", y = "G records (n)",
       caption = "Per-region free y-axis; top 8 sampling countries, remainder + undisclosed = 'Other'.") +
  theme_minimal(base_family = "sans") +
  theme(plot.title = element_text(face = "bold", size = 13),
        axis.text.x = element_text(angle = 45, hjust = 1, size = 7),
        strip.text = element_text(face = "bold"), legend.position = "top")
ggsave(file.path(plot_dir, "G_indel_by_time_and_geography.png"), pGeo,
       width = 13, height = 9, dpi = 200, bg = "white")

## ---- (4) Figure 5: three-subtype A2/B2/B1 comparison -----------------------
gfd2 <- read.csv("results/indel_analysis/per_sample_GF.csv", stringsAsFactors = FALSE)
subs <- c("A2", "B2", "B1"); scol <- c(A2 = "#5aa9d6", B2 = "#d7191c", B1 = "#fdae61")
refnt <- c(A2 = 660, B2 = 711, B1 = 675)
gg <- gfd2[gfd2$Subgroup %in% subs & !is.na(gfd2$G_len_nt), ]
png(file.path(plot_dir, "fig5_A2_B2_B1_comparison.png"), 1600, 520, res = 130)
op <- par(mfrow = c(1, 3), mar = c(4, 4, 3, 1))
# A composition
cc <- table(factor(gg$Subgroup, levels = subs))
barplot(cc, col = scol[subs], main = "A. Composition (A2/B2/B1)", ylab = "G records (n)")
# B per-gene AA identity (from temporal report weighted means computed above as 'df' is Fig3 data)
# reuse parsed report:
lin <- readLines("docs/temporal_stratified_report.md"); ggeno <- NA; rw <- list()
for (ln in lin) {
  h <- regmatches(ln, regexec("^### ([AB][0-9]) ", ln))[[1]]; if (length(h) == 2) ggeno <- h[2]
  r <- regmatches(ln, regexec("^\\| (N|P|M|F|M2_1|M2_2|SH|G|L) \\| ([0-9]+) \\| ([0-9.]+)%", ln))[[1]]
  if (length(r) == 4 && !is.na(ggeno)) rw[[length(rw)+1]] <- data.frame(Geno=ggeno, Gene=r[2], N=as.integer(r[3]), AA=as.numeric(r[4]))
}
rr <- do.call(rbind, rw); rr <- rr[rr$AA > 0, ]
glv <- c("N","P","M","F","M2_1","M2_2","SH","G","L")
wm <- sapply(subs, function(s) sapply(glv, function(g){
  d <- rr[rr$Geno==s & rr$Gene==g,]; if(nrow(d)) sum(d$AA*d$N)/sum(d$N) else NA }))
barplot(t(wm), beside = TRUE, col = scol[subs], ylim = c(50,100), xpd = FALSE,
        names.arg = glv, las = 2, main = "B. Per-gene AA identity", ylab = "AA identity (%)")
legend("bottomleft", legend = subs, fill = scol[subs], bty = "n", cex = 0.8)
# C G length
plot(NA, xlim = c(600, 900), ylim = c(0, 0.05), xlab = "G length (nt)", ylab = "density",
     main = "C. G length distribution")
for (s in subs) { d <- gg$G_len_nt[gg$Subgroup==s]; lines(density(d), col = scol[s], lwd = 2)
  abline(v = refnt[s], col = scol[s], lty = 2) }
legend("topright", legend = subs, col = scol[subs], lwd = 2, bty = "n", cex = 0.8)
par(op); dev.off()

## ---- (5) G duplication insertion location (from G_indels.csv RefAApos) ------
gi <- read.csv("results/indel_analysis/G_indels.csv", stringsAsFactors = FALSE)
ins <- gi[gi$Type == "INS", ]
prim <- do.call(rbind, by(ins, ins$Accession, function(d) d[which.max(d$Len_nt), ]))
dup <- prim[prim$G_dup_type %in% c("111nt", "180nt"), ]
refaa <- c(A2 = 219, B1 = 224, B2 = 236); dcol <- c(`111nt` = "#f4a582", `180nt` = "#1a9850")
png(file.path(plot_dir, "G_duplication_insertion_location.png"), 1500, 900, res = 130)
op <- par(mfrow = c(3, 1), mar = c(3, 4, 2, 1))
for (s in c("A2", "B1", "B2")) {
  plot(NA, xlim = c(0, 300), ylim = c(0, 4), yaxt = "n", xlab = "", ylab = s,
       main = paste0("G duplication insertion position — ", s))
  rect(1,0.3,32,0.7,col="#dddddd",border=NA); rect(33,0.3,53,0.7,col="#8888cc",border=NA)
  rect(54,0.3,refaa[s],0.7,col="#f2e6c9",border=NA); abline(v = refaa[s], col = scol[s], lty = 2)
  for (dt in c("111nt","180nt")) { d <- dup[dup$Subgroup==s & dup$G_dup_type==dt, ]
    if (nrow(d)) points(d$RefAApos, runif(nrow(d),1,3.4), col = dcol[dt], pch = 19, cex = 0.5) }
}
par(op); dev.off()

## ---- (6) Premature stop codons in G (G_len_aa; artifacts removed) -----------
refaaC <- c(A2 = 219, B2 = 236, B1 = 224)
gs <- gfd2[gfd2$Subgroup %in% subs & !is.na(gfd2$G_len_aa) & gfd2$G_len_aa >= 50, ]
png(file.path(plot_dir, "G_stop_codons_by_subtype_time.png"), 1600, 560, res = 130)
op <- par(mfrow = c(1, 2), mar = c(4, 4, 3, 1))
plot(NA, xlim = c(50, 300), ylim = c(0, 0.06), xlab = "G ORF length = stop position (aa)",
     ylab = "density", main = "A. G stop-codon position")
for (s in subs) { lines(density(gs$G_len_aa[gs$Subgroup==s]), col = scol[s], lwd = 2)
  abline(v = refaaC[s], col = scol[s], lty = 2) }
legend("topleft", legend = subs, col = scol[subs], lwd = 2, bty = "n", cex = 0.8)
gs$tr <- gs$G_len_aa < refaaC[gs$Subgroup] - 15
tr <- gs[gs$tr & !is.na(gs$CollectionYear), ]
plot(tr$CollectionYear, tr$G_len_aa, col = scol[tr$Subgroup], pch = 19,
     xlab = "Collection year", ylab = "Truncated G length (aa)", main = "B. Truncated G over time")
legend("bottomright", legend = subs, col = scol[subs], pch = 19, bty = "n", cex = 0.8)
par(op); dev.off()

# NOTE: the per-gene antigenic/conservation figure (antigenic_conserved_domains_by_gene_subtype.png)
# requires re-fetching B1 sequences from NCBI + pairwise anchoring (Entrez/Biopython step);
# see the session's Python helper. Reference-anchored per-residue % identity is the plotted metric.

message("Wrote: fig2_panelD_counts_table.png, hmpv_temporal_identity_bygene.png, ",
        "G_indel_by_time_and_geography.png, fig5_A2_B2_B1_comparison.png, ",
        "G_duplication_insertion_location.png, G_stop_codons_by_subtype_time.png")
