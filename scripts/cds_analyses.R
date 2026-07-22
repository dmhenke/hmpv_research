## =============================================================================
## cds_analyses.R
##
## All per-CDS analyses for the HMPV project, run against the CORRECTED CDS
## extractions written by align_individual_CDS_fun() in processing.R:
##
##     data/alignments/<CDS>_call/RefMap_<Accession>_cds_<CDS>.fasta
##
## Supersedes the CDS blocks that were split across
##   scripts/PLab_misc_processing.R  (Step 8: indel / glyc / stop scoring)
##   scripts/figure_updates.R        (figures 5, G insertion location, G stops)
## which read the older, uncorrected extraction.
##
## SECTIONS
##   0  Configuration
##   1  Libraries and helpers
##   2  Reference CDS per clade (from reference FASTA + GTF)
##   3  Load corrected per-accession CDS
##   4  Per-sample CDS table (the master data frame everything else derives from)
##   5  Analysis A -- early / premature stop codons
##   6  Analysis B -- CDS length by subtype
##   7  Analysis C -- indels and G duplication classification
##   8  Analysis D -- glycosylation and charge
##   9  Analysis E -- site-wise entropy, hot-spots, codon/domain mapping
##  10  Session record
##
## Base R throughout (Biostrings/seqinr for sequence I/O only; base graphics for
## plots, consistent with figure_updates.R). No tidyverse.
##
## Run from the project root:  Rscript scripts/cds_analyses.R
## =============================================================================


## ---------------------------------------------------------------------------
## 0. CONFIGURATION
## ---------------------------------------------------------------------------

CFG <- list(

  ## Project root. Everything below is resolved relative to this.
  prj = if (nzchar(Sys.getenv("HMPV_PRJ"))) Sys.getenv("HMPV_PRJ") else getwd(),

  ## Which CDS to analyse. G drives the duplication/stop work; F is the
  ## conserved control. Add more gene symbols here if the GTFs carry them.
  cds = c("G", "F"),

  ## Clade -> reference genome FASTA + GTF, under data/reference_genomes/.
  ## A2 = FJ168779 is the PRE-duplication anchor: do not swap this for a
  ## post-duplication A2 genome or the duplication signal silently vanishes.
  ref_map = list(
    A1 = list(fasta = "A1_NC_039199.fasta", gtf = "A1_NC_039199.gtf"),
    A2 = list(fasta = "A2_FJ168779.fasta",  gtf = "A2_FJ168779.gtf"),
    B1 = list(fasta = "B1_AY525843.fasta",  gtf = "B1_AY525843.gtf"),
    B2 = list(fasta = "B2_FJ168778.fasta",  gtf = "B2_FJ168778.gtf")
  ),

  ## Per-sample annotation: needs Accnum (or Accession), Clade, Subgroup and
  ## ideally CollectionYear / Country.
  anno_csv = file.path("data", "processed_manifest.csv"),

  ## Expected mature G length (aa) per clade, used to call truncation.
  ## Sources: reference CDS lengths; matches the constants in figure_updates.R.
  g_ref_aa = c(A1 = 236, A2 = 219, B1 = 224, B2 = 236),

  ## G topology (aa) for the insertion-location panel.
  g_cyto = c(1, 32), g_tm = c(33, 53),

  ## A G ORF this many aa shorter than its clade reference counts as truncated.
  trunc_margin_aa = 15,

  ## Duplication classification windows (nt of merged insertion).
  dup_windows = list(`180nt` = c(150, 205), `111nt` = c(90, 135), none = c(0, 49)),
  ins_merge_gap = 15,

  ## Drop a CDS if more than this fraction of its length is non-ACGT.
  max_ambig_frac = 0.10,

  ## Entropy hot-spot calling. These two values are not free parameters: with
  ## window = 15 and a STRICT > against the 0.95 quantile, call_hotspots()
  ## reproduces the region starts, ends and peak positions of the lab's
  ## mutation_hotspots() exactly for A1/A2/B1/B2 on the committed F tables.
  ## Changing either will silently shift every hot-spot boundary.
  ent_window = 15,
  ent_quantile = 0.95,

  ## Output locations.
  out_tab = file.path("results", "cds_analysis"),
  out_fig = file.path("results", "graphics"),

  ## Set FALSE to skip the entropy section (it needs the clade alignments).
  do_entropy = TRUE,

  ## Clade colours, consistent with the deck.
  col = c(A1 = "#2C7BB6", A2 = "#3E8FBF", B1 = "#E8912F", B2 = "#D7191C"),
  col_dup = c(none = "#9aa5ab", `111nt` = "#0E7C7B", `180nt` = "#B45309")
)

setwd(CFG$prj)
dir.create(CFG$out_tab, recursive = TRUE, showWarnings = FALSE)
dir.create(CFG$out_fig, recursive = TRUE, showWarnings = FALSE)

fldr_ref   <- file.path("data", "reference_genomes")
fldr_call  <- function(cds) file.path("data", "alignments", paste0(cds, "_call"))
fldr_trees <- file.path("data", "alignments", "trees")


## ---------------------------------------------------------------------------
## 1. LIBRARIES AND HELPERS
## ---------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(Biostrings)
  library(seqinr)
})

STOPS <- c("TAA", "TAG", "TGA")

`%||%` <- function(a, b) if (is.null(a) || !length(a) || all(is.na(a))) b else a

## Split a nucleotide string into codons (drops a trailing partial codon).
codons_of <- function(s) {
  n <- nchar(s) - (nchar(s) %% 3L)
  if (n < 3L) return(character(0))
  substring(s, seq(1L, n - 2L, by = 3L), seq(3L, n, by = 3L))
}

## Codon index (1-based) of the first in-frame stop, or NA if the sequence runs
## off the end without one. This is the core of the early-stop analysis: the
## corrected CDS extraction is windowed, so a sequence may carry trailing
## nucleotides past its true terminator.
first_stop_codon <- function(s) {
  cd <- codons_of(s)
  if (!length(cd)) return(NA_integer_)
  h <- which(cd %in% STOPS)
  if (length(h)) h[1] else NA_integer_
}

## In-frame ORF from position 1 to and including the first stop. If no stop is
## found the whole (codon-trimmed) sequence is returned.
orf_to_stop <- function(s) {
  st <- first_stop_codon(s)
  if (is.na(st)) {
    n <- nchar(s) - (nchar(s) %% 3L)
    return(if (n >= 3L) substr(s, 1L, n) else NA_character_)
  }
  substr(s, 1L, st * 3L)
}

## Translate a CDS, trimming at the first stop. Returns "" on failure.
translate_cds <- function(cds) {
  if (is.na(cds) || nchar(cds) < 3L) return("")
  n <- nchar(cds) - (nchar(cds) %% 3L)
  aa <- try(as.character(Biostrings::translate(
    Biostrings::DNAString(substr(cds, 1L, n)),
    if.fuzzy.codon = "solve", no.init.codon = TRUE)), silent = TRUE)
  if (inherits(aa, "try-error")) return("")
  sub("\\*.*$", "", aa)
}

## Amino-acid property scorers.
st_count    <- function(aa) if (!nchar(aa)) 0L else sum(strsplit(aa, "")[[1]] %in% c("S", "T"))
net_charge  <- function(aa) {
  if (!nchar(aa)) return(0L)
  x <- strsplit(aa, "")[[1]]
  sum(x %in% c("K", "R", "H")) - sum(x %in% c("D", "E"))
}
## N-X-[S/T] sequons, X != P.
nglyc_count <- function(aa) {
  if (!nchar(aa)) return(0L)
  m <- gregexpr("N(?=[^P][ST])", aa, perl = TRUE)[[1]]
  if (length(m) == 1L && m[1] == -1L) 0L else length(m)
}

ambig_frac <- function(s) {
  if (!nchar(s)) return(1)
  x <- strsplit(toupper(s), "")[[1]]
  sum(!x %in% c("A", "C", "G", "T")) / length(x)
}

## Global NT alignment; returns aligned reference and query strings.
align_nt <- function(ref, query) {
  mat <- nucleotideSubstitutionMatrix(match = 2, mismatch = -1, baseOnly = FALSE)
  pa <- pairwiseAlignment(
    pattern = Biostrings::DNAString(query),
    subject = Biostrings::DNAString(ref),
    substitutionMatrix = mat, type = "global",
    gapOpening = 5, gapExtension = 0.5)
  list(ref = as.character(alignedSubject(pa)),
       qry = as.character(alignedPattern(pa)))
}

## Gap-free identity from an aligned pair.
aln_identity <- function(al) {
  rc <- strsplit(al$ref, "")[[1]]; qc <- strsplit(al$qry, "")[[1]]
  keep <- rc != "-" & qc != "-"
  if (!sum(keep)) return(NA_real_)
  sum(rc[keep] == qc[keep]) / sum(keep)
}

## Parse indels from an aligned ref/query pair. RefCodonPos is the reference
## nucleotide offset at which the event opens.
parse_indels <- function(ref_aln, qry_aln) {
  rc <- strsplit(ref_aln, "")[[1]]; qc <- strsplit(qry_aln, "")[[1]]
  refpos <- 0L; i <- 1L; n <- length(rc); res <- list()
  while (i <= n) {
    if (rc[i] == "-") {                       # insertion in query vs reference
      j <- i; while (j <= n && rc[j] == "-") j <- j + 1L
      res[[length(res) + 1L]] <- data.frame(
        Type = "INS", RefCodonPos = refpos, Len_nt = j - i,
        Seq_nt = paste(qc[i:(j - 1L)], collapse = ""), stringsAsFactors = FALSE)
      i <- j
    } else if (qc[i] == "-") {                # deletion in query vs reference
      j <- i; while (j <= n && qc[j] == "-") j <- j + 1L
      res[[length(res) + 1L]] <- data.frame(
        Type = "DEL", RefCodonPos = refpos, Len_nt = j - i,
        Seq_nt = paste(rc[i:(j - 1L)], collapse = ""), stringsAsFactors = FALSE)
      refpos <- refpos + (j - i); i <- j
    } else { refpos <- refpos + 1L; i <- i + 1L }
  }
  if (length(res)) res <- do.call(rbind, res) else
    res <- data.frame(Type = character(0), RefCodonPos = integer(0),
                      Len_nt = integer(0), Seq_nt = character(0),
                      stringsAsFactors = FALSE)
  if (nrow(res)) {
    res$RefAApos <- res$RefCodonPos %/% 3L + 1L
    res$InFrame  <- res$Len_nt %% 3L == 0L
  } else { res$RefAApos <- integer(0); res$InFrame <- logical(0) }
  res
}

## Largest insertion after merging blocks within `gap` reference positions.
## Duplications frequently align as two or three adjacent INS blocks.
max_merged_ins <- function(indels, gap = CFG$ins_merge_gap) {
  ins <- indels[indels$Type == "INS", , drop = FALSE]
  if (!nrow(ins)) return(0L)
  ins <- ins[order(ins$RefCodonPos), ]
  best <- 0L; cur_pos <- ins$RefCodonPos[1]; cur_len <- ins$Len_nt[1]
  if (nrow(ins) >= 2L) for (k in 2:nrow(ins)) {
    if (ins$RefCodonPos[k] - cur_pos <= gap) {
      cur_len <- cur_len + ins$Len_nt[k]; cur_pos <- ins$RefCodonPos[k]
    } else { best <- max(best, cur_len); cur_pos <- ins$RefCodonPos[k]; cur_len <- ins$Len_nt[k] }
  }
  max(best, cur_len)
}

classify_dup <- function(max_ins) {
  w <- CFG$dup_windows
  if (max_ins >= w$`180nt`[1] && max_ins <= w$`180nt`[2]) return("180nt")
  if (max_ins >= w$`111nt`[1] && max_ins <= w$`111nt`[2]) return("111nt")
  if (max_ins <= w$none[2])                               return("none")
  "minor_indel"
}

open_png <- function(name, w = 1600, h = 900, res = 130) {
  png(file.path(CFG$out_fig, name), width = w, height = h, res = res)
}


## ---------------------------------------------------------------------------
## 2. REFERENCE CDS PER CLADE
## ---------------------------------------------------------------------------
## Mirrors build_cds_ref() in processing.R: locate the CDS row in the GTF whose
## attribute field names the gene, then slice the reference genome.

build_cds_ref <- function(which_cds) {
  out <- lapply(names(CFG$ref_map), function(cl) {
    entry  <- CFG$ref_map[[cl]]
    genome <- toupper(paste(seqinr::read.fasta(
      file.path(fldr_ref, entry$fasta), as.string = TRUE)[[1]], collapse = ""))
    gtf <- read.table(file.path(fldr_ref, entry$gtf), sep = "\t",
                      quote = "", comment.char = "#", stringsAsFactors = FALSE)
    r <- intersect(grep(paste0("gene_id ", which_cds, "\\b"), gtf$V9), which(gtf$V3 == "CDS"))
    if (length(r) != 1L)
      stop("CDS ", which_cds, " matched ", length(r), " GTF row(s) for clade ", cl)
    list(clade = cl, start = gtf[r, 4], end = gtf[r, 5],
         cds = substr(genome, gtf[r, 4], gtf[r, 5]))
  })
  names(out) <- names(CFG$ref_map)
  out
}

message("--- building reference CDS")
ref_cds <- lapply(CFG$cds, build_cds_ref)
names(ref_cds) <- CFG$cds
for (g in CFG$cds)
  message("  ", g, ": ", paste(sprintf("%s=%dnt", names(ref_cds[[g]]),
          vapply(ref_cds[[g]], function(x) nchar(x$cds), 1L)), collapse = "  "))


## ---------------------------------------------------------------------------
## 3. LOAD CORRECTED PER-ACCESSION CDS
## ---------------------------------------------------------------------------

read_corrected_cds <- function(which_cds) {
  d <- fldr_call(which_cds)
  if (!dir.exists(d)) stop("missing CDS folder: ", d)
  f <- list.files(d, pattern = paste0("^RefMap_.*_cds_", which_cds, "\\.fasta$"),
                  full.names = TRUE)
  if (!length(f)) stop("no RefMap_*_cds_", which_cds, ".fasta in ", d)
  acc <- sub(paste0("^RefMap_(.*)_cds_", which_cds, "\\.fasta$"), "\\1", basename(f))
  seqs <- vapply(f, function(p) {
    s <- seqinr::read.fasta(p, as.string = TRUE, forceDNAtolower = FALSE)
    toupper(paste(s[[1]], collapse = ""))
  }, character(1), USE.NAMES = FALSE)
  data.frame(Accession = acc, Seq = seqs, stringsAsFactors = FALSE)
}

message("--- loading corrected CDS")
cds_in <- lapply(CFG$cds, read_corrected_cds)
names(cds_in) <- CFG$cds
for (g in CFG$cds) message("  ", g, ": ", nrow(cds_in[[g]]), " records")

## Annotation.
anno <- read.csv(CFG$anno_csv, stringsAsFactors = FALSE)
if (!"Accession" %in% names(anno) && "Accnum" %in% names(anno))
  anno$Accession <- anno$Accnum
if (!"CollectionYear" %in% names(anno)) {
  cd <- grep("^collection_date$|^CollectionDate$", names(anno), value = TRUE)[1]
  anno$CollectionYear <- if (!is.na(cd))
    suppressWarnings(as.integer(substr(anno[[cd]], 1, 4))) else NA_integer_
}
anno <- anno[!duplicated(anno$Accession), ]
message("  annotation: ", nrow(anno), " records")


## ---------------------------------------------------------------------------
## 4. PER-SAMPLE CDS TABLE
## ---------------------------------------------------------------------------
## One row per accession x CDS. Every downstream analysis reads this frame, so
## the scoring rules live here and nowhere else.

score_one <- function(acc, seq_raw, which_cds, clade) {
  ref <- ref_cds[[which_cds]][[clade]]
  na_row <- data.frame(
    Accession = acc, CDS = which_cds, Clade = clade,
    Subgroup = substr(clade, 1, 1), Len_raw_nt = nchar(seq_raw),
    AmbigFrac = NA_real_, QC_pass = FALSE, StopCodon_aa = NA_integer_,
    HasStop = NA, ORF_nt = NA_integer_, ORF_aa = NA_integer_,
    Ref_aa = NA_integer_, Truncated = NA, PrematureStop = NA,
    Identity = NA_real_, MaxIns_nt = NA_integer_, DupType = NA_character_,
    DupInsert_aa = NA_integer_, NInsFS = NA_integer_, NDelFS = NA_integer_,
    Frameshift = NA, Nglyc = NA_integer_, ST = NA_integer_,
    NetCharge = NA_integer_, stringsAsFactors = FALSE)

  if (is.null(ref) || !nchar(seq_raw)) return(na_row)

  af <- ambig_frac(seq_raw)
  na_row$AmbigFrac <- af
  if (af > CFG$max_ambig_frac) return(na_row)
  na_row$QC_pass <- TRUE

  ## ---- stop codon / ORF -----------------------------------------------
  st  <- first_stop_codon(seq_raw)
  orf <- orf_to_stop(seq_raw)
  aa  <- translate_cds(orf)

  na_row$StopCodon_aa <- st
  na_row$HasStop      <- !is.na(st)
  na_row$ORF_nt       <- if (is.na(orf)) NA_integer_ else nchar(orf)
  na_row$ORF_aa       <- nchar(aa)

  ref_aa <- (nchar(ref$cds) %/% 3L) - 1L      # minus the terminator
  na_row$Ref_aa    <- ref_aa
  na_row$Truncated <- !is.na(st) && nchar(aa) < (ref_aa - CFG$trunc_margin_aa)
  ## "Premature" = an in-frame terminator upstream of the reference terminator.
  ## Duplication-bearing G is LONGER than reference, so this is deliberately
  ## one-sided: a longer ORF is not a premature stop.
  na_row$PrematureStop <- na_row$Truncated

  ## ---- indels vs the clade reference CDS -------------------------------
  al <- try(align_nt(ref$cds, orf), silent = TRUE)
  if (inherits(al, "try-error")) return(na_row)
  na_row$Identity <- aln_identity(al)

  ind <- parse_indels(al$ref, al$qry)
  mi  <- max_merged_ins(ind)
  na_row$MaxIns_nt <- mi
  na_row$DupType   <- classify_dup(mi)
  na_row$NInsFS    <- sum(ind$Type == "INS" & !ind$InFrame)
  na_row$NDelFS    <- sum(ind$Type == "DEL" & !ind$InFrame)
  na_row$Frameshift <- (na_row$NInsFS + na_row$NDelFS) > 0

  if (mi > 0) {
    ins <- ind[ind$Type == "INS", , drop = FALSE]
    na_row$DupInsert_aa <- ins$RefAApos[which.max(ins$Len_nt)]
  } else na_row$DupInsert_aa <- NA_integer_

  ## ---- glycosylation / charge ------------------------------------------
  na_row$Nglyc     <- nglyc_count(aa)
  na_row$ST        <- st_count(aa)
  na_row$NetCharge <- net_charge(aa)

  list(row = na_row, indels = ind, aa = aa)
}

message("--- scoring per-sample CDS")
per_sample <- list(); indel_tab <- list()

for (g in CFG$cds) {
  df <- merge(cds_in[[g]], anno[, intersect(names(anno),
              c("Accession", "Clade", "Subgroup", "CollectionYear", "Country"))],
              by = "Accession", all.x = TRUE)
  df <- df[!is.na(df$Clade) & df$Clade %in% names(CFG$ref_map), ]
  message("  ", g, ": scoring ", nrow(df), " records")

  res <- vector("list", nrow(df)); ind <- vector("list", nrow(df))
  for (i in seq_len(nrow(df))) {
    r <- score_one(df$Accession[i], df$Seq[i], g, df$Clade[i])
    if (is.data.frame(r)) { res[[i]] <- r; next }
    res[[i]] <- r$row
    if (nrow(r$indels)) {
      r$indels$Accession <- df$Accession[i]
      r$indels$CDS <- g; r$indels$Clade <- df$Clade[i]
      r$indels$DupType <- r$row$DupType
      r$indels$Seq_aa <- vapply(seq_len(nrow(r$indels)), function(k)
        if (r$indels$InFrame[k]) translate_cds(r$indels$Seq_nt[k]) else "", character(1))
      ind[[i]] <- r$indels
    }
    if (i %% 200 == 0) message("    ", i, "/", nrow(df))
  }
  out <- do.call(rbind, res)
  ## drop = FALSE: if the manifest carries neither CollectionYear nor Country
  ## this selection collapses to a bare vector and merge() errors out.
  keep_cols <- intersect(names(df), c("Accession", "CollectionYear", "Country"))
  out <- merge(out, df[, keep_cols, drop = FALSE], by = "Accession", all.x = TRUE)
  per_sample[[g]] <- out
  indel_tab[[g]]  <- if (length(Filter(Negate(is.null), ind)))
    do.call(rbind, ind) else NULL
}

cds_tab <- do.call(rbind, per_sample)
rownames(cds_tab) <- NULL
write.csv(cds_tab, file.path(CFG$out_tab, "per_sample_CDS.csv"), row.names = FALSE)
for (g in CFG$cds) if (!is.null(indel_tab[[g]]))
  write.csv(indel_tab[[g]], file.path(CFG$out_tab, paste0(g, "_indels.csv")), row.names = FALSE)

message("--- QC summary")
print(with(cds_tab, table(CDS, Clade, QC_pass)))


## ---------------------------------------------------------------------------
## 5. ANALYSIS A -- EARLY / PREMATURE STOP CODONS
## ---------------------------------------------------------------------------

## Built with split() rather than a stack of aggregate() calls: aggregate drops
## NA groups independently per call, so column-binding its results can silently
## misalign clades when one metric has missing values and another does not.
stop_summary <- function(g) {
  d <- cds_tab[cds_tab$CDS == g & cds_tab$QC_pass & !is.na(cds_tab$ORF_aa), ]
  d <- d[d$ORF_aa >= 50, ]                      # drop extraction artefacts
  if (!nrow(d)) return(NULL)
  ref_aa <- if (g == "G") CFG$g_ref_aa else
    vapply(ref_cds[[g]], function(x) (nchar(x$cds) %/% 3L) - 1L, 1L)
  do.call(rbind, lapply(split(d, d$Clade), function(x) {
    n <- nrow(x); ntr <- sum(x$Truncated %in% TRUE)
    data.frame(CDS = g, Clade = x$Clade[1], n = n,
               n_truncated = ntr, pct_truncated = round(100 * ntr / n, 2),
               n_no_stop = sum(!(x$HasStop %in% TRUE)),
               median_ORF_aa = median(x$ORF_aa),
               ref_aa = unname(ref_aa[x$Clade[1]]), stringsAsFactors = FALSE)
  }))
}

stop_tab <- do.call(rbind, lapply(CFG$cds, stop_summary))
write.csv(stop_tab, file.path(CFG$out_tab, "stop_codon_summary.csv"), row.names = FALSE)
message("--- stop codon summary"); print(stop_tab)

for (g in CFG$cds) {
  d <- cds_tab[cds_tab$CDS == g & cds_tab$QC_pass & !is.na(cds_tab$ORF_aa) & cds_tab$ORF_aa >= 50, ]
  cl <- intersect(names(CFG$col), unique(d$Clade))
  if (!length(cl)) next
  refaa <- if (g == "G") CFG$g_ref_aa else
    vapply(ref_cds[[g]], function(x) (nchar(x$cds) %/% 3L) - 1L, 1L)

  open_png(paste0(g, "_stop_codons_by_subtype_time.png"), 1700, 600)
  op <- par(mfrow = c(1, 3), mar = c(4.2, 4.2, 3, 1))

  ## A. ORF-length (= stop position) density, per clade. ylim is computed, not
  ## fixed: G is sharply multi-modal and a hard-coded ceiling clips the peaks.
  dens <- lapply(cl, function(s) {
    v <- d$ORF_aa[d$Clade == s]
    if (length(v) > 2 && stats::var(v) > 0) stats::density(v) else NULL
  })
  names(dens) <- cl
  ymax <- max(c(vapply(Filter(Negate(is.null), dens),
                       function(z) max(z$y), 1.0), 1e-3)) * 1.05
  plot(NA, xlim = range(d$ORF_aa, na.rm = TRUE), ylim = c(0, ymax),
       xlab = paste(g, "ORF length = stop position (aa)"), ylab = "density",
       main = paste0("A. ", g, " stop-codon position"))
  for (s in cl) {
    if (!is.null(dens[[s]])) lines(dens[[s]], col = CFG$col[s], lwd = 2)
    if (!is.na(refaa[s])) abline(v = refaa[s], col = CFG$col[s], lty = 2)
  }
  legend("topright", legend = cl, col = CFG$col[cl], lwd = 2, bty = "n", cex = 0.85)

  ## B. Truncated ORFs over collection time.
  tr <- d[d$Truncated %in% TRUE & !is.na(d$CollectionYear), ]
  if (nrow(tr)) {
    plot(tr$CollectionYear, tr$ORF_aa, col = CFG$col[tr$Clade], pch = 19,
         xlab = "Collection year", ylab = paste("Truncated", g, "length (aa)"),
         main = "B. Truncated ORFs over time")
    legend("bottomright", legend = cl, col = CFG$col[cl], pch = 19, bty = "n", cex = 0.85)
  } else plot.new()

  ## C. Truncation rate per clade.
  st <- stop_tab[stop_tab$CDS == g, ]
  bp <- barplot(st$pct_truncated, names.arg = st$Clade, col = CFG$col[st$Clade],
                ylab = "% records truncated", main = "C. Truncation rate",
                ylim = c(0, max(5, max(st$pct_truncated, na.rm = TRUE) * 1.3)))
  text(bp, st$pct_truncated, labels = paste0(st$n_truncated, "/", st$n),
       pos = 3, cex = 0.75, xpd = NA)
  par(op); dev.off()
}


## ---------------------------------------------------------------------------
## 6. ANALYSIS B -- CDS LENGTH BY SUBTYPE
## ---------------------------------------------------------------------------

len_summary <- do.call(rbind, lapply(CFG$cds, function(g) {
  d <- cds_tab[cds_tab$CDS == g & cds_tab$QC_pass & !is.na(cds_tab$ORF_aa), ]
  do.call(rbind, lapply(split(d, d$Clade), function(x) data.frame(
    CDS = g, Clade = x$Clade[1], n = nrow(x),
    min_aa = min(x$ORF_aa), median_aa = median(x$ORF_aa),
    max_aa = max(x$ORF_aa), modal_aa = as.integer(names(sort(table(x$ORF_aa), decreasing = TRUE))[1]),
    n_modes = length(unique(x$ORF_aa)), stringsAsFactors = FALSE)))
}))
rownames(len_summary) <- NULL
write.csv(len_summary, file.path(CFG$out_tab, "cds_length_by_subtype.csv"), row.names = FALSE)
message("--- CDS length by subtype"); print(len_summary)

for (g in CFG$cds) {
  d <- cds_tab[cds_tab$CDS == g & cds_tab$QC_pass & !is.na(cds_tab$ORF_aa), ]
  cl <- intersect(names(CFG$col), unique(d$Clade))
  if (!length(cl)) next

  open_png(paste0(g, "_length_by_subtype.png"), 1700, 620)
  op <- par(mfrow = c(1, 3), mar = c(4.2, 4.2, 3, 1))

  ## A. Histogram, stacked by clade -- shows the discrete duplication modes.
  br <- seq(min(d$ORF_aa) - 1, max(d$ORF_aa) + 1, by = 1)
  plot(NA, xlim = range(br), ylim = c(0, max(table(d$ORF_aa)) * 1.05),
       xlab = paste(g, "length (aa)"), ylab = "count",
       main = paste0("A. ", g, " length distribution"))
  for (s in cl) {
    tt <- table(d$ORF_aa[d$Clade == s])
    segments(as.integer(names(tt)), 0, as.integer(names(tt)), as.integer(tt),
             col = CFG$col[s], lwd = 2)
  }
  legend("topright", legend = cl, col = CFG$col[cl], lwd = 2, bty = "n", cex = 0.85)

  ## B. Boxplot per clade.
  boxplot(ORF_aa ~ Clade, data = d, col = CFG$col[sort(cl)], outpch = 19,
          outcex = 0.4, xlab = "", ylab = paste(g, "length (aa)"),
          main = "B. Length by subtype")

  ## C. Length over time.
  dt <- d[!is.na(d$CollectionYear), ]
  if (nrow(dt)) {
    plot(jitter(dt$CollectionYear), dt$ORF_aa, col = CFG$col[dt$Clade], pch = 19,
         cex = 0.45, xlab = "Collection year", ylab = paste(g, "length (aa)"),
         main = "C. Length over time")
  } else plot.new()
  par(op); dev.off()
}


## ---------------------------------------------------------------------------
## 7. ANALYSIS C -- INDELS AND G DUPLICATION CLASSIFICATION
## ---------------------------------------------------------------------------

dup_src <- cds_tab[cds_tab$CDS == "G" & cds_tab$QC_pass &
                   cds_tab$DupType %in% c("none", "111nt", "180nt"), ]

if (nrow(dup_src)) {
  dup_xtab <- as.data.frame(table(Clade = dup_src$Clade, DupType = dup_src$DupType))
  write.csv(dup_xtab, file.path(CFG$out_tab, "G_dup_by_clade.csv"), row.names = FALSE)

  chron <- dup_src[!is.na(dup_src$CollectionYear), ]
  chron_tab <- as.data.frame(table(Year = chron$CollectionYear,
                                   DupType = chron$DupType, Clade = chron$Clade))
  names(chron_tab)[names(chron_tab) == "Freq"] <- "N"
  write.csv(chron_tab, file.path(CFG$out_tab, "G_dup_chronology.csv"), row.names = FALSE)
  message("--- G duplication by clade"); print(with(dup_src, table(Clade, DupType)))

  ## Chronology: one stacked panel per clade.
  cl <- intersect(names(CFG$col), unique(chron$Clade))
  open_png("G_duplication_by_year.png", 1700, 480 * ceiling(length(cl) / 2))
  op <- par(mfrow = c(ceiling(length(cl) / 2), 2), mar = c(4, 4.2, 3, 1))
  for (s in cl) {
    x <- chron[chron$Clade == s, ]
    if (!nrow(x)) { plot.new(); next }
    m <- table(factor(x$CollectionYear,
                      levels = seq(min(x$CollectionYear), max(x$CollectionYear))),
               factor(x$DupType, levels = c("none", "111nt", "180nt")))
    barplot(t(m), col = CFG$col_dup[c("none", "111nt", "180nt")], border = NA,
            las = 2, cex.names = 0.6, ylab = "records",
            main = paste0("G duplication class by year -- ", s))
    if (s == cl[1]) legend("topleft", legend = c("none", "111nt", "180nt"),
                           fill = CFG$col_dup[c("none", "111nt", "180nt")],
                           bty = "n", cex = 0.8)
  }
  par(op); dev.off()

  ## Insertion location along the G protein, per clade.
  gi <- indel_tab[["G"]]
  if (!is.null(gi)) {
    ins <- gi[gi$Type == "INS" & gi$Len_nt >= 60 & gi$DupType %in% c("111nt", "180nt"), ]
    if (nrow(ins)) {
      ## One representative (largest) insertion per accession.
      prim <- do.call(rbind, by(ins, ins$Accession, function(z) z[which.max(z$Len_nt), ]))
      write.csv(prim, file.path(CFG$out_tab, "G_dup_insertion_sites.csv"), row.names = FALSE)
      cl2 <- intersect(names(CFG$col), unique(prim$Clade))

      open_png("G_duplication_insertion_location.png", 1500, 300 * length(cl2))
      op <- par(mfrow = c(length(cl2), 1), mar = c(3.2, 4.2, 2.4, 1))
      for (s in cl2) {
        raa <- CFG$g_ref_aa[s]
        plot(NA, xlim = c(0, max(300, raa + 60)), ylim = c(0, 4), yaxt = "n",
             xlab = "", ylab = s, main = paste0("G duplication insertion position -- ", s))
        rect(CFG$g_cyto[1], 0.3, CFG$g_cyto[2], 0.7, col = "#dddddd", border = NA)
        rect(CFG$g_tm[1],   0.3, CFG$g_tm[2],   0.7, col = "#8888cc", border = NA)
        rect(CFG$g_tm[2] + 1, 0.3, raa, 0.7, col = "#f2e6c9", border = NA)
        abline(v = raa, col = CFG$col[s], lty = 2)
        for (dt in c("111nt", "180nt")) {
          z <- prim[prim$Clade == s & prim$DupType == dt, ]
          if (nrow(z)) points(z$RefAApos, runif(nrow(z), 1, 3.4),
                              col = CFG$col_dup[dt], pch = 19, cex = 0.5)
        }
        legend("topright", legend = c("cyto", "TM", "ectodomain", "111nt", "180nt"),
               fill = c("#dddddd", "#8888cc", "#f2e6c9", NA, NA),
               border = NA, col = c(NA, NA, NA, CFG$col_dup[c("111nt", "180nt")]),
               pch = c(NA, NA, NA, 19, 19), bty = "n", cex = 0.7)
      }
      par(op); dev.off()
    }
  }
}

## F frameshift control: the same machinery that flags G duplications should
## report F as frameshift-free. If this table is non-empty, investigate before
## trusting the G calls.
f_fs <- cds_tab[cds_tab$CDS == "F" & cds_tab$QC_pass & cds_tab$Frameshift %in% TRUE, ]
write.csv(f_fs, file.path(CFG$out_tab, "F_frameshift_records.csv"), row.names = FALSE)
message("--- F frameshift records (expect 0): ", nrow(f_fs))


## ---------------------------------------------------------------------------
## 8. ANALYSIS D -- GLYCOSYLATION AND CHARGE
## ---------------------------------------------------------------------------

glyc_src <- cds_tab[cds_tab$QC_pass & cds_tab$DupType %in% c("none", "111nt", "180nt") &
                    !is.na(cds_tab$ORF_aa), ]
if (nrow(glyc_src)) {
  glyc <- do.call(rbind, lapply(split(glyc_src, list(glyc_src$CDS, glyc_src$Clade,
                                                     glyc_src$DupType), drop = TRUE),
    function(x) data.frame(
      CDS = x$CDS[1], Clade = x$Clade[1], DupType = x$DupType[1], N = nrow(x),
      mean_len_aa = round(mean(x$ORF_aa), 1),
      mean_ST = round(mean(x$ST), 1), mean_Nglyc = round(mean(x$Nglyc), 2),
      mean_charge = round(mean(x$NetCharge), 2),
      ST_per_100aa = round(100 * mean(x$ST / x$ORF_aa), 1), stringsAsFactors = FALSE)))
  rownames(glyc) <- NULL
  glyc <- glyc[order(glyc$CDS, glyc$Clade, glyc$DupType), ]
  write.csv(glyc, file.path(CFG$out_tab, "glycosylation_by_duptype.csv"), row.names = FALSE)
  message("--- glycosylation by dup type"); print(glyc[glyc$CDS == "G", ])

  gd <- glyc_src[glyc_src$CDS == "G", ]
  if (nrow(gd)) {
    open_png("G_glycosylation_by_duptype.png", 1700, 560)
    op <- par(mfrow = c(1, 3), mar = c(4.2, 4.2, 3, 1))
    lv <- c("none", "111nt", "180nt")
    gd$DupType <- factor(gd$DupType, levels = lv)
    boxplot(ORF_aa ~ DupType, data = gd, col = CFG$col_dup[lv],
            ylab = "G length (aa)", main = "A. Length by duplication class")
    boxplot(ST ~ DupType, data = gd, col = CFG$col_dup[lv],
            ylab = "Ser/Thr count (O-glyc capacity)", main = "B. O-glycosylation sites")
    boxplot(NetCharge ~ DupType, data = gd, col = CFG$col_dup[lv],
            ylab = "net charge (K+R+H) - (D+E)", main = "C. Net charge")
    par(op); dev.off()
  }
}


## ---------------------------------------------------------------------------
## 9. ANALYSIS E -- ENTROPY, HOT-SPOTS, CODON/DOMAIN MAPPING
## ---------------------------------------------------------------------------
## Operates on the per-clade CDS alignments written by the tree block of
## processing.R:  data/alignments/trees/Clade_<clade>_cds_<CDS>_align.fasta
##
## Implemented inline (base R) rather than sourced from BCM_PLab_entropy_fasta.R
## so the script runs standalone; output matches site_entropy()/mutation_hotspots().

## HMPV F0 domain map, UniProt Q6WB98 (strain CAN97-83, 539 aa).
F_DOMAINS <- data.frame(
  start = c(1, 20, 99, 103, 128, 183, 329, 332, 459, 492, 513),
  end   = c(18, 98, 102, 127, 182, 328, 331, 458, 487, 512, 539),
  domain = c("Signal peptide", "F2 ectodomain", "RQSR cleavage", "Fusion peptide",
             "HRA", "F1 head DIII/DII", "RGD motif", "F1 head DI", "HRB",
             "Transmembrane", "Cytoplasmic tail"), stringsAsFactors = FALSE)

domain_of <- function(codon, map = F_DOMAINS) {
  i <- which(map$start <= codon & map$end >= codon)
  if (length(i)) map$domain[i[1]] else NA_character_
}

shannon <- function(x) {
  x <- x[x %in% c("a", "c", "g", "t")]
  if (!length(x)) return(0)
  p <- table(x) / length(x)
  -sum(p * log2(p))
}

site_entropy <- function(aln) {
  ## rbind silently recycles short rows, which would corrupt every downstream
  ## column, so refuse a ragged alignment outright.
  w <- nchar(aln)
  if (length(unique(w)) != 1L)
    stop("alignment is ragged: widths ", paste(range(w), collapse = "-"),
         ". Re-run MAFFT before computing entropy.")
  m <- do.call(rbind, lapply(aln, function(s) strsplit(tolower(s), "")[[1]]))
  L <- ncol(m); N <- nrow(m)
  ent <- numeric(L); ngap <- integer(L); nobs <- integer(L); maj <- character(L)
  for (j in seq_len(L)) {
    col <- m[, j]
    ngap[j] <- sum(col == "-")
    keep <- col[col %in% c("a", "c", "g", "t")]
    nobs[j] <- length(keep)
    ent[j] <- shannon(col)
    maj[j] <- if (length(keep)) names(sort(table(keep), decreasing = TRUE))[1] else NA
  }
  w <- CFG$ent_window
  win <- stats::filter(ent, rep(1 / w, w), sides = 2)
  win[is.na(win)] <- 0
  data.frame(pos = seq_len(L), n_obs = nobs, n_gap = ngap, entropy = ent,
             major = maj, window_entropy = as.numeric(win),
             n_seq = N, stringsAsFactors = FALSE)
}

## Gap-correct alignment columns to reference nucleotide positions. Columns that
## are gap in the clear majority of sequences are insertions carried by a small
## number of records and must not consume a reference codon.
ref_positions <- function(df) {
  is_ins <- df$n_gap > 0.5 * df$n_seq
  cumsum(!is_ins)
}

call_hotspots <- function(df) {
  thr <- stats::quantile(df$window_entropy, CFG$ent_quantile, na.rm = TRUE)
  hit <- which(df$window_entropy > thr)      # strict: see CFG$ent_quantile note
  if (!length(hit)) return(NULL)
  brk <- c(0, which(diff(hit) > 1), length(hit))
  do.call(rbind, lapply(seq_len(length(brk) - 1), function(k) {
    idx <- hit[(brk[k] + 1):brk[k + 1]]
    pk <- idx[which.max(df$entropy[idx])]
    data.frame(start = min(idx), end = max(idx), width = length(idx),
               peak_pos = pk, peak_entropy = df$entropy[pk],
               mean_entropy = mean(df$entropy[idx]),
               n_variable = sum(df$entropy[idx] > 0), stringsAsFactors = FALSE)
  }))
}

if (CFG$do_entropy) {
  message("--- entropy and hot-spots")
  hot_all <- list()
  for (g in CFG$cds) for (cl in names(CFG$ref_map)) {
    fa <- file.path(fldr_trees, paste0("Clade_", cl, "_cds_", g, "_align.fasta"))
    if (!file.exists(fa)) { message("  skip (no alignment): ", basename(fa)); next }
    aln <- seqinr::read.fasta(fa, as.string = TRUE, forceDNAtolower = TRUE)
    aln <- vapply(aln, function(s) paste(s, collapse = ""), character(1))

    df <- site_entropy(aln)
    write.csv(df, file.path(CFG$out_fig,
      paste0("Clade_", cl, "_cds_", g, "_entropy_table.csv")), row.names = FALSE)

    hs <- call_hotspots(df)
    if (is.null(hs)) next
    write.csv(hs, file.path(CFG$out_fig,
      paste0("Clade_", cl, "_cds_", g, "_regions.csv")), row.names = FALSE)

    ## Map hot-spots to codons and (for F) structural domains.
    rp <- ref_positions(df)
    hs$clade <- cl; hs$CDS <- g
    hs$ref_nt <- rp[hs$peak_pos]
    hs$codon  <- (hs$ref_nt - 1L) %/% 3L + 1L
    hs$domain <- if (g == "F") vapply(hs$codon, domain_of, character(1)) else NA_character_
    hot_all[[paste(g, cl)]] <- hs

    ## Entropy plot.
    open_png(paste0("Clade_", cl, "_cds_", g, "_entropy_plot.png"), 3000, 1200, 300)
    par(mar = c(4.5, 4.5, 3, 1))
    plot(df$pos, df$entropy, type = "h", col = "grey55",
         xlab = "Alignment position", ylab = "Entropy (bits)",
         main = paste0("Site-wise Shannon entropy -- ", cl, ", CDS = ", g,
                       "  (n = ", df$n_seq[1], ")"))
    rect(hs$start, -1, hs$end, max(df$entropy) * 1.1,
         col = adjustcolor("#D7191C", 0.18), border = NA)
    lines(df$pos, df$window_entropy, col = "#1f4e79", lwd = 2)
    abline(h = stats::quantile(df$window_entropy, CFG$ent_quantile, na.rm = TRUE),
           lty = 2, col = "grey30")
    legend("topright", legend = c("per-site entropy",
           paste0(CFG$ent_window, "-nt mean"), "threshold (quantile)", "hot-spot region"),
           col = c("grey55", "#1f4e79", "grey30", adjustcolor("#D7191C", 0.18)),
           lwd = c(1, 2, 1, 8), lty = c(1, 1, 2, 1), bty = "n", cex = 0.7)
    dev.off()
  }
  if (length(hot_all)) {
    hot <- do.call(rbind, hot_all); rownames(hot) <- NULL
    hot <- hot[order(hot$CDS, hot$clade, -hot$peak_entropy), ]
    write.csv(hot, file.path(CFG$out_fig, "F_hotspot_domain_map.csv"), row.names = FALSE)
    message("--- top F hot-spots by domain")
    print(head(hot[hot$CDS == "F", c("clade", "codon", "domain", "peak_entropy", "n_variable")], 15))
  }
}


## ---------------------------------------------------------------------------
## 10. SESSION RECORD
## ---------------------------------------------------------------------------

writeLines(capture.output(sessionInfo()),
           file.path(CFG$out_tab, "sessionInfo_cds_analyses.txt"))

message("\n=== done ===")
message("tables -> ", CFG$out_tab)
message("figures -> ", CFG$out_fig)
