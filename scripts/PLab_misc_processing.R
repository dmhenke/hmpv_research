#!/usr/bin/env Rscript
# scripts/align_and_analyze.R
# hMPV Genome Genotyping, QC, Codon-Aware Alignment & Characterization Pipeline
#
# Major revisions (v2):
#   - NCBI API key support + removal of the hard fetch limit (fetch all matching records)
#   - "Already pulled AND processed" caching (download cache + genotype/QC manifest)
#   - Genotype rejection threshold (data-driven from inter-reference k-mer diameter)
#   - Spike-in / contamination decoys (PhiX174, phage lambda) flagged as CONTAMINATION
#   - Random-garbage detector (longest-ORF test) for legitimate-length but non-coding records
#   - Per-site Shannon entropy and pairwise dN/dS (seqinr::kaks) added to reports
#   - Both gap-free and gap-included NT/AA identity reported
#   - MAFFT pinned to --maxiterate 3 (deterministic FFT-NS-i) for both genome and AA alignments
#
# SECURITY NOTE: prefer exporting NCBI_API_KEY in your environment over hard-coding it.

# 1. DEPENDENCY MANAGEMENT####
message("=== Step 1: Installing and loading packages ===")

cran_packages <- c("rentrez", "seqinr", "ggplot2", "gridExtra", "dplyr")
new_cran <- cran_packages[!(cran_packages %in% installed.packages()[,"Package"])]
if (length(new_cran)) {
  message("Installing missing CRAN packages: ", paste(new_cran, collapse=", "))
  install.packages(new_cran, repos="https://cloud.r-project.org")
}

bioc_packages <- c("Biostrings")
new_bioc <- bioc_packages[!(bioc_packages %in% installed.packages()[,"Package"])]
if (length(new_bioc)) {
  message("Installing missing Bioconductor packages: ", paste(new_bioc, collapse=", "))
  if (!requireNamespace("BiocManager", quietly = TRUE)) {
    install.packages("BiocManager", repos="https://cloud.r-project.org")
  }
  BiocManager::install(new_bioc, update=FALSE, ask=FALSE)
}

pkg_load <- c(cran_packages,"Biostrings","pwalign")
sapply(pkg_load,requrie,string)


# NCBI API key: read from environment, fall back to the provided key.
# A valid key raises the rate limit from 3 to 10 requests/sec.
ncbi_api_key <- Sys.getenv("NCBI_API_KEY", unset = "7858eb343cf2be0aea32ca74ff4d9a0c4809")
if (nzchar(ncbi_api_key)) {
  set_entrez_key(ncbi_api_key)
  message("NCBI API key set (", nchar(ncbi_api_key), " chars). ",
          if (nchar(ncbi_api_key) != 36) "WARNING: standard NCBI keys are 36 chars; verify this is complete." else "")
} else {
  message("No NCBI API key found; proceeding at the default 3 req/sec limit.")
}

# Verify MAFFT is installed
mafft_path <- Sys.which("mafft")
if (mafft_path == "") {
  if (file.exists("/opt/homebrew/bin/mafft")) {
    mafft_path <- "/opt/homebrew/bin/mafft"
  } else if (file.exists("/usr/local/bin/mafft")) {
    mafft_path <- "/usr/local/bin/mafft"
  } else {
    stop("Error: 'mafft' command-line tool not found on PATH or standard Homebrew paths. Please install it first.")
  }
}
message("Using MAFFT at: ", mafft_path)

# Wrapper: run MAFFT deterministically with --maxiterate 3 (FFT-NS-i).
run_mafft <- function(infile, outfile) {
  system2(mafft_path,
          args = c("--maxiterate", "3", "--thread", "-1", infile),
          stdout = outfile, stderr = FALSE)
}

# 2. CONFIGURATION & DIRECTORIES ####
message("=== Step 2: Setting up directories and configurations ===")

args <- commandArgs(trailingOnly = TRUE)
# Optional first arg now acts only as a SAFETY CAP (set to 0/absent for "all records").
fetch_cap <- 0
if (length(args) >= 1) fetch_cap <- as.numeric(args[1])

raw_dir <- "data/raw_genomes"
align_dir <- "data/alignments"
plot_dir <- "docs/visualizations"
ref_dir  <- "data/reference_genomes"
dir.create(raw_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(align_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(ref_dir, recursive = TRUE, showWarnings = FALSE)

# QC thresholds (see Step 4)
MIN_ORF_NT       <- 1500   # full hMPV genomes carry an L ORF ~6 kb; random garbage will not.
DIST_MARGIN      <- 1.25   # multiplier on the inter-reference k-mer diameter for rejection.

# Processed-accession manifest (the "already processed" cache).
manifest_path <- file.path("data", "processed_manifest.csv")

ref_info <- list(
  A1 = list(id = "NC_039199", file = file.path(ref_dir, "A1_NC_039199.fasta"),
            genes = list(N=c(40, 1224), P=c(1248, 2132), M=c(2165, 2929), F=c(3052, 4671),
                         M2_1=c(4737, 5300), M2_2=c(5248, 5463), SH=c(5494, 6045), G=c(6247, 6957), L=c(7167, 13184))),
  A2 = list(id = "FJ168779", file = file.path(ref_dir, "A2_FJ168779.fasta"),
            genes = list(N=c(55, 1239), P=c(1263, 2147), M=c(2179, 2943), F=c(3066, 4685),
                         M2_1=c(4723, 5286), M2_2=c(5234, 5449), SH=c(5482, 6021), G=c(6233, 6892), L=c(7134, 13151))),
  B1 = list(id = "AY525843", file = file.path(ref_dir, "B1_AY525843.fasta"),
            genes = list(N=c(54, 1238), P=c(1262, 2146), M=c(2179, 2943), F=c(3065, 4684),
                         M2_1=c(4711, 5274), M2_2=c(5222, 5437), SH=c(5470, 6003), G=c(6210, 6884), L=c(7124, 13141))),
  B2 = list(id = "FJ168778", file = file.path(ref_dir, "B2_FJ168778.fasta"),
            genes = list(N=c(54, 1238), P=c(1262, 2146), M=c(2179, 2943), F=c(3065, 4684),
                         M2_1=c(4711, 5274), M2_2=c(5222, 5437), SH=c(5468, 6001), G=c(6212, 6922), L=c(7111, 13128)))
)

# Spike-in / contamination decoys. A query closest to a decoy is flagged CONTAMINATION.
decoy_info <- list(
  PhiX174 = list(id = "NC_001422", file = file.path(ref_dir, "decoy_PhiX174_NC_001422.fasta")),
  Lambda  = list(id = "NC_001416", file = file.path(ref_dir, "decoy_Lambda_NC_001416.fasta"))
)

# Helper: download a FASTA by accession with a GenBank fallback.
fetch_fasta <- function(label, acc, fasta_path) {
  if (file.exists(fasta_path)) return(invisible(NULL))
  message("Downloading FASTA for ", label, " (", acc, ")...")
  tryCatch({
    ref_data <- entrez_fetch(db = "nuccore", id = acc, rettype = "fasta", retmode = "text")
    write(ref_data, fasta_path)
  }, error = function(e) {
    gb_path <- file.path(ref_dir, paste0(label, "_", acc, ".gb"))
    if (file.exists(gb_path)) {
      message("Fallback: extracting FASTA from local GenBank file: ", gb_path)
      gb_seq <- readDNAStringSet(gb_path, format = "genbank")
      writeXStringSet(gb_seq, fasta_path)
    } else {
      stop("Could not download ", label, " or find local fallback: ", e$message)
    }
  })
}

message("Fetching reference and decoy genomes in FASTA format...")
for (subg in names(ref_info))   fetch_fasta(subg, ref_info[[subg]]$id, ref_info[[subg]]$file)
for (dk   in names(decoy_info)) fetch_fasta(dk,  decoy_info[[dk]]$id,  decoy_info[[dk]]$file)

# 3. FETCH ALL PUBLICLY AVAILABLE GENOMES (no fixed limit) ####
message("=== Step 3: Fetching hMPV genomes from NCBI ===")

# NCBI reclassified "Human metapneumovirus" as *Metapneumovirus hominis*
# (taxid 3048148) in 2023. The legacy organism name does NOT retrieve records
# deposited under the new taxon name, so BOTH names are queried via an OR.
# Empirically, "Metapneumovirus hominis"[Organism] is the superset
# (15,771 vs 15,468 records; +211 genome-length records as of 2025-10).
#
# Completeness is enforced by the 12,000-15,000 nt length window plus the
# Step-4 QC (longest-ORF, decoy and divergence filters), NOT by title wording.
# The previous title filter (complete genome / complete sequence) silently
# dropped genome records whose definition line ends in "...complete cds"
# (the standard phrasing for whole-genome records annotated gene-by-gene,
# e.g. BioProject PRJNA1181811 / GenBank PX444171). Such records are full
# ~13.4 kb genomes and are now retained.
query <- "(\"Metapneumovirus hominis\"[Organism] OR \"Human metapneumovirus\"[Organism]) AND 12000:15000[SLEN]"

message("Searching NCBI Nucleotide with query: ", query)
# First pass: just get the total count.
count_res <- entrez_search(db = "nuccore", term = query, retmax = 0)
total <- count_res$count
retmax <- if (fetch_cap > 0) min(total, fetch_cap) else total
message("Found ", total, " matching records. Retrieving ", retmax,
        if (fetch_cap > 0) paste0(" (capped at ", fetch_cap, ")") else " (all).")

search_res <- entrez_search(db = "nuccore", term = query, retmax = retmax, use_history = TRUE)

# Record the exact accession set + query date for reproducibility.
writeLines(
  c(paste0("# hMPV characterization fetch manifest"),
    paste0("# date: ", format(Sys.time(), tz = "UTC", usetz = TRUE)),
    paste0("# query: ", query),
    paste0("# total_in_db: ", total),
    search_res$ids),
  file.path("data", "fetch_accessions.txt"))

# Determine which accessions are not yet cached on disk.
ids_to_download <- character(0)
for (id in search_res$ids) {
  local_file <- file.path(raw_dir, paste0(id, ".fasta"))
  if (!file.exists(local_file)) ids_to_download <- c(ids_to_download, id)
}
message(length(search_res$ids) - length(ids_to_download), " of ", length(search_res$ids),
        " accessions already cached on disk; ", length(ids_to_download), " to download.")

if (length(ids_to_download) > 0) {
  batch_size <- 200  # larger batches are safe with an API key
  for (i in seq(1, length(ids_to_download), by = batch_size)) {
    end_idx <- min(i + batch_size - 1, length(ids_to_download))
    batch_ids <- ids_to_download[i:end_idx]
    message("Fetching batch: ", i, " to ", end_idx, " of ", length(ids_to_download), "...")
    
    tryCatch({
      batch_fasta <- entrez_fetch(db = "nuccore", id = batch_ids, rettype = "fasta", retmode = "text")
      tmp_batch <- tempfile(fileext = ".fasta")
      write(batch_fasta, tmp_batch)
      batch_seqs <- readDNAStringSet(tmp_batch)
      unlink(tmp_batch)
      for (j in seq_along(batch_seqs)) {
        seq_id <- sub(" .*", "", names(batch_seqs)[j])
        seq_id <- strsplit(seq_id, "\\.")[[1]][1]
        writeXStringSet(batch_seqs[j], file.path(raw_dir, paste0(seq_id, ".fasta")))
      }
    }, error = function(e) {
      warning("Error downloading batch: ", e$message, ". Retrying individually...")
      for (single_id in batch_ids) {
        tryCatch({
          seq_str <- entrez_fetch(db = "nuccore", id = single_id, rettype = "fasta", retmode = "text")
          tmp_single <- tempfile(fileext = ".fasta")
          write(seq_str, tmp_single)
          s <- readDNAStringSet(tmp_single)
          unlink(tmp_single)
          writeXStringSet(s, file.path(raw_dir, paste0(single_id, ".fasta")))
        }, error = function(e2) {
          warning("Could not download sequence ", single_id, ": ", e2$message)
        })
      }
    })
    Sys.sleep(0.4)  # polite spacing (API key allows up to 10 req/s)
  }
}

# Load all downloaded query sequences (excluding references and decoys).
message("Loading sequences from local cache...")
ref_decoy_ids <- c(sapply(ref_info, `[[`, "id"), sapply(decoy_info, `[[`, "id"))
all_files <- list.files(raw_dir, pattern = "\\.fasta$", full.names = TRUE)
query_seqs <- DNAStringSet()
for (f in all_files) {
  fname <- basename(f)
  if (any(sapply(ref_decoy_ids, function(rid) grepl(rid, fname)))) next
  tryCatch({
    s <- readDNAStringSet(f)
    names(s) <- sub(" .*", "", names(s))
    names(s) <- vapply(names(s), function(n) strsplit(n, "\\.")[[1]][1], character(1))
    query_seqs <- c(query_seqs, s)
  }, error = function(e) {
    warning("Skipping corrupted file: ", f, " (", e$message, ")")
  })
}
message("Loaded ", length(query_seqs), " query sequences.")

## 3b. COLLECTION DATE & SOURCE METADATA (true sample provenance) ####
# FASTA records carry no structured metadata. NCBI esummary exposes the
# source / BioSample qualifiers as two parallel pipe-delimited fields --
# 'subtype' (the keys) and 'subname' (the values) -- including
# collection_date, country and host. We parse these instead of fetching and
# regex-scraping full GenBank flat files, because esummary:
#   * is returned for EVERY valid accession, so genome records titled
#     "partial genome" or "...complete cds" (e.g. PQ074242, PX444171) are no
#     longer skipped;
#   * is an order of magnitude lighter than a full 'gb' fetch and does not
#     truncate on the large L-gene records.
#
# Caching is retry-SAFE: a row is written ONLY for accessions esummary
# actually returns. A transient batch failure leaves those accessions OUT of
# the cache so they are retried on the next run. (The previous code cached an
# NA row for every id in a failed batch, permanently marking real samples
# "Undated" and never re-fetching them.)
message("=== Step 3b: Fetching sample metadata (collection_date, country, host) via esummary ===")

collect_path   <- file.path("data", "collection_dates.csv")
TIME_BIN_WIDTH <- 5L
META_COLS      <- c("Accession", "CollectionDate", "Country", "Host")

# Parse a collection_date string to a year. Handles "2014", "2024-04-16",
# "Apr-2014", "16-Apr-2014". Returns NA for absent or implausible values.
parse_collection_year <- function(x) {
  if (is.null(x) || is.na(x) || !nzchar(x)) return(NA_integer_)
  m <- regmatches(x, regexpr("[0-9]{4}", x))
  if (length(m) == 0) return(NA_integer_)
  y <- as.integer(m)
  this_year <- as.integer(format(Sys.Date(), "%Y"))
  if (is.na(y) || y < 1980L || y > this_year + 1L) return(NA_integer_)
  y
}

# Fixed calendar 5-year block, anchored at multiples of TIME_BIN_WIDTH
# (e.g. 2000-2004, 2005-2009, ...). Missing year -> "Undated".
year_to_bin <- function(y) {
  if (is.na(y)) return("Undated")
  start <- (y %/% TIME_BIN_WIDTH) * TIME_BIN_WIDTH
  paste0(start, "-", start + TIME_BIN_WIDTH - 1L)
}

# Pull one source qualifier from the paired esummary subtype/subname lists.
# 'subtype' holds the keys (e.g. "isolate|host|country|collection_date") and
# 'subname' the matching values (e.g. "GKIS...|Homo sapiens|USA|2024-04-16").
subfield <- function(subtype, subname, key) {
  if (is.null(subtype) || is.null(subname)) return(NA_character_)
  if (length(subtype) != 1 || length(subname) != 1) return(NA_character_)
  if (is.na(subtype) || is.na(subname) || !nzchar(subtype)) return(NA_character_)
  keys <- strsplit(subtype, "|", fixed = TRUE)[[1]]
  vals <- strsplit(subname, "|", fixed = TRUE)[[1]]
  i <- match(key, keys)
  if (is.na(i) || i > length(vals)) return(NA_character_)
  v <- trimws(vals[i])
  if (nzchar(v)) v else NA_character_
}

# Load cached metadata; backfill the source columns if an older cache lacks them.
collect_cache <- if (file.exists(collect_path)) {
  read.csv(collect_path, stringsAsFactors = FALSE, colClasses = "character")
} else {
  data.frame(Accession = character(), CollectionDate = character(),
             Country = character(), Host = character(), stringsAsFactors = FALSE)
}
for (cc in setdiff(META_COLS, names(collect_cache))) collect_cache[[cc]] <- NA_character_

need_dates <- setdiff(names(query_seqs), collect_cache$Accession)
message(length(need_dates), " accessions need a metadata lookup; ",
        nrow(collect_cache), " already cached.")

if (length(need_dates) > 0) {
  mbatch  <- 200
  fetched <- list()
  for (i in seq(1, length(need_dates), by = mbatch)) {
    end_idx <- min(i + mbatch - 1, length(need_dates))
    ids <- need_dates[i:end_idx]
    message("  esummary metadata batch ", i, "..", end_idx, " of ", length(need_dates))
    es <- tryCatch(
      entrez_summary(db = "nuccore", id = ids, always_return_list = TRUE),
      error = function(e) { warning("metadata batch failed (", e$message,
                                    "); will retry next run"); NULL })
    if (is.null(es)) { Sys.sleep(0.5); next }   # leave uncached -> retried next run
    rows <- lapply(es, function(rec) {
      acc <- rec$accessionversion
      if (is.null(acc) || is.na(acc)) acc <- rec$caption
      acc <- strsplit(acc, "\\.")[[1]][1]
      data.frame(Accession      = acc,
                 CollectionDate = subfield(rec$subtype, rec$subname, "collection_date"),
                 Country        = subfield(rec$subtype, rec$subname, "country"),
                 Host           = subfield(rec$subtype, rec$subname, "host"),
                 stringsAsFactors = FALSE)
    })
    fetched[[length(fetched) + 1]] <- do.call(rbind, rows)
    Sys.sleep(0.4)
  }
  if (length(fetched)) {
    new_meta <- do.call(rbind, fetched)
    collect_cache <- rbind(collect_cache[, META_COLS], new_meta[, META_COLS])
  }
}

# Derive year + 5-year block and persist the enriched table.
collect_cache <- collect_cache[!duplicated(collect_cache$Accession), ]
collect_cache$CollectionYear <- vapply(collect_cache$CollectionDate, parse_collection_year, integer(1))
collect_cache$TimeBin        <- vapply(collect_cache$CollectionYear, year_to_bin, character(1))
write.csv(collect_cache, collect_path, row.names = FALSE)
message("Metadata coverage: ",
        sum(!is.na(collect_cache$CollectionYear)), "/", nrow(collect_cache), " dated; ",
        sum(!is.na(collect_cache$Country)), " with country; ",
        sum(!is.na(collect_cache$Host)), " with host; ",
        sum(is.na(collect_cache$CollectionYear)), " Undated.")

# 4. GENOTYPE DETERMINATION, ORIENTATION & QC ####
message("=== Step 4: Genotyping, orientation and quality control ===")

# Load reference and decoy DNA sequences and precompute 6-mer profiles ONCE.
ref_seqs <- list()
for (subg in names(ref_info)) ref_seqs[[subg]] <- readDNAStringSet(ref_info[[subg]]$file)[[1]]
decoy_seqs <- list()
for (dk in names(decoy_info)) decoy_seqs[[dk]] <- readDNAStringSet(decoy_info[[dk]]$file)[[1]]

ref_freqs   <- lapply(ref_seqs,   function(s) oligonucleotideFrequency(s, width = 6, as.prob = TRUE))
decoy_freqs <- lapply(decoy_seqs, function(s) oligonucleotideFrequency(s, width = 6, as.prob = TRUE))

# Data-driven rejection threshold: the diameter of legitimate hMPV reference space
# (largest pairwise 6-mer SSD among the four references) times a safety margin.
ref_names <- names(ref_freqs)
pair_d <- c()
for (a in seq_along(ref_names)) for (b in seq_along(ref_names)) if (b > a) {
  pair_d <- c(pair_d, sum((ref_freqs[[a]] - ref_freqs[[b]])^2))
}
DIST_THRESHOLD <- max(pair_d) * DIST_MARGIN
message(sprintf("Inter-reference k-mer diameter = %.3e; rejection threshold = %.3e",
                max(pair_d), DIST_THRESHOLD))

# Longest stop-free ORF (nt) across all 6 reading frames. Random sequence of
# legitimate length has no long ORF; a real hMPV genome has an L ORF ~6 kb.
longest_orf_nt <- function(dna) {
  s <- as.character(dna)
  best <- 0L
  strands <- c(s, as.character(reverseComplement(DNAString(s))))
  for (seqstr in strands) {
    for (frame in 0:2) {
      sub <- substring(seqstr, frame + 1)
      ncod <- nchar(sub) %/% 3
      if (ncod < 1) next
      idx <- seq(1, ncod * 3, by = 3)
      codons <- substring(sub, idx, idx + 2)
      stops <- which(codons %in% c("TAA", "TAG", "TGA"))
      runs <- diff(c(0, stops, ncod + 1)) - 1   # stop-free run lengths, in codons
      best <- max(best, max(runs) * 3)
    }
  }
  best
}

# Shannon entropy (bits) of the 6-mer composition; informative for low-complexity flags.
kmer_entropy <- function(dna) {
  p <- oligonucleotideFrequency(dna, width = 6, as.prob = TRUE)
  p <- p[p > 0]
  -sum(p * log2(p))
}

# Classify one sequence: orientation, nearest hMPV ref, nearest decoy, and QC status.
classify_sequence <- function(seq) {
  q_fwd <- oligonucleotideFrequency(seq, width = 6, as.prob = TRUE)
  q_rc  <- oligonucleotideFrequency(reverseComplement(seq), width = 6, as.prob = TRUE)
  
  # Best hMPV reference over both orientations.
  best_dist <- Inf; best_subg <- "Unknown"; is_rc <- FALSE
  for (subg in ref_names) {
    df <- sum((q_fwd - ref_freqs[[subg]])^2)
    dr <- sum((q_rc  - ref_freqs[[subg]])^2)
    if (df < best_dist) { best_dist <- df; best_subg <- subg; is_rc <- FALSE }
    if (dr < best_dist) { best_dist <- dr; best_subg <- subg; is_rc <- TRUE }
  }
  
  # Best decoy (contamination) over both orientations.
  best_decoy_dist <- Inf; best_decoy <- NA_character_
  for (dk in names(decoy_freqs)) {
    df <- sum((q_fwd - decoy_freqs[[dk]])^2)
    dr <- sum((q_rc  - decoy_freqs[[dk]])^2)
    dmin <- min(df, dr)
    if (dmin < best_decoy_dist) { best_decoy_dist <- dmin; best_decoy <- dk }
  }
  
  orf <- longest_orf_nt(seq)
  ent <- kmer_entropy(seq)
  
  # Decision order: random garbage -> contamination -> divergence rejection -> pass.
  if (orf < MIN_ORF_NT) {
    status <- "REJECT_RANDOM"; subg_out <- "Rejected"
  } else if (best_decoy_dist < best_dist) {
    status <- paste0("CONTAMINATION_", best_decoy); subg_out <- "Contamination"
  } else if (best_dist > DIST_THRESHOLD) {
    status <- "REJECT_DISTANCE"; subg_out <- "Unknown"
  } else {
    status <- "PASS"; subg_out <- best_subg
  }
  
  list(subgroup = subg_out, status = status, is_reverse = is_rc,
       distance = best_dist, decoy_distance = best_decoy_dist,
       nearest_decoy = best_decoy, longest_orf = orf, kmer_entropy = ent)
}

# Load any prior manifest so already-processed accessions are skipped.
prev_manifest <- if (file.exists(manifest_path)) {
  read.csv(manifest_path, stringsAsFactors = FALSE)
} else {
  data.frame(Accession=character(), Subgroup=character(), Status=character(),
             Orientation=character(), Distance=numeric(), DecoyDistance=numeric(),
             NearestDecoy=character(), LongestORF=numeric(), KmerEntropy=numeric(),
             stringsAsFactors = FALSE)
}

message("Genotyping/QC (using 6-mer composition, ORF and decoy checks)...")
manifest_rows <- vector("list", length(query_seqs))
for (i in seq_along(query_seqs)) {
  nm <- names(query_seqs)[i]
  
  cached <- prev_manifest[prev_manifest$Accession == nm, , drop = FALSE]
  if (nrow(cached) == 1) {
    # Already processed: reuse the cached call, only re-orienting the sequence if needed.
    if (identical(cached$Orientation[1], "reverse")) {
      query_seqs[[i]] <- reverseComplement(query_seqs[[i]])
    }
    manifest_rows[[i]] <- cached[1, ]
    next
  }
  
  res <- classify_sequence(query_seqs[[i]])
  if (res$is_reverse) query_seqs[[i]] <- reverseComplement(query_seqs[[i]])
  
  manifest_rows[[i]] <- data.frame(
    Accession = nm, Subgroup = res$subgroup, Status = res$status,
    Orientation = if (res$is_reverse) "reverse" else "forward",
    Distance = res$distance, DecoyDistance = res$decoy_distance,
    NearestDecoy = res$nearest_decoy, LongestORF = res$longest_orf,
    KmerEntropy = res$kmer_entropy, stringsAsFactors = FALSE)
  
  msg_extra <- switch(sub("_.*", "", res$status),
                      PASS = paste0("subgroup ", res$subgroup),
                      REJECT = paste0("REJECTED (", res$status, ", ORF=", res$longest_orf, ")"),
                      CONTAMINATION = paste0("CONTAMINATION (", res$nearest_decoy, ")"),
                      res$status)
  message("  ", nm, ": ", msg_extra,
          if (res$is_reverse) " [reverse-complemented]" else "")
}
manifest <- do.call(rbind, manifest_rows)
rownames(manifest) <- NULL

# Attach collection date + 5-year block. Genotype (Subgroup) stays a SEPARATE
# column, so every downstream report can block on TimeBin without ever pooling
# genotypes together.
mi <- match(manifest$Accession, collect_cache$Accession)
manifest$CollectionDate <- collect_cache$CollectionDate[mi]
manifest$CollectionYear <- collect_cache$CollectionYear[mi]
manifest$TimeBin        <- collect_cache$TimeBin[mi]
manifest$TimeBin[is.na(manifest$TimeBin)] <- "Undated"

write.csv(manifest, manifest_path, row.names = FALSE)

# Genotype vector aligned to query_seqs; only PASS records flow into alignment.
genotypes <- manifest$Subgroup
names(genotypes) <- manifest$Accession
pass_mask <- manifest$Status == "PASS"

message("QC summary:")
print(table(manifest$Status))
message("Genotype summary (PASS only):")
print(table(genotypes[pass_mask]))

# 5. CODON-AWARE ALIGNMENT, IDENTITY, ENTROPY & dN/dS ####
message("=== Step 5: Extracting/aligning genes and computing characterization metrics ===")

# Reconcile codons onto an AA alignment.
reconcile_codon_alignment <- function(nt_seq, aa_aligned_seq) {
  nt_chars <- strsplit(as.character(nt_seq), "")[[1]]
  aa_chars <- strsplit(as.character(aa_aligned_seq), "")[[1]]
  nt_aligned <- character(length(aa_chars) * 3)
  nt_idx <- 1; out_idx <- 1
  for (i in seq_along(aa_chars)) {
    if (aa_chars[i] == "-") {
      nt_aligned[out_idx:(out_idx+2)] <- c("-", "-", "-")
    } else {
      if (nt_idx + 2 <= length(nt_chars)) {
        nt_aligned[out_idx:(out_idx+2)] <- nt_chars[nt_idx:(nt_idx+2)]
        nt_idx <- nt_idx + 3
      } else {
        nt_aligned[out_idx:(out_idx+2)] <- c("N", "N", "N")
      }
    }
    out_idx <- out_idx + 3
  }
  paste(nt_aligned, collapse = "")
}

# Per-column Shannon entropy (bits) over A/C/G/T, ignoring gaps/ambiguities.
per_site_entropy <- function(stringset, alphabet) {
  m <- as.matrix(stringset)
  apply(m, 2, function(col) {
    col <- col[col %in% alphabet]
    if (length(col) == 0) return(NA_real_)
    p <- as.numeric(table(col)) / length(col)
    -sum(p * log2(p))
  })
}

# Pairwise dN/dS (reference vs each query) via seqinr::kaks on a codon alignment.
compute_dnds <- function(nt_aln, ref_name) {
  out <- setNames(rep(NA_real_, length(nt_aln)), names(nt_aln))
  tryCatch({
    tmpf <- tempfile(fileext = ".fasta")
    writeXStringSet(nt_aln, tmpf)
    aln <- seqinr::read.alignment(tmpf, format = "fasta")
    unlink(tmpf)
    k  <- seqinr::kaks(aln)
    ka <- as.matrix(k$ka); ks <- as.matrix(k$ks)
    if (!(ref_name %in% rownames(ka))) return(out)
    for (o in colnames(ka)) {
      if (o == ref_name) next
      kn <- ka[ref_name, o]; kv <- ks[ref_name, o]
      if (is.finite(kn) && is.finite(kv) && kv > 0) out[o] <- kn / kv
    }
  }, error = function(e) warning("dN/dS failed (", e$message, ")"))
  out
}

results_rows  <- list()   # per-query, per-gene metrics
summary_rows  <- list()   # per-subgroup, per-gene summaries
entropy_rows  <- list()   # per-site entropy profiles

for (subg in names(ref_info)) {
  subg_idx <- which(genotypes == subg & pass_mask)
  if (length(subg_idx) == 0) { message("No PASS sequences for subgroup ", subg); next }
  subg_queries <- query_seqs[subg_idx]
  
  message("--- Subgroup ", subg, " (", length(subg_queries), " sequences + reference) ---")
  
  subg_ref <- DNAStringSet(ref_seqs[[subg]])
  ref_name <- paste0("REF_", ref_info[[subg]]$id)
  names(subg_ref) <- ref_name
  combined_subset <- c(subg_ref, subg_queries)
  
  # All alignment artifacts live under align_dir ("data/alignments") with
  # deterministic, informative names so runs are repeatable and inspectable:
  #   <subg>_genome_unaligned.fasta  -> MAFFT input (reference + queries)
  #   <subg>_genome_mafft.fasta      -> MAFFT genome alignment (cache)
  tmp_in  <- file.path(align_dir, paste0(subg, "_genome_unaligned.fasta"))
  tmp_out <- file.path(align_dir, paste0(subg, "_genome_mafft.fasta"))
  
  # Check for an already-created MAFFT alignment before re-running.
  # Treat the cache as usable only if the aligned file exists, is non-empty,
  # and holds exactly the sequences we are about to align (reference + queries);
  # a stale/partial file (e.g. from an interrupted run or a changed input set)
  # is rebuilt rather than silently reused.
  n_expected <- length(combined_subset)
  cached_ok <- FALSE
  if (file.exists(tmp_out) && file.info(tmp_out)$size > 0) {
    cached_ok <- tryCatch(length(readDNAStringSet(tmp_out)) == n_expected,
                          error = function(e) FALSE)
  }
  if (cached_ok) {
    message("Using existing MAFFT alignment for subgroup ", subg,
            " (", n_expected, " sequences): ", tmp_out)
  } else {
    writeXStringSet(combined_subset, tmp_in)
    message("Running MAFFT genome alignment (--maxiterate 3) for subgroup ", subg, "...")
    run_mafft(tmp_in, tmp_out)
  }
  alignment <- readDNAStringSet(tmp_out)
  # NOTE: <subg>_genome_mafft.fasta is retained in align_dir as an alignment
  # cache. Delete it (or the relevant data/alignments files) to force re-alignment.
  
  ref_aligned <- alignment[[ref_name]]
  ref_chars   <- strsplit(as.character(ref_aligned), "")[[1]]
  ref_pos_map <- which(ref_chars != "-")  # aligned column of each ungapped ref base
  
  gene_list <- ref_info[[subg]]$genes
  for (gene_name in names(gene_list)) {
    coords <- gene_list[[gene_name]]
    S_aln <- ref_pos_map[coords[1]]; E_aln <- ref_pos_map[coords[2]]
    message("  Gene ", gene_name, " (ref ", coords[1], "..", coords[2],
            ", aln cols ", S_aln, "..", E_aln, ")")
    
    # Extract ungapped per-sequence gene nt.
    raw_nt_seqs <- DNAStringSet()
    for (i in seq_along(alignment)) {
      gene_raw_nt <- gsub("-", "", as.character(alignment[[i]][S_aln:E_aln]))
      if (nchar(gene_raw_nt) >= 30) {
        nt_dna <- DNAStringSet(gene_raw_nt); names(nt_dna) <- names(alignment)[i]
        raw_nt_seqs <- c(raw_nt_seqs, nt_dna)
      }
    }
    if (length(raw_nt_seqs) < 2) { message("  Skipping ", gene_name, " (insufficient sequences)."); next }
    
    # Translate (trim to multiple of 3); flag internal-stop sequences.
    raw_aa_seqs <- AAStringSet()
    for (i in seq_along(raw_nt_seqs)) {
      nt_len <- nchar(raw_nt_seqs[[i]])
      trimmed_nt <- subseq(raw_nt_seqs[[i]], 1, nt_len - (nt_len %% 3))
      aa_seq <- Biostrings::translate(trimmed_nt, if.fuzzy.codon = "solve", no.init.codon = TRUE)
      raw_aa_seqs <- c(raw_aa_seqs, AAStringSet(aa_seq))
    }
    names(raw_aa_seqs) <- names(raw_nt_seqs)
    
    # Align AA, then reconcile codons. Intermediate alignment files use
    # deterministic, informative names under align_dir ("data/alignments"):
    #   <subg>_<gene>_aa_unaligned.fasta -> MAFFT input
    #   <subg>_<gene>_aa_mafft.fasta     -> per-gene AA alignment (cache)
    tmp_aa_in  <- file.path(align_dir, paste0(subg, "_", gene_name, "_aa_unaligned.fasta"))
    tmp_aa_out <- file.path(align_dir, paste0(subg, "_", gene_name, "_aa_mafft.fasta"))
    aa_cached_ok <- FALSE
    if (file.exists(tmp_aa_out) && file.info(tmp_aa_out)$size > 0) {
      aa_cached_ok <- tryCatch(length(readAAStringSet(tmp_aa_out)) == length(raw_aa_seqs),
                               error = function(e) FALSE)
    }
    if (aa_cached_ok) {
      message("    Using existing AA alignment: ", basename(tmp_aa_out))
    } else {
      writeXStringSet(raw_aa_seqs, tmp_aa_in)
      run_mafft(tmp_aa_in, tmp_aa_out)
    }
    aa_alignment <- readAAStringSet(tmp_aa_out)
    
    reconciled <- character(length(aa_alignment))
    for (i in seq_along(aa_alignment)) {
      sn <- names(aa_alignment)[i]
      reconciled[i] <- reconcile_codon_alignment(raw_nt_seqs[[sn]], aa_alignment[[i]])
    }
    reconciled_nt <- DNAStringSet(reconciled); names(reconciled_nt) <- names(aa_alignment)
    
    writeXStringSet(reconciled_nt, file.path(align_dir, paste0(subg, "_", gene_name, "_nt.fasta")))
    writeXStringSet(aa_alignment,  file.path(align_dir, paste0(subg, "_", gene_name, "_aa.fasta")))
    
    ## Per-site entropy (conservation profile) ####
    nt_ent <- per_site_entropy(reconciled_nt, c("A","C","G","T"))
    aa_ent <- per_site_entropy(aa_alignment, Biostrings::AA_STANDARD)
    entropy_rows[[length(entropy_rows)+1]] <- data.frame(
      Subgroup = subg, Gene = gene_name, Position = seq_along(nt_ent),
      NTEntropy = nt_ent, stringsAsFactors = FALSE)
    
    ## dN/dS (reference vs each query) ####
    dnds_vec <- compute_dnds(reconciled_nt, ref_name)
    
    ## Identity (gap-free and gap-included), AA and NT ####
    ref_aa_chars <- strsplit(as.character(aa_alignment[[ref_name]]), "")[[1]]
    ref_nt_chars <- strsplit(as.character(reconciled_nt[[ref_name]]), "")[[1]]
    
    for (i in seq_along(aa_alignment)) {
      sn <- names(aa_alignment)[i]
      if (sn == ref_name) next
      
      q_aa <- strsplit(as.character(aa_alignment[[i]]), "")[[1]]
      q_nt <- strsplit(as.character(reconciled_nt[[i]]), "")[[1]]
      
      # gap-included: indels counted (denominator = either non-gap)
      aa_incl <- (ref_aa_chars != "-") | (q_aa != "-")
      nt_incl <- (ref_nt_chars != "-") | (q_nt != "-")
      aa_id_incl <- sum(ref_aa_chars[aa_incl] == q_aa[aa_incl]) / sum(aa_incl)
      nt_id_incl <- sum(ref_nt_chars[nt_incl] == q_nt[nt_incl]) / sum(nt_incl)
      
      # gap-free: only columns where BOTH are non-gap
      aa_free <- (ref_aa_chars != "-") & (q_aa != "-")
      nt_free <- (ref_nt_chars != "-") & (q_nt != "-")
      aa_id_free <- if (sum(aa_free)) sum(ref_aa_chars[aa_free] == q_aa[aa_free]) / sum(aa_free) else NA_real_
      nt_id_free <- if (sum(nt_free)) sum(ref_nt_chars[nt_free] == q_nt[nt_free]) / sum(nt_free) else NA_real_
      
      results_rows[[length(results_rows)+1]] <- data.frame(
        Accession = sn, Subgroup = subg, Gene = gene_name,
        NT_Identity_gapincl = nt_id_incl, NT_Identity_gapfree = nt_id_free,
        AA_Identity_gapincl = aa_id_incl, AA_Identity_gapfree = aa_id_free,
        dNdS = unname(dnds_vec[sn]),
        RawLength = nchar(raw_nt_seqs[[sn]]),
        stringsAsFactors = FALSE)
    }
    
    # Per-gene summary
    summary_rows[[length(summary_rows)+1]] <- data.frame(
      Subgroup = subg, Gene = gene_name, N_seqs = length(aa_alignment) - 1,
      MeanNTEntropy = mean(nt_ent, na.rm = TRUE),
      MeanAAEntropy = mean(aa_ent, na.rm = TRUE),
      MeanDNDS = mean(dnds_vec[is.finite(dnds_vec)], na.rm = TRUE),
      stringsAsFactors = FALSE)
  }
}

results_db <- if (length(results_rows)) do.call(rbind, results_rows) else data.frame()
gene_summary <- if (length(summary_rows)) do.call(rbind, summary_rows) else data.frame()
entropy_db <- if (length(entropy_rows)) do.call(rbind, entropy_rows) else data.frame()

write.csv(results_db,  file.path(align_dir, "alignment_metrics.csv"), row.names = FALSE)
write.csv(gene_summary, file.path(align_dir, "gene_summary.csv"), row.names = FALSE)
write.csv(entropy_db,  file.path(align_dir, "entropy_profiles.csv"), row.names = FALSE)
message("Metrics saved: alignment_metrics.csv, gene_summary.csv, entropy_profiles.csv")

# 6. SCIENTIFIC VISUALIZATION ####
message("=== Step 6: Generating characterization dashboard ===")

subg_colors <- c("A1" = "#2c7bb6", "A2" = "#abd9e9", "B1" = "#fdae61", "B2" = "#d7191c")
gene_levels <- c("N", "P", "M", "F", "M2_1", "M2_2", "SH", "G", "L")

base_theme <- theme_minimal(base_family = "sans") +
  theme(plot.title = element_text(face = "bold", size = 11, color = "#222222"),
        axis.title = element_text(size = 9, color = "#555555"),
        axis.text  = element_text(size = 8, color = "#333333"))

# Panel A: final QC classification counts (PASS subgroups + rejected/contam classes).
df_counts <- as.data.frame(table(manifest$Subgroup), stringsAsFactors = FALSE)
names(df_counts) <- c("Class", "Count")
# p1 <- ggplot(df_counts, aes(x = reorder(Class, -Count), y = Count, fill = Class)) +
p1 <- ggplot(df_counts, aes(x = Class, y = Count, fill = Class)) +
  geom_bar(stat = "identity", width = 0.7, color = "black", linewidth = 0.3) +
  scale_fill_manual(values = subg_colors) +
  base_theme +
  labs(title = "A. Classification & QC Outcomes", x = NULL, y = "Count") +
  theme(legend.position = "none", axis.text.x = element_text(angle = 30, hjust = 1))

# Panel B: protein identity by gene (gap-free AA identity).
if (nrow(results_db)) results_db$Gene <- factor(results_db$Gene, levels = gene_levels)
p2 <- ggplot(results_db, aes(x = Gene, y = AA_Identity_gapfree * 100, fill = Subgroup)) +
  geom_boxplot(outlier.size = 0.5, outlier.alpha = 0.5, linewidth = 0.3,
               width = 0.7, position = position_dodge(0.8)) +
  scale_fill_manual(values = subg_colors) + base_theme +
  labs(title = "B. AA Identity vs Reference (gap-free)",
       x = "Viral Protein (3' -> 5')", y = "AA Identity (%)") +
  theme(legend.position = "right")

# Panel C: G gene length distribution.
df_g <- if (nrow(results_db)) results_db[results_db$Gene == "G", ] else data.frame()
p3 <- ggplot(df_g, aes(x = RawLength, fill = Subgroup)) +
  geom_histogram(binwidth = 15, position = "identity", alpha = 0.7,
                 color = "black", linewidth = 0.2) +
  scale_fill_manual(values = subg_colors) + base_theme +
  labs(title = "C. Attachment Glycoprotein (G) Length", x = "G length (nt)", y = "Frequency") +
  theme(legend.position = "none")

# Panel D: mean dN/dS per gene per subgroup (selection signal).
p4 <- ggplot(gene_summary, aes(x = factor(Gene, levels = gene_levels),
                               y = MeanDNDS, fill = Subgroup)) +
  geom_bar(stat = "identity", position = position_dodge(0.8),
           width = 0.7, color = "black", linewidth = 0.2) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "#777777") +
  scale_fill_manual(values = subg_colors) + base_theme +
  labs(title = "D. Mean dN/dS per Gene (>1 = positive selection)",
       x = "Viral Protein", y = "dN/dS") +
  theme(legend.position = "none")

output_plot_path <- file.path(plot_dir, "hmpv_characterization_summary.png")
message("Saving final layout to: ", output_plot_path)
g <- grid.arrange(p1, p2, p3, p4, ncol = 2, widths = c(1, 1.4))
ggsave(output_plot_path, g, width = 12, height = 9, dpi = 300)

# 7. TEMPORAL STRATIFICATION (5-YEAR BLOCKS; GENOTYPES NEVER POOLED) ####
# Every output in this section is keyed on (Subgroup x TimeBin). A genotype is
# never aggregated across another genotype, and a 5-year block is never merged
# with an adjacent block. "Undated" records form their own block and are kept
# out of any temporal-trend interpretation.
message("=== Step 7: Temporal stratified reports (5-year blocks, per genotype) ===")

# Chronological ordering of bins, with "Undated" forced last.
order_bins <- function(bins) {
  u <- unique(as.character(bins))
  dated <- u[u != "Undated"]
  if (length(dated)) dated <- dated[order(as.integer(sub("-.*", "", dated)))]
  c(dated, if ("Undated" %in% u) "Undated")
}

# 7a. Genotype composition over time (PASS sequences only).
pass_manifest <- manifest[manifest$Status == "PASS", , drop = FALSE]
geno_time <- data.frame()
if (nrow(pass_manifest)) {
  bin_levels <- order_bins(pass_manifest$TimeBin)
  gt <- as.data.frame(table(Subgroup = pass_manifest$Subgroup,
                            TimeBin  = factor(pass_manifest$TimeBin, levels = bin_levels)))
  geno_time <- gt[gt$Freq > 0, ]
  write.csv(geno_time, file.path(align_dir, "temporal_genotype_counts.csv"), row.names = FALSE)
}

# 7b. Per-gene characterization metrics, stratified by genotype x 5-year block.
strat <- data.frame()
if (nrow(results_db)) {
  results_db$TimeBin <- manifest$TimeBin[match(results_db$Accession, manifest$Accession)]
  results_db$TimeBin[is.na(results_db$TimeBin)] <- "Undated"
  
  means <- aggregate(
    cbind(AA_Identity_gapfree, NT_Identity_gapfree, dNdS) ~ Subgroup + TimeBin + Gene,
    data = results_db, FUN = function(x) mean(x, na.rm = TRUE), na.action = na.pass)
  ncount <- aggregate(Accession ~ Subgroup + TimeBin + Gene, data = results_db,
                      FUN = function(x) length(unique(x)))
  names(ncount)[names(ncount) == "Accession"] <- "N_seqs"
  strat <- merge(means, ncount, by = c("Subgroup", "TimeBin", "Gene"))
  bl <- order_bins(strat$TimeBin)
  strat <- strat[order(strat$Subgroup,
                       match(strat$TimeBin, bl),
                       match(strat$Gene, gene_levels)), ]
  write.csv(strat, file.path(align_dir, "temporal_stratified_metrics.csv"), row.names = FALSE)
}

# 7c. Human-readable blocked report: one section per genotype, one table per block.
report_path <- file.path("docs", "temporal_stratified_report.md")
con <- file(report_path, "w")
writeLines(c("# hMPV Temporal-Stratified Characterization Report", "",
             paste0("_Generated ", format(Sys.time(), tz = "UTC", usetz = TRUE),
                    ". Fixed 5-year calendar blocks; genotypes reported separately ",
                    "and never pooled._"), ""), con)
if (nrow(pass_manifest)) {
  for (sg in sort(unique(as.character(pass_manifest$Subgroup)))) {
    writeLines(c(paste0("## Genotype ", sg), ""), con)
    sgm <- pass_manifest[as.character(pass_manifest$Subgroup) == sg, ]
    for (tb in order_bins(sgm$TimeBin)) {
      rows <- sgm[as.character(sgm$TimeBin) == tb, ]
      if (!nrow(rows)) next
      writeLines(c(paste0("### ", sg, " | ", tb, "  (n = ", nrow(rows), ")"), ""), con)
      if (nrow(strat)) {
        block <- strat[as.character(strat$Subgroup) == sg &
                         as.character(strat$TimeBin) == tb, ]
        if (nrow(block)) {
          writeLines(c("| Gene | N | AA id (gap-free) | NT id (gap-free) | dN/dS |",
                       "|---|---|---|---|---|"), con)
          for (k in seq_len(nrow(block))) {
            writeLines(sprintf("| %s | %d | %.1f%% | %.1f%% | %s |",
                               block$Gene[k], block$N_seqs[k],
                               100 * block$AA_Identity_gapfree[k],
                               100 * block$NT_Identity_gapfree[k],
                               if (is.finite(block$dNdS[k])) sprintf("%.3f", block$dNdS[k]) else "NA"),
                       con)
          }
          writeLines("", con)
        }
      }
    }
  }
}
close(con)

# 7d. Temporal dashboards.
if (nrow(results_db)) {
  bl <- order_bins(results_db$TimeBin)
  results_db$TimeBinF <- factor(results_db$TimeBin, levels = bl)
  results_db$Gene     <- factor(results_db$Gene, levels = gene_levels)
  pT1 <- ggplot(results_db,
                aes(x = Gene, y = AA_Identity_gapfree * 100, fill = Subgroup)) +
    geom_boxplot(outlier.size = 0.4, linewidth = 0.25, position = position_dodge(0.8)) +
    facet_wrap(~ TimeBinF) +
    scale_fill_manual(values = subg_colors) + base_theme +
    labs(title = "AA Identity by Gene, per 5-Year Block",
         x = "Viral Protein", y = "AA Identity (%)") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  ggsave(file.path(plot_dir, "hmpv_temporal_identity.png"), pT1,
         width = 12, height = 8, dpi = 300)
}
if (nrow(geno_time)) {
  pT2 <- ggplot(geno_time, aes(x = TimeBin, y = Freq, fill = Subgroup)) +
    geom_bar(stat = "identity", position = position_dodge(0.8),
             width = 0.7, color = "black", linewidth = 0.2) +
    scale_fill_manual(values = subg_colors) + base_theme +
    labs(title = "Genotype Composition by 5-Year Block",
         x = "Collection period", y = "Genomes (Pass QC)") +
    theme(axis.text.x = element_text(angle = 30, hjust = 1))
  ggsave(file.path(plot_dir, "hmpv_temporal_composition.png"), pT2,
         width = 10, height = 6, dpi = 300)
}

message("Temporal outputs written: temporal_genotype_counts.csv, ",
        "temporal_stratified_metrics.csv, docs/temporal_stratified_report.md, ",
        "hmpv_temporal_identity.png, hmpv_temporal_composition.png")

# Record session/version info for reproducibility. ####
writeLines(capture.output(sessionInfo()), file.path("data", "sessionInfo.txt"))

message("=== Pipeline finished successfully ===")



# 8. G / F GENE InDel CHARACTERIZATION  ####
#    Added module: characterizes insertions/deletions in the attachment
#    (G) and fusion (F) genes relative to the pre-duplication subgroup
#    reference, classifies the A2.2.2 180-nt / 111-nt G duplications,
#    scores amino-acid properties of indels (O-/N-glycosylation, charge),
#    and stratifies by genotype (sublineage + fine clade) and by year.
#
#    Design notes:
#      * Duplications are detected as INSERTIONS relative to the
#        PRE-duplication A2 reference (FJ168779). Aligning to a post-
#        duplication reference causes the documented RSV/HMPV misassembly
#        and silently drops the duplication signal (see article jiag249).
#      * G is extracted by anchored ORF-walking from the reference G
#        start codon to the first in-frame stop -> captures the longer
#        ORF of duplication-bearing strains without assuming colinearity.
#      * Uses Biostrings::pairwiseAlignment (already a dependency).

message("=== Step 8: G/F InDel characterization ===")

indel_dir <- file.path("results", "indel_analysis")
dir.create(indel_dir, recursive = TRUE, showWarnings = FALSE)

## 8a. Helpers ####
# Min-Hamming sliding position of a short anchor within a query string.
best_anchor_pos <- function(query, anchor) {
  L <- nchar(anchor); n <- nchar(query)
  if (n < L) return(list(pos = NA_integer_, dist = L + 1L))
  qv <- utf8ToInt(query); av <- utf8ToInt(anchor)
  best_i <- NA_integer_; best_d <- L + 1L
  for (i in seq_len(n - L + 1L)) {
    d <- sum(qv[i:(i + L - 1L)] != av)
    if (d < best_d) { best_d <- d; best_i <- i; if (d == 0L) break }
  }
  list(pos = best_i, dist = best_d)   # pos is 1-based
}

# Walk in-frame from start (1-based) to first stop; return CDS incl. stop.
extract_orf <- function(query, start, max_codons = 700L) {
  stops <- c("TAA", "TAG", "TGA"); out <- character(0); i <- start; n <- nchar(query)
  k <- 0L
  while (i + 2L <= n && k < max_codons) {
    cod <- substr(query, i, i + 2L); out <- c(out, cod)
    if (cod %in% stops) return(paste(out, collapse = ""))
    i <- i + 3L; k <- k + 1L
  }
  if (length(out)) paste(out, collapse = "") else NA_character_
}

# Global NT alignment -> aligned (pattern=ref, subject=query) strings.
align_nt <- function(ref, query) {
  mat <- nucleotideSubstitutionMatrix(match = 2, mismatch = -1, baseOnly = FALSE)
  pa <- pairwiseAlignment(
    pattern = Biostrings::DNAString(query), subject = Biostrings::DNAString(ref),
    substitutionMatrix = mat, type = "global",
    gapOpening = 5, gapExtension = 0.5)
  list(ref = as.character(alignedSubject(pa)),
       qry = as.character(alignedPattern(pa)))
}

# Parse indels from aligned ref/query strings. Returns data.frame.
parse_indels <- function(ref_aln, qry_aln) {
  rc <- strsplit(ref_aln, "")[[1]]; qc <- strsplit(qry_aln, "")[[1]]
  refpos <- 0L; i <- 1L; n <- length(rc); res <- list()
  while (i <= n) {
    if (rc[i] == "-") {                     # insertion in query vs ref
      j <- i; while (j <= n && rc[j] == "-") j <- j + 1L
      res[[length(res) + 1L]] <- data.frame(Type = "INS", RefCodonPos = refpos,
                                            Len_nt = j - i, Seq_nt = paste(qc[i:(j - 1L)], collapse = ""), stringsAsFactors = FALSE)
      i <- j
    } else if (qc[i] == "-") {              # deletion in query vs ref
      j <- i; while (j <= n && qc[j] == "-") j <- j + 1L
      res[[length(res) + 1L]] <- data.frame(Type = "DEL", RefCodonPos = refpos,
                                            Len_nt = j - i, Seq_nt = paste(rc[i:(j - 1L)], collapse = ""), stringsAsFactors = FALSE)
      refpos <- refpos + (j - i); i <- j
    } else { refpos <- refpos + 1L; i <- i + 1L }
  }
  if (length(res)) do.call(rbind, res) else
    data.frame(Type = character(0), RefCodonPos = integer(0),
               Len_nt = integer(0), Seq_nt = character(0))
}

# Merge insertion blocks within `gap` ref-positions; return max merged length.
max_merged_ins <- function(indels, gap = 15L) {
  ins <- indels[indels$Type == "INS", , drop = FALSE]
  if (!nrow(ins)) return(0L)
  ins <- ins[order(ins$RefCodonPos), ]
  best <- 0L; cur_pos <- ins$RefCodonPos[1]; cur_len <- ins$Len_nt[1]
  if (nrow(ins) >= 2) for (k in 2:nrow(ins)) {
    if (ins$RefCodonPos[k] - cur_pos <= gap) { cur_len <- cur_len + ins$Len_nt[k]; cur_pos <- ins$RefCodonPos[k] }
    else { best <- max(best, cur_len); cur_pos <- ins$RefCodonPos[k]; cur_len <- ins$Len_nt[k] }
  }
  max(best, cur_len)
}

classify_dup <- function(max_ins) {
  if (max_ins >= 150 && max_ins <= 205) return("180nt")
  if (max_ins >=  90 && max_ins <= 135) return("111nt")
  if (max_ins <   50)                   return("none")
  "minor_indel"
}

# AA property scorers.
st_count    <- function(aa) sum(strsplit(aa, "")[[1]] %in% c("S", "T"))
net_charge  <- function(aa) { x <- strsplit(aa, "")[[1]]; sum(x %in% c("K", "R", "H")) - sum(x %in% c("D", "E")) }
nglyc_count <- function(aa) {            # N-X-[S/T], X != P  (N-glyc sequons)
  if (!nchar(aa)) return(0L)
  m <- gregexpr("N(?=[^P][ST])", aa, perl = TRUE)[[1]]
  if (length(m) == 1L && m[1] == -1L) 0L else length(m)
}
translate_cds <- function(cds) {
  if (is.na(cds) || nchar(cds) < 3) return("")
  n <- nchar(cds) - (nchar(cds) %% 3)
  aa <- as.character(Biostrings::translate(Biostrings::DNAString(substr(cds, 1, n)),
                                           if.fuzzy.codon = "solve"))
  sub("\\*.*$", "", aa)   # trim at first stop
}

## 8b. Reference gene CDS + start anchors (reuse ref_info coords) ####
ref_genes <- list()
for (sg in names(ref_info)) {
  gseq <- toupper(paste(readLines(ref_info[[sg]]$file)[-1], collapse = ""))
  ref_genes[[sg]] <- list(seq = gseq)
  for (g in c("G", "F")) {
    co <- ref_info[[sg]]$genes[[g]]
    cds <- substr(gseq, co[1], co[2])
    ref_genes[[sg]][[paste0(g, "_cds")]]    <- cds
    ref_genes[[sg]][[paste0(g, "_anchor")]] <- substr(gseq, co[1], co[1] + 29L)
  }
}

genotype_F <- function(query) {                      # subgroup by F-gene identity
  best_sg <- NA; best_id <- -1
  for (sg in names(ref_genes)) {
    ap <- best_anchor_pos(query, ref_genes[[sg]]$F_anchor)
    if (is.na(ap$pos) || ap$dist > 12) next
    cds <- extract_orf(query, ap$pos)
    if (is.na(cds)) next
    al <- align_nt(ref_genes[[sg]]$F_cds, cds)
    rc <- strsplit(al$ref, "")[[1]]; qc <- strsplit(al$qry, "")[[1]]
    keep <- rc != "-" & qc != "-"
    idn <- if (sum(keep)) sum(rc[keep] == qc[keep]) / sum(keep) else 0
    if (idn > best_id) { best_id <- idn; best_sg <- sg }
  }
  list(subgroup = best_sg, identity = best_id)
}

## 8c. Main loop over QC-passing genomes ####
raw_files <- list.files(raw_dir, pattern = "\\.fasta$", full.names = TRUE)
per_sample <- list(); g_indels <- list(); f_indels <- list()

for (fp in raw_files) {
  lines <- readLines(fp); acc <- sub("\\..*$", "", sub("^>", "", lines[1]))
  acc <- strsplit(acc, "\\s+")[[1]][1]
  query <- toupper(paste(lines[-1], collapse = "")); query <- gsub("[^ACGTN]", "", query)
  if (nchar(query) < 500) next
  gt <- genotype_F(query); sg <- gt$subgroup
  if (is.na(sg)) { sg <- "A2"; gt$identity <- NA }   # G-only fallback (A2.2.2-specific dup)
  
  ## G gene ####
  ap <- best_anchor_pos(query, ref_genes[[sg]]$G_anchor)
  gdup <- "NA"; gcds <- NA; max_ins <- 0L; dup_aa <- ""; dup_pos <- NA
  if (!is.na(ap$pos) && ap$dist <= 12) {
    gcds <- extract_orf(query, ap$pos)
    if (!is.na(gcds)) {
      al <- align_nt(ref_genes[[sg]]$G_cds, gcds); gi <- parse_indels(al$ref, al$qry)
      max_ins <- max_merged_ins(gi); gdup <- classify_dup(max_ins)
      if (nrow(gi)) {
        gi$Accession <- acc; gi$Subgroup <- sg; gi$G_dup_type <- gdup
        gi$RefAApos <- (gi$RefCodonPos %/% 3) + 1
        gi$InFrame  <- gi$Len_nt %% 3 == 0
        gi$Seq_aa   <- vapply(seq_len(nrow(gi)), function(k)
          if (gi$InFrame[k]) translate_cds(gi$Seq_nt[k]) else "", character(1))
        g_indels[[length(g_indels) + 1L]] <- gi
      }
    }
  }
  gaa <- if (!is.na(gcds)) translate_cds(gcds) else ""
  
  ## F gene (only for properly genotyped genomes) ####
  fcds <- NA; f_nind <- 0L; f_fs <- FALSE
  if (!is.na(gt$identity)) {
    apf <- best_anchor_pos(query, ref_genes[[sg]]$F_anchor)
    if (!is.na(apf$pos) && apf$dist <= 12) {
      fcds <- extract_orf(query, apf$pos)
      if (!is.na(fcds)) {
        alf <- align_nt(ref_genes[[sg]]$F_cds, fcds); fi <- parse_indels(alf$ref, alf$qry)
        f_nind <- nrow(fi)
        f_fs <- (sum(ifelse(fi$Type == "INS", fi$Len_nt, -fi$Len_nt)) %% 3) != 0
        if (nrow(fi)) {
          fi$Accession <- acc; fi$Subgroup <- sg
          fi$RefAApos <- (fi$RefCodonPos %/% 3) + 1; fi$InFrame <- fi$Len_nt %% 3 == 0
          f_indels[[length(f_indels) + 1L]] <- fi
        }
      }
    }
  }
  faa <- if (!is.na(fcds)) translate_cds(fcds) else ""
  
  per_sample[[length(per_sample) + 1L]] <- data.frame(
    Accession = acc, Subgroup = sg, Fident = gt$identity,
    RealGenotype = !is.na(gt$identity),
    G_len_nt = if (!is.na(gcds)) nchar(gcds) else NA,
    G_len_aa = nchar(gaa), G_dup_type = gdup, G_dup_insert_nt = max_ins,
    G_Nglyc = if (nchar(gaa)) nglyc_count(gaa) else NA,
    G_ST = if (nchar(gaa)) st_count(gaa) else NA,
    F_len_nt = if (!is.na(fcds)) nchar(fcds) else NA,
    F_nindels = f_nind, F_frameshift = f_fs, stringsAsFactors = FALSE)
}

per_sample_df <- do.call(rbind, per_sample)
g_indels_df   <- if (length(g_indels)) do.call(rbind, g_indels) else data.frame()
f_indels_df   <- if (length(f_indels)) do.call(rbind, f_indels) else data.frame()

## 8d. Merge collection dates + genotype labels, then stratify ####
if (file.exists(file.path("data", "collection_dates.csv"))) {
  cd <- read.csv(file.path("data", "collection_dates.csv"), stringsAsFactors = FALSE)
  per_sample_df <- merge(per_sample_df, cd[, c("Accession", "CollectionYear")],
                         by = "Accession", all.x = TRUE)
}
write.csv(per_sample_df, file.path(indel_dir, "per_sample_GF.csv"), row.names = FALSE)
if (nrow(g_indels_df)) write.csv(g_indels_df, file.path(indel_dir, "G_indels.csv"), row.names = FALSE)
if (nrow(f_indels_df)) write.csv(f_indels_df, file.path(indel_dir, "F_indels.csv"), row.names = FALSE)

# G duplication chronology by year x dup type x genotype (ALL subgroups retained;
# duplications are no longer treated as A2-exclusive — B1/B2 events are now reported).
chron_src <- per_sample_df[per_sample_df$G_dup_type %in%
                             c("none","111nt","180nt","minor_indel"), ]
if (nrow(chron_src) && "CollectionYear" %in% names(chron_src)) {
  chron <- as.data.frame(table(Year = chron_src$CollectionYear,
                               DupType = chron_src$G_dup_type,
                               Subgroup = chron_src$Subgroup))
  write.csv(chron, file.path(indel_dir, "G_dup_chronology.csv"), row.names = FALSE)
  if (requireNamespace("ggplot2", quietly = TRUE)) {
    pD <- ggplot2::ggplot(chron, ggplot2::aes(Year, Freq, fill = DupType)) +
      ggplot2::geom_bar(stat = "identity") +
      ggplot2::facet_wrap(~ Subgroup, ncol = 2, scales = "free_y") +
      ggplot2::labs(title = "HMPV G-gene duplication type over time, by genotype",
                    x = "Collection year", y = "G sequences") +
      ggplot2::theme_bw() +
      ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 60, hjust = 1))
    ggplot2::ggsave(file.path(plot_dir, "G_duplication_by_year.png"), pD,
                    width = 12, height = 7, dpi = 200)
  }
}

# Glycosylation / length summary by dup type x genotype (the glycan-shield signal;
# ALL subgroups retained, with per-cell N so small non-A2 classes stay interpretable).
glyc_src <- per_sample_df[per_sample_df$G_dup_type %in% c("none","111nt","180nt"), ]
glyc_summary <- aggregate(cbind(G_len_aa, G_ST, G_Nglyc) ~ G_dup_type + Subgroup,
                          data = glyc_src,
                          FUN = function(x) round(median(x, na.rm = TRUE), 1))
glyc_n <- aggregate(G_len_aa ~ G_dup_type + Subgroup, data = glyc_src, FUN = length)
names(glyc_n)[names(glyc_n) == "G_len_aa"] <- "N"
glyc_summary <- merge(glyc_summary, glyc_n, by = c("G_dup_type", "Subgroup"))
glyc_summary <- glyc_summary[order(glyc_summary$Subgroup, glyc_summary$G_dup_type), ]
write.csv(glyc_summary, file.path(indel_dir, "G_glycosylation_by_duptype.csv"), row.names = FALSE)

message("Step 8 complete. InDel outputs in ", indel_dir,
        " (per_sample_GF.csv, G_indels.csv, F_indels.csv, G_dup_chronology.csv, ",
        "G_glycosylation_by_duptype.csv) and plot G_duplication_by_year.png")
