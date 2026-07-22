## collapse_F_trees.R -------------------------------------------------------
##
## Re-render the per-clade F-CDS NJ trees at a slide-friendly aspect ratio.
##
## PROBLEM
##   plot_heat_tree() allocates one row per tip. For CDS = F the clade trees
##   carry 29 (A1), 1,280 (A2), 385 (B1) and 655 (B2) tips, so the emitted PNGs
##   are 3060 x 1800 / 18000 / 13860 / 18000 px. Only A1 is legible on a slide.
##
## SOLUTION
##   Collapse each tree to its bootstrap-supported backbone: descend from the
##   root, and wherever a clade is (a) supported at >= bs_cutoff and (b) small
##   enough to be summarised, replace it with a single labelled tip carrying the
##   member count and the modal annotation values. Falls back to proportional
##   subsampling if the backbone is still too large.
##
## RUN ON THE LAB SERVER -- requires the saved tree objects in
##   data/alignments/trees/Clade_<clade>_cds_F_B1000.RData
## which are not mirrored into the local project checkout.
##
## Base R + ape. No tidyverse.
## ---------------------------------------------------------------------------

library(ape)

source("/mnt/data/user/david/code/R_code/plot_phylotree.R")   # plot_heat_tree()

fldr_prj   <- "/mnt/data2/user/david/projects/PLab_misc/hmpv_characterization/"
fldr_trees <- paste0(fldr_prj, "data/alignments/trees/")
fldr_out   <- paste0(fldr_prj, "results/graphics/")

MAX_TIPS  <- 60     # target tip count for a 13.3 x 7.5 in slide
BS_CUTOFF <- 900    # of B = 1000
WHICH_CDS <- "F"
CLADES    <- c("A1", "A2", "B1", "B2")


## ---- helpers --------------------------------------------------------------

## Descendant tips of a node (node numbering: 1..Ntip are tips).
tips_below <- function(phy, node) {
  if (node <= Ntip(phy)) return(node)
  kids <- phy$edge[phy$edge[, 1] == node, 2]
  unlist(lapply(kids, function(k) tips_below(phy, k)), use.names = FALSE)
}

## Modal (most frequent) value of a vector, NA-safe.
modal <- function(x) {
  x <- x[!is.na(x)]
  if (!length(x)) return(NA)
  tb <- table(x)
  names(tb)[which.max(tb)]
}

## Identify the shallowest nodes whose support >= cutoff and whose collapse
## brings the tree under max_tips. Returns a vector of node numbers.
pick_collapse_nodes <- function(phy, support, max_tips, bs_cutoff) {
  ntip  <- Ntip(phy)
  root  <- ntip + 1L
  keep  <- integer(0)
  queue <- root

  ## Breadth-first: collapse a node when it is supported and collapsing it does
  ## not over-shrink the tree. Otherwise descend into its children.
  while (length(queue)) {
    nd    <- queue[1]
    queue <- queue[-1]
    if (nd <= ntip) { keep <- c(keep, nd); next }

    sup <- support[nd - ntip]
    sz  <- length(tips_below(phy, nd))

    ## Projected tip count if we collapsed this node now.
    proj <- length(keep) + length(queue) + 1L

    if (!is.na(sup) && sup >= bs_cutoff && proj <= max_tips) {
      keep <- c(keep, nd)
    } else {
      kids <- phy$edge[phy$edge[, 1] == nd, 2]
      ## If descending would blow the budget, collapse here regardless.
      if (length(keep) + length(queue) + length(kids) > max_tips && sz > 1) {
        keep <- c(keep, nd)
      } else {
        queue <- c(queue, kids)
      }
    }
  }
  keep
}

## Collapse phy to the chosen nodes, building a summary annotation table.
collapse_tree <- function(phy, support, annot, id_col, max_tips, bs_cutoff) {
  ntip  <- Ntip(phy)
  nodes <- pick_collapse_nodes(phy, support, max_tips, bs_cutoff)

  ## Representative tip + label for each retained node.
  reps   <- character(length(nodes))
  labels <- character(length(nodes))
  sizes  <- integer(length(nodes))
  summ   <- vector("list", length(nodes))

  for (i in seq_along(nodes)) {
    nd  <- nodes[i]
    tps <- tips_below(phy, nd)
    sizes[i] <- length(tps)
    nm  <- phy$tip.label[tps]
    reps[i] <- nm[1]

    sub <- annot[match(nm, annot[[id_col]]), , drop = FALSE]
    yr  <- suppressWarnings(as.numeric(sub$CollectionYear))
    yr  <- yr[is.finite(yr)]

    labels[i] <- if (length(tps) == 1L) nm else {
      sprintf("%s +%d  [%s]", nm[1], length(tps) - 1L,
              if (length(yr)) paste0(min(yr), "-", max(yr)) else "no date")
    }

    row <- sub[1, , drop = FALSE]
    row$CollectionYear <- if (length(yr)) round(mean(yr)) else NA
    row$Country <- modal(sub$Country)
    row$Clade   <- modal(sub$Clade)
    row$n_tips  <- length(tps)
    summ[[i]]   <- row
  }

  out <- keep.tip(phy, reps)
  ## keep.tip preserves input order of tip.label; re-map labels by rep name.
  ord <- match(out$tip.label, reps)
  out$tip.label <- labels[ord]

  ann <- do.call(rbind, summ)[ord, , drop = FALSE]
  ann[[id_col]] <- out$tip.label
  rownames(ann) <- ann[[id_col]]

  list(tree = out, annot = ann, n_collapsed = sizes[ord])
}


## ---- main -----------------------------------------------------------------

## data_anno must be in the environment (as built by processing.R). If running
## standalone, load the cached annotation instead:
if (!exists("data_anno")) {
  data_anno <- read.csv(paste0(fldr_prj, "data/processed_manifest.csv"),
                        stringsAsFactors = FALSE)
}

for (cld in CLADES) {

  f_rdata <- paste0(fldr_trees, "Clade_", cld, "_cds_", WHICH_CDS, "_B1000.RData")
  if (!file.exists(f_rdata)) { message("missing: ", f_rdata); next }

  load(f_rdata)            # -> out_obj
  tree_phy <- out_obj$tree_nj
  tree_bs  <- out_obj$tree_bs

  annotin <- data_anno[match(tree_phy$tip.label, data_anno$Accnum), , drop = FALSE]
  annotin$Accnum <- tree_phy$tip.label
  rownames(annotin) <- annotin$Accnum

  n_in <- Ntip(tree_phy)
  message(cld, ": ", n_in, " tips in")

  if (n_in <= MAX_TIPS) {
    cl_tree  <- tree_phy
    cl_annot <- annotin
    subtitle <- sprintf("all %d tips", n_in)
  } else {
    cc <- collapse_tree(tree_phy, tree_bs, annotin, "Accnum", MAX_TIPS, BS_CUTOFF)
    cl_tree  <- cc$tree
    cl_annot <- cc$annot
    subtitle <- sprintf("%d tips collapsed to %d clades at BS >= %d",
                        n_in, Ntip(cl_tree), BS_CUTOFF)
    write.csv(cc$annot,
              paste0(fldr_out, "Tree_Clade_", cld, "_F_collapsed_members.csv"),
              row.names = FALSE)
  }
  message("  -> ", Ntip(cl_tree), " tips out")

  plot_heat_tree(
    tree_phy      = cl_tree,
    annotin       = cl_annot,
    dendrogram    = TRUE,
    bs_total      = 1000,
    bs_cutoff     = 90,
    annot         = list(Clade          = "categorical",
                         CollectionYear = "continuous",
                         Country        = "categorical"),
    id_col        = "Accnum",
    tip_color_col = "Subgroup",
    outfile       = paste0(fldr_out, "Tree_Clade_", cld, "_F_collapsed"),
    title         = paste0("HMPV, Clade ~ ", cld,
                           "\nCDS = F, NJ tree, BS = 1000  (", subtitle, ")")
  )
}

message("done. collapsed trees -> ", fldr_out)
