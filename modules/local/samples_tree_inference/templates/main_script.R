#!/usr/bin/env Rscript
# --------------------------------------------------
# SAMPLE_TREE template
# Reconstruct a sample tree from the CCF table of a CTree object and plot it
# next to the CCF table (rows in the same order as the leaves), with driver /
# clonal annotation tracks on top of the clusters.
#
# Nextflow fills in the dollar variables in "Inputs from Nextflow".
# The R code never uses the dollar operator (it uses [[ ]] instead), because
# Nextflow would try to fill those in too.
#
# Options via task.ext.args (a Groovy map), e.g.
#   ext.args = [method: "average", use_germline: true]
# --------------------------------------------------

suppressPackageStartupMessages({
  library(ape)
  library(dplyr)
  library(tibble)
  library(ggplot2)
  library(ggtree)
  library(aplot)
})

# --------------------------------------------------
# Inputs from Nextflow
# --------------------------------------------------

parse_args = function(x) {
  x = gsub("\\\\[","",x)
  x = gsub("\\\\]","",x)
  # giving errors when we have lists like c(xxx, xxx) since it will separate it
  # args_list = unlist(strsplit(x, ', ')[[1]])
  args_list = unlist(strsplit(x, ", (?=[^)]*(?:\\\\(|\$))", perl=TRUE))
  args_vals = lapply(args_list, function(x) {
    x_splt = strsplit(x, split=":")[[1]]
    c(x_splt[1],  paste(x_splt[2:length(x_splt)], collapse=":"))
  })
  
  # Ensure the option vectors are length 2 (key/ value) to catch empty ones
  args_vals = lapply(args_vals, function(z){ length(z) = 2; z})
  
  parsed_args = structure(lapply(args_vals, function(x) x[2]), names = lapply(args_vals, function(x) x[1]))
  parsed_args[! is.na(parsed_args)]
}

# Defaults, overridden by task.ext.args
opt = list(
  prefix       = ifelse('$task.ext.prefix' == 'null', '$meta.id', '$task.ext.prefix')
)
args_opt = parse_args('$task.ext.args')
for ( ao in names(args_opt)) opt[[ao]] = args_opt[[ao]]

ctree_file   <- '$ctree_obj'
sample       <- '$meta.id'
outprefix    <- opt[["prefix"]]
method       <- opt[["clustering_method"]]
use_germline <- as.logical(opt[["use_germline"]])

has_viber     <- grepl("VIBER",     ctree_file)
has_pyclonevi <- grepl("pyclonevi", ctree_file)
# --------------------------------------------------
# Plot helpers
# --------------------------------------------------

plot_tree <- function(tree, description, sample, with_labels = FALSE) {
  tree_labels <- tree[["tip.label"]]
  
  # group = last two "_"-separated elements, e.g. "SPN07_SPN07_1.1" -> "SPN07_1.1"
  group <- sapply(
    strsplit(tree_labels, "_"),
    function(x) paste(tail(x, 2), collapse = "_")
  )
  
  tip_data <- data.frame(label = tree_labels, group = group) %>%
    dplyr::mutate(label_short = sub("^[^_]+_[^_]+_", "", label))
  
  pl_tree <- ggtree::ggtree(tree) %<+% tip_data
  
  if (with_labels) {
    pl_tree <- pl_tree +
      ggtree::geom_tiplab(
        aes(label = group, fill = group),
        geom = "label",
        size = 3,
        align = FALSE,
        offset = -0.02,
        label.size = 0.2,
        color = "black"
      ) +
      ggtree::hexpand(0.15)
  } else {
    pl_tree <- pl_tree +
      ggtree::geom_tippoint(aes(color = group), size = 3)
  }
  
  pl_tree +
    ggtitle(label = sample, subtitle = description) +
    theme(legend.position = "none")
}

# CCF heatmap: one row per tree leaf (y = tip label), one column per cluster.
# The y values must match the tree tip labels so aplot can align the rows.
plot_ccf_heatmap <- function(ccf_final) {
  ccf_long <- data.frame(
    cluster = rep(rownames(ccf_final), times = ncol(ccf_final)),
    label   = rep(colnames(ccf_final), each = nrow(ccf_final)),
    ccf     = as.vector(as.matrix(ccf_final))
  ) %>%
    dplyr::mutate(
      cluster    = factor(cluster, levels = rownames(ccf_final)),
      text_color = ifelse(ccf > 0.6, "white", "black")
    )
  
  ggplot(ccf_long, aes(x = cluster, y = label, fill = ccf)) +
    geom_tile(color = "white", linewidth = 0.5) +
    geom_text(aes(label = sprintf("%.2f", ccf), color = text_color), size = 2.5) +
    scale_color_identity() +
    scale_fill_distiller(palette = "Blues", na.value = "gainsboro",
                         direction = 1, name = "CCF") +
    theme_minimal() +
    theme(
      axis.title  = element_blank(),
      axis.text.y = element_blank(),   # leaf names are already on the tree
      panel.grid  = element_blank()
    )
}

# One row per cluster: is.driver (from the drivers table, with driver names)
# and is.clonal (from the CCF table, falling back to the drivers table).
build_cluster_annotation <- function(ctree_obj, clusters) {
  ccf_df  <- ctree_obj[[1]][["CCF"]]
  drivers <- ctree_obj[[1]][["drivers"]]
  
  annot <- data.frame(cluster = clusters, stringsAsFactors = FALSE)
  
  if ("is.clonal" %in% colnames(ccf_df)) {
    annot <- annot %>%
      dplyr::left_join(
        ccf_df %>% dplyr::distinct(cluster, is.clonal),
        by = "cluster"
      )
  } else {
    annot[["is.clonal"]] <- NA
  }
  
  if (!is.null(drivers) && nrow(drivers) > 0) {
    driver_info <- drivers %>%
      dplyr::group_by(cluster) %>%
      dplyr::summarise(
        driver_label     = paste(variantID, collapse = ", "),
        is.clonal.driver = any(is.clonal),
        .groups = "drop"
      )
  } else {
    driver_info <- data.frame(
      cluster = character(), driver_label = character(),
      is.clonal.driver = logical()
    )
  }
  
  annot %>%
    dplyr::left_join(driver_info, by = "cluster") %>%
    dplyr::mutate(
      is.driver = !is.na(driver_label),
      is.clonal = dplyr::coalesce(is.clonal, is.clonal.driver)
    ) %>%
    dplyr::select(cluster, is.driver, is.clonal, driver_label)
}

# Single annotation track (one tile per cluster), aligned on x with the heatmap
plot_cluster_annotation <- function(annot, var, track_label, true_color,
                                    show_driver_names = FALSE) {
  df <- annot %>%
    dplyr::mutate(
      cluster = factor(cluster, levels = annot[["cluster"]]),
      value   = factor(.data[[var]], levels = c(TRUE, FALSE)),
      track   = track_label
    )
  
  p <- ggplot(df, aes(x = cluster, y = track, fill = value)) +
    geom_tile(color = "white", linewidth = 0.5) +
    scale_fill_manual(
      values   = c("TRUE" = true_color, "FALSE" = "grey90"),
      labels   = c("TRUE" = "yes", "FALSE" = "no"),
      na.value = "grey70",
      name     = track_label,
      drop     = FALSE
    ) +
    scale_y_discrete(position = "right") +
    theme_void() +
    theme(axis.text.y.right = element_text(size = 9, hjust = 0))
  
  if (show_driver_names) {
    p <- p + geom_text(aes(label = driver_label), size = 2.2, na.rm = TRUE)
  }
  p
}

# --------------------------------------------------
# Read CTree object and extract CCF table
# --------------------------------------------------

ctree_obj <- readRDS(ctree_file)

ccf_table <- ctree_obj[[1]][["CCF"]] %>%
  dplyr::select(-dplyr::any_of(c("nMuts", "is.driver", "is.clonal", "variantID"))) %>%
  tibble::column_to_rownames("cluster")

n_samples <- ncol(ccf_table)
if (n_samples<=2){
  use_germline <- TRUE
}

if (use_germline) {
  germline <- rep(1, nrow(ccf_table))
  names(germline) <- rownames(ccf_table)
  ccf_final <- cbind(ccf_table, GL = germline)
} else {
  ccf_final <- ccf_table
}

# Outputs are optional in the module: skip samples that cannot form a tree
if (ncol(ccf_final) < 3) {
  message("Skipping ", sample, ": need at least 3 leaves to build a tree (got ",
          ncol(ccf_final), ")")
  quit(save = "no", status = 0)
}

# --------------------------------------------------
# Distance + hierarchical clustering
# --------------------------------------------------

ccf_dist <- dist(t(ccf_final), method = "euclidean")

tree_ccf <- hclust(ccf_dist, method = method) %>%
  ape::as.phylo()

# Root tree using germline
if (use_germline) {
  tree_ccf_rooted <- ape::root(
    tree_ccf,
    outgroup = "GL",
    resolve.root = TRUE
  )
} else {
  tree_ccf_rooted <- tree_ccf
}

tree_ccf_rooted <- compute.brlen(tree_ccf_rooted, method = "Grafen")

# --------------------------------------------------
# Plot: tree + CCF table aligned on the leaves
# --------------------------------------------------

pl_inferred <- plot_tree(
  tree        = tree_ccf_rooted,
  sample      = sample,
  description = paste0("Method ", method, if (use_germline) ", GL-rooted" else "not GL-rooted"),
  with_labels = TRUE
)
pl_ccf <- plot_ccf_heatmap(ccf_final)

cluster_annot <- build_cluster_annotation(ctree_obj, rownames(ccf_final))
pl_driver <- plot_cluster_annotation(cluster_annot, "is.driver", "Cluster wt driver",
                                     "forestgreen", show_driver_names = FALSE)
pl_clonal <- plot_cluster_annotation(cluster_annot, "is.clonal", "Clonal cluster",
                                     "darkorange")

# Each annotation track is as tall as one heatmap row.
# Heatmap rows follow the tree leaves; annotation columns follow the clusters.
track_h <- 1 / ncol(ccf_final)
pl_combined <- pl_ccf %>%
  aplot::insert_top(pl_clonal, height = track_h) %>%
  aplot::insert_top(pl_driver, height = track_h) %>%
  aplot::insert_left(pl_inferred, width = 0.6)

# --------------------------------------------------
# Save outputs
# --------------------------------------------------

n_tips    <- length(tree_ccf_rooted[["tip.label"]])
height_in <- max(4, 0.5 * (n_tips + 2) + 1.5)
width_in  <- max(8, 4 + 0.6 * nrow(ccf_final))

if (has_viber){
  saveRDS(tree_ccf_rooted, paste0(outprefix, "_VIBER_samples_tree.rds"))
  pdf(paste0(outprefix, "_VIBER_samples_tree.pdf"), width = width_in, height = height_in)
  print(pl_combined)
  invisible(dev.off())
} else if (has_pyclonevi){
  saveRDS(tree_ccf_rooted, paste0(outprefix, "_pyclonevi_samples_tree.rds"))
  pdf(paste0(outprefix, "_pyclonevi_samples_tree.pdf"), width = width_in, height = height_in)
  print(pl_combined)
  invisible(dev.off())
} else {
  message("No tool available.")
}



f = file("versions.yml","w")
ape_version = sessionInfo()\$otherPkgs\$ape\$Version
dplyr_version = sessionInfo()\$otherPkgs\$dplyr\$Version
tibble_version = sessionInfo()\$otherPkgs\$tibble\$Version
ggplot2_version = sessionInfo()\$otherPkgs\$ggplot2\$Version
ggtree_version = sessionInfo()\$otherPkgs\$ggtree\$Version
aplot_version = sessionInfo()\$otherPkgs\$aplot\$Version
writeLines(paste0('"', "$task.process", '"', ":"), f)
writeLines(paste("    ape:", ape_version), f)
writeLines(paste("    ggtree:", ggtree_version), f)
writeLines(paste("    aplot:", aplot_version), f)
writeLines(paste("    dplyr:", dplyr_version), f)
writeLines(paste("    tibble:", tibble_version), f)
writeLines(paste("    ggplot2:", ggplot2_version), f)
writeLines(paste("    ggtree:", ggtree_version), f)
close(f)

