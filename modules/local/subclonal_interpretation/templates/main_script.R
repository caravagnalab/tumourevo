#!/usr/bin/env Rscript
library(tidyverse)
library(ggplot2)
library(RColorBrewer)
args = commandArgs(trailingOnly=TRUE)
if (length(args) != 8L) stop("Expected patient ID, tools, mutation tables, signature results, fits, joint table, helper and output prefix")
patient_id = args[[1]]
mutation_tables = strsplit(args[[3]], " ", fixed=TRUE)[[1]]
results_sigprofiler = strsplit(args[[4]], " ", fixed=TRUE)[[1]]
fit_files = strsplit(args[[5]], " ", fixed=TRUE)[[1]]
joint_files = args[[6]]
source(args[[7]])
opt = list(prefix=args[[8]], tools=args[[2]], min_cluster_size=150L,
           min_cluster_frac=0.05, reliability_mode="warn")
if (!is.finite(opt$min_cluster_size) || opt$min_cluster_size < 1) stop("min-cluster-size must be positive")
if (!is.finite(opt$min_cluster_frac) || opt$min_cluster_frac <= 0 || opt$min_cluster_frac > 1) stop("min-cluster-frac must be in (0,1]")
if (!opt$reliability_mode %in% c("warn", "min", "mean")) stop("reliability-mode must be warn, min, or mean")


v3_tail_status <- function(labels) {
  labels <- labels[!is.na(labels) & nzchar(labels)]
  if (!length(labels)) return("unknown")
  if (all(labels == "Tail")) return("tail")
  if (all(labels != "Tail")) return("non_tail")
  "conflicting"
}

# Compare copy-number-adjusted mutations in the diploid VAF space of each fit.
infer_driver_tail <- function(ccf, purity, vaf_floor, fit, min_posterior) {
  vaf = ccf * purity / 2
  if (is.null(fit) || !is.finite(vaf) || !is.finite(vaf_floor) ||
      !is.finite(ccf) || ccf > 1 || vaf < vaf_floor || vaf <= 0 || vaf >= 1)
    return(NA_character_)
  if (!all(c("Tail", names(fit$a)) %in% names(fit$pi)) ||
      !is.finite(fit$scale) || fit$scale <= 0 ||
      !is.finite(fit$shape) || fit$shape <= 0)
    return(NA_character_)

  beta = dbeta(vaf, fit$a, fit$b, log=TRUE) + log(fit$pi[names(fit$a)])
  tail = if (vaf >= fit$scale) {
    log(fit$pi[["Tail"]]) + log(fit$shape / fit$scale) -
      (fit$shape + 1) * log(vaf / fit$scale)
  } else {
    -Inf
  }
  weights = c(tail, beta)
  if (!is.finite(max(weights))) return(NA_character_)
  weights = exp(weights - max(weights))
  p_tail = weights[1] / sum(weights)
  if (p_tail >= min_posterior) return("Tail")
  if (1 - p_tail >= min_posterior) return("Beta")
  NA_character_
}

# For missing multiplicity, test each copy count up to the larger allele’s
# copy number against its maximum VAF (CCF = 1).
infer_driver_label <- function(ccf, ccf_cnaqc, purity, karyotype, cn, nv, dp,
                               multiplicity, multiplicity_missing, vaf_floor,
                               fit, min_posterior, multiplicity_alpha) {
  copies = multiplicity
  estimates = ccf
  if (multiplicity_missing && is.na(ccf_cnaqc)) {
    alleles = suppressWarnings(as.numeric(strsplit(karyotype, ":", fixed=TRUE)[[1]]))
    if (length(alleles) != 2L || any(!is.finite(alleles) | alleles < 0 |
                                    alleles != floor(alleles)) || max(alleles) < 1 ||
        !is.finite(dp) || dp <= 0 || nv > dp || !is.finite(ccf) ||
        !is.finite(purity) || purity <= 0 || purity > 1)
      return(list(label=NA_character_, multiplicities="", copy_labels=""))
    copies = seq_len(max(alleles))
    max_vaf = purity * copies / (purity * cn + 2 * (1 - purity))
    supported = pbinom(nv - 1, dp, max_vaf, lower.tail=FALSE) >= multiplicity_alpha
    copies = copies[supported]
    # Constrained point estimate for models compatible with a clonal mutation.
    estimates = pmin(ccf / copies, 1)
  }
  labels = vapply(estimates, infer_driver_tail, character(1),
                  purity=purity, vaf_floor=vaf_floor, fit=fit,
                  min_posterior=min_posterior)
  label = if (length(labels) && all(!is.na(labels)) &&
              length(unique(labels)) == 1L) labels[1] else NA_character_
  list(label=label, multiplicities=paste(copies, collapse=","),
       copy_labels=paste(ifelse(is.na(labels), "unknown", labels), collapse=","))
}

v3_driver_score <- function(k, any_non_tail, all_tail) {
  ifelse(k == 0, 0, ifelse(any_non_tail %in% TRUE, 1,
                           ifelse(all_tail %in% TRUE, 0.5, NA_real_)))
}

v3_evidence <- function(values, weights) {
  values <- as.matrix(values)
  stopifnot(ncol(values) == length(weights), all(is.finite(weights)), all(weights >= 0))
  ok <- is.finite(values) & matrix(weights > 0, nrow(values), ncol(values), byrow=TRUE)
  weight <- rowSums(sweep(ok, 2, weights, "*"))
  clean <- values; clean[!ok] <- 0
  score <- rowSums(sweep(clean, 2, weights, "*")) / weight
  score[weight == 0] <- NA_real_
  list(score=score, n_evidence=rowSums(ok), weight=weight)
}

v3_reliability_warning <- function(q) {
  apply(as.matrix(q), 1, function(v) {
    msgs <- c(if (any(is.finite(v) & v < 1)) paste0("limited ", paste(names(v)[is.finite(v) & v < 1], collapse=", ")),
              if (any(!is.finite(v))) paste0("unavailable ", paste(names(v)[!is.finite(v)], collapse=", ")))
    paste(msgs, collapse="; ")
  })
}

# Category boundaries use a tiny tolerance only at the full-support boundary.
v3_category <- function(x, good, weak, weak_inclusive=TRUE) {
  ans <- rep(NA_real_, length(x)); ok <- is.finite(x)
  ans[ok] <- 0
  weak_ok <- if (weak_inclusive) x >= weak else x > weak
  ans[ok & weak_ok] <- 0.5
  ans[ok & x >= good - 1e-12] <- 1
  ans
}

v3_reliability <- function(values) {
  values <- as.matrix(values)
  stopifnot(all(values[is.finite(values)] >= 0 & values[is.finite(values)] <= 1))
  n <- rowSums(is.finite(values))
  low <- apply(values, 1, function(v) if(any(is.finite(v))) min(v[is.finite(v)]) else NA_real_)
  avg <- apply(values, 1, function(v) if(any(is.finite(v))) mean(v[is.finite(v)]) else NA_real_)
  list(min=low, mean=avg, n=n)
}

v3_adjust_score <- function(evidence, reliability, is_clonal=rep(FALSE,length(evidence))) {
  multiplier <- ifelse(is.finite(reliability) & !is_clonal, reliability, 1)
  evidence * multiplier
}

# Legacy divergence: all three components retained, no resampling/refit.
v3_signature_parts <- function(e, e0, bg, threshold=0.05) {
  if (!length(e) || any(!is.finite(c(e,e0,bg))) || any(c(sum(e),sum(e0),sum(bg)) <= 0))
    return(c(cs_sign=NA_real_, n_rel=NA_real_, bg_sign=NA_real_))
  cosine <- function(a,b) max(0,min(1,1-sum(a*b)/sqrt(sum(a*a)*sum(b*b))))
  a <- names(e)[e > threshold]; b <- names(e0)[e0 > threshold]; u <- union(a,b)
  c(cs_sign=cosine(e,e0), n_rel=if(length(u)) length(setdiff(u,intersect(a,b)))/length(u) else 0,
    bg_sign=cosine(e,bg))
}

v3_signature_scores <- function(sig, clonal, clusters, artefacts, cluster_sizes, min_mutations=150) {
  act <- sig$activities; cols <- setdiff(names(act),"cluster_tool")
  activity <- function(cl) {
    row <- act[act$cluster_tool == cl, cols, drop=FALSE]
    if (!nrow(row)) return(setNames(rep(0,length(cols)),cols))
    setNames(as.numeric(row[1,]), cols)
  }
  counts <- function(cl) {
    if (!is.null(sig$spectra) && cl %in% colnames(sig$spectra)) sum(sig$spectra[,cl]) else sum(activity(cl))
  }
  clean <- function(v) {
    v <- v[!names(v) %in% artefacts]
    if (length(v) && all(is.finite(v)) && sum(v)>0) v/sum(v) else v*0
  }
  sub <- setdiff(clusters,clonal); e0 <- clean(activity(clonal))
  bg <- if(length(sub)) clean(Reduce(`+`,lapply(sub,activity))) else NULL
  if (!length(sub)) return(tibble::tibble())
  dplyr::bind_rows(lapply(sub,function(cl) {
    n <- counts(cl); na <- counts(clonal); e <- clean(activity(cl))
    total_n <- unname(cluster_sizes[cl])
    note <- if(length(total_n) != 1 || !is.finite(total_n) || total_n < min_mutations)
      "cluster below signature size threshold" else ""
    parts <- v3_signature_parts(e,e0,bg)
    if (!nzchar(note) && any(!is.finite(parts))) note <- "no usable signature exposures after artefact removal"
    eligible <- !nzchar(note)
    tibble::tibble(cluster_tool=cl, n_signature=n, n_clonal_signature=na,
                   n_cluster=total_n, signature_size_threshold=min_mutations,
                   cs_sign=if(eligible) parts['cs_sign'] else NA_real_,
                   n_rel=if(eligible) parts['n_rel'] else NA_real_,
                   bg_sign=if(eligible) parts['bg_sign'] else NA_real_,
                   eligible=eligible, signature_note=note)
  }))
}


# CRC-specific driver eligibility: tool annotation AND COADREAD gene membership.
v4_driver_eligible <- function(is_driver, driver_label, allowed_genes) {
  is_driver %in% TRUE & sub("_.*", "", as.character(driver_label)) %in% allowed_genes
}

# Adapt the SCOUT fit-label check to CRC chr:position:ref:alt mutation keys.
# Older VIBER fits omit ref: use a short key only where the CRC key is unambiguous.
v4_fit_assignments <- function(fit_data, fit_labels, input_keys) {
  empty <- tibble(mut_key=character(), fit_cluster=character())
  if (is.null(fit_data) || is.null(fit_labels) || nrow(fit_data) != length(fit_labels) ||
      !all(c("chr", "from", "alt") %in% names(fit_data))) return(empty)
  if ("ref" %in% names(fit_data)) {
    assignments <- tibble(mut_key=mut_key(fit_data$chr, fit_data$from, fit_data$ref, fit_data$alt),
                          fit_cluster=as.character(fit_labels))
  } else {
    short_key <- function(keys) sub("^([^:]+:[^:]+):[^:]+:", "\\1:", keys)
    key_map <- tibble(mut_key=unique(input_keys)) %>%
      mutate(short_key=short_key(mut_key)) %>% add_count(short_key, name="n_keys") %>%
      filter(n_keys == 1L) %>% select(-n_keys)
    assignments <- tibble(short_key=mut_key_scout(fit_data$chr, fit_data$from, fit_data$alt),
                          fit_cluster=as.character(fit_labels)) %>%
      inner_join(key_map, by="short_key", relationship="many-to-one") %>%
      select(mut_key, fit_cluster)
  }
  assignments %>% filter(!is.na(mut_key), !is.na(fit_cluster)) %>% distinct() %>%
    add_count(mut_key, name="n_assignments") %>% filter(n_assignments == 1L) %>% select(-n_assignments)
}



# start interpreter
defaults = list(
  tools = "viber, pyclone-vi",
  w_driver = 1,
  driver_min_posterior = 0.8,
  driver_multiplicity_alpha = 0.05,
  w_signature = 1,
  w_tail = 1,
  tier_thresholds = "0.9,0.55,0.2",
  truncal_drivers = "APC,KRAS,TP53,SMAD4",
  read_support = 6,
  support_weak_fraction = 0.5,
  mode_reliable = 0.8,
  mode_weak = 0.5,
  min_cluster_size = 150,
  min_cluster_frac = 0.05,
  qmode_bootstrap = 200,
  qmode_dip = 0.1,
  qmode_scale = "ccf",
  qfit_tv_low = 0.05,
  qfit_tv_high = 0.15,
  qfit_bin_width = 0.02,
  qfit_noise_correction = TRUE,
  qfit_nonconverged_cap = 0.5,
  tail_min_mutations = 1000,
  tail_min_clonal_ratio = 3,
  tail_peak_tolerance = 0.1, #0.05,
  tail_peak_ambiguity = 0.01,
  tail_shape_bin_width = 0.01,
  tail_shape_min_bins = 3,
  tail_shape_z = 3,
  tail_shape_min_frac = 0.02,
  artefact_signatures = "SBS27,SBS43,SBS45-SBS60,SBS95",
  seed = 42
)

for (d in names(defaults)) {
  if (is.null(opt[[d]]) || is.na(opt[[d]]) || opt[[d]] %in% c("", "null", "NA")) opt[[d]] = defaults[[d]]
}

set.seed(num("seed"))
tiers = sort(as.numeric(split_list(opt[["tier_thresholds"]])), decreasing=TRUE)
artefacts = expand_signatures(opt[["artefact_signatures"]])
truncal_genes = split_list(opt[["truncal_drivers"]])
a_star = num("read_support")


joint = NULL
if (length(joint_files) > 0) {
  joint_raw = lapply(joint_files, function(f) readr::read_tsv(f, show_col_types=FALSE, guess_max=1e5, col_types=readr::cols(chr="c", ref="c", alt="c"))) %>%
    bind_rows()
  sample_col = if ("Indiv" %in% colnames(joint_raw)) "Indiv" else "sample_id"
  joint = tibble(
    mut_key = mut_key(joint_raw[["chr"]], joint_raw[["from"]], joint_raw[["ref"]], joint_raw[["alt"]]),
    sample = as.character(col_or(joint_raw, sample_col, "sample")),
    DP = as.numeric(joint_raw[["DP"]]),
    NV = as.numeric(joint_raw[["NV"]]),
    VAF = as.numeric(joint_raw[["VAF"]]),
    karyotype = as.character(joint_raw[["karyotype"]]),
    purity = as.numeric(joint_raw[["purity"]]),
    CCF_cnaqc = as.numeric(col_or(joint_raw, "CCF", NA)),
    multiplicity = as.numeric(col_or(joint_raw, "mutation_multiplicity", NA))
  ) %>%
    distinct(mut_key, sample, .keep_all=TRUE) %>%
    mutate(CN = as.numeric(sub(":.*", "", karyotype)) + as.numeric(sub(".*:", "", karyotype)),
           multiplicity_missing = is.na(multiplicity),
           multiplicity = ifelse(multiplicity_missing, 1, multiplicity),
           CCF = ifelse(is.na(CCF_cnaqc),
                        VAF * (purity * CN + 2 * (1 - purity)) / (purity * multiplicity),
                        CCF_cnaqc))
}

# Purity anchors the expected VAF of a single-copy clonal mutation (SCOUT logic).
sample_purity = tibble(sample=character(), purity=numeric())
if (!is.null(joint)) {
  sample_purity = joint %>%
    summarise(purity=median(purity[is.finite(purity) & purity > 0 & purity <= 1]),
              .by=sample)
}

# MOBSTER: tail labels, tail estimability and tail shape (T5) per sample ######

mobster_fit_files = fit_files[endsWith(basename(fit_files), "mobster_best_fit.rds")]
mobster_files = grep(mutation_tables, pattern="mobster", value=T)

tail_shape = function(fit, lab) {
  empty = tibble(vaf_from=numeric(), vaf_to=numeric(), n_tail=integer())
  tail_vaf = lab[["VAF"]][lab[["label"]] == "Tail"]
  shape = suppressWarnings(as.numeric(fit[["shape"]])[1])
  scale = suppressWarnings(as.numeric(fit[["scale"]])[1])
  if (length(tail_vaf) == 0 || !is.finite(shape) || !is.finite(scale)) return(empty)
  pi_tail = fit[["pi"]]
  pi_tail = if (!is.null(pi_tail) && "Tail" %in% names(pi_tail)) pi_tail[["Tail"]] else length(tail_vaf) / nrow(lab)
  w = num("tail_shape_bin_width")
  if (scale <= 0 || scale > 1 - w) return(empty)
  lo = seq(scale, 1 - w, by=w)
  if (length(lo) < 1) return(empty)
  hi = lo + w
  pareto_cdf = function(x) ifelse(x <= scale, 0, 1 - (scale / x)^shape)
  expected = nrow(lab) * pi_tail * (pareto_cdf(hi) - pareto_cdf(lo))
  observed = sapply(seq_along(lo), function(i) sum(tail_vaf >= lo[i] & tail_vaf < hi[i]))
  z = (observed - expected) / sqrt(pmax(expected, 1e-9))
  runs = rle(z > num("tail_shape_z"))
  run_end = cumsum(runs[["lengths"]])
  run_start = run_end - runs[["lengths"]] + 1
  keep = which(runs[["values"]] & runs[["lengths"]] >= num("tail_shape_min_bins"))
  if (length(keep) == 0) return(empty)
  tibble(vaf_from=lo[run_start[keep]], vaf_to=hi[run_end[keep]],
         n_tail=sapply(keep, function(k) sum(observed[run_start[k]:run_end[k]]))) %>%
    filter(n_tail >= num("tail_shape_min_frac") * length(tail_vaf))
}

mobster_labels = tibble(mut_key=character(), sample=character(), label=character(), VAF=numeric())
tail_inputs = tibble(sample=character(), n_mobster=integer(), has_tail=logical(),
                     vaf_floor=numeric(), beta_means=list(), components=list())
tail_modes = tibble(sample=character(), vaf_from=numeric(), vaf_to=numeric(), n_tail=integer())

if (length(mobster_fit_files) > 0) {
  for (f in mobster_fit_files) {
    fit = readRDS(f)
    d = fit[["data"]]
    s = if ("sample_id" %in% colnames(d)) as.character(d[["sample_id"]][1]) else sub("_mobster_best_fit.rds", "", basename(f), fixed=TRUE)
    lab = tibble(mut_key=mut_key(d[["chr"]], d[["from"]], d[["ref"]], d[["alt"]]),
                 sample=s, label=as.character(d[["cluster"]]), VAF=as.numeric(d[["VAF"]]))
    mobster_labels = bind_rows(mobster_labels, lab)

    vaf = lab$VAF[is.finite(lab$VAF)]
    a = as.numeric(fit[["a"]])
    b = as.numeric(fit[["b"]])
    beta_means = if (length(a) == length(b)) a / (a + b) else numeric()
    has_tail = !isFALSE(fit[["fit.tail"]]) && any(lab$label == "Tail", na.rm=TRUE)
    tail_inputs = bind_rows(tail_inputs, tibble(
      sample=s, n_mobster=nrow(lab), has_tail=has_tail,
      vaf_floor=if (length(vaf)) min(vaf) else NA_real_, beta_means=list(beta_means),
      components=list(fit[c("a", "b", "pi", "shape", "scale")])))
    if (has_tail) tail_modes = bind_rows(tail_modes, tail_shape(fit, lab) %>% mutate(sample=s))
  }
} else if (length(mobster_files) > 0) {
  # Preserve labels from the same CRC TSV inputs. Missing fits cannot establish
  # tail estimability, matching the SCOUT interpretation.
  for (f in mobster_files) {
    tb = readr::read_tsv(f, show_col_types=FALSE, col_types=readr::cols(chrom="c", ref="c", alt="c", Sample="c", driver_label="c"))
    lab = tibble(mut_key=mut_key(tb[["chrom"]], tb[["pos_start"]], tb[["ref"]], tb[["alt"]]),
                 sample=as.character(tb[["Project"]]), label=as.character(tb[["Sample"]]), VAF=NA_real_)
    mobster_labels = bind_rows(mobster_labels, lab)
    tail_inputs = bind_rows(tail_inputs, tibble(
      sample=unique(lab$sample), n_mobster=NA_integer_, has_tail=NA,
      vaf_floor=NA_real_, beta_means=list(numeric()), components=list(NULL)))
  }
}
run_mobster = nrow(mobster_labels) > 0
w_tail = ifelse(run_mobster, num("w_tail"), 0)

# Signature comparison helpers ######

signature_cluster_id = function(ids, tool) {
  ids = as.character(ids)
  if (tool == "pyclonevi") ids = sub("^([0-9]+)$", "C\\1", ids)
  ids
}

read_signature_inputs = function(tool, sign_type) {
  roots = grep(results_sigprofiler, pattern=tool, value=TRUE)
  if (!length(roots)) return(NULL)
  dirs = list.dirs(roots, recursive=TRUE)
  act_dir = dirs[endsWith(dirs, paste0(sign_type, "/Assignment_Solution/Activities"))]
  if (!length(act_dir)) act_dir = dirs[grepl(sign_type, dirs) & endsWith(dirs, "/Activities")]
  if (!length(act_dir)) return(NULL)
  activities = read.table(file.path(act_dir[1], "Assignment_Solution_Activities.txt"),
                          header=TRUE, check.names=FALSE)
  names(activities)[1] = "cluster_tool"
  activities$cluster_tool = signature_cluster_id(activities$cluster_tool, tool)
  files = list.files(roots, recursive=TRUE, full.names=TRUE)
  ext = if (sign_type == "SBS") ".SBS96.all" else ".ID83.all"
  matrix_files = files[endsWith(files, ext)]
  spectra = NULL
  if (length(matrix_files)) {
    tb = read.table(matrix_files[1], header=TRUE, check.names=FALSE, comment.char="")
    spectra = as.matrix(tb[, -1, drop=FALSE])
    colnames(spectra) = signature_cluster_id(colnames(spectra), tool)
  }
  list(activities=activities, spectra=spectra)
}

# Scoring per tool ######

tool_list <- split_list(opt[["tools"]])
tool_list <- tool_list[tool_list %in% c("viber", "pyclone-vi")]
tool_list <- gsub("pyclone-vi", "pyclonevi", tool_list)

table_signatures <- tibble()
table_driver <- tibble()
cluster_sample_table <- tibble()
sample_quality <- tibble()
tail_mode_warnings <- tibble()
signature_diagnostics <- tibble()
driver_label_diagnostics <- tibble()

score_table = lapply(tool_list, function(tool) {
  mutations_file = grep(mutation_tables, pattern=tool, value=T)
  if (length(mutations_file) == 0) return(tibble())
  if (length(mutations_file) != 1) stop("Expected one mutation table for ", tool)

  mutations_tool = readr::read_tsv(mutations_file, show_col_types=FALSE, guess_max=1e6,
                                   col_types=readr::cols(chrom="c", ref="c", alt="c", driver_label="c", Sample="c")) %>%
    mutate(patient_id=patient_id, tool=tool, chrom=as.character(chrom),
           mut_key=mut_key(chrom, pos_start, ref, alt),
           mutation_id=paste(chrom, pos_start, pos_end, ref, alt, sep=":")) %>%
    select(Project, patient_id, mutation_id, mut_key, everything(), -chrom, -pos_start,
           -pos_end, -ref, -alt, -Type, -ID, -Genome, -mut_type) %>%
    rename(cluster_tool=Sample) %>%
    mutate(cluster_tool=as.character(cluster_tool))

  # Keep an annotated driver only if at least one region has positive VAF.
  observed = if (is.null(joint)) character() else {
    unique(joint$mut_key[is.finite(joint$VAF) & joint$VAF > 0])
  }
  annotated_drivers = mutations_tool %>% filter(is_driver, mut_key %in% observed)
  table_driver <<- bind_rows(table_driver, annotated_drivers %>% select(-mut_key))

  clusters = mutations_tool %>%
    group_by(cluster_tool) %>%
    summarise(n=n_distinct(mut_key), is_clonal_tool=any(is_clonal %in% TRUE), .groups="drop")

  n_fit = n_distinct(mutations_tool[["mut_key"]], na.rm=TRUE)
  n_min = max(num("min_cluster_size"), num("min_cluster_frac") * n_fit)
  clusters = clusters %>% mutate(q_size=pmin(1, n / n_min))

  # Per-mutation, per-sample data for the mutations this tool clustered
  muts = NULL
  if (!is.null(joint)) {
    muts = mutations_tool %>%
      distinct(mut_key, cluster_tool) %>%
      inner_join(joint, by="mut_key", relationship="many-to-many")
    if (nrow(muts) == 0) muts = NULL
  }

  # Preserve the clonal cluster designated by the clustering tool.
  # If several clusters are labelled clonal, use the largest as the reference.
  cluster_ccf = tibble(cluster_tool=character(), sample=character(), ccf=numeric())
  anchor = clusters %>% filter(is_clonal_tool) %>% slice_max(n, n=1, with_ties=FALSE) %>% pull(cluster_tool)
  anchor_note = "tool label"
  if (!is.null(muts)) {
    cluster_ccf = muts %>%
      group_by(cluster_tool, sample) %>%
      summarise(ccf=median(CCF, na.rm=TRUE), .groups="drop")
  }
  clusters = clusters %>% mutate(is_clonal=(cluster_tool %in% anchor))

  # Fitted VAF per mutation and sample, for q_fit
  converged = NA
  fit_paths = if (tool == "viber") fit_files[grepl("viber", basename(fit_files))] else
    fit_files[grepl("best_fit.txt", basename(fit_files), fixed=TRUE)]
  fit_path = if (length(fit_paths)) fit_paths[1] else character()
  fit_file = if (length(fit_path)) basename(fit_path) else NA_character_
  fit_note = if (length(fit_path)) "" else "fit file unavailable"
  n_fit_label_mismatch = NA_integer_
  n_fit_label_missing = NA_integer_

  if (!is.null(muts)) {
    muts$p = NA_real_
    if (tool == "viber" && length(fit_path)) {
      fit = readRDS(fit_path)
      converged = fit_converged(fit)
      theta = fit[["theta_k"]]
      fit_data = fit[["data"]]
      fit_labels = fit[["labels"]][["cluster.Binomial"]]
      if (!is.null(theta) && !is.null(fit_data) && !is.null(fit_labels) &&
          nrow(fit_data) == length(fit_labels) &&
          all(c("chr", "from", "alt") %in% names(fit_data))) {
        assignments = v4_fit_assignments(fit_data, fit_labels, muts$mut_key)
        expected = muts %>% distinct(mut_key, cluster_tool) %>%
          left_join(assignments, by="mut_key", relationship="many-to-one")
        n_fit_label_mismatch = sum(!is.na(expected$fit_cluster) &
                                     expected$fit_cluster != expected$cluster_tool, na.rm=TRUE)
        n_fit_label_missing = sum(is.na(expected$fit_cluster))
        if (n_fit_label_mismatch > 0L) {
          fit_note = "VIBER fit cluster labels disagree with the mutation table"
          warning(fit_note, " for ", patient_id, call.=FALSE)
        } else {
          theta_long = as.data.frame(as.table(as.matrix(theta)), stringsAsFactors=FALSE)
          colnames(theta_long) = c("sample", "cluster_tool", "p")
          muts = muts %>%
            select(-p) %>%
            left_join(assignments, by="mut_key", relationship="many-to-one") %>%
            left_join(theta_long, by=c("sample", "cluster_tool"), relationship="many-to-one") %>%
            mutate(p=if_else(fit_cluster == cluster_tool, p, NA_real_)) %>%
            select(-fit_cluster)
        }
      } else {
        fit_note = "VIBER fit parameters or mutation assignments unavailable"
      }
    } else if (tool == "pyclonevi" && length(fit_path)) {
      prevalence = readr::read_tsv(fit_path, show_col_types=FALSE) %>%
        transmute(sample=as.character(sample_id), cluster_tool=paste0("C", cluster_id),
                  prevalence=cellular_prevalence) %>%
        distinct(sample, cluster_tool, .keep_all=TRUE)
      muts = muts %>%
        left_join(prevalence, by=c("sample", "cluster_tool"), relationship="many-to-one") %>%
        mutate(p=prevalence * purity * multiplicity / (purity * CN + 2 * (1 - purity))) %>%
        select(-prevalence)
    }
  }

  # Layer 1 and Layer 2, per sample and per cluster in each sample
  cs = tibble(cluster_tool=character(), sample=character())

  if (!is.null(muts)) {
    samples = unique(muts[["sample"]])
    sq = lapply(samples, function(s) {
      m = muts %>% filter(sample == s)
      eff_depth = median(m[["purity"]], na.rm=TRUE) * median(m[["DP"]][m[["DP"]] > 0], na.rm=TRUE)
      usable = is.finite(m$p) & is.finite(m$DP) & is.finite(m$NV) & m$DP > 0
      n_fit_vaf = n_distinct(m$mut_key[usable])
      tvs = if (n_fit_vaf >= 50L) fit_tv(m$DP, m$NV, m$p) else c(tv=NA_real_, tv_noise=NA_real_)
      tv_used = if (flag("qfit_noise_correction")) max(0, tvs[["tv"]] - tvs[["tv_noise"]]) else tvs[["tv"]]
      q_fit = pmin(1, pmax(0, (num("qfit_tv_high") - tv_used) / (num("qfit_tv_high") - num("qfit_tv_low"))))
      if (isFALSE(converged) && is.finite(q_fit)) q_fit = min(q_fit, num("qfit_nonconverged_cap"))
      tibble(tool=tool, sample=s, n_mutations=n_distinct(m[["mut_key"]]),
             n_fit_vaf=n_fit_vaf, fit_file=fit_file,
             n_fit_label_mismatch=n_fit_label_mismatch, n_fit_label_missing=n_fit_label_missing,
             fit_note=if (nzchar(fit_note)) fit_note else if (n_fit_vaf < 50L) "fewer than 50 usable mutations" else "",
             effective_depth=eff_depth, ccf_star=2 * a_star / eff_depth,
             tv=tvs[["tv"]], tv_noise=tvs[["tv_noise"]], tv_used=tv_used, fit_converged=converged, q_fit=q_fit)
    }) %>% bind_rows() %>%
      left_join(sample_purity, by="sample")
    sample_quality <<- bind_rows(sample_quality, sq %>% mutate(patient_id=patient_id))

    support = muts %>%
      left_join(cluster_ccf, by=c("cluster_tool", "sample")) %>%
      mutate(a=purity * DP * ccf * multiplicity / (purity * CN + 2 * (1 - purity))) %>%
      group_by(cluster_tool, sample) %>%
      summarise(ccf=first(ccf), reads=median(a, na.rm=TRUE), .groups="drop") %>%
      mutate(q_support=pmin(1, reads / a_star))

    modes = lapply(samples, function(s) {
      m = muts %>% filter(sample == s, VAF > 0)
      if (opt[["qmode_scale"]] == "vaf_1_1") {
        m = m %>% filter(karyotype == "1:1") %>% mutate(x=VAF)
      } else {
        m = m %>% mutate(x=pmin(CCF, 1.5))
      }
      m = m %>% filter(is.finite(x)) %>% transmute(cluster=cluster_tool, x)
      if (nrow(m) < 5) return(tibble())
      mode_support(m) %>% transmute(cluster_tool=cluster, sample=s, q_mode)
    }) %>% bind_rows()

    cs = support %>%
      left_join(modes, by=c("cluster_tool", "sample")) %>%
      left_join(sq %>% select(sample, q_fit), by="sample")
  }

  factor_names = c("q_size", "q_support", "q_mode", "q_fit")
  cs = clusters %>%
    select(cluster_tool, q_size) %>%
    left_join(cs, by="cluster_tool") %>%
    mutate(tool=tool)
  for (f in setdiff(c(factor_names, "ccf", "reads"), colnames(cs))) cs[[f]] = NA_real_
  # Preserve raw diagnostics; only size remains continuous in the multiplier.
  cs = cs %>% mutate(q_support_raw=q_support, q_mode_raw=q_mode, q_fit_raw=q_fit,
                     q_support=v3_category(q_support_raw, 1, num("support_weak_fraction")),
                     q_mode=v3_category(q_mode_raw, num("mode_reliable"), num("mode_weak")),
                     q_fit=v3_category(q_fit_raw, 1, 0, weak_inclusive=FALSE))
  rr = v3_reliability(as.matrix(cs[, factor_names]))
  cs$R_min = rr$min
  cs$R_mean = rr$mean
  cs$n_reliability = rr$n
  cs$limiting_factor = apply(as.matrix(cs[, factor_names]), 1, function(v) {
    if (all(!is.finite(v)) || min(v, na.rm=TRUE) >= 1) "-" else names(v)[which.min(v)]
  })
  cs$limiting_factor = ifelse(cs$limiting_factor == "q_support",
                              sprintf("q_support (~%.1f reads)", cs$reads), cs$limiting_factor)
  cluster_sample_table <<- bind_rows(cluster_sample_table, cs %>% mutate(patient_id=patient_id))

  # Each reliability alternative is assessed in its own best-resolved sample.
  best_min = cs %>% group_by(cluster_tool) %>%
    slice_max(coalesce(R_min, -Inf), n=1, with_ties=FALSE) %>% ungroup()
  best_mean = cs %>% group_by(cluster_tool) %>%
    slice_max(coalesce(R_mean, -Inf), n=1, with_ties=FALSE) %>% ungroup()
  selected = if (opt$reliability_mode == "mean") best_mean else best_min
  reliability = selected %>%
    mutate(R=if (opt$reliability_mode == "mean") R_mean else R_min) %>%
    select(cluster_tool, best_sample=sample, ccf, all_of(factor_names),
           q_support_raw, q_mode_raw, q_fit_raw, R, n_reliability, limiting_factor) %>%
    left_join(best_min %>% select(cluster_tool, R_min, best_sample_min=sample,
                                  n_reliability_min=n_reliability), by="cluster_tool") %>%
    left_join(best_mean %>% select(cluster_tool, R_mean, best_sample_mean=sample,
                                   n_reliability_mean=n_reliability), by="cluster_tool")

  # phi_tail: share of mutations never labelled Tail, in samples where the tail is
  # estimable. An extra mode is a warning only and never excludes labels.
  tail_table = clusters %>% select(cluster_tool) %>% mutate(phi_tail=NA_real_, tail_note="", n_tail_covered=0L, tail_coverage=0, n_tail_samples=0L, tail_mode_warning=FALSE)
  driver_tail = tibble(mut_key=character(), tail_status=character())
  clonal_vaf = tibble(sample=character(), anchor_vaf=numeric(), anchor_n=integer())
  if (!is.null(muts)) {
    clonal_vaf = muts %>%
      filter(cluster_tool %in% anchor, karyotype == "1:1", multiplicity == 1,
             is.finite(VAF), VAF > 0) %>%
      summarise(anchor_vaf=median(VAF), anchor_n=n_distinct(mut_key), .by=sample)
  }
  tail_samples = tail_inputs %>%
    left_join(sample_purity, by="sample") %>%
    left_join(clonal_vaf, by="sample") %>%
    mutate(expected_vaf=purity / 2,
           peak=purrr::pmap(list(beta_means, expected_vaf, anchor_vaf, anchor_n),
                            select_mobster_clonal_peak,
                            tolerance=num("tail_peak_tolerance"),
                            ambiguity=num("tail_peak_ambiguity"))) %>%
    mutate(v_clonal=purrr::map_dbl(peak, "v_clonal"),
           peak_note=purrr::map_chr(peak, "peak_note"),
           tail_reason=case_when(
             is.na(has_tail) ~ "MOBSTER fit unavailable: tail estimability not checked",
             !has_tail ~ "no tail fitted",
             n_mobster < num("tail_min_mutations") ~ paste0("<", num("tail_min_mutations"), " mutations"),
             !is.finite(v_clonal) ~ peak_note,
             !is.finite(vaf_floor) ~ "MOBSTER VAF floor unavailable",
             v_clonal < num("tail_min_clonal_ratio") * vaf_floor ~ "clonal peak too close to VAF floor",
             TRUE ~ ""),
           tail_estimable=tail_reason == "",
           min_clonal_vaf=num("tail_min_clonal_ratio") * vaf_floor,
           beta_means=purrr::map_chr(beta_means, ~paste(.x, collapse=", "))) %>%
    select(-peak)

  if (run_mobster) {
    labelled = mutations_tool %>%
      distinct(mut_key, cluster_tool) %>%
      inner_join(mobster_labels, by="mut_key", relationship="many-to-many") %>%
      left_join(select(tail_samples, sample, tail_estimable, tail_reason), by="sample")
    cluster_vaf = labelled %>%
      group_by(cluster_tool, sample) %>%
      summarise(vaf=median(VAF, na.rm=TRUE), .groups="drop")
    shaped = cluster_vaf %>%
      inner_join(tail_modes, by="sample", relationship="many-to-many") %>%
      filter(vaf >= vaf_from, vaf < vaf_to) %>%
      distinct(cluster_tool, sample, vaf_from, vaf_to) %>%
      mutate(tail_mode=TRUE)
    tail_mode_warnings <<- bind_rows(tail_mode_warnings,
                                     shaped %>% mutate(tool=tool, patient_id=patient_id))
    shaped = shaped %>% distinct(cluster_tool, sample, tail_mode)
    valid = labelled %>%
      left_join(shaped, by=c("cluster_tool", "sample")) %>%
      mutate(valid=(tail_estimable %in% TRUE) & !is.na(label) & nzchar(label))
    tail_table = clusters %>%
      select(cluster_tool) %>%
      left_join(valid %>%
                  group_by(cluster_tool) %>%
                  summarise(phi_tail={
                    ok = valid
                    if (!any(ok)) NA_real_ else {
                      never = tapply(label[ok] != "Tail", mut_key[ok], all)
                      mean(never)
                    }
                  },
                  n_tail_covered=n_distinct(mut_key[valid]),
                  n_tail_samples=n_distinct(sample[valid]),
                  tail_mode_warning=any(tail_mode %in% TRUE),
                  tail_note=paste(unique(c(
                    tail_reason[!(tail_estimable %in% TRUE) & !is.na(tail_reason) & tail_reason != ""],
                    ifelse(any(!is.na(tail_mode)), "WARNING: extra tail mode at cluster VAF (labels retained)", NA)
                  )) %>% na.omit(), collapse="; "),
                  .groups="drop"),
                by="cluster_tool") %>%
      left_join(clusters %>% select(cluster_tool, n), by="cluster_tool") %>%
      mutate(n_tail_covered=replace_na(n_tail_covered, 0L),
             n_tail_samples=replace_na(n_tail_samples, 0L),
             tail_coverage=n_tail_covered / n,
             tail_mode_warning=replace_na(tail_mode_warning, FALSE),
             tail_note=ifelse(is.na(phi_tail) & (is.na(tail_note) | tail_note == ""),
                              "no valid MOBSTER mutations", tail_note)) %>% select(-n)
    driver_tail = valid %>%
      filter(valid, is.finite(VAF), VAF > 0) %>%
      group_by(mut_key) %>%
      summarise(tail_status=v3_tail_status(label), .groups="drop")
  }

  # Only infer for drivers that lack a valid original label in every region.
  inferred_tail = tibble(mut_key=character(), inferred_status=character())
  if (!is.null(joint)) {
    candidates = annotated_drivers %>% distinct(mut_key) %>%
      anti_join(driver_tail, by="mut_key") %>%
      inner_join(joint, by="mut_key") %>%
      filter(is.finite(VAF), VAF > 0, is.finite(NV), NV >= a_star,
             !is.na(karyotype)) %>%
      inner_join(tail_samples %>% filter(tail_estimable) %>%
                   select(sample, vaf_floor, components), by="sample")
    inferred_labels = candidates %>%
      mutate(inference=purrr::pmap(
        list(CCF, CCF_cnaqc, purity, karyotype, CN, NV, DP, multiplicity,
             multiplicity_missing, vaf_floor, components),
        infer_driver_label, min_posterior=num("driver_min_posterior"),
        multiplicity_alpha=num("driver_multiplicity_alpha")),
        label=purrr::map_chr(inference, "label"),
        supported_multiplicities=purrr::map_chr(inference, "multiplicities"),
        labels_by_multiplicity=purrr::map_chr(inference, "copy_labels"))
    driver_label_diagnostics <<- bind_rows(driver_label_diagnostics,
      inferred_labels %>% transmute(patient_id, tool, mut_key, sample, VAF, NV,
                                    karyotype, purity, multiplicity, multiplicity_missing, CCF,
                                    diploid_vaf=CCF * purity / 2, vaf_floor,
                                    supported_multiplicities, labels_by_multiplicity, label))
    inferred_tail = inferred_labels %>%
      filter(!is.na(label)) %>%
      group_by(mut_key) %>%
      summarise(inferred_status=v3_tail_status(label), .groups="drop")
  }

  drivers = annotated_drivers %>%
    distinct(mut_key, cluster_tool, driver_label) %>%
    left_join(driver_tail, by="mut_key") %>%
    left_join(inferred_tail, by="mut_key") %>%
    mutate(tail_status=coalesce(tail_status, inferred_status, "unknown"),
           gene=sub("_.*", "", driver_label))
  driver_rate = if (n_fit > 0L) n_distinct(drivers$mut_key, na.rm=TRUE) / n_fit else NA_real_
  driver_table = clusters %>%
    select(cluster_tool, n, is_clonal_tool) %>%
    left_join(drivers %>%
                group_by(cluster_tool) %>%
                summarise(k=n_distinct(mut_key, na.rm=TRUE),
                          all_tail=all(tail_status == "tail"),
                          any_non_tail=any(tail_status == "non_tail"),
                          n_driver_inferred=n_distinct(mut_key[inferred_status %in% c("tail", "non_tail")], na.rm=TRUE),
                          n_driver_unknown=n_distinct(mut_key[tail_status %in% c("unknown", "conflicting")], na.rm=TRUE),
                          genes=paste(sort(unique(gene)), collapse=","),
                          truncal=paste(sort(unique(gene[gene %in% truncal_genes])), collapse=","),
                          .groups="drop"),
              by="cluster_tool") %>%
    mutate(k=replace_na(k, 0L),
           n_driver_inferred=replace_na(n_driver_inferred, 0L),
           n_driver_unknown=replace_na(n_driver_unknown, 0L),
           b=v3_driver_score(k, any_non_tail, all_tail),
           p_chance=ifelse(k > 0, pbinom(k - 1, n, driver_rate, lower.tail=FALSE), 1),
           phi_driver=b,
           truncal_flag=ifelse(!is_clonal_tool & !is.na(truncal) & truncal != "",
                               paste0("truncal driver in subclonal cluster: ", truncal), ""))

  # phi_signature, SBS and ID
  sig_table = clusters %>% select(cluster_tool) %>% mutate(phi_sig=NA_real_, cs_sign=NA_real_, n_rel=NA_real_, bg_sign=NA_real_, n_sbs=NA_real_, signature_note="signature input or clonal reference unavailable", signature_method="legacy_cluster_size_gated")
  sig_by_type = lapply(c("SBS", "ID"), function(sign_type) {
    sig = read_signature_inputs(tool, sign_type)
    if (is.null(sig)) return(tibble())

    table_signatures <<- table_signatures %>% bind_rows(
      sig[["activities"]] %>%
        pivot_longer(cols=-cluster_tool, names_to="Signature", values_to="Nmuts") %>%
        group_by(cluster_tool) %>%
        mutate(Ntot=sum(Nmuts), Exposure=Nmuts/Ntot, patient_id=patient_id) %>%
        ungroup() %>%
        left_join(clusters %>% select(cluster_tool, is_clonal), by="cluster_tool") %>%
        mutate(tool=tool, signature_type=sign_type)
    )
    if (length(anchor) == 0 || !anchor[1] %in% sig[["activities"]][["cluster_tool"]]) return(tibble())
    v3_signature_scores(sig, anchor[1],
                        intersect(clusters[["cluster_tool"]], sig[["activities"]][["cluster_tool"]]),
                        artefacts, setNames(clusters$n, clusters$cluster_tool), n_min) %>% mutate(signature_type=sign_type)
  }) %>% bind_rows()

  if (nrow(sig_by_type) > 0) {
    signature_diagnostics <<- bind_rows(signature_diagnostics,
                                        sig_by_type %>% mutate(tool=tool, patient_id=patient_id))
    sbs = sig_by_type %>% filter(signature_type == "SBS") %>%
      transmute(cluster_tool, n_sbs=n_signature, sbs_eligible=eligible, sbs_note=signature_note)
    eligible_types = sig_by_type %>% filter(eligible)
    aggregate_sig = if (nrow(eligible_types)) {
      eligible_types %>% group_by(cluster_tool) %>%
        summarise(cs_sign=min(cs_sign), n_rel=max(n_rel), bg_sign=min(bg_sign), .groups="drop") %>%
        mutate(phi_sig=(cs_sign + n_rel + bg_sign) / 3)
    } else {
      tibble(cluster_tool=character(), cs_sign=numeric(), n_rel=numeric(), bg_sign=numeric(), phi_sig=numeric())
    }
    sig_table = clusters %>% select(cluster_tool) %>% left_join(sbs, by="cluster_tool") %>%
      left_join(aggregate_sig, by="cluster_tool") %>%
      mutate(signature_note=ifelse(sbs_eligible %in% TRUE, "",
                                   coalesce(sbs_note, "SBS input or clonal reference unavailable")),
             across(c(phi_sig, cs_sign, n_rel, bg_sign), ~ifelse(sbs_eligible %in% TRUE, .x, NA_real_)),
             signature_method="legacy_cluster_size_gated") %>% select(-sbs_eligible, -sbs_note)
  }

  sig_table = sig_table %>% left_join(clusters %>% select(cluster_tool, n), by="cluster_tool") %>%
    mutate(signature_note=ifelse(n < n_min, "cluster below signature size threshold", signature_note),
           across(c(phi_sig, cs_sign, n_rel, bg_sign), ~ifelse(n >= n_min, .x, NA_real_))) %>% select(-n)

  # V3: available evidence with all three reliability policies saved.
  w = c(driver=num("w_driver"), signature=num("w_signature"), tail=w_tail)
  result = clusters %>% select(-q_size) %>%
    left_join(driver_table %>% select(cluster_tool, k, b, p_chance, phi_driver, genes,
                                      n_driver_unknown, n_driver_inferred, truncal_flag), by="cluster_tool") %>%
    left_join(tail_table, by="cluster_tool") %>% left_join(sig_table, by="cluster_tool") %>%
    left_join(reliability, by="cluster_tool") %>%
    mutate(score_driver=phi_driver, score_tail=phi_tail,
           # Retain the existing explicit clonal convention for comparison.
           phi_sig=ifelse(is_clonal, 1, phi_sig), score_sign=phi_sig,
           signature_note=ifelse(is_clonal, "clonal signature override", signature_note),
           R_diagnostic=R, reliability_mode=opt$reliability_mode,
           n_fit=n_fit, n_min=n_min, signature_size_eligible=n >= n_min,
           n_never_tail=phi_tail, signature_null="none",
           is_driver=k > 0, driver=as.numeric(k > 0),
           weight_tail=w[["tail"]], clonal_anchor=ifelse(is_clonal, anchor_note, ""),
           tool=tool, patient_id=patient_id)
  agg = v3_evidence(as.matrix(result[, c("score_driver", "score_sign", "score_tail")]), w)
  result$score_all = agg$score
  result$n_evidence = agg$n_evidence
  result$evidence_weight = agg$weight
  result$score_final_warn = result$score_all
  result$score_final_min = v3_adjust_score(result$score_all, result$R_min, result$is_clonal)
  result$score_final_mean = v3_adjust_score(result$score_all, result$R_mean, result$is_clonal)
  result$score_final = result[[paste0("score_final_", opt$reliability_mode)]]
  for (method in c("warn", "min", "mean")) {
    result[[paste0("tier_", method)]] = ifelse(result$is_clonal, "Tier 1",
                                               tier_of(result[[paste0("score_final_", method)]]))
  }
  result$tier = result[[paste0("tier_", opt$reliability_mode)]]
  result$reliability_applied = opt$reliability_mode != "warn" & is.finite(result$R) & !result$is_clonal
  result$reliability_clonal_override = result$is_clonal
  result$reliability_warning = v3_reliability_warning(result[, factor_names])
  result$driver_note = ifelse(is.na(result$score_driver), "driver tail status unknown or conflicting", "")
  result$flags = vapply(seq_len(nrow(result)), function(j) {
    msgs = c(result$truncal_flag[j], result$tail_note[j], result$signature_note[j],
             result$driver_note[j], result$reliability_warning[j],
             if (result$n_reliability[j] == 0) "reliability unavailable: evidence retained unchanged",
             if (result$n_evidence[j] < 3) paste0("partial evidence: ", result$n_evidence[j], "/3 components"))
    paste(unique(msgs[!is.na(msgs) & nzchar(msgs)]), collapse="; ")
  }, character(1))
  result %>% select(patient_id, cluster_tool, tool, is_clonal, is_clonal_tool, clonal_anchor,
                    n, n_fit, n_min, signature_size_eligible, ccf,
                    score_tail, score_sign, score_driver, score_all, score_final, tier,
                    score_final_warn, score_final_min, score_final_mean, tier_warn, tier_min, tier_mean,
                    n_evidence, evidence_weight, reliability_mode, R, R_diagnostic, R_min, R_mean,
                    reliability_applied, reliability_clonal_override, limiting_factor,
                    n_reliability, n_reliability_min, n_reliability_mean,
                    best_sample, best_sample_min, best_sample_mean, any_of(factor_names),
                    q_support_raw, q_mode_raw, q_fit_raw, reliability_warning, phi_tail, phi_sig, phi_driver,
                    n_tail_covered, tail_coverage, n_tail_samples, tail_mode_warning, tail_note,
                    n_sbs, cs_sign, n_rel, bg_sign, signature_method, signature_note,
                    k, b, p_chance, genes, n_driver_unknown, n_driver_inferred, driver_note, is_driver, driver, n_never_tail, weight_tail, signature_null, flags)
}) %>% bind_rows()


if (!nrow(score_table)) stop("No mutation tables found for the requested patient/tools")
saveRDS(list(score=score_table, driver=table_driver), paste0(opt[["prefix"]], "_scores.rds"))
saveRDS(table_signatures, paste0(opt[["prefix"]], "_table_signature.rds"))
saveRDS(list(cluster_sample=cluster_sample_table, sample_quality=sample_quality,
             tail_mode_warnings=tail_mode_warnings, signature=signature_diagnostics,
             inferred_driver_labels=driver_label_diagnostics, parameters=opt,
             scoring_version="v4", reliability_mode=opt$reliability_mode),
        paste0(opt[["prefix"]], "_diagnostics.rds"))
get_signature_colors <- function(names) {
  n <- length(names)

  color_pool <- unique(c(
    brewer.pal(8, "Set1"),
    brewer.pal(12, "Set3")
  ))

  if (n > length(color_pool)) {
    color_pool <- colorRampPalette(color_pool)(n)
  }

  color_pool = setNames(color_pool[1:n], nm = names)
  return(color_pool)
}

get_cluster_colors <- function(cluster_names) {
  n <- length(cluster_names)

  color_pool <- unique(c(
    brewer.pal(8, "Dark2"),
    brewer.pal(12, "Paired")
  ))

  if (n > length(color_pool)) {
    color_pool <- colorRampPalette(color_pool)(n)
  }

  setNames(color_pool[1:n], nm = cluster_names)
}

cluster_names = unique(score_table[['cluster_tool']])
cluster_colors <- get_cluster_colors(cluster_names)

score_axes = c(score_driver="Driver", score_tail="Tail", score_sign="Signature",
               score_final_warn="Final warn", score_final_mean="Final mean", score_final_min="Final min")
if (w_tail == 0) score_axes = score_axes[names(score_axes) != "score_tail"]

pl_scores = score_table %>%
  pivot_longer(cols=all_of(names(score_axes))) %>%
  mutate(name=factor(name, levels=names(score_axes))) %>%
  ggplot() +
  annotate("rect", xmin=-Inf, xmax=Inf, ymin=0.9, ymax=1, fill="palegreen4", alpha=0.2) +
  annotate("rect", xmin=-Inf, xmax=Inf, ymin=0.55, ymax=.9, fill="goldenrod", alpha=0.2) +
  annotate("rect", xmin=-Inf, xmax=Inf, ymin=0.2, ymax=0.55, fill="salmon1", alpha=0.2) +
  annotate("rect", xmin=-Inf, xmax=Inf, ymin=0.2, ymax=0, fill="gainsboro", alpha=0.2) +
  geom_point(aes(x=name, y=value, col=cluster_tool, shape=is_driver), size=4) +
  geom_line(data=~filter(.x, !is.na(value)),
            aes(x=name, y=value, color=cluster_tool, group=cluster_tool), linewidth=.6) +
  geom_text(data=~filter(.x, is_clonal & name=="score_final_min"),
            aes(x=name, y=value, color=cluster_tool, group=cluster_tool, label="Clonal"), vjust=0.07, show.legend=FALSE) +
  scale_color_manual("Cluster", values=cluster_colors) +
  scale_shape_manual("Contains Driver", values=c(4, 20)) +
  scale_x_discrete(labels=score_axes) +
  facet_grid(.~tool) +
  theme_bw() +
  theme(axis.title.x=element_blank(), axis.text.x=element_text(angle=30, hjust=1))

if (nrow(table_signatures) > 0) {
  names <- unique(table_signatures[["Signature"]])
  signature_colors <- get_signature_colors(names = names)

  pl_signature <- table_signatures %>%
    group_by(signature_type) %>%
    mutate(Nmut = sum(Nmuts)) %>%
    filter(Nmut > 50) %>%
    ungroup() %>%
    ggplot(aes(fill=Signature, y=Exposure, x=as.factor(cluster_tool))) +
    geom_bar(position="fill", stat="identity")+
    coord_flip()+
    scale_fill_manual(values=signature_colors)+
    theme_bw()+
    xlab("Cluster")+
    ylab("Exposures")+
    facet_grid(tool ~ signature_type, scales = 'free_y') +
    theme_bw() +
    theme(axis.title.x=element_blank())
} else {
  pl_signature = ggplot() + theme_void() + labs(title="No signature assignments available")
}

if (length(unique(table_signatures[['tool']])) == 2){
  wd = 10
} else {
  wd = 5
}

if (length(unique(table_signatures[['signature_type']])) == 2){
  hg = 8
} else {
  hg = 4
}

# Reliability factors are the cluster-level values retained in the score table.
reliability_factors = c("q_size", "q_support", "q_mode", "q_fit")
reliability_data = score_table %>%
  select(tool, cluster_tool, all_of(reliability_factors)) %>%
  pivot_longer(cols=all_of(reliability_factors), names_to="factor", values_to="value") %>%
  mutate(factor=factor(factor, levels=reliability_factors),
         label=ifelse(is.na(value), "n/a", sprintf("%.2f", value)))

pl_reliability = ggplot(reliability_data, aes(x=factor, y=cluster_tool, fill=value)) +
  geom_tile(color="white") +
  geom_text(aes(label=label), size=3) +
  scale_fill_gradient(low="salmon1", high="palegreen4", limits=c(0, 1),
                      breaks=c(0, 0.5, 1), na.value="grey85", name="Reliability") +
  scale_x_discrete(labels=c(q_size="Size", q_support="Read support",
                            q_mode="Mode", q_fit="Fit")) +
  facet_grid(tool ~ ., scales="free_y", space="free_y") +
  labs(x=NULL, y="Cluster") +
  theme_bw() +
  theme(axis.text.x=element_text(angle=30, hjust=1))

reliability_height = max(3, 1.5 + 0.35 * nrow(score_table) + length(unique(score_table$tool)))
ggsave(pl_reliability, filename=paste0(opt[["prefix"]], "_reliability_matrix.pdf"),
       width=8, height=reliability_height, units="in", limitsize=FALSE)

ggsave(pl_scores, filename=paste0(opt[["prefix"]], "_scores_clusters.pdf"), width = max(wd, 8), height = 4, units = 'in')
ggsave(pl_signature, filename=paste0(opt[["prefix"]], "_signature_clusters.pdf"), width = wd, height = hg, units = 'in')
saveRDS(object = list('score' = score_table, 'driver' = table_driver %>% distinct()), file = paste0(opt[["prefix"]], "_scores.rds"))
saveRDS(object = table_signatures, file = paste0(opt[["prefix"]], "_table_signature.rds"))



f = file("versions.yml", "w")
writeLines(paste0('"', Sys.getenv("NXF_TASK_PROCESS"), '":'), f)
for (pkg in c("tidyverse", "ggplot2", "RColorBrewer"))
  writeLines(paste0("    ", pkg, ": ", as.character(packageVersion(pkg))), f)
writeLines(paste0("    R: ", as.character(getRversion())), f)
close(f)
