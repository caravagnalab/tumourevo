
num = function(k) as.numeric(opt[[k]])
flag = function(k) toupper(as.character(opt[[k]])) %in% c("TRUE", "T", "1", "YES")
split_list = function(x) {
  x = trimws(unlist(strsplit(as.character(x), "[,;]")))
  x[x != ""]
}

split_paths = function(x) {
  x = unlist(strsplit(trimws(x), " +"))
  x[x != ""]
}

expand_signatures = function(x) {
  unlist(lapply(split_list(x), function(s) {
    if (!grepl("-", s, fixed=TRUE)) return(s)
    ends = strsplit(s, "-", fixed=TRUE)[[1]]
    prefix = gsub("[0-9]", "", ends[1])
    paste0(prefix, seq(as.integer(gsub("[^0-9]", "", ends[1])), as.integer(gsub("[^0-9]", "", ends[2]))))
  }))
}

mut_key = function(chr, pos,ref, alt) {
  paste(sub("^chr", "", as.character(chr)), as.integer(pos), ref, alt, sep=":")
}
mut_key_scout = function(chr, pos, alt) {
  paste(sub("^chr", "", as.character(chr)), as.integer(pos),  alt, sep=":")
}


col_or = function(df, name, default) {
  if (name %in% colnames(df)) df[[name]] else rep(default, nrow(df))
}

tier_of = function(x) {
  case_when(is.na(x) ~ NA_character_,
            x >= tiers[1] ~ "Tier 1",
            x >= tiers[2] ~ "Tier 2",
            x >= tiers[3] ~ "Tier 3",
            TRUE ~ "Tier 4")
}


kde = function(x) {
  bw = tryCatch(bw.SJ(x), error=function(e) bw.nrd0(x))
  density(x, bw=bw, n=512)
}

# Local maxima of the KDE; a maximum counts as a mode only if the dip to its
# neighbour is at least `dip` of the lower of the two peaks.
find_modes = function(x, dip=num("qmode_dip")) {
  x = x[is.finite(x)]
  if (length(x) < 5 || length(unique(x)) < 3) return(tibble(x=numeric(), h=numeric()))
  d = kde(x)
  y = d[["y"]]
  gx = d[["x"]]
  n = length(y)
  idx = which(y[2:(n-1)] > y[1:(n-2)] & y[2:(n-1)] >= y[3:n]) + 1
  repeat {
    if (length(idx) < 2) break
    drop = NA
    for (i in seq_len(length(idx) - 1)) {
      low = min(y[idx[i]], y[idx[i+1]])
      valley = min(y[idx[i]:idx[i+1]])
      if (low - valley < dip * low) {
        drop = ifelse(y[idx[i]] < y[idx[i+1]], i, i + 1)
        break
      }
    }
    if (is.na(drop)) break
    idx = idx[-drop]
  }
  tibble(x=gx[idx], h=y[idx])
}

# Clonal 1:1 VAF peak: the highest-VAF mode holding at least a quarter of the
# tallest peak's density.
clonal_peak = function(vaf) {
  vaf = vaf[is.finite(vaf) & vaf > 0]
  if (length(vaf) < 50) return(NA_real_)
  m = find_modes(vaf)
  if (nrow(m) == 0) return(NA_real_)
  max(m[["x"]][m[["h"]] >= 0.25 * max(m[["h"]])])
}

# Anchor the fitted beta component to the expected single-copy clonal VAF.
select_mobster_clonal_peak = function(beta_means, expected_vaf, anchor_vaf, anchor_n,
                                      tolerance=0.05, ambiguity=0.01) {
  unavailable = function(note) list(v_clonal=NA_real_, peak_note=note)
  if (!is.finite(expected_vaf) || expected_vaf <= 0 || expected_vaf > 0.5)
    return(unavailable("expected clonal VAF unavailable"))
  candidates = sort(unique(beta_means[is.finite(beta_means) & beta_means > 0 & beta_means < 1]))
  distance = abs(candidates - expected_vaf)
  near = candidates[distance <= tolerance]
  plausible = if (length(near)) {
    near[abs(near - expected_vaf) <= min(abs(near - expected_vaf)) + ambiguity]
  } else {
    candidates[distance <= 2 * tolerance]
  }
  if (length(near) && length(plausible) == 1L)
    return(list(v_clonal=plausible, peak_note="selected by expected clonal VAF"))

  if (is.finite(anchor_n) && anchor_n >= 50L && is.finite(anchor_vaf) &&
      abs(anchor_vaf - expected_vaf) <= 2 * tolerance) {
    supported = plausible[abs(plausible - anchor_vaf) <= tolerance / 2]
    if (length(supported)) {
      supported = supported[abs(supported - anchor_vaf) <= min(abs(supported - anchor_vaf)) + ambiguity]
      if (length(supported) == 1L)
        return(list(v_clonal=supported, peak_note="selected with tool clonal cluster"))
    }
  }
  if (!length(near)) return(unavailable("no supported MOBSTER beta component near expected clonal VAF"))
  unavailable("ambiguous MOBSTER clonal beta components")
}

# q_mode: bootstrap share of resamples in which a KDE mode, assigned to the
# nearest cluster centre, falls inside the cluster's interquartile range.
mode_support = function(df) {
  centres = df %>%
    group_by(cluster) %>%
    summarise(centre=median(x), q1=quantile(x, .25), q3=quantile(x, .75), n=n(), .groups="drop")
  own_peak = function(xs) {
    m = find_modes(xs)[["x"]]
    if (length(m) == 0) return(rep(FALSE, nrow(centres)))
    nearest = sapply(m, function(v) which.min(abs(centres[["centre"]] - v)))
    sapply(seq_len(nrow(centres)), function(j) {
      any(nearest == j & m >= centres[["q1"]][j] & m <= centres[["q3"]][j])
    })
  }
  hits = matrix(replicate(num("qmode_bootstrap"), own_peak(sample(df[["x"]], replace=TRUE))),
                nrow=nrow(centres))
  centres %>%
    mutate(q_mode=ifelse(n >= 3, rowMeans(hits), NA_real_)) %>%
    select(cluster, q_mode)
}

# q_fit: total-variation distance between the observed VAF histogram and the
# VAF histogram predicted by the fit at the observed depths.
fit_tv = function(DP, NV, p) {
  ok = is.finite(p) & is.finite(DP) & is.finite(NV) & DP > 0
  DP = DP[ok]
  NV = NV[ok]
  p = pmin(pmax(p[ok], 1e-9), 1 - 1e-9)
  if (length(DP) < 50) return(c(tv=NA_real_, tv_noise=NA_real_))
  w = num("qfit_bin_width")
  lowers = seq(0, 1 - w / 2, by=w)
  K = length(lowers)
  cdf = sapply(lowers[-1], function(b) mean(pbinom(ceiling(b * DP - 1e-9) - 1, DP, p)))
  expected = diff(c(0, cdf, 1))
  hist_of = function(nv) tabulate(findInterval(nv / DP, lowers), nbins=K) / length(DP)
  tv = 0.5 * sum(abs(hist_of(NV) - expected))
  tv_noise = mean(replicate(10, 0.5 * sum(abs(hist_of(rbinom(length(DP), DP, p)) - expected))))
  c(tv=tv, tv_noise=tv_noise)
}

fit_converged = function(fit) {
  if (!is.list(fit)) return(NA)
  for (k in c("converged", "convergence")) {
    if (!is.null(fit[[k]])) return(isTRUE(as.logical(fit[[k]][1])))
  }
  if (!is.null(fit[["status"]])) {
    status = paste(fit[["status"]], collapse=" ")
    return(grepl("converge", status, ignore.case=TRUE) && !grepl("not", status, ignore.case=TRUE))
  }
  NA
}
