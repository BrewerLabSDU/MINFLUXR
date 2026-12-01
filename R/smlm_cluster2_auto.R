## -----------------------------------------------------------------------------
## R/smlm_cluster2_auto.R  -  Median Clustering: per-file eps / minPts
## -----------------------------------------------------------------------------
## PURPOSE
##   Suggest a DBSCAN eps and minPts for Median Clustering from the data itself,
##   and let each file keep its own pair.
##
##   The calibration is the one behind the Hotspots panel's "largest focus"
##   (calibrate_dbscan_eps, R/smlm_hotspots.R), applied to the Median Clustering
##   units: for each candidate minPts, the eps is the largest at which the same
##   number of units placed uniformly at random in the field of view the data
##   covers would be grouped at most `target` of the time. The suggestion is the
##   minPts that finds the most groups bigger than the largest group the random
##   patterns produce at the same settings (the "largest focus" test, per group).
##
##   What the suggestion is: a starting point fitted to each file's density, so
##   the false-grouping rate is the same in every file. What it is not: one
##   physical scale for all files. In a dense file the calibrated eps is small,
##   in a sparse one large, so cluster size and shape measured with per-file
##   values are measured at a different scale in each file.
##
## WHAT LIVES HERE
##   cluster2_per_file_parse / _json ... the per-file table <-> the JSON setting
##   cluster2_params_for ............... eps2 / minpts2 that apply to one file
##   cluster2_unit_medians ............. the units Median Clustering groups
##   cluster2_autodetect ............... the calibration and the suggestion
## -----------------------------------------------------------------------------

# GOAL: the per-file table held in the `cluster2_per_file` setting (JSON) as a
#   data.frame(file, tag, eps2, minpts2). `tag` is the file's .dataset_tag, which
#   the clustering matches on; `file` is the name the user sees and the name a
#   saved settings file is matched by when it is loaded again.
cluster2_per_file_parse <- function(json) {
  empty <- data.frame(file = character(0), tag = character(0),
                      eps2 = numeric(0), minpts2 = integer(0), stringsAsFactors = FALSE)
  if (is.null(json) || !length(json) || is.na(json[1]) || !nzchar(trimws(json[1]))) return(empty)
  x <- tryCatch(jsonlite::fromJSON(json[1], simplifyDataFrame = TRUE), error = function(e) NULL)
  if (!is.data.frame(x) || !nrow(x) || !all(c("file", "eps2", "minpts2") %in% names(x)))
    return(empty)
  data.frame(file = as.character(x$file),
             tag = if ("tag" %in% names(x)) as.character(x$tag) else NA_character_,
             eps2 = as.numeric(x$eps2), minpts2 = as.integer(round(as.numeric(x$minpts2))),
             stringsAsFactors = FALSE)
}

# GOAL: the inverse of cluster2_per_file_parse: "" for an empty table, so a
#   session without per-file values has the same settings key as before.
cluster2_per_file_json <- function(tab) {
  if (is.null(tab) || !nrow(tab)) return("")
  tab <- tab[order(tab$file), c("file", "tag", "eps2", "minpts2"), drop = FALSE]
  as.character(jsonlite::toJSON(tab, dataframe = "rows", digits = NA, na = "null"))
}

# GOAL: the eps2 and minPts Median Clustering uses for one file: the file's own
#   pair when the per-file table has an entry for its .dataset_tag, else the
#   shared eps2 / minpts2. Every clustering call goes through here, so the main
#   plot and every batch panel use the same values for a file.
# ARGS  s   : settings (object, view or Shiny input)
#       df  : the file's data (only its .dataset_tag is read), or NULL
#       tag : the tag itself, instead of df
# RETURNS list(eps2, minpts2, source = "shared" | "file", file)
cluster2_params_for <- function(s, df = NULL, tag = NULL) {
  s <- as_smlm_settings(s)
  out <- list(eps2 = s$eps2, minpts2 = s$minpts2, source = "shared", file = NA_character_)
  pf <- cluster2_per_file_parse(s$cluster2_per_file)
  if (!nrow(pf)) return(out)
  if (is.null(tag) && is.data.frame(df) && ".dataset_tag" %in% names(df)) {
    t <- df$.dataset_tag[!is.na(df$.dataset_tag)]
    if (length(t)) tag <- as.character(t[1])
  }
  if (is.null(tag)) return(out)
  i <- match(tag, pf$tag)
  if (is.na(i) || !is.finite(pf$eps2[i]) || !is.finite(pf$minpts2[i])) return(out)
  list(eps2 = pf$eps2[i], minpts2 = max(4L, pf$minpts2[i]), source = "file", file = pf$file[i])
}

# GOAL: the points Median Clustering groups: one median per de-blinked molecule
#   when de-blinking has run, else one per trace, with its channel. Same
#   construction as the secondary step of apply_clustering_pipeline().
# ARGS  df : data after the clustering pipeline (needs x, y, tid; cluster and
#            channel when present)
# RETURNS data.frame(x, y, z, channel)
cluster2_unit_medians <- function(df) {
  if (!is.data.frame(df) || !nrow(df)) return(NULL)
  z  <- if ("z" %in% names(df)) df$z else rep(0, nrow(df))
  ch <- if ("channel" %in% names(df)) df$channel else rep(1L, nrow(df))
  use_primary <- "cluster" %in% names(df) && any(!is.na(df$cluster) & df$cluster > 0L)
  if (use_primary) {
    ok <- !is.na(df$cluster) & df$cluster > 0L
    key <- df$cluster[ok]
  } else {
    ok <- rep(TRUE, nrow(df))
    key <- df$tid
  }
  g <- split(which(ok), key)                                   # rows of each unit
  med <- function(v) vapply(g, function(ix) stats::median(v[ix], na.rm = TRUE), numeric(1))
  out <- data.frame(x = med(df$x), y = med(df$y), z = med(z),
                    channel = vapply(g, function(ix) ch[ix[1]], ch[1]),
                    stringsAsFactors = FALSE)
  out[is.finite(out$x) & is.finite(out$y) & is.finite(out$z), , drop = FALSE]
}

# GOAL: suggest eps and minPts for Median Clustering on one file.
#
# HOW
#   1. For every channel, `nsim` random patterns: the channel's unit count placed
#      uniformly in `box` (the field of view the data covers). The same patterns
#      are reused for every eps and minPts, so the comparison between candidates
#      is not blurred by fresh random draws.
#   2. For each minPts in `minpts_grid`, the calibrated eps is the largest eps at
#      which the random patterns put at most `target` of their units into
#      groups, found by bisection on a log scale to 1 nm. With several channels
#      the smallest channel eps is used, so no channel exceeds the target.
#   3. The real units are grouped at that (eps, minPts) and each group is
#      compared with the 95th percentile of the largest group in the random
#      patterns. The score is the number of real groups bigger than that, the
#      "largest focus" test applied to every group. The suggestion is the minPts
#      with the highest score (the smaller minPts on a tie). The grouping runs through run_cluster2_grouping() with the user's
#      other Median Clustering options (prefilter, core only, prune, minimum
#      members), so the calibration sees what the clustering will do.
#
# WHY THIS SCORE (simulated Gaussian clusters in uniform background, 5 scenarios:
#   0-30 clusters of 12-60 members, 300-3000 background units)
#   Every candidate keeps random grouping at 5%, but a larger minPts comes with a
#   larger eps, which pulls background into real groups as border points and
#   merges neighbouring groups: background grouped 5% at minPts 4 and up to 49% at
#   minPts 25, with every real member recovered either way. Scoring grouped units
#   therefore always chose the largest minPts. The number of groups bigger than
#   chance falls when groups merge and is 0 when nothing is clustered; it chose
#   minPts 4 in every scenario (14/15, 16/15, 29/30 and 10/10 true groups found,
#   none in the scenario without clusters).
#
# ARGS  units   : data.frame(x, y, z, channel), from cluster2_unit_medians()
#       box     : 2 x 3 matrix of x, y, z ranges (rows min, max)
#       opts    : list of run_cluster2_grouping extras (prefilter, prefilter_r,
#                 prefilter_min, prune, prune_tol, core_only, min_members)
#       target  : accepted fraction of random units grouped (0.05)
#       nsim    : random patterns per channel
# RETURNS list(best = one-row data.frame, scan = data.frame per minPts) or NULL.
#   Columns: minpts, eps, n_groups, n_beyond (groups bigger than chance),
#   largest, null_largest95, real_frac, null_frac, n_units.
cluster2_autodetect <- function(units, box, opts = list(),
                                minpts_grid = c(4L, 5L, 6L, 8L, 10L, 12L, 15L, 20L, 25L),
                                target = 0.05, nsim = 10L) {
  if (!is.data.frame(units) || nrow(units) < 5L) return(NULL)
  P_all <- as.matrix(units[, c("x", "y", "z")])
  chans <- split(seq_len(nrow(units)), units$channel)
  chans <- chans[lengths(chans) >= 5L]
  if (!length(chans)) return(NULL)
  span <- pmax(box[2, ] - box[1, ], 0)
  diag_nm <- max(sqrt(sum(span^2)), 10)
  nsim <- max(3L, as.integer(nsim))

  group <- function(P, eps, mp) run_cluster2_grouping(
    P, method = "dbscan", eps = eps, minPts = mp,
    prefilter = isTRUE(opts$prefilter), prefilter_r = opts$prefilter_r,
    prefilter_min = opts$prefilter_min, prune = isTRUE(opts$prune),
    prune_tol = opts$prune_tol %||% 2, core_only = isTRUE(opts$core_only),
    min_members = opts$min_members %||% 0)

  # Random patterns, fixed for the whole scan (common random numbers).
  nulls <- lapply(chans, function(ix) lapply(seq_len(nsim), function(i)
    cbind(stats::runif(length(ix), box[1, 1], box[2, 1]),
          stats::runif(length(ix), box[1, 2], box[2, 2]),
          stats::runif(length(ix), box[1, 3], box[2, 3]))))
  null_frac <- function(k, eps, mp)
    mean(vapply(nulls[[k]], function(Q) mean(group(Q, eps, mp) > 0L), numeric(1)))

  # Largest eps with null_frac <= target, by bisection on log(eps) to 2%.
  # Bracket first: at the eps where `target` of random units are core points,
  # at least that many are grouped (cores plus borders), so it is an upper
  # bound; a third of it is nearly always below, which saves most iterations.
  calib_eps <- function(k, mp) {
    kd <- unlist(lapply(nulls[[k]], function(Q) dbscan::kNNdist(Q, k = mp - 1L)))
    hi <- min(diag_nm, max(2, unname(stats::quantile(kd, target))) * 1.05)
    lo <- max(1, hi / 3)
    if (null_frac(k, hi, mp) <= target) {                # bound did not hold: widen up
      while (hi < diag_nm && null_frac(k, hi, mp) <= target) {
        lo <- hi
        hi <- min(diag_nm, hi * 2)
      }
      if (null_frac(k, hi, mp) <= target) return(hi)     # random never groups: no cap
    }
    while (lo > 1 && null_frac(k, lo, mp) > target) {
      hi <- lo
      lo <- max(1, lo / 3)
    }
    if (null_frac(k, lo, mp) > target) return(lo)
    while (hi / lo > 1.02) {
      mid <- sqrt(lo * hi)
      if (null_frac(k, mid, mp) <= target) lo <- mid else hi <- mid
    }
    lo
  }

  n_min <- min(lengths(chans))
  grid <- sort(unique(as.integer(minpts_grid)))
  grid <- grid[grid >= 4L & grid <= max(4L, floor(n_min / 2))]
  if (!length(grid)) return(NULL)

  rows <- lapply(grid, function(mp) {
    eps <- floor(min(vapply(seq_along(chans), function(k) calib_eps(k, mp), numeric(1))))
    eps <- max(eps, 1)
    cls  <- lapply(chans, function(ix) group(P_all[ix, , drop = FALSE], eps, mp))
    real <- unlist(cls)
    # Group ids repeat across channels; count each channel's groups separately.
    sizes <- unlist(lapply(cls, function(cl)
      if (any(cl > 0L)) tabulate(cl[cl > 0L]) else integer(0)))
    sizes <- sizes[sizes > 0L]
    nf <- mean(vapply(seq_along(chans), function(k) null_frac(k, eps, mp), numeric(1)))
    nl <- unlist(lapply(seq_along(chans), function(k) vapply(nulls[[k]], function(Q) {
      cl <- group(Q, eps, mp); if (any(cl > 0L)) max(tabulate(cl[cl > 0L])) else 0
    }, numeric(1))))
    nl95 <- unname(stats::quantile(nl, 0.95))
    data.frame(minpts = mp, eps = eps, n_groups = length(sizes),
               n_beyond = sum(sizes > nl95),
               largest = if (length(sizes)) max(sizes) else 0L,
               null_largest95 = nl95, real_frac = mean(real > 0L), null_frac = nf,
               n_units = nrow(units))
  })
  scan <- do.call(rbind, rows)
  best <- scan[order(-scan$n_beyond, scan$minpts), , drop = FALSE][1, , drop = FALSE]
  list(best = best, scan = scan, target = target, box = box)
}
