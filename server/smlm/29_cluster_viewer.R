## ─────────────────────────────────────────────────────────────────────────────
## server/smlm/29_cluster_viewer.R  -  panel: Single Cluster Analysis
## ─────────────────────────────────────────────────────────────────────────────
## Part of smlm_server(). Not a standalone script: its statements are evaluated in
## the server function's environment, in file-name order (server/parts.R).
##
## Inspects one Median Cluster at a time: snapshot of the clusters to browse,
## the current cluster, xy/xz/yz projections, 3D and PCA views, the optional
## shape fits with model selection, counts per shell from the centre with matched
## filled and shell references, and within-cluster nearest neighbours. Input ids
## keep the historical viewer_* prefix so saved settings and tests stay valid.
##
## INTERFACE (generated: Rscript tools/server_map.R --headers; do not edit by hand)
##   DEFINES for other parts:
##     (nothing)
##   READS from other parts:
##     01_view_upload: smlm_file_store
##     23_prepared_cache: cluster2_label, deblink_on, prepared_df
##     35_hollowness: hollow_label_for
## END INTERFACE
## ─────────────────────────────────────────────────────────────────────────────

## ── Single Cluster Analysis (formerly Cluster Viewer) ──────────────────────────────────
# Inspect one Median Cluster structure at a time. A Run button snapshots the
# clusters; Prev/Next and view options then work on that snapshot, so it does
# not refresh on filter/plot changes until Run is pressed again.
# MLE best-fit via mle_fit_*; overlay from the fitted parameters.
#
# SPANS EVERY LOADED FILE, not just the plotted one. Median Clustering is a
# global setting that applies to all loaded datasets, so the viewer was the odd
# one out in reading only plottable_data(): with eight files loaded and the
# active one a non-clustering control, it reported "no Median Clusters" and
# refused to open - while seven other files were full of them.
#
# Cluster IDs are only unique WITHIN a file, so structures are keyed by
# file + id (`.vkey`). Without that, cluster 3 of file A and cluster 3 of file B
# would be the same entry and the viewer would show their points merged.
viewer_snapshot <- reactiveVal(NULL)   # list(df, ids, keys) captured on Run
viewer_idx      <- reactiveVal(1L)

observeEvent(input$run_viewer, {
  all_files <- !isTRUE(input$viewer_active_only)
  store <- smlm_file_store()
  if (!length(store)) { showNotification("No files loaded.", type = "warning")
                        viewer_snapshot(NULL); return() }

  nms <- names(store)
  if (!all_files) {
    af <- input$active_file
    nms <- if (!is.null(af) && af %in% nms) af else nms[1]
  }

  s_now <- smlm_settings_from_input(input)              # settings the references follow
  parts <- list(); skipped <- character(0); units <- list(); nps <- list()
  withProgress(message = "Loading Median Clusters...", value = 0, {
    for (i in seq_along(nms)) {
      nm <- nms[[i]]
      incProgress(1 / length(nms), detail = nm)
      d <- tryCatch(prepared_df(nm, needs_cluster = TRUE), error = function(e) NULL)
      if (is.null(d) || !nrow(d) || !"cluster2" %in% names(d)) { skipped <- c(skipped, nm); next }

      # Every unit of the file (in a cluster or not), as one median point. The
      # panel draws the ones near the selected cluster in grey, for context.
      ucol <- if (deblink_on() && "cluster" %in% names(d) &&
                  any(!is.na(d$cluster) & d$cluster > 0L)) "cluster" else "tid"
      du <- if (ucol == "cluster") d[!is.na(d$cluster) & d$cluster > 0L, , drop = FALSE] else d
      if (!"z" %in% names(du)) du$z <- 0
      units[[nm]] <- du %>%
        dplyr::group_by(.data[[ucol]]) %>%
        dplyr::summarise(x = stats::median(x, na.rm = TRUE), y = stats::median(y, na.rm = TRUE),
                         z = stats::median(z, na.rm = TRUE),
                         cluster2 = dplyr::first(cluster2), .groups = "drop") %>%
        dplyr::mutate(.vfile = nm) %>%
        dplyr::select(.vfile, cluster2, x, y, z)
      # Reference-model settings per channel (radial references and the NN floor),
      # computed on the whole file exactly as the Hollow or Filled panel does.
      for (pt in channel_parts(d, nm)) {
        ch <- if ("channel" %in% names(pt$df)) as.character(pt$df$channel[1]) else "1"
        nps[[paste0(nm, "#", ch)]] <- tryCatch(
          hollow_null_params(d, pt$df, s_now, deblink = deblink_on()), error = function(e) NULL)
      }

      d <- d[!is.na(d$cluster2) & d$cluster2 > 0L, , drop = FALSE]
      if (!nrow(d)) { skipped <- c(skipped, nm); next }
      d$.vfile <- nm
      d$.vkey  <- paste0(nm, "#", d$cluster2)
      parts[[nm]] <- d
    }
  })

  if (!length(parts)) {
    showNotification(sprintf("No Median Clusters in any loaded file. Enable %s and check the filters.",
                             cluster2_label()), type = "warning")
    viewer_snapshot(NULL); return()
  }
  df <- bind_rows_loose(parts)         # column types may differ between files
  keys <- df %>%
    dplyr::distinct(.vkey, .vfile, cluster2) %>%
    dplyr::arrange(.vfile, cluster2)

  viewer_snapshot(list(df = df, ids = keys$.vkey, keys = keys,
                       units = dplyr::bind_rows(units), np = nps))
  viewer_idx(1L)
  msg <- sprintf("Loaded %d Median Cluster structure(s) from %d file(s).",
                 nrow(keys), length(parts))
  if (length(skipped))
    msg <- paste0(msg, sprintf(" %d file(s) had none.", length(skipped)))
  showNotification(msg, type = "message", duration = 4)
})

viewer_ids <- reactive({ s <- viewer_snapshot(); if (is.null(s)) integer(0) else s$ids })

observeEvent(input$viewer_prev, {
  n <- length(viewer_ids()); if (!n) return()
  viewer_idx(((viewer_idx() - 2L) %% n) + 1L)   # wrap-around
})
observeEvent(input$viewer_next, {
  n <- length(viewer_ids()); if (!n) return()
  viewer_idx((viewer_idx() %% n) + 1L)
})

viewer_current <- reactive({
  s   <- viewer_snapshot()
  shiny::validate(shiny::need(!is.null(s) && length(s$ids) > 0,
    "Press 'Run / Load clusters' to load Median Cluster structures from the loaded files."))
  ids <- s$ids; n <- length(ids)
  idx <- min(max(viewer_idx(), 1L), n)
  key <- ids[idx]
  df  <- s$df
  # Subset on the file+id key, never on cluster2 alone - see the note on Run.
  sub <- df[df$.vkey == key, , drop = FALSE]
  id  <- sub$cluster2[1]
  src <- sub$.vfile[1]
  # THE UNIT FOLLOWS DE-BLINKING, like every other panel.
  #
  # This used to group by `tid` unconditionally, so the viewer showed - and the
  # shape fit consumed - trace-ID medians even with de-blinking switched on.
  # That is the same defect the tc2 isosurface had: one fluorophore reappears as
  # several trace IDs, so a molecule that blinked six times contributed six
  # points to the surface and one that blinked once contributed one. The fitted
  # shape then tracks BLINKING as much as geometry, and the long-lived molecules
  # pull hardest. De-blinking exists precisely to collapse that, and the viewer
  # was ignoring it.
  unit_col <- if (deblink_on() && "cluster" %in% names(sub) &&
                  any(!is.na(sub$cluster) & sub$cluster > 0L)) "cluster" else "tid"
  csub <- if (identical(unit_col, "cluster"))
    sub[!is.na(sub$cluster) & sub$cluster > 0L, , drop = FALSE] else sub

  # Photon budget summed over the UNIT (all localizations of the trace, or of the
  # whole de-blinked molecule). MINFLUX localization variance scales as
  # 1/photons and the unit's centroid averages its localizations, so the
  # centroid's variance goes as 1/sum(eco) - the inverse-variance weight for
  # that centroid IS its total photon count.
  cent <- csub %>% dplyr::group_by(.data[[unit_col]]) %>%
    dplyr::summarise(
      x = stats::median(x, na.rm = TRUE),
      y = stats::median(y, na.rm = TRUE),
      z = if ("z" %in% names(csub)) stats::median(z, na.rm = TRUE) else 0,
      w_eco = if ("eco" %in% names(csub)) sum(eco, na.rm = TRUE) else NA_real_,
      .groups = "drop")
  w <- cent$w_eco
  if (!length(w) || all(!is.finite(w)) || sum(w, na.rm = TRUE) <= 0) {
    w <- NULL                                   # no usable eco -> unweighted
  } else {
    w[!is.finite(w) | w <= 0] <- stats::median(w[is.finite(w) & w > 0])
  }
  zc    <- if ("z" %in% names(sub)) sub$z else rep(0, nrow(sub))
  cloud <- cbind(x = sub$x, y = sub$y, z = zc)
  cloud <- cloud[stats::complete.cases(cloud), , drop = FALSE]
  # Reference-model settings of this cluster's file and channel.
  chan <- if ("channel" %in% names(sub)) as.character(sub$channel[1]) else "1"
  np   <- s$np[[paste0(src, "#", chan)]]
  # Neighbouring units: same file, outside this cluster, within 1.5x the
  # cluster's largest distance from its centroid.
  mm  <- as.matrix(cent[, c("x", "y", "z")])
  ctr <- colMeans(mm)
  rmax <- max(sqrt(rowSums(sweep(mm, 2, ctr)^2)), 1)
  nb <- if (!is.null(s$units)) {
    u <- s$units[s$units$.vfile == src & (is.na(s$units$cluster2) | s$units$cluster2 != id), , drop = FALSE]
    d <- sqrt((u$x - ctr[1])^2 + (u$y - ctr[2])^2 + (u$z - ctr[3])^2)
    as.matrix(u[is.finite(d) & d <= 1.5 * rmax, c("x", "y", "z"), drop = FALSE])
  } else NULL
  list(idx = idx, n = n, id = id, file = src, sub = sub,
       unit = unit_col, np = np, nb = nb,
       mat = as.matrix(cent[, c("x", "y", "z")]),
       w_eco = w,
       cloud = cloud)
})

# Full MLE fit (optim orthogonal-distance) of all 5 shapes to the trace-median
# centroids - same pathway the Display tab uses when fit_method = "mle", not
# the heuristic moment-based geometry. Returns RMSDs, best (min-RMSD) shape and
# the fitted parameters (used to draw the overlay).
# Heavy part: the 5 MLE fits + RMSD + AIC/AICc/BIC. Independent of the ranking
# criterion, so switching AICc<->BIC<->RMSD does NOT re-run the optimisers.
viewer_fit_core <- reactive({
  if (!isTRUE(input$viewer_enable_fit)) return(NULL)   # inspect-only unless fitting enabled
  cur <- viewer_current()
  X   <- cur$mat
  if (nrow(X) < 4) return(NULL)
  turns <- input$helix_turns %||% 3
  cargs <- tryCatch(build_center_args(
    X, mode = input$mle_center_mode %||% "free", lambda = input$mle_center_lambda %||% 0.1),
    error = function(e) list())

  # Inverse-variance (photon) weighting. The default iid-isotropic assumption is
  # wrong in detail for MINFLUX: precision varies with photon count, so a
  # 50-photon trace should not pull the surface as hard as a 5000-photon one.
  # w_i = total eco of trace i (see viewer_current). n_eff is Kish's effective
  # sample size - it exposes the cost of weighting, i.e. whether a couple of very
  # bright traces are now carrying the fit.
  W <- if (isTRUE(input$viewer_weight_eco)) cur$w_eco else NULL
  n_eff <- if (!is.null(W)) sum(W)^2 / sum(W^2) else nrow(X)

  fitS <- tryCatch(do.call(mle_fit_sphere,    c(list(X = X, w = W), cargs)), error = function(e) NULL)
  fitE <- tryCatch(do.call(mle_fit_ellipsoid, c(list(X = X, w = W), cargs)), error = function(e) NULL)
  fitH <- tryCatch(do.call(mle_fit_helix,     c(list(X = X, w = W, turns_hint = turns), cargs)), error = function(e) NULL)
  fitR <- tryCatch(do.call(mle_fit_ring,      c(list(X = X, w = W), cargs)), error = function(e) NULL)
  fitA <- tryCatch(do.call(mle_fit_arc,       c(list(X = X, w = W), cargs)), error = function(e) NULL)

  # Weighted RMSD: sqrt(sum(w*d^2)/sum(w)). With W = NULL this is the plain RMSD.
  rmsd_of <- function(d) {
    ok <- is.finite(d)
    if (!any(ok)) return(NA_real_)
    ww <- if (is.null(W)) rep(1, length(d)) else W
    sqrt(sum(ww[ok] * d[ok]^2) / sum(ww[ok]))
  }
  rS <- if (!is.null(fitS)) rmsd_of(as.numeric(mle_project_sphere(X, fitS$center, fitS$radius)$dist)) else NA_real_
  rE <- if (!is.null(fitE)) rmsd_of(as.numeric(mle_project_ellipsoid(X, fitE$center, fitE$axes, fitE$R)$dist)) else NA_real_
  rR <- if (!is.null(fitR)) rmsd_of(as.numeric(mle_project_ring(X, fitR$center, fitR$normal, fitR$radius)$dist)) else NA_real_
  rA <- if (!is.null(fitA)) rmsd_of(as.numeric(mle_project_arc(X, fitA$center, fitA$normal, fitA$radius, fitA$t_center, fitA$arc_half)$dist)) else NA_real_
  rH <- NA_real_
  if (!is.null(fitH) && !is.null(fitH$t)) {
    t_h <- .project_t_helix(X, fitH$center, fitH$axis, fitH$radius, fitH$pitch, fitH$phi0,
                            t0 = fitH$t, check_neighbors = TRUE)
    H_h <- t(vapply(t_h, .helix_point, numeric(3),
                    c = fitH$center, u = fitH$axis, r = fitH$radius, p = fitH$pitch, phi0 = fitH$phi0))
    rH <- rmsd_of(sqrt(rowSums((X - H_h)^2)))
  }
  rmsd <- c(sphere = rS, ellipsoid = rE, helix = rH, ring = rR, arc = rA)

  # ── model selection: AIC / AICc / BIC under isotropic Gaussian residuals ─────
  # sigma^2_hat = RMSD^2, so -2logL = n*log(2*pi*sigma2) + n. k = geometric DOF + 1
  # (the variance). AICc adds the small-sample correction and -> Inf when a model
  # has too few points to estimate (n <= k+1), which refuses over-parameterised fits.
  # When photon-weighted, point i has variance sigma^2/w_i and -2logL gains a
  # -sum(log w_i) term - identical for every shape (same weights), so it cancels in
  # every AIC/AICc/BIC *difference*. The criteria stay comparable across shapes;
  # only their absolute values shift, so never compare them across weighting modes.
  n   <- nrow(X)
  pk  <- c(sphere = 4, ellipsoid = 9, helix = 8, ring = 6, arc = 8)  # geometric DOF
  shp <- names(rmsd)
  M <- t(vapply(shp, function(s) {
    r <- rmsd[[s]]
    if (!is.finite(r)) return(c(rmsd = r, aic = NA_real_, aicc = NA_real_, bic = NA_real_, params = pk[[s]]))
    sigma2 <- max(r, 1e-6)^2
    k    <- pk[[s]] + 1L                       # + variance parameter
    n2ll <- n * log(2 * pi) + n * log(sigma2) + n
    aic  <- n2ll + 2 * k
    aicc <- if (n - k - 1L > 0) aic + (2 * k * (k + 1)) / (n - k - 1L) else Inf
    bic  <- n2ll + k * log(n)
    c(rmsd = r, aic = aic, aicc = aicc, bic = bic, params = pk[[s]])
  }, numeric(5)))
  rownames(M) <- shp

  list(rmsd = rmsd, M = M, n = n,
       weighted = !is.null(W), n_eff = n_eff,
       fits = list(sphere = fitS, ellipsoid = fitE, helix = fitH, ring = fitR, arc = fitA))
})

# Cheap part: pick the best shape for the chosen criterion (just a which.min).
viewer_fit <- reactive({
  core <- viewer_fit_core()
  if (is.null(core)) return(NULL)
  M <- core$M
  crit_col <- switch(input$viewer_rank %||% "aicc",
                     aicc = "aicc", bic = "bic", rmsd = "rmsd", "aicc")
  pick_best <- function(col) {
    v <- M[, col]; v[!is.finite(v)] <- Inf
    if (all(!is.finite(v))) return(NA_character_)
    rownames(M)[which.min(v)]
  }
  best <- pick_best(crit_col)
  if (is.na(best) && crit_col == "aicc") best <- pick_best("aic")   # tiny clusters
  if (is.na(best)) best <- pick_best("rmsd")
  c(core, list(best = best, criterion = crit_col))
})



output$viewer_header <- renderText({
  cur  <- viewer_current()
  vf   <- viewer_fit()
  best <- if (!is.null(vf)) vf$best else NA_character_
  rb   <- if (!is.null(vf) && !is.na(best)) as.numeric(vf$rmsd[[best]]) else NA_real_
  crit <- toupper(if (!is.null(vf)) vf$criterion else "aicc")
  wtxt <- if (!is.null(vf) && isTRUE(vf$weighted))
    sprintf("   |   photon-weighted (n_eff %.1f of %d)", vf$n_eff, vf$n) else ""
  unit_lbl <- if (identical(cur$unit, "cluster")) "de-blinked molecules" else "trace IDs"
  sprintf("Cluster %d / %d   |   %s   |   id %d   |   %d %s%s%s",
          cur$idx, cur$n, cur$file %||% "?", cur$id, nrow(cur$mat), unit_lbl,
          if (is.finite(rb)) sprintf("   |   best MLE fit (%s): %s (%sRMSD %.1f nm)", crit, best,
                                     if (!is.null(vf) && isTRUE(vf$weighted)) "weighted " else "", rb) else "",
          wtxt)
})

output$viewer_rmsd_table <- renderTable({
  vf <- viewer_fit()
  shiny::validate(shiny::need(!is.null(vf), "Need >= 4 traces for shape fitting."))
  M      <- vf$M
  shapes <- rownames(M)
  fnum   <- function(v) ifelse(is.finite(v), round(v, 1), NA_real_)
  data.frame(
    Shape        = shapes,
    params       = as.integer(M[, "params"]),
    `RMSD (nm)`  = round(M[, "rmsd"], 2),
    AICc         = fnum(M[, "aicc"]),
    BIC          = fnum(M[, "bic"]),
    Best         = ifelse(shapes == vf$best, "<-- best", ""),
    check.names  = FALSE
  )
}, striped = TRUE, spacing = "xs")

# =============================================================================
# SINGLE CLUSTER ANALYSIS: centre, radii, references, points
# =============================================================================

# GOAL: the radial analysis of the selected cluster: the centre (sphere fit by
#   default), each member's distance from it, the summary statistics, and,
#   when asked, the filled-ball and thin-shell references simulated for THIS
#   cluster with the same label preset, de-blink merge, Median Clustering and
#   centre (hollow_test with one cluster; seeded, so it is stable per cluster).
#   Members are the analysis unit: de-blinked molecules when de-blinking is on,
#   else trace IDs, as in every other Median-Cluster panel.
viewer_radial <- reactive({
  cur <- viewer_current()
  X   <- cur$mat
  shiny::validate(shiny::need(nrow(X) >= 3, "Need at least 3 members for a radial profile."))
  np     <- cur$np
  use_z  <- if (!is.null(np)) isTRUE(np$use_z) else TRUE
  centre <- input$viewer_centre %||% "sphere"
  os <- hollow_object_stats(X, rep(1L, nrow(X)), use_z, centre)
  C  <- os$centre[1, ]
  ctr <- c(C[1], C[2], if (length(C) >= 3) C[3] else stats::median(X[, 3]))   # 2-D: keep data z
  r_nm <- os$r_norm[[1]] * os$stats$rms                         # member radii in nm
  # All three candidate centres, so the views can show where the unselected
  # ones sit relative to the chosen one (rows sphere / mean / geomed).
  alt <- t(vapply(c("sphere", "mean", "geomed"), function(m) {
    Cm <- hollow_object_stats(X, rep(1L, nrow(X)), use_z, m)$centre[1, ]
    c(Cm[1], Cm[2], if (length(Cm) >= 3) Cm[3] else ctr[3])
  }, numeric(3)))
  refs <- NULL
  if (isTRUE(input$viewer_refs) && nrow(X) >= 5 && !is.null(np)) {
    withProgress(message = "Simulating references for this cluster...", value = 0.5, {
      refs <- tryCatch(
        hollow_test(data.frame(cluster2 = 1L, x = X[, 1], y = X[, 2], z = X[, 3]),
                    hollow_label_for("viewer"), sig_c = np$sig_c, thr = np$thr, w = np$w,
                    use_z = use_z, c2 = np$c2, unit = np$unit, min_members = 5L,
                    n_prop = 300L, centre = centre),
        error = function(e) NULL)
    })
  }
  list(r_nm = r_nm, stats = os$stats, centre = unname(ctr), centres = alt,
       centre_method = centre, refs = refs, use_z = use_z, np = np)
})

# GOAL: ring radii for the 2D views, evenly spaced at a multiple of the radial
#   bin width so each band between two rings matches bars of the counts-per-shell
#   histogram. The step doubles, triples, ... until at most max_rings rings
#   reach the outermost member.
.viewer_ring_radii <- function(r_nm, bw, max_rings = 6L) {
  top  <- max(r_nm, bw)
  step <- bw * max(1, ceiling(top / (bw * max_rings)))   # a whole number of bins
  list(radii = seq(step, max(step, top), by = step), step = step, bins = step / bw)
}

.centre_labels <- c(sphere = "Sphere-fit centre", mean = "Centroid", geomed = "Geometric median")

# GOAL: the centre of the shape fit drawn as the overlay (the best by the chosen
#   ranking, or the shape picked in "Fit overlay"), as a 1 x 3 matrix with the
#   shape's name; NULL when shape fitting is off or no overlay is drawn. Shown
#   as a marker only: the radial analysis keeps the Centre control's centre,
#   because its references need the same centre estimator on every simulated
#   object, which these fits are too slow for.
.viewer_fit_centre <- function() {
  vf <- tryCatch(viewer_fit(), error = function(e) NULL)
  if (is.null(vf)) return(NULL)
  sel   <- input$viewer_fit_shape %||% "best"
  shape <- if (identical(sel, "none")) NA_character_ else if (identical(sel, "best")) vf$best else sel
  if (is.na(shape)) return(NULL)
  f <- vf$fits[[shape]]
  if (is.null(f) || length(f$center) < 3 || !all(is.finite(f$center[1:3]))) return(NULL)
  list(centre = matrix(as.numeric(f$center[1:3]), nrow = 1),
       label = sprintf("Fit centre (%s)", shape))
}

# GOAL: centre markers for a 2D view in centre-relative coordinates: the chosen
#   centre as a large black cross at (0, 0), the other two as small open grey
#   markers, so switching the Centre control visibly moves the points. The
#   "Show centre markers" checkbox hides them; the view stays centred.
.viewer_centre_markers <- function(f, rr, P, show_legend = TRUE) {
  if (!isTRUE(input$viewer_show_centres %||% TRUE)) return(f)
  others <- setdiff(rownames(rr$centres), rr$centre_method)
  op <- P(rr$centres[others, , drop = FALSE])
  fc <- .viewer_fit_centre()                        # the shape fit's centre, when fitting is on
  if (!is.null(fc)) {
    fp <- P(fc$centre)
    f <- f %>% plotly::add_markers(x = fp[, 1], y = fp[, 2], name = fc$label,
      text = fc$label, hoverinfo = "text", legendgroup = "fc", showlegend = show_legend,
      marker = list(symbol = "diamond-open", size = 11, color = .vc$fit, line = list(width = 2)))
  }
  f %>%
    plotly::add_markers(x = op[, 1], y = op[, 2], name = "Other centres",
                        text = .centre_labels[others], hoverinfo = "text",
                        legendgroup = "oc", showlegend = show_legend,
                        marker = list(symbol = "circle-open", size = 9, color = "#555",
                                      line = list(width = 1.5))) %>%
    plotly::add_markers(x = 0, y = 0, name = .centre_labels[[rr$centre_method]],
                        hoverinfo = "name", legendgroup = "cc", showlegend = show_legend,
                        marker = list(symbol = "cross-thin-open", size = 16, color = "black",
                                      line = list(width = 2.5)))
}

# GOAL: what the plots draw as points. "unit" = the analysis unit (de-blinked
#   molecules or trace medians) over faint localizations; "tid" = trace medians
#   over faint localizations; "loc" = the localizations themselves.
viewer_points <- function(cur) {
  mode <- input$viewer_points %||% "unit"
  unit_nm <- if (identical(cur$unit, "cluster")) "De-blinked molecules" else "Trace medians"
  if (identical(mode, "loc"))
    return(list(main = cur$cloud, main_name = "Localizations", faint = NULL))
  if (identical(mode, "tid")) {
    sub <- cur$sub
    zz  <- if ("z" %in% names(sub)) sub$z else rep(0, nrow(sub))
    g   <- split(seq_len(nrow(sub)), sub$tid)                 # rows of each trace
    tm  <- t(vapply(g, function(ix) c(stats::median(sub$x[ix]), stats::median(sub$y[ix]),
                                      stats::median(zz[ix])), numeric(3)))
    return(list(main = tm, main_name = "Trace medians", faint = cur$cloud))
  }
  list(main = cur$mat, main_name = unit_nm, faint = cur$cloud)
}

# Colours shared by every view of the panel.
.vc <- list(member = "#B2182B", faint = "rgba(178,24,43,0.18)", nb = "#9E9E9E",
            ring = "#6A8CC7", fit = "#D7301F")

# GOAL: one line of numbers under the header: size, roundness, and, with
#   references on, this cluster's ranks against the filled and shell references.
output$viewer_stats <- renderUI({
  rr <- tryCatch(viewer_radial(), error = function(e) NULL)
  if (is.null(rr)) return(NULL)
  st <- rr$stats
  ref_txt <- if (!is.null(rr$refs) && nrow(rr$refs$table)) {
    tb <- rr$refs$table[1, ]
    sprintf("   |   rank vs filled %.2f, vs shell %.2f (separability %.2f)",
            tb$rank_ball, tb$rank_shell, tb$sep_auc)
  } else ""
  tags$div(style = "font-size:0.85em; color:#444; margin:2px 0 6px;",
    sprintf("RMS radius %.0f nm   |   h = mean(r)/sd(r) %.1f   |   asphericity %.2f%s",
            st$rms, st$h, st$asph, ref_txt))
})

# GOAL: counts per shell from the centre, in nm, with the matched references.
output$viewer_radial_plot <- renderPlotly(build_viewer_radial_fig())

# GOAL: the figure behind viewer_radial_plot (a function, so tests can inspect it).
build_viewer_radial_fig <- function() {
  rr <- viewer_radial()
  bw <- max(1, as.numeric(input$viewer_bin_nm %||% 20))
  unit_lbl <- if (identical(viewer_current()$unit, "cluster")) "de-blinked molecules" else "trace IDs"
  refs <- rr$refs
  nb  <- if (!is.null(refs)) refs$null_r$ball[[1]] else list()
  ns  <- if (!is.null(refs)) refs$null_r$shell[[1]] else list()
  rms <- rr$stats$rms
  top <- max(c(rr$r_nm, if (length(ns)) unlist(ns) * rms,
               if (length(nb)) stats::quantile(unlist(nb) * rms, 0.99)), na.rm = TRUE)
  hh <- hollow_radial_hist(rr$r_nm, nb, ns, rms, seq(0, ceiling(top / bw) * bw + bw, by = bw))
  # Each reference is the expected count IN THE SAME BIN as a bar, so it is drawn
  # as a flat step from the bin's left edge to its right edge: x runs edge, edge
  # per bin and y repeats each bin's value twice. (A line shape on the bin
  # mid-points stepped half-way between bins, cut the first and last bins in
  # half, and filled the bands as one smoothed shape that did not match the bars.)
  sx   <- as.vector(rbind(hh$mid - bw / 2, hh$mid + bw / 2))
  step <- function(v) rep(v, each = 2)
  refs_on <- list(
    if (length(nb)) list(lo = hh$ball_lo, mid = hh$ball_mean, hi = hh$ball_hi, grp = "ball",
                         col = "rgb(31,119,180)",
                         name = "Filled, expected"),
    if (length(ns)) list(lo = hh$shell_lo, mid = hh$shell_mean, hi = hh$shell_hi, grp = "shell",
                         col = "rgb(90,90,90)",
                         name = "Thin shell, expected"))
  refs_on <- Filter(Negate(is.null), refs_on)
  fig <- plotly::plot_ly() %>%
    plotly::add_bars(x = hh$mid, y = hh$obs, width = bw * 0.92, name = "This cluster",
                     marker = list(color = .vc$member, opacity = 0.8),
                     hovertemplate = "%{x:.0f} nm: %{y}<extra></extra>")
  # The dashed step is the AVERAGE count of the simulated clusters in each bin.
  # Their 95% range is drawn as a whisker at the bin centre (filled slightly left,
  # shell slightly right): drawn as a shaded box it started at 0 for small counts
  # and read as a second set of bars. A whisker shares its line's legend entry,
  # so one click hides both.
  off <- c(ball = -0.18, shell = 0.18) * bw
  for (r in refs_on) {
    fig <- fig %>% plotly::add_lines(x = sx, y = step(r$mid), name = r$name, legendgroup = r$grp,
      line = list(color = r$col, dash = "dash", width = 1.5),
      hovertemplate = paste0(r$name, ", average: %{y:.1f}<extra></extra>"))
    k <- which(r$hi > 0)                              # bins where the reference expects anything
    if (length(k))
      fig <- fig %>% plotly::add_trace(type = "scatter", mode = "markers",
        x = hh$mid[k] + off[[r$grp]], y = r$mid[k], name = paste(r$name, "95% range"),
        legendgroup = r$grp, showlegend = FALSE,
        marker = list(color = r$col, size = 4),
        error_y = list(type = "data", symmetric = FALSE, array = r$hi[k] - r$mid[k],
                       arrayminus = r$mid[k] - r$lo[k], color = r$col, thickness = 1.2, width = 3),
        customdata = sprintf("%.0f to %.0f", r$lo[k], r$hi[k]),
        hovertemplate = paste0(r$name, ", 95% of simulated clusters: %{customdata}<extra></extra>"))
  }
  fig %>% plotly::layout(
    title = list(text = if (length(refs_on))
                   sprintf("Counts per %g nm shell (dashed: simulated average; whiskers: 95%% range)", bw)
                 else sprintf("Counts per %g nm shell", bw), font = list(size = 12)),
    xaxis = list(title = "Distance from cluster centre (nm)", rangemode = "tozero"),
    yaxis = list(title = paste0("Members (", unit_lbl, ")"), rangemode = "tozero"),
    bargap = 0, legend = list(orientation = "h", y = -0.3),
    margin = list(t = 40), paper_bgcolor = "white", plot_bgcolor = "white")
}

# GOAL: nearest-neighbour distances between the members of this cluster, with
#   the de-blink merge distance as the floor no two molecules can sit below.
output$viewer_nn_plot <- renderPlotly({
  cur <- viewer_current(); rr <- viewer_radial()
  X <- cur$mat
  shiny::validate(shiny::need(nrow(X) >= 3, "Need at least 3 members."))
  Xd  <- if (isTRUE(rr$use_z)) X else X[, 1:2, drop = FALSE]
  nn  <- as.numeric(dbscan::kNN(Xd, k = 1)$dist)            # distance to nearest member
  med <- stats::median(nn)
  shapes <- list(list(type = "line", x0 = med, x1 = med, y0 = 0, y1 = 1, yref = "paper",
                      line = list(color = "#333", dash = "dash", width = 1.5)))
  floor_txt <- ""
  if (identical(cur$unit, "cluster") && !is.null(rr$np) && isTRUE(is.finite(rr$np$thr))) {
    shapes <- c(shapes, list(list(type = "line", x0 = rr$np$thr, x1 = rr$np$thr, y0 = 0, y1 = 1,
                                  yref = "paper", line = list(color = "#E6A100", width = 3))))
    floor_txt <- sprintf(", merge floor %.1f nm", rr$np$thr)
  }
  unit_lbl <- if (identical(cur$unit, "cluster")) "de-blinked molecules" else "trace IDs"
  plotly::plot_ly(x = nn, type = "histogram", nbinsx = max(8L, min(30L, length(nn) %/% 2L)),
                  marker = list(color = .vc$member, opacity = 0.8,
                                line = list(color = "white", width = 0.5)),
                  hovertemplate = "%{x} nm: %{y}<extra></extra>") %>%
    plotly::layout(
      title = list(text = sprintf("NN: median %.0f nm%s", med, floor_txt), font = list(size = 12)),
      xaxis = list(title = sprintf("%s nearest-neighbour distance (nm)",
                                   if (isTRUE(rr$use_z)) "3D" else "2D"), rangemode = "tozero"),
      yaxis = list(title = paste0("Members (", unit_lbl, ")")),
      shapes = shapes, showlegend = FALSE, margin = list(t = 40),
      paper_bgcolor = "white", plot_bgcolor = "white")
})

# GOAL: xy, xz and yz projections side by side in coordinates relative to the
#   chosen centre, so the centre is always (0, 0) and switching the Centre
#   control moves the points. Members in colour, neighbours in grey, the chosen
#   centre as a cross, the other two centres as open markers, and dashed rings
#   at even steps of a whole number of radial bins. The three panels share one
#   half-width and a 1:1 aspect, so a round cluster looks round in every view.
build_viewer_proj_fig <- function(cur) {
  rr  <- viewer_radial()
  pts <- viewer_points(cur)
  ctr <- rr$centre
  rel <- function(P) if (is.null(P)) NULL else sweep(P, 2, ctr)   # centre-relative
  main <- rel(pts$main); faint <- rel(pts$faint)
  nbm  <- if (isTRUE(input$viewer_neighbours)) rel(cur$nb) else NULL
  cen  <- rel(rbind(rr$centres, .viewer_fit_centre()$centre))   # every centre stays in view
  bw   <- max(1, as.numeric(input$viewer_bin_nm %||% 20))
  rg   <- .viewer_ring_radii(rr$r_nm, bw)
  rings_shown <- isTRUE(input$viewer_show_rings %||% TRUE)
  rings <- if (rings_shown) rg$radii else numeric(0)
  # The half-width includes the rings even when they are hidden, so toggling
  # them does not change the zoom.
  half <- max(abs(rbind(main, faint, nbm, cen)), rg$radii) * 1.08   # common half-width
  pairs <- list(list(1L, 2L, "x (nm)", "y (nm)", "xy"), list(1L, 3L, "x (nm)", "z (nm)", "xz"),
                list(2L, 3L, "y (nm)", "z (nm)", "yz"))
  # Rings, ranges and titles go on EACH PANEL before subplot(): subplot()
  # rebuilds the combined layout and silently drops shapes added afterwards,
  # while panel shapes survive with their axis references remapped.
  rings_on <- function() lapply(rings, function(rad) list(
    type = "circle", xref = "x", yref = "y", x0 = -rad, x1 = rad, y0 = -rad, y1 = rad,
    line = list(color = .vc$ring, dash = "dash", width = 1)))
  panels <- lapply(seq_along(pairs), function(k) {
    a <- pairs[[k]][[1]]; b <- pairs[[k]][[2]]
    f <- plotly::plot_ly()
    if (!is.null(nbm) && nrow(nbm))
      f <- f %>% plotly::add_markers(x = nbm[, a], y = nbm[, b], name = "Not in cluster",
                                     legendgroup = "nb", showlegend = k == 1,
                                     marker = list(color = .vc$nb, size = 4, opacity = 0.7))
    if (!is.null(faint))
      f <- f %>% plotly::add_markers(x = faint[, a], y = faint[, b], name = "Localizations",
                                     legendgroup = "loc", showlegend = k == 1,
                                     marker = list(color = .vc$faint, size = 2.5))
    f <- f %>%
      plotly::add_markers(x = main[, a], y = main[, b], name = pts$main_name,
                          legendgroup = "main", showlegend = k == 1,
                          marker = list(color = .vc$member, size = 6,
                                        line = list(color = "white", width = 0.4)))
    .viewer_centre_markers(f, rr, function(P) rel(P)[, c(a, b), drop = FALSE],
                           show_legend = k == 1) %>%
      plotly::layout(shapes = rings_on(),
                     xaxis = list(title = sub("(nm)", "from centre (nm)", pairs[[k]][[3]], fixed = TRUE),
                                  range = c(-half, half), zeroline = FALSE),
                     yaxis = list(title = sub("(nm)", "from centre (nm)", pairs[[k]][[4]], fixed = TRUE),
                                  range = c(-half, half), zeroline = FALSE))
  })
  fig <- plotly::subplot(panels, nrows = 1, shareX = FALSE, shareY = FALSE,
                         titleX = TRUE, titleY = TRUE, margin = 0.06)
  # 1:1 aspect in every panel, so a round cluster looks round in each view.
  fig %>% plotly::layout(
    xaxis  = list(scaleanchor = "y",  scaleratio = 1),
    xaxis2 = list(scaleanchor = "y2", scaleratio = 1),
    xaxis3 = list(scaleanchor = "y3", scaleratio = 1),
    title  = list(text = if (rings_shown)
                    sprintf("Centred on the %s. Dashed rings every %g nm (%s)",
                            tolower(.centre_labels[[rr$centre_method]]), rg$step,
                            if (rg$bins == 1) "one radial bin"
                            else sprintf("%d radial bins", as.integer(rg$bins)))
                  else sprintf("Centred on the %s", tolower(.centre_labels[[rr$centre_method]])),
                  font = list(size = 11, color = "#555"), x = 0, xanchor = "left"),
    legend = list(orientation = "h", y = -0.25),
    margin = list(t = 40, b = 70),
    paper_bgcolor = "white", plot_bgcolor = "white")
}

output$viewer_plot <- renderPlotly({
  cur   <- viewer_current()
  mode  <- input$viewer_mode %||% "proj"
  if (identical(mode, "proj")) return(build_viewer_proj_fig(cur))
  # Points follow the Points control; the series name follows the unit, so the
  # legend cannot claim "trace medians" while showing de-blinked molecules.
  pts   <- viewer_points(cur)
  mat   <- pts$main
  cloud <- pts$faint
  unit_nm <- pts$main_name
  nbm   <- if (isTRUE(input$viewer_neighbours)) cur$nb else NULL

  vf    <- viewer_fit()
  sel   <- input$viewer_fit_shape %||% "best"
  shape <- if (sel == "none") NA_character_
           else if (sel == "best") { if (!is.null(vf)) vf$best else NA_character_ }
           else sel
  f          <- if (!is.na(shape) && !is.null(vf)) vf$fits[[shape]] else NULL
  is_surface <- !is.na(shape) && shape %in% c("sphere", "ellipsoid")
  is_curve   <- !is.na(shape) && shape %in% c("ring", "arc", "helix")
  fit_col    <- .vc$fit

  if (identical(mode, "pca")) {
    shiny::validate(shiny::need(nrow(cur$mat) >= 3, "Need >= 3 units for a PCA projection."))
    # PCA basis from the UNIT centroids so unit length (localization count)
    # does not weight the axes. Every point set is then projected onto that
    # basis about the CHOSEN centre, so (0, 0) is the same centre as in the
    # projections and the rings mean the same distances.
    rr   <- viewer_radial()
    pca  <- stats::prcomp(cur$mat, center = TRUE, scale. = FALSE)
    proj <- function(P) sweep(P, 2, rr$centre) %*% pca$rotation
    md   <- proj(mat)
    bw   <- max(1, as.numeric(input$viewer_bin_nm %||% 20))
    rg   <- .viewer_ring_radii(rr$r_nm, bw)
    fig  <- plotly::plot_ly()
    if (!is.null(nbm) && nrow(nbm)) { nbp <- proj(nbm)
      fig <- fig %>% plotly::add_markers(x = nbp[, 1], y = nbp[, 2], name = "Not in cluster",
        marker = list(color = .vc$nb, size = 4, opacity = 0.7)) }
    if (!is.null(cloud)) { cl <- proj(cloud)
      fig <- fig %>% plotly::add_markers(x = cl[, 1], y = cl[, 2],
        marker = list(color = .vc$faint, size = 3), name = "Localizations") }
    fig <- fig %>%
      plotly::add_markers(x = md[, 1], y = md[, 2],
        marker = list(color = .vc$member, size = 7, line = list(color = "white", width = 0.5)),
        name = unit_nm)
    if (!is.null(f) && is_curve) {
      cp <- .viewer_curve_points(f, shape)
      if (!is.null(cp)) { ps <- proj(cp)
        fig <- fig %>% plotly::add_trace(x = ps[, 1], y = ps[, 2],
          type = "scatter", mode = "lines",
          line = list(color = fit_col, width = 3), name = paste("Fit:", shape)) }
    } else if (!is.null(f) && is_surface) {
      mh <- .viewer_surface_mesh(f, shape)
      if (!is.null(mh)) { pv <- proj(mh$verts); h <- grDevices::chull(pv)
        poly <- pv[c(h, h[1]), , drop = FALSE]                # closed silhouette
        fig <- fig %>% plotly::add_trace(x = poly[, 1], y = poly[, 2],
          type = "scatter", mode = "lines", fill = "toself",
          fillcolor = "rgba(215,48,31,0.12)",
          line = list(color = fit_col, width = 3), name = paste("Fit:", shape)) }
    }
    fig <- .viewer_centre_markers(fig, rr, function(P) proj(P)[, 1:2, drop = FALSE])
    rings_shown <- isTRUE(input$viewer_show_rings %||% TRUE)
    rings <- if (!rings_shown) list() else lapply(rg$radii, function(rad) list(
      type = "circle", xref = "x", yref = "y", x0 = -rad, x1 = rad, y0 = -rad, y1 = rad,
      line = list(color = .vc$ring, dash = "dash", width = 1)))
    fig %>% plotly::layout(
      xaxis  = list(title = "PC1 from centre (nm)", scaleanchor = "y", scaleratio = 1,
                    zeroline = FALSE),
      yaxis  = list(title = "PC2 from centre (nm)", zeroline = FALSE),
      shapes = rings,
      title  = list(text = if (rings_shown)
                      sprintf("Centred on the %s. Dashed rings every %g nm",
                              tolower(.centre_labels[[rr$centre_method]]), rg$step)
                    else sprintf("Centred on the %s", tolower(.centre_labels[[rr$centre_method]])),
                    font = list(size = 11, color = "#555"), x = 0, xanchor = "left"),
      legend = list(orientation = "h"))
  } else {
    fig <- plotly::plot_ly()
    if (!is.null(nbm) && nrow(nbm))
      fig <- fig %>% plotly::add_trace(x = nbm[, 1], y = nbm[, 2], z = nbm[, 3],
        type = "scatter3d", mode = "markers", name = "Not in cluster",
        marker = list(color = .vc$nb, size = 2.5, opacity = 0.6))
    if (!is.null(cloud))
      fig <- fig %>% plotly::add_trace(x = cloud[, 1], y = cloud[, 2], z = cloud[, 3],
        type = "scatter3d", mode = "markers",
        marker = list(color = .vc$faint, size = 2), name = "Localizations")
    fig <- fig %>%
      plotly::add_trace(x = mat[, 1], y = mat[, 2], z = mat[, 3],
        type = "scatter3d", mode = "markers",
        marker = list(color = .vc$member, size = 4), name = unit_nm)
    # The chosen centre as a black diamond, the other two as small open grey
    # markers, matching the 2D views.
    rr <- viewer_radial()
    oc <- rr$centres[setdiff(rownames(rr$centres), rr$centre_method), , drop = FALSE]
    if (isTRUE(input$viewer_show_centres %||% TRUE)) fig <- fig %>%
      plotly::add_trace(x = oc[, 1], y = oc[, 2], z = oc[, 3], type = "scatter3d",
        mode = "markers", name = "Other centres", text = .centre_labels[rownames(oc)],
        hoverinfo = "text", marker = list(symbol = "circle-open", size = 5, color = "#555")) %>%
      plotly::add_trace(x = rr$centre[1], y = rr$centre[2], z = rr$centre[3],
        type = "scatter3d", mode = "markers", name = .centre_labels[[rr$centre_method]],
        marker = list(symbol = "diamond", size = 7, color = "black"))
    fc <- if (isTRUE(input$viewer_show_centres %||% TRUE)) .viewer_fit_centre() else NULL
    if (!is.null(fc))
      fig <- fig %>% plotly::add_trace(x = fc$centre[1], y = fc$centre[2], z = fc$centre[3],
        type = "scatter3d", mode = "markers", name = fc$label,
        marker = list(symbol = "diamond-open", size = 7, color = .vc$fit))
    if (!is.null(f) && is_curve) {
      cp <- .viewer_curve_points(f, shape)
      if (!is.null(cp))
        fig <- fig %>% plotly::add_trace(x = cp[, 1], y = cp[, 2], z = cp[, 3],
          type = "scatter3d", mode = "lines",
          line = list(color = fit_col, width = 5), name = paste("Fit:", shape))
    } else if (!is.null(f) && is_surface) {
      mh <- .viewer_surface_mesh(f, shape)
      if (!is.null(mh))
        fig <- fig %>% plotly::add_trace(type = "mesh3d",
          x = mh$verts[, 1], y = mh$verts[, 2], z = mh$verts[, 3],
          i = mh$i, j = mh$j, k = mh$k,
          facecolor = rep(fit_col, length(mh$i)), opacity = 0.20,
          flatshading = FALSE, hoverinfo = "skip",
          name = paste("Fit:", shape), showlegend = TRUE)
    }
    fig %>% plotly::layout(
      scene = list(xaxis = list(title = "x (nm)"),
                   yaxis = list(title = "y (nm)"),
                   zaxis = list(title = "z (nm)"),
                   aspectmode = "data",
                   domain = list(x = c(0, 1), y = c(0.12, 1))),   # room for the legend below
      # A horizontal legend without a position sits over a 3D scene; anchor it
      # under the scene instead.
      legend = list(orientation = "h", x = 0.5, xanchor = "center", y = 0.08, yanchor = "top"),
      margin = list(b = 10))
  }
})
