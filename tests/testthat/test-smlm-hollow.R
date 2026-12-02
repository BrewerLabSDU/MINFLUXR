# Hollow or filled (R/smlm_hollow.R): the radial statistics, the batch forward
# model, and the matched-null ranks on simulated shells and filled balls.

.hl_label <- list(n_fluor = 1, link_nm = 2.5, dye_spread_nm = 0, blink_lambda = 0.2)
.hl_c2    <- list(method = "dbscan", eps = 200, minPts = 4)

# Synthetic "observed" clusters drawn from the same forward model.
.hl_obs <- function(shape, K, n, R, seed) {
  set.seed(seed)
  sim <- hollow_simulate_batch(rep(n, K), rep(R, K), rep(shape, K), .hl_label,
                               sig_c = 2, thr = 10, c2 = .hl_c2)
  data.frame(cluster2 = sim$obj, x = sim$x, y = sim$y, z = sim$z)
}

# CLAIM: on exact geometry the statistics are what the formulas say, and the
# centre is found wherever the object sits.
test_that("radial statistics recover centre, radius and roundness", {
  set.seed(1)
  u <- matrix(rnorm(600), ncol = 3); u <- u / sqrt(rowSums(u^2))
  sph <- sweep(u * 100, 2, c(500, -300, 40), "+")            # sphere R = 100, off-origin
  st <- hollow_object_stats(sph, rep(1L, 200))$stats
  expect_equal(st$rms, 100, tolerance = 1e-2)
  expect_gt(st$h, 100)                                       # all radii equal -> huge h
  expect_lt(st$asph, 0.02)
  rod <- cbind(seq(-200, 200, length.out = 100), rnorm(100, 0, 2), rnorm(100, 0, 2))
  expect_gt(hollow_object_stats(rod, rep(1L, 100))$stats$asph, 0.9)
  # uniform ball: h = mean/sd of r with pdf 3r^2/R^3 -> (3/4) / sqrt(3/80) = 3.87
  b <- u[rep(1:200, 25), ] * (100 * runif(5000)^(1/3))
  expect_equal(hollow_object_stats(b, rep(1L, 5000))$stats$h, 3.87, tolerance = 0.03)
})

# CLAIM: the batch merge returns exactly the app's de-blink partition.
test_that("batch complete linkage matches link_complete_threshold", {
  set.seed(2)
  P <- matrix(runif(1500, 0, 300), ncol = 3)
  a <- .hollow_link_complete(P, 25)
  b <- link_complete_threshold(P, 25)
  expect_equal(length(unique(a)), length(unique(b)))
  expect_equal(unname(table(table(a))), unname(table(table(b))))   # same group sizes
  expect_true(all(tapply(b, a, function(v) length(unique(v))) == 1L))  # same partition
})

# CLAIM: without merge or trim every trace comes back, in its own object's frame.
test_that("forward model keeps objects apart and in their own frame", {
  set.seed(3)
  lab0 <- list(n_fluor = 1, link_nm = 0, dye_spread_nm = 0, blink_lambda = 0)
  sim <- hollow_simulate_batch(c(10, 20, 30), c(50, 50, 50), c("shell", "ball", "shell"),
                               lab0, sig_c = 0, thr = 1, unit = "trace")
  expect_equal(as.vector(table(sim$obj)), c(10, 20, 30))
  r <- sqrt(sim$x^2 + sim$y^2 + sim$z^2)
  expect_equal(r[sim$obj != 2], rep(50, 40), tolerance = 1e-9)   # shells exactly on R
  expect_true(all(r[sim$obj == 2] <= 50 + 1e-9))
  expect_equal(attr(sim, "n_pre"), c(10, 20, 30))
  flat <- hollow_simulate_batch(5, 50, "ball", lab0, sig_c = 0, use_z = FALSE, unit = "trace")
  expect_true(all(flat$z == 0))                                  # 2-D: projection
})

# CLAIM: the pooled test calls shells hollow and filled clusters filled, and each
# population ranks near 0.5 against its own null (calibration).
test_that("matched nulls separate shells from filled balls", {
  sh <- hollow_test(.hl_obs("shell", 15, 25, 100, 11), .hl_label, sig_c = 2, thr = 10,
                    c2 = .hl_c2, min_members = 5, n_prop = 200, seed = 1)
  bl <- hollow_test(.hl_obs("ball",  15, 25, 100, 12), .hl_label, sig_c = 2, thr = 10,
                    c2 = .hl_c2, min_members = 5, n_prop = 200, seed = 2)
  ps <- hollow_pooled(sh$table); pb <- hollow_pooled(bl$table)
  # The true reference is rejected decisively; against its own reference each
  # population ranks near 0.5 (a p-value there is uniform, so it is not asserted).
  expect_lt(ps$p_vs_ball, 0.001)
  expect_lt(pb$p_vs_shell, 0.001)
  expect_lt(abs(ps$mean_rank_shell - 0.5), 0.15)
  expect_lt(abs(pb$mean_rank_ball  - 0.5), 0.15)
  expect_gt(ps$median_sep_auc, 0.9)                              # thin shell vs ball: separable
  expect_true(all(sh$table$null_kept > 0.9))                     # eps2 covers the objects

  cv <- hollow_radial_curves(sh, B = 50)
  expect_true(all(diff(cv$obs) >= 0) && max(cv$obs) <= 1)
  # a shell's members sit near r/rms = 1: little of the curve below 0.6
  expect_lt(cv$obs[which.min(abs(cv$x - 0.6))], cv$ball_med[which.min(abs(cv$x - 0.6))])
})

# CLAIM: the per-cluster histogram counts every member once, and the references
# are rescaled to the cluster's member count and drawn where each shape puts mass.
test_that("per-cluster radial histogram and its matched references", {
  set.seed(6)
  r <- c(rep(95, 10), rep(105, 10))                       # a thin shell at ~100 nm
  shell_ref <- replicate(50, rnorm(22, 1, 0.03), simplify = FALSE)   # r/rms, 22 members
  ball_ref  <- replicate(50, runif(18)^(1/3) * 1.29, simplify = FALSE)
  hh <- hollow_radial_hist(r, ball_ref, shell_ref, rms = 100, breaks = seq(0, 200, 10))
  expect_equal(sum(hh$obs), 20)
  expect_equal(sum(hh$shell_mean), 20, tolerance = 0.1)    # rescaled to 20 members
  expect_equal(hh$mid[which.max(hh$shell_mean)] %/% 10, 9, tolerance = 1)  # shell bin ~ 100 nm
  expect_gt(sum(hh$ball_mean[hh$mid < 60]), sum(hh$shell_mean[hh$mid < 60]))
  empty <- hollow_radial_hist(r, list(), list(), 100, seq(0, 200, 10))
  expect_true(all(is.na(empty$ball_mean)))
})

# CLAIM: a uniform set of ranks gives a non-significant pooled result.
test_that("pooled test is centred under uniform ranks and never liberal", {
  tab <- data.frame(rank_ball = (1:50 - 0.5) / 50, rank_shell = (1:50 - 0.5) / 50,
                    sep_auc = 0.6)
  p <- hollow_pooled(tab)
  expect_equal(c(p$p_vs_ball, p$p_vs_shell), c(0.5, 0.5), tolerance = 1e-9)
  expect_match(p$verdict, "undecided")
  # bunched ranks (variance below 1/12) keep the uniform-theory SE
  tight <- data.frame(rank_ball = rep(0.6, 30), rank_shell = rep(0.5, 30), sep_auc = 0.6)
  expect_equal(hollow_pooled(tight)$p_vs_ball,
               stats::pnorm(0.1 / sqrt(1 / 12 / 30), lower.tail = FALSE), tolerance = 1e-9)
})

# CLAIM: the Hollow or Filled and Single Cluster Analysis panels run end to end on
# the server's own prepared data.
test_that("the Hollow or Filled panel runs in the server", {
  skip_if_not_slow()
  old <- setwd(.repo_root); on.exit(setwd(old), add = TRUE)
  suppressMessages(source("global.R"))
  set.seed(4)
  obs <- .hl_obs("shell", 6, 25, 100, 13)
  # one trace per member, five localizations each, as an uploaded file would carry
  df <- obs[rep(seq_len(nrow(obs)), each = 5), c("x", "y", "z")]
  df$x <- df$x + rep(seq_len(nrow(obs)) %% 6, each = 5) * 5000 + rnorm(nrow(df), 0, 3)
  df$y <- df$y + rnorm(nrow(df), 0, 3); df$z <- df$z + rnorm(nrow(df), 0, 2)
  df$tid <- as.character(rep(seq_len(nrow(obs)), each = 5)); df$tim <- seq_len(nrow(df))
  shiny::testServer(smlm_server, {
    smlm_file_store(list(f1 = df))
    session$setInputs(enable_clustering = TRUE, enable_cluster2 = TRUE, eps2 = 200,
                      minpts2 = 4, tid_length_range = c(1, Inf), hollow_all_files = TRUE,
                      hollow_label_preset = "Nanobody (DOL ≈1)",
                      hollow_min_members = 8, hollow_nsim = 200, hollow_view = "hist")
    session$setInputs(run_hollow = 1)
    res <- hollow_results()
    expect_false(is.null(res))
    expect_gt(nrow(res$table), 0)
    expect_true(all(c("rank_ball", "rank_shell", "sep_auc", "null_kept") %in% names(res$table)))
    expect_s3_class(build_hollow_fig(), "plotly")              # default: per-cluster histograms
    session$setInputs(hollow_hist_dataset = res$table$dataset[1])
    all_fig <- plotly::plotly_build(build_hollow_fig())       # one curve per cluster
    expect_equal(length(all_fig$x$data), sum(res$table$dataset == res$table$dataset[1]))
    session$setInputs(hollow_view = "profile")
    expect_s3_class(build_hollow_fig(), "plotly")
    expect_gt(nrow(hollow_summary_table()), 0)

    # Single Cluster Analysis on the same data: radial analysis with references,
    # every view, every point mode, and the nearest-neighbour floor.
    session$setInputs(viewer_mode = "proj", viewer_points = "unit", viewer_neighbours = TRUE,
                      viewer_centre = "sphere", viewer_bin_nm = 20, viewer_refs = TRUE,
                      viewer_label_preset = "Nanobody (DOL ≈1)", viewer_enable_fit = FALSE)
    session$setInputs(run_viewer = 1)
    rr <- viewer_radial()
    expect_equal(length(rr$r_nm), nrow(viewer_current()$mat))
    expect_equal(rr$stats$rms, 100, tolerance = 0.1)          # simulated shells, R = 100 nm
    expect_false(is.null(rr$refs))
    expect_gt(rr$refs$table$rank_ball, 0.9)                   # a shell ranks hollow
    expect_equal(rr$np$unit, "molecule")
    expect_true(is.finite(rr$np$thr))
    pf <- plotly::plotly_build(build_viewer_proj_fig(viewer_current()))
    rg <- .viewer_ring_radii(rr$r_nm, 20)
    expect_lte(length(rg$radii), 6L)                          # at most 6 rings
    expect_equal(rg$step %% 20, 0)                            # whole number of bins
    expect_equal(diff(rg$radii), rep(rg$step, length(rg$radii) - 1L))  # evenly spaced
    expect_equal(length(pf$x$layout$shapes), 3L * length(rg$radii))    # rings x 3 projections
    expect_equal(pf$x$layout$shapes[[1]]$x0, -rg$radii[1])    # rings centred on (0, 0)
    expect_equal(pf$x$layout$xaxis$range[1], -pf$x$layout$xaxis$range[2])
    cc <- Filter(function(t) identical(t$name, "Sphere-fit centre"), pf$x$data)
    expect_equal(c(cc[[1]]$x, cc[[1]]$y), c(0, 0))           # chosen centre at the origin
    session$setInputs(viewer_show_rings = FALSE)              # rings can be hidden...
    pr <- plotly::plotly_build(build_viewer_proj_fig(viewer_current()))
    expect_length(pr$x$layout$shapes, 0L)
    expect_equal(pr$x$layout$xaxis$range, pf$x$layout$xaxis$range)   # ...without changing the zoom
    session$setInputs(viewer_show_rings = TRUE)
    session$setInputs(viewer_show_centres = FALSE)            # markers can be hidden
    ph <- plotly::plotly_build(build_viewer_proj_fig(viewer_current()))
    expect_false(any(vapply(ph$x$data, function(t) identical(t$name, "Sphere-fit centre") ||
                                                   identical(t$name, "Other centres"), TRUE)))
    expect_equal(ph$x$layout$xaxis$range, pf$x$layout$xaxis$range)   # still centred
    session$setInputs(viewer_show_centres = TRUE)
    expect_setequal(unique(vapply(pf$x$layout$shapes, `[[`, "", "xref")), c("x", "x2", "x3"))
    expect_equal(pf$x$layout$xaxis2$scaleanchor, "y2")        # 1:1 aspect in each panel
    expect_length(pf$x$layout$xaxis3$range, 2L)               # common range survives subplot
    for (pm in c("unit", "tid", "loc")) for (vm in c("proj", "3d", "pca")) {
      session$setInputs(viewer_points = pm, viewer_mode = vm)
      expect_true(nzchar(output$viewer_plot), info = paste(pm, vm))
    }
    expect_true(nzchar(output$viewer_radial_plot))
    expect_true(nzchar(output$viewer_nn_plot))
    for (ce in c("mean", "geomed")) {                          # other centres still run
      session$setInputs(viewer_centre = ce)
      expect_true(is.finite(viewer_radial()$stats$h))
      expect_equal(viewer_radial()$centre_method, ce)
      expect_equal(viewer_radial()$centre, unname(viewer_radial()$centres[ce, ]))
      session$setInputs(viewer_mode = "pca"); expect_true(nzchar(output$viewer_plot))
    }
    # References are flat steps over whole bins: x runs bin edge to bin edge.
    session$setInputs(viewer_centre = "sphere", viewer_bin_nm = 20)
    rp <- plotly::plotly_build(build_viewer_radial_fig())
    ln <- Filter(function(t) identical(t$name, "Filled, expected"), rp$x$data)[[1]]
    expect_equal(ln$x[1] %% 20, 0)                            # starts on a bin edge
    expect_equal(diff(ln$x[1:2]), 20)                         # one flat step per bin
    expect_equal(ln$y[1], ln$y[2])
    wk <- Filter(function(t) identical(t$name, "Filled, expected 95% range"), rp$x$data)[[1]]
    expect_true(all(wk$error_y$array >= 0) && all(wk$error_y$arrayminus >= 0))  # whiskers span the line
    expect_false(any(vapply(rp$x$data, function(t) identical(t$fill, "toself"), TRUE)))  # no boxes
    # Shape fitting adds the fit's centre as a marker; the checkbox hides it.
    session$setInputs(viewer_enable_fit = TRUE, viewer_fit_shape = "sphere",
                      viewer_rank = "aicc", viewer_weight_eco = FALSE, viewer_mode = "proj")
    fc <- .viewer_fit_centre()
    expect_false(is.null(fc))
    pf2 <- plotly::plotly_build(build_viewer_proj_fig(viewer_current()))
    expect_true(any(vapply(pf2$x$data, function(t) identical(t$name, fc$label), TRUE)))
    session$setInputs(viewer_show_centres = FALSE)
    pf3 <- plotly::plotly_build(build_viewer_proj_fig(viewer_current()))
    expect_false(any(vapply(pf3$x$data, function(t) identical(t$name, fc$label), TRUE)))
    session$setInputs(viewer_show_centres = TRUE, viewer_enable_fit = FALSE)
    session$setInputs(viewer_next = 1)                        # stepping keeps working
    expect_equal(viewer_current()$idx, 2L)
  })
})

test_that("bind_rows_loose stacks files whose dataset_tag types differ", {
  # A re-imported CSV turns an all-digit tag into an integer; Single Cluster
  # Analysis and the multiplex merge stack several such files.
  a <- data.frame(x = 1,   dataset_tag = "a3f1", tid = "1")
  b <- data.frame(x = 2.5, dataset_tag = 4817L,  tid = 2L)
  expect_error(dplyr::bind_rows(a, b))                       # the original crash
  r <- bind_rows_loose(list(a, b))
  expect_identical(r$dataset_tag, c("a3f1", "4817"))
  expect_type(r$x, "double")                                 # agreeing types untouched
  expect_equal(nrow(bind_rows_loose(list(a))), 1L)
})
