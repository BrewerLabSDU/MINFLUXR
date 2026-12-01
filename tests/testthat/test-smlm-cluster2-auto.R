# Tests for Median Clustering Auto-detect and per-file eps / minPts
# (R/smlm_cluster2_auto.R, server/smlm/36_cluster2_autodetect.R).

# Gaussian clusters of `per` units (sd `sd` nm) in uniform background, in a
# W x W x H nm box. truth = 0 for background, else the cluster number.
.c2a_sim <- function(n_bg, n_cl, per, sd, W = 4000, H = 600) {
  bg  <- cbind(stats::runif(n_bg, 0, W), stats::runif(n_bg, 0, W), stats::runif(n_bg, 0, H))
  ctr <- cbind(stats::runif(n_cl, 300, W - 300), stats::runif(n_cl, 300, W - 300),
               stats::runif(n_cl, 100, H - 100))
  cl  <- if (n_cl) do.call(rbind, lapply(seq_len(n_cl), function(i)
    sweep(matrix(stats::rnorm(per * 3, 0, sd), ncol = 3), 2, ctr[i, ], "+"))) else NULL
  data.frame(x = c(bg[, 1], cl[, 1]), y = c(bg[, 2], cl[, 2]), z = c(bg[, 3], cl[, 3]),
             channel = 1L, truth = c(rep(0L, n_bg), rep(seq_len(n_cl), each = per)))
}
.c2a_box <- function(u) rbind(apply(u[, c("x", "y", "z")], 2, min),
                              apply(u[, c("x", "y", "z")], 2, max))

# CLAIM: the per-file table survives the round trip through the JSON setting,
# and an empty table is "" so a session without per-file values keeps its key.
test_that("per-file table round-trips through JSON", {
  expect_identical(cluster2_per_file_json(NULL), "")
  expect_equal(nrow(cluster2_per_file_parse("")), 0L)
  expect_equal(nrow(cluster2_per_file_parse("not json")), 0L)
  tab <- data.frame(file = c("b.csv", "a.csv"), tag = c("12ab", NA), eps2 = c(140.5, 90),
                    minpts2 = c(6L, 4L), stringsAsFactors = FALSE)
  back <- cluster2_per_file_parse(cluster2_per_file_json(tab))
  expect_equal(back$file, c("a.csv", "b.csv"))                 # sorted by file
  expect_equal(back$eps2, c(90, 140.5))
  expect_true(is.na(back$tag[1]))
  expect_identical(smlm_settings()$cluster2_per_file, "")
  expect_identical(smlm_settings_key(smlm_settings()),
                   smlm_settings_key(smlm_settings(cluster2_per_file = "")))
})

# CLAIM: a file's own values are found by its .dataset_tag; any other file, or
# no table, gets the shared values; minPts never drops below 4.
test_that("cluster2_params_for resolves per file by tag", {
  js <- cluster2_per_file_json(data.frame(file = "a.csv", tag = "7f3c", eps2 = 120,
                                          minpts2 = 2L, stringsAsFactors = FALSE))
  s  <- smlm_settings(eps2 = 300, minpts2 = 10, cluster2_per_file = js)
  own <- cluster2_params_for(s, data.frame(x = 1, .dataset_tag = "7f3c"))
  expect_equal(c(own$eps2, own$minpts2), c(120, 4))           # 2 floored to 4
  expect_identical(own$source, "file")
  other <- cluster2_params_for(s, data.frame(x = 1, .dataset_tag = "0000"))
  expect_equal(c(other$eps2, other$minpts2), c(300, 10))
  expect_identical(cluster2_params_for(s, data.frame(x = 1))$source, "shared")
  expect_identical(cluster2_params_for(smlm_settings(), tag = "7f3c")$source, "shared")
})

# CLAIM: the clustering pipeline uses a file's own eps / minPts.
test_that("apply_clustering_pipeline uses the per-file values", {
  set.seed(3)
  u <- .c2a_sim(200, 5, 20, 30)
  df <- data.frame(x = u$x, y = u$y, z = u$z, tid = as.character(seq_len(nrow(u))),
                   tim = seq_len(nrow(u)), .dataset_tag = "ab12")
  base <- smlm_settings(enable_cluster2 = TRUE, eps2 = 5, minpts2 = 4)
  none <- apply_clustering_pipeline(df, base)
  expect_true(all(none$cluster2 == 0L))                      # eps 5 nm groups nothing
  js <- cluster2_per_file_json(data.frame(file = "f", tag = "ab12", eps2 = 120,
                                          minpts2 = 4L, stringsAsFactors = FALSE))
  own <- apply_clustering_pipeline(df, smlm_set(base, cluster2_per_file = js))
  ref <- dbscan::dbscan(as.matrix(u[, c("x", "y", "z")]), eps = 120, minPts = 4)$cluster
  expect_equal(sum(own$cluster2 > 0L), sum(ref > 0L))
  expect_gt(sum(own$cluster2 > 0L), 90)
})

# CLAIM: the calibration holds random grouping near the target, finds no groups
# beyond chance in random data, and recovers planted clusters with little
# background. Measured in R/smlm_cluster2_auto.R "WHY THIS SCORE".
test_that("cluster2_autodetect calibrates and finds planted groups", {
  set.seed(11)
  r0 <- cluster2_autodetect(.c2a_sim(800, 0, 0, 1), .c2a_box(.c2a_sim(800, 0, 0, 1)))
  expect_true(all(r0$scan$null_frac <= 0.05 + 1e-9))
  expect_lte(r0$best$n_beyond, 1L)                           # nothing beyond chance
  set.seed(12)
  u <- .c2a_sim(400, 12, 25, 40)
  r <- cluster2_autodetect(u, .c2a_box(u))
  expect_true(all(c("minpts", "eps", "n_beyond", "null_largest95") %in% names(r$best)))
  expect_gte(r$best$n_beyond, 10L)
  expect_lte(r$best$n_beyond, 13L)
  cl <- dbscan::dbscan(as.matrix(u[, 1:3]), eps = r$best$eps, minPts = r$best$minpts)$cluster
  expect_gt(mean(cl[u$truth > 0] > 0), 0.9)                  # planted members grouped
  expect_lt(mean(cl[u$truth == 0] > 0), 0.15)                # background mostly not
  # a sparser file gets a larger eps at the same false-grouping rate
  set.seed(13)
  us <- .c2a_sim(100, 12, 25, 40)
  expect_gt(cluster2_autodetect(us, .c2a_box(us))$best$eps, r$best$eps)
})

# CLAIM: the per-file setting is restored from a settings file like any other.
test_that("the per-file setting has a restore widget", {
  s <- smlm_settings(cluster2_per_file = "[]")
  plan <- smlm_settings_restore_plan(s, "cluster2_per_file")
  expect_equal(plan$widget, "text")
})

# CLAIM: Auto-detect runs on the server's prepared data, gives each file its own
# suggestion, and once applied the batch chain clusters each file with them.
test_that("Auto-detect runs in the server and per-file values reach prepared_df", {
  skip_if_not_slow()
  old <- setwd(.repo_root); on.exit(setwd(old), add = TRUE)
  suppressMessages(source("global.R"))
  mk <- function(n_bg, seed, tag) {
    set.seed(seed)
    u <- .c2a_sim(n_bg, 10, 20, 35)
    df <- u[rep(seq_len(nrow(u)), each = 3), c("x", "y", "z")]
    df$x <- df$x + stats::rnorm(nrow(df), 0, 2); df$y <- df$y + stats::rnorm(nrow(df), 0, 2)
    df$tid <- as.character(rep(seq_len(nrow(u)), each = 3)); df$tim <- seq_len(nrow(df))
    df$.dataset_tag <- tag
    df
  }
  shiny::testServer(smlm_server, {
    smlm_file_store(list(dense = mk(1500, 1, "d001"), sparse = mk(150, 2, "s002")))
    session$setInputs(enable_cluster2 = TRUE, cluster2_method = "dbscan", eps2 = 10,
                      minpts2 = 4, tid_length_range = c(1, Inf), c2auto_scope = "all",
                      c2auto_target = 5, cluster2_per_file = "")
    session$setInputs(c2auto_run = 1)
    res <- c2auto_results()
    expect_false(is.null(res))
    expect_setequal(res$tab$file, c("dense", "sparse"))
    eps <- stats::setNames(res$tab$eps, res$tab$file)
    expect_gt(eps[["sparse"]], eps[["dense"]])                # density-fitted
    expect_true(nzchar(output$c2auto_table))
    expect_true(nzchar(output$c2auto_scan))
    # What Apply writes (testServer does not feed update* back into input).
    js <- cluster2_per_file_json(data.frame(file = res$tab$file, tag = res$tab$tag,
                                            eps2 = res$tab$eps, minpts2 = res$tab$minpts,
                                            stringsAsFactors = FALSE))
    session$setInputs(cluster2_per_file = js, active_file = "sparse")
    for (f in c("dense", "sparse")) {
      d <- prepared_df(f, needs_cluster = TRUE)
      expect_gt(sum(d$cluster2 > 0L), 0, label = f)         # eps2 = 10 alone groups nothing
    }
    expect_match(output$c2auto_note$html, "this file's own values")
    e <- c2_effective()                                       # the fields follow the active file
    expect_true(e$own)
    expect_equal(e$eps2, eps[["sparse"]])
    session$setInputs(active_file = "none-such")
    expect_false(c2_effective()$own)
    expect_equal(c2_effective()$eps2, 10)                     # the shared value
  })
})

# CLAIM: a value typed into the visible eps / minPts fields changes the active
# file's own entry when it has one, else the shared setting; the fields are
# re-filled with the active file's values when the active file changes.
test_that("the eps / minPts fields edit the active file's values", {
  skip_if_not_slow()
  old <- setwd(.repo_root); on.exit(setwd(old), add = TRUE)
  suppressMessages(source("global.R"))
  rec <- new.env()
  spies <- c("updateNumericInput", "updateTextInput")
  for (f in spies) assign(f, function(session, inputId, ...) {
    assign(inputId, list(...)$value, envir = rec); invisible(NULL) }, envir = globalenv())
  on.exit(rm(list = spies, envir = globalenv()), add = TRUE)
  js <- cluster2_per_file_json(data.frame(file = "a", tag = "t1", eps2 = 120, minpts2 = 6L,
                                          stringsAsFactors = FALSE))
  df <- data.frame(x = 1:10, y = 1:10, z = 0, tid = as.character(1:10), tim = 1:10,
                   .dataset_tag = "t1")
  shiny::testServer(smlm_server, {
    smlm_file_store(list(a = df, b = df))
    session$setInputs(eps2 = 200, minpts2 = 15, cluster2_per_file = js, active_file = "a",
                      eps2_view = 200, minpts2_view = 15)
    session$flushReact()
    expect_equal(rec$eps2_view, 120)                          # filled with a's own values
    expect_equal(rec$minpts2_view, 6)
    session$setInputs(eps2_view = 90)                         # a has its own: edit the entry
    pf <- cluster2_per_file_parse(rec$cluster2_per_file)
    expect_equal(pf$eps2[pf$file == "a"], 90)
    expect_null(rec$eps2)                                     # shared value untouched
    session$setInputs(active_file = "b", eps2_view = 120)     # b uses the shared values
    session$flushReact()
    expect_equal(rec$eps2_view, 200)
    session$setInputs(eps2_view = 250, minpts2_view = 9)
    expect_equal(rec$eps2, 250)                               # edits the shared setting
    expect_equal(rec$minpts2, 9)
  })
})
