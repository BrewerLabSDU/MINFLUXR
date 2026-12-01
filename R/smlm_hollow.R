## ─────────────────────────────────────────────────────────────────────────────
## R/smlm_hollow.R  -  Hollow or filled: radial test of Median Clusters
## ─────────────────────────────────────────────────────────────────────────────
##
## PURPOSE
##   Ask of each Median Cluster whether its molecules sit on a shell around a
##   centre or fill the volume evenly, and pool the answer over many clusters.
##
## THE IDEA
##   Measure every member's distance r from the cluster centre (an algebraic
##   sphere fit, see .hollow_grp_spherefit for why). A shell puts all
##   members at about the same r (small spread relative to the mean); a filled
##   ball puts some members near the centre. The per-cluster statistic is the
##   inverse coefficient of variation of the radii,
##
##       h = mean(r) / sd(r)          larger = more shell-like
##
##   (uniform ball ~3.9 in 3-D; thin shell -> large, limited by label blur).
##
## WHY A SIMULATED NULL AND NOT A FORMULA
##   The observed h is shaped by far more than the geometry:
##     * the label linker blurs a shell into a thick band;
##     * de-blinking merges any two traces closer than its threshold, which
##       imposes a minimum spacing and empties the centre of small clusters,
##       making a filled object look hollow;
##     * the centre is estimated from the same points (it sits inside the cloud);
##     * Median Clustering trims the sparse outer edge;
##     * h has an N-dependent sampling spread.
##   None of these has a closed form, so each observed cluster is compared with
##   simulated objects that went through ALL of them: targets in a filled ball
##   or on a thin shell, labelled with the chosen preset, blinked, merged with the
##   same complete linkage at the same threshold, trimmed with the same Median
##   Clustering settings, and centred with the same estimator.
##
## MATCHING THE NULL TO EACH CLUSTER (approximate Bayesian computation style)
##   The true target count and radius are unknown. Proposals are drawn around
##   values that should reproduce the cluster, simulated, and only those whose
##   OBSERVABLE member count and RMS radius land within a tolerance of the
##   observed cluster are kept. The cluster's statistic is then ranked among the
##   kept objects, separately for the ball and the shell null.
##
## READING THE RANKS
##   rank_ball  ~ U(0,1) if clusters are filled; near 1 = more hollow than filled.
##   rank_shell ~ U(0,1) if clusters are shells; near 0 = more filled than a shell.
##   Pooling: one-sided z test on the mean of K ranks, SD from the observed rank
##   variance floored at the uniform 1/12 (see hollow_pooled).
##   sep_auc: how separable ball and shell are AT THIS cluster's size and label
##   (0.5 = indistinguishable). Reported so a "no difference" is read correctly.
##
## CONTENTS
##   hollow_object_stats, hollow_observed_members, hollow_simulate_batch,
##   hollow_test, hollow_pooled, hollow_radial_curves, hollow_radial_hist,
##   hollow_null_params,
##   .hollow_grp_geomed,
##   .hollow_grp_spherefit,
##   .hollow_link_complete, .hollow_with_seed
##
## Plain functions, no Shiny. nm throughout.
## ─────────────────────────────────────────────────────────────────────────────


# =============================================================================
# .hollow_with_seed() - RUN AN EXPRESSION UNDER A FIXED SEED, RESTORE THE STREAM
# =============================================================================
# GOAL: pressing Run twice on the same data must give the same ranks, without
#   disturbing the global RNG stream other panels (envelopes, thinning) rely on.
.hollow_with_seed <- function(seed, expr) {
  had <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  bk  <- if (had) get(".Random.seed", envir = .GlobalEnv) else NULL
  on.exit({
    if (had) assign(".Random.seed", bk, envir = .GlobalEnv)          # put the old stream back
    else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
      rm(".Random.seed", envir = .GlobalEnv)                          # there was none before
  }, add = TRUE)
  set.seed(seed)
  force(expr)                                                         # evaluate under the seed
}


# =============================================================================
# .hollow_grp_geomed() - GEOMETRIC MEDIAN OF MANY GROUPS AT ONCE
# =============================================================================
# GOAL: the same centre as geometric_median() (Weiszfeld), for every object of a
#   simulated batch in one vectorised pass. A per-object loop over tens of
#   thousands of null objects would dominate the run time.
# ARGS  X : n x d matrix; g : integer group id 1..G per row.
# RETURNS G x d matrix of centres (row k = group k).
.hollow_grp_geomed <- function(X, g, max_iter = 60L, tol = 0.01) {
  # Sort rows by group once; rowsum(reorder = FALSE) then returns groups 1..G
  # in order. tol is in nm: a hundredth of a nanometre is far below any
  # precision in the data, and the slowest group sets the iteration count.
  o <- order(g); X <- X[o, , drop = FALSE]; g <- g[o]
  cnt <- tabulate(g)                                   # members per group
  m   <- rowsum(X, g, reorder = FALSE) / cnt           # start at the mean
  # Groups with <= 2 members keep the mean: the geometric median is not unique
  # there, and geometric_median() also returns the mean.
  small <- cnt <= 2L
  for (it in seq_len(max_iter)) {
    D <- sqrt(rowSums((X - m[g, , drop = FALSE])^2))   # distance to own centre
    w <- 1 / pmax(D, 1e-9)                             # Weiszfeld weight
    m_new <- rowsum(X * w, g, reorder = FALSE) / as.vector(rowsum(w, g, reorder = FALSE))
    m_new[small, ] <- m[small, ]                       # leave tiny groups at the mean
    done <- max(abs(m_new - m)) < tol
    m <- m_new
    if (done) break
  }
  m
}


# =============================================================================
# .hollow_grp_spherefit() - ALGEBRAIC SPHERE (CIRCLE) FIT CENTRE OF MANY GROUPS
# =============================================================================
# GOAL: a centre that a shell actually pins down. Linear least squares on
#   |x|^2 = 2 c.x + k (Kasa 1976), one small normal-equation solve per group,
#   built from group sums so a whole simulated batch costs one pass.
# WHY THIS CENTRE (measured, R = 100 nm, median error of the centre):
#                     geometric median   mean   sphere fit
#     shell, n = 20        29.8 nm      20.2 nm    1.9 nm
#     ball,  n = 20        19.1 nm      14.8 nm    9.9 nm
#   The summed distance to points on a sphere is nearly flat near its centre
#   (mean distance R + d^2/3R), so the geometric median wanders and smears a
#   shell into a thick band. A sphere fit assumes a shell, but every null object
#   is centred the same way, so the assumption cannot bias the ranks; it only
#   decides how much signal survives.
# ARGS X : n x d (d = 3, or 2 on 2-D data); g : group id 1..G per row.
# RETURNS G x d matrix of centres. Groups the fit cannot solve (too few or
#   coplanar points) fall back to the geometric median.
.hollow_grp_spherefit <- function(X, g) {
  d   <- ncol(X)
  cnt <- tabulate(g)
  mu  <- rowsum(X, g, reorder = TRUE) / cnt           # group mean, for conditioning
  Y   <- X - mu[g, , drop = FALSE]                     # centred coordinates
  A   <- cbind(2 * Y, 1)                               # design: 2y, 1
  b   <- rowSums(Y^2)                                  # response: |y|^2
  p   <- d + 1L
  # Group sums of A_i A_j (upper triangle) and A_i b.
  ij  <- which(upper.tri(diag(p), diag = TRUE), arr.ind = TRUE)
  AtA <- rowsum(matrix(vapply(seq_len(nrow(ij)), function(q) A[, ij[q, 1]] * A[, ij[q, 2]],
                              numeric(nrow(A))), ncol = nrow(ij)), g, reorder = TRUE)
  Atb <- rowsum(A * b, g, reorder = TRUE)
  out <- matrix(NA_real_, length(cnt), d)
  for (k in seq_along(cnt)) {
    if (cnt[k] < p + 1L) next                          # needs more points than unknowns
    M <- matrix(0, p, p); M[ij] <- AtA[k, ]; M[ij[, 2:1, drop = FALSE]] <- AtA[k, ]
    sol <- tryCatch(solve(M, Atb[k, ]), error = function(e) NULL)
    if (!is.null(sol) && all(is.finite(sol))) out[k, ] <- sol[seq_len(d)]
  }
  out <- out + mu                                      # back to the original frame
  bad <- !is.finite(rowSums(out))
  if (any(bad)) out[bad, ] <- .hollow_grp_geomed(X, g)[bad, , drop = FALSE]
  out
}


# =============================================================================
# hollow_object_stats() - RADIAL STATISTICS OF MANY OBJECTS
# =============================================================================
# GOAL: one row per object (observed cluster or simulated null object) with the
#   quantities the test needs: member count, centre, RMS radius, the hollowness
#   statistic h = mean(r)/sd(r), and the gyration-tensor asphericity.
#   Observed and simulated objects go through THIS function, so the centre
#   estimator and the statistic are identical on both sides of the comparison.
# ARGS
#   X     : n x 3 member coordinates (z = 0 on 2-D data)
#   g     : group id per row (any type; returned in sorted order)
#   use_z : TRUE for 3-D radii; FALSE measures in x/y only
#   centre: "sphere" (algebraic sphere/circle fit, default), "geomed" or "mean".
#           Any choice keeps the test fair as long as observed and reference
#           objects use the same one; it decides how much signal survives.
# RETURNS list(stats = data.frame(group, n, rms, h, asph),
#              r_norm = list of r / rms per group, for the radial curves,
#              centre = G x d matrix of the centres used)
hollow_object_stats <- function(X, g, use_z = TRUE, centre = c("sphere", "geomed", "mean")) {
  centre <- match.arg(centre)
  X  <- as.matrix(X)
  if (!isTRUE(use_z)) X <- X[, 1:2, drop = FALSE]      # radii in the imaged plane only
  lv <- sort(unique(g))
  gi <- match(g, lv)                                   # 1..G group index
  C  <- switch(centre,                                         # centre per group
               sphere = .hollow_grp_spherefit(X, gi),
               geomed = .hollow_grp_geomed(X, gi),
               mean   = rowsum(X, gi, reorder = TRUE) / tabulate(gi))
  dX <- X - C[gi, , drop = FALSE]                      # offsets from own centre
  r  <- sqrt(rowSums(dX^2))                            # radial distance per member

  n   <- tabulate(gi)
  s1  <- as.vector(rowsum(r, gi, reorder = TRUE))      # sum r
  s2  <- as.vector(rowsum(r^2, gi, reorder = TRUE))    # sum r^2
  mu  <- s1 / n
  sdv <- sqrt(pmax(0, (s2 - n * mu^2) / pmax(1, n - 1)))   # sample SD of r
  rms <- sqrt(s2 / n)                                  # RMS radius about the centre

  # Gyration tensor per group from second moments about the group MEAN (its
  # definition; the sphere-fit centre is meaningless for a rod or a plane).
  # Asphericity (Rudnick & Gaspari) is 0 for a sphere and 1 for a line.
  d  <- ncol(X)
  dX <- X - (rowsum(X, gi, reorder = TRUE) / tabulate(gi))[gi, , drop = FALSE]
  ab <- which(upper.tri(diag(d), diag = TRUE), arr.ind = TRUE)    # (a, b) pairs, a <= b
  prods <- vapply(seq_len(nrow(ab)), function(q)
    dX[, ab[q, 1]] * dX[, ab[q, 2]], numeric(nrow(dX)))           # one column per pair
  prods <- matrix(prods, ncol = nrow(ab))
  Tm <- rowsum(prods, gi, reorder = TRUE) / n          # mean products per group
  asph <- vapply(seq_along(lv), function(k) {
    M <- matrix(0, d, d)
    M[ab] <- Tm[k, ]                                   # fill the upper triangle by index
    M[ab[, 2:1, drop = FALSE]] <- Tm[k, ]              # and its mirror
    l <- eigen(M, symmetric = TRUE, only.values = TRUE)$values
    tr <- sum(l)
    if (!is.finite(tr) || tr <= 0) return(NA_real_)
    if (d == 3L) ((l[1]-l[2])^2 + (l[2]-l[3])^2 + (l[1]-l[3])^2) / (2 * tr^2)
    else (l[1] - l[2])^2 / tr^2                        # 2-D analogue
  }, numeric(1))

  list(stats = data.frame(group = lv, n = n, rms = rms,
                          # floor: an exact shell has sd 0 and h -> infinity
                          h = mu / pmax(sdv, 1e-9 * pmax(mu, 1)),
                          asph = asph, stringsAsFactors = FALSE),
       r_norm = split(r / rms[gi], gi),                # radii scaled by own RMS radius
       centre = C)                                     # fitted centre per group (row = group)
}


# =============================================================================
# hollow_observed_members() - ONE POINT PER MEMBER OF EACH MEDIAN CLUSTER
# =============================================================================
# GOAL: collapse a prepared (filtered + clustered) frame to the member unit the
#   rest of the Median-Cluster panels use: one median point per de-blinked
#   molecule when de-blinking ran, else one per trace ID (cluster2_member_col).
# ARGS  df : prepared frame with x, y, z, tid, cluster2 [, cluster]
# RETURNS data.frame(cluster2, x, y, z) or NULL.
hollow_observed_members <- function(df, member_col = NULL) {
  if (!is.data.frame(df) || !nrow(df) || !"cluster2" %in% names(df)) return(NULL)
  df <- df[!is.na(df$cluster2) & df$cluster2 > 0L, , drop = FALSE]   # drop Median-Cluster noise
  if (!nrow(df)) return(NULL)
  mc <- cluster2_member_col(df, member_col)                           # molecule or trace
  if (mc != "tid") df <- df[!is.na(df[[mc]]) & df[[mc]] > 0L, , drop = FALSE]
  if (!"z" %in% names(df)) df$z <- 0
  mem <- df %>%
    dplyr::group_by(.data[[mc]]) %>%
    dplyr::summarise(cluster2 = dplyr::first(cluster2),
                     x = stats::median(x, na.rm = TRUE),
                     y = stats::median(y, na.rm = TRUE),
                     z = stats::median(z, na.rm = TRUE), .groups = "drop")
  mem <- mem[is.finite(mem$x) & is.finite(mem$y) & is.finite(mem$z), , drop = FALSE]
  as.data.frame(mem[, c("cluster2", "x", "y", "z")])
}


# =============================================================================
# .hollow_link_complete() - COMPLETE-LINKAGE MERGE, FAST FOR A HUGE BATCH
# =============================================================================
# GOAL: exactly the partition link_complete_threshold() returns (the app's
#   de-blink merge), at batch scale. Components of the threshold graph come from
#   dbscan(minPts = 1) in C; within a component of two, single and complete
#   linkage agree, so hclust runs only for components of three or more.
# RETURNS integer group id per row.
.hollow_link_complete <- function(P, thr) {
  comp <- dbscan::dbscan(P, eps = thr, minPts = 1L)$cluster   # connected components
  out  <- comp
  sz   <- tabulate(comp)
  nxt  <- max(comp)
  multi <- which(sz[comp] >= 3L)                              # rows in components of 3+
  if (!length(multi)) return(out)
  for (ix in split(multi, comp[multi])) {                     # one pass, no per-component scan
    h  <- stats::cutree(stats::hclust(stats::dist(P[ix, , drop = FALSE]),
                                      method = "complete"), h = thr)
    if (max(h) > 1L) {                                        # the component splits
      out[ix[h > 1L]] <- nxt + h[h > 1L] - 1L                 # new ids for the extra parts
      nxt <- nxt + max(h) - 1L
    }
  }
  out
}


# =============================================================================
# hollow_simulate_batch() - FORWARD MODEL FOR THE NULL OBJECTS
# =============================================================================
# GOAL: turn target geometries into what the app would show as Median-Cluster
#   members, through the same labelling, blinking, de-blink merge and Median
#   Clustering. Many objects are simulated at once, placed far apart along x so
#   that one dbscan / one Median Clustering call handles them all.
#
# MODEL (mirrors expand_to_fluorophores() in R/sim_labeling.R)
#   targets   : uniform in a ball of radius R, or on a sphere of radius R
#   linker    : one offset per target, isotropic direction, magnitude
#               |N(0, link_nm * sqrt(pi/2))| (half-normal with mean link_nm)
#   dyes      : n_fluor per target (Poisson, min 1; exactly 1 when n_fluor <= 1),
#               each scattered N(0, dye_spread_nm) about the label centre
#   blinks    : 1 + Poisson(blink_lambda) traces per dye
#   trace     : dye position + N(0, sig_c) per axis (centroid precision)
#   2-D data  : z is zeroed after all displacements (a projection)
#   merge     : complete linkage at `thr` in the de-blink metric (weights `w`)
#               when unit = "molecule"; members are traces when unit = "trace"
#   trim      : run_cluster2_grouping() with the user's settings `c2`; each
#               object keeps its largest Median Cluster
#
# ARGS
#   n_targets, R, shape : per-object vectors (shape "ball" or "shell")
#   label  : list(n_fluor, link_nm, dye_spread_nm, blink_lambda)
#   sig_c  : trace-centroid precision, length 1 or 3 (x, y, z), nm
#   thr, w : de-blink threshold and per-axis weights (NULL = isotropic)
#   c2     : list of run_cluster2_grouping() arguments, or NULL for no trim
# RETURNS data.frame(obj, x, y, z) of surviving members, coordinates relative
#   to each object's own frame, with attr "n_pre" = members per object before the
#   Median Clustering trim.
hollow_simulate_batch <- function(n_targets, R, shape, label, sig_c = 2, thr = 10,
                                  w = NULL, use_z = TRUE, c2 = NULL,
                                  unit = c("molecule", "trace")) {
  unit <- match.arg(unit)
  J <- length(n_targets)
  n_targets <- pmax(1L, as.integer(n_targets))
  sig_c <- rep_len(as.numeric(sig_c), 3L)

  # ── targets ────────────────────────────────────────────────────────────────
  obj_t <- rep(seq_len(J), n_targets)                  # object of each target
  nt    <- length(obj_t)
  u     <- matrix(stats::rnorm(nt * 3L), ncol = 3L)
  u     <- u / sqrt(rowSums(u^2))                      # uniform direction
  rad   <- ifelse(shape[obj_t] == "ball",
                  R[obj_t] * stats::runif(nt)^(1/3),   # uniform in the volume
                  R[obj_t])                            # on the surface
  Tg    <- u * rad

  # ── linker: one common offset per target ───────────────────────────────────
  link <- as.numeric(label$link_nm %||% 0)
  if (is.finite(link) && link > 0) {
    v <- matrix(stats::rnorm(nt * 3L), ncol = 3L); v <- v / sqrt(rowSums(v^2))
    Tg <- Tg + v * abs(stats::rnorm(nt, 0, link * sqrt(pi / 2)))
  }

  # ── dyes per target ────────────────────────────────────────────────────────
  nf <- as.numeric(label$n_fluor %||% 1)
  n_per <- if (!is.finite(nf) || nf <= 1) rep(1L, nt) else pmax(1L, stats::rpois(nt, nf))
  t_of_f <- rep(seq_len(nt), n_per)
  Fp <- Tg[t_of_f, , drop = FALSE]
  ds <- as.numeric(label$dye_spread_nm %||% 0)
  if (is.finite(ds) && ds > 0) Fp <- Fp + matrix(stats::rnorm(length(Fp), 0, ds), ncol = 3L)

  # ── blinks -> traces ───────────────────────────────────────────────────────
  lam <- as.numeric(label$blink_lambda %||% 0)
  k   <- 1L + if (is.finite(lam) && lam > 0) stats::rpois(nrow(Fp), lam) else 0L
  f_of_tr <- rep(seq_len(nrow(Fp)), k)
  Tr <- Fp[f_of_tr, , drop = FALSE] +
        sweep(matrix(stats::rnorm(length(f_of_tr) * 3L), ncol = 3L), 2L, sig_c, "*")
  if (!isTRUE(use_z)) Tr[, 3] <- 0                     # 2-D data: projection
  obj_tr <- obj_t[t_of_f[f_of_tr]]                     # object of each trace

  # Spread the objects out so nothing links across them. The spacing exceeds
  # every interaction length in play (object size, label, merge, Median-Cluster eps).
  span <- 4 * max(R) + 10 * (link + ds) + 4 * (c2$eps %||% 0) +
          4 * (c2$prefilter_r %||% 0) + 1000
  shift <- (obj_tr - 1) * span
  Tr[, 1] <- Tr[, 1] + shift

  # ── de-blink merge ─────────────────────────────────────────────────────────
  if (unit == "molecule") {
    P   <- apply_deblink_weights(Tr, w)                # same metric as the app
    mol <- .hollow_link_complete(P, thr)
    cnt <- tabulate(mol)
    M   <- rowsum(Tr, mol, reorder = TRUE) / cnt       # molecule = centre of its traces
    obj_m <- as.vector(rowsum(obj_tr, mol, reorder = TRUE) / cnt)  # never spans objects
  } else {
    M <- Tr; obj_m <- obj_tr
  }

  # Members per object BEFORE the trim, so the caller can see how much of each
  # object survived it (a structure that Median Clustering splits into pieces).
  n_pre <- tabulate(obj_m, nbins = J)

  # ── Median Clustering trim: keep each object's largest cluster ─────────────
  if (!is.null(c2)) {
    lab <- do.call(run_cluster2_grouping, c(list(pts = M), c2))
    keep <- lab > 0L
    if (!any(keep)) return(structure(data.frame(obj = integer(), x = numeric(),
                                                y = numeric(), z = numeric()), n_pre = n_pre))
    # Objects sit far apart, so every Median Cluster lies inside ONE object.
    # Largest cluster per object: order clusters by (object, size desc), take
    # the first per object.
    csz  <- tabulate(lab[keep])                        # members per cluster
    cobj <- integer(length(csz))
    cobj[lab[keep]] <- obj_m[keep]                     # object of each cluster
    cid  <- which(csz > 0L)
    o    <- cid[order(cobj[cid], -csz[cid])]
    best <- o[!duplicated(cobj[o])]                    # largest cluster of each object
    keep <- keep & lab %in% best
    M <- M[keep, , drop = FALSE]; obj_m <- obj_m[keep]
  }

  M[, 1] <- M[, 1] - (obj_m - 1) * span                # back to each object's frame
  structure(data.frame(obj = as.integer(obj_m), x = M[, 1], y = M[, 2], z = M[, 3]),
            n_pre = n_pre)
}


# =============================================================================
# hollow_test() - RANK EACH OBSERVED CLUSTER AGAINST MATCHED BALL AND SHELL NULLS
# =============================================================================
# GOAL: the per-cluster table behind the pooled result and the radial plot.
#
# STEP BY STEP
#   1. Pilot: how many members does one target produce after labelling, merge
#      and trim (rho)? Used only to centre the target-count proposals.
#   2. For each cluster and each shape, propose n_prop objects:
#        n_targets ~ (n_obs / rho) * exp(U(-0.15, 0.15))
#        R         ~ R0 * exp(U(-0.2, 0.2)), with R0 solving
#                    rms_obs^2 = c_shape * R0^2 + blur^2
#                    (c = 3/5 ball, 1 shell in 3-D; 1/2 and 2/3 projected).
#   3. Simulate them all in one batch; compute stats with the same function.
#   4. Accept a proposal when its member count is within max(1, 10%) and its RMS
#      radius within 10% of the cluster's. Fewer than min_accept accepted after
#      a widened second round -> ranks are NA for that cluster.
#   5. Regression-adjust the accepted h to the cluster's exact count and radius
#      (adjust = TRUE), then
#      rank = P(null h < observed h) + 0.5 P(tie), per shape. sep_auc = AUC of
#      the accepted shell h against the accepted ball h. asph_flag = observed
#      asphericity above the 95th percentile of the accepted ball objects (an
#      N-aware "not round" flag; a few points read as elongated even on a sphere).
#
# ARGS
#   obs    : data.frame(cluster2, x, y, z) from hollow_observed_members()
#   label  : list(n_fluor, link_nm, dye_spread_nm, blink_lambda)
#   sig_c, thr, w, use_z, c2, unit : passed to hollow_simulate_batch()
#   min_members : clusters with fewer members are not tested
# RETURNS list(table = per-cluster data.frame,
#              obs_r = list of r/rms per tested cluster,
#              null_r = list(ball = list per cluster of lists of r/rms,
#                            shell = ...))
hollow_test <- function(obs, label, sig_c = 2, thr = 10, w = NULL, use_z = TRUE,
                        c2 = NULL, unit = "molecule", min_members = 8L,
                        n_prop = 300L, min_accept = 40L, seed = 20261130L,
                        centre = "sphere", adjust = TRUE) {
  if (is.null(obs) || !nrow(obs)) return(NULL)
  os <- hollow_object_stats(obs[, c("x", "y", "z")], obs$cluster2, use_z, centre)
  st <- os$stats
  ok <- st$n >= min_members & is.finite(st$h)
  if (!any(ok)) return(NULL)
  st <- st[ok, , drop = FALSE]
  obs_r <- os$r_norm[ok]
  K <- nrow(st)

  # Squared blur on the radius: linker E|d|^2 = link^2*pi/2, dye spread and the
  # centroid precision per axis. Only centres the proposals; acceptance decides.
  d_eff <- if (isTRUE(use_z)) 3 else 2
  link  <- as.numeric(label$link_nm %||% 0); ds <- as.numeric(label$dye_spread_nm %||% 0)
  blur2 <- (link^2 * pi / 2) * d_eff / 3 + d_eff * ds^2 + d_eff * mean(rep_len(sig_c, 3)^2)
  cfac  <- if (isTRUE(use_z)) c(ball = 3/5, shell = 1) else c(ball = 1/2, shell = 2/3)

  sim_stats <- function(nt, R, shape) {                 # simulate + measure a batch
    sim <- hollow_simulate_batch(nt, R, shape, label, sig_c, thr, w, use_z, c2, unit)
    if (!nrow(sim)) return(NULL)
    out <- hollow_object_stats(sim[, c("x", "y", "z")], sim$obj, use_z, centre)
    out$stats$kept <- out$stats$n / attr(sim, "n_pre")[out$stats$group]  # share surviving the trim
    out
  }

  .hollow_with_seed(seed, {
    # 1. pilot for rho (members per target), at the median cluster
    n_med <- stats::median(st$n); r_med <- stats::median(st$rms)
    R_pil <- c(sqrt(max(1, r_med^2 - blur2) / cfac[["ball"]]),
               sqrt(max(1, r_med^2 - blur2) / cfac[["shell"]]))
    pil <- sim_stats(rep(max(2L, round(n_med)), 200L),
                     rep(R_pil, each = 100L), rep(c("ball", "shell"), each = 100L))
    rho <- if (is.null(pil)) 1 else max(0.05, stats::median(pil$stats$n) / max(2L, round(n_med)))

    # 2-4. propose, simulate, accept; a widened second round for sparse clusters
    run_round <- function(idx, n_each, widen) {
      shapes <- c("ball", "shell")
      # One row per proposal: cluster index, shape, proposed target count and radius.
      pi_ <- rep(rep(idx, each = 2L), each = n_each)                    # cluster
      psh <- rep(rep(shapes, times = length(idx)), each = n_each)       # shape
      R0  <- sqrt(pmax(1, st$rms[pi_]^2 - blur2) / cfac[psh])           # radius that fits rms
      np  <- length(pi_)
      prop <- data.frame(i = pi_, shape = psh,
                         nt = pmax(2L, round(st$n[pi_] / rho * exp(stats::runif(np, -0.15, 0.15) * widen))),
                         R  = R0 * exp(stats::runif(np, -0.2, 0.2) * widen),
                         stringsAsFactors = FALSE)
      ss <- sim_stats(prop$nt, prop$R, prop$shape)
      if (is.null(ss)) return(NULL)
      prop$n <- NA_real_; prop$rms <- NA_real_; prop$h <- NA_real_; prop$asph <- NA_real_
      ii <- ss$stats$group                              # object index into prop
      prop$n[ii] <- ss$stats$n; prop$rms[ii] <- ss$stats$rms
      prop$h[ii] <- ss$stats$h; prop$asph[ii] <- ss$stats$asph
      prop$kept <- NA_real_; prop$kept[ii] <- ss$stats$kept
      prop$r <- vector("list", nrow(prop)); prop$r[ii] <- ss$r_norm
      # acceptance against the cluster each proposal was drawn for
      tol_n <- pmax(1, 0.1 * st$n[prop$i])
      prop$acc <- is.finite(prop$h) &
                  abs(prop$n - st$n[prop$i]) <= tol_n &
                  abs(log(prop$rms / st$rms[prop$i])) <= 0.1
      prop[prop$acc, , drop = FALSE]
    }
    acc <- run_round(seq_len(K), n_prop, 1)
    cnt_acc <- function(a, sh) vapply(seq_len(K), function(i)
      sum(a$i == i & a$shape == sh), integer(1))
    short <- which(pmin(cnt_acc(acc, "ball"), cnt_acc(acc, "shell")) < min_accept)
    if (length(short)) acc <- rbind(acc, run_round(short, 3L * n_prop, 1.3))

    # 5. per-cluster ranks and diagnostics
    rank_of <- function(v, x) if (length(v) < min_accept) NA_real_ else
      (sum(v < x) + 0.5 * sum(v == x)) / length(v)
    # Regression adjustment (Beaumont, Zhang & Balding 2002): an accepted null
    # object still differs a little from the cluster in member count and radius,
    # and h moves with both. Regress log h on those differences among the
    # accepted objects and remove the fitted part, so every null value refers to
    # exactly the cluster's own count and radius. log h, so the correction is
    # proportional and cannot push h below zero.
    adj_h <- function(sel, i) {
      h <- acc$h[sel]
      if (!isTRUE(adjust) || length(h) < min_accept) return(h)
      dl <- log(acc$rms[sel] / st$rms[i]); dn <- acc$n[sel] - st$n[i]
      lh <- log(h)
      X  <- if (stats::sd(dn) > 0) cbind(dl, dn) else cbind(dl)
      fit <- tryCatch(stats::lm.fit(cbind(1, X), lh), error = function(e) NULL)
      if (is.null(fit) || any(!is.finite(fit$coefficients))) return(h)
      exp(lh - drop(X %*% fit$coefficients[-1]))
    }
    tab <- do.call(rbind, lapply(seq_len(K), function(i) {
      hb <- adj_h(acc$i == i & acc$shape == "ball",  i)
      hs <- adj_h(acc$i == i & acc$shape == "shell", i)
      ab <- acc$asph[acc$i == i & acc$shape == "ball"]
      auc <- if (length(hb) >= min_accept && length(hs) >= min_accept)
        mean(outer(hs, hb, ">") + 0.5 * outer(hs, hb, "==")) else NA_real_
      data.frame(cluster2 = st$group[i], n_members = st$n[i],
                 rms_radius_nm = st$rms[i], h = st$h[i],
                 rank_ball = rank_of(hb, st$h[i]), rank_shell = rank_of(hs, st$h[i]),
                 sep_auc = auc, n_null_ball = length(hb), n_null_shell = length(hs),
                 asphericity = st$asph[i],
                 # Median share of a matched null object that survived Median
                 # Clustering. Well below 1 means objects like this one are split
                 # by eps2, so the cluster is likely a fragment of a larger structure.
                 null_kept = stats::median(acc$kept[acc$i == i], na.rm = TRUE),
                 asph_flag = length(ab) >= min_accept &&
                   isTRUE(st$asph[i] > stats::quantile(ab, 0.95, na.rm = TRUE)),
                 stringsAsFactors = FALSE)
    }))
    null_r <- lapply(c(ball = "ball", shell = "shell"), function(sh)
      lapply(seq_len(K), function(i) acc$r[acc$i == i & acc$shape == sh]))
    list(table = tab, obs_r = unname(obs_r), null_r = null_r, rho = rho)
  })
}


# =============================================================================
# hollow_pooled() - THE POPULATION ANSWER
# =============================================================================
# GOAL: combine per-cluster ranks into the headline. Under a null the ranks are
#   uniform, so their mean has SD 1/sqrt(12 K) (or wider, see below). Two
#   one-sided tests:
#     p_vs_ball : clusters more hollow than filled balls (mean rank_ball high)
#     p_vs_shell: clusters more filled than thin shells (mean rank_shell low)
#   The verdict names which null(s) the data reject at `alpha`.
# RETURNS one-row data.frame.
hollow_pooled <- function(tab, alpha = 0.05) {
  ok <- is.finite(tab$rank_ball) & is.finite(tab$rank_shell)
  K  <- sum(ok)
  if (!K) return(NULL)
  rb <- tab$rank_ball[ok]; rs <- tab$rank_shell[ok]
  mb <- mean(rb); ms <- mean(rs)
  # SE of the mean rank from the OBSERVED rank variance, floored at the uniform
  # 1/12. Matched-null ranks are slightly overdispersed (measured: variance 0.089
  # against 1/12 = 0.083 on simulated filled balls), and the bare 1/12 roughly
  # doubled the false-positive rate. The floor keeps the test from ever being more
  # liberal than the uniform theory when the ranks happen to bunch up.
  v_of <- function(r) if (length(r) > 1L) max(stats::var(r), 1 / 12) else 1 / 12
  se_b <- sqrt(v_of(rb) / K); se_s <- sqrt(v_of(rs) / K)
  p_b <- stats::pnorm((mb - 0.5) / se_b, lower.tail = FALSE)   # hollower than filled
  p_s <- stats::pnorm((ms - 0.5) / se_s, lower.tail = TRUE)    # fuller than a shell
  rej_b <- p_b < alpha; rej_s <- p_s < alpha
  verdict <- if (rej_b && !rej_s) "consistent with a shell"
             else if (!rej_b && rej_s) "consistent with filled"
             else if (rej_b && rej_s) "between filled and a thin shell (thick shell or a mix)"
             else "undecided: the data cannot separate filled from shell"
  data.frame(n_clusters = K, mean_rank_ball = mb, p_vs_ball = p_b,
             mean_rank_shell = ms, p_vs_shell = p_s,
             median_sep_auc = stats::median(tab$sep_auc[ok], na.rm = TRUE),
             verdict = verdict, stringsAsFactors = FALSE)
}


# =============================================================================
# hollow_radial_curves() - POOLED CUMULATIVE RADIAL PROFILE WITH NULL BANDS
# =============================================================================
# GOAL: the picture behind the test. For each cluster, the fraction of members
#   within r (r scaled by the cluster's own RMS radius, so clusters of different
#   size share an axis); averaged over clusters with equal weight. The two null
#   bands come from drawing one accepted null object per cluster, B times.
#   A shell rises steeply near r/rms = 1; a filled ball rises gradually from 0.
# RETURNS data.frame(x, obs, ball_lo, ball_med, ball_hi, shell_lo, shell_med,
#   shell_hi), or NULL when no cluster has matched null objects.
hollow_radial_curves <- function(res, grid = seq(0, 2, by = 0.02), B = 200L,
                                 seed = 20261130L) {
  ecdf_on <- function(r) findInterval(grid, sort(r)) / length(r)   # F(grid) for one object
  # Only clusters that have matched objects under BOTH nulls, so the observed
  # curve and the two bands average over the same set of clusters.
  has <- lengths(res$null_r$ball) > 0L & lengths(res$null_r$shell) > 0L
  if (!any(has)) return(NULL)
  obs <- rowMeans(vapply(res$obs_r[has], ecdf_on, numeric(length(grid))))
  band <- function(sh) .hollow_with_seed(seed, {
    lst <- res$null_r[[sh]]
    reps <- vapply(seq_len(B), function(b) rowMeans(vapply(lst[has], function(objs)
      ecdf_on(objs[[sample.int(length(objs), 1L)]]), numeric(length(grid)))),
      numeric(length(grid)))
    t(apply(reps, 1L, stats::quantile, c(0.025, 0.5, 0.975)))
  })
  bb <- band("ball"); sb <- band("shell")
  data.frame(x = grid, obs = obs,
             ball_lo = bb[, 1], ball_med = bb[, 2], ball_hi = bb[, 3],
             shell_lo = sb[, 1], shell_med = sb[, 2], shell_hi = sb[, 3])
}


# =============================================================================
# hollow_radial_hist() - ONE CLUSTER'S RADIAL HISTOGRAM WITH ITS OWN REFERENCES
# =============================================================================
# GOAL: the per-cluster picture in nanometres: how many members sit at each
#   distance from the centre, next to what a filled ball and a thin shell of the
#   same member count and size would give after the same processing.
#
# WHY THE REFERENCES ARE DRAWN
#   A raw radial histogram of a FILLED ball also peaks toward its edge: the
#   volume of a layer at radius r grows as r^2, so a uniform ball has pdf
#   3r^2/R^3 and its mode at R. Read alone, a filled cluster looks like a shell.
#   The matched references show where each kind of object puts its members.
#
# ARGS
#   r_nm   : the cluster's member radii in nm
#   null_b, null_s : lists of matched reference objects, each a vector of r/rms
#            (as stored by hollow_test); rescaled by the cluster's own `rms`
#   rms    : the cluster's RMS radius in nm
#   breaks : histogram bin edges in nm
# Reference counts are rescaled to the cluster's member count (a matched object
# holds within 10% as many members), then summarised per bin as the mean
# (expected members) and the 2.5-97.5% quantiles.
# RETURNS data.frame(lo, hi, mid, obs, ball_lo, ball_mean, ball_hi, shell_lo,
#   shell_mean, shell_hi); reference columns are NA without matched objects.
hollow_radial_hist <- function(r_nm, null_b, null_s, rms, breaks) {
  n_obs <- length(r_nm)
  cnt <- function(r) graphics::hist(pmin(r, max(breaks)), breaks = breaks,
                                    plot = FALSE, right = FALSE,
                                    include.lowest = TRUE)$counts
  ref <- function(lst) {
    if (!length(lst)) return(matrix(NA_real_, length(breaks) - 1L, 3L))
    m <- vapply(lst, function(rn) cnt(rn * rms) * n_obs / length(rn),  # scaled to n_obs
                numeric(length(breaks) - 1L))
    m <- matrix(m, nrow = length(breaks) - 1L)
    # MEAN expected count per bin. A per-bin median is 0 wherever a bin holds
    # fewer than one member on average, which with 10-30 members is most bins,
    # so it erased the filled reference near the centre.
    cbind(t(apply(m, 1L, stats::quantile, c(0.025, 0.975), na.rm = TRUE)),
          rowMeans(m))[, c(1, 3, 2), drop = FALSE]
  }
  b <- ref(null_b); s <- ref(null_s)
  data.frame(lo = utils::head(breaks, -1L), hi = breaks[-1L],
             mid = (utils::head(breaks, -1L) + breaks[-1L]) / 2,
             obs = cnt(r_nm),
             ball_lo = b[, 1], ball_mean = b[, 2], ball_hi = b[, 3],
             shell_lo = s[, 1], shell_mean = s[, 2], shell_hi = s[, 3])
}


# =============================================================================
# hollow_null_params() - THE FORWARD-MODEL SETTINGS FOR ONE FILE AND CHANNEL
# =============================================================================
# GOAL: one place that turns a prepared file and the session settings into the
#   arguments hollow_test() needs, so the pooled Hollow-or-Filled panel and the
#   Single Cluster Analysis panel simulate their references identically.
#
# WHAT IS READ FROM WHERE (mirrors apply_clustering_pipeline)
#   unit   : "molecule" when de-blinking ran, else "trace"
#   thr    : the de-blink threshold of THIS channel, computed on the whole file
#            (deblink_threshold_for_channel), falling back to eps_centroid
#   w      : per-axis de-blink weights when anisotropic de-blinking is on
#   use_z  : TRUE only when the file carries a real (varying) z
#   sig_c  : trace-centroid precision per axis = localization spread of the
#            channel / sqrt(median localizations per trace)
#   c2     : the Median Clustering arguments of run_cluster2_grouping()
#
# ARGS
#   df      : the whole prepared file (filtered + clustered)
#   ch_df   : the rows of the channel being analysed (df itself with one channel)
#   s       : smlm settings (smlm_settings_from_input / smlm_settings)
#   deblink : whether de-blinking is switched on
# RETURNS list(unit, thr, w, use_z, sig_c, c2)
hollow_null_params <- function(df, ch_df, s, deblink = TRUE) {
  unit <- if (isTRUE(deblink) && "cluster" %in% names(df) &&
              any(df$cluster > 0, na.rm = TRUE)) "molecule" else "trace"
  thr_by_ch <- if (unit == "molecule") deblink_threshold_for_channel(df, s) else list()
  ch  <- if ("channel" %in% names(ch_df)) as.character(ch_df$channel[1]) else "1"
  thr <- thr_by_ch[[ch]] %||% s$eps_centroid                   # this channel's merge distance
  w <- if (unit == "molecule" && isTRUE(s$deblink_anisotropic))
         deblink_axis_weights(df, min_n = s$sd_min_locs)$w else NULL
  # Real z only: a 2-D file carries a constant z, and its reference is a projection.
  use_z <- "z" %in% names(df) && any(is.finite(df$z) & df$z != 0) &&
           isTRUE(stats::sd(df$z, na.rm = TRUE) > 1e-6)
  n_loc <- stats::median(tabulate(match(ch_df$tid, unique(ch_df$tid))))  # locs per trace
  sig_c <- smlm_loc_precision_nm(ch_df, per_axis = TRUE) / sqrt(max(1, n_loc))
  c2p <- cluster2_params_for(s, df)                              # this file's eps / minPts
  c2 <- list(method = s$cluster2_method, eps = c2p$eps2, minPts = c2p$minpts2,
             xi = s$cluster2_xi, prefilter = isTRUE(s$cluster2_prefilter),
             prefilter_r = s$cluster2_prefilter_r, prefilter_min = s$cluster2_prefilter_min,
             prune = isTRUE(s$cluster2_prune), prune_tol = s$cluster2_prune_tol,
             core_only = isTRUE(s$cluster2_core_only), min_members = s$cluster2_min_members)
  list(unit = unit, thr = thr, w = w, use_z = use_z, sig_c = sig_c, c2 = c2)
}

