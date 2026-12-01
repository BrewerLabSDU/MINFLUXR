## ─────────────────────────────────────────────────────────────────────────────
## tests/validation/hollow_calibration.R  -  Hollow or Filled: calibration & power
## ─────────────────────────────────────────────────────────────────────────────
##
## PURPOSE
##   The Hollow or Filled panel (R/smlm_hollow.R) makes two one-sided calls per
##   dataset: "hollower than a filled ball" and "fuller than a thin shell". Each
##   must reject at the nominal rate when its reference is true, and should reject
##   the wrong reference often. Measured here, on replicate experiments of K
##   simulated clusters whose member count (8-40 targets) and radius (40-150 nm)
##   vary within an experiment:
##     mean_rank_*   mean per-cluster rank against each reference (0.5 under it)
##     typeI_*       P(p < 0.05) when that reference generated the data (~0.05)
##     power_*       P(p < 0.05) when the other reference generated the data
##     sep_auc       median per-cluster separability of the two references
##
## Observed clusters and references come from the same forward model
## (hollow_simulate_batch): nanobody preset, trace-centroid precision (2, 2, 1.2)
## nm, de-blink threshold 10 nm, DBSCAN eps 200 nm / minPts 4. 3-D and the 2-D
## projection are both run.
##
## RUN   Rscript tests/validation/hollow_calibration.R [n_reps] [K]   (~10-25 min)
## OUT   tests/validation/results/hollow_calibration.csv
## ─────────────────────────────────────────────────────────────────────────────
args   <- commandArgs(trailingOnly = TRUE)
n_reps <- if (length(args) >= 1) as.integer(args[1]) else 100L
K      <- if (length(args) >= 2) as.integer(args[2]) else 20L
root <- normalizePath(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(), value = TRUE))), "..", ".."))
setwd(root)
suppressMessages(suppressWarnings({ source("packages.R"); source("helpers_shared.R"); source("helpers_smlm.R") }))

lab   <- minflux_label_presets()[["Nanobody (DOL ≈1)"]]
c2    <- list(method = "dbscan", eps = 200, minPts = 4)
sig_c <- c(2, 2, 1.2)

# One replicate experiment: K clusters of one shape, tested against both references.
one_rep <- function(shape, seed, use_z) {
  set.seed(seed)
  n <- sample(8:40, K, replace = TRUE)
  R <- exp(stats::runif(K, log(40), log(150)))
  sim <- hollow_simulate_batch(n, R, rep(shape, K), lab, sig_c, 10, use_z = use_z, c2 = c2)
  obs <- data.frame(cluster2 = sim$obj, x = sim$x, y = sim$y, z = sim$z)
  res <- hollow_test(obs, lab, sig_c = sig_c, thr = 10, use_z = use_z, c2 = c2,
                     min_members = 5, n_prop = 200, seed = seed + 1)
  pl <- hollow_pooled(res$table)
  data.frame(shape, use_z, seed, n_clusters = pl$n_clusters,
             mean_rank_ball = pl$mean_rank_ball, mean_rank_shell = pl$mean_rank_shell,
             p_vs_ball = pl$p_vs_ball, p_vs_shell = pl$p_vs_shell,
             sep_auc = pl$median_sep_auc)
}

grid <- expand.grid(rep = seq_len(n_reps), shape = c("ball", "shell"),
                    use_z = c(TRUE, FALSE), stringsAsFactors = FALSE)
out <- do.call(rbind, lapply(seq_len(nrow(grid)), function(i)
  one_rep(grid$shape[i], 1000L * (grid$shape[i] == "shell") + grid$rep[i], grid$use_z[i])))

dir.create(file.path("tests", "validation", "results"), showWarnings = FALSE)
utils::write.csv(out, file.path("tests", "validation", "results", "hollow_calibration.csv"),
                 row.names = FALSE)

for (z in c(TRUE, FALSE)) for (sh in c("ball", "shell")) {
  o <- out[out$use_z == z & out$shape == sh, ]
  cat(sprintf("%s %-5s | mean rank vs ball %.3f vs shell %.3f | P(p_vs_ball<.05) %.2f | P(p_vs_shell<.05) %.2f | sep %.2f\n",
              if (z) "3-D" else "2-D", sh, mean(o$mean_rank_ball), mean(o$mean_rank_shell),
              mean(o$p_vs_ball < 0.05), mean(o$p_vs_shell < 0.05), stats::median(o$sep_auc)))
}
cat("Nominal: ball rows P(p_vs_ball<.05) ~ 0.05; shell rows P(p_vs_shell<.05) ~ 0.05.\n")
