## ─────────────────────────────────────────────────────────────────────────────
## server/smlm/35_hollowness.R  -  panel: hollow or filled (radial test)
## ─────────────────────────────────────────────────────────────────────────────
## Part of smlm_server(). Not a standalone script: its statements are evaluated in
## the server function's environment, in file-name order (server/parts.R).
##
## Run handler, pooled summary, per-cluster radial histograms, pooled radial
## profile / rank plot, notes and download.
## The computation lives in R/smlm_hollow.R; this file only gathers the inputs
## from the current settings and the prepared data, per file and channel.
##
## INTERFACE (generated: Rscript tools/server_map.R --headers; do not edit by hand)
##   DEFINES for other parts:
##     hollow_label_for
##   READS from other parts:
##     01_view_upload: smlm_file_store
##     20_dataset_groups: apply_dataset_groups
##     23_prepared_cache: .stale_badge, cluster2_label, deblink_on,
##                        prepared_df
## END INTERFACE
## ─────────────────────────────────────────────────────────────────────────────

## ── Hollow or filled ──────────────────────────────────────────────────────────
hollow_results <- reactiveVal(NULL)   # list(table, obs_r, null_r) pooled over files
hollow_params  <- reactiveVal(NULL)   # compute settings frozen at Run (stale badge)

# GOAL: the label model the references are simulated with, from a preset
#   selector or its Custom fields. Same presets as the Simulator and the GT
#   estimator. `prefix` names the panel's inputs ("hollow" here, "viewer" in
#   Single Cluster Analysis), so both panels read their own controls the same way.
hollow_label_for <- function(prefix = "hollow") {
  inp <- function(k, d) input[[paste0(prefix, "_", k)]] %||% d
  nm  <- inp("label_preset", "Nanobody (DOL ≈1)")
  if (identical(nm, "Custom"))
    return(list(n_fluor       = inp("fluor_custom", 1),
                link_nm       = inp("link_custom", 3),
                dye_spread_nm = inp("spread_custom", 0),
                blink_lambda  = inp("blink_custom", 0.2)))
  minflux_label_presets()[[nm]]
}

# GOAL: the live compute settings, compared against the frozen ones for the badge.
hollow_live_params <- function() list(
  label = input$hollow_label_preset, `min members` = input$hollow_min_members,
  simulations = input$hollow_nsim, `all files` = isTRUE(input$hollow_all_files))

observeEvent(input$run_hollow, {
  store <- smlm_file_store()
  if (!length(store)) {
    showNotification("No files loaded.", type = "warning"); return()
  }
  if (!isTRUE(input$hollow_all_files)) {                       # active file only
    af <- input$active_file
    if (!is.null(af) && af %in% names(store)) store <- store[af]
  }
  if (!isTRUE(input$enable_cluster2)) {
    showNotification(sprintf("Enable %s and press Plot first.", cluster2_label()),
                     type = "warning"); return()
  }
  s      <- smlm_settings_from_input(input)                    # same settings as the pipeline
  label  <- hollow_label_for("hollow")
  min_m  <- max(5L, as.integer(input$hollow_min_members %||% 8L))
  n_prop <- max(100L, as.integer(input$hollow_nsim %||% 300L))
  tabs <- list(); obs_r <- list(); null_b <- list(); null_s <- list()
  withProgress(message = "Hollow or filled: simulating matched nulls...", value = 0, {
    for (k in seq_along(store)) {
      fname <- names(store)[[k]]
      incProgress(1 / length(store), detail = fname)
      df <- prepared_df(fname)                                 # cached filter -> cluster chain
      if (is.null(df) || !nrow(df) || !"cluster2" %in% names(df)) next

      for (pt in channel_parts(df, fname)) {
        sub <- pt$df
        # Reference-model settings of this file and channel (shared with Single
        # Cluster Analysis): de-blink threshold and weights from the whole file,
        # centroid precision from the channel, Median Clustering as configured.
        np  <- hollow_null_params(df, sub, s, deblink = deblink_on())
        obs <- hollow_observed_members(sub)
        res <- tryCatch(
          hollow_test(obs, label, sig_c = np$sig_c, thr = np$thr, w = np$w,
                      use_z = np$use_z, c2 = np$c2, unit = np$unit,
                      min_members = min_m, n_prop = n_prop),
          error = function(e) { message("hollow_test: ", conditionMessage(e)); NULL })
        if (is.null(res)) next
        res$table$dataset <- pt$tag
        res$table$unit    <- np$unit
        tabs[[pt$tag]] <- res$table
        obs_r  <- c(obs_r,  res$obs_r)
        null_b <- c(null_b, res$null_r$ball)
        null_s <- c(null_s, res$null_r$shell)
      }
    }
  })

  tab <- do.call(rbind, tabs)
  if (is.null(tab) || !nrow(tab)) {
    showNotification(sprintf(paste0("No Median Cluster with at least %d members. ",
                                    "Enable %s and press Plot for each file."),
                             min_m, cluster2_label()), type = "warning")
    hollow_results(NULL); return()
  }
  rownames(tab) <- NULL
  hollow_results(list(table = tab, obs_r = obs_r,
                      null_r = list(ball = null_b, shell = null_s)))
  hollow_params(hollow_live_params())
  # Dataset selector of the per-cluster histogram: the active file when it has
  # tested clusters, else the first dataset.
  ds <- unique(tab$dataset)
  af <- input$active_file
  updateSelectInput(session, "hollow_hist_dataset", choices = ds,
                    selected = if (!is.null(af) && af %in% ds) af else ds[1])
  showNotification(sprintf("Hollow or filled: %d cluster(s) tested across %d file(s).",
                           nrow(tab), length(unique(tab$dataset))),
                   type = "message", duration = 3)
})

output$hollow_stale <- renderUI(.stale_badge(hollow_live_params(), hollow_params()))

# GOAL: the headline. One pooled row per dataset (or dataset group) plus "All".
hollow_summary_table <- reactive({
  res <- hollow_results()
  req(res)
  tab <- apply_dataset_groups(res$table)
  sets <- c(list(All = tab), split(tab, tab$dataset))
  if (length(unique(tab$dataset)) < 2L) sets <- sets["All"]   # no point repeating one set
  rows <- lapply(names(sets), function(nm) {
    p <- hollow_pooled(sets[[nm]])
    if (is.null(p)) return(NULL)
    cbind(dataset = nm, p)
  })
  do.call(rbind, rows)
})

output$hollow_summary <- renderUI({
  sm <- hollow_summary_table()
  if (is.null(sm) || !nrow(sm)) return(NULL)
  fmt_p <- function(p) if (p < 0.001) "< 0.001" else sprintf("%.3f", p)
  rows <- lapply(seq_len(nrow(sm)), function(i) tags$tr(
    tags$td(sm$dataset[i]), tags$td(sm$n_clusters[i]),
    tags$td(sprintf("%.2f", sm$mean_rank_ball[i])),  tags$td(fmt_p(sm$p_vs_ball[i])),
    tags$td(sprintf("%.2f", sm$mean_rank_shell[i])), tags$td(fmt_p(sm$p_vs_shell[i])),
    tags$td(sprintf("%.2f", sm$median_sep_auc[i])), tags$td(tags$b(sm$verdict[i]))))
  tags$table(class = "table table-condensed", style = "font-size:0.85em; margin-top:6px;",
    tags$thead(tags$tr(
      tags$th("Dataset"), tags$th("Clusters"),
      tags$th("Rank vs filled"), tags$th("p (hollower)"),
      tags$th("Rank vs shell"),  tags$th("p (fuller)"),
      tags$th("Separability"),   tags$th("Reading"))),
    tags$tbody(rows))
})

# GOAL: one line per caution that applies to THIS result.
output$hollow_notes <- renderUI({
  res <- hollow_results()
  if (is.null(res)) return(NULL)
  tab <- res$table
  K   <- nrow(tab)
  na_rank <- sum(!is.finite(tab$rank_ball) | !is.finite(tab$rank_shell))
  frag    <- sum(is.finite(tab$null_kept) & tab$null_kept < 0.8)
  asph    <- sum(tab$asph_flag, na.rm = TRUE)
  small   <- sum(tab$n_members < 15)
  sep     <- stats::median(tab$sep_auc, na.rm = TRUE)
  line <- function(...) tags$div(style = "font-size:0.82em; color:#7a5c00; margin-top:3px;", ...)
  tagList(
    if (is.finite(sep) && sep < 0.65)
      line(sprintf("Separability %.2f: at these cluster sizes and this label, filled and shell objects look alike. A non-significant result here carries little information.", sep)),
    if (small > 0)
      line(sprintf("%d of %d clusters have fewer than 15 members; each carries little information alone and counts only through the pooled result.", small, K)),
    if (frag > 0)
      line(sprintf("%d cluster(s) match objects that %s usually splits into pieces; these may be fragments of larger structures. Increase eps2 if so.", frag, cluster2_label())),
    if (asph > 0)
      line(sprintf("%d cluster(s) are less round than a sphere sampled with the same member count (flagged in the table); a spherical radial profile describes them poorly.", asph)),
    if (na_rank > 0)
      line(sprintf("%d cluster(s) had too few matched null objects and are left out of the pooled result. Raising the simulation count can recover them.", na_rank))
  )
})

# GOAL: radial distance histograms in nm, one step curve per tested cluster of
#   the chosen dataset (members per bin against distance from its centre).
#   Single clusters, with their matched references, are inspected in the Single
#   Cluster Analysis panel.
build_hollow_hist_fig <- function(res) {
  tab <- res$table
  bw  <- max(1, as.numeric(input$hollow_bin_nm %||% 10))
  r_nm <- function(i) res$obs_r[[i]] * tab$rms_radius_nm[i]      # back to nm

  idx <- which(tab$dataset == (input$hollow_hist_dataset %||% tab$dataset[1]))
  shiny::validate(shiny::need(length(idx) > 0, "No tested clusters in this dataset."))
  top <- max(unlist(lapply(idx, r_nm)), na.rm = TRUE)
  br  <- seq(0, ceiling(top / bw) * bw + bw, by = bw)
  fig <- plotly::plot_ly()
  for (i in idx) {
    cnt <- graphics::hist(r_nm(i), breaks = br, plot = FALSE, right = FALSE,
                          include.lowest = TRUE)$counts
    mid <- (utils::head(br, -1L) + br[-1L]) / 2
    fig <- fig %>% plotly::add_lines(
      x = mid, y = cnt, line = list(shape = "hvh", width = 1.6),
      name = sprintf("Cluster %s (n = %d)", tab$cluster2[i], tab$n_members[i]),
      hovertemplate = paste0(sprintf("Cluster %s<br>rank vs filled %.2f, vs shell %.2f<br>",
                                     tab$cluster2[i], tab$rank_ball[i], tab$rank_shell[i]),
                             "%{x:.0f} nm: %{y} members<extra></extra>"))
  }
  fig %>% plotly::layout(
    xaxis = list(title = "Distance from cluster centre (nm)", rangemode = "tozero"),
    yaxis = list(title = "Members per bin", rangemode = "tozero"),
    legend = list(orientation = "v"),
    paper_bgcolor = "white", plot_bgcolor = "white")
}

# GOAL: the picture. Profile = pooled cumulative radial fraction with the two
#   null bands; Ranks = histograms of the per-cluster ranks (flat = that null fits).
build_hollow_fig <- function() {
  res <- hollow_results()
  shiny::validate(shiny::need(!is.null(res), "Press Run."))
  if (identical(input$hollow_view %||% "hist", "hist")) return(build_hollow_hist_fig(res))
  if (identical(input$hollow_view, "ranks")) {
    tab <- res$table
    fig <- plotly::plot_ly() %>%
      plotly::add_histogram(x = tab$rank_ball, name = "Rank against filled ball",
                            xbins = list(start = 0, end = 1, size = 0.1),
                            marker = list(color = "rgba(31,119,180,0.6)")) %>%
      plotly::add_histogram(x = tab$rank_shell, name = "Rank against thin shell",
                            xbins = list(start = 0, end = 1, size = 0.1),
                            marker = list(color = "rgba(214,39,40,0.5)"))
    k_ok <- sum(is.finite(tab$rank_ball))
    return(fig %>% plotly::layout(
      barmode = "overlay",
      xaxis = list(title = "Rank of the cluster among matched null objects", range = c(0, 1)),
      yaxis = list(title = "Clusters"),
      shapes = list(list(type = "line", x0 = 0, x1 = 1, y0 = k_ok / 10, y1 = k_ok / 10,
                         line = list(color = "#555", dash = "dot", width = 1.5))),
      annotations = list(list(x = 1, y = k_ok / 10, xanchor = "right", yanchor = "bottom",
                              showarrow = FALSE, text = "expected if that null holds",
                              font = list(size = 10, color = "#555"))),
      legend = list(orientation = "h", y = -0.2),
      paper_bgcolor = "white", plot_bgcolor = "white"))
  }
  cv <- hollow_radial_curves(res)
  shiny::validate(shiny::need(!is.null(cv), "No cluster has matched null objects."))
  band <- function(fig, lo, hi, med, col, fill, name) fig %>%
    plotly::add_ribbons(x = cv$x, ymin = lo, ymax = hi, name = paste(name, "(95% band)"),
                        fillcolor = fill, line = list(width = 0), hoverinfo = "skip") %>%
    plotly::add_lines(x = cv$x, y = med, name = name,
                      line = list(color = col, dash = "dash", width = 1.5))
  fig <- plotly::plot_ly()
  fig <- band(fig, cv$ball_lo, cv$ball_hi, cv$ball_med, "rgb(31,119,180)",
              "rgba(31,119,180,0.18)", "Filled ball")
  fig <- band(fig, cv$shell_lo, cv$shell_hi, cv$shell_med, "rgb(214,39,40)",
              "rgba(214,39,40,0.15)", "Thin shell")
  fig %>%
    plotly::add_lines(x = cv$x, y = cv$obs, name = "Observed clusters",
                      line = list(color = "black", width = 2.5)) %>%
    plotly::layout(
      xaxis = list(title = "Distance from cluster centre / cluster RMS radius"),
      yaxis = list(title = "Fraction of members within this distance", range = c(0, 1.02)),
      legend = list(orientation = "h", y = -0.2),
      paper_bgcolor = "white", plot_bgcolor = "white")
}
output$hollow_plot <- renderPlotly(build_hollow_fig())

output$download_hollow <- downloadHandler(
  filename = function() paste0("hollow_or_filled_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".csv"),
  content = function(file) {
    res <- hollow_results()
    shiny::validate(shiny::need(!is.null(res), "No results."))
    write.csv(res$table, file, row.names = FALSE)
  }
)
