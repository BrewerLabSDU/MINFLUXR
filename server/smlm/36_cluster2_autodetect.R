## ─────────────────────────────────────────────────────────────────────────────
## server/smlm/36_cluster2_autodetect.R  -  Median Clustering: Auto-detect eps / minPts per file
## ─────────────────────────────────────────────────────────────────────────────
## Part of smlm_server(). Not a standalone script: its statements are evaluated in
## the server function's environment, in file-name order (server/parts.R).
##
## Auto-detect button, its per-file suggestion table, Apply / Clear, the note
## under the eps / minPts fields, and keeping the per-file table matched to the
## loaded files. The per-file values live in the `cluster2_per_file` setting (a
## hidden text input holding JSON), so the cache key, the saved settings file and
## every clustering call see them without further wiring; the clustering resolves
## a file's own values from its .dataset_tag (cluster2_params_for, R/smlm_cluster2_auto.R).
##
## INTERFACE (generated: Rscript tools/server_map.R --headers; do not edit by hand)
##   DEFINES for other parts:
##     (nothing)
##   READS from other parts:
##     01_view_upload: smlm_file_store
##     10_triggers_stores: plot_trigger
##     23_prepared_cache: cluster2_label, prepared_df
## END INTERFACE
## ─────────────────────────────────────────────────────────────────────────────

c2auto_results <- reactiveVal(NULL)   # list(tab, scans): one suggestion per file

# GOAL: the per-file table currently in effect, as a data.frame.
c2auto_per_file <- reactive(cluster2_per_file_parse(input$cluster2_per_file))

# GOAL: write a per-file table back into the hidden setting and re-draw the main
#   plot, whose data is only rebuilt on a plot trigger.
c2auto_write <- function(tab) {
  updateTextInput(session, "cluster2_per_file", value = cluster2_per_file_json(tab))
  plot_trigger(Sys.time())
}

## ── Run: calibrate every requested file ──────────────────────────────────────
observeEvent(input$c2auto_run, {
  store <- smlm_file_store()
  if (!length(store)) { showNotification("No files loaded.", type = "warning"); return() }
  s <- smlm_settings_from_input(input)
  if (!isTRUE(s$enable_cluster2)) {
    showNotification(sprintf("Enable %s first.", cluster2_label()), type = "warning"); return()
  }
  nms <- names(store)
  if (identical(input$c2auto_scope %||% "active", "active")) {
    af <- input$active_file
    nms <- if (!is.null(af) && af %in% nms) af else nms[1]
  }
  target <- min(0.5, max(0.001, as.numeric(input$c2auto_target %||% 5) / 100))
  opts <- list(prefilter = isTRUE(s$cluster2_prefilter), prefilter_r = s$cluster2_prefilter_r,
               prefilter_min = s$cluster2_prefilter_min, prune = isTRUE(s$cluster2_prune),
               prune_tol = s$cluster2_prune_tol, core_only = isTRUE(s$cluster2_core_only),
               min_members = s$cluster2_min_members)

  rows <- list(); scans <- list(); skipped <- character(0)
  with_analysis_seed(s$smlm_seed, {                     # reproducible random patterns
    withProgress(message = "Auto-detecting eps and minPts...", value = 0, {
      for (nm in nms) {
        incProgress(1 / length(nms), detail = nm)
        d <- tryCatch(prepared_df(nm, needs_cluster = TRUE), error = function(e) NULL)
        if (is.null(d) || !nrow(d)) { skipped <- c(skipped, nm); next }
        u <- cluster2_unit_medians(d)
        # Only the channels Median Clustering runs on (cluster_group_scope).
        if (!is.null(u) && "channel" %in% names(d)) {
          chs <- tryCatch(channels_in_scope(d, s$cluster_group_scope), error = function(e) NULL)
          if (length(chs)) u <- u[u$channel %in% chs, , drop = FALSE]
        }
        # The field of view the data currently covers: the range of the filtered
        # localizations on each axis (z = 0 for planar data).
        zz  <- if ("z" %in% names(d)) d$z else rep(0, nrow(d))
        box <- rbind(c(min(d$x, na.rm = TRUE), min(d$y, na.rm = TRUE), min(zz, na.rm = TRUE)),
                     c(max(d$x, na.rm = TRUE), max(d$y, na.rm = TRUE), max(zz, na.rm = TRUE)))
        r <- tryCatch(cluster2_autodetect(u, box, opts, target = target), error = function(e) NULL)
        if (is.null(r)) { skipped <- c(skipped, nm); next }
        tag <- if (".dataset_tag" %in% names(d)) as.character(d$.dataset_tag[1]) else NA_character_
        rows[[nm]]  <- cbind(data.frame(file = nm, tag = tag, stringsAsFactors = FALSE), r$best)
        scans[[nm]] <- r$scan
      }
    })
  })
  if (!length(rows)) {
    showNotification("No file had enough units to calibrate.", type = "warning")
    c2auto_results(NULL); return()
  }
  c2auto_results(list(tab = do.call(rbind, rows), scans = scans, target = target))
  msg <- sprintf("Suggestions ready for %d file(s). Press Apply to use them.", length(rows))
  if (length(skipped)) msg <- paste0(msg, sprintf(" %d file(s) skipped (too few units).", length(skipped)))
  showNotification(msg, type = "message", duration = 5)
})

## ── Suggestion table ─────────────────────────────────────────────────────────
output$c2auto_table <- renderTable({
  res <- c2auto_results(); req(res)
  tb <- res$tab
  pf <- c2auto_per_file()
  now <- vapply(seq_len(nrow(tb)), function(i) {
    j <- match(tb$file[i], pf$file)
    if (is.na(j)) "shared" else sprintf("%g / %d", pf$eps2[j], pf$minpts2[j])
  }, character(1))
  data.frame(File = tb$file, Units = tb$n_units, `Suggested eps (nm)` = tb$eps,
             `Suggested minPts` = tb$minpts, Groups = tb$n_groups,
             `Bigger than chance` = tb$n_beyond,
             `Largest random group` = round(tb$null_largest95, 1),
             `In use now (eps / minPts)` = now, check.names = FALSE)
}, striped = TRUE, spacing = "xs", digits = 0)

# GOAL: the full minPts scan for one file, so the runners-up are visible.
output$c2auto_scan <- renderTable({
  res <- c2auto_results(); req(res)
  f <- input$c2auto_scan_file
  if (is.null(f) || !f %in% names(res$scans)) f <- names(res$scans)[1]
  sc <- res$scans[[f]]
  data.frame(minPts = sc$minpts, `eps (nm)` = sc$eps, Groups = sc$n_groups,
             `Bigger than chance` = sc$n_beyond, Largest = sc$largest,
             `Largest random group` = round(sc$null_largest95, 1),
             `Units grouped (%)` = round(100 * sc$real_frac, 1),
             `Random units grouped (%)` = round(100 * sc$null_frac, 1), check.names = FALSE)
}, striped = TRUE, spacing = "xs")

observe({
  res <- c2auto_results()
  ch <- if (is.null(res)) character(0) else names(res$scans)
  updateSelectInput(session, "c2auto_scan_file", choices = ch,
                    selected = if (length(ch)) ch[1] else character(0))
})

## ── Apply / Clear ────────────────────────────────────────────────────────────
observeEvent(input$c2auto_apply, {
  res <- c2auto_results()
  if (is.null(res)) { showNotification("Run Auto-detect first.", type = "warning"); return() }
  new <- data.frame(file = res$tab$file, tag = res$tab$tag, eps2 = res$tab$eps,
                    minpts2 = as.integer(res$tab$minpts), stringsAsFactors = FALSE)
  old <- c2auto_per_file()
  old <- old[!old$file %in% new$file, , drop = FALSE]       # replace these files' entries
  c2auto_write(rbind(old, new))
  showNotification(sprintf("%d file(s) now use their own eps and minPts.", nrow(new)),
                   type = "message", duration = 4)
})

observeEvent(input$c2auto_clear_active, {
  af <- input$active_file
  pf <- c2auto_per_file()
  if (is.null(af) || !af %in% pf$file) return()
  c2auto_write(pf[pf$file != af, , drop = FALSE])
})

observeEvent(input$c2auto_clear_all, {
  if (!nrow(c2auto_per_file())) return()
  c2auto_write(c2auto_per_file()[0, , drop = FALSE])
})

## ── The visible eps / minPts fields follow the active file ──────────────────
# GOAL: the eps2 / minPts the active file is clustered with, and whether they
#   are its own (Auto-detect) values or the shared ones.
c2_effective <- reactive({
  pf <- c2auto_per_file()
  af <- input$active_file
  j  <- if (is.null(af)) NA_integer_ else match(af, pf$file)
  if (!is.na(j))
    return(list(eps2 = pf$eps2[j], minpts2 = pf$minpts2[j], own = TRUE, file = af))
  list(eps2 = as.numeric(input$eps2 %||% SMLM_DEFAULTS$eps2),
       minpts2 = as.integer(input$minpts2 %||% SMLM_DEFAULTS$minpts2), own = FALSE, file = af)
})

# Show the active file's values in the fields whenever they change (Apply, a
# switch of active file, a loaded settings file, a reset). The fields' own
# values are read isolated: depending on them would push the old value back
# while the user is still typing.
observe({
  e <- c2_effective()
  if (!isTRUE(all.equal(suppressWarnings(as.numeric(isolate(input$eps2_view))), e$eps2)))
    updateNumericInput(session, "eps2_view", value = e$eps2)
  if (!isTRUE(all.equal(suppressWarnings(as.numeric(isolate(input$minpts2_view))), as.numeric(e$minpts2))))
    updateNumericInput(session, "minpts2_view", value = e$minpts2)
})

# GOAL: a value typed into a visible field goes where the active file's value
#   lives: its own entry when it has one, else the shared setting.
c2_view_edit <- function(field, v) {
  v <- suppressWarnings(as.numeric(v))
  if (length(v) != 1L || !is.finite(v)) return(invisible(NULL))
  e <- c2_effective()
  if (isTRUE(all.equal(v, as.numeric(e[[field]])))) return(invisible(NULL))   # the sync itself
  if (isTRUE(e$own)) {
    pf <- c2auto_per_file()
    i  <- which(pf$file == e$file)
    if (field == "minpts2") pf$minpts2[i] <- max(4L, as.integer(round(v))) else pf$eps2[i] <- v
    updateTextInput(session, "cluster2_per_file", value = cluster2_per_file_json(pf))
  } else {
    updateNumericInput(session, field, value = v)
  }
}
observeEvent(input$eps2_view,    c2_view_edit("eps2",    input$eps2_view),    ignoreInit = TRUE)
observeEvent(input$minpts2_view, c2_view_edit("minpts2", input$minpts2_view), ignoreInit = TRUE)

## ── Note under the eps / minPts fields ───────────────────────────────────────
output$c2auto_note <- renderUI({
  pf <- c2auto_per_file()
  if (!nrow(pf)) return(NULL)
  af <- input$active_file
  j  <- if (is.null(af)) NA_integer_ else match(af, pf$file)
  own <- if (!is.na(j))
    tags$b("The fields show this file's own values; a change applies to this file only. ")
  else
    tags$b("The fields show the shared values, used by every file without its own. ")
  tags$div(style = "margin:4px 0; padding:5px 8px; border-left:3px solid #2C7FB8; background:rgba(44,127,184,0.06); font-size:0.82em;",
    own,
    sprintf("%d file(s) have their own eps and minPts.", nrow(pf)),
    tags$div(style = "margin-top:4px;",
      if (!is.na(j)) actionButton("c2auto_clear_active", "Use the shared values for this file",
                                  class = "btn-xs"),
      actionButton("c2auto_clear_all", "Clear all per-file values", class = "btn-xs")))
})

## ── Keep the per-file table matched to the loaded files ──────────────────────
# A file's tag changes when it is loaded again, and a loaded settings file
# carries the tags of the session that saved it. Entries are matched by file name
# and their tag refreshed, so the clustering finds them.
observe({
  store <- smlm_file_store()
  pf <- c2auto_per_file()
  if (!nrow(pf) || !length(store)) return()
  for (i in seq_len(nrow(pf))) {
    d <- store[[pf$file[i]]]
    if (is.data.frame(d) && ".dataset_tag" %in% names(d) && nrow(d))
      pf$tag[i] <- as.character(d$.dataset_tag[1])
  }
  json <- cluster2_per_file_json(pf)
  if (!identical(json, input$cluster2_per_file %||% SMLM_DEFAULTS$cluster2_per_file))
    updateTextInput(session, "cluster2_per_file", value = json)
})
