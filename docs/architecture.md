# MINFLUXR architecture

How the app is put together: where the code lives, how data moves from a loaded file
to each analysis panel, and how the reactive state of each tab is organised.

To locate any reactive, observer, output or function by name:

```
Rscript tools/server_map.R <out_dir>
```

writes one CSV per tab with the file, line span, the names each statement reads and the
input ids it reads.

---

## 1. Code layout

```
app.R, global.R, packages.R    start-up: packages, helpers, R/, UI files, plugin registry
ui.R                           navbarPage holding the three tabs
ui_smlm.R, ui_tracking.R, sim_ui.R
server.R                       calls smlm_server(), tracking_server(), sim_server(), then plugins
server_smlm.R                  smlm_server():     assembles server/smlm/
server_tracking.R              tracking_server(): assembles server/tracking/
sim_server.R                   sim_server():      assembles server/sim/
server/                        the bodies of the three server functions as ordered part files
helpers_shared.R               file readers, canonical table, scale bar, image overlay
helpers_smlm.R                 SMLM helpers; sources R/smlm_*.R
helpers_tracking.R             tracking helpers, chunking of large files to disk
R/                             computation with no Shiny state
  est_*.R                      tracking estimators (CVE, MSD, JDD, HMM, change point, D-map, ...)
  trk_*.R                      tracking settings spec, statistics, I/O, playback helpers
  smlm_*.R                     SMLM filters, clustering, NN, spatial statistics, hotspots, settings
  sim_*.R                      simulator generators
tests/testthat/                unit, golden-output and smoke tests
tests/validation/              longer validation scripts on simulated and real data
tools/                         server_map.R, check_dependencies.R
```

Rule of thumb: a function that needs no `input`, `output` or `session` lives in `R/` and is
tested there. The server parts gather inputs, call those functions and render the result.

### 1.1 Server part files

Each server function evaluates the part files of its folder (`server/smlm/NN_*.R` and so on)
in file-name order, in its own environment (`server/parts.R`). So:

- all parts of one tab share one environment and can use each other's reactives;
- the file number is the evaluation order, which fixes the order observers are created in;
- input and output ids are global and not namespaced.

Ids are kept global because they are a public interface: settings files are keyed by input id,
`conditionalPanel` conditions and custom JavaScript refer to ids by name, and plugins receive
the root `input`. Shiny modules with `NS()` would rename every id.

Each part starts with a generated interface block listing the names it defines for other parts
and the names it reads from them. `tests/testthat/test-server-parts.R` fails when a block is out
of date, when a part exceeds 1,600 lines, or when a name is defined twice in one tab. Refresh the
blocks with `Rscript tools/server_map.R --headers`. Working rules and how to add a panel are in
[`server/README.md`](../server/README.md).

### 1.2 Plugins

`global.R` sources `plugins/<name>/plugin.R` (template and guide in `plugin/`). A plugin calls `register_plugin(tabs, server_fn)`;
`server.R` adds the tabs and calls each `server_fn(input, output, session, smlm = ...)`, where
`smlm` is the list of reactives `smlm_server()` exports.

---

## 2. Loading data (shared by all tabs)

| Step | Function | File |
|---|---|---|
| file type | `get_ext()` | helpers_shared.R |
| `.npy` binary | `read_npy()`, `read_minflux_npy_as_df()` | helpers_shared.R |
| `.json` | `read_minflux_json_as_df()` | helpers_shared.R |
| iteration collapse, CFR/ECO carry | `.minflux_finalize_df()` | helpers_shared.R |
| `.csv` | `read.csv`, then canonicalisation | |
| column aliases, missing columns | `canonicalize_minflux_df()` | helpers_shared.R |
| axial calibration of a CSV | `detect_csv_z_calibration()`, `strip_csv_z_calibration()` | helpers_shared.R |

The canonical table is `x, y, z` in nm, `tid` (character), `tim`, `itr`, `efo`, `cfr`, `eco`,
`dcr`. `tim` is in seconds in the SMLM tab and in milliseconds in the tracking tab (converted
right after load).

---

## 3. SMLM tab (`smlm_server`, `server/smlm/`)

### 3.1 Data chain

```
input$file ──> smlm_file_store (name -> data frame)            01_view_upload
                    │ input$active_file
                    v
             uploaded_df_rv ──> uploaded_df()                   01, 03 (axial factor)
                    │
   ACTIVE FILE (main plot)                ALL FILES (batch panels)
   metadata_filtered_df   05              prepared_df(file)               23
     fiducial exclusion   27                cached in prep_cache_rv
     metadata ranges                         batch_filters() -> apply_meta_filters_batch()
   trim_flags, trimmed_df 05                 density thinning             21
   spread_filtered_df     05               apply_clustering_pipeline()
   filtered_df            05
   plottable_data         17  (waits for plot_trigger)
     multiplex alignment, 3D trimmer, 2D crop,
     analysis groups, apply_clustering_pipeline(),
     colours and hover text
```

Both chains use the same filter stages from `R/smlm_filters.R`: `smlm_filter_meta()`,
`smlm_filter_trim()`, `smlm_filter_length()`, `smlm_filter_spread()`. The active-file reactives
call them one at a time because several panels show the intermediate results;
`apply_meta_filters_batch()` composes them in the order metadata ranges, outlier trimming, trace
length, trace spread. A metadata slider left at the active dataset's full range filters no file;
once narrowed, it applies to every loaded file.

Differences between the two chains, by design:

- crops (3D trimmer, 2D crop to view) belong to the active dataset and do not restrict the
  all-files panels;
- `make_positive` shifts coordinates for display in the main plot only;
- density thinning applies to the all-files chain only, to make files comparable.

Both chains end in the same `apply_clustering_pipeline()` (`R/smlm_clustering.R`): de-blinking
by complete linkage on trace centroids, then the optional second-level grouping (cluster2).

### 3.2 Panels

**Active-file panels** read `plottable_data()`: the 2D and 3D scatter plots (15, 19), NN tables
(18), the ground-truth estimator (14), the Cluster Viewer (29), de-blink tuning (07), trace
spread (09), the metadata histogram (12), the filtered-CSV export.

**All-files panels** are Run buttons. Each loops over the selected files, calls `prepared_df()`,
computes with a function from `R/` and stores the result in a `reactiveVal` that a figure builder
and a download handler read.

| Panel | Part | Computation |
|---|---|---|
| Density profile and thinning | 21 | `density_profile_files` (smlm_support.R) |
| Spatial window | 22 | smlm_spatial.R |
| Batch NN | 24 | `batch_nn_for_file` (smlm_nn.R) |
| Traces per cluster, detection over time | 25 | |
| Precision cloud, drift | 26 | `precision_cloud` (smlm_support.R) |
| Fiducial QC | 27 | `fiducial_scan_file` |
| Crowding, within-cluster NN vs size | 28 | `crowding_for_file`, `size_nn_for_file` |
| Radius of gyration | 30 | `compute_rog*` (smlm_structures.R) |
| Ripley L, pair correlation g(r) | 31 | `spatial_curve_for_points` (smlm_spatial.R) |
| Hotspots | 32 | `hotspot_for_points` (smlm_hotspots.R) |
| Two-colour: cross NN, L12, g12 | 34 | smlm_nn.R, `cross_curve_for_points` |
| Hollowness | 35 | smlm_hollow.R |

Panels that depend on settings show a stale badge when their inputs changed after the last Run.
Analyses that draw random numbers run inside `with_analysis_seed()` with the seed `smlm_seed`.

### 3.3 Settings and exports

`SMLM_SETTINGS_SPEC` (`R/smlm_settings.R`) lists every data-affecting input with its default,
type and widget; `SMLM_DEFAULTS` is derived from it. The settings file is JSON with
`settings_version` 2, an `smlm_settings` block and `crop`, `fiducial` and `analysis` sub-lists
(parts 04, 06, 08). Cluster2, two-colour, overlay and multiplex settings have their own files.

Exports: the filtered CSV, NN tables, plane distances, cluster2 metrics, a per-file summary and
one CSV per analysis panel.

---

## 4. Tracking tab (`tracking_server`, `server/tracking/`)

### 4.1 Data chain

Tracking files can be large, so loaded data lives on disk as `fst` chunks.

```
input$trk_file ──> trk_store (name -> fst on disk)                  04
   active file or merged view ──> split_by_tid_to_dir(): chunks + manifest.csv
                                    the original manifest is kept for re-filtering
                 v
trk_raw_loaded ──> trk_raw_df (axial factor)                       04
                 v   clean_trigger gates the cleaning stages         06
trk_gap_split          split_gaps         R/est_clean.R
trk_end_trimmed        trim_track_ends
trk_quality_filtered   gate_continuity
trk_meta_filtered      metadata ranges    <── trk_filt (the stored filter values)
trk_len_filtered       track length
trk_dur_filtered       duration
trk_spatial_filtered   crop: keep tracks with at least a set fraction of points inside
                 v
trk()  the analysis dataset (prep_tracking + colours)              11
```

`filter_pipeline()` (`R/est_clean.R`) runs the same stages as one function for the rechunk on
Plot Data (08) and for Compare Cells (25). Range filters are stored in `trk_filt`; the widgets
display that store.

### 4.2 Shared inputs of the estimators

- **Time base** (07): `trk_cycle_time()` resolves the cycle time from the data (cluster or
  regression estimate), the hardware value or a manual entry. `trk_seq_params()` parses the
  sequence JSON and `trk_blur()` turns it into the motion-blur coefficients every estimator uses.
- **Noise floor** (01): `trk_sigma_loc_eff()` is the localization precision subtracted by the
  short-lag estimators. Priority: manual value, photon budget `L/(4·sqrt(eco))`, CVE estimate,
  MSD intercept. Each panel records the value it used and shows it under its summary (26).

### 4.3 Panels

Each panel has a Run button. Its handler calls an estimator in `R/` and stores the result.

| Panel | Part | Computation |
|---|---|---|
| Data quality, CVE | 02 | R/est_cve.R |
| MSD, MSD clusters | 13, 15 | R/est_msd.R |
| Change point | 14 | R/est_cpd.R |
| Time-signature analysis, cycle classes | 16 | R/trk_stats.R |
| Jump-distance distribution | 17 | R/est_jdd.R |
| Confinement index, displacement vs diffusion | 18 | helpers_tracking.R (free-diffusion nulls) |
| Directionality | 19 | R/est_directionality.R |
| Speed and transport | 20 | R/est_transport.R |
| HMM, per-state MSD | 21 | R/est_hmm.R |
| D-map | 22 | R/est_dmap.R |
| Calibration | 24 | R/est_calib.R |
| Compare Cells | 25 | R/est_percell.R |

Random draws run inside `with_analysis_seed()` with the seed `trk_seed`.

### 4.4 Playback

Playback is separate from the analyses: `seq_data` and `frames_store` (11), the track plot (12)
and the play loop (23). Play state that must not trigger reactivity lives in the environment
`loop` (03). The track plot is updated through plotly proxy calls (restyle) during play.

### 4.5 Settings

`TRK_SETTINGS_SPEC` (`R/trk_settings.R`) lists the data-affecting inputs with default, type,
widget and stage; `TRK_DEFAULTS` is derived from it and every widget starts at its spec default.
The settings file is JSON with `settings_version` 2 and a `trk_settings` block (09). Playback and
overlay settings have their own files; calibration profiles and the Compare Cells table are CSV.

---

## 5. Simulator (`sim_server`, `server/sim/`)

| Part | Content |
|---|---|
| 02 | `sim_result`: SMLM ground truth and localizations |
| 03 | calibration of the acquisition model from a real run |
| 04 | comparison of acquisition strategies |
| 05 | SMLM outputs and exports |
| 06 | `sim_trk_result`: tracking simulation |

The generators are plain functions in `R/sim_*.R` (structures, labelling and blinking, optics,
acquisition, tracking). The simulator shares no reactive with the other tabs: simulated data
moves to the SMLM or tracking tab as a CSV in the app's own format.

---

## 6. Reactive patterns used across the app

- **Live filters, explicit Run.** Filter reactives recompute as inputs change; clustering
  (SMLM `plot_trigger`), cleaning (tracking `clean_trigger`) and every analysis panel wait for a
  button.
- **Results in `reactiveVal`s.** A Run handler writes its result; figures and downloads read it.
- **Same name, two objects.** `plot_trigger` exists in both the SMLM and the tracking tab. In
  SMLM it recomputes the analysis data; in tracking it rebuilds the playback frames.
- **Non-reactive state.** A few environments hold caches and render bookkeeping that must not
  invalidate anything: `loop` (tracking playback), `.filt_shown` (tracking filter widgets),
  `.mplex_clu_memo` and `iso_mesh_cache` (SMLM).

---

## 7. Tests

| Suite | What it checks |
|---|---|
| unit tests (`tests/testthat/test-*.R`) | `R/` functions against known answers and simulated ground truth |
| golden tests (`test-golden-*.R`) | the numbers of every analysis panel of each tab on fixed simulated data, through `testServer` |
| smoke tests (`test-smoke-servers.R`) | every output of each server renders with its expected status |
| structure tests (`test-server-parts.R`) | part interface blocks, part size, unique names |
| validation (`tests/validation/`) | longer recovery and null-calibration studies |

`testServer` does not run JavaScript, so `conditionalPanel` conditions, plotly proxy calls and
file inputs are not covered by the automated suite. Set `MINFLUXR_SKIP_APP_TESTS=true` to skip the
app-level tests; `MINFLUXR_GOLDEN_TOLERANCE` sets the relative tolerance of the goldens.
