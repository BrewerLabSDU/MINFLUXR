# Changelog

Notable changes to MINFLUXR. Versions follow [semantic versioning](https://semver.org);
while the app is below 1.0 the panel layout and the settings JSON may still change between releases.

## Unreleased

No change to any existing analysis method or result.

- **Single Cluster Analysis:** with shape fitting on, the fitted shape's centre is shown as a marker in
  every view (hidden with the other centre markers, or by its legend entry). In the counts-per-shell
  plot, each reference is drawn as its average count, a flat step over each bin, with the range of 95%
  of the simulated clusters as a whisker at the bin centre; one legend entry hides both. The 3D view's
  legend sits below the plot. A "Show distance rings" checkbox hides the dashed rings in the
  projection and PCA views.
- **Median Clustering: Auto-detect eps and minPts, per file.** For each file, the calibration of the
  hotspot panel's Largest focus (the largest eps at which the same number of units placed at random in
  the field of view is grouped at most 5% of the time, per candidate minPts) and the minPts that finds the
  most groups bigger than random placement produces. *Apply* gives each file its own eps and minPts; files
  without their own values keep the shared values. The eps and minPts fields follow the active file: they
  show the values it is clustered with, and a change applies to that file's own values when it has them,
  else to the shared ones. Per-file values are saved in the settings file. Validated on simulated
  clusters in `tests/testthat/test-smlm-cluster2-auto.R`; method in `docs/MINFLUX_analysis_methods.md`
  §I-A.2b.
- **Fixed: Single Cluster Analysis (formerly Cluster Viewer) stopped with "Can't combine
  `dataset_tag`"** (and the multiplex merge could stop the same way) when one loaded file was a re-imported CSV whose dataset tag was all
  digits (read as a number) and another's was not. Tables from different files are now stacked with
  `bind_rows_loose()`, which turns a column whose type differs between files into text.
- **Hollow or Filled** (SMLM Analysis tab, Median-Cluster section): tests whether round Median
  Clusters are shells or evenly filled. Each cluster is ranked against simulated filled and shell
  objects matched on member count and radius and passed through the same labelling, de-blinking and
  Median Clustering; ranks are pooled per dataset. Plots radial distance histograms in nm (one curve per
  cluster), the pooled radial profile with both reference bands, or the rank histograms. Method:
  `docs/MINFLUX_analysis_methods.md` §I-A.7b and §6.5b.
- **Cluster Viewer renamed Single Cluster Analysis**, and extended: xy/xz/yz projections with distance
  rings (new default view), a choice of points (analysis unit, trace-ID medians, localizations), nearby
  units outside the cluster in grey, a selectable centre, counts per shell from the centre with filled
  and shell references simulated for the selected cluster, and a within-cluster nearest-neighbour
  histogram with the de-blink merge distance as its floor. Shape fitting is unchanged and stays
  optional. Input ids are unchanged, so saved settings still load.

## 0.7.1 - 2026-11-18

Maintenance release: the code was reorganized for testing, and the fixes below came out of
that work. Results change where an entry says so.

### SMLM: one filter chain for the plot and the all-files panels

- **The trace spread filter now applies to every loaded file.** The spread ranges set in the Display
  tab reach Ripley, g(r), Batch NN and the other all-files panels. They previously applied to the main
  plot only.
- **A metadata range left at its full extent filters no file.** The all-files panels used to apply the
  slider values as they stood, which clipped every other file to the active file's range even when no
  filter had been set. A range now filters only once it has been narrowed, and then applies to all
  files.
- **Filter order is the same everywhere:** metadata ranges, outlier localizations, trace length, trace
  spread.
- **"Remove rogue traces by rule" has been removed.** The trace spread filter and the outlier trimming
  cover its purpose. Settings files that carry the three rogue settings still load; those entries are
  ignored, so a file saved with rogue removal on gives the data without it.
- Crops (3D box or sphere, 2D crop to view) remain a per-dataset choice on the main plot and do not
  apply to the all-files panels.

### Tracking

- **The settings file now saves every analysis setting.** Besides the filters and cleaning, it holds
  the acquisition parameters (cycle time, sequence timing, TCP pattern and L, prefactor, beam size,
  axial factor), the manual σ_loc, the cell geometry and the compute settings of every panel, so a
  reloaded file reproduces the analysis. Older files still load. A calibration profile is named in the
  file; its values are restored, the profile is not reselected.
- **Panels that subtract σ_loc say which value they used.** JDD, D-map, change point, HMM,
  confinement, displacement, directionality and speed show the σ_loc of their last run and where it
  came from, and flag an uncalibrated prefactor.
- **The localization precision is published on the first run.** "Estimate σ_loc" and "Plot MSD" used
  to set the app-wide σ_loc only from the second press on, so after a single press JDD, D-map,
  change-point, HMM and the confinement null ran without noise subtraction.
- **The change-point CSV export no longer fails** when a segment has D = 0 after noise subtraction.
  Such a segment gets an empty mixture component.

### Both tabs: reproducible random draws

- **Each tab has a "Random seed for the analyses"**, saved in its settings file. Bootstrap intervals,
  envelopes, simulated nulls, the hotspot calibration and subsampling start from it on every Run, so
  the same data and settings give the same numbers in any order. Before, these changed on each Run
  and could not be reproduced from a settings file. Blank seed = a new draw each Run.

### Code structure and tests

- Removed code that nothing ran: five outputs with no place in the interface, unused state and six
  unused helper functions.
- The three server functions are split into part files under `server/`, one panel or core concern
  each, with the computation in `R/`. See `server/README.md` and `docs/architecture.md`.
- Golden-output tests pin the numbers of every analysis panel on fixed simulated data, and smoke
  tests render every output. The default test run takes about 3.5 minutes;
  `MINFLUXR_SKIP_APP_TESTS=true` leaves these out.

## 0.7.0 - 2026-11-13

First public release (Zenodo).

### SMLM: two-color display

- **Median Cluster wraps keep the channel color when only one channel has clusters.** The isosurface
  and the alpha-shape wrap now decide by-channel coloring from all points in the view, the same test
  the points use.
- **The DCR and pooled DCR filter histograms are stacked by channel** when the 2-color split is on,
  in the colors chosen for the channels. Localizations that the split did not assign appear as a
  separate grey layer.
- **Typed DCR ranges now override the GMM.** The GMM used to set the 2-color split whenever its fit
  succeeded, which ignored the range boxes. It now fills the boxes automatically for the DCR column in
  use (raw or pooled), and typing a value switches on the new "Use typed DCR ranges" option. Changing
  between raw and pooled DCR returns to the GMM, since the two are on different scales. Older settings
  files keep using the GMM, as they did when saved.

### Import: CFR, ECC and EFC are carried per localization

- **Each final localization now gets the CFR of its own localization.** CFR is measured in one
  iteration only (itr 6 in 3D imaging sequences, the final iteration in 2D tracking sequences). The
  importer previously took one value per trace (from the trace's last localization) and gave it to
  every localization in that trace. ECC and EFC had the same problem. Within a trace, a localization
  is now the run of rows ending at a final row: 3D imaging writes itr 0 to 9 once, then repeats 6 to 9
  for each further localization. The measuring iteration is detected per file (the last iteration
  whose values vary across rows) and each final row takes that iteration's value from its own run,
  including negative and zero values; filter them with the CFR range if needed. Tracking
  localizations keep the CFR measured at their own final iteration. Applies to `.json` and
  `.npy` uploads in all tabs. CFR filters and CFR-coloured plots change for any trace with more than
  one localization.

### Tracking: headline D and the immobile MSD

- **The headline D is now the upper-regime MSD** (the MSD panel's fit window and settings) in Data
  Quality and Compare Cells. The CVE stays beside it as the lag-1 check. D − D_w is taken against the
  headline D.
- **Instrument Calibration plots the immobile MSD** per cell over many cycles, with the noise level 4σ²
  and the fit window. The wander floor in a profile is now the immobile slope **over the MSD fit
  window**, matching the headline D; the short-lag rise is reported beside it.
- **The headline D names the lags it was fitted on.** The OLSF fits the first few lags of the window
  (often 4 to 6), so Data Quality now reads e.g. "lags 5–9 (0.98–1.8 ms) of window 5–50" instead of
  "cycles 5–50", and Compare Cells has an `msd_lags` column. On a bending MSD, D depends on these lags.
- **The MSD is computed about 25 times faster** (vectorised over index offsets); results are identical.
- **The filter pipeline always starts from the original upload.** After Plot Data it previously re-ran
  on the rechunked, already-filtered data, so results depended on whether Plot Data had been pressed.
  The rechunked set now only serves the playback chunk selector. Data Quality reads the plotted data
  like every other panel, and the cycle time comes from the original upload.
- **Acquisition Parameters regrouped**: the sequence file (moved here from TSA), calibration, and a
  collapsed *Advanced* group.
- The TSA track selector loads its track IDs on demand (server-side selectize).

### Tracking: datasets

- **Uploads add to a list of loaded datasets** instead of replacing them. *Active dataset* shows one
  file at a time (the default) or all loaded files merged, and *Remove selected dataset* drops a file.
  Switching rebuilds the view as an upload does (chunks, filter ranges, the Filter & Rechunk reset
  point).
- **Filters apply to every loaded dataset** and survive switching between them. Each range filter is
  stored as entered and shown clamped to the active dataset's range; *Reset Ranges* clears them. The
  spatial crop stays per dataset. Settings files save and restore the stored filters.
- **One filter pipeline** (`R/est_clean.R::filter_pipeline`) serves the live view, Plot Data's rechunk
  and Compare Cells. The rechunk previously had its own copy of every stage.
- **The Data Quality CVE reads the filtered data**, like every other analysis. ECO / EFO range filters
  now move the CVE D as they move the other panels.
- **Removed the photon–mobility warning**, which read a correlation between per-track photons and step
  size as "an ECO/EFO filter removes fast molecules".
- **Fixed: 3D CSV re-imports had their axial factor applied twice.**

### Tracking: compare cells

- **New Compare Cells panel** (Analysis tab) for experiments where each file is one cell. Each file is
  analysed on its own: cycle time from the data, gap split, CVE D, D − D_w, and photon-budget σ_loc with
  that file's TCP diameter, pattern, prefactor and wander floor. Conditions are compared on one value
  per cell (mean and t-based 95% CI across cells). Settings are entered in an editable table, filled by
  file name, and saved or loaded as CSV; blank settings follow Acquisition Parameters.
- Compare Cells reads every loaded file directly, whichever dataset is active.
- Cycle-time estimation, the adaptive split threshold and gap splitting moved into `R/est_clean.R`, so
  the main pipeline and Compare Cells share one implementation (`R/est_percell.R`).

### Tracking: localization precision

- **New Instrument Calibration panel and calibration profiles.** It measures the photon-budget prefactor
  a and the wander floor D_w on an immobile sample, per cell, from the short-lag MSD after the Display
  filters, and keeps the median and quartiles as a named profile recording its sequence (pattern, L,
  dwell, photon limit, damping) and instrument. Profiles save and load as JSON, are applied under
  Acquisition Parameters, and per file in Compare Cells (`calibration` column).
- **Without a calibration, a is the ideal value for the TCP pattern** (√8 in 2D) and Data Quality says
  "uncalibrated". The previous default was 3.6, so uncalibrated σ is ×1.27 larger until a profile is
  loaded.
- **The prefactor input no longer has an upper limit of 4.** 4 is the one-axis two-beam value; the
  ideal per-axis value for a planar pattern is √8.
- **The off-center term depends on the TCP pattern** (new *TCP pattern* setting, read from the sequence
  file): σ² grows as 1 + c·⟨r²⟩/L² with c = 8.6 (hexagon), 9.0 (square), 13.7 (triangle), 9.0
  (octahedron). The previous term was 1 + 2(x/L)².
- σ_loc rises at typical tracking settings. Re-run the jump-distance fit, D-map, HMM and confinement
  null; CVE D and the MSD slope are unaffected.

### Tracking: calibration accuracy

- **The calibration's σ includes the motion-blur term**, which lowers the short-lag MSD intercept by
  8R·D·Δt (Berglund 2010). R comes from each file's photon collection window; the summary shows how far
  a moves for R ±30%.
- **Removed the suggested lower cutoff** for the MSD fit window; the immobile-MSD plot remains.
- **Removed the GOOD / MODERATE / POOR verdict** on the single-cycle fraction from Data Quality, the
  Time Signature Analysis summary and the cycle status under Acquisition Parameters; the fractions
  (raw and filtered) are still reported.

### Tracking: increment-correlation checks removed

- **Removed the "increments … too weak: correlated error" check** from Data Quality and Compare Cells.
  With motion blur the lag-1 step covariance is cov₁ = 2R·D·Δt − σ² (Vestergaard 2014), so a positive
  r₁ is expected and does not indicate smoothing. Galvo damping is read from the sequence file instead.
- **Removed the "noise share of step variance" line and its warning** (−2·r₁ assumes no blur).
- The "uncalibrated" status and the diagnostic CVE σ are no longer shown in warning colours.

### Co-localization (SMLM, two channels)

- **New default null for L₁₂ and g₁₂: channel B shifted at random** as a whole (a toroidal shift,
  Lotwick & Silverman 1982), restricted to shifts that keep it in the cell footprint and at least as long
  as the largest radius analysed. Each channel keeps its own clustering and only their registration is
  broken. Random labelling stays available for asking whether the two channels differ in arrangement.
- The plot caption names the null each p-value was computed against.
- L₁₂ / g₁₂ results computed with the old default should be re-run.

### Tracking: motion blur

- **Motion blur is computed from the acquisition timing** (`R/est_blur.R`), and one value is used by the
  CVE, MSD fits, jump-distance fit, D-map, change-point segmentation, HMM and confinement null. R is set
  by when a localization's photons are collected (pattern, vertex order, dwell, pattern repeats, passes
  to the photon limit, beam moves, CFR centre dwell), read from the sequence file when one is loaded and
  from the collection window eco/efo otherwise.
- This replaces the constant R = 1/6.2 from MinSpt. Single-step D values (jump distance, D-map,
  change-point, HMM) and the σ read from the MSD intercept change on re-analysis; the CVE D and the MSD
  slope do not.
- Data Quality reports the blur value and its source, and warns when the sequence file has damping
  switched on.
- A sequence file that does not fit the data, or whose final pattern is axial-only, is not used for the
  blur; the panel says why and takes the value from the data.

### SMLM: ground-truth estimator

- **The trace count per molecule follows the Simulator's labelling model exactly** (`gt_tid_model`):
  multiplicity, variance and detection probability. The multiplicity and η change slightly for
  multivalent presets.
- **New consistency test** between the spatial count and the trace total, reported as *under-resolved*
  or *over-split*. Under-resolved now sets the crowding flag; the previous flags missed molecules that
  de-blinking had already merged. Replaces the fixed "counts differ by more than 2×" rule.
- **The count range includes each count's sampling error** (binomial detection for the spatial count,
  the trace-count variance for the stoichiometric one).
- Candidates that hold more traces than one molecule plausibly gives are marked in the hover text.

### SMLM: one set of default settings

- **Every setting that changes SMLM results now has one default** (`R/smlm_settings.R`). The widgets,
  the helper functions and the reset buttons all read it. They previously disagreed:
  - Median clustering MinPts was 15 in the UI, 3 in the helper functions, 8 after *Reset* and 5 in
    the kNN-distance plot.
  - The majority-vote de-blink settings were 0.3 / 3.0 in the UI and 0.2 / 1.2 in the helpers.
  - *Reset* on the Median Cluster settings set eps to 150 nm; a new session shows 200 nm.
- *Reset* now restores the values a new session shows: eps 200 nm, MinPts 15.
- `smlm_settings()` builds the same settings from a script, with checked types and limits:
  `apply_clustering_pipeline(df, smlm_settings(enable_clustering = TRUE))`.
- The two-colour reset restores channel A's colour to the UI default (#1f77b4; it was #1f77a4).
- The filter, channel, de-blink and median-clustering functions take a `settings` argument
  (`smlm_settings()` from a script, or the app's input). Small helpers take plain arguments:
  `channels_in_scope(df, scope)`, `deblink_minpts(tid_length_range)`, `build_center_args(X, mode, lambda)`.
  Results are unchanged.
- The per-file cache of filtered and clustered data is keyed on the settings object that the
  clustering actually runs with, plus the data version, thinning and fiducial exclusions. A setting
  can no longer be left out of the key.
- **Fixed: loading a settings file did not restore de-blinking, median clustering, the two-colour
  split or the axial calibration.** The file held most of them, but the loader restored only the
  filters, crop and QC options, so a reloaded analysis clustered with whatever the session had.
  Ten settings were also never saved (the Median Cluster method and its options, and the density
  unit). Settings files now carry every setting that changes results, and loading restores all of
  them; an older file restores what it holds.
- The plot helpers take display options (colour mode, palette, medians, density radius, channel
  colours) as plain arguments with one set of defaults (`SMLM_DISPLAY_DEFAULTS`), kept apart from
  the settings that change results. No helper reads the app's input directly any more.
- Each Run button takes one snapshot of the settings when pressed and uses it for every file it
  processes; panels that update live keep reading only the settings they use. Results are
  unchanged.
- Removed unused helper functions: six during the settings work, then 24 more found by tracing
  every function's callers (colour conversions, an older trace-spread table and histogram, mesh
  builders, NN edge builder and small utilities, none called anywhere). Also removed a second
  `%||%` and an earlier `geometric_median()` that the later definition had always overridden.
- **The SMLM helpers are split by theme** into `R/smlm_*.R` (plot, channels, filters,
  clustering, nearest neighbour, shapes, structures, ground-truth estimate, spatial statistics,
  support, hotspots, summaries). `helpers_smlm.R` now loads them, so anything that sources it
  works as before. Every function is unchanged.
- Computation is moving out of `server_smlm.R` into `R/smlm_*.R`: 24 panel helpers that
  depended only on their arguments, and the per-file Ripley's L / g(r) computation
  (`spatial_curve_for_points()`), which the two panels had each carried as a near-identical copy.
  The NN-line overlay takes its options as a list (`smlm_nn_options()`). 11 unused functions
  inside the servers were removed. Results are unchanged.
- The Run buttons' computation now lives in tested functions, with the server keeping input
  reading, file preparation and notifications: L₁₂ / g₁₂ (`cross_curve_for_points()`, shared
  by both panels), batch NN (`batch_nn_for_file()`, `channel_facets()`), precision cloud
  (`precision_cloud()`), crowding vs detection time (`crowding_for_file()`,
  `crowding_null_test()`), within-cluster NN vs size (`size_nn_for_file()`), labelling density
  (`density_profile_files()`), fiducial scan (`fiducial_scan_file()`) and local density &
  hotspots (`hotspot_for_points()`). Each panel gives identical results before and after.

### Multiplex: plain dataset name

- The built multiplex dataset is called "Multiplex" (it was "★ Multiplex"). The name is part of
  downloaded file names (settings, CSV export), where the star was rejected or garbled on some
  systems.

### Tests

- SMLM test files for de-blinking, median clustering, density normalisation, Ripley's L and g(r),
  local enhancement, two-channel co-localization, colour separation and the ground-truth estimator,
  each against simulated data with a known answer.

### Documentation

- README and docs/ shortened and made sample-neutral. A notation table opens the methods document, and
  every formula's symbols are defined where it appears.
- Formulas brought in line with the code: the motion-blur offset R_abs in the MSD, JDD, D-map and HMM
  expressions; the √8 prefactor in the simulators; the user guide's HMM section describes the
  continuous-time maximum-likelihood model.
- The JDD panel's formula line shows R_abs, which is what the fit uses.

### Multiplex

- Channels of a multiplex can be aligned by nudging one channel in x, y (and z for 3D data). Offsets
  are stored per source file or time window, re-applied when the multiplex is rebuilt, and saved in the
  settings JSON. The panel warns against aligning two different targets onto each other.
- The multiplex recipe (source files or time windows, channel labels and colours) is saved with the
  settings and rebuilds on load. A CSV exported from a multiplex keeps its channels and loads back as
  one.

### Tracking estimators

- The diffusion estimators live in `R/est_*.R` as plain functions (CVE, MSD/OLSF, jump-distance, D-map,
  change-point, diffusive-state HMM). The server panels gather inputs and call them.
- **Motion blur** is applied in the jump-distance fit, the D-map and the change-point segmentation.
- The MSD intercept converts to σ_loc with the blur offset added back.
- **The diffusive-state HMM was rebuilt** as a continuous-time model fitted by maximum likelihood on the
  irregular Δt (`expm(QΔt)`), replacing the path-based rate estimate. It flags dwell times too short to
  resolve and tracks with too few switches to constrain the rate.
- Change-point detection uses a variance-scaled penalty, so the segment count does not depend on the
  magnitude of D.
- The HMM fits at most a set number of steps (default 150,000), drawing whole tracks at random when the
  data hold more, and says so in the summary. Fitting one state fewer and one more for BIC is opt-in.
- The HMM derives the photon-budget σ_loc itself when the calibration panel has not published one.
- The jump-distance, D-map and change-point panels require the cycle time instead of falling back to no
  blur correction.

### Spatial statistics (SMLM)

- Ripley L, g(r), L₁₂ and g₁₂ report a **global (studentized maximum-deviation) p-value** alongside the
  envelope band.
- The bivariate envelopes can use a **random-labelling** null in addition to CSR-in-window. (Superseded
  as the default; see Unreleased.)
- The analysis window is estimated from the localizations by occupancy and morphological closing, and
  its area is debiased.
- Hotspot statistics: whole-quadrat variance-to-mean ratio, an eps floor in the DBSCAN calibration, and
  a density-aware focus null. Hotspot numbers from earlier versions are not comparable.

### Reading the tracking panels

- The **confinement index is the primary call on confinement**. The displacement-vs-diffusion panel
  reports how far it agrees with it track by track instead of a second percentage.

### Quality control

- **D by track continuity** (Data Quality & Calibration): splits the analysed tracks into quarters by
  continuity score and gives each its own D, with the gradient across quarters and the effect of the
  most continuous quarter on the pooled D.
- Trimming degraded track ends no longer shortens a segment below the gap-splitting minimum length.
- **Fiducial detection** is driven by trace lifetime relative to the file's own distribution, with
  brightness as a secondary test.
- The spread filter offers a robust MAD variant alongside the pyMINFLUX-matching SD.
- Per-file summary export for batch runs.

### Documentation, licensing and tests

- Documentation and in-app text describe what each tool does and where it stops being reliable. Help
  text is one or two sentences per control, with longer explanations in `docs/user_guide.md` and
  `docs/MINFLUX_analysis_methods.md`.
- The lateral/axial precision warning fires in both directions.
- The documentation states that most tools are MINFLUXR's own adaptation of established methods.
- The fiducial scan is rated amber.
- The KDE co-localization caveat follows the window the randomisation used.
- Help text for the L₁₂ and g₁₂ envelopes describes the null they use; Ripley's "all files" mode draws
  one curve per file.
- Licensed **GPL-3.0-or-later** (`LICENSE`), required by the MinSpt port. `THIRD-PARTY.md` records what
  was taken from MinSpt and pyMINFLUX and what was changed.
- `CITATION.cff` with full author metadata and the works to cite alongside it.
- The README covers installation and orientation; the panel-by-panel reference is in
  `docs/user_guide.md`.
- `tests/` holds a testthat suite (`Rscript tests/run_tests.R`, slow Monte-Carlo tests behind
  `MINFLUXR_SLOW_TESTS=true`) and `tests/validation/` the longer runs with their result CSVs.
