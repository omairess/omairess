# DANCE.R — Direct Analysis of multivariate Nonlinear and Circadian Effects in R

One Shiny app combining two previously separate tools:

| source app | what it did | where it is now |
|---|---|---|
| `WaPaa1_3.R` — *Functional Data Analysis Suite* | fPCA / time-warped PCA, functional ANOVA (between-subjects and repeated measures), post-hoc tests, functional clustering | the **F** and **K** tabs |
| `CIRCAREG.R` — *Functional Regression Suite* | function-on-scalar regression, harmonic (cosinor) regression, pairwise tests on circadian parameters | the **C** tabs |

Both apps started with the same four steps — load a file, pick the variables,
smooth the curves, check the smoothing — implemented twice. **In this app those
four steps exist once.** Import and smooth your curves, then run any of the
curve-based analyses on them without re-importing, re-selecting or re-smoothing,
and without any risk that the fPCA and the cosinor fit were run on differently
smoothed data.

Two analyses deliberately sit outside that guarantee, and say so on screen: the
**cosinor** can be fitted to the raw observations (it is a regression on the
observations and needs no smoothing), and the **mixed-design** models always are,
because they estimate the temporal structure themselves and pre-smoothing would
smooth twice.

The merge began as a port — each analysis carried across by line range so it
computed exactly what it did in its own app. That is no longer a fair
description: eighteen rounds of audit have rewritten the registration, corrected
the smoothing and its diagnostics, extracted shared kernels, replaced estimators
that were wrong, and added mixed modelling that neither source app had. Read
`PORTING_NOTES.md` for what was merged and, more usefully, for the record of
what was found wrong and how each thing was measured before and after.

## Running it

```r
shiny::runApp("DANCE")          # from the repository root
```

On a fresh machine, install everything first — or just start the app, which
names what is missing and offers to install it:

```bash
Rscript DANCE/tools/install_dependencies.R             # required + optional
Rscript DANCE/tools/install_dependencies.R --required  # the hard minimum only
```

**The app asks before it installs, and only in an interactive session.** A
deployed app, `Rscript`, CI, or `DANCE_NO_INSTALL=1` behaves as it always has:
no install, stop with the exact command. That split is deliberate — installing
silently at startup means whatever CRAN holds on the day you press run becomes
your estimator, and a machine that cannot install should fail immediately rather
than pause trying. Asking costs one keystroke and keeps both properties.

`tools/install_dependencies.R` reads its package list *out of* `app.R` rather
than repeating it, so the two cannot drift.

Required: `shiny`, `shinydashboard`, `shinyWidgets`, `fda`, `mgcv`, `plotly`,
`DT`, `dplyr`, `tidyr`, `ggplot2`, `cluster`, `readxl`.

Optional — each backs exactly one feature, and the app starts and reports which
are absent rather than refusing to launch (both source apps aborted at startup
if any of these were missing):

| package | feature it backs |
|---|---|
| `rmfanova` | repeated-measures functional ANOVA |
| `fda.usc` | functional k-means clustering |
| `reticulate` | DCF (density-core-finding) clustering via Python |
| `minpack.lm` | robust exponential-saturation cosinor fits |
| `lme4` | mixed (between × within) cosinor |
| `emmeans` | per-cell amplitude and acrophase, and every contrast built on them |
| `pbkrtest` | Kenward–Roger degrees of freedom (falls back to Satterthwaite) |
| `lmerTest` | Satterthwaite degrees of freedom (falls back to a likelihood-ratio test) |
| `glmmTMB` | residual correlation structures — AR(1) and continuous-time OU |
| `gridExtra`, `viridis` | plot export, continuous colour scales |

## macOS app

DANCE can be installed as an ordinary Mac application, `DANCE.app`, that opens
in your browser from the Dock or Launchpad.

**Install**

1. Install R from CRAN, once: <https://cloud.r-project.org/bin/macosx/> (the
   `.pkg` for your Mac: Apple silicon or Intel). Homebrew's R works too.
2. Unzip `DANCE-macOS.zip` (or open `DANCE.dmg`) and drag `DANCE.app` into
   **Applications**.
3. The first time only, let macOS open it. The app is not signed and
   notarised with an Apple developer certificate, so macOS refuses the first
   opening ("Apple could not verify DANCE..."). Click **Done** (not *Move to
   Bin*), then either:
   - **System Settings, Privacy & Security**: scroll to *Security*, where
     "DANCE" was blocked to protect your Mac, click **Open Anyway**, confirm,
     and open DANCE again (click *Open*). The button shows for about an hour
     after the refused attempt; or
   - in **Terminal**: `xattr -dr com.apple.quarantine /Applications/DANCE.app`,
     which removes the "downloaded from the internet" mark, then open it as
     usual.

   Once is enough; macOS remembers. (On macOS 14 and earlier, right-click,
   *Open*, *Open* also works; macOS 15 removed that.) An app built on the Mac
   itself with `tools/macos/build_app.sh` carries no download mark, so it opens
   without this step.

**What it does when opened**

- It finds R. If R is not installed, it says so and offers the CRAN page.
- It lists the R packages DANCE needs that are missing, each with what it is
  for, and installs them **only if you click Install**, as the app itself does
  (see above). They go into your own library,
  `~/Library/Application Support/DANCE/library`, so no administrator password
  is needed and your other R projects are not touched. Optional packages you
  decline are not offered again (delete `~/Library/Application Support/DANCE/declined`
  to be asked again). The versions installed are written to the log.
- It starts DANCE on a free local port and opens it **in a window of its own**
  (no tabs, no address bar) when Google Chrome, Microsoft Edge, Brave,
  Chromium or Vivaldi is installed: that browser's "app" mode, with a profile
  of its own so it never mixes with your browsing. Without one of them, it
  opens as a tab in your default browser (Safari cannot open app windows). To
  use the default browser anyway, create an empty file
  `~/Library/Application Support/DANCE/use-default-browser`.
- Opening the app again while it runs brings that copy's window back instead
  of starting a second one, but only when the running copy is the same build
  and still answers. A DANCE left running from another build (an older
  version still in the background after an update) is stopped, with its
  window, and the new one started; the log says so.
- It runs in the background, without a Dock icon of its own. **It stops**
  - 10 seconds after its last window or tab is closed (a page reload does not
    stop it);
  - at once with **Quit DANCE** in the top bar;
  - when the app window's browser is quit (Cmd+Q);
  - if no window has connected within 5 minutes;

  and when DANCE stops, its window is closed. Nothing is left running.
- It is exempt from App Nap (macOS's throttling of apps running in the
  background, which slowed R down) and keeps R marked as busy while it runs.
- Messages go to `~/Library/Logs/DANCE.log`, including each window opening and
  closing, how long it took to be ready, and why DANCE stopped.

**Build it** (from the DANCE directory, on a Mac or on Linux):

```bash
bash tools/macos/build_app.sh            # -> dist/DANCE.app and dist/DANCE-macOS.zip
```

On a Mac the same command also makes `dist/DANCE.dmg`. Rebuild after updating
DANCE: the bundle carries a copy of the app (`app.R`, `server/`, `ui/`,
`www/`). The icon's source is `tools/macos/icon/`.

The app uses the R installed on the Mac; it does not carry its own copy of R.
A fully self-contained app (R included) has to be built on a Mac, since R's
macOS binaries have to be relocated and signed there.

## The tabs

**Shared pipeline — do these once**

1. **Data Import** — CSV/TXT/TSV/Excel (with sheet selection), wide or long,
   separator auto-detected or chosen. One variable-selection step defines the
   curve columns *and* the scalar variables. A **Participants & Groups** box
   then chooses who is analysed: every level of every categorical scalar
   variable (a missing label is a level too) and every participant — by
   identifier, or by file row when there is none — listed with a live count of
   what a change would leave, applied with one button and undone with another.
   The whole imported frame is kept, so nothing has to be re-read; exclusions
   are recorded by participant and level rather than by row position, so
   re-confirming the variables re-applies them to the same people; excluded
   groups leave no empty factor levels behind; and the publication report and
   the exported script both state what was excluded.
2. **Data Preprocessing/Smoothing** — B-spline or (for 24-hour data) Fourier
   basis, automatic GCV-selected lambda or manual lambda, per-subject smoothing that
   interpolates missing values, optional clamping to a range, per-subject
   R²/RMSE/EDF/GCV, with a control for how many curves the plot draws.
   Optionally spaces the time points by their **real clock
   times** instead of the column index — tick this if your measurements are
   unevenly spaced (hourly by day, 2-hourly at night), or a long gap gets
   smoothed as though it were a short one.
   The **Missing data & filled points** panel below it answers "which of these
   values did I actually measure?": a map of every cell as observed /
   interpolated / extrapolated, a per-subject table sorted worst-first, and a
   one-subject inspector showing the curve against its real points. By default
   the curve is **not** extrapolated past a subject's first and last
   measurement — it is held flat there, because a spline carried past its data
   follows its end polynomial.
3. **Smoothing Diagnostics** — GAM REML fit, REML profile over lambda,
   k-fold cross-validation (optionally stratified by group), GCV vs n-basis
   sweep, and a "use these results" button that sets the smoothing factor.

**F — functional data analysis**

4. **fPCA/time-warped PCA Settings** and **5. Functional PCA Results** —
   components, loadings, variance explained, scores; time-warping with linear
   shift / parametric / landmark alignment, and registration diagnostics (see
   "What the registration methods are, exactly" below — no AIC/BIC, and the
   dispersion numbers are not a variance decomposition).
6. **Functional ANOVA** — between-subjects, repeated-measures, **and mixed
   (between × within)** designs. The mixed case is where one factor varies
   between participants and another within them, and it is the only one of the
   three that carries an interaction — *does the within-subject effect differ
   between groups?* It offers two estimators, and inherits this tab's
   permutation count, alpha and correction:

   - **Permutation (default).** All three effects have a valid relabelling
     scheme, the interaction included, which is the case usually said not to:
     an interaction is a between-group difference in the within-subject
     contrast, and under its null those participant-centred profiles are
     exchangeable across groups whatever the main effects are doing. Calibrated
     by simulation, not argued — `tests/mixed_permutation_test.R` and the wider
     grid in `tests/mixed_calibration_test.R` re-run it. Needs every participant
     to have every condition; scattered missing observations are fine, a missing
     condition is not, and duplicated participant-by-condition-by-time cells are
     refused rather than silently resolved.

     **How exact is "exact"?** Not uniformly, and the readout says which case
     you are in rather than leaving you to assume. The **within**-participant
     effect is exact: its relabelling happens inside a participant, so nothing
     about the groups can disturb it. The **between** and **interaction**
     effects relabel participants *across* groups, and that is a symmetry only
     if the groups are exchangeable — which needs their distributions to be
     identical, not merely to have equal means. Unequal group sizes together
     with unequal dispersion is exactly where that fails, and it failed badly:
     before this was fixed, an interaction null with 5 against 30 participants
     and a 5:1 dispersion ratio rejected 225 of 300 times at a nominal .05. The
     statistic is Welch-type studentised now (Janssen 1997; Pauly, Brunner &
     Konietschke 2015), which is asymptotically valid under unequal variances
     and still exact under exchangeability. Each run grades its own
     configuration and, where the residual bias is material, labels the
     *p*-values anti-conservative and points at the model-based estimator.
   - **Mixed model (`mgcv`).** A spline per cell plus a random curve per
     participant. Handles an unbalanced design and returns fitted curves, but
     its *p* values are approximate.

   Mixed analyses are fitted to the **raw observations**, not the smoothed
   curves.

   The one-factor designs:
   pointwise and global permutation tests, effect sizes.
7. **fANOVA: post-hoc tests** — pairwise curve comparisons with multiple-testing
   correction, difference/p-value plots, heatmap, significance timeline. A
   control at the top says **what** is being compared: by default the same
   variable, levels, curves and design the omnibus ANOVA used, or a variable and
   design chosen here — including a within-subjects (paired) comparison, which
   does not require the omnibus to have been a repeated-measures one.

**C — circadian and functional regression**

8. **Function-on-Scalar (FoSR)** — pointwise OLS (analytical SE and p-values,
   FDR-adjusted across time; optional residual bootstrap for a percentile
   interval), or smoothed OLS via `mgcv::gam`; coefficient, p-value, R² and
   residual curves.
9. **Harmonic Regression** — cosinor with 1–3 harmonics, optional linear/log/
    exponential-saturation trend, time-averaged midline level / amplitude / acrophase per subject,
    polar plots, circular statistics, group comparisons. The **Polar Density**
    tab draws a filled shape on a clock face — noon at the top, midnight at the
    bottom, night shaded — carrying the fitted cosinor curves from the
    Fitted Curves tab (same coefficients, same band), a von Mises kernel density
    of the acrophases (so a distribution straddling midnight reads as one peak,
    not two), or the signal itself averaged over the clock.
10. **Cosinor: group / condition comparison** — one tab, two approaches,
    chosen before the model specification and carried through every panel
    (fitted curves, polar plots, individual table, diagnostics, comparison,
    summary, report):

    - **Mixed-effects** (default): one linear mixed model over every
      observation, the cosinor basis crossed with the design factors and a
      random rhythm per participant (`lme4`). Design effects are marginal
      contrasts on the fixed effects with Kenward-Roger or Satterthwaite
      degrees of freedom; amplitude and acrophase per cell are read off the
      cell's (cosine, sine) coefficients. The curves on the Fitted Curves tab
      are the curves on the comparison tab: the same fixed effects, read once.
      Participant-level estimates are conditional modes (shrunken) and are
      never re-tested.
    - **Two-stage**: a cosinor per participant, then the point estimates
      compared — a one-way MANOVA (Wilks) on the coefficient vector, one-way
      ANOVAs on the scalars, the **Population-mean cosinor** of Bingham et al.
      (1982) per harmonic (with its amplitude caution checked, not recited),
      Watson-Williams on the acrophases, and Welch / Watson-Williams pairwise
      tests with a Holm family. Every estimate is treated as exact, and a
      within-participant factor cannot be respected; the panels say so.

**K — clustering**

11. **Functional Clustering** — k-means (`fda.usc::kmeans.fd`), hierarchical and
    DCF clustering, elbow and silhouette diagnostics, cluster mean curves,
    cluster-by-group composition tests, dendrograms.

12. **Data Export** — every table above as CSV, plot bundles as PDF, the
    smoothed curves in wide and long form, a reproducible R script covering
    every analysis family, and **save/restore of the whole session** as a
    single `.rds` (data, smoothing, every fitted model, and the package
    versions they were computed under).

13. **Help: user manual** — the user manual (`www/DANCE_manual.html`), shown
    inside the app and openable in a window of its own or printed. Written for
    users with little previous knowledge: installing and starting, a quick start
    with the sample data, the basic ideas in plain words, preparing the data
    file, which analysis answers which question, and for every tab every
    setting with every choice it offers (what it does, when to use it, the
    default), then missing values, reproducing results, the app's messages, a
    glossary. `tests/manual_test.R` checks that every tab has a section, that
    every on-screen label and choice it quotes exists in the app, and that
    every fixed choice of every drop-down and option list is explained.

## Functional mixed-effects regression (FoSR tab)

The FoSR tab has three modes. **Standard function-on-scalar regression** is
unchanged. **Functional mixed-effects regression (FMER)** fits a functional
additive mixed model with mgcv (`bam` or `gam`)
to every observation at its recorded time. Unequal spacing is kept, and
nothing is smoothed first. The model holds:
- a population trajectory;
- time-varying effects of continuous, categorical, ordinal and interacting
  predictors, or nonlinear surfaces f(t, x);
- functional random effects: per participant, per curve, nested or crossed.
  They are factor-smooth or FPC-basis, and scalar random effects are also
  available.

**Hybrid parametric-functional regression** adds functional corrections to
the cosinor tab's harmonic and trend model. The corrections are orthogonalized
against the parametric columns, so they hold only what the parametric model
cannot represent.

Results, shown only when they apply:
- specification and model equation;
- simultaneous-band inference and supported intervals;
- trajectories, contrasts and functional effect sizes;
- random-effect covariance, variance decomposition and functional ICC;
- residual fPCA;
- functional item signatures (psychometric validation);
- hybrid decomposition;
- diagnostics, sensitivity, influence and bootstrap;
- leakage-free cross-validation;
- model-specific report text with verified references;
- a methodological information panel.

Every figure is also a static file (PNG, TIFF, SVG, PDF). The export
bundle has all tables, figures, the report, references, the data dictionary,
session information and the R script, which refits the same model (section 14
of the script). Unsupported specifications are refused with the reason; the
methodological panel lists what is not available. The arithmetic is in
CALCULATIONS_LOG.md, section 40.

## Effect sizes

Every group test carries an effect size, from the **effectsize** package
(optional; without it the columns are empty and the app says so), with its
95% interval and a size word:

- a test of a factor (an *F*, or a *t*): **partial eta-squared**, the share of
  variance it explains (approximate for Welch and mixed-model tests;
  multivariate for a MANOVA);
- two groups or two conditions on raw values: also **Cohen's d** (pooled SD),
  or *d<sub>z</sub>* when paired;
- Kruskal-Wallis: rank epsilon-squared; a cluster x group table: Cramér's V;
- circular tests (Watson-Williams): none, the difference in hours is the size.

The size words are named conventions, not properties of the data:
eta-squared after Field (2013) (< .01 very small, < .06 small, < .14 medium,
otherwise large), *d* after Cohen (1988) (< .2, < .5, < .8), Cramér's V after
Funder & Ozer (2019). Details: CALCULATIONS_LOG.md, section 39.

## Terminology: the time-averaged midline level

The app reports the **time-averaged midline level**: the midline of the fitted
curve (intercept + non-periodic trend, harmonics excluded) averaged over the
observed window. It generalizes the classical cosinor MESOR to models with a
time-varying baseline; without a trend the midline is flat, and it equals the
intercept and the MESOR. The term MESOR is not used anywhere in the app.

## The time origin

By default t = 0 is the first observation, so the intercept is the midline
at the start of the recording. Under Model Specification the origin can
instead be a clock time before it, such as wake time. The trend and the
intercept are then anchored there, and the intercept is an extrapolation to
a time nobody was sampled at. The time-averaged levels, the change and the
rates stay on the sampled window.

With a linear trend, or a saturating trend with τ held, this only
re-expresses the intercept and the trend's coefficient: the fitted curve,
the acrophases and every window quantity are unchanged. A logarithmic
trend changes shape with its origin, so its fit changes too.

## Data contract

Everything downstream reads these, and only these:

| object | what it holds |
|---|---|
| `values$data` | numeric matrix, subjects × time points, as selected |
| `values$smooth_data` | the same matrix after the shared smoothing step |
| `values$fd_obj` | `fda` object for the smoothed curves, on a 0–1 range |
| `values$time_labels` | original column names, in file order |
| `values$time_numeric` | column indices `1:n_time` — WaPaa's plotting x axis, *not* clock times |
| `values$time_clock` | real clock hours parsed from the column names, or `NULL` when they cannot be trusted |
| `values$covariates` | scalar variables, original types (predictors/response) |
| `values$group_variables`, `$selected_group_vars`, `$group_labels` | the same scalar variables as factors, for grouping |

## Layout

```
DANCE/
  app.R                    packages, UI assembly, server assembly
  ui/                      one file per tab
    00_theme.R             shared CSS
    10_import.R  20_preprocess.R          <- hand-merged shared steps
    30_diagnostics.R … 90_export.R        <- ported tabs
  server/
    00_state.R             the shared state bus
    01_helpers_time.R      WaPaa's time helpers (used by every plot)
    02_helpers_gam.R       GAM prediction helpers
    02d_helpers_rowfilter.R which participants and groups are analysed
    03_helpers_clock.R     real clock times, when they can be trusted
    04_helpers_fd.R        the one rule for building an fd object
    05_helpers_warp.R      the registration kernels: pure, so the app,
                           the tests and the exported script share one
                           definition rather than three
    05_helpers_missing.R   which values are measured, filled, or invented
    06_helpers_posthoc.R   what the post-hoc tests compare
    07_helpers_circular.R  circular density and the clock-face orientation
    10_import.R  20_smoothing.R           <- hand-merged shared steps
    11_import_views.R  21_smoothing_views.R  30_diagnostics.R
    40_fpca.R  50_fanova.R  60_clustering.R
    70_fosr.R  72_harmonic.R  74_polar_density.R
    90_export.R            exports + the reproducible-code generator
    91_session.R           save / restore a whole session
  tests/                   see "Checking it still assembles" below
```

The server files are sourced into **one** environment, exactly as when each app
was a single script — so a helper defined in one file is visible to all of
them, and no analysis code had to be rewritten to be namespaced.

## Checking it still assembles

```r
Rscript tests/smoke_test.R           # from the DANCE directory
Rscript tests/clock_helpers_test.R
Rscript tests/codegen_test.R
Rscript tests/export_roundtrip_test.R
Rscript tests/missing_status_test.R
Rscript tests/posthoc_source_test.R
Rscript tests/row_filter_app_test.R       # participant/group selection, through the import tab
Rscript tests/circular_density_test.R
Rscript tests/warping_test.R
Rscript tests/warp_family_test.R
Rscript tests/registration_effectiveness_test.R
Rscript tests/reactive_smoke_test.R
Rscript tests/audit_test.R
Rscript tests/polar_agreement_test.R
Rscript tests/periodic_shift_test.R
Rscript tests/warp_export_roundtrip_test.R
Rscript tests/diagnostic_axis_test.R
Rscript tests/mixed_design_test.R
Rscript tests/mixed_permutation_test.R
Rscript tests/circular_inference_test.R   # the extracted circular inference helpers
Rscript tests/bootstrap_bounds_test.R     # the P21 phase-1 defect fixes
Rscript tests/traj_framework_test.R       # the trajectory framework; slow
                                         # measures the omnibus's size AND power on every run
Rscript tests/traj_band_test.R            # trajectory bands, difference curves, contrasts
Rscript tests/traj_tab6_test.R            # the Group / Condition Comparison pipeline
Rscript tests/traj_amendments_test.R      # the phase-3 statistical amendments
Rscript tests/cosinor_convention_test.R   # one acrophase convention, end to end
Rscript tests/glmmcosinor_crosscheck_test.R  # vs an independent implementation; skips if absent
Rscript tests/mixed_calibration_test.R   # the wider level/power grid; slow
Rscript tests/pairwise_perm_test.R
Rscript tests/pop_cosinor_test.R
Rscript tests/p19_import_cyclic_app_test.R  # decimal commas and text cells at import; the cycle of cyclic smoothing
Rscript tests/smoothing_export_test.R     # the smoothing step (B-spline, Fourier, real time), app against script
Rscript tests/excel_sheet_app_test.R      # choosing the sheet of an Excel file
Rscript tests/fpca_rotation_app_test.R    # fPCA with and without VARIMAX, app against script
Rscript tests/export_style_app_test.R     # exported figures follow the Plot style; legacy unchanged
Rscript tests/macos_app_test.R            # builds DANCE.app and runs its launcher: app window, reuse, every way of stopping
Rscript -e 'testthat::test_dir("tests/testthat")'
```

`glmmcosinor_crosscheck_test.R` checks the trajectory layer against
[GLMMcosinor](https://docs.ropensci.org/GLMMcosinor/) — an independent,
peer-reviewed implementation of the same statistical model built on `glmmTMB`
rather than `lme4`, and parameterised in (amplitude, acrophase) rather than in
(cos, sin) coefficients. Where the two overlap they agree to 1e-6; where they
diverge, the divergence is pinned so a change in either is noticed. It **skips
itself** when the package is absent, so it never blocks the suite:

```bash
git clone --depth 1 https://github.com/ropensci/glmmcosinor /tmp/glmmc
R CMD INSTALL --library=$HOME/Rlib /tmp/glmmc
R_LIBS=$HOME/Rlib Rscript tests/glmmcosinor_crosscheck_test.R
```

Note: GLMMcosinor ≥ 0.2.1 re-exports `glmmTMB::bell`, which needs a newer
`glmmTMB` than 1.1.8. On an older `glmmTMB`, delete the two `bell` lines from
`R/GLMMcosinor-package.R` and `NAMESPACE` — it is a count-distribution family
the cosinor path never touches.

The pre-phase-4 validation gate is deliberately NOT in that list: it is a
simulation study, measured in hours rather than minutes, and it has to clear
before the trajectory framework may become the default analysis.

```bash
Rscript tests/traj_validation_grid.R                  # full gate, N = 1000 per cell
DANCE_GRID_N=50 Rscript tests/traj_validation_grid.R  # a quick shape-check of the grid
DANCE_GRID_CELLS=k1_nt_mixed,k2_lin_mixed Rscript tests/traj_validation_grid.R
```

`smoke_test.R` parses every file, builds and renders the whole UI, checks that
every sidebar entry reaches a uniquely-named tab, checks that no output id is
assigned twice, and registers every server file under a mock session. It
needs only the UI packages, so it runs without `fda` or `fda.usc` installed.

`reactive_smoke_test.R` is the layer the others were missing. It builds a
dataset shaped like a real one — sorted by group, unbalanced, four levels —
drives the server through fPCA, the component ANOVA and both FoSR methods with
`shiny::testServer`, and **forces every relevant output to render**; an output
that errors fails the test. Two bugs shipped in successive rounds because
nothing pressed the buttons: a GAM loop whose header was renamed but whose body
was not, and R's `$` partial-matching on a list. Both are now caught here — the
test was checked by reintroducing each defect and confirming it fails.

`periodic_shift_test.R` covers the periodic-registration estimator, and it
reads the SHIPPED function: it parses `server/40_fpca.R` and evaluates only that
one assignment, so it cannot pass against a stale copy. It was verified by
reintroducing the off-by-one bin error, which it catches on three counts.

`warp_export_roundtrip_test.R` is what backs the reproducibility claim for time
warping. `codegen_test.R` proves the exported script parses, and a script full of
the WRONG algorithm parses perfectly: for ten rounds the export wrote its own
copy of the registration by hand, and that copy predated the P0.8 fixes — it
recovered about a twelfth of each periodic shift and reversed its sign. This test
runs the shipped kernel and the generator's emitted text on the same curves and
requires them to agree to 1e-10, which they now do exactly, because they are the
same function object. It was checked by reintroducing three separate defects.

`diagnostic_axis_test.R` asserts that the smoothing diagnostics describe the
model the app actually fits — same axis, same basis type, same count — rather
than checking that some particular line of code is present. Four rounds of this
audit found that property broken in four different ways.

`codegen_test.R` checks that the exported script *parses* for every combination
of results the generator might be asked about. `export_roundtrip_test.R` goes
further: it RUNS the exported script in a clean `Rscript --vanilla` session on
the same data the app analysed, then re-runs each estimator from the
definitions that script supplied and checks every coefficient, standard error,
p-value and permutation statistic against the app's to 1e-8. Parsing is a low
bar — a script full of undefined symbols parses — so the round-trip is what
actually backs the reproducibility claim. It needs `fda` and `minpack.lm`.

`clock_helpers_test.R` pins the clock-time parsing that the cosinor tab's
shared-times option and the real-time smoothing both depend on — including the
midnight unwrap and the cases that must be *refused* rather than mistaken for
hours. It needs no packages at all.

`missing_status_test.R` pins the observed / interpolated / extrapolated
classification the missing-data panel rests on. It needs no packages.

`posthoc_source_test.R` pins what the post-hoc tests compare — that they follow
the omnibus ANOVA's variable rather than the first scalar variable selected, and
that they refuse rather than guess when nothing lines up. No packages needed.

`circular_density_test.R` pins the clock-face orientation and the wrapping of
the acrophase density. No packages needed.

`codegen_test.R` drives the code export with a stub result for every analysis
family and checks that what comes out is valid R — a script that does not parse
looks like a reproducibility guarantee and is not one.

## What the registration methods are, exactly

The time-warping controls on the fPCA tab are three different things, and the
difference matters for what you can claim about the result.

**Parametric alignment** fits one of four one-parameter families —
`power` t^α, `exponential` (e^{αt}−1)/(e^α−1), `quadratic` αt²+(1−α)t, or
`logistic` (normalised sigmoid). Each is a strictly increasing map of [0,1] onto
itself with h(0)=0 and h(1)=1: a genuine reparameterisation of time.
`tests/warp_family_test.R` checks that on a fine parameter grid for every
family. **The identity is reachable in all four** — at α=1 for `power` and
α=0 for the other three — so "this curve needs no registration" is an answer
the search can give. It could not, before: three of the four families had their
identity outside the allowed range, and on curves needing no registration the
quadratic family deformed the time axis by up to 12.5% of the domain (3 hours
of a 24-hour day) with the fitted parameter pinned at the range boundary.

**Linear shift** estimates a lag by cross-correlation and applies h(t)=t−s.
That is a *translation* — the standard shift-registration model — and a
translation is **not** an endpoint-preserving diffeomorphism: it maps [0,1] onto
[−s, 1−s]. What happens at the boundary depends on the design. Tick *periodic*
and the warp wraps, which is correct for a full cycle of circadian data; leave
it unticked and the ends are filled by constant extrapolation, and the fraction
of each curve that was extrapolated is reported. Shifts are capped at a quarter
of the domain, beyond which a lag is not identified.

In the periodic case the lag is estimated by FFT cross-correlation, and two
details of that are easy to get wrong and were wrong here until 4.57. The time
grid `seq(0, 1, length.out = n_time)` is CLOSED: its first and last samples are
the same phase on a cycle, so the circular transform runs over `n_time - 1`
samples, not `n_time`. And bin 1 of the transform is lag ZERO, so the 1-based
`which.max()` index has to be decremented before it is wrapped onto the negative
half of the cycle. Getting either wrong biases every shift by a constant
1/(`n_time` − 1) — which is not visible as a wrong-looking number, only as a
phase difference between curves that have none. `tests/periodic_shift_test.R`
pins both: two identical periodic curves must return a shift of exactly zero and
an exact identity round trip (RMSE 0, r 1), and known shifts must be recovered.

**The estimate has a resolution.** The lag is found on the analysis grid, so the
smallest non-zero shift the estimator can return is one grid step — 1/(n−1),
about 63 minutes on 24 hourly columns and 1.5 hours on 17. That is the grid's
resolution, not an error, but it is invisible in a table of four-decimal shifts,
so the registration panel and the Methods paragraph of the publication report
both state it. The grid is deliberately **not** densified behind your back: the
app holds an `fd` object and could evaluate on 256 points, but that would be
finer interpolation of the same fitted curves rather than more measurement, and
it would change every number anyone has already reported.

**Landmark alignment** builds a monotone piecewise-linear map through the
matched landmarks with the endpoints pinned. Landmarks that cross or duplicate
cannot define a time warp; those curves are **left unregistered** and named in a
warning, rather than being registered with a fold in them.

All three return the warp in one direction — `h` maps **registered time to
original time**, and registration is always
`registered <- approx(time_points, original, xout = h)` — so `h(t) - t` means
the same thing whichever method produced it.

**What the warping panel reports, and what it does not.** It reports `V_pre`
and `V_post`, the between-curve dispersion before and after registration, and
`G = 1 - V_post/V_pre`. G is the relative reduction in dispersion. It is **not**
an amplitude/phase variance decomposition — nothing here establishes that the
two are additive or orthogonal — and it is not labelled as one. There is **no
AIC or BIC**: no likelihood for the observed curves under a candidate
registration is written down anywhere in this module, so there is no criterion
to select a method with. Choose a registration method from what you know about
the data.

Two honest caveats the panel will tell you about. A Fisher–Rao phase distance is
computed only for endpoint-preserving warps; for a shift it is undefined (a
translation has `h' = 1` everywhere) and the panel reports the displacement
instead. And a large G obtained from a near-identity warp is flagged as possible
**amplitude leakage**: near a peak a 1% move in time changes the value a lot, so
least-squares registration can absorb amplitude differences as phase. Measured on
curves differing only in amplitude, the logistic family reports G = 28% from
warps averaging 0.014 of the domain, with peak heights unchanged. A
deviation-from-identity penalty does not fix this — the offending warps are
already near-identity — so the panel names the signature instead of hiding it.

Not implemented: SRVF / Fisher–Rao elastic registration, and any separation of
amplitude from phase variance beyond what these three give you. If your question
is specifically about phase, prefer the acrophase from the cosinor tab, which is
estimated rather than assumed.

## Resizing the plots

Every plot sits in a box with a drag handle in its bottom-right corner. The
default heights are starting points, not decisions: drag any plot to the size
the figure actually needs. Plotly charts redraw immediately; base-R plots are
regenerated by Shiny at the new dimensions, so text and axes stay the right size
rather than being stretched.

## Tick spacing and times on hover

Every interactive plot has a **Ticks** button (top left, shown when the pointer
is over the plot). It sets how often the x axis, the y axis and, on a polar
plot, the radius are labelled. On a time axis labelled in clock time the
spacing is in hours (15 min to 24 h) and the labels stay clock times, with
"(+1d)" on the next day. "Use for every plot" makes the choice the default for
all plots in this browser (an x or y spacing is only applied where it gives 2
to 100 ticks); "Reset" puts back the plot's own ticks.

Wherever a plot's time axis is labelled in clock time, the time in its hover
label is shown as HH:MM as well, read off the axis's own labels.

Both are display only: no number, table, report or script changes. The base-R
plots (the raw-data overview, the dendrograms) keep their own axes.

On the acrophase polar plots, each group's participants have their own legend
entry: click it to hide the participants and keep the group's vector, or the
other way round.

## Mixed designs (between x within)

The Functional ANOVA tab handles one factor: either between subjects or repeated
within them. If your design has **both** — a group that varies between
participants and a condition that varies within them — use the **Mixed design**
tab. It needs a participant identifier, which is what makes the design mixed.

Do **not** reach for the between-subjects test instead. A participant who
contributes two conditions appears as two rows, the permutation treats them as
independent curves, and the result is anticonservative. The app warns you on
import when identifiers repeat; this tab is what that warning points at.

Two analyses, answering different questions:

- **Functional** — a penalised spline of time in each cell of the design plus a
  random curve per participant (`mgcv`). The interaction is judged by refitting
  without it and comparing on AIC.
- **Cosinor** — lives on the Harmonic Regression tab under its mixed-effects
  approach: one mixed model with the cosinor basis crossed with the design
  factors and a random rhythm per participant (`lme4`), with marginal
  contrasts for the design effects.

Neither is a permutation test, and the readout says so: the smoothing parameters
and variance components were estimated from the same data, so the *p* values are
approximate. That is the standard trade for a design the permutation procedures
cannot represent at all — and it is also the route to take when the permutation
test grades your configuration as anti-conservative, because a model that
*estimates* the group dispersions does not have the failure mode that permuting
across them does.

## The publication report

The Export tab writes a **Methods and Results document** from whatever you have
run in the session, in APA 7th-edition style, as HTML (open in a browser, print
to PDF) or Markdown (paste into a manuscript).

It is not a numbers dump. The **Statistical analysis** section states the
choices: the basis and how the smoothing parameter was selected — including
the number of subjects the GCV search actually scored, because until 4.59 that
sentence claimed the whole sample while the search was capped at 60 — the
registration method and its boundary rule, the estimator, the multiplicity
correction, the permutation count *and the smallest p that count can produce*.
The **Results** section reports the numbers in APA form — exact *df*, *p* to
three decimals with no leading zero, effect sizes named for what they are
(partial η² is labelled as such and distinguished from the classical one) —
and every subsection closes with **what those numbers do not establish**.

That last part is deliberate. Most of this repository's history is a record of
the app claiming more than it had computed: an AIC with no likelihood, a
"variance decomposition" that did not decompose, a standard error of zero
meaning "unavailable". Those corrections are worth nothing if the document you
generate *for publication* quietly puts the overstatement back. So the report
says, next to each result, that a pointwise procedure answers *where* and not
*whether*; that k-means partitions data with no cluster structure; that
acrophase is circular and its arithmetic mean is not always meaningful; that a
permutation *p* cannot go below 1/(*B*+1); that the registration dispersion
reduction is not a phase/amplitude split.

The **cosinor section follows the reporting conventions of the chronobiology
literature** — Cornelissen's *Cosinor-based rhythmometry* (2014) and Bingham et
al. (1982). It states the period and that it was fixed rather than estimated,
the reference time the acrophase is measured from (a phase means nothing without
its origin), what the zero-amplitude *F* test does and does not test, and the
joint confidence region for amplitude and acrophase read off the error ellipse
of the (cosine, sine) pair — together with how many series had an *identified*
acrophase, since an ellipse containing the origin means no phase is estimable at
all. The section follows the approach you chose. Under the mixed-effects
approach it describes the one model (basis, design, random structure reached,
singular or simplified fits stated), tabulates the fitted level, amplitude and
acrophase per design cell, and reports the design-effect tests with their
degrees-of-freedom method and calibration status. Under the two-stage approach
it gives the per-group table and one group-differences table — MANOVA on the
coefficient vector, the scalar ANOVAs, Bingham's population-mean cosinor per
harmonic and Watson-Williams — with exact *df* and an adjusted *p*.

It also carries Bingham's caution that an amplitude difference cannot be
interpreted when the groups also differ in acrophase — **checked, not recited**,
per harmonic, from the population-mean cosinor's own acrophase test. And it
states plainly that two-stage tests are on per-participant point estimates, so
a participant whose own rhythm is poorly determined counts as much as one whose
rhythm is precise.

Each caveat is matched to the estimator that produced the numbers above it, not
to the family in general — the pointwise-OLS warning about non-simultaneous bands
is not printed under a GAM fit, which has no such bands. The report also states
**which curves each analysis was computed on**: with a registration in the
session, a group difference found on registered curves is a difference in
amplitude at aligned time, and one found on unregistered curves may be timing,
amplitude or both. That flag records what the analysis actually ran on, not what
was requested, because the app falls back to the original curves when a warped
representation is unavailable.

Sections appear only for analyses you actually ran. The report is regenerated
on every download from the current state, so it cannot go stale against the
screen, and it recomputes nothing, so it cannot disagree with it.

**Check every number against the app before submission.** It is an aid to
writing, not a substitute for reading your own results.

## Reproducibility: pin the environment yourself

This repository does **not** ship an `renv.lock`, and the app is not
environment-pinned until you make one. That is deliberate. A lockfile records a
library that exists — `renv::snapshot()` writes the version and hash of each
package as installed on the machine it runs on — and it can only honestly be
written where the app's packages are actually installed. A lockfile listing
packages that were never there would make `renv::restore()` reproduce the gap
instead of filling it, on a machine whose owner had been told the environment
was pinned.

So, once, on the machine you analyse on:

```r
Rscript tools/renv_bootstrap.R   # from the DANCE directory; writes renv.lock
```

It reads the required/optional package lists out of `app.R` rather than keeping
a second copy, prints the installed version of every one, **refuses to write a
lockfile if any required package is missing**, and warns you which optional
features will be absent from the lock. Commit the `renv.lock` it produces
alongside your analysis. Later, or elsewhere:

```r
renv::restore()
```

The exported analysis script is pinned separately and always: it records the
version of every package it used and prints a notice on re-run if any of them
has changed.

## A note on smoothing

There is exactly one place a roughness penalty is applied: **Apply Smoothing**
on the preprocessing tab. Nothing downstream re-smooths — the fPCA, fANOVA,
post-hoc and clustering tabs all reuse `values$fd_obj`, which is built from the
already-smoothed curves with λ = 0 (a change of representation, not a second
smooth).

If you never smooth, the curves are represented by an **interpolating** basis:
they pass through your data points and nothing is smoothed. The app says so
when it does this. (In WaPaa, both "Raw data (no smoothing)" and going straight
to an analysis quietly projected onto ≤ 20 basis functions instead.)
