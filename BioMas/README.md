# BioMas 1.3.12 — Biomathematical Sleep Modeling

Version 1.3.12 draws every model prediction in **Farrow & Ball Belvedere Blue** (1.3.11 used a dark blue). Version 1.3.10 changed the **plot colours to the DANCE app's scheme** (see below). Version 1.3.9 added **pairwise comparisons between subgroups** (table 4). Version 1.3.8 added **Holm- and Bonferroni-adjusted p-values** to the subgroup tests table. Version 1.3.7 introduced the **goodness-of-fit table per subgroup, with tests of whether the subgroups differ**. The model, its parameters and all existing statistics are unchanged from 1.3.6.

## Colour scheme (shared with DANCE)

The plots use the DANCE palette: four hue families, teal `#00b0be`, pink `#f45f74`, green `#98c127` and orange `#ffb255`, with their light partners `#8fd7d7`, `#ff8ca1`, `#bdd373` and `#ffcd8e` for groups 5–8.

- **Groups**: colour and line dash follow the group **name**, sorted over all groups. A group keeps its colour in every plot and when other groups are deselected. Each group also has its own dash (solid, dash, dot, dash-dot, …), so groups stay distinguishable past four hues and in greyscale. The marker shape still shows the outcome: circle = KSS, triangle = VAS, square = PVT.
- **One series** (no group variable): KSS teal, VAS pink, PVT green.
- **Model predictions** are always **Farrow & Ball Belvedere Blue** (No. 215), shown as `#5e86a3` (RGB 94, 134, 163). Farrow & Ball publish no official screen value; this is the value most colour databases give for it. It applies to KSS, PVT (dashed), the composite index, the model states and the model lines on the Comparison tabs. Thresholds, the identity line and the zero line are a mid neutral (`#7a7873`). The model colour is deliberately outside the group palette, so a model line never looks like a group.
- **Residual bars**: teal above zero, pink below. **Sleep periods**: a light slate tint. **Composite-index background**: green → light orange → orange → pink with increasing impairment.

The supplied colour functions (`fr_risk_colour`, `fr_risk_bands`) are kept unchanged; the plots use `biomas_risk_colour` and `biomas_risk_bands`.

## Fit per subgroup and tests

*Comparison → (outcome) → Fit per subgroup and tests* (the button appears when a group variable gives more than one group)

The popup has four tables. All use the currently selected groups and participants, and the prediction scale (raw or bounded) chosen in the simulation settings.

1. **Fit per subgroup**: RMSE, MAE, bias, Pearson r, CCC (group), CCC (individual) and the per-subject CCC for each subgroup, plus a total row for the selected groups combined. Each group row equals the value boxes with only that group selected, and the total row equals them with the groups combined. The two CCCs have 95% percentile intervals from a participant (cluster) bootstrap with 999 resamples (Field & Welsh 2007). Groups with fewer than 3 participants get no interval.
2. **Fit per participant**: the median and interquartile range of each participant's own RMSE, MAE, bias and CCC over their time points. This is the summary-measures approach for serial measurements (Matthews et al. 1990).
3. **Do the subgroups differ?** Participants are the independent units, so repeated ratings of one person are never treated as independent:
   - **Per-participant measures**: Kruskal-Wallis rank-sum test (Kruskal & Wallis 1952). With two groups it is equivalent to the Wilcoxon-Mann-Whitney test.
   - **Group-level measures** (RMSE, MAE, bias, r, CCC of the mean curve, CCC of individual ratings): permutation test. Participants are shuffled between groups with group sizes kept, 1999 times, and p = (1 + number of permuted statistics ≥ observed)/(B + 1) (Ernst 2004; Phipson & Smyth 2010).

4. **Pairwise comparisons** (three or more groups; with two groups, table 3 is already the pairwise comparison). Each pair of subgroups is compared with the post-hoc counterpart of the overall test:
   - **Per-participant measures**: Dunn's test (Dunn 1964), which uses the Kruskal-Wallis ranks of all participants with a tie correction. The difference shown is the difference of the group medians. The p-values agree exactly with `rstatix::dunn_test` (checked in the tests).
   - **Group-level measures**: a permutation test within the pair. Only the participants of the two groups are shuffled (1999 permutations), with |a − b| as the statistic. The difference shown is the difference of the two group values in table 1.
   - Holm and Bonferroni adjust **within each measure across its G(G − 1)/2 pairs**. A **Measure** selector filters the table. Pairwise results are most informative for measures whose overall test in table 3 is significant after adjustment.

**Download CSV** saves all four tables with the settings. Resampling uses a fixed seed, so results are reproducible, and R's random-number state is left unchanged.

How to read the results:

- All groups receive **the same model prediction**: the model has no group-specific inputs. A difference in bias between groups is therefore a difference in their observed levels. A difference in r or CCC is a difference in the shape of their curves.
- A subgroup is **not tested against the total**, because the total contains it. The two are not independent.
- Up to ten tests are shown, so the table gives three p-values per test: unadjusted, **Holm** and **Bonferroni**. Both adjustments treat all computed tests in the table as one family and control the family-wise error rate, the probability of at least one false positive (Aickin & Gensler 1996). Bonferroni multiplies each p by the number of tests m. Holm orders the p-values and multiplies the k-th smallest by (m − k + 1), keeping the sequence non-decreasing; it gives the same protection and is never less powerful, so it is usually preferred. The tests reuse the same data and are correlated, which makes both adjustments conservative. Use the unadjusted p only for a single test chosen before looking at the results.
- Small groups give little power.
- If a participant appears in more than one group (a within-subject variable), the tests and intervals are not computed.

**Is there a standard test?** Not a single closed-form one. No standard test exists for comparing RMSE, or a repeated-measures CCC, between independent groups. Lin's Fisher-z test for two CCCs assumes independent pairs, so it does not apply to repeated ratings. The resampling tests above are the established general-purpose approach. For CCC specifically, a GEE model with group as a covariate (Barnhart & Williamson 2001) is an alternative; it is not implemented here. The (i) button in the popup gives the formulas and full references.

## Run

Stop the previous app. Extract the ZIP and run, from its parent folder:

```r
shiny::runApp("BioMas_1.3.12")
```

or open `BioMas_1.3.12/app.R` in RStudio and click **Run App**. The dashboard header should show **BioMas 1.3.12**.

Required packages:

```r
install.packages(c(
  "shiny", "shinydashboard", "shinyWidgets", "DT", "plotly", "ggplot2",
  "dplyr", "tidyr", "readr", "readxl", "haven", "lubridate",
  "RColorBrewer", "deSolve", "digest"
))
```

## How to cite

Cite the model and the software separately.

- **Model:** McCauley ME, McCauley P, Kalachev LV, Banks S, Dinges DF, Van Dongen HPA. The dynamics of neurobehavioral impairment and recovery sleep: improved biomathematical modeling for fatigue risk management in operational settings. *Front Environ Health*. 2024;3:1362755. doi:10.3389/fenvh.2024.1362755
- **Software:** BioMas version 1.3.12 (R/Shiny), source code at `https://github.com/omairess/omairess/tree/<commit>/BioMas`. Use a link to a specific commit or release tag rather than to a branch, so readers see exactly the version you used. The version is shown in the dashboard header and recorded in every exported bundle and CSV.
- **Statistics:** cite the methods behind the statistics you report. Each (i) popup lists its references with DOIs.

For a citable, permanent DOI, create a GitHub release of the version you used and archive it on Zenodo, whose GitHub integration assigns a DOI to each release.

## Tests

From the extracted `BioMas_1.3.12` folder:

```r
install.packages("testthat") # required only for tests
source("run_tests.R")
source("tests/core_checks.R")
```

`tests/test-bedtime-intervals.R` covers local date-time parsing, date/time column joining, interval roles and clipping, overlap and order errors, circular-mean baselines across midnight, column proposals, the new defaults, and the full Shiny workflow with an Actiware-style REST/SLEEP export, including reproduction of the exported analysis. `tests/test-groups-and-info.R` covers subgroup combinations, the combined-groups statistics (checked to equal the ungrouped analysis exactly), per-group plot styles, the absence of "unvalidated" in graph labels, and every information popup. It also checks the subgroup table: each group row and the total row equal the value boxes, the Kruskal-Wallis results equal a direct calculation, the Holm and Bonferroni values equal `p.adjust`, Dunn's test equals `rstatix::dunn_test` (when rstatix is installed), pairwise group-level differences equal the table-1 differences, group colours and dashes follow the DANCE palette by group name, results are reproducible and leave R's random-number state unchanged, and the popup renders and downloads. Logs from this release are in `verification/`.

---

# Earlier release notes (1.3.6)

Version 1.3.6 changes the comparison interface: subgroup combinations, a choice of statistical unit for grouped data, information popups with formulas and references for every fit statistic, distinct plot styles per group, and explained simulation settings. The model equations, parameters and calculation functions are unchanged from 1.3.5.

## Why the statistics change when a group variable is chosen

Parameters are never averaged per group. The model is simulated once and gives one prediction per time point. What changes is the unit of comparison:

- **No group variable:** one observed mean per time point (T points), each the mean over all participants.
- **Group variable:** one observed mean per group and time point (G × T cells), each cell weighted equally, whatever its size.

The same model prediction is compared with every group's mean, so differences between groups count as prediction error. With equal group sizes, the mean squared error over cells is exactly (prediction − total mean)² plus the between-group variance. Pearson r and the group CCC are also computed on different points. CCC (individual) and the per-subject CCC use the same individual observations either way, so they change only if rows without a group label are dropped.

*Comparison → Group-level statistics use* now offers **One mean per time point over the selected groups combined**. With all groups selected, this reproduces the ungrouped analysis exactly. The tests check this. **Suggest calibration** always scores the group-by-time cells.

## Subgroup combinations

The importer's **Group variable(s)** field accepts several variables. With SEX and AGE selected, the groups become `F & 18-30`, `M & 51-65` and so on. A participant missing a label on any chosen variable has no combined group and is excluded. A group variable cannot also be a measurement column. Try it with `examples/kss_groups_example.csv` (simulated data: 24 participants, SEX × AGE, KSS at 10:00–22:00 with Study start 08:00).

## Information popups

Each fit statistic has an (i) button that opens a popup. It gives a plain-language summary, the formula used (rendered with MathJax) and references with DOIs. The popups cover RMSE, MAE, bias (new value box: mean of model − observed), Pearson r, CCC (group), CCC (individual), CCC (per-subject mean), cross-outcome CCC, the calibration search, the group statistical unit and the two simulation settings.

## Group styles in the Results plots

Each outcome keeps its colour and marker family: red circles for KSS, orange triangles for VAS, purple squares for PVT. Within an outcome, each group now has its own shade, marker variant (filled, open, crossed, dotted, inverted) and line dash, and the legend names it. The coding is redundant, so groups stay distinguishable in greyscale and for colour-vision deficiency. "Unvalidated" no longer appears in graph labels. Status texts and tables still state the validation status.

## Simulation settings

- **Output spacing**: the time step of the stored prediction curve, which is plotted and exported. The ODEs are solved with an adaptive solver (deSolve lsoda) that also stops at every sleep/wake transition and observation time. Observations are compared with predictions at their exact times, so fit statistics do not depend on the spacing. A finer spacing gives smoother curves, larger exports and slightly more precise exposure (time-above-threshold) summaries, which are integrated between stored points.
- **Display / comparison: raw or bounded**: raw is the model output p = p_f + q + ξh, which can go below the scale's floor or above its ceiling. Bounded clips it to the scale's range (KSS 1–9, PVT lapses ≥ 0) before plotting and before every fit statistic. Raw shows the model as published and is the better choice for judging or calibrating the fit: bounding hides how far predictions overshoot and creates flat segments, which changes RMSE, r and CCC. Bounded matches what a participant can actually report.

---

# Earlier release notes (1.3.5)

Version 1.3.5 adds **time-in-bed (bedtime-interval) schedule input** from actigraphy or sleep diaries and makes the model's **initial conditions explicit as a baseline time in bed**, defaulting to the baseline used in the 2024 model paper. The model equations, parameters and calculation functions are unchanged from 1.3.4.

## Why time in bed, not total sleep time

The 2024 model (McCauley et al., *Front. Environ. Health* 2024;3:1362755, [doi:10.3389/fenvh.2024.1362755](https://doi.org/10.3389/fenvh.2024.1362755)) was calibrated on laboratory **sleep opportunities**: scheduled lights-out to lights-on intervals, such as "10 h sleep opportunities (22:00–08:00)". The model has only two states, asleep and awake, and treats the whole opportunity as sleep. Time awake in bed is absorbed into the calibrated parameters. Entering total sleep time (TST), or splitting nights at scored wake epochs, therefore departs from the calibration convention and usually predicts more impairment.

## Initial conditions: baseline time in bed

*Parameters → Initial conditions: baseline time in bed*

- The fields are now **Habitual bedtime, lights out** and **Habitual rise time, lights on**. Enter time in bed, not TST.
- The default is now **22:00–08:00 (10 h)**, the baseline of studies Cal1, Cal3 and Val1–Val3 in the 2024 paper (Cal2 used 23:30–07:30). The previous default was 23:00–07:00 (8 h).
- **Reset to paper default (22:00–08:00)** restores it. A line below the fields shows hours in bed and awake per baseline day.
- The app repeats this baseline day until it reaches a stable state, then uses that state as p, u, h and κ at study start. This remains an assumption about pre-study sleep, not a measured individual state.

Changing the baseline changes the predictions. In the paper's Cal1 protocol, the 2024 model predicts a mean KSS of 3.31 between 10:00 and 20:00 on the first study day with a 22:00–08:00 baseline, and 3.78 with 23:00–07:00. Choose the baseline from your participants' actual pre-study time in bed when it is known.

## Bedtime-interval input (actigraphy rest intervals or diaries)

*Schedule → Input mode → Actigraphy / diary bedtime intervals (time in bed)*

Upload a CSV or Excel file with **one row per rest interval**: bedtime (lights out) and rise time (lights on). Typical sources are actigraphy rest-interval exports (for example Actiware `Start Date`/`Start Time`/`End Date`/`End Time` with `Interval Type`, or ActiLife `In Bed Time`/`Out Bed Time`) and sleep diaries. An example file is included: `examples/bedtime_intervals_example.csv`.

1. **Time format**
   - *Local date-time* (most exports): every row gets the UTC offset of the Study start. Turn on **Use dated schedule / actigraphy** and enter the Study start with its offset. Choose the **date order** for non-ISO dates such as `18/10/2026`; day/month order is never guessed. 12-hour clocks with AM/PM are accepted.
   - *ISO date-time with UTC offset*: each row carries its own offset.
   - *Elapsed hours from t = 0*.
2. **Columns** are proposed from the header names and can be changed. Dates and times may be in one column or in separate date and time columns. Excel date and time cells are read without conversion.
3. **Interval type**: if the file has an interval-type column, keep only **REST** rows (pre-selected when present). Sleep-scored intervals would give TST rather than time in bed. Mixing both types produces overlapping intervals, which are rejected.
4. **Per-night audit table**: every interval is listed with its elapsed and clock times, time in bed, and role:
   - *Pre-study (baseline)*: ends at or before t = 0. Not simulated.
   - *Study schedule*: simulated whole as a sleep opportunity.
   - *Study schedule (clipped)*: spans t = 0 or the study end and is cut at that boundary.
   - *After study end (ignored)*.
5. **Use pre-study nights as baseline time in bed** sets the initial-conditions fields to the circular-mean bedtime and rise time of the pre-study nights, rounded to 5 minutes. Circular means handle nights on either side of midnight. The status line also shows the circular SD of bedtimes and rise times, so irregular sleepers are visible.

Validation is strict: a row with a missing bedtime or rise time, a rise time before its bedtime, time in bed over 24 h, or overlapping intervals stops the run and names the file rows. Blank rows are skipped. Runs record the column mapping, filter, format, per-night table and baseline assumption in the exported bundle.

The epoch-by-epoch mode is renamed **Actigraphy epochs (sleep/wake scoring, experimental)**. It is unchanged, and its help text now points to the bedtime-interval mode for calibrated input.

---

# Earlier release notes (1.3.4)

## English KSS labels on the composite graph

The composite index graph now always shows all nine English KSS descriptions on the right axis, including when observation overlays are off. The graph is taller and long labels wrap onto two lines. Horizontal zoom remains available; the vertical scales stay fixed so the descriptors remain aligned.

The labels use the [English nine-level KSS anchors](https://pmc.ncbi.nlm.nih.gov/articles/PMC5511283/). Their positions correspond to `(KSS - 1) / 8`; this is a reference scale and does not validate a conversion of the weighted composite to KSS. The model and index calculations are unchanged.

## Fix for names such as KSS_10 and KSS_10_SD

Under the empty measurement-times box, click **Use column numbers as clock hours**. This is an explicit confirmation that the numeric part represents an hour of day, not an occasion index. It applies to KSS, VAS and PVT. A proposal is shown before you click; existing nonempty/manual values are never replaced.

For the headers shown in the earlier screenshot (`KSS_10` through `KSS_24`, then `KSS_2` through `KSS_8`, then `KSS_10_SD` through `KSS_20_SD`), the recording hours become `10, 12, …, 44`. At an 08:00 study start, the elapsed hours are `2, 4, …, 36`.

`24` is interpreted as midnight (`0`) before unwrapping. Text such as `_SD` is not interpreted as a day marker or excluded automatically: the user must select the appropriate measurement columns and check their recording order. If `_SD` means a statistic rather than a measurement, exclude those columns.

Incomplete or invalid timing produces local validation feedback without the reported errors in the composite and cross-modality panels. Simulation and export remain blocked while an included dataset has invalid times; datasets are not silently omitted from analysis.

## Clock times for KSS, VAS and PVT

Explicit clock labels populate the compact measurement-times box automatically, in **file-column order**. A green note asks you to check the proposed values.

| Names | Proposed hours |
| --- | --- |
| `1h00`, `2h00`, `18h00` | `1, 2, 18` |
| `08:00`, `10:30`, `23:00`, `00:00` | `8, 10.5, 23, 0` |
| `KSS_9u_dag1`, `KSS_21u_dag1`, `KSS_3u_dag2` | `9, 21, 3` |
| `11PM`, `12AM`, `1:30am`, `12PM` | `23, 0, 1.5, 12` |
| `Base7h30`, `Base9h` | `7.5, 9` |
| `T1`, `T2`, `T3` or `VAS_10`, `VAS_12` | No proposal |

If any selected name lacks an unambiguous explicit clock, enter the values in the box. Use decimal hours (`10.5` for 10:30). There must be exactly one finite, nonnegative value per selected measurement column. There is no automatic spacing fallback. Bare numeric suffixes require the explicit one-click confirmation described above; `T1`, `T2` remain uninterpreted.

Typed values and existing/restored time-input values are preserved. Changing study start or requesting another proposal does not overwrite nonempty text. A new dataset permits new proposals; changed column selections refresh untouched proposals, but preserve manual entries for you to correct.

A strict decrease adds 24 hours to that and every later value: `22, 0, 2` becomes `22, 24, 26`. A notification lists the adjusted recording hours. Equal consecutive times are rejected. For known successive days at the same hour, enter explicit hours such as `8, 32`.

Elapsed observation time equals unwrapped recording hours minus the study-start clock. At study start 08:00, `22, 0, 2` maps to elapsed hours `14, 16, 18`. Plots, comparisons, automatic duration suggestions and exports use these mapped times.

The first measurement's day is not inferred: a first time before study start is shown as outside coverage. If it belongs to the next day, enter its hour beyond 24. Day labels alone do not resolve equal times.

## Other corrections and scope

Study-start validation is caught and shown within the app while incomplete or invalid datetimes are being edited. Date-based mode still requires an explicit UTC offset.

Standalone exports now include the agreement-statistic helper and null-default operator used by this file's calculations. This fixes missing dependencies when reproducing an analysis in a fresh R session.

The supplied file's numerical, comparison and calibration functions are preserved, apart from those export changes and replacement of obsolete time-parsing helpers. Existing unvalidated/custom-parameter and composite-index labels remain. This release verifies the requested software changes; it is not a new scientific validation of the supplied file's added calibration or agreement methods.

### Dataset access limitation

macOS denied access to the referenced CSV even after read permission was granted. Regression tests therefore use synthetic data with the KSS headers visible in the earlier screenshot, not the contents of that CSV. The actual file can be checked separately if it is attached in the chat or copied to an accessible workspace folder.

