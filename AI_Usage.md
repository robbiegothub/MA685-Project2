# AI Usage Log: MA685 Project 2

This file records every piece of the project that was made or changed with help from an AI tool. Anyone reading it, including the grader, should be able to see what came from AI, what it is for, and when it changed.

---

## How to add to this log

1. **One row per thing created.** Add a row to the *Created Items* table for each new file, and for each function inside a file. If a file holds several functions, give the file one row and each function its own row.
2. **User** is the team member who ran the AI session. All sessions with Robert Tedesco are logged as **Rob**. Use first names only for other members (e.g. **Raul**).
3. **Status** tracks the item over time:
   - `stub`: a placeholder or TODO only, no working code
   - `draft`: code written but not yet checked against the report
   - `verified`: run and checked by a team member
   - `modified`: AI output edited by hand
   - `removed`: no longer used
   Update the status in place. Don't add a second row for the same item.
4. **Changelog:** add a dated entry (`YYYY-MM-DD`, newest at the top) for every session. Say what was asked, what the AI produced or changed, and anything it got wrong that was corrected. Every *Created Items* row should trace back to a changelog entry.
5. **Tool:** name the AI tool and model (e.g. *Claude Code, Claude Opus 5.5*).
   - **What the AI did:** say exactly what the AI contributed, as opposed to what the item is for. Examples: "Created empty file with header and TODO comments; no code", "Wrote the function", "Copied Project 1 cleaning code into a shared file". Update this cell, with a date, if a later session adds more.
6. **Hand edits:** if you change AI-written code by hand, set its status to `modified` and add a changelog line saying what you changed.
7. **Don't log** pure questions that produced no files or code (e.g. "what does this error mean?"), unless the answer changed the project. In that case, log the change.

---

## Created items

| Date | User | Tool | File | Function / object | What it is (or will be) used for | What the AI did | Status |
|---|---|---|---|---|---|---|---|
| 2026-12-04 | Rob | Claude Code (Opus 5.5) | `HANDOFF.md` | — | Team handoff. Maps the requirements to existing functions, missing functions (M1–M10) and needed changes (C1–C6), plus the repo layout and build order | Wrote the whole document from the requirements PDF, the report outline and `685_MASTER_Doc.R` | draft |
| 2026-12-04 | Rob | Claude Code (Opus 5.5) | `data_prep.R` | `clean` | The 276 complete-case trial patients (rows 1–312). Shared by all main scripts | Copied Rob's Project 1 cleaning code (`multi_nom_main.R`) into a shared file. Added `rownames(clean) = NULL`. Checked that it gives 276 rows | draft |
| 2026-12-04 | Rob | Claude Code (Opus 5.5) | `data_prep.R` | `y_stage` | Q1 class label: Stage 1–4 as a factor | Wrote the line (same as Project 1's `y1`) | draft |
| 2026-12-04 | Rob | Claude Code (Opus 5.5) | `data_prep.R` | `y_cirr` | Q2 binary label: Stage 4 vs. 1–3 (neural network) | Wrote the line (new for Project 2) | draft |
| 2026-12-04 | Rob | Claude Code (Opus 5.5) | `data_prep.R` | `X` | Model matrix of all 13 predictors | Copied Project 1's `XSet3` formula | draft |
| 2026-12-04 | Rob | Claude Code (Opus 5.5) | `data_prep.R` | `X_num` | The 9 numerical predictors (clustering / visualization option) | Wrote the column list and the line (new for Project 2) | draft |
| 2026-12-04 | Rob | Claude Code (Opus 5.5) | `hyper_param.R` | `mystd_split`, `mygridlabels` | Train-statistics standardization with a zero-sd guard; readable grid labels | 2026-12-04: created stub file. Later the same day: wrote both functions (`mystd_split` generalizes Project 1's `std_split`) | draft |
| 2026-12-04 | Rob | Claude Code (Opus 5.5) | `hyper_param.R` | `mytune_seeds`, `mychoose`, `myeval_seeds`, `mytuneplot` | Seed-aggregated tuning and evaluation for every classifier (§4.1–4.5, §5.1–5.2, requirements 3a/3b). HANDOFF M5 | 2026-12-04: created stub file. Later the same day: wrote all four as generalizations of Project 1's `tune_decay`, `eval_multi` and `tau_spread` (any model through a `fitpred` wrapper, 1- or 2-parameter grids, any metric as the target) | draft |
| 2026-12-04 | Rob | Claude Code (Opus 5.5) | `util_metrics.R` | `myconfusion`, `myscores` | Confusion table, accuracy, per-class sensitivity, balanced accuracy for every classifier (§4.5, §5.2, requirement 3b). HANDOFF M6 | 2026-12-04: created stub file. Later the same day: wrote both. `myconfusion` extends Project 1's (which only returned the table) | draft |
| 2026-12-04 | Rob | Claude Code (Opus 5.5) | `plot_style.R` | palettes `pal_stage`, `pal_cirr`, `pal_cluster`, `pal_ramp`, accent colors | Shared colors for every figure: stages cool→hot, clusters qualitative | Copied wesanderson hex codes into base-R vectors (Rob chose wesanderson). Picked which palette colors map to stages, clusters and accents, and swapped in Darjeeling2's deep blue for Stage 1 after the first render showed Stages 1 and 2 were indistinguishable | draft |
| 2026-12-04 | Rob | Claude Code (Opus 5.5) | `plot_style.R` | `myalpha`, `stage_col`, `cluster_col`, `mymetriclabel`, `mytheme`, `mygrid`, `mytitle` | Base-R styling helpers: transparency, per-point colors, axis labels, shared `par()` theme, guide lines, left-aligned titles | Wrote all seven | draft |
| 2026-12-04 | Rob | Claude Code (Opus 5.5) | `plot_style.R` | `mysavefig`, `mygroupplot`, `mygroupstyle`, `pch_stage`/`stage_pch`, `mypanels`, `mylegend_outer`, `myconfplot`, `mydendro`, `myhist_ref` | Report figures: vector-PDF saving at 6.5 in, scatter by stage/cluster (color + shape, rare group on top), shared legends, confusion heatmaps, colored dendrograms with a stage strip, Monte Carlo / bootstrap histograms | Wrote all of them on Rob's request (from the AI's eight suggestions). Also added the `options(ma685.titles = FALSE)` switch to `mytitle` and made `mytheme` merge overrides instead of passing `mar` twice | draft |
| 2026-12-04 | Rob | Claude Code (Opus 5.5) | `hyper_param.R` | `mytuneplot` (restyled) | Same purpose as before | Rewrote the drawing code: shaded ±SD band, wesanderson colors, labeled chosen point, serif theme, extra top margin so labels aren't clipped. Same arguments as before, but default labels now read "Accuracy" etc. | draft |
| 2026-12-04 | Rob | Claude Code (Opus 5.5) | `q1/q2/q3_*_main.R` | `source('plot_style.R')` | Load the shared style in every main script | Added one import line to each | draft |
| 2026-12-04 | Rob | Claude Code (Opus 5.5) | `util_metrics.R` | `myclassweights` | Class weights w_k = (n/(K n_k))^α from the training labels (§3, M7) | Wrote it to Rob's decisions (α tuned in {0, 0.5, 1}; weights from each training split) | draft |
| 2026-12-04 | Rob | Claude Code (Opus 5.5) | `util_metrics.R` | `knn_weighted` | kNN with a class-weighted vote and a choice of tie rule (§4.2, M7/C4) | Wrote it in `util_metrics.R` instead of changing the master `knn_classify` (Rob's decision). Verified that with no weights and `ties = 'first'` it gives identical predictions to `knn_classify` | draft |
| 2026-12-04 | Rob | Claude Code (Opus 5.5) | `classifiers.R` | `fp_knn`, `fp_tree`, `fp_rf`, `fp_svm`, `fp_svm_ovr`, `mypget`, `knn_ties` | One `fitpred` wrapper per Q1 classifier, for `mytune_seeds` / `myeval_seeds` (§4.2–4.4, §5.2) | Created the file on Rob's request. Wrote all wrappers, including class weights per Rob's decisions and random-forest `balance = none / classwt / sampsize`. `fp_svm_ovr` is a new one-vs-rest on matrices, which sidesteps the formula problem in master `mysvm_ovr` (C2) and supports the radial kernel | draft |
| 2026-12-04 | Rob | Claude Code (Opus 5.5) | `util_metrics.R` | `mypurity`, `myrand` (planned) | Cluster-vs-stage agreement (§6.3). HANDOFF M3 | Created TODO comments describing the planned functions. **No code written; functions do not exist yet** | stub |
| 2026-12-04 | Rob | Claude Code (Opus 5.5) | `nn_backprop.R` | `mynn_init`, `mynn_forward`, `mynn_train`, `mynn_predict` (planned) | One-hidden-layer NN with own backprop (§5.1, requirement 2d). HANDOFF M1 | Created the file with a header, the planned model and loss in comments, and TODO comments. **No code written; functions do not exist yet** | stub |
| 2026-12-04 | Rob | Claude Code (Opus 5.5) | `clustering.R` | k-means++ init, `myelbow` (planned) | k-means Phase 1 and elbow plot (§6.1), hierarchical notes (§6.2). HANDOFF M2/C5, M8, C1 | Created the file with a header and TODO comments describing the planned functions. **No code written; functions do not exist yet** | stub |
| 2026-12-04 | Rob | Claude Code (Opus 5.5) | `mc_bs.R` | `myindex_mc` (planned) | Monte Carlo label shuffle (§6.3). HANDOFF M4 | Created the file with a header and TODO comments describing the planned function. **No code written; function does not exist yet** (the M9 part of this file is now built, see the `mybootgap` row) | stub |
| 2026-12-04 | Rob | Claude Code (Opus 5.5) | `mc_bs.R` | `mypatient_correct`, `mygap_acc`, `mygap_bacc`, `mybootgap` | Paired bootstrap CI for the gap between the best Q1 model and the matching Project 1 ridge model (§4.6, bootstrap requirement). HANDOFF M9 | Wrote all four. **Design choice by the AI, for Rob to review:** resample patients (with each model's per-patient share correct over the evaluation splits) instead of pooled test rows, because the pooled rows repeat patients and are not independent | draft |
| 2026-12-04 | Rob | Claude Code (Opus 5.5) | `dim_red.R` | `myembedplot` (planned) | 2-D PCA/Isomap plots colored by stage and by cluster (§6.4). HANDOFF M10, C3 | Created the file with a header and a TODO comment describing the planned function. **No code written; function does not exist yet** | stub |
| 2026-12-04 | Rob | Claude Code (Opus 5.5) | `q1_stage_main.R` | — | Q1 main script for §4 (kNN, tree/RF, SVM, comparison) | 2026-12-04: wrote the `#IMPORTS` block and comment blocks. Later the same day: wrote the whole analysis. That covers the tuning grids (AI's proposal), tune/evaluate loops for 6 classifiers × 2 targets, P1 baselines on the same splits, root-node Gini and first split by hand vs. `rpart`, the RF out-of-bag error and importance vs. LDA, the confusion figures, the bootstrap gap, and the LaTeX tables. Smoke-tested on 3 + 3 seeds; Rob ran the full 500-seed version. Later the same day: extended the kNN grid to k = 41 and the one-vs-one linear SVM grid down to C = 0.001 (both picks had sat at a grid edge); switched random-forest importance from Gini to permutation, with Gini kept only as a printed comparison; moved the out-of-bag legend under the panels; sized the tree figure by tree depth | draft |
| 2026-12-04 | Rob | Claude Code (Opus 5.5) | `plot_style.R` | `mytitle`, `myconfplot`, `myhist_ref` (changed) | Same layout in every confusion panel; bootstrap label that doesn't collide with the interval lines | Added a `stack` argument to `mytitle`, which `myconfplot` now always uses. In `myhist_ref`, added 15% headroom above the bars and put the "observed" label on a white box with 3 decimals | draft |
| 2026-12-04 | Rob | Claude Code (Opus 5.5) | `q1_stage_main.R` | `mycache`, `mysettinglabel`, `myfig_tune`, `fp_svm_rad` | Cache long runs as `.rds`; grid labels in LaTeX; two-panel tuning figure with one shared legend; radial-kernel SVM wrapper | Wrote all four | draft |
| 2026-12-04 | Rob | Claude Code (Opus 5.5) | `q2_cirrhosis_main.R` | — | Q2 main script for §5 (NN, comparison) | Wrote the `#IMPORTS` block and one comment block per report subsection. **No analysis code yet** | stub |
| 2026-12-04 | Rob | Claude Code (Opus 5.5) | `q3_cluster_main.R` | — | Q3 main script for §6 (k-means, hierarchical, agreement, visualization) | Wrote the `#IMPORTS` block and one comment block per report subsection. **No analysis code yet** | stub |
| 2026-12-04 | Rob | Claude Code (Opus 5.5) | `.gitignore` | `Rplots.pdf` entry | Keeps R's automatic plot file out of the repo (it was committed by accident in Project 1) | Added one line | draft |
| 2026-12-04 | Rob | Claude Code (Opus 5.5) | `p1_baseline.R` | `p1_xsets` | Project 1's three predictor sets, for refitting the baselines | Wrote a small wrapper around Project 1's `XSet1–3` formulas | draft |
| 2026-12-04 | Rob | Claude Code (Opus 5.5) | `p1_baseline.R` | `log_reg_general`, `multinom_probs` | Refit the Project 1 ridge multinomial model (§4.5, M9) | Copied from Project 1 `log_reg.R`. Removed its top-level `read.csv`, tidied `multinom_probs` (same math) | draft |
| 2026-12-04 | Rob | Claude Code (Opus 5.5) | `p1_baseline.R` | `std_split`, `fit_pred`, `eval_multi`, `tune_decay` | Reproduce the Project 1 ridge baseline on seeds 1–500 / 1001–1500 (§4.5) | Copied from Project 1 `hyper_param.R`. Removed the `aug` branch, which called the undefined `noisy_boot`. Swapped `mysplit` for `mypartition` (same rows). Added a `plot` argument to `tune_decay` | draft |
| 2026-12-04 | Rob | Claude Code (Opus 5.5) | `p1_baseline.R` | `mylda_p1` | Project 1's LDA, needed by `lda_fit` | Copied Project 1's `mylda` and renamed it, because Project 2's `mylda` has a different signature and output. Default `plot` changed to `FALSE` | draft |
| 2026-12-04 | Rob | Claude Code (Opus 5.5) | `p1_baseline.R` | `lda_fit`, `lda_pred`, `lda_eval`, `lda_imp` | Project 1 LDA baseline (§4.5) and LDA variable ranking vs. RF importance (§4.3) | Copied from Project 1 `multi_nom_main.R`. `lda_fit` now calls `mylda_p1`. `lda_eval` uses `mypartition` instead of its own `set.seed`/`sample` (same rows) | draft |
| 2026-12-04 | Rob | Claude Code (Opus 5.5) | `p1_baseline.R` | `lda_groups` | Groups EdemaS/EdemaY into one predictor for `lda_imp` | Wrapped Project 1's one-line `grp3` expression in a function | draft |
| 2026-12-04 | Rob | Claude Code (Opus 5.5) | `p1_baseline.R` | `fp_ridge`, `fp_lda`; header | Project 1 ridge and LDA as `fitpred` wrappers, so they are scored on the same evaluation splits as the Q1 models and keep per-seed predictions for M9 (§4.6) | Wrote both wrappers. Verified on seeds 1001–1500: ridge λ = 10 gives P1 Table 23 exactly (0.505 / 0.373 / Stage 4 0.682), LDA with 2 discriminants gives P1 Table 25 (0.487 / 0.361). Rewrote the header: the published model is λ = 10, not 31.62 | draft |
| 2026-12-04 | Rob | Claude Code (Opus 5.5) | `classifiers.R` | `myrf_fit` | The random-forest fit behind `fp_rf`, reused for the out-of-bag and importance figures | Moved the fitting code out of `fp_rf` into its own function, with an `importance` argument; `fp_rf` gives the same predictions as before | draft |
| 2026-12-04 | Rob | Claude Code (Opus 5.5) | `hyper_param.R` | `mytexrow`, `mypicklabel`; `mytuneplot` (extended) | LaTeX "mean (SD)" table rows from `myeval_seeds`; chosen-setting label placed inside the plot; tuning plots for grids with 3 columns | Wrote `mytexrow` and `mypicklabel`. Changed `mytuneplot` to draw one line per combination of all non-x grid columns, to accept `legend_pos = 'none'`, and to use short labels | draft |
| 2026-12-04 | Rob | Claude Code (Opus 5.5) | `plot_style.R` | `myshortlabel`; `mytitle` (changed) | Short grid labels for small panels (α, γ, C); titles that don't overlap in narrow panels | Wrote `myshortlabel`. Changed `mytitle` to put the note under the title when the two would overlap | draft |
| 2026-12-04 | Rob | Claude Code (Opus 5.5) | `AI_Usage.md` | — | This log | Wrote the guide, table and changelog. Added the "What the AI did" column on Rob's request | draft |

---

## Changelog

### 2026-12-04, Q1 fixes after the full run (Rob, Claude Code, Claude Opus 5.5)

- **Asked:** make the fixes suggested after the full 500-seed run.
- **Changed in `q1_stage_main.R`:**
  - Grids: kNN now runs k = 1, 3, …, 41 (the balanced-accuracy pick was k = 25, the grid edge). The one-vs-one linear SVM now starts at C = 10^-3 (the accuracy pick was C = 0.01, the grid edge). One-vs-rest keeps C ≥ 0.01, because both of its picks were inside the grid.
  - Random-forest importance is now by permutation. The accuracy-tuned forest is scored by its drop in out-of-bag accuracy, the balanced-accuracy-tuned forest by its drop in balanced accuracy. Values are in percentage points. Gini importance is printed only for comparison.
  - Out-of-bag figure: one legend under both panels. Tree figure: height follows the tree's depth, and the leaf counts are no longer clipped.
- **Changed in `plot_style.R`:** a `stack` argument for `mytitle` (used by `myconfplot`), and the `myhist_ref` label layout.
- **Verified:** smoke run on 3 + 3 seeds, with every changed figure checked. Then a full run; only kNN and linear-SVM tuning were new, the rest came from the cache.

### 2026-12-04, Q1 session (Rob, Claude Code, Claude Opus 5.5)

- **Asked:** how to format Q1 from the Project 1 report (`proj2_ma685 (Copy).pdf`), what was missing, then "fill it in".
- **Found:** Project 1's Stage 4 sensitivity 0.682 is Table 23's ridge model at λ = 10. Project 1's `tune_decay` grid stopped at 10, although the report text says 10^2.5. Our earlier re-tune (grid to 10^2.5) picked 31.62. `p1_baseline.R` and HANDOFF §6 now name the published λ = 10 row as the baseline.
- **Wrote:**
  - The full `q1_stage_main.R`.
  - `fp_ridge`/`fp_lda` (`p1_baseline.R`) and `myrf_fit` (`classifiers.R`).
  - `mytexrow`/`mypicklabel` (`hyper_param.R`), and `myshortlabel` (`plot_style.R`).
  - M9 in `mc_bs.R`.
- **Grids** (the AI's proposal; Rob to confirm):
  - kNN: k = 1, 3, …, 25 × α.
  - Tree: cp ∈ {0, 0.002, 0.005, 0.01, 0.02, 0.05, 0.1} × α.
  - RF: mtry ∈ {1, 2, 3, 4, 6, 8, 10, 14} × (none, classwt α = 0.5 / 1, sampsize).
  - SVM linear (one-vs-one and one-vs-rest): C = 10^(−2…2) in steps of 0.5 × α.
  - SVM radial (one-vs-one): C = 10^(−1…2) × γ ∈ {0.01, 0.03, 0.1} × α.
- **Changed shared helpers:**
  - `mytuneplot` handles 3-column grids and can skip its legend.
  - `mytitle` stacks the note under the title in narrow panels.
- **Verified:** smoke run on 3 + 3 seeds, end to end, with every figure checked visually. `fp_ridge` and `fp_lda` reproduce P1 Tables 23 and 25 on all 500 evaluation seeds. LDA importance has the same ranking as P1 Table 24; values are within about 0.02, closest with all 3 discriminants.
- **Fixed during testing:**
  - Titles and notes overlapped in the 2 × 4 confusion panels.
  - The chosen-setting labels ran past the plot edge.
  - Legends covered the curves (now one shared legend under both panels).
- **Not done:** the full 500-seed run (about 40 minutes).

### 2026-12-04, later session (Rob, Claude Code, Claude Opus 5.5)

- **Built M5 and M6** as generalizations of the Project 1 code in `p1_baseline.R`:
  - `util_metrics.R`: `myconfusion`, `myscores`
  - `hyper_param.R`: `mystd_split`, `mygridlabels`, `mytune_seeds`, `mychoose`, `myeval_seeds`, `mytuneplot`
  - Any model plugs in through a `fitpred(Xtr, ytr, Xte, p)` wrapper.
- **Verified:**
  - **Against Project 1:** with a ridge-multinomial `fitpred`, `mytune_seeds` gives mean accuracy and balanced-accuracy curves identical to Project 1's `tune_decay` (500 seeds, 12 lambdas). It picks the same lambdas (31.62 by accuracy, 0.001 by balanced accuracy). `myeval_seeds` reproduces `eval_multi` exactly: acc 0.505, bacc 0.372, Stage 1 sensitivity 0.
  - **`myconfusion`:** checked on a hand-worked example, and confirmed it stops on a label outside the class levels.
  - **Smoke tests:** kNN over 50 seeds took 6 s. A two-parameter grid also ran. Plots were checked visually.
- **Fixed:** the `mytuneplot` legend overlapped the ±SD line. Added a `legend_pos` argument and a white legend background.
- **Decision (Rob's, not the AI's):** every model is reported twice, once tuned on accuracy and once on balanced accuracy, for different purposes. The AI recorded it in `HANDOFF.md` §6 (new "Team decisions" section) and in the `hyper_param.R` header example. No function code changed.
- **Plot styling (Rob's request: wesanderson colors).**
  - The AI first assumed the package rule banned wesanderson and copied the palette hex codes into a new `plot_style.R` instead of calling `library(wesanderson)`.
  - Rob then said the team has permission to use wesanderson for plots. The hex codes were kept, because they're identical to the package's and the code then runs without the package installed. Comments in `plot_style.R` and `HANDOFF.md` were corrected.
  - The package should be cited in the bibliography for the colors.
  - `mytuneplot` was restyled to use it.
  - Rendered test figures and fixed two problems: the Stage 1 and 2 blues were too similar, and the chosen-value label was clipped at the top edge.
- **Plot helpers (Rob approved the AI's eight suggestions).**
  - Added nine helpers to `plot_style.R` (see table) plus a global switch to hide titles.
  - **Checked:** rendered a test sheet with real data (PCA, Isomap at k = 6/10/15, Ward and DIANA dendrograms, Project 1 ridge confusion matrix over 30 splits, a purity shuffle null, a bootstrap). Confirmed `mygroupplot` leaves the random-number state alone, dendrogram box colors match the `cutree` numbers, and `mysavefig` writes a vector PDF with titles hidden.
  - **Avoided problems:** a first draft of `mygroupplot` used `sample()` to break ties in drawing order, which would have silently changed later seeded results. It was removed before testing.
- **M7 class weights + `classifiers.R` (Rob's decisions: α tuned in {0, 0.5, 1}, weights from each training split, random-forest balance options as a grid option, `knn_weighted` in `util_metrics.R`, wrappers in a new `classifiers.R`).**
  - **Verified:** `knn_weighted` with no weights and `ties = 'first'` gives identical predictions to `knn_classify` (20 splits × 6 values of k). Every wrapper ran in a 3-split smoke test, including the radial SVM and one-vs-rest.
  - **Tie measurements (50 splits):** unweighted kNN votes are tied for 8–22% of test patients when k ≥ 3, and the two tie rules disagree for 4–12% of patients. With α = 0.5 or 1, ties drop below 1%.
  - **Decision 3 (Rob):** the tie rule is `'nearest'`. The AI changed `knn_ties` in `classifiers.R` and recorded it in `HANDOFF.md` §6.
  - **Decision 6 (Rob):** no weighted loss for the Q2 neural network; tune the cutoff τ instead. The AI recorded it in `HANDOFF.md` (§6 and the M1 plan) and in the `nn_backprop.R` header. M1 must fit once per (H, λ, split) and reuse the fit for every τ. No function code written yet.
  - **AI test-script bug:** the AI named a test helper `t`, which hid R's `t()` and crashed the test. Fixed in the test script only; no project code involved.
- **Environment note:** randomForest is installed under R 4.6.2 only, and e1071 under R 4.5 only. Tests loaded e1071 from the 4.5 library. Rob should install e1071 under 4.6. Tests from now on use 4.6.2. Earlier tests used 4.5.2.

### 2026-12-04 (Rob, Claude Code, Claude Opus 5.5)

- **Requirement gap analysis.** Compared `ProjectOutine.pdf` and the draft report outline (`MA685_Project_2.pdf`) against `685_MASTER_Doc.R`. Found:
  - **Missing:** neural network with own backprop, k-means++, purity/Rand index, Monte Carlo label shuffle, seed-aggregated tuning, confusion metrics and balanced accuracy, class weights, elbow curve, bootstrap accuracy-gap statistic, embedding plot helper.
  - **Needs changes:** `myagglom` (no Ward linkage, no dendrogram), `mysvm_ovr` (linear kernel only), and t-SNE must be swapped for Isomap.
  - No code was changed in `685_MASTER_Doc.R`.
- **Correction.** The AI first claimed `mysvm_ovr` leaks the Stage label through `update(form, Y2 ~ .)`. It then tested this in R 4.5.2 and found the claim was wrong:
  - With `form = Stage ~ .` the function stops with an error.
  - With an explicit predictor formula it works correctly.
  - `HANDOFF.md` (item C2) gives the corrected version.
- **Created `HANDOFF.md`.** It lists what we have, what's missing, the changes needed and why, a requirement checklist, and a build order.
- **Repo structure.** Reviewed the `robbiegothub/MA685-Project1` layout (flat root: a function library, topic helper modules, one main script per question, figure PDFs). Proposed the same pattern for Project 2, with one shared `data_prep.R`.
- **Created the skeleton:**
  - `data_prep.R`: working. Checked that it gives 276 rows with Stage counts 12/59/111/94.
  - Six helper files, stubs only: `hyper_param.R`, `util_metrics.R`, `nn_backprop.R`, `clustering.R`, `mc_bs.R`, `dim_red.R`.
  - Three main scripts, stubs only: `q1_stage_main.R`, `q2_cirrhosis_main.R`, `q3_cluster_main.R`.
- **Edited files:** added `Rplots.pdf` to `.gitignore`, and added a "Repo layout" section to `HANDOFF.md`.
- **Checked:**
  - `q3_cluster_main.R` sources cleanly.
  - `q1_stage_main.R` and `q2_cirrhosis_main.R` stop at `library(randomForest)` because the package isn't installed on Rob's machine. With that line removed, both scripts run.
- **Project 1 code review.** Listed every function in the Project 1 repo and checked which ones Project 2 lacks. Most of the missing ones (logistic optimization, AIC/BIC, subset selection, VIF) aren't needed. Checked that Project 2's `mypartition` gives the same training rows as Project 1's `mysplit` on seeds 1–500 and 1001–1500.
- **Created `p1_baseline.R`.** Ported the Project 1 ridge multinomial and LDA code (see table). Two problems in the Project 1 code were worked around:
  - `fit_pred` called `noisy_boot`, which is not defined anywhere in the Project 1 repo.
  - Project 1's `mylda` clashes by name with Project 2's.
- **Verified `p1_baseline.R`:**
  - `eval_multi` and `lda_eval` give identical results to the original Project 1 code (20 seeds).
  - The full rerun reproduces the Project 1 headline accuracy of **0.505** (XSet3, decay 31.62 tuned on accuracy, Stage 1 recall 0).
  - The Project 1 Stage 4 sensitivity of 0.682 did **not** appear exactly in these runs. The closest values were LDA with 1 discriminant (0.680) and the ridge model above (0.705). Rob should check the Project 1 report for which model it came from.
- **Reviewed three old class scripts** (`ICA.R`, `quiz.R`, `knn.R` in Rob's R-Folder). Nothing needed: each is covered by more general master-file functions. No files changed.
- **Created `AI_Usage.md`** (this file). At Rob's request, added a "What the AI did" column so stub files aren't read as finished AI-written work.
