# MA685 Project 2: Function Handoff

**Purpose:** a map from the Project 2 requirements (`ProjectOutine.pdf`) and our report outline (`MA685_Project_2.pdf`) to the R code in `685_MASTER_Doc.R`. It covers:

1. what we already have and where each function goes in the report
2. what is missing and where it would be used
3. what has to change in existing functions, and why

**Report deadline:** Wed 12/16/26, 11:59pm on UL. The optional printed draft is due in class Wed 12/9/26.

**Data:** `cirrhosis.csv`, the 276 complete-case trial patients. The class label is `Stage` (1–4). Q2 uses a binary label: Stage 4 vs. Stages 1–3.

> **Appendix rule:** the requirements forbid "black-box" sourcing. Every function we call in the report must be printed in the Code Appendix (§8.4 Helper Functions). Copy in only the functions we actually use, not the whole master file. The `source('685.Func.R')` line at the top of the master file must not appear in the report.
>
> **Allowed packages** (used in lecture): `rpart`, `randomForest`, `e1071` (`svm`, `tune`), `cluster` (`diana`), `stats` (`kmeans`, `hclust`). Nothing else. In particular, t-SNE (`Rtsne`) is not allowed.

---

## 0. Repo layout (mirrors Project 1)

Every file sits in the repo root, as in `MA685-Project1`. Main scripts start with an `#IMPORTS` block that sources the helper files, then work through the report sections in order.

| File | Role | Holds (HANDOFF items) | Report section |
|---|---|---|---|
| `685_MASTER_Doc.R` | Course function library (Project 1's `ma685_functions.R`) | Existing functions (Section 1 below) | Appendix §8.4 (only the functions we use) |
| `data_prep.R` | **Only** file that reads `cirrhosis.csv`. Builds `clean`, `y_stage`, `y_cirr`, `X`, `X_num` | – | §3 Data |
| `hyper_param.R` | Seed-aggregated tuning | M5 | §4.1 |
| `util_metrics.R` | Confusion metrics, class weights, purity/Rand | M6, M7, M3 | §3, §4.5, §5.2, §6.3 |
| `nn_backprop.R` | Neural network with own backprop | M1 | §5.1 |
| `clustering.R` | k-means++, elbow, hierarchical notes | M2/C5, M8, C1 | §6.1–6.2 |
| `mc_bs.R` | Monte Carlo label shuffle, bootstrap gap | M4, M9 (built) | §6.3, §4.6 |
| `dim_red.R` | 2-D embedding plots | M10, C3 | §6.4 |
| `plot_style.R` | Shared wesanderson colors (hex codes typed in, so the package isn't required to run) and base-R styling helpers | – | every figure; cite wesanderson in References |
| `classifiers.R` | One `fitpred` wrapper per classifier (`fp_knn`, `fp_tree`, `fp_rf`, `fp_svm`, `fp_svm_ovr`) for `mytune_seeds` / `myeval_seeds` | M7 (weights wired in), C2 (resolved by `fp_svm_ovr`) | §4.2–4.4, §5.2 |
| `p1_baseline.R` | Project 1 ridge multinomial and LDA models, ported so they run on the same splits; `fp_ridge` / `fp_lda` wrap them for `myeval_seeds` | M9 input; §4.6 baselines | §4.4, §4.6, §5.2 |
| `q1_stage_main.R` | Q1 analysis, complete: grids, tuning, evaluation, P1 baselines, figures, LaTeX tables, bootstrap gap | uses all of the above | §4 |
| `q2_cirrhosis_main.R` | Q2 analysis | | §5 |
| `q3_cluster_main.R` | Q3 analysis | | §6 |

Figures are saved to the root with `pdf('name.pdf'); …; dev.off()`, as in Project 1. `Rplots.pdf` is git-ignored.

**Running Q1 (`q1_stage_main.R`).**
- **Run time:** the first full run takes about 40 minutes; random forest is roughly half of that.
- **Cache:** every tuning and evaluation result is saved in `cache/q1_*.rds`, so later runs only redraw figures and tables. Commit `cache/` if Raul should not have to rerun it.
- **Changing a grid:** if a grid's *values* change but not its size, delete that model's cache file.
- **Grids** (after the first full run): kNN k = 1…41; linear one-vs-one SVM C = 10^-3…10^2, one-vs-rest C = 10^-2…10^2; random-forest importance is by permutation. The old cache files `q1_tune_knn_39x500.rds` and `q1_tune_svm_27x500.rds` are no longer read and can be deleted.
- **Outputs:** `q1_*.pdf` figures and `q1_tables.tex` (booktabs), both in the root.
- **Quick test:** `options(q1.tune = 1:3, q1.eval = 1001:1003, q1.cache = 'cache_test', q1.out = 'test_out')`.

**Q1 report layout:** follows Project 1 §5's structure. Older §4.x references in this file use the previous numbering (§4.1 tuning, §4.5 comparison).

| § | Content |
|---|---|
| 4.1 | Class balance and weights (cite the P1 Gini Monte Carlo/bootstrap) |
| 4.2 | Tuning method |
| 4.3 | kNN |
| 4.4 | Tree and random forest (Gini by hand, OOB, importance vs. LDA) |
| 4.5 | SVM (one-vs-one linear and radial, one-vs-rest linear) |
| 4.6 | Comparison table in the style of P1 Table 23, confusion matrices, bootstrap gap |

Departures from Project 1:
- Cleaning lives in one file (`data_prep.R`) instead of being pasted into each main script.
- Helper files do not call `read.csv` (Project 1's `log_reg.R` did), so sourcing them has no side effects.

---

## 1. What we already have (keep and use)

Line numbers refer to `685_MASTER_Doc.R`.

### Shared tools (used in every section)

| Function | Line | What it does | Where we use it |
|---|---|---|---|
| `mypartition(n, ptrain, seed)` | 517 | Random 65/35 train/test split for one seed | §4.1 tuning method. Called once per seed inside the seed-aggregation loop (see missing item M5). |
| `mystdsplit(Xtr, Xte)` | 846 | Z-scores train **and** test with the *training* mean and SD | Before kNN (§4.2), SVM (§4.4), NN (§5.1) and any distance-based method. Avoids test-set leakage. |
| `myaccuracy(pred, truth)` | 542 | Proportion correct | Every classifier. It is only one of the metrics we need (see M6). |
| `myclassify(P, levels)` | 541 | Picks the arg-max class from a probability matrix | Turning NN or RF probabilities into labels |
| `mylogistic(x)` | 501 | Sigmoid 1/(1+e^-x) | **Reuse as the NN activation** (M1). Its derivative is `s*(1-s)`. |
| `myboot(x, statfun, ...)` | 602 | Percentile bootstrap CI that resamples rows | §4.5 bootstrap CI for the accuracy gap. **Meets the bootstrapping requirement.** Needs a `statfun` (M9). |

### Q1: Predicting Histologic Stage (§4)

| Function | Line | Where it goes |
|---|---|---|
| `knn_classify(Ztr, Ytr, Zte, k)` | 860 | §4.2 kNN with plain majority vote, Euclidean distance on z-scored predictors. Tune `k ∈ {1,3,…,25}`. |
| `gini(Y)` / `impure(Y)` | 893 / 620 | §4.3 shows the Gini impurity equation and computes the root-node impurity by hand. This links the LaTeX to the numbers. |
| `gain`, `best_split` | 897 / 902 | §4.3 (optional) computes the first split by hand and checks it against `rpart`'s root split |
| `myentropy(Y)` | 913 | §4.3 entropy alternative, if we want to compare it with Gini |
| `rpart(..., method='class')` | built-in | §4.3 decision tree. Tune `cp` (or `maxdepth`). |
| `randomForest(...)` | built-in | §4.3 random forest. Tune `mtry`. Use `plot(rf)` for the OOB error vs. `ntree` plot. Use `importance(rf)` / `varImpPlot` for variable importance. Imbalance options: `classwt=` or `strata=`/`sampsize=`. |
| `mylda(X, class)` | 681 | §4.3 recomputes the Project 1 LDA ranking so we can compare it with RF importance |
| `svm(...)`, `tune(...)` | built-in (e1071) | §4.4 one-vs-one SVM (the default in `svm()`). Tune `cost ∈ {10^-2,…,10^2}` (and `gamma` for the radial kernel). |
| `mysvmcoef(fit, data, yname, pos)` | 930 | §4.4 (linear kernel) hyperplane coefficients and margin width for discussion |
| `myovo_votes(dv)` | 944 | §4.4 shows how OvO voting picks a class for one patient |
| `mysvm_ovr(form, train, test, yname, lv, cost)` | 958 | §4.4 one-vs-rest with 4 binary SVMs fit by hand. **Needs changes (C2).** |

### Q2: Flagging Cirrhosis (§5)

Nothing usable yet. The neural network must be written from scratch (M1). `mylogistic`, `mystdsplit` and `mypartition` are the only pieces we can reuse.

### Q3: Do natural patient groups match the Ludwig stages? (§6)

| Function | Line | Where it goes |
|---|---|---|
| `myinit(X, k, method, seed)` | 996 | §6.1 Phase 1. It currently has `bbox`, `forgy` and `rp`, **not k-means++** (M2). |
| `mynearest`, `lloyd(X, C)` | 1019 / 1031 | §6.1 Phase 2 (Lloyd). |
| `macqueen(X, C)` | 1020 | §6.1 alternative Phase 2 (optional comparison) |
| `mykmeans(X, k, init, method, seed)` | 1049 | §6.1 runs one Phase 1 + Phase 2 combination. Compare its SSCT and labels with `kmeans(X, k, nstart=50)`. |
| `ssct(X, lab)` | 980 | §6.1 within-cluster SS, the y-axis of the elbow plot (M8) |
| `myagglom(X, k, linkage)` | 1070 | §6.2 own agglomerative clustering, as a cross-check against `hclust`. **See C1.** |
| `hclust(dist(Z), method)` + `plot()` / `cutree()` | built-in | §6.2 agglomerative **dendrogram** and cut |
| `mydivisive(X, k)` | 1098 | §6.2 own DIANA, as a cross-check against `cluster::diana` |
| `cluster::diana(Z)` + `plot(as.hclust(...))` | built-in | §6.2 divisive **dendrogram** and cut |
| `mypca(X, tau, dr, plot)` | 659 | §6.4 PCA. Its first 2 PCs give the 2-D scatter. `plot=TRUE` draws a scree plot. |
| `mygeodesic`, `mycmds`, `myisomap(X, k, dr)` | 1187 / 1205 / 1219 | §6.4 **Isomap** is our non-linear method (replaces t-SNE, see C3) |
| `mysmallestk(X, kmax)` | 1224 | §6.4 smallest connected neighbourhood size. Start the Isomap `k` grid there. |
| `mylleweights`, `mylle(X, k, dr)` | 1237 / 1265 | §6.4 optional second non-linear method (LLE) |

### Functions in the master file we do NOT need for Project 2

Leave these **out** of the appendix:

`mysummary`, `mytotvar`, `myfwer`, `myelementci`, `mymaha*`, `whiten`, `rsphere`, `myppkl*`, `myonesample`, `myvartest`, `mybartlett`, `mybox`, `mytwosample_*`, `myscatter` (unless `mylda` is used, because `mylda` calls it), `mymvtests`, `mymanova`, `myvec`/`myunvec`, `mymmlr`, `mylogit`, `myrmse`, `mysoftmax`, `myallmodels`, `mymodeltable`, `mytautune`, `mygini_mc`, `mynewton`, `mysecant`, `mystdreg`, `myridge*`, `mypenfit`, `myfvals`, `mypcr`, `mywls`, `knn_regress`, `kurt`, `myicawhiten`, `myfastica`.

---

## 2. What is missing (needs to be written)

Ordered by size and priority.

### M1. Neural network with our own backpropagation (largest item)
- **Where:** §5.1 (Q2: Stage 4 vs. 1–3). Required by item 2d.
- **Why:** the requirements say "coded in base R with your own backpropagation". We have nothing for it.
- **What to write:**
  - `mynn_init(p, H, seed)`: random weights W1 (p×H), b1, W2 (H×1), b2
  - `mynn_forward(X, net)`: hidden layer `A = mylogistic(X W1 + b1)`, output `yhat = mylogistic(A W2 + b2)`
  - `mynn_train(X, y, H, lambda, eta, epochs, seed)`: cross-entropy loss plus weight decay (λ/2)·(‖W1‖² + ‖W2‖²), backprop gradients, gradient descent
  - `mynn_predict(net, X, tau = 0.5)`: 0/1 class
  - `fp_nn` (in `classifiers.R`): the `fitpred` wrapper. It caches the last fit so every τ for the same (H, λ, split) reuses one trained network
- **Tuning:** H ∈ {1,…,10}, λ on a log grid (e.g. 10^-4 … 10^0), and the cutoff τ (team decision 2026-12-04: no weighted loss, see §6), aggregated over seeds (M5). Reported twice, as everywhere: accuracy-tuned and balanced-accuracy-tuned. Stage 4 sensitivity (`sens_4`) is available as an extra tuning target.
- **LaTeX:** the loss with weight decay is one of our displayed equations.

### M2. k-means++ initialization
- **Where:** §6.1 Phase 1.
- **Why:** our outline says "Own Phase 1 (k-means++)", but `myinit` only has bbox, Forgy and random partition.
- **What to write:** add `method = 'kpp'` to `myinit`. Pick the first centroid uniformly at random. Pick each next centroid with probability ∝ D(x)², the squared distance to the nearest chosen centroid.
- **Alternative:** change the outline to Forgy, which already exists. k-means++ is the stronger choice and only about 10 lines.

### M3. Purity and Rand index
- **Where:** §6.3 compares clusters with Stage. Required by item 4c ("purity or Rand index (presented in LaTeX)").
- **What to write:**
  - `mypurity(cl, y)`: (1/n)·Σ_clusters max_class n_ij, computed from `table(cl, y)`
  - `myrand(cl, y)`: (agreements over all pairs) / C(n,2). Optionally also the adjusted Rand index.
- **Used on:** k-means, agglomerative and DIANA labels vs. Stage.

### M4. Monte Carlo label-shuffle test (plot ready: `myhist_ref(null, obs =, crit =)` in `plot_style.R`)
- **Where:** §6.3. **Meets the Monte Carlo simulation requirement.**
- **Why:** a purity or Rand value means nothing without a baseline. Shuffling Stage gives what the index looks like when clusters and stage are unrelated.
- **What to write:** `myindex_mc(cl, y, indexfun, nmc = 5000, seed)` repeatedly computes `indexfun(cl, sample(y))`. It returns the null distribution, the 95th percentile and a p-value, in the same style as `mygini_mc`. Plot it with `hist()` and mark the observed value with `abline(v=)` (this also counts as a base-R graphic).

### M5. Tuning over many seeds ✅ built 2026-12-04 (`hyper_param.R`: `mytune_seeds`, `mychoose`, `myeval_seeds`, `mytuneplot`; reproduces Project 1's ridge results exactly)
- **Where:** §4.1 and every classifier in §4.2–4.4 and §5.1. Required by item 3a ("justified over more than one random testing/training partition … discussion of how much the partition affects the result").
- **Why:** `mypartition` makes one split. We need a loop that tunes on seeds 1–500, picks the value, then evaluates on seeds 1001–1500, as in Project 1.
- **What to write:** `mytune_seeds(X, y, grid, fitpred, seeds, metric)`. `fitpred(Xtr, ytr, Xte, param)` returns predictions for the test rows. The function returns a seeds × grid matrix of scores, the mean and SD per grid value, the best value per seed, and the SD of the chosen value. Write it once and pass each model in as a small `fitpred` wrapper.
- **Report:** show the mean ± SD curve over the grid, which counts as a base-R graphic. Also report how often each value was chosen across seeds.

### M6. Confusion-matrix metrics ✅ built 2026-12-04 (`util_metrics.R`: `myconfusion`, `myscores`)
- **Where:** §4.5 comparison table and §5.2. Required by item 3b ("accuracy and a confusion matrix … for every classifier").
- **What to write:** `myconfusion(pred, truth, levels)` returns:
  - the confusion table (`table(factor(pred, levels), factor(truth, levels))`)
  - accuracy
  - per-class sensitivity (recall)
  - balanced accuracy (mean of the sensitivities)
- **Why balanced accuracy:** the Project 1 model never predicted Stage 1 (n = 12), and plain accuracy hides that.

### M7. Class weights and weighted-vote kNN ✅ built 2026-12-04 (`myclassweights`, `knn_weighted` in `util_metrics.R`; wired into every wrapper in `classifiers.R`. Tie rule and Q2 weighting still open, see §6)
- **Where:** §3 (class counts and w_k), §4.2 (weighted kNN option), §4.3 (`classwt` for RF), §4.4 (`class.weights` for `svm`).
- **What to write:**
  - `myclassweights(y)`: w_k = n / (K·n_k)
  - Add `w = NULL` to `knn_classify` so each neighbour's vote counts w_{y}
- **Why:** this is our imbalance fix and part of the Project 2 "can the test be improved" storyline.

### M8. Elbow curve for k-means
- **Where:** §6.1. Required by item 4a ("number of clusters must be justified").
- **What to write:** `myelbow(X, kmax, init, seed)` runs `mykmeans` for k = 1..kmax, returns SSCT, and draws `plot(1:kmax, ss, type='b')`. The plot is a base-R graphic.
- G-means is optional. The elbow rule alone meets the requirement.

### M9. Paired bootstrap of the accuracy gap ✅ built 2026-12-04 (`mc_bs.R`: `mypatient_correct`, `mygap_acc`, `mygap_bacc`, `mybootgap`; figure `q1_bootgap.pdf`)
- **As built:**
  - **What is resampled:** patients, not pooled test rows. Each patient appears in about 35% of the 500 evaluation test sets, so pooled rows are not independent and would give too narrow an interval.
  - **Per-patient score:** for each model, the share of the patient's test appearances it got right.
  - **Resampling:** `myboot` draws the 276 patients with replacement (B = 10,000). Both models' scores stay on the same row, so the gap is paired.
  - **Models compared:** the best Project 2 model for each target, picked by its *tuning* mean so the evaluation seeds are not used to choose it, against the matching Project 1 ridge model.
  - **Status:** this design was the AI's choice; Rob should review it.
- **Where:** §4.6, "Bootstrap CI for the accuracy gap between the best model and Project 1".
- **What to write:** no new core function. Write a `statfun` for `myboot`:
  `function(d) mean(d$pred_new == d$truth) - mean(d$pred_old == d$truth)`
  on a data frame of test-set rows. **Both models must be scored on the same test rows.**
- **Note:** to get `pred_old`, we must refit the Project 1 ridge/LDA model on the same split.

### M10. Embedding plot helper (small) ✅ covered 2026-12-04 by `plot_style.R`: `mygroupplot` (stage or cluster coloring) + `mypanels` / `mylegend_outer` for the 2 × 3 grid. `dim_red.R` only needs the loop over k values.
- **Where:** §6.4. Item 5 requires a 2-D plot colored by stage **and** by cluster, with the tuning parameter tried at more than one value.
- **What to write:** `myembedplot(Y2, col_by, main)` is a base-R `plot` + `legend` wrapper. Use `par(mfrow=c(2,3))` for Isomap at k = k_min, k_min+5 and k_min+10, colored by stage and by cluster.

---

## 3. Changes to existing functions (and why)

### C1. `myagglom`: no Ward linkage, no dendrogram, slow
- **Problem:**
  - It only supports single, complete and average linkage. Our outline says "Ward or complete".
  - It returns merge heights but no merge matrix, so it cannot draw a dendrogram.
  - Its O(n³) loop with submatrix extraction will be slow at n = 276.
- **Change:** draw the dendrogram and cut the tree with `hclust(dist(Z), method = 'complete')` (or `'ward.D2'`). Use `myagglom(..., linkage = 'complete')` only as a **cross-check**: its labels at the chosen k should match `cutree(hclust(...), k)` up to relabelling. If we choose Ward, either add a Ward option to `myagglom` (Lance–Williams update) or say in the report that Ward is from `hclust` only.

### C2. `mysvm_ovr`: linear kernel only, and fails with `Stage ~ .` ✅ resolved 2026-12-04: `fp_svm_ovr` in `classifiers.R` works on matrices (no formula) and takes `kernel` / `gamma`; the master `mysvm_ovr` is left as is and not used
- **Problem 1:** the kernel is hardcoded to `'linear'`. Our outline offers a radial kernel option (C and γ).
  - **Change:** add `kernel = 'linear'` and `gamma = NULL` arguments and pass them through to `svm()`.
- **Problem 2:** the function rebuilds the formula with `update(form, Y2 ~ .)`. I tested this in R 4.5.2. With `form = Stage ~ .` it **errors** ("'.' in formula and no 'data' argument"). With an explicit formula (`Stage ~ Bilirubin + Albumin + …`) it works and gives `Y2 ~ Bilirubin + Albumin + …`.
  - **Change:** either always pass an explicit predictor formula, or rewrite the function to build the formula from a predictor-name vector (`reformulate(xnames, 'Y2')`).
  - Do **not** fix it by passing `Y2 ~ .` directly: the training data frame still contains the `Stage` column, so `.` would leak the true label into the predictors.

### C3. t-SNE becomes Isomap
- **Problem:** the outline lists "t-SNE (or Isomap)". t-SNE needs `Rtsne`, which is not a lecture package.
- **Change:** use Isomap (`myisomap`), and optionally LLE (`mylle`), both already written. Update the outline wording in §6.4. The tuning parameter becomes the neighbourhood size k, tried at three or more values starting from `mysmallestk`.

### C4. `knn_classify`: add class weights ✅ done 2026-12-04 as a separate `knn_weighted` in `util_metrics.R` (master `knn_classify` untouched, per team decision)
- See M7. Add an optional `w` argument. With `w = NULL` the current behaviour is unchanged.

### C5. `myinit`: add k-means++
- See M2. Add a `'kpp'` branch. Existing behaviour is unchanged.

### C6. Master-file header
- The header says `source('685.Func.R')`. That's fine for our own use but must not appear in the report. Every function we use is copied into §8.4 instead.

---

## 4. Requirement checklist (what covers each "count" requirement)

| Requirement | How we meet it |
|---|---|
| ≥ 1 bootstrap | M9: CI for the accuracy gap vs. Project 1 (`myboot`) |
| ≥ 1 Monte Carlo | M4: label-shuffle null for purity/Rand |
| ≥ 4 base-R graphics | (1) RF OOB error plot, (2) k-means elbow plot, (3) agglomerative dendrogram, (4) DIANA dendrogram, (5) PCA/Isomap scatter grid, (6) tuning curve mean ± SD, (7) MC null histogram |
| ≥ 6 displayed LaTeX equations | (1) z-score and Euclidean distance (kNN), (2) Gini impurity, (3) soft-margin SVM objective, (4) NN loss with weight decay, (5) k-means objective (SSCT), (6) purity / Rand index, (7) class weight w_k, (8) balanced accuracy |
| Confusion matrix + accuracy for every classifier | M6 `myconfusion` on held-out data for kNN, tree, RF, SVM-OvO, SVM-OvR and NN |
| Hyperparameters over multiple seeds | M5 `mytune_seeds` for k, cp, mtry, C (γ), H and λ |
| k-means Phase 1 + 2 own code vs. `kmeans()` | `myinit` (+ M2 k-means++) + `lloyd` vs. `kmeans(nstart=50)` |
| Agglomerative + divisive with dendrograms | `hclust` + `diana` dendrograms; `myagglom` / `mydivisive` as cross-checks |
| PCA + one of Isomap/LLE/t-SNE, tuned at > 1 value | `mypca` + `myisomap` at ≥ 3 values of k |
| Dataset uploaded with submission | Upload `cirrhosis.csv` with the report |

---

## 5. Suggested build order

1. **M5 + M6** (seed loop and confusion metrics). Every classifier depends on them.
2. **M7 / C4** (class weights). After that, finish §4.2–4.4 using the existing kNN, rpart, RF and SVM code, plus **C2**.
3. **M1** (neural network). This is the largest single task, so start it early.
4. **M2 / C5, M8, C1** (k-means++, elbow, hierarchical).
5. **M3 + M4** (purity/Rand + Monte Carlo).
6. **C3 + M10** (Isomap visualization).
7. **M9** (bootstrap gap). This needs the final best model, so do it last.

---

## 6. Team decisions

| Date | Decision | What it means for the code and report |
|---|---|---|
| 2026-12-04 | **Class weights (M7):** weight strength α is a tuned parameter in {0, 0.5, 1}, with w_k = (n/(K n_k))^α. | Grids include `alpha`, e.g. `expand.grid(k = …, alpha = c(0, 0.5, 1))`. α = 0 is the unweighted model. |
| 2026-12-04 | **Weights come from each training split**, not the full data. | `myclassweights(ytr, alpha)` is called inside every wrapper, so test rows never influence the model. |
| 2026-12-04 | **Random forest:** compare `balance = 'none' / 'classwt' / 'sampsize'` as a grid option. | `fp_rf`. A 3-split smoke test already showed `classwt` barely moves Stage 1 sensitivity while `sampsize` raises it sharply. Confirm with the full run. |
| 2026-12-04 | **Code location:** weighted kNN is `knn_weighted` in `util_metrics.R` (master file untouched); one wrapper per model in the new `classifiers.R`. | – |
| 2026-12-04 | **kNN tie rule: `'nearest'`.** A tied vote goes to the tied class with the closest neighbor. | `knn_ties = 'nearest'` in `classifiers.R`. Reason: the old rule always resolves ties toward the lowest stage, and unweighted votes are tied for 8–22% of test patients when k ≥ 3 (50-split measurement). The α = 0 model therefore differs slightly from the master `knn_classify`; equality was already verified under `'first'`. |
| 2026-12-04 | **Q2 neural network: no weighted loss; tune the cutoff τ instead.** Weighting the classes mostly just moves the decision cutoff (weights 1.47 / 0.76 ≈ cutoff 0.34). A tuned τ gets that benefit without a third training dimension, keeps p̂ an honest probability, and ties back to Project 1's τ tuning. | M1 grid is `expand.grid(tau = …, H = 1:10, lambda = …)`. `fp_nn` must fit the network **once per (H, λ) and split** and reuse that fit for every τ (cache the last fit), so τ adds no training time. The Q1 method refit on `y_cirr` for §5.2 keeps its α grid as in Q1. |
| 2026-12-04 | **Figures use wesanderson colors.** The team has permission to use the wesanderson package for plots. | Hex codes are copied into `plot_style.R` (identical colors) so the code runs without the package installed. Stages run cool to hot (blue = early, red = Stage 4); clusters use a different, qualitative set so they aren't read as stages. Cite: Ram K, Wickham H. *wesanderson: A Wes Anderson Palette Generator*, R package v0.3.7. |
| 2026-12-04 | **Model selection: report both accuracy and balanced accuracy, separately.** Each answers a different question: accuracy is overall staging correctness (Project 1's headline metric), while balanced accuracy weights every stage equally, so it rewards detecting the rare Stage 1. | Each tuned model gets **two** chosen settings, `tu$best$acc` and `tu$best$bacc`. Each setting is evaluated separately with `myeval_seeds` on seeds 1001–1500. The §4.5 comparison table has an accuracy-tuned row and a balanced-accuracy-tuned row per model, with their own confusion matrices. Baselines match by metric: the accuracy-tuned rows compare with Project 1's **published** ridge model at λ = 10 (acc 0.505, Stage 4 0.682, P1 Table 23); the balanced-accuracy-tuned rows compare with ridge at λ = 0.001 (bacc 0.388). (Re-tuning with a grid up to 10^2.5 picks λ = 31.6 instead; Project 1's own grid stopped at 10, so we use the published row.) M9 bootstraps the gap for each metric against its matching baseline. |
