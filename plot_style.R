# =============================================================================
# MA685 Project 2 - plot_style.R
# Shared colors and base-R styling for every figure in the report.
#
# Use:  source('plot_style.R')   (base R + grDevices only)
#
# Report checklist (see the helpers below):
#   - save with mysavefig(...) as vector PDF at 6.5 in wide
#   - options(ma685.titles = FALSE) when LaTeX captions label the figures
#   - stage scatter plots: mygroupplot(..., kind = 'stage') (color + shape)
#   - confusion matrices: myconfplot; dendrograms: mydendro; MC / bootstrap: myhist_ref
#   - multi-panel: mypanels(...) + mylegend_outer(...) for one shared legend
#
# Colors are hex codes copied from the wesanderson R package palettes
# (Ram K, Wickham H. wesanderson: A Wes Anderson Palette Generator. v0.3.7, MIT).
# The team has permission to use wesanderson for plots. The hex codes are still
# typed in here (identical colors) so the code runs without the package installed;
# wesanderson::wes_palette('Zissou1') etc. would give the same values.
# Cite the package in the bibliography for the colors.
# =============================================================================


# -----------------------------------------------------------------------------
# Palettes
# -----------------------------------------------------------------------------

# Source palettes (exact wesanderson hex codes)
wes_zissou1      = c('#3B9AB2', '#78B7C5', '#EBCC2A', '#E1AF00', '#F21A00')
wes_darjeeling1  = c('#FF0000', '#00A08A', '#F2AD00', '#F98400', '#5BBCD6')
wes_bottlerocket2 = c('#FAD510', '#CB2314', '#273046', '#354823', '#1E1E1E')
wes_rushmore1    = c('#E1BD6D', '#EABE94', '#0B775E', '#35274A', '#F2300F')
wes_cavalcanti1  = c('#D8B70A', '#02401B', '#A2A475', '#81A88D', '#972D15')
wes_isleofdogs1  = c('#9986A5', '#79402E', '#CCBA72', '#0F0D0E', '#D9D0D3', '#8D8680')

# Stage colors: Stage is ORDERED, so it runs cool to hot
# (blues = early disease, gold = Stage 3, red = Stage 4 / cirrhosis).
# Zissou1's two blues are too close to tell apart as points, so Stage 1 uses the
# deep blue from Darjeeling2 instead; the pale yellow #EBCC2A is skipped because
# it disappears on white paper.
wes_darjeeling2  = c('#ECCBAE', '#046C9A', '#D69C4E', '#ABDDDE', '#000000')
pal_stage = setNames(c(wes_darjeeling2[2], wes_zissou1[c(2, 4, 5)]), c('1', '2', '3', '4'))

# Binary Q2 label: Stages 1-3 vs. Stage 4, same blue / red ends as pal_stage
pal_cirr = c('1-3' = '#3B9AB2', '4' = '#F21A00')

# Cluster colors: clusters are UNORDERED, so they use a different, qualitative
# mix of wesanderson colors (so no one reads cluster 1 as "Stage 1")
pal_cluster = c(wes_rushmore1[3], wes_darjeeling1[4], wes_darjeeling1[5],
                wes_cavalcanti1[5], wes_isleofdogs1[1], wes_rushmore1[4])

# Accent colors for lines, bands and highlights
col_ink    = wes_bottlerocket2[3]   # dark navy: main lines, text
col_band   = wes_zissou1[2]         # light blue: +/- sd bands
col_pick   = wes_zissou1[5]         # red: the chosen value
col_grid   = 'grey92'               # background grid
col_axis   = 'grey35'               # axis text and ticks

# Sequential ramp (blue -> red) for an ordered second parameter, e.g. lambda or gamma
pal_ramp = function(n) colorRampPalette(wes_zissou1[c(1, 2, 4, 5)])(n)


# -----------------------------------------------------------------------------
# Helpers
# -----------------------------------------------------------------------------

# Function: myalpha
# What:    the same color made transparent (alpha 0 = invisible, 1 = solid)
myalpha = function(col, alpha = 0.35) adjustcolor(col, alpha.f = alpha)

# Function: stage_col / cluster_col
# What:    one color per observation, for points colored by stage or by cluster
stage_col   = function(y)  pal_stage[as.character(y)]
cluster_col = function(cl) pal_cluster[as.integer(factor(cl))]

# Function: mymetriclabel
# What:    axis label for a score name ('acc' -> 'Accuracy', 'sens_4' -> 'Sensitivity, Stage 4')
mymetriclabel = function(metric){
  if (metric == 'acc') return('Accuracy')
  if (metric == 'bacc') return('Balanced accuracy')
  if (grepl('^sens_', metric)) return(paste0('Sensitivity, Stage ', sub('^sens_', '', metric)))
  metric
}

# Function: myshortlabel
# What:    a tuning-grid label short enough for a small panel:
#          'mtry=10, balance=classwt, alpha=1' -> 'mtry=10, classwt, α=1',
#          'cost=0.1, gamma=0.03' -> 'C=0.1, γ=0.03'
myshortlabel = function(lab){
  lab = gsub('balance=', '', lab)
  lab = gsub('alpha', 'α', gsub('gamma', 'γ', gsub('cost', 'C', lab)))
  gsub('lambda', 'λ', lab)
}

# Function: mytheme
# What:    sets the shared look for the next plots: serif font (close to the LaTeX
#          text), horizontal axis numbers, short ticks, L-shaped box, grey axes.
#          Returns the old settings so they can be restored with par(op)
# When:    once at the top of a figure, e.g.  op = mytheme(); ...plots...; par(op)
mytheme = function(...){
  # this will let any setting passed in (e.g. mar) replace the default instead of doubling it
  st = modifyList(list(family = 'serif', las = 1, tcl = -0.25, mgp = c(2.3, 0.55, 0), bty = 'l',
                       mar = c(3.8, 4.2, 2.2, 1), cex.axis = 0.85, cex.lab = 0.95,
                       col.axis = col_axis, fg = col_axis), list(...))
  par(st)
}

# Function: mygrid
# What:    light horizontal (and optionally vertical) guide lines at the tick marks,
#          drawn BEHIND the data (call it right after plot(..., type = 'n'))
mygrid = function(v = FALSE){
  abline(h = axTicks(2), col = col_grid, lwd = 1)
  if (v) abline(v = axTicks(1), col = col_grid, lwd = 1)
}

# Function: mytitle
# What:    left-aligned, non-bold title (cleaner than the default centered bold one).
#          Report switch: options(ma685.titles = FALSE) hides every main title at
#          once (the LaTeX caption labels the figure instead); the small note on
#          the right (sub) is kept. In a narrow panel where the two would overlap,
#          the note goes on its own line under the title instead. stack = TRUE always
#          puts it under the title (so a grid of panels looks the same in every panel)
mytitle = function(main, sub = NULL, stack = NA){
  show_main = !is.null(main) && isTRUE(getOption('ma685.titles', TRUE))
  if (is.na(stack))
    stack = !is.null(sub) &&
      strwidth(main, cex = 1.05) + strwidth(sub, cex = 0.75) > 0.95*diff(par('usr')[1:2])
  stack = show_main && !is.null(sub) && stack
  if (show_main)
    title(main = main, adj = 0, font.main = 1, cex.main = 1.05, col.main = col_ink,
          line = if (stack) 1.25 else 0.8)
  if (!is.null(sub)) mtext(sub, side = 3, adj = if (stack) 0 else 1, line = if (stack) 0.25 else 0.8,
                           cex = 0.75, col = col_axis)
}


# -----------------------------------------------------------------------------
# Saving figures for the report
# -----------------------------------------------------------------------------

# Function: mysavefig
# What:    draws a figure straight into a vector PDF (cairo_pdf: sharp at any zoom,
#          renders lambda / +- symbols, serif font). Default width 6.5 in = the LaTeX
#          text width on letter paper with 1-in margins, so text in every figure
#          prints at the same size. plotfun is a function with no arguments that
#          draws the figure
# When:    every figure that goes into the report, e.g.
#          mysavefig('tune_knn.pdf', function() mytuneplot(tk, 'bacc'))
# Returns: the file name (invisibly)
mysavefig = function(file, plotfun, width = 6.5, height = 3.2){
  cairo_pdf(file, width = width, height = height, family = 'serif')
  on.exit(dev.off())
  plotfun()
  invisible(file)
}


# -----------------------------------------------------------------------------
# Points colored by group (stage, cluster, or the binary Q2 label)
# -----------------------------------------------------------------------------

# Stage shapes: a second cue besides color, so stages still read in black-and-white
# print and for colorblind readers (circle, square, triangle, diamond; all fillable)
pch_stage = c('1' = 21, '2' = 22, '3' = 24, '4' = 23)
stage_pch = function(y) unname(pch_stage[as.character(y)])

# Function: mygroupplot
# What:    2-D scatter (PCA / Isomap / LDA scores) colored by group, with
#          kind = 'stage'   wesanderson stage colors AND stage shapes
#          kind = 'cluster' qualitative cluster colors, circles
#          kind = 'cirr'    Stage 4 vs. 1-3 colors
#          The largest group is drawn first and the SMALLEST group last and a little
#          larger, so a rare group (Stage 1, n = 12) is not buried under the others.
#          legend_pos = 'none' leaves the legend off (for a shared outer legend)
# Returns: nothing (draws a plot)
mygroupplot = function(Y, g, kind = 'stage', xlab = 'Dimension 1', ylab = 'Dimension 2',
                       main = NULL, sub = NULL, legend_pos = 'topright', cex = 1){
  op = mytheme(); on.exit(par(op))
  Y = as.matrix(Y); g = as.character(g)
  st = mygroupstyle(g, kind)
  # this will draw big groups first and the smallest group last
  sizes = table(g)
  ord = order(-sizes[g])     # stable order; no sample(), so the RNG state is untouched
  small = names(sizes)[which.min(sizes)]
  plot(Y[, 1:2], type = 'n', xlab = xlab, ylab = ylab)
  mygrid(v = TRUE)
  points(Y[ord, 1], Y[ord, 2], pch = st$pch[g[ord]], bg = myalpha(st$col[g[ord]], 0.85),
         col = 'white', lwd = 0.6, cex = ifelse(g[ord] == small, 1.3, 1)*cex)
  if (legend_pos != 'none')
    legend(legend_pos, st$labels, pch = st$pch, pt.bg = st$col, col = 'white', pt.cex = 1.3,
           bty = 'n', cex = 0.8, text.col = col_ink)
  mytitle(main, sub)
}

# Function: mygroupstyle
# What:    the colors, shapes and legend labels used by mygroupplot / mylegend_outer
# Returns: list(col, pch, labels), named by group level
mygroupstyle = function(g, kind = 'stage'){
  lv = sort(unique(as.character(g)))
  if (kind == 'stage'){
    col = pal_stage[lv]; pch = pch_stage[lv]; labels = paste('Stage', lv)
  } else if (kind == 'cirr'){
    col = pal_cirr[lv]; pch = setNames(c(21, 23)[seq_along(lv)], lv)
    labels = ifelse(lv == '4', 'Stage 4', 'Stages 1-3')
  } else {
    col = setNames(pal_cluster[seq_along(lv)], lv); pch = setNames(rep(21, length(lv)), lv)
    labels = paste('Cluster', lv)
  }
  return(list(col = col, pch = pch, labels = labels))
}


# -----------------------------------------------------------------------------
# Multi-panel figures with one shared legend
# -----------------------------------------------------------------------------

# Function: mypanels
# What:    starts a multi-panel figure (mfrow) with room in the bottom outer margin
#          for ONE shared legend (instead of repeating it in every panel)
# When:    e.g. the 2 x 3 Isomap grid: mypanels(2, 3); 6 x mygroupplot(..., legend_pos =
#          'none'); mylegend_outer(y_stage, 'stage')
mypanels = function(nr, nc, legend_lines = 2){
  par(mfrow = c(nr, nc), oma = c(legend_lines, 0, 0, 0))
}

# Function: mylegend_outer
# What:    one horizontal legend centered in the bottom outer margin of the whole figure
#          (overlays an empty full-figure plot, the usual base-R trick). Call it LAST
mylegend_outer = function(g, kind = 'stage'){
  st = mygroupstyle(g, kind)
  par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE)
  plot.new()
  legend('bottom', st$labels, pch = st$pch, pt.bg = st$col, col = 'white', pt.cex = 1.4,
         horiz = TRUE, bty = 'n', cex = 0.85, text.col = col_ink, xpd = NA, inset = 0.01)
}


# -----------------------------------------------------------------------------
# Confusion matrix as a heatmap
# -----------------------------------------------------------------------------

# Function: myconfplot
# What:    heatmap of a confusion table (rows = Predicted, columns = Actual, as from
#          myconfusion / myeval_seeds). Each ACTUAL column is turned into percentages,
#          so the diagonal cell is that stage's sensitivity and the column shows where
#          its patients went. Cells print the percentage and the count; per divides
#          the counts (per = 500 turns myeval_seeds' summed table into an average test set)
# When:    Sections 4.5 / 5.2, one per model, instead of a printed table
# Returns: nothing (draws a plot)
myconfplot = function(tab, main = NULL, sub = NULL, per = 1, digits = 1){
  op = mytheme(mar = c(3.8, 4.2, 2.2, 1)); on.exit(par(op))
  tab = as.matrix(tab); K = nrow(tab)
  pct = sweep(tab, 2, pmax(colSums(tab), 1), '/')
  # this will lay the matrix out with Actual across and Predicted down (first class on top)
  z = t(pct[K:1, , drop = FALSE])
  ramp = colorRampPalette(c('white', wes_zissou1[2], wes_darjeeling2[2]))(100)
  image(1:K, 1:K, z, col = ramp, zlim = c(0, 1), axes = FALSE,
        xlab = 'Actual', ylab = 'Predicted')
  axis(1, 1:K, colnames(tab), tick = FALSE)
  axis(2, 1:K, rev(rownames(tab)), tick = FALSE)
  abline(h = 0.5 + 0:K, v = 0.5 + 0:K, col = 'white', lwd = 2)
  cnt = round(tab/per, digits)
  for (a in 1:K) for (p in 1:K){
    v = pct[p, a]
    text(a, K - p + 1, paste0(round(100*v), '%\n(', format(cnt[p, a], big.mark = ','), ')'),
         cex = 0.75, col = if (v > 0.55) 'white' else col_ink, font = if (a == p) 2 else 1)
  }
  box(bty = 'o', col = 'white')
  mytitle(main, sub, stack = TRUE)    # same title layout in every panel of a grid
}


# -----------------------------------------------------------------------------
# Dendrogram with colored clusters and a stage strip
# -----------------------------------------------------------------------------

# Function: mydendro
# What:    dendrogram of an hclust (or as.hclust(diana(...))) object cut into k clusters.
#          Each cluster is boxed in its pal_cluster color (the same color that cluster
#          gets in mygroupplot / cluster_col, since cutree numbers match), the cut
#          height is drawn as a dashed line, and an optional strip under the leaves
#          shows each patient's stage, so clusters can be compared with stages by eye
# When:    Section 6.2, one figure for the agglomerative tree and one for DIANA
# Returns: the cluster labels from cutree (invisibly)
mydendro = function(h, k, stage = NULL, main = NULL, sub = NULL, ylab = 'Height'){
  op = mytheme(mar = c(1.5, 4.2, 2.2, 1)); on.exit(par(op))
  cl = cutree(h, k)
  H = max(h$height); n = length(h$order)
  plot(as.dendrogram(h), leaflab = 'none', ylab = ylab, ylim = c(if (is.null(stage)) 0 else -0.09*H, H),
       edgePar = list(col = col_axis, lwd = 0.7), yaxt = 'n')
  axis(2, at = pretty(c(0, H)))
  # this will box clusters left to right in the color matching their cutree number
  rect.hclust(h, k = k, border = pal_cluster[unique(cl[h$order])])
  hs = sort(h$height, decreasing = TRUE)
  abline(h = mean(hs[c(k - 1, k)]), lty = 2, col = col_pick)
  if (!is.null(stage)){
    s = as.character(stage)[h$order]
    rect((1:n) - 0.5, -0.08*H, (1:n) + 0.5, -0.03*H, col = pal_stage[s], border = NA)
    text(0, -0.055*H, 'Stage', pos = 2, cex = 0.7, col = col_axis, xpd = NA)
  }
  mytitle(main, sub)
  invisible(cl)
}


# -----------------------------------------------------------------------------
# Histograms for Monte Carlo nulls and bootstrap distributions
# -----------------------------------------------------------------------------

# Function: myhist_ref
# What:    histogram of simulated values with the reference marks the reader needs:
#          crit = Monte Carlo critical value (region beyond it shaded = rejection region,
#                 tail = 'upper' or 'lower')
#          ci   = c(lower, upper) bootstrap interval (shaded band)
#          obs  = the observed value (labeled red line)
#          ref  = a reference value such as 0 for "no difference" (grey dashed line)
# When:    Section 6.3 (label-shuffle null of purity / Rand, M4) and Section 4.5
#          (bootstrap of the accuracy gap, M9)
# Returns: nothing (draws a plot)
myhist_ref = function(x, obs = NULL, crit = NULL, ci = NULL, ref = NULL, tail = 'upper',
                      xlab = 'Simulated value', main = NULL, sub = NULL, breaks = 40){
  op = mytheme(); on.exit(par(op))
  hb = hist(x, breaks = breaks, plot = FALSE)
  xr = range(c(hb$breaks, obs, crit, ci, ref))
  # 15% headroom above the tallest bar, so the 'observed' label does not sit on the bars
  plot(hb, col = myalpha(wes_zissou1[2], 0.75), border = 'white', xlim = xr,
       ylim = c(0, 1.15*max(hb$counts)), xlab = xlab, ylab = 'Count', main = '')
  u = par('usr')
  if (!is.null(crit)){
    if (tail == 'upper') rect(crit, u[3], u[2], u[4], col = myalpha(col_pick, 0.10), border = NA)
    else rect(u[1], u[3], crit, u[4], col = myalpha(col_pick, 0.10), border = NA)
    abline(v = crit, lty = 2, col = col_pick)
    text(crit, u[4], 'critical value', pos = 1, cex = 0.7, col = col_pick, srt = 0)
  }
  if (!is.null(ci)){
    rect(ci[1], u[3], ci[2], u[4], col = myalpha(wes_darjeeling2[2], 0.10), border = NA)
    abline(v = ci, lty = 2, col = wes_darjeeling2[2])
  }
  if (!is.null(ref)) abline(v = ref, lty = 2, col = 'grey55')
  if (!is.null(obs)){
    abline(v = obs, lwd = 2, col = col_pick)
    # label beside the line, on a white box so the dashed interval lines don't cross it
    lab = paste('observed =', if (abs(obs) < 10) sprintf('%.3f', obs) else signif(obs, 3))
    w = strwidth(lab, cex = 0.75); h = strheight(lab, cex = 0.75)
    gap = 0.4*strwidth('M', cex = 0.75)
    xl = if (obs > mean(u[1:2])) obs - gap - w else obs + gap
    y = 1.075*max(hb$counts)
    rect(xl - gap/2, y - 0.8*h, xl + w + gap/2, y + 0.8*h, col = 'white', border = NA)
    text(xl, y, lab, adj = c(0, 0.5), cex = 0.75, col = col_pick)
  }
  mytitle(main, sub)
}
