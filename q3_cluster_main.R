# =============================================================================
# MA685 Project 2 - q3_cluster_main.R
# Q3: Do natural patient groups match the Ludwig stages? Report Section 6.
# Clustering is done WITHOUT the class label; y_stage is only used afterwards.
# =============================================================================
# AI-assisted: drafting the analysis sections and plot layouts

#IMPORTS
source('685_MASTER_Doc.R')
source('plot_style.R')
source('util_metrics.R')
source('clustering.R')
source('mc_bs.R')
source('dim_red.R')
source('data_prep.R')
library(cluster)

# cairo_pdf needs XQuartz on a Mac; this will save with the built-in pdf() device instead
mysavefig = function(file, plotfun, width = 6.5, height = 3.2){
  pdf(file, width = width, height = height, family = 'serif')
  on.exit(dev.off())
  plotfun()
  invisible(file)
}


#STANDARDIZE (no train/test split: clustering uses all 276 patients)
# TODO: choose X or X_num, then Z = scale(...)
# this will keep the 8 lab values (X_num without Age), since the 0/1 exam findings do
# not work well with Euclidean distance and age is not a measure of the liver
labs = c('Bilirubin', 'Albumin', 'Alk_Phos', 'SGOT', 'Platelets', 'Cholesterol', 'Tryglicerides', 'Copper')
XL = X_num[, labs]

# the stage label is only used AFTER clustering, to check the clusters
stage = as.character(y_stage)
cirr = as.character(y_cirr)
table(stage)
# 12 / 59 / 111 / 94

# this will log the six right-skewed labs (as with Bilirubin in Project 1), so a few
# extreme patients do not pull the cluster centers, then standardize every column
skewed = c('Bilirubin', 'Alk_Phos', 'SGOT', 'Cholesterol', 'Tryglicerides', 'Copper')
XL[, skewed] = log(XL[, skewed])
Z = scale(XL)
round(apply(Z, 2, sd), 3)
# all 1


#8.1 K-MEANS
# Phase 1 k-means++ (clustering.R) + Phase 2 lloyd(); compare with kmeans(Z, k, nstart = 50)
# Choose k with myelbow (elbow plot)
# elbow: best SSCT for k = 1..10 (50 k-means++ starts each, about a minute)
ss = myelbow(Z, kmax = 10)
round(ss, 1)
# share of the SSCT removed by each extra cluster (the elbow is where this flattens out)
round(-diff(ss)/ss[-length(ss)], 3)
# this will save the same plot without running k-means again
mysavefig('q3_elbow.pdf', function() myelbow(Z, kmax = 10, ss = ss))

# k from the elbow plot (SET THIS after looking at the plot), and k = 4 to match the stages
# k = 2 from the elbow (24% drop, then 11% or less), and k = 4 to match the stages
k_elbow = 2
ks_use = c(k_elbow, 4)

# own k-means vs kmeans() at each k
km_own = list(); km_r = list()
for (k in ks_use){
  km_own[[as.character(k)]] = mykm_best(Z, k)
  set.seed(1)
  km_r[[as.character(k)]] = kmeans(Z, k, nstart = 50)
}
# SSCT of ours vs kmeans() (tot.withinss), should be equal or very close
round(rbind(own = sapply(km_own, function(f) f$ssct),
            kmeans = sapply(km_r, function(f) f$tot.withinss)), 2)
# purity of our labels against the kmeans() labels: 1 = same clusters up to renumbering
sapply(ks_use, function(k) mypurity(km_own[[as.character(k)]]$lab, km_r[[as.character(k)]]$cluster))
# cluster sizes
lapply(km_own, function(f) f$sizes)
# cluster centers (standardized labs), to describe what each cluster is
lapply(km_own, function(f){ C = round(f$C, 2); colnames(C) = labs; C })


#8.2 HIERARCHICAL CLUSTERING
# Agglomerative: hclust(dist(Z), 'complete' or 'ward.D2') + dendrogram + cutree
# Divisive:      diana(Z) + dendrogram + cutree(as.hclust(...), k)
# Cross-check labels with myagglom / mydivisive
# (Ward is not in myagglom, so Ward comes from hclust only; complete is cross-checked)
D = dist(Z)
h_ward = hclust(D, method = 'ward.D2')
h_comp = hclust(D, method = 'complete')
h_diana = as.hclust(diana(Z))

# this will cut every tree at each k
cuts = list()
for (k in ks_use){
  cuts[[paste0('ward_k', k)]] = cutree(h_ward, k)
  cuts[[paste0('complete_k', k)]] = cutree(h_comp, k)
  cuts[[paste0('diana_k', k)]] = cutree(h_diana, k)
}

# cross-check: our own myagglom (complete) and mydivisive should give the same clusters
# as hclust and diana (agreement 1 = same clusters up to renumbering, about 10 sec)
for (k in ks_use){
  own_ag = myagglom(Z, k, linkage = 'complete')$lab
  own_dv = mydivisive(Z, k)$lab
  cat('k =', k, ' myagglom vs hclust:', mypurity(own_ag, cuts[[paste0('complete_k', k)]]),
      ' mydivisive vs diana:', mypurity(own_dv, cuts[[paste0('diana_k', k)]]), '\n')
}

# cluster sizes (complete linkage and DIANA tend to split off a few outlying patients)
lapply(cuts, table)

# dendrograms with each cluster boxed and a strip of the patients' stages under the leaves
dendro_ward = function() mydendro(h_ward, k = 4, stage = stage, main = 'Agglomerative (Ward)')
dendro_diana = function() mydendro(h_diana, k = 4, stage = stage, main = 'Divisive (DIANA)')
dendro_ward()
mysavefig('q3_dendro_ward.pdf', dendro_ward, height = 3.6)
dendro_diana()
mysavefig('q3_dendro_diana.pdf', dendro_diana, height = 3.6)


#8.3 CLUSTERS VS. STAGE
# table(cluster, y_stage); mypurity / myrand
# Monte Carlo null by shuffling stage labels (myindex_mc) + histogram
# all clusterings in one list
allcl = list()
for (k in ks_use) allcl[[paste0('kmeans_k', k)]] = km_own[[as.character(k)]]$lab
allcl = c(allcl, cuts)

# cross-tables of clusters against stage
for (nm in names(allcl)){
  cat('\n', nm, '\n'); print(table(Cluster = allcl[[nm]], Stage = stage))
}

# purity against the 4 stages and against cirrhosis (Stage 4 vs 1-3), each with its
# Monte Carlo null (5000 label shuffles each, about a minute in total)
pur_tab = c(); mc_keep = list()
for (nm in names(allcl)){
  m4 = myindex_mc(allcl[[nm]], stage)
  m2 = myindex_mc(allcl[[nm]], cirr)
  mc_keep[[nm]] = list(stage = m4, cirr = m2)
  pur_tab = rbind(pur_tab, c(purity_stage = m4$obs, crit_stage = m4$crit, p_stage = m4$pval,
                             purity_cirr = m2$obs, crit_cirr = m2$crit, p_cirr = m2$pval))
}
rownames(pur_tab) = names(allcl)
round(pur_tab, 4)
# floors: purity with every patient in one cluster = share of the largest class
max(table(stage))/length(stage); max(table(cirr))/length(cirr)

# Monte Carlo histogram for k-means at k = 4 (the cirrhosis null sits almost entirely on
# the floor, so its p-value is reported in the table instead)
mc_plot = function(){
  m = mc_keep[['kmeans_k4']]
  myhist_ref(m$stage$null, obs = m$stage$obs, crit = m$stage$crit,
             xlab = 'Purity, 4 stages', main = 'Shuffled stage labels, k-means k = 4')
}
mc_plot()
mysavefig('q3_mc_purity.pdf', mc_plot, width = 4.5)


#8.4 VISUALIZATION
# mypca + myisomap at k = mysmallestk(Z), +5, +10, colored by stage and by cluster
# PCA: first two components of the standardized labs
pc = mypca(Z, dr = 2)
round(pc$Flam[1:2], 3)
# share of variance kept by 1 and 2 components
cl4 = km_own[['4']]$lab

pca_plot = function(){
  mypanels(1, 2, legend_lines = 0)
  mygroupplot(pc$Xnew, stage, kind = 'stage', xlab = 'PC1', ylab = 'PC2', main = 'Colored by stage')
  mygroupplot(pc$Xnew, cl4, kind = 'cluster', xlab = 'PC1', ylab = 'PC2', main = 'Colored by k-means cluster')
  par(mfrow = c(1, 1))
}
pca_plot()
mysavefig('q3_pca.pdf', pca_plot, height = 3.4)

# Isomap: neighborhood size starts at the smallest k that keeps the neighbor graph
# connected, then +5 and +10
k0 = mysmallestk(Z, kmax = 20)
k0
iso_ks = c(k0, k0 + 5, k0 + 10)
iso = list()
for (kk in iso_ks) iso[[as.character(kk)]] = myisomap(Z, kk, dr = 2)$Y

iso_plot = function() myembedplot(iso, stage, cl4, titles = paste('Isomap, k =', iso_ks))
iso_plot()
mysavefig('q3_isomap.pdf', iso_plot, height = 5)

# saving everything the write-up needs
saveRDS(list(ss = ss, km_own = km_own, cuts = cuts, pur_tab = pur_tab, pc = pc, iso = iso,
             iso_ks = iso_ks), 'q3_results.rds')