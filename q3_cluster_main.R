# =============================================================================
# MA685 Project 2 - q3_cluster_main.R
# Q3: Do natural patient groups match the Ludwig stages? Report Section 6.
# Clustering is done WITHOUT the class label; y_stage is only used afterwards.
# =============================================================================

#IMPORTS
source('685_MASTER_Doc.R')
source('plot_style.R')
source('util_metrics.R')
source('clustering.R')
source('mc_bs.R')
source('dim_red.R')
source('data_prep.R')
library(cluster)


#STANDARDIZE (no train/test split: clustering uses all 276 patients)
# TODO: choose X or X_num, then Z = scale(...)


#6.1 K-MEANS
# Phase 1 k-means++ (clustering.R) + Phase 2 lloyd(); compare with kmeans(Z, k, nstart = 50)
# Choose k with myelbow (elbow plot)
# TODO


#6.2 HIERARCHICAL CLUSTERING
# Agglomerative: hclust(dist(Z), 'complete' or 'ward.D2') + dendrogram + cutree
# Divisive:      diana(Z) + dendrogram + cutree(as.hclust(...), k)
# Cross-check labels with myagglom / mydivisive
# TODO


#6.3 CLUSTERS VS. STAGE
# table(cluster, y_stage); mypurity / myrand
# Monte Carlo null by shuffling stage labels (myindex_mc) + histogram
# TODO


#6.4 VISUALIZATION
# mypca + myisomap at k = mysmallestk(Z), +5, +10, colored by stage and by cluster
# TODO


