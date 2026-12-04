# =============================================================================
# MA685 Project 2 - clustering.R
# Additions to the k-means code in 685_MASTER_Doc.R (myinit, lloyd, mykmeans, ssct).
#
# Use:  source('clustering.R')   (needs 685_MASTER_Doc.R)
# Report: Section 6.1 (k-means), 6.2 (hierarchical)
# Requirements: 4a (own Phase 1 + Phase 2, compared with kmeans(), k justified),
#               4b (agglomerative + divisive, each with a dendrogram)
# =============================================================================


# HANDOFF M2 / C5: k-means++ Phase 1
# What:    first centroid uniform at random; each next centroid drawn with
#          probability proportional to D(x)^2 (squared distance to the nearest
#          centroid chosen so far)
# When:    Phase 1 for mykmeans; then lloyd() for Phase 2; compare with kmeans(nstart = 50)
# Note:    either add a 'kpp' branch to myinit in 685_MASTER_Doc.R or define
#          mykpp_init here and call it from the Q3 script
# Returns: k x p matrix of starting centroids
# TODO


# HANDOFF M8: myelbow
# What:    SSCT for k = 1..kmax using mykmeans, with a base-R elbow plot
# When:    choosing the number of clusters (Section 6.1)
# Returns: vector of SSCT values (and draws the plot)
# TODO


# HANDOFF C1: hierarchical clustering
# Dendrograms come from hclust(dist(Z), method) and cluster::diana(Z).
# myagglom / mydivisive (master file) are cross-checks of the cut labels only.
# If Ward linkage is used, either add it to myagglom (Lance-Williams update)
# or state in the report that Ward comes from hclust only.
