# =============================================================================
# MA685 Project 2 - dim_red.R
# 2-D visualization helpers built on mypca / myisomap / mylle (685_MASTER_Doc.R).
#
# Use:  source('dim_red.R')   (needs 685_MASTER_Doc.R)
# Report: Section 6.4 Visualization
# Requirement: 5 (PCA + Isomap/LLE/t-SNE, colored by class AND by cluster;
#              tuning parameter at more than one value). t-SNE is not a lecture
#              package, so we use Isomap (HANDOFF C3).
# =============================================================================


# HANDOFF M10: myembedplot
# What:    base-R scatter of a 2-D embedding colored by a grouping (stage or cluster),
#          with a legend
# When:    PCA scores, and Isomap at k = mysmallestk(Z), +5, +10, in a
#          par(mfrow = c(2, 3)) grid (top row by stage, bottom row by cluster)
# Returns: nothing (draws a plot)
# TODO
