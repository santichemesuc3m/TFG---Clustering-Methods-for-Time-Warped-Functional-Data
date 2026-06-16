# Install required packages for the thesis simulation code.
# Run this script once before running any of the three study runners.

packages <- c(
  "roahd",    # functional depth statistics (MEI, MBD)
  "dbscan",   # HDBSCAN
  "cluster",  # silhouette width
  "mclust",   # Adjusted Rand Index
  "fda",      # B-spline functional data objects
  "fda.usc",  # phoneme dataset
  "funFEM",   # model-based functional clustering
  "fdasrvf"   # elastic k-means alignment (SRVF framework)
)

to_install <- packages[!sapply(packages, requireNamespace, quietly = TRUE)]
if (length(to_install) > 0) {
  install.packages(to_install)
} else {
  message("All required packages are already installed.")
}
