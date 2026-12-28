# The invisible majority — LNS summaries conditional on the preserved partition
# Run Rscript --vanilla lns-2006.R [checkpoint-file]. See README.md.
# The analysis uses saved numerical assignments and the original indicator scales.
# Nothing here estimates a new clustering model or writes observations to disk.

if (!requireNamespace("cluster", quietly = TRUE)) stop("Install the cluster package.")
args <- commandArgs(trailingOnly = TRUE)
path <- if (length(args)) args[[1]] else file.path("Data", "Processed", "lns_with_clusters_k4.rda")
if (!file.exists(path)) stop("An authorized copy of the preserved LNS partition is required. See README.md.")
src <- new.env(parent = emptyenv())
load(path, envir = src)
records <- src[["lns_subset"]]
if (is.null(records)) records <- src[["bam_clustered"]]
indicators <- c("AMERICAN", "CULTURAL_IDENTITY", "KEEPSPAN", "DISTINCT", "LEARNENG")
stopifnot(is.data.frame(records), nrow(records) == 4785L,
          all(c(indicators, "cluster_assignment_k4") %in% names(records)))
raw <- as.matrix(records[indicators])
stopifnot(is.numeric(raw), all(is.finite(raw)), min(raw) >= 1,
          max(raw) <= 4, max(raw[, "DISTINCT"]) <= 3)

# Only the preserved numerical labels have this mapping. The legacy text field
# acculturation_orientation differs from the corrected study labels.
groups <- as.character(records$cluster_assignment_k4)
stopifnot(all(groups %in% as.character(1:4)))
groups <- as.integer(groups)
n <- tabulate(groups, nbins = 4L)
if (!identical(n, c(433L, 705L, 378L, 3269L))) {
  stop("The assignments do not match the preserved solution. Check the input version.")
}
labels <- c("Culture Affirming", "Assimilationist", "Demicultural", "Bicultural")
if ("orientation" %in% names(records)) {
  stopifnot(all(as.character(records$orientation) == labels[groups]))
}
if ("cluster_gmm_k4" %in% names(records)) {
  stopifnot(all(as.character(records$cluster_gmm_k4) == as.character(groups)))
}

# Unweighted, unstandardized profiles and standardized means.
profile_means <- function(x) rowsum(x, groups, reorder = TRUE) / n
means <- profile_means(raw)
x <- scale(raw)
profiles <- data.frame(orientation = labels, n = n, pct = 100 * n / sum(n), means)
z_means <- profile_means(x)
rownames(z_means) <- labels

# Internal validation on standardized indicators with Euclidean distance.
distances <- dist(x)
sil <- mean(cluster::silhouette(groups, distances)[, "sil_width"])
between <- sum(rowsum(x, groups, reorder = TRUE)^2 / n)
within <- sum(x^2) - between
ch <- (between / (length(n) - 1)) / (within / (nrow(x) - length(n)))
matrix_d <- as.matrix(distances)
separation <- min(vapply(seq_along(n), function(k) min(matrix_d[groups == k, groups != k]), numeric(1)))
diameter <- max(vapply(seq_along(n), function(k) max(matrix_d[groups == k, groups == k]), numeric(1)))
dunn <- separation / diameter
diagnostics <- c(silhouette = sil, calinski_harabasz = ch, dunn = dunn)
cat("LNS profiles by orientation, unweighted\n")
print(profiles, row.names = FALSE, digits = 5)
cat("\nStandardized indicator means\n")
print(z_means, digits = 5)
cat("\nPartition diagnostics\n")
print(diagnostics, digits = 7)
