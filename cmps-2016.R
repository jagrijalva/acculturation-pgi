# The invisible majority — CMPS 2016 identity specifications
# Run from the repository root with Rscript --vanilla cmps-2016.R [input-file].
# No respondent-level data are written. See README.md for access and scope.

suppressPackageStartupMessages({
  library(dplyr)
  library(mclust)
})
if (!requireNamespace("cluster", quietly = TRUE)) stop("Install the cluster package.")
args <- commandArgs(trailingOnly = TRUE)
path <- if (length(args)) args[[1]] else file.path("Data", "Raw", "38040-0001-Data.rda")
if (!file.exists(path)) stop("Supply the ICPSR 38040 DS1 R file. See README.md.")
src <- new.env(parent = emptyenv())
load(path, envir = src)
survey <- src[["da38040.0001"]]
stopifnot(is.data.frame(survey), all(c("ETHNIC_QUOTA", "S5", "C194", "LA193", "L192") %in% names(survey)))
eligible <- survey |>
  filter(as.character(ETHNIC_QUOTA) == "(2) Hispanic or Latino",
         as.character(S5) == "(1) Yes")
if (!nrow(eligible)) stop("Review the ICPSR release and factor labels.")

# Reverse the original 1–4 scale so that higher scores indicate greater centrality.
reverse_code <- function(x) {
  code <- as.numeric(sub("^\\(0*([0-9]+)\\).*$", "\\1", as.character(x)))
  if (any(!is.na(x) & !(code %in% 1:4))) stop("Unexpected response code.")
  5 - code
}
items <- c("C194", "LA193", "L192")
eligible <- eligible |> mutate(across(all_of(items), reverse_code))
cat("CMPS rows:", nrow(survey), "  Eligible Latino registered voters:", nrow(eligible), "\n")
print(colSums(is.na(eligible[items])))

seed <- 20260407L
agreement <- function(a, b) mclust::adjustedRandIndex(a, b)
evaluate <- function(raw, k, x, distances, tree) {
  set.seed(seed)
  km <- kmeans(x, centers = k, nstart = 25, iter.max = 100)$cluster
  set.seed(seed)
  gmm <- Mclust(x, G = k, verbose = FALSE)
  if (is.null(gmm)) stop("Gaussian mixture fit failed at k = ", k)
  gm <- gmm$classification
  ward <- cutree(tree, k)
  silhouette <- function(z) {
    mean(cluster::silhouette(as.integer(factor(z)), distances)[, "sil_width"], na.rm = TRUE)
  }
  aris <- c(agreement(km, gm), agreement(km, ward), agreement(gm, ward))
  metrics <- data.frame(
    k = k, n_obs = nrow(raw),
    sil_kmeans = silhouette(km), sil_gmm = silhouette(gm), sil_hclust = silhouette(ward),
    ari_km_gmm = aris[1], ari_km_hc = aris[2], ari_gmm_hc = aris[3],
    mean_ari = mean(aris, na.rm = TRUE)
  )
  list(metrics = metrics, cluster = gm)
}

run_spec <- function(data, variables) {
  raw <- data[variables]
  raw <- raw[complete.cases(raw), , drop = FALSE]
  x <- scale(as.matrix(raw))
  stopifnot(all(is.finite(x)))
  distances <- dist(x)
  tree <- hclust(distances, method = "ward.D2")
  fits <- lapply(2:5, function(k) evaluate(raw, k, x, distances, tree))
  metrics <- bind_rows(lapply(fits, `[[`, "metrics"))
  selected <- which.max(metrics$mean_ari)
  groups <- fits[[selected]]$cluster
  # The third item enters model B. Both specifications classify profiles
  # using American and pan-Latino centrality relative to the scale midpoint.
  profile <- raw |>
    mutate(cluster = groups) |>
    group_by(cluster) |>
    summarise(n = n(), pct = round(n() / nrow(raw) * 100, 1),
              across(all_of(variables), mean, .names = "mean_{.col}"), .groups = "drop") |>
    mutate(orientation = case_when(
      mean_C194 >= 2.5 & mean_LA193 >= 2.5 ~ "Bicultural",
      mean_C194 >= 2.5 & mean_LA193 < 2.5 ~ "Assimilationist",
      mean_C194 < 2.5 & mean_LA193 >= 2.5 ~ "Culture Affirming",
      TRUE ~ "Demicultural"
    ))
  cat("\nVariables:", variables, "\n")
  print(metrics, row.names = FALSE)
  cat("Highest mean adjusted Rand index at k =", metrics$k[selected], "\n")
  print(as.data.frame(profile), row.names = FALSE)
  sums <- profile |> group_by(orientation) |> summarise(n = sum(n), .groups = "drop")
  print(as.data.frame(sums |> mutate(pct = round(100 * n / sum(n), 1))), row.names = FALSE)
  invisible(list(metrics = metrics, profile = profile))
}
spec_a <- run_spec(eligible, items[1:2])
spec_b <- run_spec(eligible, items)
