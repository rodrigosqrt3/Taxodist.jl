# Reference output of stats::hclust() for Taxodist.jl's port of R's
# Fortran HCLUST/HCASS2: random dissimilarities with and without ties,
# including taxonomic distances (path, reciprocal, wu_palmer, ranked-like),
# for all eight methods.
suppressMessages(pkgload::load_all("../taxodist", quiet = TRUE))
set.seed(20261124)
methods <- c("ward.D", "single", "complete", "average", "mcquitty",
             "median", "centroid", "ward.D2")

random_lineages <- function(n) {
  lins <- lapply(seq_len(n), function(i) {
    depth <- sample(2:9, 1)
    c("Biota", paste0("n", seq_len(depth), "_", sample(0:2, depth, TRUE)))
  })
  # make labels unique terminal nodes
  lins <- lapply(seq_along(lins), function(i) c(lins[[i]], paste0("T", i)))
  names(lins) <- paste0("t", seq_len(n))
  lins
}

cases <- list()
add_case <- function(kind, d) {
  d <- as.dist(d)
  attr(d, "call") <- NULL
  res <- lapply(methods, function(m) {
    h <- stats::hclust(d, method = m)
    list(method = m, merge = unname(h$merge), height = h$height, order = h$order)
  })
  cases[[length(cases) + 1L]] <<- list(
    kind = kind, n = attr(d, "Size"), dist = as.numeric(d), results = res
  )
}

for (rep in 1:12) {
  n <- sample(2:25, 1)
  # Taxonomic distances: heavy ties.
  lins <- random_lineages(n)
  res <- taxo_from_lineages(lins)
  for (metric in c("path", "reciprocal", "wu_palmer")) {
    add_case(metric, distance_matrix(res, progress = FALSE, metric = metric))
  }
}
for (rep in 1:10) {
  n <- sample(2:25, 1)
  m <- matrix(sample(1:4, n * n, TRUE), n, n)        # small integers: ties
  m <- m + t(m); diag(m) <- 0
  add_case("integers", m)
}
for (rep in 1:8) {
  n <- sample(3:20, 1)
  m <- matrix(round(runif(n * n), 1), n, n)           # one decimal: ties
  m <- (m + t(m)) / 2; diag(m) <- 0
  add_case("rounded", m)
}
for (rep in 1:8) {
  n <- sample(3:20, 1)
  x <- matrix(rnorm(n * 3), n, 3)
  add_case("euclidean", dist(x))                      # continuous
}
add_case("all_equal", matrix(1, 6, 6) - diag(6))
add_case("two", matrix(c(0, 2.5, 2.5, 0), 2, 2))
add_case("zeros", matrix(0, 5, 5))

jsonlite::write_json(
  cases, "test/fixtures/hclust_r.json",
  digits = I(17), auto_unbox = TRUE, pretty = FALSE
)
cat(length(cases), "cases\n")
