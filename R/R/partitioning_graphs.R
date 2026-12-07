# =============================================================================
# partitioning_graphs.R
#
# Spatial graph topology and weighting matrices. Port of
# Tethys/src/partitioning/spatial_graphs.jl. Graphs are represented as
# adjacency matrices; `Matrix` is used for sparse output when available.
# =============================================================================

.as_coord_matrix <- function(coords) {
  if (is.data.frame(coords)) return(as.matrix(coords[, 1:2, drop = FALSE]))
  if (is.matrix(coords)) return(coords[, 1:2, drop = FALSE])
  if (is.list(coords)) {
    return(do.call(rbind, lapply(coords, function(p) as.numeric(p[1:2]))))
  }
  stop("Coordinates must be a two-column matrix, data frame, or list of pairs.",
       call. = FALSE)
}

.graph_components <- function(W) {
  n <- nrow(W)
  visited <- rep(FALSE, n)
  comps <- list()
  for (i in seq_len(n)) {
    if (visited[i]) next
    queue <- i
    visited[i] <- TRUE
    comp <- integer()
    while (length(queue) > 0L) {
      u <- queue[1]
      queue <- queue[-1]
      comp <- c(comp, u)
      neighbours <- which(W[u, ] != 0 & !visited)
      if (length(neighbours) > 0L) {
        visited[neighbours] <- TRUE
        queue <- c(queue, neighbours)
      }
    }
    comps[[length(comps) + 1L]] <- sort(comp)
  }
  comps
}

#' Transform an adjacency matrix into a standard weighting scheme.
#'
#' Styles: `binary`, `row_standardized` (alias `row_norm`), and
#' `variance_stabilized`.
#' @export
spatial_weights_matrix <- function(W, style = "binary") {
  if (!is.null(attr(W, "coords"))) W <- attr(W, "coords")
  if (is.matrix(W) && nrow(W) != ncol(W)) {
    stop("An adjacency matrix must be square; pass coordinates separately.",
         call. = FALSE)
  }
  W <- as.matrix(W)
  if (style == "binary") return(matrix(as.numeric(W), nrow(W)))
  row_sums <- rowSums(W)
  if (style %in% c("row_standardized", "row_norm")) {
    inv <- ifelse(row_sums > 0, 1 / row_sums, 0)
    return(diag(inv, nrow(W)) %*% W)
  }
  if (style == "variance_stabilized") {
    inv <- ifelse(row_sums > 0, 1 / sqrt(row_sums), 0)
    return(diag(inv, nrow(W)) %*% W)
  }
  stop(sprintf("Unknown spatial weighting style: %s. Choose binary, row_standardized, or variance_stabilized.",
               style), call. = FALSE)
}

#' k-nearest-neighbour adjacency from coordinates.
#' @export
spatial_knn_graph <- function(coords, k) {
  pts <- .as_coord_matrix(coords)
  n <- nrow(pts)
  k_adj <- min(as.integer(k), n - 1L)
  W <- matrix(0.0, n, n)
  if (k_adj < 1L) return(list(g = W, W = W))
  if (requireNamespace("FNN", quietly = TRUE)) {
    nn <- FNN::get.knn(pts, k = k_adj)$nn.index
  } else {
    d <- as.matrix(stats::dist(pts))
    nn <- t(apply(d, 1, function(row) order(row)[2:(k_adj + 1L)]))
  }
  for (i in seq_len(n)) W[i, nn[i, ]] <- 1.0
  list(g = W, W = W)
}

#' Distance-threshold adjacency from coordinates.
#' @export
spatial_radius_graph <- function(coords, radius) {
  pts <- .as_coord_matrix(coords)
  n <- nrow(pts)
  d <- as.matrix(stats::dist(pts))
  W <- (d <= as.numeric(radius)) * 1.0
  diag(W) <- 0.0
  list(g = W, W = W)
}

#' Add minimal bridging edges so a spatial graph is connected.
#' @export
ensure_connected <- function(g, centroids) {
  comps <- .graph_components(g)
  if (length(comps) <= 1L) return(g)
  cent <- .as_coord_matrix(centroids)
  n_nodes <- nrow(cent)
  for (comp in comps) {
    outside <- setdiff(seq_len(n_nodes), comp)
    if (length(outside) == 0L) next
    best <- c(Inf, 0L, 0L)
    for (u in comp) {
      d <- sqrt(rowSums((cent[outside, , drop = FALSE] -
                           matrix(cent[u, ], nrow = length(outside), ncol = 2,
                                  byrow = TRUE))^2))
      j <- which.min(d)
      if (d[j] < best[1]) best <- c(d[j], u, outside[j])
    }
    if (best[2] != 0L && best[3] != 0L && g[best[2], best[3]] == 0) {
      g[best[2], best[3]] <- 1; g[best[3], best[2]] <- 1
    }
  }
  comps <- .graph_components(g)
  while (length(comps) > 1L) {
    comp_cent <- do.call(rbind, lapply(comps, function(c) colMeans(cent[c, , drop = FALSE])))
    d <- as.matrix(stats::dist(comp_cent))
    d[1, 1] <- Inf
    target <- which.min(d[1, ])
    u <- comps[[1]][1]; v <- comps[[target]][1]
    g[u, v] <- 1; g[v, u] <- 1
    comps <- .graph_components(g)
  }
  g
}

#' BYM2 scaling factor from an adjacency matrix.
#' @export
scaling_factor_bym2 <- function(W) {
  if (nrow(W) != ncol(W)) stop("Adjacency matrix W must be square.", call. = FALSE)
  Q <- diag(rowSums(W)) - W
  ev <- eigen((Q + t(Q)) / 2, symmetric = TRUE, only.values = TRUE)$values
  ev <- ev[ev > 1e-12]
  if (length(ev) == 0L) return(1.0)
  exp(-mean(log(ev)))
}

#' Convert an adjacency matrix to a neighbour list.
#' @export
adjacency_matrix_to_nb <- function(W) {
  lapply(seq_len(nrow(W)), function(i) which(W[i, ] != 0))
}

#' Convert a neighbour list to a dense binary adjacency matrix.
#' @export
nb_to_adjacency_matrix <- function(nb) {
  n <- length(nb)
  W <- matrix(0.0, n, n)
  for (i in seq_len(n)) {
    for (j in nb[[i]]) if (j <= n) W[i, j] <- 1.0
  }
  W
}

#' Undirected edge endpoints and BYM2 scaling factor from a neighbour list.
#' @export
nodes <- function(adj) {
  n1 <- integer(); n2 <- integer()
  for (i in seq_along(adj)) {
    for (k in adj[[i]]) {
      if (i < k) { n1 <- c(n1, i); n2 <- c(n2, k) }
    }
  }
  W <- matrix(0.0, length(adj), length(adj))
  if (length(n1)) { W[cbind(n1, n2)] <- 1; W[cbind(n2, n1)] <- 1 }
  list(node1 = n1, node2 = n2, scalefactor = scaling_factor_bym2(W))
}

#' Spatial graph from centroids and an edge list.
#' @export
get_spatial_graph <- function(centroids, adjacency_edges) {
  n <- length(centroids)
  W <- matrix(0.0, n, n)
  keys <- vapply(centroids, function(c) paste(c[1], c[2], sep = "|"), character(1))
  for (edge in adjacency_edges) {
    e1 <- edge[[1]]; e2 <- edge[[2]]
    xi <- match(paste(e1[1], e1[2], sep = "|"), keys)
    yi <- match(paste(e2[1], e2[2], sep = "|"), keys)
    if (!is.na(xi) && !is.na(yi)) { W[xi, yi] <- 1; W[yi, xi] <- 1 }
  }
  W
}

#' Analytical lattice adjacency matrix with queen or rook contiguity.
#' @export
libgeos_lattice_adjacency_matrix <- function(rows, cols, contiguity = "queen") {
  rows <- as.integer(rows); cols <- as.integer(cols)
  n <- rows * cols
  idx <- function(r, c) (r - 1L) * cols + c
  ii <- integer(); jj <- integer()
  add <- function(u, v) { ii <<- c(ii, u); jj <<- c(jj, v) }
  for (r in seq_len(rows)) for (c in seq_len(cols)) {
    u <- idx(r, c)
    if (r > 1L) add(u, idx(r - 1L, c))
    if (r < rows) add(u, idx(r + 1L, c))
    if (c > 1L) add(u, idx(r, c - 1L))
    if (c < cols) add(u, idx(r, c + 1L))
    if (contiguity == "queen") {
      if (r > 1L && c > 1L) add(u, idx(r - 1L, c - 1L))
      if (r > 1L && c < cols) add(u, idx(r - 1L, c + 1L))
      if (r < rows && c > 1L) add(u, idx(r + 1L, c - 1L))
      if (r < rows && c < cols) add(u, idx(r + 1L, c + 1L))
    }
  }
  if (requireNamespace("Matrix", quietly = TRUE)) {
    return(Matrix::sparseMatrix(i = ii, j = jj, x = 1, dims = c(n, n)))
  }
  W <- matrix(0.0, n, n)
  W[cbind(ii, jj)] <- 1.0
  W
}

#' Graph connectivity summary.
#' @export
check_connectivity <- function(g) {
  comps <- .graph_components(as.matrix(g))
  list(is_connected = length(comps) == 1L, n_components = length(comps),
       components = comps)
}

#' Summary density metrics for an areal-units object.
#' @export
calculate_metrics <- function(au_obj) {
  pts <- cbind(as.numeric(au_obj$s_x), as.numeric(au_obj$s_y))
  cent <- .as_coord_matrix(au_obj$centroids)
  assign <- apply(pts, 1, function(p) {
    which.min(rowSums((cent - matrix(p, nrow = nrow(cent), ncol = 2, byrow = TRUE))^2))
  })
  counts <- tabulate(assign, nbins = nrow(cent))
  counts <- counts[!is.na(counts)]
  if (length(counts) == 0L) {
    return(list(mean_density = NaN, sd_density = NaN, cv_density = NaN))
  }
  m <- mean(counts); s <- stats::sd(counts)
  list(mean_density = m, sd_density = s, cv_density = s / (m + 1e-9))
}

#' Extract edge pairs and node degrees from a graph or adjacency matrix.
#' @export
extract_graph_edges_and_degrees <- function(g, S = 0L) {
  if (is.null(g)) {
    n <- max(0L, as.integer(S))
    return(list(edges = data.frame(src = integer(), dst = integer()),
                degrees = integer(n)))
  }
  if (inherits(g, "Matrix")) {
    entries <- summary(g)
    i_all <- entries$i; j_all <- entries$j
    sym <- nrow(g) == ncol(g) && isSymmetric(g)
  } else {
    m <- as.matrix(g)
    entries <- which(m != 0, arr.ind = TRUE)
    i_all <- entries[, 1]; j_all <- entries[, 2]
    sym <- nrow(m) == ncol(m) && isSymmetric(m)
  }
  n_target <- if (S > 0L) as.integer(S) else max(j_all, i_all, 0L)
  degrees <- integer(n_target)
  src <- integer(); dst <- integer()
  for (k in seq_along(j_all)) {
    j <- j_all[k]; i <- i_all[k]
    if (j <= n_target) degrees[j] <- degrees[j] + 1L
    if (i <= n_target) {
      if (i > j || !sym) { src <- c(src, j); dst <- c(dst, i) }
    }
  }
  list(edges = data.frame(src = src, dst = dst), degrees = degrees)
}
