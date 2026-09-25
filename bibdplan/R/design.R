#' Parameters of the smallest BIBD for v treatments in blocks of size k
#'
#' Returns the smallest lambda for which the necessary conditions
#' b k = v r and r (k - 1) = lambda (v - 1) have integer solutions, with the
#' implied b, r and efficiency factor E = lambda v / (r k).
#'
#' @param v number of systems (treatments).
#' @param k number of systems per learner or group (block size), 2 <= k < v.
#' @return a named numeric vector (v, b, r, k, lambda, E).
#' @export
bibd_parameters <- function(v, k) {
  stopifnot(k >= 2, k < v)
  for (lambda in 1:1000) {
    r <- lambda * (v - 1) / (k - 1)
    b <- v * r / k
    if (r == round(r) && b == round(b) && b >= v)
      return(c(v = v, b = b, r = r, k = k, lambda = lambda, E = lambda * v / (r * k)))
  }
  stop("no BIBD parameters found")
}

#' Check that a set of blocks is a BIBD
#'
#' @param blocks integer matrix, one row per block, entries in 1..v.
#' @param v number of treatments.
#' @return TRUE if every treatment occurs equally often and every pair of
#'   treatments occurs together equally often.
#' @export
is_bibd <- function(blocks, v = max(blocks)) {
  N <- matrix(0, v, nrow(blocks))
  for (j in seq_len(nrow(blocks))) N[blocks[j, ], j] <- 1
  if (any(colSums(N) != ncol(blocks))) return(FALSE)
  NN <- N %*% t(N)
  length(unique(diag(NN))) == 1 && length(unique(NN[upper.tri(NN)])) == 1
}

# Order the blocks so that every treatment appears as evenly as possible in each
# position (a Youden-type arrangement). Random-restart local search; for a
# symmetric BIBD this reaches exact balance.
order_positions <- function(blocks, v, tries = 200, iters = 2000) {
  k <- ncol(blocks)
  imbalance <- function(B) {
    cnt <- sapply(1:k, function(p) tabulate(B[, p], v))
    sum((cnt - nrow(B) / v)^2)
  }
  best <- blocks; best_val <- imbalance(blocks)
  for (t in seq_len(tries)) {
    B <- t(apply(blocks, 1, function(x) x[sample(k)]))
    val <- imbalance(B)
    for (i in seq_len(iters)) {
      j <- sample(nrow(B), 1); sw <- sample(k, 2)
      B2 <- B; B2[j, sw] <- B2[j, rev(sw)]
      v2 <- imbalance(B2)
      if (v2 <= val) { B <- B2; val <- v2 }
      if (val < 1e-9) break
    }
    if (val < best_val) { best <- B; best_val <- val }
    if (best_val < 1e-9) break
  }
  attr(best, "position_imbalance") <- best_val
  best
}

all_perms <- function(x) {
  if (length(x) <= 1) return(matrix(x, 1))
  do.call(rbind, lapply(seq_along(x), function(i) cbind(x[i], all_perms(x[-i]))))
}

#' Build a design for comparing v systems with k per unit
#'
#' @param v number of systems.
#' @param k systems per unit (learner or group).
#' @param n_units number of units (learners or groups) to allocate.
#' @param type "bibd_position" (BIBD, blocks ordered to balance the position of
#'   use), "bibd_allorders" (BIBD, each block used in all k! orders; n_units must
#'   be a multiple of b k!), or "random" (k random systems in random order per unit).
#' @param blocks optional matrix of BIBD blocks; if NULL one is searched with
#'   crossdes::find.BIB and checked with is_bibd().
#' @return an integer matrix with one row per unit giving the systems in order of
#'   use, with attributes type and, for BIBD types, blocks and parameters.
#' @export
make_design <- function(v, k, n_units, type = c("bibd_position", "bibd_allorders", "random"),
                        blocks = NULL) {
  type <- match.arg(type)
  if (type == "random") {
    seqs <- t(replicate(n_units, sample.int(v, k)))
    attr(seqs, "type") <- type
    return(seqs)
  }
  par <- bibd_parameters(v, k)
  if (is.null(blocks)) {
    found <- FALSE
    for (attempt in 1:20) {
      blocks <- suppressWarnings(crossdes::find.BIB(v, par[["b"]], k))
      if (is_bibd(blocks, v)) { found <- TRUE; break }
    }
    if (!found) stop("find.BIB did not return a BIBD; supply 'blocks'")
  }
  stopifnot(is_bibd(blocks, v))
  b <- nrow(blocks)
  if (type == "bibd_position") {
    if (n_units %% b != 0) stop("n_units must be a multiple of b = ", b)
    ord <- order_positions(blocks, v)
    seqs <- ord[rep(seq_len(b), n_units / b), , drop = FALSE]
  } else {
    per <- all_perms(seq_len(k)); np <- nrow(per)
    if (n_units %% (b * np) != 0) stop("n_units must be a multiple of b * k! = ", b * np)
    one <- do.call(rbind, lapply(seq_len(b), function(j) t(apply(per, 1, function(p) blocks[j, p]))))
    seqs <- one[rep(seq_len(nrow(one)), n_units / nrow(one)), , drop = FALSE]
  }
  attr(seqs, "type") <- type; attr(seqs, "blocks") <- blocks; attr(seqs, "parameters") <- par
  seqs
}
