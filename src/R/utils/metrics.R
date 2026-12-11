# =============================================================================
# metrics.R — Agreement metrics shared by the analysis scripts
# =============================================================================

#' Adjusted Rand Index between two partitions of the same cells
#'
#' Hubert and Arabie (1985) from the contingency table. Returns 1 when both
#' partitions are trivial and identical (the index is otherwise 0/0).
#'
#' @param x,y Vectors of cluster labels of equal length, cells in the same order
adjustedRandIndex <- function(x, y) {
  tab <- table(x, y)
  a   <- sum(choose(tab, 2))
  b   <- sum(choose(rowSums(tab), 2))
  cc  <- sum(choose(colSums(tab), 2))
  n   <- sum(tab); d <- choose(n, 2)
  expected <- b * cc / d; max_val <- (b + cc) / 2
  if (max_val == expected) return(1)
  (a - expected) / (max_val - expected)
}

#' Per-component signs that align embedding `eb` with embedding `ea`
#'
#' Singular vectors are defined up to sign, so two PCAs of the same data can
#' differ by a flip of whole components. Returns +1 / -1 per column.
pc_signs <- function(ea, eb) {
  signs <- sign(colSums(ea * eb))
  signs[signs == 0] <- 1
  signs
}

#' Largest absolute difference per component after sign alignment
per_pc_drift <- function(ea, eb) {
  apply(abs(ea - sweep(eb, 2, pc_signs(ea, eb), "*")), 2, max)
}
