# Unit tests for .array_reorder() (R/averaging.R), which aligns each efa_average()
# replicate's factors to a common column order and sign before they are averaged.
# Inputs are small arrays with a known permutation, so both the reordered output
# and the optimality of the chosen permutation can be asserted exactly.

# Three solutions with a simple structure (six items per factor). The third has factors
# 1 and 2 swapped, and its new factor 2 reflected.
B <- kronecker(diag(3), matrix(.6, 6, 1))
L_in <- array(c(B, B, B[, c(2, 1, 3)] %*% diag(c(1, -1, 1))), c(18, 3, 3))
corres_in <- array(as.numeric(abs(L_in) > .3), dim(L_in))
va_in <- array(c(rep(c(.2, .3, .4), each = 3), rep(c(.2, .3, .4), each = 3),
                 rep(c(.3, .2, .4), each = 3)), c(3, 3, 3))
Phi <- matrix(c(1, .3, .4, .3, 1, .2, .4, .2, 1), 3)

arr_re_NA <- .array_reorder(L = L_in, vars_accounted = va_in, L_corres = corres_in,
                            phi = NA, extract_phi = FALSE, n_factors = 3)
arr_re <- .array_reorder(L = L_in, vars_accounted = va_in, L_corres = corres_in,
                         phi = array(Phi, c(3, 3, 3)), extract_phi = TRUE, n_factors = 3)

test_that(".array_reorder works", {
  for (res in list(arr_re_NA, arr_re)) {
    expect_named(res, c("L", "L_corres", "phi", "vars_accounted"))
    expect_equal(res$L, array(B, c(18, 3, 3)))
    expect_equal(res$L_corres, array(as.numeric(B > .3), c(18, 3, 3)))
    expect_equal(res$vars_accounted, array(rep(c(.2, .3, .4), each = 3), c(3, 3, 3)))
  }
  expect_equal(arr_re_NA$phi, NA)
  # The third Phi follows the swap and the reflection of its factors.
  expect_equal(arr_re$phi,
               array(c(Phi, Phi, 1, -.3, -.2, -.3, 1, .4, -.2, .4, 1), c(3, 3, 3)))
})

test_that(".array_reorder uses an optimal permutation alignment", {
  # Two solutions engineered so that a greedy per-row congruence match maps both
  # target factors 1 and 3 onto source column 1 (order 1, 2, 1): column 1 would
  # be duplicated and column 3 dropped, corrupting the average. The optimal
  # (linear-sum-assignment) alignment instead recovers the true permutation.
  L1 <- cbind(c(.9, .8, 0, 0, 0, 0),
              c(0, 0, .9, .8, 0, 0),
              c(0, 0, 0, 0, .9, .8))
  Ln <- cbind(c(.2, .1, 0, 0, .9, .8),
              c(0, 0, .9, .8, 0, 0),
              c(0, 0, 0, 0, .2, .1))

  # A greedy which.max alignment collapses to a non-permutation.
  greedy_order <- apply(abs(.congruence_matrix(L1, Ln)), 1,
                        which.max)
  expect_equal(greedy_order, c(1, 2, 1))

  L_arr <- array(c(L1, Ln), dim = c(6, 3, 2))
  corres_arr <- array(as.numeric(abs(c(L1, Ln)) > .3), dim = c(6, 3, 2))
  va_arr <- array(1, dim = c(3, 3, 2))

  res <- .array_reorder(vars_accounted = va_arr, L = L_arr, L_corres = corres_arr,
                        phi = NA, extract_phi = FALSE, n_factors = 3)

  aligned <- res$L[, , 2]
  # All three source factors are retained (no duplicated/dropped column) ...
  expect_equal(nrow(unique(round(t(aligned), 8))), 3)
  # ... and the recovered order is the true permutation, leaving Ln in place.
  expect_equal(aligned, Ln)
})


rm(B, L_in, corres_in, va_in, Phi, arr_re_NA, arr_re)
