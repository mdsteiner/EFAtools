# the uncomputable-correlation abort names the offending columns

    Code
      .prepare_cor_input(dat_fct)
    Condition
      Error:
      ! The correlation matrix could not be computed from the raw data.
      x Column "item_1" is not numeric.
      i Ordinal items stored as factors or character strings are correlated with `cor_method = "poly"` ("tetra" for binary items); anything else has to be converted or dropped.

---

    Code
      .prepare_cor_input(dat_const)
    Condition
      Error:
      ! The correlation matrix could not be computed from the raw data.
      x Column "item_2" has zero variance.
      i A constant variable correlates with nothing; drop it before the analysis.

---

    Code
      .prepare_cor_input(dat_both)
    Condition
      Error:
      ! The correlation matrix could not be computed from the raw data.
      x Column "item_1" is not numeric.
      i Ordinal items stored as factors or character strings are correlated with `cor_method = "poly"` ("tetra" for binary items); anything else has to be converted or dropped.
      x Column "item_2" has zero variance.
      i A constant variable correlates with nothing; drop it before the analysis.

---

    Code
      .prepare_cor_input(cbind(c(1, 2, 3, 4), rep(2, 4), c(4, 1, 3, 2)))
    Condition
      Error:
      ! The correlation matrix could not be computed from the raw data.
      x Column "V2" has zero variance.
      i A constant variable correlates with nothing; drop it before the analysis.

---

    Code
      .prepare_cor_input(dat_lgl)
    Condition
      Error:
      ! The correlation matrix could not be computed from the raw data.
      x Column "b" has zero variance.
      i A constant variable correlates with nothing; drop it before the analysis.

---

    Code
      .prepare_cor_input(dat_inf)
    Condition
      Error:
      ! The raw data contain infinite values.
      x Column "item_2" contains infinite values.
      i An infinite value has no correlation with anything; check for a division by zero or an out-of-range missing-value code.

---

    Code
      .prepare_cor_input(matrix(c(1, 2, 3), nrow = 1))
    Condition
      Error:
      ! The correlation matrix could not be computed from the raw data.
      i Check that all columns are numeric and have non-zero variance. Correlations also need at least two observations.

---

    Code
      .prepare_cor_input(dat_lw, acov = "full")
    Condition
      Warning:
      56 of 60 rows have missing values and were removed (listwise; N = 4).
      i DWLS and `se = "sandwich"` need the covariance of the correlations, which needs complete cases. This overrides `use = "pairwise.complete.obs"`.
      i For data with missing values, use `cor_method = "fiml"`.
      Error:
      ! The correlation matrix could not be computed from the raw data.
      x Column "c" has zero variance.
      i The variance was computed on the listwise-complete rows an `acov` needs, which can be far fewer than the data supplied; either supply more complete cases or drop the constant column.

---

    Code
      .prepare_cor_input(dat_many)
    Condition
      Error:
      ! The correlation matrix could not be computed from the raw data.
      x Columns "a" and "b" are not numeric.
      i Ordinal items stored as factors or character strings are correlated with `cor_method = "poly"` ("tetra" for binary items); anything else has to be converted or dropped.
      x Columns "c1" and "c2" have zero variance.
      i A constant variable correlates with nothing; drop them before the analysis.

---

    Code
      .prepare_cor_input(dat_wide)
    Condition
      Error:
      ! The correlation matrix could not be computed from the raw data.
      x Columns "V1", "V2", "V3", "V4", "V5", and 2 more have zero variance.
      i A constant variable correlates with nothing; drop them before the analysis.

# the non-symmetric abort names the triangle that is actually empty

    Code
      .assert_cor_input(R_lower)
    Condition
      Error:
      ! `x` looks like a correlation matrix but is not symmetric.
      x Its diagonal is all ones and every entry lies in [-1, 1], but `x[i, j]` and `x[j, i]` differ.
      i Only the lower triangle carries entries; mirror it: `x[upper.tri(x)] <- t(x)[upper.tri(x)]`.

---

    Code
      .assert_cor_input(R_upper)
    Condition
      Error:
      ! `x` looks like a correlation matrix but is not symmetric.
      x Its diagonal is all ones and every entry lies in [-1, 1], but `x[i, j]` and `x[j, i]` differ.
      i Only the upper triangle carries entries; mirror it: `x[lower.tri(x)] <- t(x)[lower.tri(x)]`.

---

    Code
      .assert_cor_input(R_na)
    Condition
      Error:
      ! `x` looks like a correlation matrix but is not symmetric.
      x Every entry that is present lies in [-1, 1] and no diagonal entry departs from one, but part of the matrix is missing and `x[i, j]` and `x[j, i]` differ.
      i Only the lower triangle carries entries; mirror it: `x[upper.tri(x)] <- t(x)[upper.tri(x)]`.

---

    Code
      .assert_cor_input(R_mismatch)
    Condition
      Error:
      ! `x` looks like a correlation matrix but is not symmetric.
      x Its diagonal is all ones and every entry lies in [-1, 1], but `x[i, j]` and `x[j, i]` differ.
      i Both triangles carry entries but they disagree, so neither can be mirrored onto the other; check the entries of the pairs that differ.

---

    Code
      .assert_cor_input(R_none)
    Condition
      Error:
      ! `x` looks like a correlation matrix but is not symmetric.
      x Every entry that is present lies in [-1, 1] and no diagonal entry departs from one, but part of the matrix is missing and `x[i, j]` and `x[j, i]` differ.
      i Neither triangle carries a correlation, so there is nothing to mirror; enter the off-diagonal correlations.

---

    Code
      .assert_cor_input(R_lower, raw_only = TRUE)
    Condition
      Error:
      ! `x` looks like a (non-symmetric) correlation matrix, not a data frame/matrix of raw data.
      x Its diagonal is all ones and every entry lies in [-1, 1], but `x[i, j]` and `x[j, i]` differ.
      i Supply the raw observations the correlation matrix was computed from.

# a singular matrix aborts unless the check is disabled

    Code
      .prepare_cor_input(sing_cor, N = sing_N)
    Condition
      Error:
      ! The correlation matrix is singular; no further analyses are performed.
      i Use `efa_screen()`, which reports the variables responsible.

---

    Code
      suppressMessages(.prepare_cor_input(GRiPS_raw[1:4, ]))
    Condition
      Error:
      ! The correlation matrix is singular; no further analyses are performed.
      i With N = 4 and 8 variables the correlation matrix cannot have full rank. N must be larger than the number of variables.

---

    Code
      suppressMessages(.prepare_cor_input(GRiPS_raw[1:8, ]))
    Condition
      Error:
      ! The correlation matrix is singular; no further analyses are performed.
      i With N = 8 and 8 variables the correlation matrix cannot have full rank. N must be larger than the number of variables.

# an efa_simulate() result as input points to its data

    Code
      efa_fit(one, n_factors = 1)
    Condition
      Error in `efa_fit()`:
      ! `x` must be a correlation matrix or a data frame/matrix of raw data.
      x You supplied an <efa_simulated> object.
      i Use its data, `x$data`.

---

    Code
      efa_parallel(several)
    Condition
      Error in `efa_parallel()`:
      ! `x` must be `NULL`, a correlation matrix, or a data frame/matrix of raw data.
      x You supplied an <efa_simulated> object.
      i Use one of its datasets, for example `x$data[[1]]`.

---

    Code
      efa_kmo(pop)
    Condition
      Error in `efa_kmo()`:
      ! `x` must be a correlation matrix or a data frame/matrix of raw data.
      x You supplied an <efa_simulated> object.
      i It contains no data (`return_pop = TRUE`). Use its population correlation matrix, `x$population`.

---

    Code
      efa_cd(pop)
    Condition
      Error in `efa_cd()`:
      ! `x` must be a data frame/matrix of raw data.
      x You supplied an <efa_simulated> object.
      i It contains no data (`return_pop = TRUE`). Simulate data with `return_pop = FALSE`.

---

    Code
      efa_item_analysis(one)
    Condition
      Error in `efa_item_analysis()`:
      ! `x` must be raw item data (a data frame or a matrix) or an `efa_fit()` solution.
      x You supplied an <efa_simulated> object.
      i Use its data, `x$data`.

# an unusable column is named also when the data have missing values

    Code
      .prepare_cor_input(all_causes)
    Condition
      Error:
      ! The correlation matrix could not be computed from the raw data.
      x Column "text" is not numeric.
      i Ordinal items stored as factors or character strings are correlated with `cor_method = "poly"` ("tetra" for binary items); anything else has to be converted or dropped.
      x Column "const" has zero variance.
      i A constant variable correlates with nothing; drop it before the analysis.
      x Column "empty" has no observed values.
      i Drop it before the analysis.

---

    Code
      .prepare_cor_input(empty, cor_method = "poly")
    Condition
      Error:
      ! Polychoric correlations need at least two response categories per variable.
      x Variable "empty" has no observed values.

---

    Code
      .prepare_cor_input(no_case, use = "complete.obs")
    Condition
      Error:
      ! The correlation matrix could not be computed from the raw data because of missing values.
      i Adjust `use` (e.g. "pairwise.complete.obs") or supply data with fewer missing values.

# a variable pair without usable cases is named

    Code
      .prepare_cor_input(dat)
    Condition
      Error:
      ! The correlation could not be computed for 1 variable pair.
      x Affected pair: "filter-follow".
      i The cases with values on both variables are too few, or one of the variables has the same value in all of them. This occurs, for example, if a question was asked only after one of the answers to another question.
      i Remove one variable of the pair.

---

    Code
      .prepare_cor_input(unname(as.matrix(no_overlap)))
    Condition
      Error:
      ! The correlation could not be computed for 1 variable pair.
      x Affected pair: "V1-V2".
      i The cases with values on both variables are too few, or one of the variables has the same value in all of them. This occurs, for example, if a question was asked only after one of the answers to another question.
      i Remove one variable of the pair.

---

    Code
      .prepare_cor_input(data.frame(a = c(1, NA, NA)))
    Condition
      Error:
      ! The correlation matrix could not be computed from the raw data because of missing values.
      i Adjust `use` (e.g. "pairwise.complete.obs") or supply data with fewer missing values.

