# the same items in another order are an error

    Code
      efa_compare(L, L[4:1, ])
    Condition
      Error in `efa_compare()`:
      ! `x` and `y` have the same items in a different order.
      i Put the rows of the loading matrices in the same order, for example `y[rownames(x), , drop = FALSE]`.
    Code
      efa_compare(v, rev(v))
    Condition
      Error in `efa_compare()`:
      ! `x` and `y` have the same items in a different order.
      i Set `reorder = "names"` to match the values by name.
    Code
      efa_compare(L[c(1, 1, 2), ], L[c(1, 2, 1), ])
    Condition
      Error in `efa_compare()`:
      ! `x` and `y` have the same items in a different order.
      i Some item names occur more than once. Give every item its own name first.

# na.rm = TRUE reorders by congruence on the rows without missing values

    Code
      efa_compare(x, y_few, na.rm = TRUE, plot = FALSE)
    Condition
      Error in `efa_compare()`:
      ! Too few rows without missing values to reorder columns by congruence.
      x 3 rows have no missing values. The match needs more rows than the 3 columns.
      i Try another reordering method.
    Code
      efa_compare(x[, 1:2], y_one, na.rm = TRUE, plot = FALSE)
    Condition
      Error in `efa_compare()`:
      ! Too few rows without missing values to reorder columns by congruence.
      x 1 row has no missing values. The match needs more rows than the 2 columns.
      i Try another reordering method.

# print output is stable

    Code
      print(matr)
    Output
      
      -- Summary statistics ----------------------------------------------------------
      
      Mean [min, max] absolute difference:  .2500 [ .0000, 1.0000]
      Median absolute difference:  .0000
      Root mean squared distance (RMSE):  .5000
      Max decimals where all numbers agree in absolute value: none
      Minimum number of decimals provided: 0
      Differing indicator-to-factor correspondences: 1 (highest loading),
        0 (all |loadings| >= 0.3)
      
      -- Elementwise differences -----------------------------------------------------
      
      Differences: x - y.
      
            F1     F2
      V1  .0000   .0000
      V2  .0000  1.0000

---

    Code
      print(int)
    Output
      
      -- Summary statistics ----------------------------------------------------------
      
      Mean [min, max] absolute difference:  .0000 [ .0000,  .0000]
      Median absolute difference:  .0000
      Root mean squared distance (RMSE):  .0000
      Max decimals where all numbers agree in absolute value: 0
      Minimum number of decimals provided: 0
      
      -- Elementwise differences -----------------------------------------------------
      
      Differences: x - y.
      
      V1   .0000
      V2   .0000
      V3   .0000
      V4   .0000
      V5   .0000
      V6   .0000
      V7   .0000
      V8   .0000
      V9   .0000
      V10  .0000

