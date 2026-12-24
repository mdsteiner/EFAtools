# efa_group guards its inputs with classed conditions

    Code
      efa_group(one, n_factors = 1)
    Condition
      Error in `efa_group()`:
      ! `x` must be raw data (with `groups`) or a named list of per-group data sets.
      x You supplied an <efa_simulated> object.
      i Use its data, `x$data`, with a `groups` vector.

---

    Code
      efa_group(several, n_factors = 1)
    Condition
      Error in `efa_group()`:
      ! `x` must be raw data (with `groups`) or a named list of per-group data sets.
      x You supplied an <efa_simulated> object.
      i Use its data sets as the groups: `x$data`.

---

    Code
      efa_group(pop, n_factors = 1)
    Condition
      Error in `efa_group()`:
      ! `x` must be raw data (with `groups`) or a named list of per-group data sets.
      x You supplied an <efa_simulated> object.
      i It contains no data (`return_pop = TRUE`). Simulate data with `return_pop = FALSE`.

# a failing group names the group and hands the cause on unaltered

    Code
      cat(conditionMessage(e))
    Output
      The `efa_fit()` fit failed for group "a".
      Caused by error:
      ! `estimator = "DWLS"` requires a polychoric asymptotic covariance.
      x You supplied a correlation matrix, so no asymptotic covariance can be estimated.
      i Supply raw ordinal data with `cor_method = "poly"` or `"tetra"`.

# print and format render the efa_group report

    Code
      print(mg)
    Output
      -- Multigroup exploratory factor analysis --------------------------------------
      
      2 groups (age_6_8, age_14_19) · 3 factors · PAF extraction · varimax rotation
      Aligned to a symmetric consensus target.
      N: age_6_8 = 825, age_14_19 = 1685
      
      -- Factor congruence -----------------------------------------------------------
      
      Tucker's congruence between the aligned group loadings (matched factors):
      
                             F1 F2 F3
      age_6_8 vs age_14_19 <num> <num> <num>
      
      -- Loading differences ---------------------------------------------------------
      
      Absolute loading differences by group pair:
      
                            mean   max  rmse  flagged
      age_6_8 vs age_14_19 <num> <num> <num> <flagged>
      
      Flagged cells (|Δ| ≥ <num>), the 10 largest of <n> (all in `$flags`):
      
                             item   factor   diff
      <cell>
      <cell>
      <cell>
      <cell>
      <cell>
      <cell>
      <cell>
      <cell>
      <cell>
      <cell>
      
      Differences: first group minus second group.
      The flags show only the size of a difference, not its sampling error. For a
      test, use raw data and `b_boot`.
      
      -- Factor similarity -----------------------------------------------------------
      
      Congruence bands (Lorenzo-Seva & ten Berge, 2006: ≥ <num> equal, ≥ <num> fair):
      
                              F1 F2 F3
      age_6_8 vs age_14_19  equal  equal  equal

---

    Code
      print(mg_ident)
    Output
      -- Multigroup exploratory factor analysis --------------------------------------
      
      3 groups (a, b, c) · 2 factors · PAF extraction · varimax rotation
      Aligned to a symmetric consensus target.
      N: a = 500, b = 500, c = 500
      
      -- Factor congruence -----------------------------------------------------------
      
      Tucker's congruence between the aligned group loadings (matched factors):
      
                F1 F2
      a vs b <num> <num>
      a vs c <num> <num>
      b vs c <num> <num>
      
      -- Loading differences ---------------------------------------------------------
      
      Absolute loading differences by group pair:
      
              mean   max  rmse  flagged
      a vs b <num> <num> <num> <flagged>
      a vs c <num> <num> <num> <flagged>
      b vs c <num> <num> <num> <flagged>
      
      No cell is flagged (|Δ| ≥ <num>).
      
      -- Factor similarity -----------------------------------------------------------
      
      Congruence bands (Lorenzo-Seva & ten Berge, 2006: ≥ <num> equal, ≥ <num> fair):
      
                F1 F2
      a vs b  equal  equal
      a vs c  equal  equal
      b vs c  equal  equal

---

    Code
      print(mg_ob)
    Output
      -- Multigroup exploratory factor analysis --------------------------------------
      
      2 groups (age_6_8, age_14_19) · 3 factors · PAF extraction · promax rotation
      Aligned to reference group age_6_8.
      N: age_6_8 = 825, age_14_19 = 1685
      
      -- Factor congruence -----------------------------------------------------------
      
      Tucker's congruence between the aligned group loadings (matched factors):
      
                             F1 F2 F3
      age_6_8 vs age_14_19 <num> <num> <num>
      
      -- Loading differences ---------------------------------------------------------
      
      Absolute loading differences by group pair:
      
                            mean   max  rmse  flagged
      age_6_8 vs age_14_19 <num> <num> <num> <flagged>
      
      Flagged cells (|Δ| ≥ <num>), the 10 largest of <n> (all in `$flags`):
      
                             item   factor   diff
      <cell>
      <cell>
      <cell>
      <cell>
      <cell>
      <cell>
      <cell>
      <cell>
      <cell>
      <cell>
      
      Differences: first group minus second group.
      The flags show only the size of a difference, not its sampling error. For a
      test, use raw data and `b_boot`.

# print reports the bootstrap congruence intervals and verdicts

    Code
      print(mg)
    Output
      -- Multigroup exploratory factor analysis --------------------------------------
      
      2 groups (g1, g2) · 1 factor · PAF extraction · unrotated
      Aligned to a symmetric consensus target.
      N: g1 = 405, g2 = 405
      
      -- Factor congruence -----------------------------------------------------------
      
      Tucker's congruence between the aligned group loadings (matched factors), with
      95% bootstrap confidence intervals (50 replicates):
      
                        F1
      g1 vs g2 <num> [ <num>, <num>]
      
      -- Loading differences ---------------------------------------------------------
      
      Absolute loading differences by group pair:
      
                mean   max  rmse  flagged
      g1 vs g2 <num> <num> <num> <flagged>
      
      No cell is flagged (|Δ| ≥ <num> and Benjamini-Hochberg adjusted bootstrap p <
       <num>).
      
      -- Factor similarity -----------------------------------------------------------
      
      Congruence bands (Lorenzo-Seva & ten Berge, 2006: ≥ <num> equal, ≥ <num> fair):
      
                  F1
      g1 vs g2  equal

# print points out an 'equal' verdict that rests on scale-invariance

    Code
      print(mg)
    Output
      -- Multigroup exploratory factor analysis --------------------------------------
      
      2 groups (g1, g2) · 2 factors · PAF extraction · varimax rotation
      Aligned to a symmetric consensus target.
      N: g1 = 500, g2 = 500
      
      -- Factor congruence -----------------------------------------------------------
      
      Tucker's congruence between the aligned group loadings (matched factors):
      
                  F1 F2
      g1 vs g2 <num> <num>
      
      -- Loading differences ---------------------------------------------------------
      
      Absolute loading differences by group pair:
      
                mean   max  rmse  flagged
      g1 vs g2 <num> <num> <num> <flagged>
      
      Flagged cells (|Δ| ≥ <num>):
      
                item  factor  diff
      <cell>
      <cell>
      <cell>
      <cell>
      <cell>
      <cell>
      
      Differences: first group minus second group.
      The flags show only the size of a difference, not its sampling error. For a
      test, use raw data and `b_boot`.
      
      -- Factor similarity -----------------------------------------------------------
      
      Congruence bands (Lorenzo-Seva & ten Berge, 2006: ≥ <num> equal, ≥ <num> fair):
      
                  F1 F2
      g1 vs g2  equal  equal
      
      i Every factor is graded "equal" while the aligned loadings differ by up to
       <num> on average: Tucker's congruence does not change when a factor's loadings
      are multiplied by a constant, so read the verdicts together with `$diffs`.

# the report wraps its header to the console width

    Code
      print(mg)
    Output
      -- Multigroup exploratory factor analysis ------------------
      
      4 groups (age_6_8, age_9_13, age_14_19, age_20_39) · 3
        factors · PAF extraction · varimax rotation
      Aligned to a symmetric consensus target.
      N: age_6_8 = 825, age_9_13 = 1572, age_14_19 = 1685,
        age_20_39 = 1251
      
      -- Factor congruence ---------------------------------------
      
      Tucker's congruence between the aligned group loadings
      (matched factors):
      
                               F1 F2 F3
      age_6_8 vs age_9_13 <num> <num> <num>
      age_6_8 vs age_14_19 <num> <num> <num>
      age_6_8 vs age_20_39 <num> <num> <num>
      age_9_13 vs age_14_19 <num> <num> <num>
      age_9_13 vs age_20_39 <num> <num> <num>
      age_14_19 vs age_20_39 <num> <num> <num>
      
      -- Loading differences -------------------------------------
      
      Absolute loading differences by group pair:
      
                              mean   max  rmse  flagged
      age_6_8 vs age_9_13 <num> <num> <num> <flagged>
      age_6_8 vs age_14_19 <num> <num> <num> <flagged>
      age_6_8 vs age_20_39 <num> <num> <num> <flagged>
      age_9_13 vs age_14_19 <num> <num> <num> <flagged>
      age_9_13 vs age_20_39 <num> <num> <num> <flagged>
      age_14_19 vs age_20_39 <num> <num> <num> <flagged>
      
      Flagged cells (|Δ| ≥ <num>), the 10 largest of <n> (all in
      `$flags`):
      
                              item   factor   diff
      <cell>
      <cell>
      <cell>
      <cell>
      <cell>
      <cell>
      <cell>
      <cell>
      <cell>
      <cell>
      
      Differences: first group minus second group.
      The flags show only the size of a difference, not its
      sampling error. For a test, use raw data and `b_boot`.
      
      -- Factor similarity ---------------------------------------
      
      Congruence bands (Lorenzo-Seva & ten Berge, 2006: ≥ <num>
      equal, ≥ <num> fair):
      
                                F1 F2 F3
      age_6_8 vs age_9_13     equal  equal  equal
      age_6_8 vs age_14_19    equal  equal  equal
      age_6_8 vs age_20_39    equal  equal  equal
      age_9_13 vs age_14_19   equal  equal  equal
      age_9_13 vs age_20_39   equal  equal  equal
      age_14_19 vs age_20_39  equal  equal  equal

