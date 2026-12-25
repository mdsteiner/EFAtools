# Estimate factor scores and score-quality diagnostics for an EFA model

Computes factor-score weights, and (from raw data) the factor scores
themselves, for an
[`efa_fit()`](https://mdsteiner.github.io/EFAtools/reference/efa_fit.md)
solution or a directly supplied loading matrix. It also returns
score-quality diagnostics: the score intercorrelations, the determinacy
(validity) and univocality of each score, and Guttman's indeterminacy
index. Factor scores are returned only when raw data are supplied; a
correlation matrix yields the weights and diagnostics alone.

## Usage

``` r
efa_scores(
  x,
  f,
  phi = NULL,
  rho = NULL,
  method = c("regression", "Bartlett", "Anderson", "tenBerge", "Harman", "components"),
  ...
)
```

## Source

Thurstone, L. L. (1935). *The vectors of mind*. University of Chicago
Press.

Bartlett, M. S. (1937). The statistical conception of mental factors.
*British Journal of Psychology, 28*, 97-104.

Anderson, T. W., & Rubin, H. (1956). Statistical inference in factor
analysis. In *Proceedings of the Third Berkeley Symposium on
Mathematical Statistics and Probability* (Vol. 5, pp. 111-150).
University of California Press.

Guttman, L. (1955). The determinacy of factor score matrices with
implications for five other basic problems of common-factor theory.
*British Journal of Statistical Psychology, 8*, 65-81.

Harman, H. H. (1976). *Modern factor analysis* (3rd ed.). University of
Chicago Press.

Beauducel, A., & Spohn, F. (2014). Retained-components factor
transformation: Factor loadings and factor score predictors in the
column space of retained components. *Journal of Modern Applied
Statistical Methods, 13*(2), 106-130.

ten Berge, J. M. F., Krijnen, W. P., Wansbeek, T., & Shapiro, A. (1999).
Some new results on correlation-preserving factor scores prediction
methods. *Linear Algebra and its Applications, 289*, 311-318.

Grice, J. W. (2001). Computing and evaluating factor scores.
*Psychological Methods, 6*, 430-450.

Skrondal, A., & Laake, P. (2001). Regression among factor scores.
*Psychometrika, 66*(4), 563-575.

## Arguments

- x:

  data.frame or matrix. Raw data (needed to obtain factor scores) or a
  correlation matrix (yields weights and diagnostics only). When `f` is
  a directly supplied loading matrix, a correlation-matrix `x` also
  supplies the correlations the weights are derived from; when `f` is an
  [`efa_fit()`](https://mdsteiner.github.io/EFAtools/reference/efa_fit.md)
  object, its own fitted correlations are used instead (supply `rho` to
  derive the weights from another matrix). `x` describes the model
  variables either way. When raw data carry column names, they are
  matched to the model variables by name (any extra columns, such as an
  ID, are ignored, and a model variable missing from `x` is an error).
  The model variables must be numeric or logical; supply factors as the
  numeric codes used in the fit. A named correlation matrix is likewise
  matched to the loading rows by name; its row and column names must use
  the same order, and it must carry one row and column for each model
  variable. Unnamed input is matched by position.

  Raw data are scored as supplied: no imputation is performed, so a case
  with a missing value on any model variable receives `NA` scores (and
  is reported as not scored). The exception is `method = "regression"`
  with a fit from `cor_method = "fiml"`: then a case is scored from its
  observed model variables (see Details). An infinite value on a model
  variable is an error. If `f` has no `item_moments` (see Details), a
  model variable that is constant or observed fewer than twice in `x` is
  also an error. For such a FIML solution (for example from
  [`efa_mi()`](https://mdsteiner.github.io/EFAtools/reference/efa_mi.md)),
  the FIML moments of `x` must also be estimable for every method except
  `"components"`: more cases than variables, and each pair of variables
  observed together in at least one case.

- f:

  object of class
  [`efa_fit()`](https://mdsteiner.github.io/EFAtools/reference/efa_fit.md),
  an `efa_loadings` object, or a matrix of factor loadings.

- phi:

  matrix. Factor intercorrelations. Only used when a loading matrix is
  supplied directly in `f`; taken from the `efa` object otherwise, in
  which case a supplied `phi` is ignored with a warning. Named rows and
  columns are matched to the loading columns and must use the same
  order. Default is `NULL`, in which case the factors are assumed
  uncorrelated.

- rho:

  matrix. Correlation matrix used to derive the scoring weights.
  Defaults to `NULL`, in which case `f$orig_R` is used for an `efa`
  object; for a directly supplied loading matrix, `x` itself when it is
  a correlation matrix, and `cor(x, use = "pairwise")` otherwise. Pass a
  matrix here to score against a correlation other than the one implied
  by `f`/`x`. It must be of the same type as the correlations of the
  fit: with the loadings of a polychoric fit and `rho = cor(x)`, for
  example, the determinacies are too high, up to 1 for binary items.
  Named rows and columns are matched to the loading rows; row and column
  names must use the same order.

- method:

  character. The factor-score method: one of `"regression"` (default),
  `"Bartlett"`, `"Anderson"`, `"tenBerge"`, `"Harman"`, or
  `"components"`.

- ...:

  Only for the former argument name `Phi`, which still works. Any other
  argument is an error.

## Value

An object of class `efa_scores`, a list containing:

- weights:

  The `p` by `m` factor-score weight matrix.

- scores:

  The factor scores (`n` by `m`), or `NULL` when a correlation matrix
  was supplied. A case that cannot be scored (see `x`) keeps `NA` in
  every column.

- r.scores:

  The `m` by `m` correlations of the factor-score estimates (see Details
  for the `"components"`-method scale caveat).

- score_cor:

  The `m` by `m` score-factor correlation matrix; its diagonal is the
  determinacy (validity) of each score and its off-diagonals the
  univocality.

- determinacy:

  A data frame with, per factor, the determinacy `rho` of the returned
  scores, the squared determinacy `rho2`, and Guttman's indeterminacy
  index `guttman` of the model.

- settings:

  A list of the settings used, including the number of supplied
  observations `n_obs`, the number of them that could be scored
  `n_scored`, and the number scored from their observed variables only
  `n_partial`.

## Details

Each method combines the loadings with some or all of the factor
correlations and the scoring correlation matrix into weights in a
different way:

- `"regression"`:

  Thurstone's (1935) regression scores.

- `"Bartlett"`:

  Bartlett's (1937) scores.

- `"Anderson"`:

  Anderson & Rubin's (1956) scores.

- `"tenBerge"`:

  ten Berge, Krijnen, Wansbeek & Shapiro's (1999) scores.

- `"Harman"`:

  Harman's (1976) idealized-variable scores: the scores that reproduce
  the standardized data from the pattern loadings `Lambda` with the
  smallest squared error, `W = Lambda (Lambda' Lambda)^-1` (Beauducel &
  Spohn, 2014). Like Bartlett scores, they are conditionally unbiased.
  When all uniquenesses are equal, they are the Bartlett scores. The
  weights are different from those that the code of
  [`psych::factor.scores()`](https://rdrr.io/pkg/psych/man/factor.scores.html)
  calculates.

- `"components"`:

  Component scores. These are formed from the raw, uncentered data
  (`X %*% W`) rather than the standardized data, so unlike the other
  methods they are on the scale of the input variables. The diagnostics
  below describe the standardized combination `scale(X) %*% W`, and
  therefore differ from the realized correlations of the returned scores
  whenever the variables have unequal variances.

The determinacy (validity) of a score is its correlation with the factor
it estimates, computed from the returned weights; for regression scores
it is the multiple correlation between the factor and the observed
variables (Guttman, 1955; Grice, 2001). The off-diagonal score-factor
correlations give the univocality (the correlation of a score with the
*other* factors). For a `method` other than `"regression"`, the
determinacy is the method's own score-factor correlation, which is never
larger than the regression value. Guttman's (1955) indeterminacy index,
`2 rho^2 - 1`, is the minimum correlation between two equally valid sets
of factor values. It is a property of the model, so it uses the
regression determinacy and is the same for each `method`. Thus,
`guttman` equals `2 rho^2 - 1` of the reported `rho` only for
`method = "regression"`.

Determinacies close to 1 mean the scores stand in for the factor with
little loss; Grice (2001) regards values of about .90 and above as the
level required before scores are interpreted for individual cases, and
treats lower values as usable only for group-level research. The Guttman
index makes the same point more sharply, because a factor score is never
the factor: at a regression determinacy of .90, two equally valid sets
of factor values can still correlate as low as .62, and at .80 as low as
.28, so the rank order of cases is not unique.

Which `method` to prefer follows from what the scores are for. In a
later linear regression, the unstandardized slopes are right only with
the correct method (Skrondal & Laake, 2001). If the factors are the only
predictors, use `"regression"` scores, and enter the scores of all
factors together. If a factor is the outcome, use `"Bartlett"` scores.
If predictors and outcomes are both factors, fit a separate factor model
for each of the two sets of variables. No method gives the right slopes
if other predictors, such as age, correlate with factors that are
predictors, or in a nonlinear model, such as a logistic regression.
Standardized slopes are too small. Use a structural equation model in
these cases. `"tenBerge"` reproduces the factor intercorrelations `Phi`,
so it is the choice when the scores will be correlated with each other.
With each method, the correlation of a score with an external variable
is usually closer to zero than that of the factor. `"Anderson"` forces
the scores to be uncorrelated with unit variance and is appropriate only
when the factors themselves are orthogonal. `"components"` is a weighted
sum of the observed variables rather than an estimate of a common
factor.

For an
[`efa_fit()`](https://mdsteiner.github.io/EFAtools/reference/efa_fit.md)
solution from raw data, `x` is standardized (for every method except
`"components"`) with the means and standard deviations of the fitted
sample (`f$item_moments`). So new data are scored in the metric of the
fitted sample, and one new case is sufficient (from a matrix,
`x[1, , drop = FALSE]`). The variables in `x` must have the units and
the category codes of the data of the fit. For example, do not score raw
data with a fit from standardized data. A loading matrix, a fit from a
correlation matrix, an
[`efa_mi()`](https://mdsteiner.github.io/EFAtools/reference/efa_mi.md)
solution, and a fit saved by an earlier version of the package do not
have these moments. Then they come from `x`, and the scores have a mean
of 0 in `x`. In this case, supply the full sample, not a selected group,
because the scores do not show how such a group differs from the sample.

With polychoric or tetrachoric correlations, the determinacies and the
score correlations refer to the latent responses behind the items. The
scores come from the observed answers and usually correlate less with
the factor, mainly with few or skewed categories.

With `cor_method = "fiml"`, the stored means and standard deviations are
the maximum-likelihood estimates of the EM algorithm, as in
`lavaan::lavPredict(newdata)`. If the solution does not have them, the
EM estimates them from `x` with the default settings of
[`estimate_control()`](https://mdsteiner.github.io/EFAtools/reference/estimate_control.md).
Regression scores are also given for a case with missing values: the
factors are regressed on the observed variables `o` of the case alone,
with the weights `R_oo^-1 Lambda_o Phi`, where `R` is the scoring
correlation matrix (see `rho`). This is the rule of
[`lavaan::lavPredict()`](https://rdrr.io/pkg/lavaan/man/lavPredict.html)
with `missing = "ml"`, which uses the model-implied correlation matrix
as `R`: with `rho = f$model_implied_R`, the scores are equal. The
determinacy of a score from fewer variables is not higher than the
reported value, which applies to cases with no missing values.

## See also

[`efa_fit()`](https://mdsteiner.github.io/EFAtools/reference/efa_fit.md)
for the solution these are computed from.

Other factor scoring:
[`print.efa_scores()`](https://mdsteiner.github.io/EFAtools/reference/print.efa_scores.md)

## Examples

``` r
# Factor scores and score diagnostics from raw data
dospert <- DOSPERT_raw[, 1:12]
efa <- efa_fit(dospert, n_factors = 3, estimator = "PAF", rotation = "oblimin")
fs <- efa_scores(dospert, f = efa)
fs
#> 
#> ── Factor scores (regression) ──────────────────────────────────────────────────
#> 
#> Scored 3123 of 3123 observations on 3 factors (see `$scores`).
#> 
#> ── Score determinacy ───────────────────────────────────────────────────────────
#> 
#>      rho  rho2  guttman
#> F1  .949  .901     .801
#> F2  .889  .791     .581
#> F3  .892  .796     .593
summary(fs)
#> 
#> ── Factor scores (regression) ──────────────────────────────────────────────────
#> 
#> Scored 3123 of 3123 observations on 3 factors.
#> 
#> ── Score determinacy ───────────────────────────────────────────────────────────
#> 
#>      rho  rho2  guttman
#> F1  .949  .901     .801
#> F2  .889  .791     .581
#> F3  .892  .796     .593
#> 
#> ── Factor weights ──────────────────────────────────────────────────────────────
#> 
#>           F1     F2     F3
#> ethR_1   .013   .165   .031
#> ethR_2   .017   .143   .007
#> ethR_3   .023   .360  -.011
#> ethR_4  -.002   .172  -.007
#> ethR_5   .007   .150   .000
#> ethR_6   .006   .216  -.030
#> finR_1   .294   .030   .018
#> finR_2  -.006  -.022   .258
#> finR_3   .317   .032   .016
#> finR_4   .028   .025   .387
#> finR_5   .387   .040   .028
#> finR_6   .027   .012   .386
#> 
#> ── Score validity and univocality ──────────────────────────────────────────────
#> 
#> Diagonal: validity (score-factor correlation). Off-diagonal: univocality.
#> 
#>      F1    F2    F3
#> F1  .949  .462  .419
#> F2  .493  .889  .226
#> F3  .445  .225  .892
#> 
#> ── Score intercorrelations ─────────────────────────────────────────────────────
#> 
#>       F1     F2     F3
#> F1  1.000   .519   .469
#> F2   .519  1.000   .253
#> F3   .469   .253  1.000

# New cases are scored in the metric of the fitted sample, so one case is sufficient
efa_scores(dospert[1, ], f = efa)$scores
#>           F1         F2         F3
#> 1 -0.5888174 -0.4674793 -0.1813109

# Bartlett scores
efa_scores(dospert, f = efa, method = "Bartlett")
#> 
#> ── Factor scores (Bartlett) ────────────────────────────────────────────────────
#> 
#> Scored 3123 of 3123 observations on 3 factors (see `$scores`).
#> 
#> ── Score determinacy ───────────────────────────────────────────────────────────
#> 
#>      rho  rho2  guttman
#> F1  .947  .897     .801
#> F2  .883  .780     .581
#> F3  .888  .788     .593

# From a correlation matrix: weights and score diagnostics only (no scores),
# here with the loadings and factor intercorrelations supplied directly
efa_scores(cor(dospert), f = efa$rot_loadings, phi = efa$Phi)
#> ℹ `x` is a correlation matrix; factor scores cannot be computed. Only factor
#>   weights and score diagnostics are returned. Enter raw data to get factor
#>   scores.
#> 
#> ── Factor scores (regression) ──────────────────────────────────────────────────
#> 
#> Weights and diagnostics only (correlation-matrix input; no scores).
#> 
#> ── Score determinacy ───────────────────────────────────────────────────────────
#> 
#>      rho  rho2  guttman
#> F1  .949  .901     .801
#> F2  .889  .791     .581
#> F3  .892  .796     .593
```
