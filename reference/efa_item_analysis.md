# Item analysis of a questionnaire scale

Computes the reliability of a scale score and the main statistics of its
items from raw item data. For each scale, the function fits a one-factor
model. It reports omega and alpha of the sum of the raw item scores, and
the fit of the model. For each item, it reports the mean, the standard
deviation, the standardized loading, the item-rest correlation, and
omega and alpha of the scale without the item.
[`summary()`](https://rdrr.io/r/base/summary.html) also shows the
chi-square test, the largest residual correlation, and the share of
missing values of each item.

## Usage

``` r
efa_item_analysis(
  x,
  data = NULL,
  scales = NULL,
  missing = c("fiml", "listwise"),
  b_boot = NULL,
  ci = 0.95,
  seed = NULL
)
```

## Source

Cronbach, L. J. (1951). Coefficient alpha and the internal structure of
tests. Psychometrika, 16, 297-334.

Flora, D. B. (2020). Your coefficient alpha is probably wrong, but which
coefficient omega is right? A tutorial on using R to obtain better
reliability estimates. Advances in Methods and Practices in
Psychological Science, 3, 484-501, and its supplemental material.

Kelley, K., & Pornprasertmanit, S. (2016). Confidence intervals for
population reliability coefficients: Evaluation of methods,
recommendations, and software for composite measures. Psychological
Methods, 21, 69-92.

McDonald, R. P. (1999). Test theory: A unified treatment. Mahwah, NJ:
Erlbaum.

Raykov, T. (2007). Reliability if deleted, not 'alpha if deleted':
Evaluation of scale reliability following component deletion. British
Journal of Mathematical and Statistical Psychology, 60, 201-216.

Savalei, V., & Reise, S. P. (2019). Don't forget the model: A commentary
on McNeish (2018). Collabra: Psychology, 5, 36.

Yuan, K.-H., Marshall, L. L., & Bentler, P. M. (2002). A unified
approach to exploratory factor analysis with missing data, nonnormal
data, and in the presence of outliers. Psychometrika, 67, 95-121.

## Arguments

- x:

  data.frame or matrix, or an
  [`efa_fit()`](https://mdsteiner.github.io/EFAtools/reference/efa_fit.md)
  solution. The raw item data: one row per case, one column per item.
  All items must be numeric (or logical). Include only item columns (no
  identifier or demographic columns), or select the items with `scales`.
  SPSS user-missing values (from `haven::read_sav(user_na = TRUE)`) are
  taken as missing values. With an
  [`efa_fit()`](https://mdsteiner.github.io/EFAtools/reference/efa_fit.md)
  solution, the scales come from its loadings (see Details), and `data`
  gives the raw data.

- data:

  data.frame or matrix. The raw item data, if `x` is an
  [`efa_fit()`](https://mdsteiner.github.io/EFAtools/reference/efa_fit.md)
  solution. It must have a column for each variable of the solution.

- scales:

  list. The items of each scale: a named list of character vectors of
  column names, for example `list(ethical = paste0("ethR_", 1:6))`. A
  character vector gives one scale. If `NULL` (default), all columns are
  one scale. Not used if `x` is an
  [`efa_fit()`](https://mdsteiner.github.io/EFAtools/reference/efa_fit.md)
  solution.

- missing:

  character. How to handle missing values: `"fiml"` (default) for
  full-information maximum likelihood, or `"listwise"` to use only the
  complete cases. Data without missing values give the same results with
  both.

- b_boot:

  numeric. The number of bootstrap samples for the confidence intervals
  of omega and alpha, at least 2; 1000 is a usual value. If `NULL`
  (default), there are no intervals.

- ci:

  numeric. The level of the confidence intervals, greater than 0 and
  smaller than 1. Default is .95. Used only with `b_boot`.

- seed:

  numeric. An optional seed for the random-number generator. Used only
  with `b_boot`.

## Value

An object of class `efa_item_analysis`, a list with:

- reliability:

  The reliability coefficients of each scale, an
  [`efa_reliability()`](https://mdsteiner.github.io/EFAtools/reference/efa_reliability.md)
  object. With `b_boot`, it has the columns `ci_lower`, `ci_upper`, and
  `valid_replicates`.

- items:

  A data frame with one row per item and scale: `scale`, `item`, `n`
  (the number of values of the item; with `missing = "listwise"`, the
  number of complete cases), `mean`, `sd`, `missing` (the share of
  missing values among the cases with a value on at least one item of
  the scale), `loading`, `item_rest`, `omega_if_deleted`,
  `alpha_if_deleted`, and `opposite` (see Details).

- scales:

  A data frame with one row per scale: `scale`, `n_items`, `n` (the
  number of cases used), `n_complete` (the number of cases with values
  on all items), `missing` (`"none"`, `"fiml"`, or `"listwise"`), and
  `alpha_standardized` (the alpha of the sum of the standardized
  scores).

- fit:

  A named list with the one-factor
  [`efa_fit()`](https://mdsteiner.github.io/EFAtools/reference/efa_fit.md)
  solution of each scale (`NULL` for a scale of two items).

## Details

### Model and coefficients

The function fits a one-factor model to each scale with maximum
likelihood
([`efa_fit()`](https://mdsteiner.github.io/EFAtools/reference/efa_fit.md)
with `estimator = "ML"`). Omega is the share of the variance of the sum
score that the factor explains (McDonald, 1999). Its denominator is the
observed variance of the sum score (Kelley & Pornprasertmanit, 2016,
call this coefficient "hierarchical omega"; it is not the
`omega_hierarchical` of
[`efa_reliability()`](https://mdsteiner.github.io/EFAtools/reference/efa_reliability.md)).
Alpha (Cronbach, 1951) is given for comparison. Alpha assumes that all
items have the same loading in raw units (essential tau-equivalence). If
this is not true, alpha is lower than omega in the population. In a
sample, alpha can be higher, for example when the model does not fit.
Both coefficients describe the sum of the raw item scores, which is the
usual scale score. For the sum of standardized scores, use
[`efa_reliability()`](https://mdsteiner.github.io/EFAtools/reference/efa_reliability.md).

### Scales from a factor solution

Give an
[`efa_fit()`](https://mdsteiner.github.io/EFAtools/reference/efa_fit.md)
(or
[`efa_mi()`](https://mdsteiner.github.io/EFAtools/reference/efa_mi.md))
solution in `x` and the raw data in `data`. Each item then goes to the
factor with its largest absolute rotated loading (pattern coefficient),
as in
[`efa_reliability()`](https://mdsteiner.github.io/EFAtools/reference/efa_reliability.md),
and the items of each factor are one scale. The scales get the names of
the factors. The function then analyses each scale with its own
one-factor model, because the scale score is the sum of its items. The
function does not accept a solution with a general factor (`"bifactorT"`
or `"bifactorQ"` rotation) or an unrotated solution with two or more
factors. For these, give the scales in `scales`.

The omega of a scale is then the omega of its own one-factor model.
[`efa_reliability()`](https://mdsteiner.github.io/EFAtools/reference/efa_reliability.md)
with the same solution computes omega from the whole model and also
counts the variance from the loadings on the other factors, so its omega
is usually higher when items have cross-loadings.

### Model fit

Omega is correct only when the one-factor model fits (Savalei & Reise,
2019). The printout shows a note when the fit is poor (RMSEA above .10
or SRMR above .08). These limits are conventions, not tests. With three
items, the model is just identified, so its fit cannot be tested. With
two items, the model is not identified. The function then gives only
alpha.

### Missing values

By default (`missing = "fiml"`), the EM algorithm estimates the
covariance matrix and the means of the items. It uses all available
values. It assumes that the values are missing at random. The one-factor
model is then fitted to this covariance matrix (two-stage
full-information maximum likelihood; Yuan et al., 2002). With
`missing = "listwise"`, the function uses only the cases with values on
all items of the scale. All statistics of a scale come from the same
covariance matrix and means. Cases without a value on any item of a
scale are not used for that scale.

### Confidence intervals

With `b_boot`, omega and alpha of each scale get a bootstrap confidence
interval. The function resamples the cases and computes the coefficients
of all scales from each resample, in the same way as in the sample. The
interval is the estimate +/- z \* SE on the logit scale, where the SE is
the standard deviation of the logits of the bootstrap values (Kelley &
Pornprasertmanit, 2016). Thus, its ends are always between 0 and 1. In a
simulation with 6 and 10 items and 100 to 500 cases, these 95% intervals
covered the population value in 95% of the samples on average (at least
90% in each condition), also for skewed and five-category items. The
percentile intervals covered it less often.

Before you use an interval, note:

- It shows only the sampling error of the coefficient of the one-factor
  model. If the model does not fit, omega can be far from the
  reliability of the sum score, and the interval does not show this.
  Look at the model fit first.

- With three items, the sample omega is on average too high, so the 95%
  interval of omega covers less, and most of the intervals that miss the
  population value are above it. In the simulation, the coverage was 94%
  on average with loadings from .4 to .8, but only 88% with loadings
  from .3 to .5.

- If the scales come from a factor solution, the interval takes the
  scales as given. It does not include the uncertainty about which item
  belongs to which scale.

- There is no interval (`NA`) if the coefficient is not between 0 and 1.
  There are no intervals for omega and alpha if an item is deleted.

A resample that cannot be analysed (for example, because an item has
only one value) is not used, and a warning gives the number. If this
occurs often, do not trust the interval. The column `valid_replicates`
of `reliability` gives the number of resamples used. A resample in which
the EM algorithm or the one-factor model does not converge is used, and
a warning gives the number. With `missing = "fiml"`, each resample runs
the EM algorithm again, which can take minutes. The resamples are
analysed in the `future` framework; register a plan with
[`future::plan()`](https://future.futureverse.org/reference/plan.html)
to run them in parallel. With `seed`, the result is the same for any
number of workers.

### Item statistics

- **Item-rest correlation** (`item-rest`): the correlation of the item
  with the sum of the other items of the scale (the corrected item-total
  correlation).

- **Loading**: the standardized loading of the item on the factor. The
  function changes the signs of the loadings so that their sum is
  positive.

- **Opposite**: the loading of the item is below -.10, so the item
  correlates negatively with most other items. In a scale of two items,
  both items are opposite when their correlation is below -.10. Most
  often, it is a reverse-keyed item that is not recoded yet. Find the
  reverse-keyed items in the manual of the scale. Recode them before you
  compute the scale score and its reliability (Flora, 2020): subtract
  each value from the sum of the lowest and the highest response option
  (for example `6 - x` on a 1-to-5 response scale). The item-rest
  correlations do not always show these items. When many items are
  reversed, all item-rest correlations can be negative.

- **Omega if deleted** (`omega_del`): the omega of the scale without the
  item. It uses the loadings of the whole scale. The function does not
  fit the model again (Raykov, 2007). Thus, it is also available for a
  scale of three items. Its denominator is the observed variance of the
  shorter sum, as for omega; Raykov (2007) uses the model-implied
  variance, which gives almost the same value when the model fits.

- **Alpha if deleted** (`alpha_del`): the alpha of the scale without the
  item. Alpha if deleted can increase when the deletion makes the
  reliability lower. Thus, use omega if deleted to decide about an item
  (Raykov, 2007).

Do not delete an item only because of these statistics. The content of
the scale can need the item. Check a decision in a new sample (Raykov,
2007).

## See also

[`efa_reliability()`](https://mdsteiner.github.io/EFAtools/reference/efa_reliability.md)
for the coefficients of a fitted factor solution, and
[`efa_screen()`](https://mdsteiner.github.io/EFAtools/reference/efa_screen.md)
for the response categories and the outliers of the data.

Other reliability coefficients:
[`efa_reliability()`](https://mdsteiner.github.io/EFAtools/reference/efa_reliability.md),
[`efa_schmid_leiman()`](https://mdsteiner.github.io/EFAtools/reference/efa_schmid_leiman.md),
[`print.efa_item_analysis()`](https://mdsteiner.github.io/EFAtools/reference/print.efa_item_analysis.md),
[`print.efa_reliability()`](https://mdsteiner.github.io/EFAtools/reference/print.efa_reliability.md)

## Examples

``` r
## The ethical and the financial items of the DOSPERT (answers from 1 to 7).
dospert <- DOSPERT_raw[, 1:12]

## One scale: the six ethical items.
efa_item_analysis(dospert[, 1:6])
#> 
#> ── Item analysis ───────────────────────────────────────────────────────────────
#> 
#> 6 items, N = 3123. No missing values.
#> One-factor model (ML): CFI .99, RMSEA .03, SRMR .02.
#> 
#> Reliability of the sum of raw scores: omega .750, alpha .748
#> 
#>         mean   sd   loading  item-rest  omega_del  alpha_del
#> ethR_1  2.48  1.71      .55        .48       .722       .716
#> ethR_2  1.98  1.56      .54        .45       .721       .721
#> ethR_3  1.73  1.19      .75        .62       .690       .688
#> ethR_4  2.57  1.50      .56        .46       .713       .718
#> ethR_5  1.94  1.48      .52        .45       .726       .723
#> ethR_6  2.65  1.85      .60        .51       .714       .707
#> 
#> omega_del, alpha_del: omega and alpha of the scale without the item.

## With 95% bootstrap intervals for omega and alpha.
efa_item_analysis(dospert[, 1:6], b_boot = 200, seed = 1)
#> 
#> ── Item analysis ───────────────────────────────────────────────────────────────
#> 
#> 6 items, N = 3123. No missing values.
#> One-factor model (ML): CFI .99, RMSEA .03, SRMR .02.
#> 
#> Reliability of the sum of raw scores, with 95% bootstrap intervals:
#> omega .750 [.733, .766], alpha .748 [.732, .764]
#> 
#>         mean   sd   loading  item-rest  omega_del  alpha_del
#> ethR_1  2.48  1.71      .55        .48       .722       .716
#> ethR_2  1.98  1.56      .54        .45       .721       .721
#> ethR_3  1.73  1.19      .75        .62       .690       .688
#> ethR_4  2.57  1.50      .56        .46       .713       .718
#> ethR_5  1.94  1.48      .52        .45       .726       .723
#> ethR_6  2.65  1.85      .60        .51       .714       .707
#> 
#> omega_del, alpha_del: omega and alpha of the scale without the item.

## Two scales, given by hand. The financial items do not measure one factor, so the
## printout shows a poor fit.
efa_item_analysis(dospert, scales = list(ethical = paste0("ethR_", 1:6),
                                         financial = paste0("finR_", 1:6)))
#> 
#> ── Item analysis: ethical ──────────────────────────────────────────────────────
#> 
#> 6 items, N = 3123. No missing values.
#> One-factor model (ML): CFI .99, RMSEA .03, SRMR .02.
#> 
#> Reliability of the sum of raw scores: omega .750, alpha .748
#> 
#>         mean   sd   loading  item-rest  omega_del  alpha_del
#> ethR_1  2.48  1.71      .55        .48       .722       .716
#> ethR_2  1.98  1.56      .54        .45       .721       .721
#> ethR_3  1.73  1.19      .75        .62       .690       .688
#> ethR_4  2.57  1.50      .56        .46       .713       .718
#> ethR_5  1.94  1.48      .52        .45       .726       .723
#> ethR_6  2.65  1.85      .60        .51       .714       .707
#> 
#> omega_del, alpha_del: omega and alpha of the scale without the item.
#> 
#> ── Item analysis: financial ────────────────────────────────────────────────────
#> 
#> 6 items, N = 3123. No missing values.
#> One-factor model (ML): CFI .76, RMSEA .27, SRMR .16.
#> The model fits poorly, so omega can be wrong. Check if the scale has more than
#> one factor, for example with efa_retain().
#> 
#> Reliability of the sum of raw scores: omega .667, alpha .805
#> 
#>         mean   sd   loading  item-rest  omega_del  alpha_del
#> finR_1  1.76  1.41      .84        .60       .559       .770
#> finR_2  4.35  1.87      .24        .41       .765       .813
#> finR_3  1.86  1.53      .85        .60       .548       .768
#> finR_4  3.08  1.77      .43        .61       .730       .765
#> finR_5  1.88  1.52      .88        .62       .543       .763
#> finR_6  3.34  1.81      .42        .59       .735       .768
#> 
#> omega_del, alpha_del: omega and alpha of the scale without the item.

## The scales of a factor solution: each item goes to the factor with its largest
## loading. The financial items split into two factors of three items.
## summary() shows all statistics.
fit <- efa_fit(dospert, n_factors = 3)
ia <- efa_item_analysis(fit, dospert)
summary(ia)
#> 
#> ── Item analysis: F1 ───────────────────────────────────────────────────────────
#> 
#> 3 items, N = 3123. No missing values.
#> One-factor model (ML): just identified, so its fit cannot be tested.
#> 
#> Reliability of the sum of raw scores: omega .896, alpha .895
#> Alpha of the sum of standardized scores: .895
#> 
#>           n   mean   sd   loading  item-rest  omega_del  alpha_del
#> finR_1  3123  1.76  1.41      .85        .78       .859       .858
#> finR_3  3123  1.86  1.53      .85        .79       .855       .853
#> finR_5  3123  1.88  1.52      .88        .81       .840       .838
#> 
#> item-rest: the correlation of the item with the sum of the other items.
#> omega_del, alpha_del: omega and alpha of the scale without the item.
#> 
#> ── Item analysis: F2 ───────────────────────────────────────────────────────────
#> 
#> 6 items, N = 3123. No missing values.
#> One-factor model (ML): CFI .99, RMSEA .03, SRMR .02.
#> Chi-square = 36.86, df = 9, p < .001; TLI .99.
#> Largest residual correlation: -.04 (ethR_2, ethR_4).
#> 
#> Reliability of the sum of raw scores: omega .750, alpha .748
#> Alpha of the sum of standardized scores: .758
#> 
#>           n   mean   sd   loading  item-rest  omega_del  alpha_del
#> ethR_1  3123  2.48  1.71      .55        .48       .722       .716
#> ethR_2  3123  1.98  1.56      .54        .45       .721       .721
#> ethR_3  3123  1.73  1.19      .75        .62       .690       .688
#> ethR_4  3123  2.57  1.50      .56        .46       .713       .718
#> ethR_5  3123  1.94  1.48      .52        .45       .726       .723
#> ethR_6  3123  2.65  1.85      .60        .51       .714       .707
#> 
#> item-rest: the correlation of the item with the sum of the other items.
#> omega_del, alpha_del: omega and alpha of the scale without the item.
#> 
#> ── Item analysis: F3 ───────────────────────────────────────────────────────────
#> 
#> 3 items, N = 3123. No missing values.
#> One-factor model (ML): just identified, so its fit cannot be tested.
#> 
#> Reliability of the sum of raw scores: omega .779, alpha .777
#> Alpha of the sum of standardized scores: .778
#> 
#>           n   mean   sd   loading  item-rest  omega_del  alpha_del
#> finR_2  3123  4.35  1.87      .64        .56       .760       .760
#> finR_4  3123  3.08  1.77      .78        .64       .673       .668
#> finR_6  3123  3.34  1.81      .78        .64       .672       .669
#> 
#> item-rest: the correlation of the item with the sum of the other items.
#> omega_del, alpha_del: omega and alpha of the scale without the item.

## Make ethR_3 reverse-keyed. The printout marks it "opposite". To correct such an
## item, recode it with 8 - x.
ethical <- dospert[, 1:6]
ethical$ethR_3 <- 8 - ethical$ethR_3
efa_item_analysis(ethical)
#> Warning: "ethR_3" has a negative loading: it correlates negatively with most other
#> items.
#> ℹ Find the reverse-keyed items in the manual of the scale. Recode them:
#>   subtract each value from the sum of the lowest and the highest response
#>   option (for example, on a 1-to-5 scale, 1 becomes 5 and 2 becomes 4). Then
#>   compute the coefficients again (Flora, 2020).
#> 
#> ── Item analysis ───────────────────────────────────────────────────────────────
#> 
#> 6 items, N = 3123. No missing values.
#> One-factor model (ML): CFI .99, RMSEA .03, SRMR .02.
#> 
#> Reliability of the sum of raw scores: omega .572, alpha .428
#> 
#>         mean   sd   loading  item-rest  omega_del  alpha_del      
#> ethR_1  2.48  1.71      .55        .40       .483       .250
#> ethR_2  1.98  1.56      .54        .36       .485       .286
#> ethR_3  6.27  1.19     -.75       -.62       .690       .688  opposite
#> ethR_4  2.57  1.50      .56        .36       .473       .294
#> ethR_5  1.94  1.48      .52        .37       .499       .285
#> ethR_6  2.65  1.85      .60        .43       .464       .212
#> 
#> opposite: the item correlates negatively with most other items. Find the
#> reverse-keyed items in the manual of the scale. Recode them: subtract each
#> value from the sum of the lowest and the highest response option (for example,
#> on a 1-to-5 scale, 1 becomes 5 and 2 becomes 4). Then run the analysis again.
#> omega_del, alpha_del: omega and alpha of the scale without the item.
```
