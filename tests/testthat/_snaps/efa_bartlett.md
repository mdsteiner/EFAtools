# with raw data and polychoric correlations, the test uses Pearson correlations

    Code
      print(poly)
    Output
      
      v Bartlett's test of sphericity was significant at an alpha level of <num>.
      These data are probably suitable for factor analysis.
      
      χ²(28) = <num>, p < <num>
      
      i Bartlett's test uses Pearson correlations: its chi-square is not valid for
      polychoric or tetrachoric correlations.

# a singular Pearson matrix does not stop a report on polychoric correlations

    Code
      cat(grep("Bartlett|singular|copy", format(scr), value = TRUE), sep = "\n")
    Output
      ! Bartlett's test of sphericity did not render a result.
      The matrix of the Pearson correlations is singular.
      i Bartlett's test uses Pearson correlations: its chi-square is not valid for
      ! Bartlett's test of sphericity has no result: the matrix of the Pearson
        correlations is singular. Look for a variable that is a copy or a sum of

# print output is stable

    Code
      print(bart_cor)
    Output
      
      v Bartlett's test of sphericity was significant at an alpha level of <num>.
      These data are probably suitable for factor analysis.
      
      χ²(153) = <num>, p < <num>

---

    Code
      print(bart_rand)
    Output
      
      x Bartlett's test of sphericity was not significant at an alpha level of <num>.
      These data are probably not suitable for factor analysis.
      
      χ²(6) = <num>, p = <num>

---

    Code
      print(bart_na)
    Output
      
      ! Bartlett's test of sphericity did not render a result.
      The Bartlett multiplier N - 1 - (2p + 5)/6 is not positive for a sample this
      small relative to the number of variables.
      
      χ²(NA) = NA, p = NA

---

    Code
      print(bart_null)
    Output
      
      ! Bartlett's test of sphericity did not render a result.
      The Bartlett multiplier N - 1 - (2p + 5)/6 is not positive for a sample this
      small relative to the number of variables.
      
      χ²() = NA, p = NA

