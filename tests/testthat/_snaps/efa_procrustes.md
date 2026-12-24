# the same items in another order are an error

    Code
      efa_procrustes(target[rev(rownames(target)), ], target)
    Condition
      Error in `efa_procrustes()`:
      ! `target` and `a` have the same items in a different order.
      i Put the rows of the loading matrices in the same order, for example `a[rownames(target), , drop = FALSE]`.

# efa_procrustes returns a classed object with a compact print

    Code
      print(orth)
    Output
      
      -- Procrustes rotation ---------------------------------------------------------
      
      Method: orthogonal
      Target criterion: 0.000
      
      -- Aligned loadings ------------------------------------------------------------
      
           F1    F2
      V1  .800  .200
      V2  .700  .000
      V3  .600  .000
      V4  .000  .750
      V5  .000  .650
      V6  .000  .550
    Code
      print(obl)
    Output
      
      -- Procrustes rotation ---------------------------------------------------------
      
      Method: oblique
      Target criterion: 0.000
      v Converged after <n> iterations.
      
      -- Aligned loadings ------------------------------------------------------------
      
           F1    F2
      V1  .800  .200
      V2  .700  .000
      V3  .600  .000
      V4  .000  .750
      V5  .000  .650
      V6  .000  .550
      
      -- Factor Intercorrelations ----------------------------------------------------
      
            F1     F2
      F1  1.000
      F2   .400  1.000
    Code
      print(one)
    Output
      
      -- Procrustes rotation ---------------------------------------------------------
      
      Method: oblique (one factor: same as orthogonal)
      Target criterion: 0.000
      
      -- Aligned loadings ------------------------------------------------------------
      
           F1
      V1  .800
      V2  .700
      V3  .600
      V4  .000
      V5  .000
      V6  .000
    Code
      print(stopped)
    Output
      
      -- Procrustes rotation ---------------------------------------------------------
      
      Method: oblique
      Target criterion: 0.000
      ! Did not converge after 1 iteration.
      ! The factor intercorrelations are not admissible.
      
      -- Aligned loadings ------------------------------------------------------------
      
           F1    F2
      V1  .800  .200
      V2  .700  .000
      V3  .600  .000
      V4  .000  .750
      V5  .000  .650
      V6  .000  .550
      
      -- Factor Intercorrelations ----------------------------------------------------
      
            F1     F2
      F1  1.000
      F2   .400  1.000

