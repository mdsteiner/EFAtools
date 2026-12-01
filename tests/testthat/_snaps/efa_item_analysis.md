# print and summary output is stable

    Code
      print(ia)
    Output
      
      -- Item analysis: long ---------------------------------------------------------
      
      5 items, N = 400. Missing values: 7% to 11% per item, handled with FIML.
      One-factor model (ML): CFI <num>, RMSEA <num>, SRMR <num>.
      
      Reliability of the sum of raw scores: omega <num>, alpha <num>
      
          mean   sd   loading  item-rest  omega_del  alpha_del
      i1 <num> <num> <num> <num> <num> <num>
      i2 <num> <num> <num> <num> <num> <num>
      i3 <num> <num> <num> <num> <num> <num>
      i4 <num> <num> <num> <num> <num> <num>
      i5 <num> <num> <num> <num> <num> <num>
      
      omega_del, alpha_del: omega and alpha of the scale without the item.
      
      -- Item analysis: short --------------------------------------------------------
      
      3 items, N = 400. Missing values: 10% to 11% per item, handled with FIML.
      One-factor model (ML): just identified, so its fit cannot be tested.
      
      Reliability of the sum of raw scores: omega <num>, alpha <num>
      
          mean   sd   loading  item-rest  omega_del  alpha_del
      i1 <num> <num> <num> <num> <num> <num>
      i2 <num> <num> <num> <num> <num> <num>
      i3 <num> <num> <num> <num> <num> <num>
      
      omega_del, alpha_del: omega and alpha of the scale without the item.

---

    Code
      print(summary(ia))
    Output
      
      -- Item analysis: long ---------------------------------------------------------
      
      5 items, N = 400. Missing values: 7% to 11% per item, handled with FIML.
      Cases with values on all items: 236.
      One-factor model (ML): CFI <num>, RMSEA <num>, SRMR <num>.
      Chi-square = <num>, df = 5, p = <num>; TLI <num>.
      Largest residual correlation: <num> (i2, i3).
      
      Reliability of the sum of raw scores: omega <num>, alpha <num>
      Alpha of the sum of standardized scores: <num>
      
           n   mean   sd   missing  loading  item-rest  omega_del  alpha_del
      i1  355 <num> <num>      11% <num> <num> <num> <num>
      i2  356 <num> <num>      11% <num> <num> <num> <num>
      i3  362 <num> <num>      10% <num> <num> <num> <num>
      i4  355 <num> <num>      11% <num> <num> <num> <num>
      i5  372 <num> <num>       7% <num> <num> <num> <num>
      
      item-rest: the correlation of the item with the sum of the other items.
      omega_del, alpha_del: omega and alpha of the scale without the item.
      
      -- Item analysis: short --------------------------------------------------------
      
      3 items, N = 400. Missing values: 10% to 11% per item, handled with FIML.
      Cases with values on all items: 289.
      One-factor model (ML): just identified, so its fit cannot be tested.
      
      Reliability of the sum of raw scores: omega <num>, alpha <num>
      Alpha of the sum of standardized scores: <num>
      
           n   mean   sd   missing  loading  item-rest  omega_del  alpha_del
      i1  355 <num> <num>      11% <num> <num> <num> <num>
      i2  356 <num> <num>      11% <num> <num> <num> <num>
      i3  362 <num> <num>      10% <num> <num> <num> <num>
      
      item-rest: the correlation of the item with the sum of the other items.
      omega_del, alpha_del: omega and alpha of the scale without the item.

---

    Code
      print(ib)
    Output
      
      -- Item analysis ---------------------------------------------------------------
      
      5 items, N = 400. No missing values.
      One-factor model (ML): CFI <num>, RMSEA <num>, SRMR <num>.
      
      Reliability of the sum of raw scores: omega <num>, alpha <num>
      
          mean   sd   loading  item-rest  omega_del  alpha_del
      i1 <num> <num> <num> <num> <num> <num>
      i2 <num> <num> <num> <num> <num> <num>  opposite
      i3 <num> <num> <num> <num> <num> <num>
      i4 <num> <num> <num> <num> <num> <num>  opposite
      i5 <num> <num> <num> <num> <num> <num>
      
      opposite: the item correlates negatively with most other items. Find the
      reverse-keyed items in the manual of the scale. Recode them (for example 6 - x
      on a 1-to-5 scale) and run the analysis again.
      omega_del, alpha_del: omega and alpha of the scale without the item.

---

    Code
      print(summary(ic))
    Output
      
      -- Item analysis ---------------------------------------------------------------
      
      2 items, N = 400. No missing values.
      Two items: a one-factor model is not identified, so omega is not given.
      
      Reliability of the sum of raw scores: alpha <num>
      Alpha of the sum of standardized scores: <num>
      
           n   mean   sd   item-rest
      i1  400 <num> <num> <num>
      i2  400 <num> <num> <num>
      
      item-rest: the correlation of the item with the sum of the other items.

