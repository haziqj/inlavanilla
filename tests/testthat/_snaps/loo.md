# print() shows the estimates, the order and the curvature check

    Code
      print(res)
    Output
      -- Leave-one-out cross-validation -------------------- 25 units, second-order --
      
                Estimate   SE
      elpd_loo     -35.6  4.6
      p_loo          4.4  1.4
      looic         71.1  9.3
      
      -- Curvature check --
      
        first-to-second-order gap         2.1
        pD/2 (trace)                      1.5
        excess over pD/2 (trace)       +39.6%
      
      i The gap approaches pD/2 (trace) from above. A large excess says the
        second-order expansion has not settled over the sample.

---

    Code
      print(waic(fit_lin, ll_lin, X = lin_X, y = lin_y))
    Output
      -- WAIC ---------------------------------------------- 25 units, second-order --
      
                 Estimate   SE
      elpd_waic     -35.4  4.6
      p_waic          4.3  1.3
      waic           70.8  9.2

# print() names the diagonal shortcut in the rule

    Code
      print(loo(fit_big, ll_lin, X = big_X, y = big_y, hessian = "diagonal"))
    Output
      -- Leave-one-out cross-validation --------- 400 units, first-order with trace --
      
                Estimate    SE
      elpd_loo    -430.6  13.5
      p_loo          3.1   0.3
      looic        861.3  27.1

---

    Code
      print(waic(fit_big, ll_lin, X = big_X, y = big_y, hessian = "diagonal"))
    Output
      -- WAIC ----------------------------------- 400 units, first-order with trace --
      
                 Estimate    SE
      elpd_waic    -430.6  13.5
      p_waic          3.1   0.3
      waic          861.3  27.1

