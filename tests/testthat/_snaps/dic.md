# dic() prints its estimates

    Code
      print(res)
    Output
      -- Deviance information criterion -------------------------------- 1000 draws --
      
             Estimate  MCSE
      d_bar      63.7   0.1
      d_hat      60.8   0.0
      p_dic       2.9   0.1
      dic        66.6   0.2

---

    Code
      print(res_cut)
    Output
      -- Deviance information criterion --------------------------------- 974 draws --
      
             Estimate  MCSE
      d_bar      63.5   0.1
      d_hat      60.8   0.0
      p_dic       2.8   0.1
      dic        66.3   0.2
      
      ! Left out 26 of 1000 draws, where the log-likelihood is not finite.

