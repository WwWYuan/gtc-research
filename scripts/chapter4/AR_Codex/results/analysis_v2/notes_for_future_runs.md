# Notes for Future Runs

- Run fixed-Sigma target-size `C01_combined` and `C02_V05_V07` through the same Layer 1/BIC/nu queue before including them in fixed-Sigma rankings.
- Most Layer 1 artifacts retain only median bootstrap dissimilarities, not all `B = 100` dissimilarity matrices. Store `D_array` in future if bootstrap uncertainty of distance entries is needed.
- Random-rho near-singular Sigma cases create real optimizer limitations for `fitgStudentcopula(..., fit.method = 'joint-MLE', scale = NULL)`. Consider a separate diagnostic on Sigma conditioning, optimizer controls, and whether a principled exclusion threshold is justified.
- Method 1 and Method 2 random-rho reruns should use the same stored random-rho Sigma and U seeds if direct comparison is desired.
- If final thesis figures need publication styling, keep these analysis tables as source data and produce a separate figure-polishing script.
