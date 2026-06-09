## ---------- Packages ---------- ##
suppressPackageStartupMessages({
  library(copula)
  library(nvmix)
})

## ---------- Parameters (EDIT HERE) ---------- ##
dim <- 9
dof <- c(2, 5, 8, 15)
grp <- c(1,1,2,2,3,3,4,4,4)
rho <- 0.7

N <- 200
B <- 200
R <- 20
seed0 <- 1009

output_dir <- "/Users/wei/Documents/Projects/Grouped_t_copula/Output/Data/Chapter4"


## ---------- Setup ---------- ##
P <- matrix(rho, nrow = dim, ncol = dim)
diag(P) <- 1

## ---------- Auto filename ---------- ##
grp_values <- dof[grp] 
grp_str <- toString(grp_values) # paste(x, collapse = ", ")
fname <- sprintf(
  "(%s)bootstrap_full_dim_N%d_B%d_joint_results.rds",
  grp_str, N, B
)

source("/Users/wei/Documents/Projects/Grouped_t_copula/Script/Functions/bootstrap_functions.R")

## ---------- Run ---------- ##
# results <- run_many_reps(
#   R = R, N = N, dof = dof, grp = grp, P = P, B = B, seed0 = seed0
# )

results <- vector("list", R)

for (r in seq_len(R)) {
  cat("Running replication:", r, "/", R, "\n")
  results[[r]] <- run_bootstrap_once(
    seed = seed0 + r,
    N = N, dof = dof, grp = grp, P = P, B = B
  )
  
  saveRDS(
    results,
    file = file.path(output_dir, fname)
  )
  
  cat("Saved to:", file.path(output_dir, fname), "\n")
}



