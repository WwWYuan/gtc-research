library(nvmix)
library(copula)

d <- 3
rho <- 0.7 
Sigma <- matrix(rep(rho, d*d), nrow=d) 
diag(Sigma) <- 1 
gr <- c(1,1,2)

nlist <- c(50,70,seq(90,230,10),300,500,700)
v1 <- 2
v2list <- c(2,5,8,10,15,20,30)
rpt <- 50


results_df <- data.frame(n = integer(), 
                         groupings = I(character()), 
                         df_estimates = I(list()), 
                         max_likelihood = numeric(), 
                         stringsAsFactors = FALSE)


for (n in nlist) {
  for (v2 in v2list) {
    data <- rgStudentcopula(n, groupings = gr, df = c(v1,v2), scale = Sigma) 
    
    for (i in seq(1,rpt)){
      model.singleMLE <- fitgStudentcopula(u = data, groupings = gr,  
                                           fit.method = 'joint-MLE', 
                                           df.init = rep(5, length(unique(gr))) )
      r <- data.frame(n = n, 
                      groupings = toString(list(v1,v1,v2)), 
                      # size_per_group = I(list(round(n / table(g), 2))), 
                      df_estimates = I(list(model.singleMLE$df)), 
                      max_likelihood = model.singleMLE$max.ll, 
                      stringsAsFactors = FALSE)
      results_df <- rbind(results_df, r)
    }
    cat('\n c(',v1,',',v1,',',v2,') is done.')
  }
  cat('\n N=',n,'for all c(v1,v1,v2) combination is done.') 
}

# write the full direction!
saveRDS(results_df, "/Users/wei/Documents/Projects/Grouped_t_copula/Output/Data/chapter3(v1=v2=2,v3)_Repeat50.rds")

