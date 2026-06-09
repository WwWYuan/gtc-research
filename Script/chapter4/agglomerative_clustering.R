library(boot)
library(NbClust)
library(cluster)

data.boot = readRDS('./BootResult_GTC(2,2,5,5,10,10,30)_N200_Seed1009_Boot200_Iter(1).RDS')
data.boot$t

# Agglomerative clustering
d <- dist(data.boot$t, method = "euclidean")
agn = agnes( t(data.boot$t), diss = FALSE, metric = "Manhattan", 
              stand = FALSE,
            method = "average")
DendAgn =as.dendrogram(agn)
plot(DendAgn)

# Number of group
res<-NbClust(data.boot$t, distance = "canberra", min.nc=1, max.nc=ncol(data.boot$t),
             method = "Ward", index = "ball")
res$Best.nc

# same group as I use 

