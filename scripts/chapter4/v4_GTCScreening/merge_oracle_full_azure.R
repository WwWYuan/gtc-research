#!/usr/bin/env Rscript
# Merge independently checkpointed O1 and O2-KL Azure stages; no simulation.
root <- normalizePath(getwd()); while (!file.exists(file.path(root,"THESIS_STATE.md")) && dirname(root)!=root) root<-dirname(root); setwd(root)
base <- file.path("scripts","chapter4","v4_GTCScreening","results")
o1 <- file.path(base,"oracle_o1_parallel","o1","final")
o2 <- file.path(base,"oracle_o2kl_azure","full")
out <- file.path(base,"oracle_full_azure","final"); dir.create(out,recursive=TRUE,showWarnings=FALSE)
need <- c(file.path(o1,"oracle_ceilings.csv"),file.path(o1,"oracle_raw_scores.csv"),file.path(o1,"oracle_pseudotrue_parameters.csv"),file.path(o2,"oracle_o2kl_ceilings.csv"),file.path(o2,"oracle_o2kl_parameters.csv"))
if (!all(file.exists(need))) stop("Missing completed O1/O2-KL durable outputs; do not merge partial stages.")
atom <- function(x,p){t<-tempfile(".tmp-",dirname(p));write.csv(x,t,row.names=FALSE);stopifnot(file.rename(t,p))}
o1ceil<-read.csv(file.path(o1,"oracle_ceilings.csv")); o2ceil<-read.csv(file.path(o2,"oracle_o2kl_ceilings.csv")); atom(rbind(o1ceil,o2ceil),file.path(out,"oracle_ceilings.csv"))
o1raw<-read.csv(file.path(o1,"oracle_raw_scores.csv")); o2raw<-do.call(rbind,lapply(list.files(file.path(o2,"chunks"),recursive=TRUE,full.names=TRUE,pattern="\\.csv$"),read.csv)); atom(rbind(o1raw,o2raw),file.path(out,"oracle_raw_scores.csv"))
atom(rbind(read.csv(file.path(o1,"oracle_pseudotrue_parameters.csv")),read.csv(file.path(o2,"oracle_o2kl_parameters.csv"))),file.path(out,"oracle_pseudotrue_parameters.csv"))
atom(rbind(read.csv(file.path(o1,"oracle_numerical_qc.csv")),read.csv(file.path(o2,"oracle_o2kl_qc.csv"))),file.path(out,"oracle_numerical_qc.csv"))
file.copy(file.path(o1,"oracle_numerical_qc_details.csv"),file.path(out,"oracle_numerical_qc_details.csv"),overwrite=TRUE)
sc<-read.csv(file.path(o1,"oracle_pseudotrue_scale_details.csv")); sc<-rbind(sc,read.csv(file.path(o2,"oracle_o2kl_scale.csv"))); atom(sc,file.path(out,"oracle_pseudotrue_scale_details.csv"))
Sys.setenv(ORACLE_RESULTS_DIR=normalizePath(out)); rmarkdown::render("scripts/chapter4/v4_GTCScreening/report/oracle_ceiling_report.Rmd",output_dir=file.path(dirname(out),"report"),quiet=TRUE)
cat("Merged full oracle outputs: ",out,"\n",sep="")
