invisible(lapply(c("ggplot2","dplyr","tidyr","sandwich"),library,character.only=TRUE))
out_dir <- "outputs"
fig_dir <- file.path(out_dir,"figures")
dir.create(fig_dir,recursive=TRUE,showWarnings=FALSE)
source("01_data.R")
source("02_reference_intervals.R")
source("03_models_sensitivity.R")
stopifnot(nrow(d)+nrow(excluded)==nrow(raw),all(ri$P2_5<=ri$Median),all(ri$Median<=ri$P97_5))
for(z in list(exceed,holdout_coverage)){
  stopifnot(all(z$CI95_L>=0),all(z$CI95_U<=100))
  w <- tidyr::pivot_wider(z[,c("Scope","Scheme","Group","N","Tail","Count")],names_from=Tail,values_from=Count)
  stopifnot(all(w$Below+w$Above==w$Outside))
}
tables <- list(QC=qc,Demographics=demo,Reference_intervals=ri,
 Model_coefficients=coef_tab,Model_joint_tests=tests,Model_contrasts=contrasts_tab,
 Age_predictions=pred,Partition_apparent=exceed,Partition_holdout=holdout_coverage,
 Split_counts=split_counts,Outlier_counts=sens_n,Sensitivity_RI=sens_ri,
 Sensitivity_comparison=sensitivity,Sensitivity_model_tests=sens_tests,
 Sensitivity_model_coefficients=sens_coef,Regression_sensitivity=regression_compare)
for(nm in names(tables)) write.csv(tables[[nm]],file.path(out_dir,paste0(nm,".csv")),row.names=FALSE)
source("04_visualization.R")
capture.output(sessionInfo(),file=file.path(out_dir,"session_info.txt"))
