raw <- read.csv("synthetic_data.csv")
stopifnot(all(c("GENDER","AGE","CYSC","HOSPITAL") %in% names(raw)))
d <- raw
invalid <- !is.finite(d$GENDER) | !d$GENDER %in% c(0,1) |
  !is.finite(d$AGE) | d$AGE < 20 | d$AGE >= 80 |
  !is.finite(d$CYSC) | d$CYSC <= 0 | is.na(d$HOSPITAL) | d$HOSPITAL == ""
excluded <- d[invalid, , drop=FALSE]
d <- d[!invalid, , drop=FALSE]
has_hospital <- TRUE
d$SEX <- factor(d$GENDER, levels=c(0,1), labels=c('Female','Male'))
d$AGE_GROUP <- factor(ifelse(d$AGE<60,'20-59','60-79'),levels=c('20-59','60-79'))
group_levels <- c('Male <60','Male >=60','Female <60','Female >=60')
d$GROUP <- factor(paste(d$SEX,ifelse(d$AGE<60,'<60','>=60')),levels=group_levels)
d$HOSPITAL <- factor(d$HOSPITAL)
hospital_model <- has_hospital && nlevels(d$HOSPITAL)>1
stopifnot(all(table(d$GROUP)>0), nlevels(d$HOSPITAL)==3)
raw_num <- as.data.frame(lapply(raw[,c('GENDER','AGE','CYSC')],
  function(x) suppressWarnings(as.numeric(trimws(as.character(x))))))
qc <- data.frame(Item=c('Input_N','Excluded_N','Analysis_N','Duplicate_rows_removed',
  'Hospital_column_available','Gender_invalid_or_missing','Age_missing_nonfinite',
  'Age_outside_20_79','CYSC_missing_nonfinite','CYSC_nonpositive'),
  Value=c(nrow(raw),nrow(excluded),nrow(d),0,1,
  sum(!is.finite(raw_num$GENDER) | !raw_num$GENDER %in% c(0,1)),
  sum(!is.finite(raw_num$AGE)),sum(is.finite(raw_num$AGE)&(raw_num$AGE<20|raw_num$AGE>=80)),
  sum(!is.finite(raw_num$CYSC)),sum(is.finite(raw_num$CYSC)&raw_num$CYSC<=0)))
