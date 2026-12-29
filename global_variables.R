# save some variables that are used throughout multiple files

# declare the vector of potential treatments
exposures <- c("nadir_DO2", "area_below_270", "area_below_300", "area_below_290",
               "area_below_250", "area_below_230", "area_below_210", "area_below_190",
               "area_above_400", "area_above_450",
               "times_below_270", "times_below_50", "times_below_220", "times_below_170",
               "xclamp_duration")

# declare the vector of covariates to adjust on
covariates <- c("age", "gender", "bmi", "hypertn", "dm", "copd", "chf", "prior_mi",
                "cva", "pvd", "redo", "emergent", "creatlst", "hct", "hdef", "statin",
                "acearb", "iabpbinary")