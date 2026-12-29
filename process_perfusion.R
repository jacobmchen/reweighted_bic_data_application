# code for processing perfusion data, which contains data on oxygen delivery

# load relevant libraries
# this library gives us functions for manipulating data
library(tidyverse)

# read the xclamp time data
xclamp_data <- readRDS("xclamp_data.RDS") %>%
  # remove the column for subject id so it's not duplicated when we merge datasets
  select(-SubjectID)

# read the flatfile to get the BSA data
flatfile <- readRDS("flatfile.RDS") %>%
  select(c(visitid, BSA)) %>%
  rename(VisitID=visitid)

# read the perfusion data
perfusion <- data.frame(read.csv("../Data/perfusion_clean.csv")) %>%
  # select relevant columns
  select(c(SubjectID, VisitID, RECORDED_TIME, Blood.Flow, HCT, pO2)) %>%
  # join the perfusion data with the xclamp on/off data; do an inner join
  # so that only visits observed in both datasets are kept
  inner_join(xclamp_data, by="VisitID") %>%
  # keep only perfusion measurements between the xclamp on and off times with
  # an extra minute of padding to give perfusion measurements time to catch up
  filter(RECORDED_TIME > xclamp_on_time & RECORDED_TIME < xclamp_off_time) %>%
  # sort by visitid and the recorded time
  arrange(VisitID, RECORDED_TIME) %>%
  # drop rows with missing values
  drop_na() %>%
  inner_join(flatfile, by="VisitID") %>%
  # compute DO2 for every row
  mutate(DO2 = Blood.Flow*10 * (HCT/3*1.36 + 0.003*pO2) / BSA) %>%
  mutate(RECORDED_TIME = as.POSIXct(RECORDED_TIME, format="%Y-%m-%d %H:%M:%S"))

print(head(perfusion))

# define a function for computing the area below a threshold
area_below_threshold <- function(times, values, threshold) {
  if (length(times) < 2) {
    return(0)
  }
  
  # cast the timestamps as numeric, which converts to seconds
  times <- as.numeric(times)
  
  # initialize the total area as 0
  total_area <- 0
  
  for (i in 1:(length(times)-1)) {
    # get the current and next measured times
    cur_time <- times[i]
    next_time <- times[i+1]
    # get the time difference in minutes
    time_diff <- (next_time - cur_time) / 60
    
    # get the current and next measured values, scaled by the threshold, and
    # take the minimum to "push" portions above the curve to 0
    cur_val <- min(values[i] - threshold, 0)
    next_val <- min(values[i+1] - threshold, 0)
    
    # add to the total the area of the trapezoid multiplied by -1 since
    # we want the negative area
    total_area <- total_area + (0.5 * (time_diff)) * -1*(cur_val+next_val)
  }
  
  return(total_area)
}

# define a function for computing the area above a threshold
area_above_threshold <- function(times, values, threshold) {
  if (length(times) < 2) {
    return(0)
  }
  
  # cast the timestamps as numeric, which converts to seconds
  times <- as.numeric(times)
  
  # initialize the total area as 0
  total_area <- 0
  
  for (i in 1:(length(times)-1)) {
    # get the current and next measured times
    cur_time <- times[i]
    next_time <- times[i+1]
    # get the time difference in minutes
    time_diff <- (next_time - cur_time) / 60
    
    # get the current and next measured values, scaled by the threshold, and
    # take the maximum to "push" portions below the curve to 0
    cur_val <- max(values[i] - threshold, 0)
    next_val <- max(values[i+1] - threshold, 0)
    
    # add to the total the area of the trapezoid
    total_area <- total_area + (0.5 * (time_diff)) * (cur_val+next_val)
  }
  
  return(total_area)
}

# define a function for counting times values drop below a threshold
times_below_threshold <- function(values, threshold) {
  # get a vector of boolean values where values are less than threshold
  less <- values < threshold
  
  # count the number of values that is below the threshold AND the previous value
  # was above the threshold, this counts the number of "runs" that are
  # below the threshold
  count <- sum(less & !lag(less, default=FALSE))
  
  return(count)
}

# get the xclamp duration data
xclamp_duration <- readRDS("xclamp_data.RDS") %>%
  # cast the xclamp on and off times as posixct data types
  mutate(xclamp_on_time = as.POSIXct(xclamp_on_time, format="%Y-%m-%d %H:%M:%S")) %>%
  mutate(xclamp_off_time = as.POSIXct(xclamp_off_time, format="%Y-%m-%d %H:%M:%S")) %>%
  # compute the xclamp duration in minutes
  mutate(xclamp_duration = (as.numeric(xclamp_off_time) - as.numeric(xclamp_on_time)) / 60) %>%
  # keep only relevant columns
  select(c(VisitID, xclamp_duration))

# compute summary metrics of DO2
DO2_metrics <- perfusion %>%
  group_by(VisitID) %>%
  summarize(
    nadir_DO2 = min(DO2),
    area_below_270 = area_below_threshold(RECORDED_TIME, DO2, 270),
    area_below_300 = area_below_threshold(RECORDED_TIME, DO2, 300),
    area_below_290 = area_below_threshold(RECORDED_TIME, DO2, 290),
    area_below_250 = area_below_threshold(RECORDED_TIME, DO2, 250),
    area_below_230 = area_below_threshold(RECORDED_TIME, DO2, 230),
    area_below_210 = area_below_threshold(RECORDED_TIME, DO2, 210),
    area_below_190 = area_below_threshold(RECORDED_TIME, DO2, 190),
    area_below_170 = area_below_threshold(RECORDED_TIME, DO2, 170),
    area_above_400 = area_above_threshold(RECORDED_TIME, DO2, 400),
    area_above_450 = area_above_threshold(RECORDED_TIME, DO2, 450),
    area_above_500 = area_above_threshold(RECORDED_TIME, DO2, 500),
    times_below_270 = times_below_threshold(DO2, 270),
    times_below_50 = times_below_threshold(DO2, 50),
    times_below_220 = times_below_threshold(DO2, 220),
    times_below_170 = times_below_threshold(DO2, 170)
  ) %>%
  left_join(xclamp_duration, by="VisitID")

DO2_metrics %>% slice_head(n=5) %>% print(width=Inf)

# save the DO2 metrics as an RDS
saveRDS(DO2_metrics, "DO2_metrics.RDS")
