# code for processing xclamp time data

# load relevant libraries
# this library gives us functions for manipulating data
library(tidyverse)

# read the flatfile data
flatfile <- readRDS("flatfile.RDS")

# read the xclamp on/off data, since it is a txt file, read the file
# using read.delim function
xclamp_data <- read.delim("../Data/ANES_TIMES.txt", sep = "|", header=TRUE) %>%
  # select only relevant columns
  select(c(SubjectID, VisitID, EVENT_TIME, EVENT_DISPLAY_NAME)) %>%
  # keep only visit ids in the flatfile
  filter(VisitID %in% flatfile$visitid) %>%
  # keep only events for x-clamp on/off
  filter(EVENT_DISPLAY_NAME == "Aortic X-clamp: ON" | EVENT_DISPLAY_NAME == "Aortic X-clamp: OFF")

# get patients who have the x-clamp put on and taken off zero times or multiple times
multiple_xclamp <- xclamp_data %>%
  # group by the visit/surger
  group_by(VisitID) %>%
  summarize(xclamp_on_count = sum(EVENT_DISPLAY_NAME == "Aortic X-clamp: ON"),
            xclamp_off_count = sum(EVENT_DISPLAY_NAME == "Aortic X-clamp: OFF")) %>%
  filter(xclamp_on_count != 1 | xclamp_off_count != 1)

# keep only patients that have xclamp put on and taken off exactly once
xclamp_data <- xclamp_data %>%
  # remove visits where there are multiple or zero xclamp on/off
  filter(!(VisitID %in% multiple_xclamp$VisitID)) %>%
  # simplify the string value
  mutate(EVENT_DISPLAY_NAME = if_else(EVENT_DISPLAY_NAME == "Aortic X-clamp: ON", "xclamp_on_time", "xclamp_off_time"))

# pivot xclamp data so that there is one row for each visitid and two columns 
# containing the event times for xclamp on and off
xclamp_data <- xclamp_data %>% 
  pivot_wider(names_from=EVENT_DISPLAY_NAME, values_from=EVENT_TIME) 

print(head(xclamp_data))
print(length(unique(xclamp_data$VisitID)))

saveRDS(xclamp_data, "xclamp_data.RDS")
