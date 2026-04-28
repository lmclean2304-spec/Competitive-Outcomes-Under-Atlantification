rm(list=ls())


library(tidyverse)
library(readxl)
library(writexl)
library(zoo)
library(dplyr)



#### CHANGE HERE
well_map_filename <- "T5wellmap.xlsx"

#### CHANGE HERE
cond_raw <- "_day"
cond_new <- "T5comp_day_"


# define how many adjacent points to fit moving lm window to
moving_window_point_number <- 1

# define matrix header column line
# e.g. if "Well    A1    A2   A3    etc is in line 49, assign 49 as value here
matrix_header_line <- 48

# working directory for raw fluorometer files
plate_reader_file_path <- paste0(rstudioapi::selectDirectory(caption = "Select folder containing raw fluorometer files"), "/")
# working directory of well maps
well_map_dir           <- paste0(rstudioapi::selectDirectory(caption = "Select folder containing well maps"), "/")
# working directory of lRFU
output_dir_lRFU        <- paste0(rstudioapi::selectDirectory(caption = "Select output folder for corrected RFU"), "/")
# working directory of growth estimates
output_dir             <- paste0(rstudioapi::selectDirectory(caption = "Select output folder for growth estimates"), "/")


###########################################################
###---Convert raw fluorescence to combined data frame---###
###########################################################

# List of files, each plate separately
files <- list.files(path = plate_reader_file_path,
                    pattern = paste0(cond_raw, "*"))
files

# Vector of well map
well_map <- read_excel(paste0(well_map_dir, well_map_filename))

# Create cumulative data frame
cumulative_df <- NA

# Import data from files and remove blanks
for (k in 1:length(files)) {
  
  #grab file from list
  file <- files[k]
  
  #create relative path string for this file
  rel_path <- paste0(plate_reader_file_path, file)
  
  #blanks
  blank_wells <- well_map[which(well_map[,k+1] == "BLANK"),]$well
  
  #import df
  df <- suppressMessages(read_excel(path = rel_path,
                                    skip = matrix_header_line - 2))
  
  #fix imported df
  df <- t(df[1:2, 2:ncol(df)])
  df <- data.frame(well = as.character(df[,1]),
                   RFU = round(as.numeric(df[,2])))
  
  #mean blank value
  blank_mean <- mean(df[df$well %in% blank_wells,]$RFU)
  
  #subtract blank_mean from other values; start with all wells, drop irrelevant wells later
  df$RFU_blanked <- round(df$RFU - blank_mean)
  
  #day factor
  df$day <- as.numeric(names(well_map)[k+1])
  
  #add well ID; rename
  df2 <- df %>% left_join(well_map[,c(1,k+1)])
  names(df2)[ncol(df2)] <- "id"
  
  #add df2 values for this file to cumulative df for all files
  cumulative_df <- rbind(cumulative_df, df2)
}

# Drop irrelevant wells
cumulative_df <- cumulative_df[complete.cases(cumulative_df$id),]

# Rename columns, remove RFU_blanked less than or equal to 0, add log RFU
cumulative_df <- cumulative_df %>%
  rename(read_well = well,
         RFU_raw = RFU) %>%
  filter(RFU_blanked > 0) %>%
  mutate(lRFU = log(RFU_blanked))

# Export df to xlsx
write_xlsx(cumulative_df,
           paste0(output_dir_lRFU, cond_new, "corrected_RFU_series.xlsx"))


###################################################
###---Calculate rolling window slope estimate---###
###################################################

# Split df into list by id and remove blank
ls <- cumulative_df %>%
  group_by(id) %>%
  filter(n() >= 3) %>%
  filter(id!="BLANK") %>%
  group_split()

# Create new df to write output to
z_out <- data.frame(intercept = NA, mu = NA, rsqr = NA, id = NA)

# Define how many adjacent points to fit moving lm window to
k <- moving_window_point_number

# Loop to capture highest slope per id
for (i in seq_along(ls)) {
  
  #select time and var columns from ls element
  z <- ls[[i]] %>% select(day, lRFU)
  
  #calculate linear regressions coefs
  tmp_df1 <- rollapply(z, width = k,
                       function(x) coef(lm(lRFU ~ day, data = as.data.frame(x))),
                       by.column = FALSE, align = "right")
  tmp_df2 <- rollapply(z, width = k,
                       function(x) summary(lm(lRFU ~ day, data = as.data.frame(x)))$r.squared,
                       by.column = FALSE, align = "right")
  
  #create temp df and sort desc by slope
  tmps <- data.frame(intercept = tmp_df1[,1], mu = tmp_df1[,2], rsqr = tmp_df2) %>% arrange(-mu)
  
  #output k point regression with greatest slope, include intercept, rsqred, percent diff from next largest slope, and id
  z_out[i,1:3] <- as.numeric(c(tmps[1,1], tmps[1,2], tmps[1,3]))
  z_out[i,4] <- as.character(unique(ls[[i]]$id))
  
  tmp_df1 <- NULL
  tmp_df2 <- NULL
  tmps <- NULL
  z <- NULL
}

# Export growth rate estimate df to xlsx
write_xlsx(z_out,
           paste0(output_dir, cond_new, "gr_estimates_k", k, ".xlsx"))




#############################################
###---Create plots for each environment---###
#############################################

# Create plot object
#   May need to tell it to specifically use the dplyr mutate (can be useful to specify dplyr when it interacts with other packages)

plots_wLines <- cumulative_df %>%
  left_join(z_out[,c("id", "mu", "intercept")], by = "id") %>%
  group_by(id) %>%
  nest() %>%
  mutate(plot = map(data,  ~ ggplot(., aes(x = day, y = lRFU)) +
                      ggtitle(id) + ylab("ln(RFU)") + geom_point() +
                      geom_abline(aes(intercept=intercept, slope=mu))),
         filename = paste0(id, ".tiff")) %>%
  ungroup() %>%
  select(filename, plot)

# Create plot directory
suppressWarnings(dir.create(paste0(output_dir, "/", cond_new, "plots_wLines_k", k)))

# Create plots
pwalk(plots_wLines, ggsave, path =  paste0(output_dir, "/", cond_new, "plots_wLines_k", k))



