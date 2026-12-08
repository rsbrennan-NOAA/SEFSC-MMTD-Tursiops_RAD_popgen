library(ggplot2)
library(dplyr)
library(tidyverse)
library(dplyr)
# use list from the AllATL_matadata. these are the micros we need
dat <- read.csv("metadata_FINAL.csv")

dat$id <- gsub("b$", "", dat$id)

dat[(dat$id %in% all_morph_ids),]


#---------------------------------------------------------------------------------------
# add the micro assignments from nikki:
# basically, figure out generally if the RAD and micro assignments agree
dat <- read.csv("metadata_FINAL.csv")

dat$id <- gsub("b$", "", dat$id)

dat[(dat$id %in% all_morph_ids),]
micro_data <- read.csv("analysis/RADseqMicroData_n343_2025_NEW-RAD&MicroStructureData_n343.csv")
# 343 indivs

extract_ids <- function(lab_id_string) {
  # split by "="
  ids <- trimws(unlist(strsplit(as.character(lab_id_string), "=")))
  return(ids)
}

# make expanded dataframe with all possible ID matches
micro_expanded <- data.frame()
micro_data <- cbind(micro_data$Lab.ID, micro_data)
colnames(micro_data) <- c("ID.Original",colnames(micro_data)[2:ncol(micro_data)])
for(i in 1:nrow(micro_data)) {
  possible_ids <- extract_ids(micro_data$Lab.ID[i])
  
  # make a row for each possible ID
  for(id in possible_ids) {
    temp_row <- micro_data[i, ]
    temp_row$Lab.ID <- id
    micro_expanded <- rbind(micro_expanded, temp_row)
  }
}

micro_matched_RAD <- merge(micro_expanded, dat, by.x="Lab.ID", by.y="id")
nrow(micro_matched_RAD)
table(micro_matched_RAD$fourpop.y, 
      micro_matched_RAD$ClumppK4.0.50.cutoff, 
      useNA = "ifany")

#                     1   2   3   4 unassigned
#Coastal_Atlantic   0   0 164   1          1
#Coastal_Gulf       0  38   1   7          0
#Intermediate       0   0   0  59          1
#Offshore          65   0   0   0          6

# what is the accuracy:
343-2-8-1-6
326/nrow(micro_matched_RAD)

micro_matched_RAD$ClumppK4.0.50.cutoff

micro_matched_RAD$microsat_population <- micro_matched_RAD$ClumppK4.0.50.cutoff
micro_matched_RAD$microsat_population[which(micro_matched_RAD$microsat_population == "1")] <- "Offshore"
micro_matched_RAD$microsat_population[which(micro_matched_RAD$microsat_population == "2")] <- "Coastal_Gulf"
micro_matched_RAD$microsat_population[which(micro_matched_RAD$microsat_population == "3")] <- "Coastal_Atlantic"
micro_matched_RAD$microsat_population[which(micro_matched_RAD$microsat_population == "4")] <- "Intermediate"

write.table(micro_matched_RAD, file="rad_micro_matches.txt", row.names=F, quote=F, sep="\t")

micro_matched_RAD$combined_category <- paste(micro_matched_RAD$fourpop.y, 
                                             micro_matched_RAD$newhybrids_category, 
                                             sep = "_")
micro_matched_RAD$combined_category <- gsub("_NA", "",micro_matched_RAD$combined_category)

table(micro_matched_RAD$combined_category, 
                              micro_matched_RAD$ClumppK4.0.50.cutoff, 
                              useNA = "ifany")

#                            1   2   3   4 unassigned
# Coastal_Atlantic          0   0 164   1          1
# Coastal_Gulf              0  38   1   7          0
# Intermediate              0   0   0  51          1
# Intermediate_Backcross2   0   0   0   4          0
# Intermediate_F2           0   0   0   4          0
# Offshore                 55   0   0   0          0
# Offshore_Backcross1       3   0   0   0          3
# Offshore_F2               7   0   0   0          3

