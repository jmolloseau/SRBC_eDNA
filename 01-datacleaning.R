setwd("C:/Users/mollo/OneDrive - The Pennsylvania State University/R_work/SRBC_eDNA_work")
#loading package
library(tidyverse)

###Taxa Counts
#reading in taxonomy data and inspecting column names
og_taxa<-read.csv("data/raw/taxa_data.csv")
names(og_taxa)

#some of these columns were only added for the lab work portion, so we need to remove them
taxa_counts <- og_taxa %>%
  select(Station_ID, Waterbody, PA_TAXON_NAME, Count, Phylum, Class, Order, Family, PA_HILS_ID_LEVEL, PA_TROPHIC)
#checking that correct columns were selected
taxa_counts

#column names are confusing and long, so changing them to something better
names(taxa_counts)<- c("site_ID", "waterbody", "lowest_taxonomy", "count", "phylum", "class", "order", "family",
                       "sensitivity", "ffg")
names(taxa_counts)  

#writing taxonomy and count data to csv
write.csv(taxa_counts, file="data/processed/taxa_counts.csv")

#checking that the file was created
list.files("data/processed")

###Site Data
#reading in site data
og_site <- read.csv("data/raw/site_data.csv")
names(og_site)

#selecting columns needed for analysis since only small freestone IBIs are appropriate
site_IBIs <- og_site %>%
  select(STR_STATION_ID, SmallFreestoneIBI)
site_IBIs

#renaming columns
names(site_IBIs) <- c("site_ID", "ibi")
names(site_IBIs)

#writing to csv
write.csv(site_IBIs, "data/processed/site_IBIs.csv")

#checking that the file was written
list.files("data/processed")
