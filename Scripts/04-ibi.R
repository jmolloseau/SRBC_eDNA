#load packages
library(tidyverse)
library(vegan)

setwd("C:/Users/mollo/OneDrive - The Pennsylvania State University/R_work/SRBC_eDNA_work")

site_IBIs <- read.csv("data/processed/site_IBIs.csv")
comm_lowest <- readRDS("data/processed/macros_lowest_community.rds")
labels <- readRDS("data/processed/macros_lowest_labels.rds")

names(site_IBIs)

ibis<-ggplot(data=site_IBIs, mapping = aes(x=reorder(site_ID, ibi), y=ibi)) +
  geom_bar(stat= "identity",aes(fill=ibi)) +
  labs(title= "Indices of Biotic Integrity Scores",
       x= "Site",
       y= "Score") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 60, hjust = 1)) +
  scale_color_viridis_c()

ggsave("output/figures/ibi_scores.png", ibis,
       width = 6, height = 5, dpi = 300)
