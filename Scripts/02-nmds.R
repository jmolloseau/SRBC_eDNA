#loading required packages
library(tidyverse)
library(vegan)
library(ggrepel)
setwd("C:/Users/mollo/OneDrive - The Pennsylvania State University/R_work/SRBC_eDNA_work")
#reading in macroinvertebrate data
taxa_counts <- read.csv("data/processed/taxa_counts.csv")
names(taxa_counts)

#creating community matrix with lowest taxonomy
wide_lowest <- taxa_counts %>%
  group_by(site_ID, lowest_taxonomy) %>%
  summarise(abundance = sum(count), .groups = "drop") %>%
  pivot_wider(
    names_from = lowest_taxonomy,
    values_from = abundance,
    values_fill = 0
  )
wide_lowest

#removing character values
comm_lowest <- wide_lowest %>%
  select(-site_ID) %>%
  as.data.frame

#making site ID row names
rownames(comm_lowest) <- paste(wide_lowest$site_ID)

#running NMDS
set.seed(42)
nmds_lowest <- metaMDS(comm_lowest, distance = "bray", k = 2, trymax = 100, trace = 0)
nmds_lowest

#saving nmds, community matrix, and labels
saveRDS(comm_lowest, "data/processed/macros_lowest_community.rds")
saveRDS(wide_lowest[, c("site_ID")], "data/processed/macros_lowest_labels.rds")
saveRDS(nmds_lowest, "data/processed/macros_lowest_nmds.rds")

comm_lowest <- readRDS("data/processed/macros_lowest_community.rds")
labels <- readRDS("data/processed/macros_lowest_labels.rds")
nmds_lowest <- readRDS("data/processed/macros_lowest_nmds.rds")

nmds_lowest$stress

stressplot(nmds_lowest)

#extracting scores
scores_lowest <- as.data.frame(scores(nmds_lowest, display = "sites")) %>%
  mutate(site = labels$site_ID)

#plotting nmds
plot_lowest <- ggplot(scores_lowest, aes(x=NMDS1, y=NMDS2)) +
  geom_point(size=3) +
  coord_equal() +
  geom_text_repel(aes(label=site)) +
  theme_bw()
plot_lowest

#creating community matrix with family counts, excluding those with no family-level identification
wide_family <- taxa_counts %>%
  filter(family!="") %>%
  group_by(site_ID, family) %>%
  summarise(abundance = sum(count), .groups = "drop")%>%
  pivot_wider(
    names_from = family,
    values_from = abundance,
    values_fill = 0
  )
wide_family

#removing character values
comm_family <- wide_family %>%
  select(-site_ID) %>%
  as.data.frame

#making site ID row names
rownames(comm_family) <- paste(wide_family$site_ID)

#running NMDS
set.seed(42)
nmds_family <- metaMDS(comm_family, distance = "bray", k = 2, trymax = 100, trace = 0)
nmds_family

saveRDS(comm_family, "data/processed/macros_family_community.rds")
saveRDS(wide_family[, c("site_ID")], "data/processed/macros_family_labels.rds")
saveRDS(nmds_family, "data/processed/macros_family_nmds.rds")

comm_family <- readRDS("data/processed/macros_family_community.rds")
labels <- readRDS("data/processed/macros_family_labels.rds")
nmds_family <- readRDS("data/processed/macros_family_nmds.rds")

nmds_family$stress

stressplot(nmds_family)

#extracting scores
scores_family <- as.data.frame(scores(nmds_family, display = "sites")) %>%
  mutate(site = labels$site_ID)

#plotting nmds
plot_family <- ggplot(scores_family, aes(x=NMDS1, y=NMDS2)) +
  geom_point(size=3) +
  coord_equal() +
  geom_text_repel(aes(label=site)) +
  theme_bw()
plot_family

ggsave("output/family_nmds.png",plot_family,
       width = 6, height = 5, dpi = 300)
ggsave("output/lowest_nmds.png",plot_lowest,
       width = 6, height = 5, dpi = 300)
