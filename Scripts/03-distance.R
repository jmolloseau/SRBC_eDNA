#loading libraries
library(tidyverse)
library(vegan)

setwd("C:/Users/mollo/OneDrive - The Pennsylvania State University/R_work/SRBC_eDNA_work")

comm_lowest <- readRDS("data/processed/macros_lowest_community.rds")
labels <- readRDS("data/processed/macros_lowest_labels.rds")
site_IBIs <- read.csv("data/processed/site_IBIs.csv")

##Dissimilarity Matrix for Lowest Taxonomy
#creating dissimilarity matrix
macro_bray <- vegdist(comm_lowest, method="bray", binary=FALSE, diag=FALSE, upper=FALSE, na.rm=FALSE)
macro_bray

macro_bc_mat <- as.matrix(macro_bray)
macro_bc_mat

#converting to long format for ggplpot
bc_mat_long <- as.data.frame(macro_bc_mat) %>%
  tibble::rownames_to_column("Apal") %>%
  tidyr::pivot_longer(
    cols = -Apal,
    names_to = "BABB_13.4",
    values_to = "BrayCurtis"
  )
bc_mat_long

#creating dissimilarity plot
ggplot(bc_mat_long, aes(x=Apal, y=BABB_13.4, fill=BrayCurtis)) +
  geom_tile() +
  scale_fill_viridis_c(
    option="mako",
    name= "Bray-Curtis"
  ) +
  coord_equal() +
  theme_bw() +
  theme(
    axis.text.x=element_text(
      angle=90,
      vjust=1,
      hjust=1
    )
  ) +
  labs(
    title= "Bray-Curtis Dissimilarity Heatmap at Lowest Taxonomy",
    x="Site",
    y="Site"
  )

###Dissimilarity Matrix for Family Level
comm_family <- readRDS("data/processed/macros_family_community.rds")
family_bray <- vegdist(comm_family, method="bray", binary=FALSE, diag=FALSE, upper=FALSE, na.rm=FALSE)
family_bray

family_bc_mat <- as.matrix(family_bray)
family_bc_mat

#converting to long format for ggplpot
fam_bc_mat_long <- as.data.frame(family_bc_mat) %>%
  tibble::rownames_to_column("Apal") %>%
  tidyr::pivot_longer(
    cols = -Apal,
    names_to = "BABB_13.4",
    values_to = "BrayCurtis"
  )
fam_bc_mat_long

#creating dissimilarity plot
ggplot(fam_bc_mat_long, aes(x=Apal, y=BABB_13.4, fill=BrayCurtis)) +
  geom_tile() +
  scale_fill_viridis_c(
    option="mako",
    name= "Bray-Curtis"
  ) +
  coord_equal() +
  theme_bw() +
  theme(
    axis.text.x=element_text(
      angle=90,
      vjust=1,
      hjust=1
    )
  ) +
  labs(
    title= "Bray-Curtis Dissimilarity Heatmap at Family Level",
    x="Site",
    y="Site"
  )
