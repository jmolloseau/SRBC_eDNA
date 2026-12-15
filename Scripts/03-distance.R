#loading libraries
library(tidyverse)
library(vegan)

setwd("C:/Users/mollo/OneDrive - The Pennsylvania State University/R_work/SRBC_eDNA_work")

comm_lowest <- readRDS("data/processed/macros_lowest_community.rds")
labels <- readRDS("data/processed/macros_lowest_labels.rds")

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

#ordering by dissimilarity with hierarchical clustering
hc_lowest <- hclust(macro_bray, method = "ward.D")

site_order <- hc_lowest$labels[hc_lowest$order]

bc_long_ordered <- bc_mat_long %>%
  mutate(
    Apal = factor(Apal, levels = site_order),
    BABB_13.4 = factor(BABB_13.4, levels = site_order)
  )

#creating dissimilarity plot
lowest_diss <- ggplot(bc_long_ordered, aes(x=Apal, y=BABB_13.4, fill=BrayCurtis)) +
  geom_tile() +
  scale_fill_viridis_c(
    option="mako",
    name= "Bray-Curtis"
  ) +
  coord_equal() +
  theme_bw() +
  theme(
    axis.text.x=element_text(
      size=6,
      angle=90,
      hjus=1
    ),
    axis.text.y=element_text(
      size=6
    )
  ) +
  labs(
    title= "Bray-Curtis Dissimilarity Heatmap at Lowest Taxonomy",
    x="Site",
    y="Site"
  )

lowest_diss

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

#ordering by dissimilarity with hierarchical clustering
hc_fam <- hclust(family_bray, method = "ward.D")

site_order_fam <- hc_fam$labels[hc_fam$order]

bc_long_fam_ordered <- fam_bc_mat_long %>%
  mutate(
    Apal = factor(Apal, levels = site_order_fam),
    BABB_13.4 = factor(BABB_13.4, levels = site_order_fam)
  )

#creating dissimilarity plot
fam_diss <-ggplot(bc_long_fam_ordered, aes(x=Apal, y=BABB_13.4, fill=BrayCurtis)) +
  geom_tile() +
  scale_fill_viridis_c(
    option="mako",
    name= "Bray-Curtis"
  ) +
  coord_equal() +
  theme_bw() +
  theme(
    axis.text.x=element_text(
      size=6,
      angle=90,
      vjust=1,
      hjust=1
    ),
    axis.text.y=element_text(
      size=6
    )
  ) +
  labs(
    title= "Bray-Curtis Dissimilarity Heatmap at Family Level",
    x="Site",
    y="Site"
  )

fam_diss

ggsave("output/figures/family_dissimilarity_matrix.png",fam_diss,
       width = 6, height = 5, dpi = 300)

ggsave("output/figures/lowest_dissimilarity_matrix.png",lowest_diss,
       width = 6, height = 5, dpi = 300)

###dissimilarity table
#using all values above 0.001 so that pairs of the same sites are not included
lowest_dis_table <- bc_mat_long %>%
  filter(BrayCurtis>=0.001) %>%
  summarize(min_dis=min(BrayCurtis), mean_dis=mean(BrayCurtis), max_dis=max(BrayCurtis))

write.csv(lowest_dis_table,file="data/processed/lowest_dis_table.csv")

fam_dis_table <- fam_bc_mat_long %>%
  filter(BrayCurtis>=0.001) %>%
  summarize(min_dis=min(BrayCurtis), mean_dis=mean(BrayCurtis), max_dis=max(BrayCurtis))

write.csv(fam_dis_table, file="data/processed/fam_dis_table.csv")
