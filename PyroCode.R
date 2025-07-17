# Pyrodinium Code 
# By Genevieve Dallmeyer-Drennen
# the purpose of this script is to analyze the pyrodinium data 
# July 17th, 2025

# necessary libraries
library(dplyr)
library(ggplot2)
library(viridis)
library(hrbrthemes)

# load data
cyst_hq <- read.csv("~/Documents/ReichLab/summer25/pyro/cyst-hq.csv")

# standard error formula 
std <- function(x) sd(x)/sqrt(length(x))

# group data by site and get means, clean data to remove empty site rows 
cyst_ <- cyst_hq %>%
  filter(site != "", !is.na(Cyst_count_redo)) %>%
  group_by(site) %>%
  summarise(
    mean_count = mean(Cyst_count_redo),
    SE_count = std(Cyst_count_redo))
  
# Plot
cyst_hq %>%
  filter(site != "", !is.na(Cyst_count_redo)) %>% # remove empty site
  ggplot( aes(x=site, y=Cyst_count_redo, fill=site)) +
  geom_boxplot() +
  scale_fill_viridis(discrete = TRUE, alpha=0.6) +
  geom_jitter(color="black", size=0.4, alpha=0.9) +
  theme(
    legend.position="none",
    plot.title = element_text(size=11)
  ) +
  ggtitle("Cyst counts by site") +
  xlab("") +
  ylab("Number of cysts (cells/mL)") +
  theme_minimal()

