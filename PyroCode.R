# Pyrodinium Code 
# By Genevieve Dallmeyer-Drennen
# the purpose of this script is to analyze the pyrodinium data 
# July 17th, 2025


# necessary libraries
library(dplyr)
library(ggplot2)
library(viridis)
library(hrbrthemes)
library(tidyverse)
library(dplyr)
library(ggplot2)
library(lme4)      
library(emmeans)   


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

#### loading data with meta data 
cyst_new <- read.csv("~/Documents/ReichLab/summer25/pyro/cyst_new.csv")
pyro_water_new <- read.csv("~/Documents/ReichLab/summer25/pyro/pyro_water_new.csv")
water_qual <- read.csv("~/Documents/ReichLab/summer25/pyro/water_qual.csv")

# join pyro water column counts and water quality 
pyro_water_meta <- full_join(water_qual, pyro_water_new, by = join_by("sample.id", "site"))

# join cyst counts and water quality 
cyst_meta <- full_join(cyst_new, water_qual, by = join_by("sample.id", "site"))

##### motile pyro plots 

# Plot by site, substrate 
pyro_water_meta %>%
  group_by(substrate) %>%
  filter(site != "", !is.na(cells.mL)) %>% # remove empty site
  ggplot( aes(x=site, y=cells.mL, fill=substrate)) +
  geom_boxplot() +
  scale_fill_viridis(discrete = TRUE, alpha=0.6) +
  geom_jitter(color="black", size=0.4, alpha=0.9) +
  theme(
    legend.position="none",
    plot.title = element_text(size=11)
  ) +
  ggtitle("Motile Pyrodinium counts by site, substrate") +
  xlab("") +
  ylab("Pyrodinium (cells/mL)") +
  theme_minimal()

# plot by site, location 
pyro_water_meta %>%
  group_by(location) %>%
  filter(site != "", !is.na(cells.mL)) %>% # remove empty site
  ggplot( aes(x=site, y=cells.mL, fill=location)) +
  geom_boxplot() +
  scale_fill_viridis(discrete = TRUE, alpha=0.6) +
  geom_jitter(color="black", size=0.4, alpha=0.9) +
  theme(
    legend.position="none",
    plot.title = element_text(size=11)
  ) +
  ggtitle("Motile Pyrodinium counts by site, location") +
  xlab("") +
  ylab("Pyrodinium (cells/mL)") +
  theme_minimal()

# plot by site
pyro_water_meta %>%
  filter(site != "", !is.na(cells.mL)) %>% # remove empty site
  ggplot( aes(x=site, y=cells.mL, fill=site)) +
  geom_boxplot() +
  scale_fill_viridis(discrete = TRUE, alpha=0.6) +
  geom_jitter(color="black", size=0.4, alpha=0.9) +
  theme(
    legend.position="none",
    plot.title = element_text(size=11)
  ) +
  ggtitle("Motile Pyrodinium counts by site") +
  xlab("") +
  ylab("Pyrodinium (cells/mL)") +
  theme_minimal()

##### cyst plots 
# Plot by site, substrate 
cyst_meta %>%
  group_by(Substrate) %>%
  filter(site != "", !is.na(cells.mL)) %>% # remove empty site
  ggplot( aes(x=site, y=cells.mL, fill=Substrate)) +
  geom_boxplot() +
  scale_fill_viridis(discrete = TRUE, alpha=0.6) +
  geom_jitter(color="black", size=0.4, alpha=0.9) +
  theme(
    legend.position="none",
    plot.title = element_text(size=11)
  ) +
  ggtitle("Cyst Pyrodinium counts by site, substrate") +
  xlab("") +
  ylab("Pyrodinium Cysts (cells/mL)") +
  theme_minimal()

# plot by site
cyst_meta %>%
  filter(site != "", !is.na(cells.mL)) %>% # remove empty site
  ggplot( aes(x=site, y=cells.mL, fill=site)) +
  geom_boxplot() +
  scale_fill_viridis(discrete = TRUE, alpha=0.6) +
  geom_jitter(color="black", size=0.4, alpha=0.9) +
  theme(
    legend.position="none",
    plot.title = element_text(size=11)
  ) +
  ggtitle("Cyst Pyrodinium counts by site") +
  xlab("") +
  ylab("Cyst Pyrodinium (cells/mL)") +
  theme_minimal()

##### REPEATING WITH BARGRAPHS
##### motile pyro plots 

# cleaned dataset, not sure why so many "" entries
pyro_water_2 <- pyro_water_meta %>%
  filter(site != "", !is.na(cells.mL))
# Plot by site, substrate 
p_s_s <- 
  ggplot(pyro_water_2, aes(x=site, y = cells.mL, fill=substrate)) +
  geom_col()
p_s_s

# Summarize means
pyro_sub_means <- pyro_water_meta %>%
  filter(!is.na(cells.mL), substrate != "") %>%
  group_by(substrate) %>%
  summarise(mean_cells = mean(cells.mL),
            se_cells = std(cells.mL),
            .groups = "drop")

# Plot by substrate 
ggplot(pyro_sub_means, aes(x = substrate, y = mean_cells, fill = substrate)) +
  geom_col(width = 0.7) + 
  geom_errorbar(ymin = (pyro_sub_means$mean_cells - pyro_sub_means$se_cells), ymax = (pyro_sub_means$mean_cells + pyro_sub_means$se_cells)) +
  scale_fill_viridis(discrete = TRUE, alpha = 0.7) +
  theme_minimal() +
  theme(
    legend.position = "none",
    axis.text.x = element_text(angle = 45, hjust = 1),
    plot.title = element_text(size = 11)
  ) +
  ylim(0, 160) + 
  ggtitle("Mean Pyrodinium (cells/mL) by Substrate") +
  xlab("Substrate") +
  ylab("Mean Pyrodinium (cells/mL)")

# Summarize means
pyro_means <- pyro_water_meta %>%
  filter(!is.na(cells.mL), substrate != "") %>%
  group_by(site, substrate) %>%
  summarise(mean_cells = mean(cells.mL),
            se_cells = std(cells.mL),
            .groups = "drop")
# Plot by site, substrate 
ggplot(pyro_means, aes(x = site, y = mean_cells, fill = substrate)) +
  geom_col(width = 0.7, position = "dodge") + 
  geom_errorbar(ymin = (pyro_means$mean_cells - pyro_means$se_cells), ymax = (pyro_means$mean_cells + pyro_means$se_cells), position = "dodge", width = 0.7) +
  scale_fill_viridis(discrete = TRUE, alpha = 0.7) +
  theme_minimal() +
  theme(
    legend.position = "right",
    axis.text.x = element_text(angle = 45, hjust = 1),
    plot.title = element_text(size = 11)
  ) +
  ylim(0, 200) + 
  ggtitle("Mean Pyrodinium (cells/mL) by Site, Substrate") +
  xlab("Site") +
  ylab("Mean Pyrodinium (cells/mL)")

# Summarize means
pyro_site_means <- pyro_water_meta %>%
  filter(!is.na(cells.mL), site != "") %>%
  group_by(site) %>%
  summarise(mean_cells = mean(cells.mL),
            se_cells = std(cells.mL),
            .groups = "drop")

# Plot by site
ggplot(pyro_site_means, aes(x = site, y = mean_cells, fill = site)) +
  geom_col(width = 0.7, position = "dodge") + 
  geom_errorbar(ymin = (pyro_site_means$mean_cells - pyro_site_means$se_cells), ymax = (pyro_site_means$mean_cells + pyro_site_means$se_cells), position = "dodge", width = 0.7) +
  scale_fill_viridis(discrete = TRUE, alpha = 0.7) +
  theme_minimal() +
  theme(
    legend.position = "right",
    axis.text.x = element_text(angle = 45, hjust = 1),
    plot.title = element_text(size = 11)
  ) +
  ylim(0, 150) +
  ggtitle("Mean Pyrodinium (cells/mL) by Site") +
  xlab("Site") +
  ylab("Mean Pyrodinium (cells/mL)")


##### cyst plots 
# Summarize means
cyst_sub_means <- cyst_meta %>%
  filter(!is.na(cells.mL), Substrate != "") %>%
  group_by(site, Substrate) %>%
  summarise(mean_cells = mean(cells.mL),
            se_cells = std(cells.mL),
            .groups = "drop")

# Plot by substrate 
ggplot(cyst_sub_means, aes(x = Substrate, y = mean_cells, fill = Substrate)) +
  geom_col(width = 0.7) + 
  geom_errorbar(ymin = (cyst_sub_means$mean_cells - cyst_sub_means$se_cells), ymax = (cyst_sub_means$mean_cells + cyst_sub_means$se_cells), width = 0.7) +
  scale_fill_viridis(discrete = TRUE, alpha = 0.7) +
  theme_minimal() +
  theme(
    legend.position = "none",
    axis.text.x = element_text(angle = 45, hjust = 1),
    plot.title = element_text(size = 11)
  ) +
  ylim(0,3500) +
  ggtitle("Mean Pyrodinium Cysts (cells/mL) by Substrate") +
  xlab("Substrate") +
  ylab("Mean Pyrodinium Cysts (cells/mL)")

# Summarize means
detach(package:plyr) # will not summarize correctly with this loaded 
library(dplyr) # also have to reload for some reason 
cyst_means <- cyst_meta %>%
  filter(!is.na(cells.mL)) %>%
  group_by(site) %>%
  summarise(mean_cells = mean(cells.mL),
            se_cells = std(cells.mL))

# Plot by site, substrate 
ggplot(cyst_means, aes(x = site, y = mean_cells, fill = Substrate)) +
  geom_col(width = 0.7, position = "dodge") + 
  geom_errorbar(ymin = (cyst_means$mean_cells - cyst_means$se_cells), ymax = (cyst_means$mean_cells + cyst_means$se_cells), position = "dodge", width = 0.7) +
  scale_fill_viridis(discrete = TRUE, alpha = 0.7) +
  theme_minimal() +
  theme(
    legend.position = "right",
    axis.text.x = element_text(angle = 45, hjust = 1),
    plot.title = element_text(size = 11)
  ) +
  ylim(0, 4500) +
  ggtitle("Mean Pyrodinium Cysts (cells/mL) by Site, Substrate") +
  xlab("Site") +
  ylab("Mean Pyrodinium Cysts (cells/mL)")

# Summarize means
cyst_site_means <- cyst_meta %>%
  filter(!is.na(cells.mL), site != "") %>%
  group_by(site) %>%
  summarise(mean_cells = mean(cells.mL),
            se_cells = std(cells.mL),
            .groups = "drop")

# Plot by site
ggplot(cyst_site_means, aes(x = site, y = mean_cells, fill = site)) +
  geom_col(width = 0.7, position = "dodge") + 
  geom_errorbar(ymin = (cyst_site_means$mean_cells - cyst_site_means$se_cells), ymax = (cyst_site_means$mean_cells + cyst_site_means$se_cells), position = "dodge", width = 0.7) +
  scale_fill_viridis(discrete = TRUE, alpha = 0.7) +
  theme_minimal() +
  theme(
    legend.position = "right",
    axis.text.x = element_text(angle = 45, hjust = 1),
    plot.title = element_text(size = 11)
  ) +
  ylim(0, 4500) +
  ggtitle("Mean Pyrodinium Cysts (cells/mL) by Site") +
  xlab("Site") +
  ylab("Mean Pyrodinium Cysts (cells/mL)")

### stats 
# cyst stats, difference between sandy, seagrass, mangrove substrate by bay 

# Convert to factors
cyst_meta$site <- factor(cyst_meta$site)
cyst_meta$Substrate <- factor(cyst_meta$Substrate)

# Fit model with interaction
mod <- lm(cells.mL ~ site * Substrate, data = cyst_meta)

# Pairwise comparisons within each bay
emm <- emmeans(mod, ~ Substrate | site) # tukey method 
pairs(emm)


# I just want a t test for HMB, sandy v seagrass 
# subset cysts only include half moon bay 
hmb_data <- cyst_meta %>% filter(site == "Half Moon Bay")

hmb_data$Substrate <- factor(hmb_data$Substrate)

# Make sure you're only working with sandy and seagrass
hmb_ss <- hmb_data %>% filter(Substrate %in% c("sandy", "seagrass"))

# Run a t-test
t.test(cells.mL ~ Substrate, data = hmb_ss)
# Normality check (Shapiro-Wilk test for each substrate)
by(hmb_ss$cells.mL, hmb_ss$Substrate, shapiro.test) # sandy : W = 0.7896, p-value = 0.08484 , seagrass : W = 0.97703, p-value = 0.9181
# normality passed


### ANOVA for PF, sandy v seagrass v mangrove 
# subset cysts only include half moon bay 
pf_data <- cyst_meta %>% filter(site == "Puerto Ferro")

pf_data$Substrate <- factor(pf_data$Substrate)
# Make sure you're only working with sandy and seagrass and mangrove 
pf_ss <- pf_data %>% filter(Substrate %in% c("sandy", "seagrass", "mangrove"))

# anova 
aov_pf <- aov(cells.mL ~ Substrate, data = pf_ss) 
summary(aov_pf)
#             Df   Sum Sq Mean Sq F value Pr(>F)  
# Substrate    2 13442019 6721010   4.014 0.0525 .
# Residuals   10 16743750 1674375  
TukeyHSD(aov_pf) # sandy - seagrass = sig 
#                    diff         lwr       upr     p adj
# sandy-mangrove    -1575 -4083.22887  933.2289 0.2449153
# seagrass-mangrove  1225 -1064.68922 3514.6892 0.3464367
# seagrass-sandy     2800    90.80318 5509.1968 0.0430132


#### make a map for presentation 
# Load library
library(tigris)

# retreive PR shape file from US census database 
options(tigris_class = "sf")
pr_sf <- counties (state = "PR", cb = TRUE)

# map pr 
map_pr <- ggplot(data = pr_sf) +
  geom_sf(fill = "#A9A9A9", color = "white") +
  theme_minimal()

map_pr

# add san juan for talk fun and media luna and mosquito bay 
sites <- data.frame(
  site = c("Mosquito Bay", "You are here!", "Media Luna Bay", "Puerto Ferro"),
  lon = c(-65.444509, -66.077795, -65.450160,  -65.425363),
  lat = c(18.102241, 18.369389, 18.090845, 18.108360)
)

sites_sf <- st_as_sf(sites, coords = c("lon", "lat"), crs = 4326)

map_pr + 
  geom_sf(data = sites_sf, color = "aquamarine", size = 5, alpha = 0.2) +
  ggrepel::geom_text_repel(
    data = sites_sf,
    aes(geometry = geometry, label = site),
    stat = "sf_coordinates"
  ) +
  coord_sf(
    xlim = c(-67.4, -65.25),  # adjust as needed
    ylim = c(17.9, 18.7),   # adjust as needed
    expand = FALSE
  ) +
  ylab("") +
  xlab("")

# zoom on on vqs 
map_vqs <- ggplot(data = pr_sf) +
  geom_sf(fill = "#A9A9A9", color = "white") +
  coord_sf(
    xlim = c(-65.6, -65.25),  # adjust as needed
    ylim = c(18.06, 18.18),   # adjust as needed
    expand = FALSE
  ) +
  theme_minimal()

map_vqs

# add media luna and mosquito bay and puerto ferro
sites <- data.frame(
  site = c("Mosquito Bay", "Media Luna Bay", "Puerto Ferro"),
  lon = c(-65.444509, -65.450160, -65.425363),
  lat = c(18.102241,  18.090845, 18.108360)
)

sites_vqs <- st_as_sf(sites, coords = c("lon", "lat"), crs = 4326)

map_vqs + 
  geom_sf(data = sites_vqs, color = "aquamarine", size = 5, alpha= 0.2) +
  ggrepel::geom_text_repel(
    data = sites_sf,
    aes(geometry = geometry, label = site),
    stat = "sf_coordinates", 
    size = 5,  # adjust for readability
    min.segment.length = 0, # draw a line
    box.padding = 0.5,      # space around text box
    point.padding = 0.5,    # space around point
    max.overlaps = Inf      # don't limit labels
  ) +
  coord_sf(
    xlim = c(-65.6, -65.25),  # adjust as needed
    ylim = c(18.06, 18.18),   # adjust as needed
    expand = FALSE
  ) +
  ylab("") +
  xlab("")

### make a make with the three bio bays on PR 
sites_bio <- data.frame(
  site = c("Mosquito Bay", "You are here!", "Laguna Grande", "La Parguera"),
  lon = c(-65.444509, -66.077795, -65.623343,  -67.015497),
  lat = c(18.102241, 18.369389, 18.377429, 17.972514)
)

sites_sf2 <- st_as_sf(sites_bio, coords = c("lon", "lat"), crs = 4326)

# map pr bio bays 
map_bio <- ggplot(data = pr_sf) +
  geom_sf(fill = "#A9A9A9", color = "white") +
  theme_minimal()

map_bio + 
  geom_sf(data = sites_sf2, color = "aquamarine", size = 5, alpha = 0.2) +
  ggrepel::geom_text_repel(
    data = sites_sf2,
    aes(geometry = geometry, label = site),
    stat = "sf_coordinates"
  ) +
  coord_sf(
    xlim = c(-67.4, -65.25),  # adjust as needed
    ylim = c(17.9, 18.7),   # adjust as needed
    expand = FALSE
  ) +
  ylab("") +
  xlab("")

# tiny vqs map 
# colors to go wiht figures #84618E #72B3B1 #FEEE73
map_vqs + 
  geom_sf(data = sites_vqs, color = "black", fill = c("#84618E", "#72B3B1", "#FEEE73"), stroke = 1.2, shape = 21, size = 6, alpha = 1) +
  ggrepel::geom_text_repel(
    data = sites_vqs,
    aes(geometry = geometry, label = site),
    stat = "sf_coordinates",
    size = 5,  # adjust for readability
    box.padding = 0.5,      # space around text box
    point.padding = 0.5,    # space around point
    max.overlaps = Inf      # don't limit labels
  ) +
  coord_sf(
    xlim = c(-65.415, -65.46),  # adjust as needed
    ylim = c(18.085, 18.115),   # adjust as needed
    expand = FALSE
  ) +
  ylab("") +
  xlab("")

### clean data 
### making bay substrate = sandy, red mangrove = mangrove 
library(plyr)
cyst_meta <- transform(cyst_meta,
                Substrate=revalue(Substrate,c("red mangrove"="mangrove")))
cyst_meta <- transform(cyst_meta,
                       Substrate=revalue(Substrate,c("bay"="sandy")))
cyst_meta <- cyst_meta %>% filter_at(vars(Substrate),all_vars(!is.na(.)))
cyst_meta$Substrate # looks good, only 3 substrates (mangrove, sandy, seagrass) and no NAs

##### use ggpubr for better figures with stats included 
library(ggpubr)

# box plot of cysts by site 
# Change outline colors by groups: dose
# Use custom color palette
# Add jitter points and change the shape by groups

# rename from half moon bay to media luna bay 
cyst_meta <- cyst_meta %>%
  mutate(site = case_when(
    site == "Half Moon Bay" ~ "Media Luna Bay",
    TRUE ~ site
  ))
# check site groups
cyst_meta$site

c1 <- ggboxplot(cyst_meta, x = "site", y = "cells.mL",
               color = "black", fill = "site") +
  scale_fill_viridis(discrete = TRUE, alpha = 0.7) +
  
 #  stat_summary(fun=mean, geom="point", shape=8, size=3, color="red", fill="black") + # add mean 
  theme_minimal(base_size = 16) +
  theme(
    legend.position = "none"
  ) +
  ylab("Abundance of Cysts (cells/mL)") +
  xlab("") 
c1

# Add p-values comparing groups
# Specify the comparisons you want
my_comps <- list( c("Mosquito Bay", "Media Luna Bay"), c("Media Luna Bay", "Puerto Ferro"), c("Mosquito Bay", "Puerto Ferro") ) # specific comparisons
# test normality 
shapiro.test(cyst_meta$cells.mL) # not normal , use non parametric 
c1 + stat_compare_means(comparisons = my_comps, method = "wilcox.test")+ # Add pairwise comparisons p-value
  stat_compare_means(label.y = 4000, label.x = "Mosquito Bay", method = "kruskal.test")                   # Add global p-value

# i think the bar plot version is worse because of the variability and non normal distribution of data 
#bar plot version 
c1.b <- ggplot(cyst_means, aes(x = site, y = mean_cells,
                               fill = site), colour = "black")+
  geom_bar(stat = "identity", position = "dodge", width = 0.7) +
  geom_errorbar(colour = "black", ymin = (cyst_means$mean_cells - cyst_means$se_cells), ymax = (cyst_means$mean_cells + cyst_means$se_cells), position = "dodge", width = 0.7) +
  scale_fill_viridis(discrete = TRUE, alpha = 0.7) +
  theme_minimal() +
  theme(
    legend.position = "none"
  ) +
  ylab("Abundance of Cysts (cells/mL)") +
  xlab("")  +
  ylim(0,4500)
c1.b

# Add p-values comparing groups
# Specify the comparisons you want
my_comps <- list( c("Mosquito Bay", "Half Moon Bay"), c("Half Moon Bay", "Puerto Ferro"), c("Mosquito Bay", "Puerto Ferro") ) # specific comparisons
# test normality 
shapiro.test(cyst_meta$cells.mL) # not normal , use non parametric 
c1.b + # stat_compare_means(comparisons = my_comps, method = "wilcox.test") + # Add pairwise comparisons p-value
  stat_compare_means(label.y = 4000, label.x = "Mosquito Bay", method = "kruskal.test")                   # Add global p-value

# cysts by site, substrate 

c2 <- ggboxplot(cyst_meta, x = "Substrate", y = "cells.mL",
                color = "black", fill = "Substrate", facet.by = "site") +
  stat_summary(fun=mean, geom="point", shape=8, size=3, color="red", fill="black") + # add mean 
  scale_fill_viridis(discrete = TRUE, alpha = 0.7) +
  theme(
    legend.position = "none" ,
    axis.text.x = element_text(angle = 45, hjust = 1)
  ) +
  ylab("Abundance of Cysts (cells/mL)") +
  xlab("Substrate") 
c2

# Add p-values comparing groups
compare_means(cells.mL ~ Substrate, data = cyst_meta, 
              group.by = "site")
# Specify the comparisons you want
my_comps2 <- list( c("Mangrove", "Sand"), c("Mangrove", "Seagrass"), c("Sand", "Seagrass") ) # specific comparisons

# method one of adding stats # stat_compare_means
c2 + 
  stat_compare_means(label.y = 4500, label = "p.format") + 
  stat_compare_means(
    aes(label = after_stat(p.format)),
    comparisons = my_comps2,
    method = "wilcox.test"
  )
# method 2 of adding stats   # geom_pwc
c2 +
  geom_pwc(method = "wilcox_test", label = "p = {p} {p.signif}")

#bar plot version 
c2.b <- ggplot(cyst_sub_means, aes(x = site, y = mean_cells,
                               fill = Substrate), colour = "black")+
  geom_bar(stat = "identity", position = "dodge", width = 0.7) +
  geom_errorbar(colour = "black", ymin = (cyst_sub_means$mean_cells - cyst_sub_means$se_cells), ymax = (cyst_sub_means$mean_cells + cyst_sub_means$se_cells), position = "dodge", width = 0.7) +
  scale_fill_viridis(discrete = TRUE, alpha = 0.7) +
  theme_minimal() +
  theme(
    legend.position = "none"
  ) +
  ylab("Abundance of Cysts (cells/mL)") +
  xlab("")
c2.b


# test normality 
shapiro.test(cyst_meta$cells.mL) # not normal , use non parametric 
c2.b + stat_compare_means(label = "p.format")    # Use only p.format as label. Remove method name.    

# I want to do a verson with just the substrate, no sep by site 

# rename sandy to sand 
cyst_meta <- transform(cyst_meta,
                       Substrate=revalue(Substrate,c("sandy"="Sand")))
cyst_meta <- transform(cyst_meta,
                       Substrate=revalue(Substrate,c("mangrove"="Mangrove")))
cyst_meta <- transform(cyst_meta,
                       Substrate=revalue(Substrate,c("seagrass"="Seagrass")))
# reorder x axis 
cyst_meta$Substrate <- factor(cyst_meta$Substrate, levels = c("Sand", "Mangrove", "Seagrass"))

# cysts by substrate 
colors3 <- c("yellow3", "brown4", "green4") # define colors for fill to be more intuitively chosen 
c3 <- ggboxplot(cyst_meta, x = "Substrate", y = "cells.mL",
                color = "black", fill = "Substrate") +
 #  stat_summary(fun=mean, geom="point", shape=8, size=3, color="red", fill="black") + # add mean 
  scale_fill_manual(values = colors3) +
  theme_minimal(base_size = 16) +
  theme( 
    legend.position = "none" 
  ) +
  ylab("Abundance of Cysts (cells/mL)") +
  xlab("")
c3
c3 + 
  stat_compare_means(label.y = 5000) + 
  stat_compare_means(
    aes(label = after_stat(p.format)),
    comparisons = my_comps2,
    method = "wilcox.test"
  )


### new water column 
# clean data 
### making bay substrate = sandy, red mangrove = mangrove 
library(plyr)
pyro_meta <- transform(pyro_water_meta,
                       substrate=revalue(substrate,c("bay"="sandy")))
pyro_meta <- transform(pyro_meta,
                       substrate=revalue(substrate,c("outside bay"="sandy")))
pyro_meta <- transform(pyro_meta,
                       substrate=revalue(substrate,c("test"="sandy")))
pyro_meta <- pyro_meta %>%
  mutate(substrate = na_if(substrate, ""))
pyro_meta <- pyro_meta %>% filter_at(vars(substrate),all_vars(!is.na(.)))

pyro_meta$substrate # looks good, only 4 substrates (mangrove, sandy, seagrass, sargassum (could change to sandy if needed)) and no NAs
pyro_meta <- transform(pyro_meta,
                       substrate=revalue(substrate,c("sargassum"="sandy"))) # not enough reps, just meant floating sargassum 

# rename from half moon bay to media luna bay 
pyro_meta <- pyro_meta %>%
  mutate(site = case_when(
    site == "Half Moon Bay" ~ "Media Luna Bay",
    TRUE ~ site
  ))
# reorder x axis 
pyro_meta$site <- factor(pyro_meta$site, levels = c("Mosquito Bay", "Media Luna Bay", "Puerto Ferro"))

# Plot by site

p1 <- ggplot(pyro_meta, aes(x=site, y=cells.mL,  fill = site), colour = "black") +
  geom_boxplot() +
  # stat_summary(fun=mean, geom="point", shape=8, size=3, color="red", fill="black") + # add mean 
  scale_fill_viridis(discrete = TRUE, alpha=0.6) +
  theme_minimal(base_size = 16) +
  theme(
    legend.position="none"
  ) +
  theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank()) +
  xlab("") +
  ylab("Pyrodinium water column abundance (cells/mL)") 
p1

# get sample sizes 
table(pyro_meta$site)

# test normality 
shapiro.test(pyro_meta$cells.mL) # not normal , use non parametric 

# comparisons 
my_comps <- list( c("Mosquito Bay", "Media Luna Bay"), c("Media Luna Bay", "Puerto Ferro"), c("Mosquito Bay", "Puerto Ferro") ) # specific comparisons

p1 + stat_compare_means(comparisons = my_comps, method = "wilcox.test")+ # Add pairwise comparisons p-value
  stat_compare_means(label.y = 350)                   # Add global p-value

### now by site, substrate 

p2 <- ggboxplot(pyro_meta, x = "substrate", y = "cells.mL",
                color = "black", fill = "substrate", facet.by = "site") +
  stat_summary(fun=mean, geom="point", shape=8, size=3, color="red", fill="black") + # add mean 
  scale_fill_viridis(discrete = TRUE, alpha = 0.7) +
  theme(
    legend.position = "none" ,
    axis.text.x = element_text(angle = 45, hjust = 1)
  ) +
  ylab("Pyrodinium water column abundance (cells/mL)") +
  xlab("Substrate") 
p2

# Add p-values comparing groups
compare_means(cells.mL ~ substrate, data = pyro_meta, 
              group.by = "site")

# Specify the comparisons you want
my_comps2 <- list( c("mangrove", "sandy"), c("mangrove", "seagrass"), c("sandy", "seagrass") ) # specific comparisons

# method one of adding stats # stat_compare_means
p2 + 
  stat_compare_means(label.y = 375, label = "p.format") + 
  stat_compare_means(
    aes(label = after_stat(p.format)),
    comparisons = my_comps2,
    method = "wilcox.test"
  )


######### new code from may 28th 2026
# load cleaned new data 
pyro_ <- read.csv("~/Downloads/pyro_20260526 - data (6).csv") # new pyro GDD
clean_pyro <- pyro_
#clean_pyro <-read.csv("~/Documents/ReichLab/summer26/clean_pyro_20260526 .csv")

# plot water pyro 
# events_per_mL is the important count column 

pyro_water <- clean_pyro %>%
  filter(type == "w") 
pyro_water1 <- pyro_water[!is.na(pyro_water$cells_mL_GDD), ]

# mean of events per ml by bay , month 
# create std error formula 
std <- function(x) sd(x)/sqrt(length(x))

pyro_w_sum <- pyro_water1 %>%
  group_by(month, site, new_station) %>%
  mutate(
    mean_w = mean(cells_mL_GDD),
    std_w = std(cells_mL_GDD)
  )

 
pyro_w_gg <- ggplot( pyro_w_sum, aes(x = site, y= mean_w)) +
  geom_bar(stat = "identity", position = "identity") + 
  geom_errorbar(aes(ymax = c(mean_w + std_w), ymin = c(mean_w - std_w)), width = 0.4, stat = "identity", position = "identity") +
  scale_y_continuous(limits=c(0,115)) + #otherwise it removes alot of samples, now only removing gz
  facet_grid(~ month) +
  theme_minimal()

pyro_w_gg

# sampling site, mb 2026
pyro_w_sums <- pyro_water1 %>%
  group_by(site, month, new_station) %>%
  mutate(
    mean_w = mean(cells_mL_GDD),
    std_w = std(cells_mL_GDD),
    na.rm = TRUE
  )

pyro_w_gg4 <- pyro_w_sums %>%
  filter(month != 'march' ) %>%
  filter(site =="MB") %>%
  ggplot( aes(x = new_station, y= mean_w)) +
  geom_bar(stat = "identity", position = "identity") + 
  geom_errorbar(aes(ymax = c(mean_w + std_w), ymin = c(mean_w - std_w)), width = 0.4, stat = "identity", position = "identity") +
  scale_y_continuous(limits=c(0,500)) + #otherwise it removes alot of samples, now only removing gz
  theme_minimal() +
  labs(
    x = "Station, mb", 
    y = "P. bahamense water column abundance (cells/mL)"
  ) +
  facet_grid(~month)

pyro_w_gg4

## try again with box plot of GDD values 

pyro_w_box <- ggplot(pyro_w_sum, aes(x=site, y = cells_mL_GDD)) +
  geom_boxplot(aes(fill = month)) +
  facet_grid(~month) +
  labs(
    y = "P. bahamense abundance (water column, cells/mL)",
    x = "Bay"
  ) 

pyro_w_box

# compare with EG values 

pyro_w_box2 <- ggplot(pyro_w_sum, aes(x=site, y = cells_mL_EG)) +
  geom_boxplot() +
  facet_grid(~month) +
  theme_minimal()
pyro_w_box2

# repeat with sediments 
# events_per_mL is the important count column 

pyro_sed <- clean_pyro %>%
  filter(type == "s")
pyro_sed1 <- pyro_sed[!is.na(pyro_sed$cells_mL_GDD ), ]
# mean of events per ml by bay , month 

pyro_s_sum <- pyro_sed1 %>%
  group_by(site, month) %>%
  mutate(
    mean_s = mean(cells_mL_GDD), # I think the gate emily and i made together are better but don't have the may processed for that 
    std_s = std(cells_mL_GDD)
  )


pyro_s_gg <- ggplot( pyro_s_sum, aes(x = site, y= mean_s, fill = month)) +
  geom_bar(stat = "identity", position = "identity") + 
  geom_errorbar(aes(ymax = c(mean_s+ std_s), ymin = c(mean_s - std_s)), width = 0.4) +
  facet_grid( ~ month) +
  theme_minimal() 


pyro_s_gg


# split these by substrate 
pyro_sub <- pyro_sed1 %>%
  group_by(site, month, benthos_consolidated) %>%
  mutate(mean_sub = mean(cells_mL_GDD),
         std_sub = std(cells_mL_GDD))



#plot
pyro_s_gg2 <- ggplot( pyro_sub, aes(x = benthos_consolidated, y= mean_sub, fill = site)) +
  geom_bar(stat = "identity", position = "identity") + 
  geom_errorbar(aes(ymax = c(mean_sub+ std_sub), ymin = c(mean_sub - std_sub)), width = 0.4) +
  facet_grid(month ~ site) +
  theme_minimal()+
  labs(
    x = "benthos type",
    y = "P. bahamense cyst abundance (cells/mL)"
  )

pyro_s_gg2


### I want to filter just for may 2026 and look at day v night btwn mb and pf 
maydfmbpf <- pyro_water %>%
  filter(month=="may") %>%
  filter(site %in% c("MB", "PF")) %>%
  group_by(site, time) %>% # important to restat with time grouping 
  mutate(
    mean_w2 = mean(cells_mL_GDD),
    std_w2 = std(cells_mL_GDD),
    na.rm = TRUE
  )
  
color2 <- c("yellow1", "purple4")
nightday <- ggplot(maydfmbpf, aes(x=time, y=mean_w2, fill = time)) +
  geom_bar(stat = "identity", position = "identity") +
  geom_errorbar(aes(ymin=c(mean_w2 - std_w2), ymax=c(mean_w2 + std_w2)), width = 0.4) +
  scale_fill_manual(values = color2) +
  facet_wrap(~site) +
  labs(
    x = "Sampling Time", 
    y = "P. bahamense cells/mL"
 ) +
  theme_minimal()
nightday

# just may 2026 look at restoration v not restoration 
mayrestorationMB <- pyro_sed1 %>%
  filter(month=="may") %>%
  filter(site %in% c("MB")) %>%
  group_by(station, time) %>% # important to regroup with station to look at within bay changes 
  mutate(
    mean_w3 = mean(cells_mL_GDD),
    std_w3 = std(cells_mL_GDD),
    na.rm = TRUE
  )

restorationlabels <- c("n"="non-restoration site", "y"="restoration site")

mb2026 <- ggplot(mayrestorationMB, aes(x=station, y=mean_w3, fill = kayak_launch.)) +
  geom_bar(stat = "identity", position = "identity") +
  geom_errorbar(aes(ymin=c(mean_w3 - std_w3), ymax=c(mean_w3 + std_w3)), width = 0.4) +
  # facet_grid(~restoration., labeller = as_labeller(restorationlabels)) +
  scale_fill_manual(values = c("black", "yellow")) +
  labs(
    x = "MB sampling station (may 2026)",
    y = "P. bahamense cyst abundance (cells/mL)"
  )

mb2026 # lots of within bay variation, need to explore with other bays 

# just site no substrates 

# just mb substrates 
mbsub  <- pyro_sed1 %>%
  filter(site %in% c("MB")) %>%
  group_by(month, benthos_consolidated, restoration.) %>% # important to regroup with station to look at within bay changes 
  mutate(
    mean_w4 = mean(cells_mL_GDD),
    std_w4 = std(cells_mL_GDD),
    na.rm = TRUE
  )

mbsubs <- mbsub %>%
  filter(month == "may") %>%
  ggplot( aes(x=benthos_consolidated , y=mean_w4, fill = benthos_consolidated)) +
  geom_bar(stat = "identity", position = "identity") +
  geom_errorbar(aes(ymin=c(mean_w4 - std_w4), ymax=c(mean_w4 + std_w4)), width = 0.4) +
  facet_grid(month~restoration.) +
  scale_fill_manual(values = c("darkgreen", "lightgreen", "tan")) +
  labs(
    x = "benthic substrate (may 2026)",
    y = "P. bahamense cyst abundance (cells/mL)"
  )

mbsubs



####### JULY 9th coding 

# load cleaned new data 
pyro_ <- read.csv("~/Downloads/pyro_20260526 - data (7).csv") # new pyro GDD
clean_pyro <- pyro_
#clean_pyro <-read.csv("~/Documents/ReichLab/summer26/clean_pyro_20260526 .csv")

# plot water pyro 

pyro_water <- clean_pyro %>%
  filter(type == "w") 
pyro_water1 <- pyro_water[!is.na(pyro_water$cells_mL_GDD), ]

# mean of events per ml by bay , month 
# create std error formula 
std <- function(x) sd(x)/sqrt(length(x))

pyro_w_sum <- pyro_water1 %>%
  group_by(site, new_station) %>%
  mutate(
    mean_w = mean(cells_mL_GDD),
    std_w = std(cells_mL_GDD)
  )

### First figure: 
### wc by bay/station 
pyro_w_gg <- ggplot( pyro_w_sum, aes(x = new_station, y= mean_w, fill = site)) +
  geom_bar(stat = "identity", position = "identity") + 
  geom_errorbar(aes(ymax = c(mean_w + std_w), ymin = c(mean_w - std_w)), width = 0.4, stat = "identity", position = "identity") +
  # scale_y_continuous(limits=c(0,115)) + #otherwise it removes alot of samples, now only removing gz
  theme_minimal() +
  facet_grid(~site, scales = "free_x") +
  labs(
    x = "Sampling Station", 
    y = "P. bahamense abundance in the water column (cells/mL)"
  )

pyro_w_gg

## stat 1: compare water column average by bay and then within bays by station
# test normality / assumptions
hist(pyro_water1$cells_mL_GDD)
shapiro.test(pyro_water1$cells_mL_GDD)
library(car)
leveneTest(cells_mL_GDD ~ site, data = pyro_water1)

# assumptions violated so doing non parametric test 
# Between-site
kruskal.test(cells_mL_GDD ~ site, data = pyro_water1)
# data:  cells_mL_GDD by site
# Kruskal-Wallis chi-squared = 31.188, df = 3, p-value = 7.761e-07 # sig 

# next do wilcox to see which are sig (post-hoc BH)
pairwise.wilcox.test(pyro_water1$cells_mL_GDD, pyro_water1$site,
                     p.adjust.method = "BH")

# 
#    HMB     MB      PF   
# MB 2.3e-05 -       -    
# PF 0.013   0.013   -    
# SB 0.032   6.6e-05 0.410
# P value adjustment method: BH 

## by site, within station 
# sun bay - t test because only 2 sites 
sun <- pyro_water1 %>%
  filter(site =="SB")

t.test(cells_mL_GDD ~ new_station, data = sun)
# 	Welch Two Sample t-test
# data:  cells_mL_GDD by new_station
# t = -4.4721, df = 45, p-value = 5.209e-05
# alternative hypothesis: true difference in means between group 1 and group 2 is not equal to 0
# 95 percent confidence interval:
#  -13.693903  -5.189474
# sample estimates:
#  mean in group 1 mean in group 2 
# 0.000000        9.441689 

# mosquito bay 
mos <- pyro_water1 %>%
  filter(site =="MB")

kruskal.test(cells_mL_GDD ~ new_station, data = mos)
# Kruskal-Wallis rank sum test
# data:  cells_mL_GDD by new_station
# Kruskal-Wallis chi-squared = 8.3831, df = 7, p-value = 0.3

# puerto ferro 
peu <- pyro_water1 %>%
  filter(site =="PF")

kruskal.test(cells_mL_GDD ~ new_station, data = peu)
# Kruskal-Wallis chi-squared = 3.846, df = 5, p-value = 0.5718

# half moon bay 
hal <- pyro_water1 %>%
  filter(site =="HMB")

kruskal.test(cells_mL_GDD ~ new_station, data = hal)

# 	Kruskal-Wallis rank sum test
# data:  cells_mL_GDD by new_station
# Kruskal-Wallis chi-squared = 2.8827, df = 4, p-value = 0.5777


### second figure: 
### cysts by bay/station 
pyro_sed <- clean_pyro %>%
  filter(type == "s") 
pyro_sed1 <- pyro_sed[!is.na(pyro_sed$cells_mL_GDD), ]

# mean of events per ml by site, new station 

pyro_w_sum1 <- pyro_sed1 %>%
  group_by(site, new_station) %>%
  mutate(
    mean_s = mean(cells_mL_GDD),
    std_s = std(cells_mL_GDD)
  )

pyro_s_gg <- ggplot( pyro_w_sum1, aes(x = new_station, y= mean_s, fill = site)) +
  geom_bar(stat = "identity", position = "identity") + 
  geom_errorbar(aes(ymax = c(mean_s + std_s), ymin = c(mean_s - std_s)), width = 0.4, stat = "identity", position = "identity") +
  # scale_y_continuous(limits=c(0,115)) + #otherwise it removes alot of samples, now only removing gz
  theme_minimal() +
  facet_grid(~site, scales = "free_x") +
  labs(
    x = "Sampling Station", 
    y = "P. bahamense abundance in the sediments (cells/mL)"
  )

pyro_s_gg

## stat 1: compare sediment average by bay and then within bays by station
# test normality / assumptions
hist(pyro_sed1$cells_mL_GDD)
shapiro.test(pyro_sed1$cells_mL_GDD)
leveneTest(cells_mL_GDD ~ site, data = pyro_sed1)

# assumptions violated so doing non parametric test 
# Between-site
kruskal.test(cells_mL_GDD ~ site, data = pyro_sed1)
# data:  cells_mL_GDD by site
#Kruskal-Wallis chi-squared = 37.08, df = 3, p-value = 4.425e-08 # sig 

# next do wilcox to see which are sig (post-hoc BH)
pairwise.wilcox.test(pyro_sed1$cells_mL_GDD, pyro_sed1$site,
                     p.adjust.method = "BH")
# 	Pairwise comparisons using Wilcoxon rank sum test with continuity correction 
# data:  pyro_sed1$cells_mL_GDD and pyro_sed1$site 
#.   HMB     MB      PF     
# MB 1.9e-05 -       -      
# PF 0.00964 0.21888 -      
# SB 6.6e-06 0.00139 0.00022
# P value adjustment method: BH 


## by site, within station 
# sun bay - t test because only 2 sites 
sun1 <- pyro_sed1 %>%
  filter(site =="SB")

t.test(cells_mL_GDD ~ new_station, data = sun1)
# 	Welch Two Sample t-test
# data:  cells_mL_GDD by new_station
# t = -0.68733, df = 9.0891, p-value = 0.509
# alternative hypothesis: true difference in means between group 1 and group 2 is not equal to 0
# 95 percent confidence interval:
#  -43.87378  23.40226
# sample estimates:
#  mean in group 1 mean in group 2 
# 28.97632        39.21208 

# mosquito bay 
mos1 <- pyro_sed1 %>%
  filter(site =="MB")

kruskal.test(cells_mL_GDD ~ new_station, data = mos1)
# Kruskal-Wallis chi-squared = 8.5881, df = 6, p-value = 0.1981

# puerto ferro 
peu1 <- pyro_sed1 %>%
  filter(site =="PF")

kruskal.test(cells_mL_GDD ~ new_station, data = peu1)
# Kruskal-Wallis chi-squared = 30.923, df = 6, p-value = 2.623e-05 # sig 
# next do wilcox to see which are sig (post-hoc BH)
pairwise.wilcox.test(peu1$cells_mL_GDD, peu1$new_station,
                     p.adjust.method = "BH")
#   1      2      3      4      5      6     
# 2 0.0362 -      -      -      -      -     
# 3 0.0011 0.1336 -      -      -      -     
# 4 0.0150 0.2754 0.1935 -      -      -     
# 5 0.0150 0.1336 0.3291 0.1750 -      -     
# 6 0.0150 0.1336 0.6053 0.1750 1.0000 -     
# 7 0.0011 0.1336 0.8058 0.2427 0.3291 0.4710

# half moon bay 
hal1 <- pyro_sed1 %>%
  filter(site =="HMB")

kruskal.test(cells_mL_GDD ~ new_station, data = hal1)
# Kruskal-Wallis chi-squared = 2.4471, df = 3, p-value = 0.4849


### third figure: sediment by microenvironment 
# mean of events per ml by site, new station , benthos

pyro_w_sum2 <- pyro_sed1 %>%
  group_by(site, new_station, benthos_consolidated) %>%
  mutate(
    mean_s2 = mean(cells_mL_GDD),
    std_s2 = std(cells_mL_GDD)
  )

pyro_s_gg2 <- ggplot( pyro_w_sum2, aes(x = new_station, y= mean_s2, fill = site)) +
  geom_bar(stat = "identity", position = "identity") + 
  geom_errorbar(aes(ymax = c(mean_s2 + std_s2), ymin = c(mean_s2 - std_s2)), width = 0.4, stat = "identity", position = "identity") +
  # scale_y_continuous(limits=c(0,115)) + #otherwise it removes alot of samples, now only removing gz
  theme_minimal() +
  facet_grid(benthos_consolidated~site, scales = "free_x") +
  labs(
    x = "Sampling Station", 
    y = "P. bahamense abundance in the sediments (cells/mL)"
  )

pyro_s_gg2

# trying again no stations
pyro_w_sum3 <- pyro_sed1 %>%
  group_by(site, benthos_consolidated) %>%
  mutate(
    mean_s3 = mean(cells_mL_GDD),
    std_s3 = std(cells_mL_GDD)
  )

pyro_s_gg3 <- ggplot( pyro_w_sum3, aes(x = benthos_consolidated, y= mean_s3, fill = site)) +
  geom_bar(stat = "identity", position = "identity") + 
  geom_errorbar(aes(ymax = c(mean_s3 + std_s3), ymin = c(mean_s3 - std_s3)), width = 0.4, stat = "identity", position = "identity") +
  # scale_y_continuous(limits=c(0,115)) + #otherwise it removes alot of samples, now only removing gz
  theme_minimal() +
  facet_grid(~site, scales = "free_x") +
  labs(
    x = "Benthos type", 
    y = "P. bahamense abundance in the sediments (cells/mL)"
  )

pyro_s_gg3

### stats for no stations, within each bay between benthos 
# KW or t test based on number of comparisons (3 v 2) 

# sunbay t test 
t.test(cells_mL_GDD ~ benthos_consolidated, data = sun1)
# Welch Two Sample t-test
# data:  cells_mL_GDD by benthos_consolidated
# t = 3.0146, df = 48.699, p-value = 0.004078
# alternative hypothesis: true difference in means between group sg and group y is not equal to 0
# 95 percent confidence interval:
#   11.03879 55.20371
# sample estimates:
#  mean in group sg  mean in group y 
#.  46.39571         13.27446 

# mb kw 
kruskal.test(cells_mL_GDD ~ benthos_consolidated, data = mos1)
# Kruskal-Wallis chi-squared = 0.46022, df = 2, p-value = 0.7944

# hmb t test 
t.test(cells_mL_GDD ~ benthos_consolidated, data = hal1) 
# data:  cells_mL_GDD by benthos_consolidated
# t = 1.5499, df = 6.0504, p-value = 0.1717
# alternative hypothesis: true difference in means between group sg and group y is not equal to 0
# 95 percent confidence interval:
#   -423.0538 1893.0538
# sample estimates:
#   mean in group sg  mean in group y 
# 1860             1125 

# pf kw 
kruskal.test(cells_mL_GDD ~ benthos_consolidated, data = peu1)
# Kruskal-Wallis chi-squared = 2.5857, df = 2, p-value = 0.2745

#### last figure: 
#### proportion of wc to s for the may and aug samples 

# calc proportions
cells_prop <- clean_pyro %>%
  filter(month != "march") %>%
  filter(type %in% c("w", "s"), !is.na(cells_mL_GDD)) %>%
  group_by(site, new_station, type) %>%
  summarise(mean_cells = mean(cells_mL_GDD), .groups = "drop") %>%
  pivot_wider(names_from = type, values_from = mean_cells, values_fill = 0) %>%
  mutate(
    total = w + s,
    prop_w = w / total,
    prop_s = s / total
  )

cells_prop

# clean to remove NaN proportions
cells_prop %>% filter(total == 0)
cells_prop <- cells_prop %>%
  mutate(across(c(prop_w, prop_s), ~ ifelse(total == 0, NA, .)))

# plot 
cells_prop_long <- cells_prop %>%
  select(site, new_station, prop_w, prop_s) %>%
  pivot_longer(cols = c(prop_w, prop_s), names_to = "type", values_to = "proportion")

ggplot(cells_prop_long, aes(fill=type, y=proportion, x=site)) + 
  geom_bar(position="fill", stat="identity") +
  facet_grid(~new_station)

###### map study sites 
# load packages
library(tidyverse)
library(sf)
library(mapview)

# load data with coordinates of sampling locations
metadata_2026 <- read.csv("~/Documents/ReichLab/summer26/pyro_summer26/Vieques_field_data_2026.csv")
# clean to remove the one 

# plot 
mapview(metadata_2026, xcol = "Longitude_W", ycol = "Latitude_N", grid = FALSE)

vqs_sf <- st_as_sf(metadata_2026, coords = c("Longitude_W", "Latitude_N"),  crs = 4326)


# check map types 
mapviewGetOption("basemaps")
# mapview(sbux_sf)
vqs_map <- mapview(vqs_sf, zcol = "Day_or_Night" ,map.type = "OpenTopoMap"  ,color = c("yellow", "purple")) 
vqs_map
