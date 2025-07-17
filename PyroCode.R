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



