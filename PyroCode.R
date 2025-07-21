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
  group_by(Substrate) %>%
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
cyst_means <- cyst_meta %>%
  filter(!is.na(cells.mL), Substrate != "") %>%
  group_by(site, Substrate) %>%
  summarise(mean_cells = mean(cells.mL),
            se_cells = std(cells.mL),
            .groups = "drop")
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



