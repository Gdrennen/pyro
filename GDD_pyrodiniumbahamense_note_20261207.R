# The purpose of this code is to create figures and run statistical analyses for our Pyrodinium bahamense 
# research note. 
# Genevieve Dallmeyer-Drennen
# last update : 12/07/ 2026

# load necessary packages
library(tidyverse)
library(scatterpie)
library(sf)  
library(tigris)
library(stringr)

# load cleaned new data 
pyro_ <- read.csv("/Users/evedrennen/Documents/ReichLab/summer25/pyro/pyro_20261115.csv") # new pyro GDD



# create std error formula 
std <- function(x) sd(x)/sqrt(length(x))

# adding column to report cells/L instead of cells/mL, as this is standard in HABs research and is 
# reported by the conservation trust on Vieques and changing rest of code to reflect this 
clean_pyro <- pyro_ %>%
  mutate(cells_L = cells_mL_GDD*1000)

#######-------- Figure 1 - map of sample sites
# Figure 1 legend: Sampling locations on the island of Vieques, Puerto Rico. 
# Water column and sediment samples were collected in March 2025 from Mosquito Bay (MB, blue), 
# Puerto Ferro Bay (PF, orange), and Half Moon Bay (HMB, green); in August 2025 from MB, and Sun Bay (SB, yellow); 
# and in May 2026 from MB, PF, and SB. HMB was not possible to sample from in August 2025 or May 2026 due to a bay-wide 
# Sargassum bloom in a late stage of decomposition. In MB and PF, sampling sites located in the bay mouth are differentiated 
# (light blue, light orange respectively).  

# note: panel A (PR archipelago map), Panel C vieques map (vqsmap), and panel B inset (map stations) were created separately in R and combined using PowerPoint
# note: dots color coded to the inset color scheme (colorsbay6) with bay names abbreviations were added in powerpoint to vqsmap
# note: powerpoint was used for final adjustments to font style and size 

# make base map, filter global data down to Puerto Rico 
pr_counties <- counties(state = "PR", cb = TRUE)
pr_outline <- st_union(pr_counties) # so I can get the border of the islands without all the counties
# Filter specifically for Vieques Municipio
vqs <- pr_counties %>% 
  filter(NAME == "Vieques")

prmap <- ggplot(data = pr_counties) +
  theme_classic() +
  geom_sf(data = pr_counties, fill = "black", color = NA) +
  geom_sf(data = vqs, fill = "grey") +
  geom_sf(data = pr_counties, fill = NA, color = "black", linewidth = 0.3) +
  coord_sf(xlim = c(-67.2, -65)) # filter out isle de mona for ease of planelling (otherwise tooooo rectangular)

prmap # Figure 1 panel A


# map of Vieques for the main panel 
vqsmap <- ggplot(data = vqs) + 
  geom_sf(fill = "grey", color = "black", size = 0.5, linewidth = 0.3) +
  theme_classic() 
vqsmap # figure 1, panel C

# load data with coordinates of sampling locations
# in order to unify sites and reduce number of plots I picked the day sampling coordinates as 
# the coordinates to represent the site and I reduced hmb sites to one as the sample size was small and the bay is tiny
coords <- read.csv("/Users/evedrennen/Documents/ReichLab/summer25/pyro/site_coords_new.csv")

# need to merge with dataset clean_pyro , create factors 
coords$new_station <- as.factor(coords$new_station) # cleaning as site numbers changed between years
clean_pyro$new_station <- as.factor(clean_pyro$new_station)

clean_pyro1 <- clean_pyro %>%
  filter(count_method == "flow") # no hemocytometer data for final figures

# concatenate to differentiate btwn station and bay 
clean_pyro1$id <- paste(clean_pyro1$site , clean_pyro1$new_station , sep = "")

# check on hmb site coords or reduce to one site (no other coordinates, reduce to one site)
# This finds any text starting with 'HMB' and overwrites it with 'HMB1'
clean_pyro1 <- clean_pyro1 %>% 
  mutate(id = ifelse(str_detect(id, "^HMB"), "HMB1", id))


# create dataset for mapping sample sites (merge dataset with coordinate df), create grouping variable  incorporating bay (site) and in_channel (n codes for not a site in a channel, y codes for site within a channel opening with the ocean)
formap <- clean_pyro1 %>%
  mutate(channel = interaction(site, in_channel, sep = "_"))  %>%
  left_join(coords, by = "id") 
formap

# color scheme for Fig. 1 inset: 
# set order of factor (channel) so that the blue is mosquito bay, the orange is puerto ferro, the yellow is sun bay, and the green is half moon bay. 
# light blue is the mosquito bay channel, lighter orange is the puerto ferro channel. half moon bay and sun bay do not have channels. 
colorsbay6 <- c("MB_n" = "#0072B2", "MB_y"= "#56B4E9", "PF_n" = "#D55E00", "PF_y" = "#E69F00", "SB_n" = "#F0E442", "HMB_n" = "#009E73")

# plot inset, zoomed in on sample sites from vqs map 
mapstations <- ggplot() +
  geom_sf(data = vqs, fill = "grey", color = "black", size = 0.5) +
  theme_classic() +
  geom_point(aes(x = Longitude_W, y = Latitude_N, color = channel),
             data = formap,   size = 3) +
  scale_color_manual(values = colorsbay6) +
  coord_sf(xlim = c(-65.418, -65.467), ylim = c(18.083 ,18.115))  # zoom on bays


mapstations # figure 1, panel B 


######------- Fig. 2: 
# Figure 2. Mean proportion of P. bahamense putative vegetative cells in the water column (blue) to putative P. bahamense cysts (brown) (cells L-1) in the sediments across sampling stations across Mosquito Bay (MB), Puerto Ferro (PF), and Sun Bay (SB) in May 2026. Half Moon Bay (HMB) was not sampled in May 2026. The latitude and longitude of the pie charts represents the sampling site, and the radius length of the pie chart is proportional to the total abundance of P. bahamense cells across the sediments and water column at each site. As such, the results can be visually skewed if missing representation from either cysts or vegetative cells; the population in the middle of MB is the smallest dot within MB but has the second highest mean water column densities. 


# note: radius scale and color scheme were moved to include both within the white space of the plot to conserve space using powerpoint
# note: axes titles, legend titles, overall fonts and sizes were finalized in powerpoint
# note: abbreviated bay labels (black) were added to the figure in powerpoint


### calculate the proportion of cysts in the sediments to vegetative cells in the water column by site, bay
# this figure is specifically may 2026 because it represents the most complete sampling effort, but March 2025 and August 2025
# are in the supplementary figures (supplementary figure 2, 3, respectively) with code below, in separate sections

# compute the radius first 
k = 0.0000000019 # scaling value can adjust to ensure all scatter pie charts are visible but keep consistent between monthly plots for continuity and clarity

# map color scheme 
map_colors <- c("#cc6633", "#3366cc" ) # #cc6633 = proportion of cysts in the sediments, #3366cc = proportion of vegetative cells in water column 

# may
may_cells <- clean_pyro1 %>%
  filter(month == "may") # filter for just may sampling time point 


cells_prop_may <- may_cells %>%
  group_by(id, type) %>%
  summarise(mean_cells = mean(cells_L, na.rm = TRUE), .groups = "drop") %>%
  pivot_wider(names_from = type, values_from = mean_cells, values_fill = 0) %>%
  mutate(
    total  = w + s, # will sclae into radius of the pie charts 
    prop_w = ifelse(total == 0, NA, w / total), # proportion of water column cells compared with total 
    prop_s = ifelse(total == 0, NA, s / total) # proportion of sediment cells compared with total 
  ) %>%
  left_join(coords, by = "id") %>%
  drop_na() 

cells_prop_may

radius_vectormay <- k * cells_prop_may$total # introduce small scaling vector to increase visibility 

map_may <- ggplot() +
  geom_sf(data = vqs, fill = "grey", color = "black", size = 0.5) +
  scale_fill_manual(values = map_colors) +
  geom_scatterpie(aes(x = Longitude_W, y = Latitude_N, group = id, r=k * total), # random small scaling number, introduced sqrt to have a less extreme increase in cells between magnitudes 
                  data = cells_prop_may, cols = c("prop_s", "prop_w") ,
                  colour = "black", linewidth = 0.3, alpha = 0.75) +
  geom_scatterpie_legend(radius = radius_vectormay ,
                         x = -65.43,         
                         y = 18.09,
                         n = 3, 
                         labeller = function(r) scales::scientific ((r / k), digits = 2)) + # converts back into cell counts from scaling vector
  coord_sf(xlim = c(-65.42, -65.464), ylim = c(18.085 ,18.115)) + # zoom on bays 
  theme_classic( ) +
  labs(
    x = "may"
  )

map_may # figure 2! 

########-------------- Figure 3 
# Figure 3. Mean abundance of P. bahamense cysts (cells/L ±SE) in the sediments across benthic microenvironments 
# within Mosquito Bay (mangroves, seagrass, sand/silt); between restoration and naturally established sites within MB. 
# Within each box horizontal black lines represent the median, the lower and upper hinges correspond to the 25th and 75th percentiles, 
# and the whiskers denote the smallest value that is at most the distance between the interquartile range*1.5. 
# Any outliers beyond these ranges would be represented as points. 

# note: powerpoint was used to finalize font styles, sizes, legend labels

# filter larger dataset to just analyze cyst abundances from the sediments 
pyro_sed <- clean_pyro %>%
filter(type == "s") %>%
  filter(count_method == "flow") # just flow cytometer 
pyro_sed <- pyro_sed[!is.na(pyro_sed$cells_L), ] # remove NAs

# zoom in on just the sediments within MB 
MB <- pyro_sed %>%
  filter(site == "MB")

# color scheme for benthic microenevironments 
colors3 <- c( "#656d4a", "#adc178", "#fefae0")

# labels for the categories of benthic microenviros 
labels_b <- c("Mangrove", "Seagrass", "Silt/Sand")

# labels for naturally established (n)/ restored benthos (y)
labels_r <- c("n" = "Naturally Established", "y" = "Restored Benthos") 
# between restored/ non restored
s_MB <- ggplot( MB, aes(x = benthos_consolidated, y= cells_L, fill = benthos_consolidated)) +
  geom_boxplot(stat = "boxplot", position = "dodge2") +
  theme_minimal() +
  scale_fill_manual(values = colors3) + 
  scale_x_discrete(label = labels_b) + 
  facet_grid(~restoration., labeller = as_labeller(labels_r)) +
  labs(
    x = "Benthic Microenvironment", 
    y = "P. bahamense abundance in the Sediment between restoration areas, non-restoration areas (cells/L)"
  )

s_MB # figure 3! 

## ------------------------------------------------------------------------------

# supplementary figures! 

## --------------------------------------------------------------

########## Supplementary Figure 3 
# Figure legend: Mean proportion of P. bahamense vegetative cells (blue) to P. bahamense cysts (brown) (cells/L) 
# in the sediments across sampling stations across Mosquito Bay (MB), and Sun Bay (SB) in August 2025. 
# HMB and PF were not sampled in August 2025. The latitude and longitude of the pie charts is representative of the sampling site,
# and the size of the pie chart represents the square root of the total abundance of P. bahamense across the sediments and water column at each site.

# note: these calculations were performed as described above for figure 2 
# note: radius scale and color scheme were moved to include both within the white space of the plot to conserve space using powerpoint
# note: axes titles, legend titles, overall fonts and sizes were finalized in powerpoint
# note: abbreviated bay labels (black) were added to the figure in powerpoint

aug_cells <- clean_pyro1 %>%
  filter(month == "august")

cells_prop_aug <- aug_cells %>%
  group_by(id, type) %>%
  summarise(mean_cells = mean(cells_L, na.rm = TRUE), .groups = "drop") %>%
  pivot_wider(names_from = type, values_from = mean_cells, values_fill = 0) %>%
  mutate(
    total  = w + s,
    prop_w = ifelse(total == 0, NA, w / total),
    prop_s = ifelse(total == 0, NA, s / total)
  ) %>%
  left_join(coords, by = "id") %>%
  drop_na() 

# change order so smallest dot is plotted last 



radius_vectoraug <- k * cells_prop_aug$total

# make r column before plotting so that it can be sorted and plotted in order,  into a column named `r`, then arrange descending so big pies draw first
df_plot <- cells_prop_aug %>%
  mutate(r = k* total) %>% 
  arrange(desc(r))

sfig3 <- ggplot() +
  geom_sf(data = vqs, fill = "grey", color = "black", size = 0.5) +
  geom_scatterpie(aes(x = Longitude_W, y = Latitude_N, group = id, r=k * total), # k = random small scaling number 
                  data = df_plot, cols = c("prop_s", "prop_w") , 
                  colour = "black", linewidth = 0.3,alpha = 0.75, sorted_by_radius = TRUE) +
  scale_fill_manual(values = map_colors) +
  geom_scatterpie_legend(radius = radius_vectoraug ,
                         x = -65.43,         
                         y = 18.089,
                         n = 5,
                         labeller = function(r) (scales::scientific ((r / k), digits = 2))) + # converts back into cell counts from scaling vector
  coord_sf(xlim = c(-65.42, -65.464), ylim = c(18.085 ,18.115)) + # zoom on bays 
  theme_classic() +
  labs(
    x = "august"
  )

sfig3

######## Supplementary Figure 4
# Figure legend: P. bahamense density in the water column (cells/L) across Vieques bays in March 2025 across HMB (n=16), 
# MB (n=4), PF (n=10). Sediment samples for flow cytometer analysis were not taken in March 2025. 
# Within each box horizontal black lines represent the median, the lower and upper hinges correspond to the 25th and 75th percentiles, 
# and the whiskers denote the smallest value that is at most the distance between the interquartile range*1.5. 
# Any outliers beyond these ranges would be represented as points. 

#note: font styles and sizes, axes titles, tick labels, legend labels were finalized in powerpoint

# march only has water column sampling that was emmuerated via flow cytometer, thus the scatterpie figure of the other sampling timepoints
# could not be made 

# filter data to just include water column data collected via flow cytometer 
pyro_water <- clean_pyro %>%
  filter(type == "w") %>%
  filter(count_method == "flow")
pyro_water <- pyro_water[!is.na(pyro_water$cells_L), ] # remove NAs

# filter for just march 
march_water <- pyro_water %>%
  filter(month == "march")

# # color scheme to match figure 1 
bay_colors <- c("#009f73", "#0173b2", "#d65e00" )
sfig4 <- ggplot(march_water, aes(x = site, y = cells_L, fill = site)) +
  geom_boxplot() +
  scale_fill_manual(values = bay_colors) +
  theme_minimal() +
  theme(legend.position = "bottom") +
  labs(
    x = "Bay", 
    y = "P. bahamense abundance in the water column (cells/L)"
  )
sfig4

###### Supplementary Figure 5 
# Figure legend: Mean proportion of putative P. bahamense vegetative cells in the water column (blue) to putative P. bahamense cysts (brown) (cells L-1) in the sediments across sampling stations across Mosquito Bay (MB), and Sun Bay (SB) in August 2025. HMB and PF were not sampled in August 2025. The latitude and longitude of the pie charts represents the sampling site, and the size of the pie chart is proportional to the total abundance of P. bahamense cells across the sediments and water column at each site.

sfig5 <- ggplot( MB, aes(x = benthos_consolidated, y= cells_L, fill = benthos_consolidated)) +
  geom_boxplot(stat = "boxplot", position = "dodge2") +
  # geom_errorbar(aes(ymax = c(mean_w2 + std_w2), ymin = c(mean_w2 - std_w2)), width = 0.4, stat = "identity", position = "identity") +
  theme_minimal() +
  scale_fill_manual(values = colors3) + 
  # scale_x_discrete(label = labels) + 
  # facet_grid(~group) +
  labs(
    x = "Benthic Microenvironment", 
    y = "P. bahamense abundance in the Sediment (cells/mL)"
  )

sfig5 # supplementary figure 5

######3
# summary of samples collected for supplemental table 4 (CHECK #)
stable4 <- clean_pyro%>%
  filter(!is.na(cells_L)) %>%
  group_by(month, site, type) %>%
  summarise(
    n       = n(),
    mean_s  = mean(cells_mL_GDD),
    sd_s    = sd(cells_mL_GDD),
    se_s    = sd_s / sqrt(n),
    min_s   = min(cells_mL_GDD),
    max_s   = max(cells_mL_GDD),
    .groups = "drop"
  ) %>%
  arrange(month, site, type)
stable4

# export to include in the paper 
# write.csv(stable4, "supplementarytable4.csv", row.names = FALSE)
