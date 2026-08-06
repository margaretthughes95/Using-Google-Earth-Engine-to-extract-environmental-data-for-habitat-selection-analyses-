#####################################################################################
##  M HUGHES - KMB HABITAT SELECTION CLUSTERING MANUSCRIPT 
## Addressing revisions on submitted manuscript based on cluster outputs!! 
## written 2026-07-23
## updated on: 
## ultimately hoping for the following steps here: 
# 1. create beta stability table
# 2. import the model outputs from the muff method (and the BLUPS) 
# 3. explore these and see how it changes things, 
# 4. clustering of results based on these new (hopefully not?) findings
# 5. evaluate major changes based on updated used:available ratios and modeling approach 
###########################################################################################

# =====================================================================
## R SETUP AND LIBRARY LOADING 
# =====================================================================
rm(list=ls())
filepath<- "D:/KMB_Hab_Selection/Mixed_Eff_Models"
setwd("D:/KMB_Hab_Selection/Mixed_Eff_Models")
## load libraries 
library(tidyr)
library(lubridate)
library(ggplot2)
library(dplyr)
library(data.table)
library(glmmTMB)
library(pROC)
library(knitr)

## re-write mased dplyr functions! 
select    = dplyr::select
mutate    = dplyr::mutate
count     = dplyr::count
rename    = dplyr::rename
summarise = dplyr::summarise
###############################################################################

# ------------------------------------------------------------------------------
## beta stability results from the cluster!! 
# ------------------------------------------------------------------------------

## read in the summaries that were produced! this was done throguh script in the cluster

#rut
rut<-read.csv("Stability_Results/beta_stability_summary_rut_v2.csv")
str(rut)

# winter
wint<-read.csv("Stability_Results/beta_stability_summary_winter_v2.csv")
str(wint)

#calving
calf<-read.csv("Stability_Results/beta_stability_summary_calving.csv")
str(calf)

#summer
sum<-read.csv("Stability_Results/beta_stability_summary_summer.csv")
str(sum)


# Tag each with season, keep only what we need
rut  <- rut  %>% mutate(Season = "Rut")
wint <- wint %>% mutate(Season = "Winter")
calf <- calf %>% mutate(Season = "Calving")
sum <- sum %>% mutate(Season = "Summer")

all_seasons <- bind_rows(rut, wint, calf, sum) %>%
  select(Variable, Ratio, Season, SD_Beta)
print(all_seasons)

var_order <- c("AnthroDist", "LinearDist", "SatSoilDist", "ShoreDist",
               "EVI", "SWE", "TRI", "elevation", "slope",
               "canopyCover", "eastness", "northness")

## pivot wider
stability_wide <- all_seasons %>%
  pivot_wider(names_from = Ratio, values_from = SD_Beta,
              names_prefix = "Ratio_") %>%
  mutate(Variable = factor(Variable, levels = var_order)) %>%
  arrange(Season, Variable) %>%
  select(Season, Variable, Ratio_10, Ratio_15, Ratio_20, Ratio_25,
         Ratio_30, Ratio_50, Ratio_75, Ratio_100)

## round to 3 
stability_wide <- stability_wide %>%
  mutate(across(starts_with("Ratio_"), ~round(.x, 3)))

print(stability_wide)
write.csv(stability_wide, file = "Manuscript_Tables/Beta_Stability_Wide.csv", row.names = FALSE)
################################################################################



# ------------------------------------------------------------------------------------
## merging the BLUPs files from the cluster! 
# ------------------------------------------------------------------------------------

## summer
sum<- read.csv("Muff_RSF_Output/individual_BLUPs_summer.csv")
str(sum)
colSums(is.na(sum))
length(unique(sum$WLH_ID))

## UPDATED SUMMER (WITH MISSING INDIVS): 

sum<- read.csv("Muff_RSF_Output/individual_BLUPs_summer-1.csv")
str(sum)
colSums(is.na(sum))
length(unique(sum$WLH_ID))

## winter 
wint<-read.csv("Muff_RSF_Output/individual_BLUPs_winter.csv")
str(wint)
colSums(is.na(wint))
length(unique(wint$WLH_ID))

## calving 
calf<-read.csv("Muff_RSF_Output/individual_BLUPs_calving.csv")
str(calf)
colSums(is.na(calf))
length(unique(calf$WLH_ID))

## rutting
rut<-read.csv("Muff_RSF_Output/individual_BLUPs_rut.csv")
str(rut)
colSums(is.na(rut))
length(unique(rut$WLH_ID))

## reformatting this data to make mergind easier and set up to create my data for clustering!! 

# Function to reshape one seasonal file
reshape_season <- function(df, season, value_col = "Individual_estimate") {
  df %>%
    mutate(Variable = paste0(Variable, "_", season)) %>%
    select(WLH_ID, Variable, all_of(value_col)) %>%
    pivot_wider(names_from = Variable, values_from = all_of(value_col))
}

sum_wide  <- reshape_season(sum,  "sum")
wint_wide <- reshape_season(wint, "wint")
calf_wide <- reshape_season(calf, "calf")
rut_wide<-reshape_season(rut, "rut")

str(sum_wide)
str(wint_wide)
str(calf_wide)
str(rut_wide)
## before we merge check how many match: 

# Individual counts
ids_sum  <- sum_wide$WLH_ID
ids_wint <- wint_wide$WLH_ID
ids_calf <- calf_wide$WLH_ID
ids_rut<-rut_wide$WLH_ID
# Pairwise overlaps
length(intersect(ids_sum, ids_wint))            # sum & wint
length(intersect(ids_sum, ids_calf))            # sum & calf
length(intersect(ids_sum, ids_rut))             # sum & rut
length(intersect(ids_wint, ids_calf))           # wint & calf
length(intersect(ids_wint, ids_rut))            # wint & rut 
length(intersect(ids_calf, ids_rut))            # calf & rut 

# In all four
length(Reduce(intersect, list(ids_sum, ids_wint, ids_calf, ids_rut)))

# In at least one (i.e. total unique IDs across all three)
length(Reduce(union, list(ids_sum, ids_wint, ids_calf)))



# Merge all three by WLH_ID
merged <- inner_join(sum_wide, wint_wide, by = "WLH_ID") %>%
  inner_join(rut_wide, by = "WLH_ID") %>% 
  inner_join(calf_wide, by = "WLH_ID")


str(merged)

length(unique(merged$WLH_ID))

write.csv(merged,file="Muff_RSF_Output/Hughes_UPDATED_KMB_RSF_Clustering_Data-2026.csv",
          row.names=FALSE)


#################################################################3


# =====================================================================================
## NEW CLUSTERING ANALYSIS STARTS HERE 
## UPDATED USING THE BLUPs ON 07-24-2026
# =====================================================================================



##############################################################
## INTRA-SPECIFIC CLUSTERING — BLUP-based individual estimates
## Following methods: k-means (Elbow/Silhouette/Gap) -> PCA ->
## recursive hierarchical sub-clustering -> Random Forest validation
## Written by M. Hughes
##############################################################
## starting fresh here - why not? 
rm(list=ls())
setwd("D:/KMB_Hab_Selection/Mixed_Eff_Models")
set.seed(123)

library(tidyr)
library(dplyr)
library(cluster)      # clusGap, silhouette
library(ape)           # dendrogram visualization
library(randomForest)  # RF validation + variable importance
library(ggplot2)
library(ggnewscale)
library(colorspace)

## to check colour palettes are accessible: 
# swatchplot(
#   "Original"    = pop_colours,
#   "Deutan"      = deutan(pop_colours),
#   "Protan"      = protan(pop_colours),
#   "Tritan"      = tritan(pop_colours)
# )

## re-write mased dplyr functions! 
select    = dplyr::select
mutate    = dplyr::mutate
count     = dplyr::count
rename    = dplyr::rename
summarise = dplyr::summarise

merged<-read.csv("Muff_RSF_Output/Hughes_UPDATED_KMB_RSF_Clustering_Data-2026.csv")
str(merged)
## ── NOTE: rutting season not yet merged (model still running) ──
## Re-run this script once rut BLUPs are available; just add the
## rut columns to `merged` the same way the other three seasons
## were joined, before proceeding past this point.

out_dir <- "Clustering_Output"
dir.create(out_dir, showWarnings = FALSE)

## ================================================================
## STEP 1: Variable screening
## Original criterion (individual-GLM era): drop variables with
## beta ~ 0 in >=90% of individuals (selected in proportion to
## availability -- Leclerc et al. 2016).
##
## Applied here to Individual_estimate (fixed effect + BLUP), the
## direct analog of the old individually-fit beta. Threshold epsilon
## is scale-dependent -- adjust per variable if needed (see note below).
## ================================================================

id_col <- "WLH_ID"
predictor_cols <- setdiff(names(merged), id_col)

epsilon <- 0.05  # "near zero" threshold -- NOTE: check this is reasonable
# given your variables span very different scales
# (e.g., canopyCover ~ -0.01 to 0.5, landCover ~ -5)
# Consider a per-variable, scale-relative epsilon instead
# (e.g., 5% of that variable's own SD) if a single
# absolute threshold doesn't make sense across columns.

prop_near_zero <- sapply(merged[predictor_cols], function(x) {
  mean(abs(x) < epsilon, na.rm = TRUE)
})

vars_to_drop <- names(prop_near_zero)[prop_near_zero >= 0.90]
vars_to_keep <- setdiff(predictor_cols, vars_to_drop)

cat("Variables dropped (>=90% near-zero individual estimates):\n")
print(vars_to_drop)
cat("\nVariables retained for clustering:\n")
print(vars_to_keep)

## all variables retained (i.e., no <90% 0 selection (this is because in new modelling strategy this is built into models not individually done :) )


## ── Additional check: zero-variance variables ──
## Some BLUP columns may show effectively NO individual variation
## (e.g., landCover16_sum appears constant across the individuals
## shown in your str() output) -- meaning the random slope variance
## for that variable was ~0 and everyone shrunk to the fixed effect.
## These carry no discriminating information for clustering and
## should be flagged/dropped even if they don't meet the "near zero"
## rule above (their value may be large, just IDENTICAL for everyone).
var_sd <- sapply(merged[vars_to_keep], sd, na.rm = TRUE)
zero_var_vars <- names(var_sd)[var_sd < 1e-6]

if (length(zero_var_vars) > 0) {
  cat("\nWARNING: these variables show ~zero variance across individuals\n")
  cat("(no discriminating power for clustering) and are being dropped:\n")
  print(zero_var_vars)
  vars_to_keep <- setdiff(vars_to_keep, zero_var_vars)
}

cat("\nFinal variable set for clustering:\n")
print(vars_to_keep)

## ================================================================
## STEP 2: Prepare & scale data
## ================================================================
cluster_data <- merged %>% select(all_of(vars_to_keep))
cluster_data_scaled <- scale(cluster_data)
rownames(cluster_data_scaled) <- merged$WLH_ID


### try without scaling: 
cluster_data<-merged %>% select(all_of(vars_to_keep))
rownames(cluster_data)<-merged$WLH_ID

# -----------------------------------------------------
## TRYING WITH MCLUST AS WELL: 
# -----------------------------------------------------


library(mclust)

## ================================================================
## Run mclust on all three datasets
## ================================================================

run_mclust_analysis <- function(data, label) {
  cat("\n\n=====================================\n")
  cat("mclust results:", label, "\n")
  cat("=====================================\n")
  
  mc <- Mclust(data, G = 1:15)  # tests 1 through 15 components, selects best via BIC
  
  cat("Optimal number of clusters (BIC-selected):", mc$G, "\n")
  cat("Best covariance model:", mc$modelName, "\n")
  cat("BIC value:", mc$bic, "\n\n")
  
  print(summary(mc))
  
  # Plot BIC across all tested G and model types
  plot(mc, what = "BIC", main = paste("BIC -", label))
  
  # Cluster sizes
  cat("\nCluster sizes:\n")
  print(table(mc$classification))
  
  # Uncertainty per individual (analogous to fuzzy membership confidence)
  cat("\nMean classification uncertainty:", mean(mc$uncertainty), "\n")
  cat("Individuals with high uncertainty (>0.3):",
      sum(mc$uncertainty > 0.3), "of", length(mc$uncertainty), "\n")
  
  return(mc)
}

## -- Run on all three datasets --
mc_scaled    <- run_mclust_analysis(cluster_data_scaled, "Scaled (equal weight)")

## MAKE SURE TO REMEMBER TO EXTRACT THE PLOT !! 

## Build cluster assignment tables from each mclust run
cluster_scaled_df <- data.frame(
  WLH_ID = rownames(cluster_data_scaled),
  Cluster_scaled = mc_scaled$classification,
  Uncertainty_scaled = mc_scaled$uncertainty
)

write.csv(cluster_scaled_df,
          "Clustering_Output/Hughes_KMB_RSF_Revisions_mclust_assignments_FINAL.csv", 
          row.names = FALSE)



## ================================================================
## Merge with location data for mapping
## ================================================================
locations <- read.csv("Hughes_KMB_RSF_MEM_Rut_Locations.csv")
locs<-read.csv("Clustering_Output/Missing_Rut_Locs_2026.csv")
locations_complete <- bind_rows(locations, locs)
## merge to the cluster data for location 
final_mapping_data <- cluster_scaled_df %>%
  left_join(locations_complete, by = "WLH_ID")

# Sanity checks
cat("Rows in final dataset:", nrow(final_mapping_data), "\n")  # should be 826
cat("Individuals with a cluster assignment but STILL no location:", 
    sum(is.na(final_mapping_data$Long)), "\n")  # or whichever lat/long col name

## read in the pop data: 
pops<-read.csv("Clustering_Output/Hughes_2026_Cluster_Revisions_Sample_List.csv")
str(pops)
# Manual corrections lookup
 corrections <- tribble(
     ~WLH_ID,      ~Population_corrected,
     "17-10477",   "Gataga",
     "17-10522",   "Columbia North",
     "17-10736",   "Narraway",
     "17-10748",   "Rainbows",
     "17-10785",   "Charlotte Alplands",
     "19-1776",    "Chinchaga",
     "20-1401",    "Rainbows",
     "21-2140",    "Horseranch",
     "21-2152",    "Horseranch",
     "21-2156",    "Horseranch",
     "21-2160",    "Horseranch"   
 )
 
# Apply corrections: replace Population for these WLH_IDs, keep everyone else as-is
pops_resolved <- pops %>%
       distinct(WLH_ID, Population) %>%
       left_join(corrections, by = "WLH_ID") %>%
       mutate(Population = coalesce(Population_corrected, Population)) %>%
       select(-Population_corrected) %>%
       distinct(WLH_ID, Population)  # in case corrections still leave a duplicate somewhere

# Confirm no more duplicates
pops_resolved %>% count(WLH_ID) %>% filter(n > 1)

final_cluster_dat <- final_mapping_data %>%
  left_join(pops_resolved, by = "WLH_ID") %>% 
  select(-c(X))

cat("Rows:", nrow(final_cluster_dat), "\n")
cat("Original final_mapping_data rows:", nrow(final_mapping_data), "\n")

final_cluster_dat<-final_cluster_dat %>% 
  select(-c(id,Uncertainty_scaled))
str(final_cluster_dat)


write.csv(final_cluster_dat, 
          "Clustering_Output/Hughes_KMB_RSF_Revisions_Final_Cluster_Membership_K3_FINAL_Locations-2026.csv", 
          row.names = FALSE)





# ============================================================================
## investigate cluster properties
# ============================================================================
str(merged)
str(final_cluster_dat)

df<-merged %>% 
  left_join(final_cluster_dat,by="WLH_ID")

str(df)

summary(df)

locs<-final_cluster_dat %>% 
  select(-c(id,Uncertainty_scaled))

df<-merge(merged,locs,by="WLH_ID")
str(df)

## plot the distribution of the BLUPs in each cluster: 
library(ggdist)

# Make sure Cluster is a factor for correct axis ordering/spacing
df$Cluster_scaled <- factor(df$Cluster_scaled, levels = c(1, 2, 3))

col_palette<- c("#f4cae0", # Pastel Petal 
                "#ada7c9", # Lilac Ask 
                "#846b8a", # dusty lavendar
                "#64a6bd", # Pacific Blue
                "#90a8c3", #Powder Blue 
                "#17301c", # ever green 
                "#197278", #stormy teal 
                "#320e3b", # dark amethyst
                "#e9fae3", # honeydew 
                "#191923", # Shadow Grey 
                "#bf1363", # rosewood 
                "#b33f62", # berry Crush 
                "#2a3d45", # Charcoal Blue 
                "#857e61", # dusty olive
                "#574f2a", # dark Khaki 
                "#e2b1b1", # Amethyst Smoke 
                "#cfa5b4" # Pink Orchid
                )


swatchplot(
   "Original"    = col_palette,
   "Deutan"      = deutan(col_palette),
   "Protan"      = protan(col_palette),
   "Tritan"      = tritan(col_palette)
 )


## calving plot ------------------------------- 
## order: slope/north/elev/tri/lc16/lc10/lc6/lc8/east/lc1 
merged$Cluster_scaled<-as.factor(merged$Cluster_scaled)

# slope:
p_slope_c <- ggplot(merged, aes(x = slope_calf, 
                                 y = Cluster_scaled,
                                 fill = Cluster_scaled,
                                 colour = Cluster_scaled)) +
  # Half-density "cloud" on top
  stat_halfeye(
    adjust = 1,            # bandwidth multiplier -- increase for smoother density
    width = 0.3,           # height of the density relative to row spacing
    justification = -0.1,  # shifts density up so it sits above the points
    .width = 0,            # suppresses the built-in interval/point estimate marks
    point_colour = NA, 
    alpha = 0.75
  ) +
  # Jittered raw points ("rain") below the density
  geom_jitter(
    height = 0.1,          # vertical jitter only -- keeps points near their row
    width = 0,
    size = 0.95,
    alpha = 0.85
  ) +
  scale_colour_manual(values = c(
    "1" = "#5B8FA8",  # rose pink
    "2" = "#af5d63",  # lavender purple  
    "3" = "#FFCC33"   # slate blue
  ))+
  scale_fill_manual(values = c(
    "1" = "#5B8FA8",  # rose pink
    "2" = "#af5d63",  # lavender purple  
    "3" = "#FFCC33"   # slate blue
  ))+
  labs(x = expression(beta~"Calving Slope"),
       y = "Behavioural Cluster",
       tag = "A") +
  theme_bw() +
  theme(
    legend.position  = "none",
    panel.grid.minor = element_blank(),
    axis.title       = element_text(size = 14, colour = "#585858"),
    plot.tag     = element_text(size = 14, face = "bold")
  )

print(p_slope_c)
png("Clustering_Output/calving_slope.png",
    width  = 8.250000,     # match dev.size() output
    height = 4.756944,
    units  = "in",
    res    = 300,
    bg     = "white")

print(p_slope_c)

dev.off()

## aspect N: 
p_north_c <- ggplot(merged, aes(x = northness_calf, 
                                y = Cluster_scaled,
                                fill = Cluster_scaled,
                                colour = Cluster_scaled)) +
  # Half-density "cloud" on top
  stat_halfeye(
    adjust = 1,            # bandwidth multiplier -- increase for smoother density
    width = 0.3,           # height of the density relative to row spacing
    justification = -0.1,  # shifts density up so it sits above the points
    .width = 0,            # suppresses the built-in interval/point estimate marks
    point_colour = NA, 
    alpha = 0.75
  ) +
  # Jittered raw points ("rain") below the density
  geom_jitter(
    height = 0.1,          # vertical jitter only -- keeps points near their row
    width = 0,
    size = 0.95,
    alpha = 0.85
  ) +
  scale_colour_manual(values = c(
    "1" = "#5B8FA8",  # rose pink
    "2" = "#af5d63",  # lavender purple  
    "3" = "#FFCC33"   # slate blue
  ))+
  scale_fill_manual(values = c(
    "1" = "#5B8FA8",  # rose pink
    "2" = "#af5d63",  # lavender purple  
    "3" = "#FFCC33"   # slate blue
  ))+
  labs(x = expression(beta~"Calving Aspect (Northness)"),
       y = "Behavioural Cluster",
       tag = "B") +
  theme_bw() +
  theme(
    legend.position  = "none",
    panel.grid.minor = element_blank(),
    axis.title       = element_text(size = 14, colour = "#585858"),
    plot.tag     = element_text(size = 14, face = "bold")
  )

print(p_north_c)
png("Clustering_Output/calving_nort.png",
    width  = 8.250000,     # match dev.size() output
    height = 4.756944,
    units  = "in",
    res    = 300,
    bg     = "white")

print(p_north_c)

dev.off()


## elevation: 
p_elev_c <- ggplot(merged, aes(x = elevation_calf, 
                                y = Cluster_scaled,
                                fill = Cluster_scaled,
                                colour = Cluster_scaled)) +
  # Half-density "cloud" on top
  stat_halfeye(
    adjust = 1,            # bandwidth multiplier -- increase for smoother density
    width = 0.3,           # height of the density relative to row spacing
    justification = -0.1,  # shifts density up so it sits above the points
    .width = 0,            # suppresses the built-in interval/point estimate marks
    point_colour = NA, 
    alpha = 0.75
  ) +
  # Jittered raw points ("rain") below the density
  geom_jitter(
    height = 0.1,          # vertical jitter only -- keeps points near their row
    width = 0,
    size = 0.95,
    alpha = 0.85
  ) +
  scale_colour_manual(values = c(
    "1" = "#5B8FA8",  # rose pink
    "2" = "#af5d63",  # lavender purple  
    "3" = "#FFCC33"   # slate blue
  ))+
  scale_fill_manual(values = c(
    "1" = "#5B8FA8",  # rose pink
    "2" = "#af5d63",  # lavender purple  
    "3" = "#FFCC33"   # slate blue
  ))+
  labs(x = expression(beta~"Calving Elevation"),
       y = "Behavioural Cluster",
       tag = "C") +
  theme_bw() +
  theme(
    legend.position  = "none",
    panel.grid.minor = element_blank(),
    axis.title       = element_text(size = 14, colour = "#585858"),
    plot.tag     = element_text(size = 14, face = "bold")
  )

print(p_elev_c)
png("Clustering_Output/calving_elev.png",
    width  = 8.250000,     # match dev.size() output
    height = 4.756944,
    units  = "in",
    res    = 300,
    bg     = "white")

print(p_elev_c)

dev.off()

## TRI: 
p_TRI_c <- ggplot(merged, aes(x = TRI_calf, 
                                y = Cluster_scaled,
                                fill = Cluster_scaled,
                                colour = Cluster_scaled)) +
  # Half-density "cloud" on top
  stat_halfeye(
    adjust = 1,            # bandwidth multiplier -- increase for smoother density
    width = 0.3,           # height of the density relative to row spacing
    justification = -0.1,  # shifts density up so it sits above the points
    .width = 0,            # suppresses the built-in interval/point estimate marks
    point_colour = NA, 
    alpha = 0.75
  ) +
  # Jittered raw points ("rain") below the density
  geom_jitter(
    height = 0.1,          # vertical jitter only -- keeps points near their row
    width = 0,
    size = 0.95,
    alpha = 0.85
  ) +
  scale_colour_manual(values = c(
    "1" = "#5B8FA8",  # rose pink
    "2" = "#af5d63",  # lavender purple  
    "3" = "#FFCC33"   # slate blue
  ))+
  scale_fill_manual(values = c(
    "1" = "#5B8FA8",  # rose pink
    "2" = "#af5d63",  # lavender purple  
    "3" = "#FFCC33"   # slate blue
  ))+
  labs(x = expression(beta~"Calving Terrain Ruggedness Index (TRI)"),
       y = "Behavioural Cluster",
       tag = "D") +
  theme_bw() +
  theme(
    legend.position  = "none",
    panel.grid.minor = element_blank(),
    axis.title       = element_text(size = 14, colour = "#585858"),
    plot.tag     = element_text(size = 14, face = "bold")
  )

print(p_TRI_c)
png("Clustering_Output/calving_tri.png",
    width  = 8.250000,     # match dev.size() output
    height = 4.756944,
    units  = "in",
    res    = 300,
    bg     = "white")

print(p_TRI_c)

dev.off()

## barren lands: 
p_lc16_c <- ggplot(merged, aes(x = landCover116_calf, 
                                y = Cluster_scaled,
                                fill = Cluster_scaled,
                                colour = Cluster_scaled)) +
  # Half-density "cloud" on top
  stat_halfeye(
    adjust = 1,            # bandwidth multiplier -- increase for smoother density
    width = 0.3,           # height of the density relative to row spacing
    justification = -0.1,  # shifts density up so it sits above the points
    .width = 0,            # suppresses the built-in interval/point estimate marks
    point_colour = NA, 
    alpha = 0.75
  ) +
  # Jittered raw points ("rain") below the density
  geom_jitter(
    height = 0.1,          # vertical jitter only -- keeps points near their row
    width = 0,
    size = 0.95,
    alpha = 0.85
  ) +
  scale_colour_manual(values = c(
    "1" = "#5B8FA8",  # rose pink
    "2" = "#af5d63",  # lavender purple  
    "3" = "#FFCC33"   # slate blue
  ))+
  scale_fill_manual(values = c(
    "1" = "#5B8FA8",  # rose pink
    "2" = "#af5d63",  # lavender purple  
    "3" = "#FFCC33"   # slate blue
  ))+
  labs(x = expression(beta~"Calving Barren Lands (LC16)"),
       y = "Behavioural Cluster",
       tag = "E") +
  theme_bw() +
  theme(
    legend.position  = "none",
    panel.grid.minor = element_blank(),
    axis.title       = element_text(size = 14, colour = "#585858"),
    plot.tag     = element_text(size = 14, face = "bold")
  )

print(p_lc16_c)
png("Clustering_Output/calving_lc16.png",
    width  = 8.250000,     # match dev.size() output
    height = 4.756944,
    units  = "in",
    res    = 300,
    bg     = "white")

print(p_lc16_c)

dev.off()

## Grasslands

p_lc10_c <- ggplot(merged, aes(x = landCover110_calf, 
                                y = Cluster_scaled,
                                fill = Cluster_scaled,
                                colour = Cluster_scaled)) +
  # Half-density "cloud" on top
  stat_halfeye(
    adjust = 1,            # bandwidth multiplier -- increase for smoother density
    width = 0.3,           # height of the density relative to row spacing
    justification = -0.1,  # shifts density up so it sits above the points
    .width = 0,            # suppresses the built-in interval/point estimate marks
    point_colour = NA, 
    alpha = 0.75
  ) +
  # Jittered raw points ("rain") below the density
  geom_jitter(
    height = 0.1,          # vertical jitter only -- keeps points near their row
    width = 0,
    size = 0.95,
    alpha = 0.85
  ) +
  scale_colour_manual(values = c(
    "1" = "#5B8FA8",  # rose pink
    "2" = "#af5d63",  # lavender purple  
    "3" = "#FFCC33"   # slate blue
  ))+
  scale_fill_manual(values = c(
    "1" = "#5B8FA8",  # rose pink
    "2" = "#af5d63",  # lavender purple  
    "3" = "#FFCC33"   # slate blue
  ))+
  labs(x = expression(beta~"Calving Grasslands (LC10)"),
       y = "Behavioural Cluster",
       tag = "F") +
  theme_bw() +
  theme(
    legend.position  = "none",
    panel.grid.minor = element_blank(),
    axis.title       = element_text(size = 14, colour = "#585858"),
    plot.tag     = element_text(size = 14, face = "bold")
  )

print(p_lc10_c)
png("Clustering_Output/calving_lc10.png",
    width  = 8.250000,     # match dev.size() output
    height = 4.756944,
    units  = "in",
    res    = 300,
    bg     = "white")

print(p_lc10_c)

dev.off()

p_lc6_c <- ggplot(merged, aes(x = landCover116_calf, 
                                y = Cluster_scaled,
                                fill = Cluster_scaled,
                                colour = Cluster_scaled)) +
  # Half-density "cloud" on top
  stat_halfeye(
    adjust = 1,            # bandwidth multiplier -- increase for smoother density
    width = 0.3,           # height of the density relative to row spacing
    justification = -0.1,  # shifts density up so it sits above the points
    .width = 0,            # suppresses the built-in interval/point estimate marks
    point_colour = NA, 
    alpha = 0.75
  ) +
  # Jittered raw points ("rain") below the density
  geom_jitter(
    height = 0.1,          # vertical jitter only -- keeps points near their row
    width = 0,
    size = 0.95,
    alpha = 0.85
  ) +
  scale_colour_manual(values = c(
    "1" = "#5B8FA8",  # rose pink
    "2" = "#af5d63",  # lavender purple  
    "3" = "#FFCC33"   # slate blue
  ))+
  scale_fill_manual(values = c(
    "1" = "#5B8FA8",  # rose pink
    "2" = "#af5d63",  # lavender purple  
    "3" = "#FFCC33"   # slate blue
  ))+
  labs(x = expression(beta~"Calving Mixed Forest (LC6)"),
       y = "Behavioural Cluster",
       tag = "G") +
  theme_bw() +
  theme(
    legend.position  = "none",
    panel.grid.minor = element_blank(),
    axis.title       = element_text(size = 14, colour = "#585858"),
    plot.tag     = element_text(size = 14, face = "bold")
  )

print(p_lc6_c)
png("Clustering_Output/calving_lc6.png",
    width  = 8.250000,     # match dev.size() output
    height = 4.756944,
    units  = "in",
    res    = 300,
    bg     = "white")

print(p_lc6_c)

dev.off()

## shrubland 
p_lc8_c <- ggplot(merged, aes(x = landCover18_calf, 
                                y = Cluster_scaled,
                                fill = Cluster_scaled,
                                colour = Cluster_scaled)) +
  # Half-density "cloud" on top
  stat_halfeye(
    adjust = 1,            # bandwidth multiplier -- increase for smoother density
    width = 0.3,           # height of the density relative to row spacing
    justification = -0.1,  # shifts density up so it sits above the points
    .width = 0,            # suppresses the built-in interval/point estimate marks
    point_colour = NA, 
    alpha = 0.75
  ) +
  # Jittered raw points ("rain") below the density
  geom_jitter(
    height = 0.1,          # vertical jitter only -- keeps points near their row
    width = 0,
    size = 0.95,
    alpha = 0.85
  ) +
  scale_colour_manual(values = c(
    "1" = "#5B8FA8",  # rose pink
    "2" = "#af5d63",  # lavender purple  
    "3" = "#FFCC33"   # slate blue
  ))+
  scale_fill_manual(values = c(
    "1" = "#5B8FA8",  # rose pink
    "2" = "#af5d63",  # lavender purple  
    "3" = "#FFCC33"   # slate blue
  ))+
  labs(x = expression(beta~"Calving Shrubland (LC8)"),
       y = "Behavioural Cluster",
       tag = "H") +
  theme_bw() +
  theme(
    legend.position  = "none",
    panel.grid.minor = element_blank(),
    axis.title       = element_text(size = 14, colour = "#585858"),
    plot.tag     = element_text(size = 14, face = "bold")
  )

print(p_lc8_c)
png("Clustering_Output/calving_lc8.png",
    width  = 8.250000,     # match dev.size() output
    height = 4.756944,
    units  = "in",
    res    = 300,
    bg     = "white")

print(p_lc8_c)

dev.off()

## aspect (east): 
p_east_c <- ggplot(merged, aes(x = eastness_calf, 
                                y = Cluster_scaled,
                                fill = Cluster_scaled,
                                colour = Cluster_scaled)) +
  # Half-density "cloud" on top
  stat_halfeye(
    adjust = 1,            # bandwidth multiplier -- increase for smoother density
    width = 0.3,           # height of the density relative to row spacing
    justification = -0.1,  # shifts density up so it sits above the points
    .width = 0,            # suppresses the built-in interval/point estimate marks
    point_colour = NA, 
    alpha = 0.75
  ) +
  # Jittered raw points ("rain") below the density
  geom_jitter(
    height = 0.1,          # vertical jitter only -- keeps points near their row
    width = 0,
    size = 0.95,
    alpha = 0.85
  ) +
  scale_colour_manual(values = c(
    "1" = "#5B8FA8",  # rose pink
    "2" = "#af5d63",  # lavender purple  
    "3" = "#FFCC33"   # slate blue
  ))+
  scale_fill_manual(values = c(
    "1" = "#5B8FA8",  # rose pink
    "2" = "#af5d63",  # lavender purple  
    "3" = "#FFCC33"   # slate blue
  ))+
  labs(x = expression(beta~"Calving SAspect (Eastness)"),
       y = "Behavioural Cluster",
       tag = "I") +
  theme_bw() +
  theme(
    legend.position  = "none",
    panel.grid.minor = element_blank(),
    axis.title       = element_text(size = 14, colour = "#585858"),
    plot.tag     = element_text(size = 14, face = "bold")
  )

print(p_east_c)
png("Clustering_Output/calving_east.png",
    width  = 8.250000,     # match dev.size() output
    height = 4.756944,
    units  = "in",
    res    = 300,
    bg     = "white")

print(p_east_c)

dev.off()

## needleleaf forests: 
p_lc1_c <- ggplot(merged, aes(x = landCover11_calf, 
                                y = Cluster_scaled,
                                fill = Cluster_scaled,
                                colour = Cluster_scaled)) +
  # Half-density "cloud" on top
  stat_halfeye(
    adjust = 1,            # bandwidth multiplier -- increase for smoother density
    width = 0.3,           # height of the density relative to row spacing
    justification = -0.1,  # shifts density up so it sits above the points
    .width = 0,            # suppresses the built-in interval/point estimate marks
    point_colour = NA, 
    alpha = 0.75
  ) +
  # Jittered raw points ("rain") below the density
  geom_jitter(
    height = 0.1,          # vertical jitter only -- keeps points near their row
    width = 0,
    size = 0.95,
    alpha = 0.85
  ) +
  scale_colour_manual(values = c(
    "1" = "#5B8FA8",  # rose pink
    "2" = "#af5d63",  # lavender purple  
    "3" = "#FFCC33"   # slate blue
  ))+
  scale_fill_manual(values = c(
    "1" = "#5B8FA8",  # rose pink
    "2" = "#af5d63",  # lavender purple  
    "3" = "#FFCC33"   # slate blue
  ))+
  labs(x = expression(beta~"Calving Needleleaf forest (LC1)"),
       y = "Behavioural Cluster",
       tag = "J") +
  theme_bw() +
  theme(
    legend.position  = "none",
    panel.grid.minor = element_blank(),
    axis.title       = element_text(size = 14, colour = "#585858"),
    plot.tag     = element_text(size = 14, face = "bold")
  )

print(p_lc1_c)
png("Clustering_Output/calving_lc1.png",
    width  = 8.250000,     # match dev.size() output
    height = 4.756944,
    units  = "in",
    res    = 300,
    bg     = "white")

print(p_lc1_c)

dev.off()

## SUMMER ---------------------------- 

# slope:
p_slope_s <- ggplot(merged, aes(x = slope_sum, 
                                y = Cluster_scaled,
                                fill = Cluster_scaled,
                                colour = Cluster_scaled)) +
  # Half-density "cloud" on top
  stat_halfeye(
    adjust = 1,            # bandwidth multiplier -- increase for smoother density
    width = 0.3,           # height of the density relative to row spacing
    justification = -0.1,  # shifts density up so it sits above the points
    .width = 0,            # suppresses the built-in interval/point estimate marks
    point_colour = NA, 
    alpha = 0.75
  ) +
  # Jittered raw points ("rain") below the density
  geom_jitter(
    height = 0.1,          # vertical jitter only -- keeps points near their row
    width = 0,
    size = 0.95,
    alpha = 0.85
  ) +
  scale_colour_manual(values = c(
    "1" = "#5B8FA8",  # rose pink
    "2" = "#af5d63",  # lavender purple  
    "3" = "#FFCC33"   # slate blue
  ))+
  scale_fill_manual(values = c(
    "1" = "#5B8FA8",  # rose pink
    "2" = "#af5d63",  # lavender purple  
    "3" = "#FFCC33"   # slate blue
  ))+
  labs(x = expression(beta~"Summer Slope"),
       y = "Behavioural Cluster",
       tag = "B") +
  theme_bw() +
  theme(
    legend.position  = "none",
    panel.grid.minor = element_blank(),
    axis.title       = element_text(size = 14, colour = "#585858"),
    plot.tag     = element_text(size = 14, face = "bold")
  )

print(p_slope_s)
png("Clustering_Output/Summer_slope.png",
    width  = 8.250000,     # match dev.size() output
    height = 4.756944,
    units  = "in",
    res    = 300,
    bg     = "white")

print(p_slope_s)

dev.off()

## aspect N: 
p_north_s <- ggplot(merged, aes(x = northness_sum, 
                                y = Cluster_scaled,
                                fill = Cluster_scaled,
                                colour = Cluster_scaled)) +
  # Half-density "cloud" on top
  stat_halfeye(
    adjust = 1,            # bandwidth multiplier -- increase for smoother density
    width = 0.3,           # height of the density relative to row spacing
    justification = -0.1,  # shifts density up so it sits above the points
    .width = 0,            # suppresses the built-in interval/point estimate marks
    point_colour = NA, 
    alpha = 0.75
  ) +
  # Jittered raw points ("rain") below the density
  geom_jitter(
    height = 0.1,          # vertical jitter only -- keeps points near their row
    width = 0,
    size = 0.95,
    alpha = 0.85
  ) +
  scale_colour_manual(values = c(
    "1" = "#5B8FA8",  # rose pink
    "2" = "#af5d63",  # lavender purple  
    "3" = "#FFCC33"   # slate blue
  ))+
  scale_fill_manual(values = c(
    "1" = "#5B8FA8",  # rose pink
    "2" = "#af5d63",  # lavender purple  
    "3" = "#FFCC33"   # slate blue
  ))+
  labs(x = expression(beta~"Summer Aspect (Northness)"),
       y = "Behavioural Cluster",
       tag = "G") +
  theme_bw() +
  theme(
    legend.position  = "none",
    panel.grid.minor = element_blank(),
    axis.title       = element_text(size = 14, colour = "#585858"),
    plot.tag     = element_text(size = 14, face = "bold")
  )

print(p_north_s)
png("Clustering_Output/Summer_nort.png",
    width  = 8.250000,     # match dev.size() output
    height = 4.756944,
    units  = "in",
    res    = 300,
    bg     = "white")

print(p_north_s)

dev.off()


## elevation: 
p_elev_s <- ggplot(merged, aes(x = elevation_sum, 
                               y = Cluster_scaled,
                               fill = Cluster_scaled,
                               colour = Cluster_scaled)) +
  # Half-density "cloud" on top
  stat_halfeye(
    adjust = 1,            # bandwidth multiplier -- increase for smoother density
    width = 0.3,           # height of the density relative to row spacing
    justification = -0.1,  # shifts density up so it sits above the points
    .width = 0,            # suppresses the built-in interval/point estimate marks
    point_colour = NA, 
    alpha = 0.75
  ) +
  # Jittered raw points ("rain") below the density
  geom_jitter(
    height = 0.1,          # vertical jitter only -- keeps points near their row
    width = 0,
    size = 0.95,
    alpha = 0.85
  ) +
  scale_colour_manual(values = c(
    "1" = "#5B8FA8",  # rose pink
    "2" = "#af5d63",  # lavender purple  
    "3" = "#FFCC33"   # slate blue
  ))+
  scale_fill_manual(values = c(
    "1" = "#5B8FA8",  # rose pink
    "2" = "#af5d63",  # lavender purple  
    "3" = "#FFCC33"   # slate blue
  ))+
  labs(x = expression(beta~"Summer Elevation"),
       y = "Behavioural Cluster",
       tag = "A") +
  theme_bw() +
  theme(
    legend.position  = "none",
    panel.grid.minor = element_blank(),
    axis.title       = element_text(size = 14, colour = "#585858"),
    plot.tag     = element_text(size = 14, face = "bold")
  )

print(p_elev_s)
png("Clustering_Output/Summer_elev.png",
    width  = 8.250000,     # match dev.size() output
    height = 4.756944,
    units  = "in",
    res    = 300,
    bg     = "white")

print(p_elev_s)

dev.off()

## TRI: 
p_TRI_s <- ggplot(merged, aes(x = TRI_sum, 
                              y = Cluster_scaled,
                              fill = Cluster_scaled,
                              colour = Cluster_scaled)) +
  # Half-density "cloud" on top
  stat_halfeye(
    adjust = 1,            # bandwidth multiplier -- increase for smoother density
    width = 0.3,           # height of the density relative to row spacing
    justification = -0.1,  # shifts density up so it sits above the points
    .width = 0,            # suppresses the built-in interval/point estimate marks
    point_colour = NA, 
    alpha = 0.75
  ) +
  # Jittered raw points ("rain") below the density
  geom_jitter(
    height = 0.1,          # vertical jitter only -- keeps points near their row
    width = 0,
    size = 0.95,
    alpha = 0.85
  ) +
  scale_colour_manual(values = c(
    "1" = "#5B8FA8",  # rose pink
    "2" = "#af5d63",  # lavender purple  
    "3" = "#FFCC33"   # slate blue
  ))+
  scale_fill_manual(values = c(
    "1" = "#5B8FA8",  # rose pink
    "2" = "#af5d63",  # lavender purple  
    "3" = "#FFCC33"   # slate blue
  ))+
  labs(x = expression(beta~"Summer Terrain Ruggedness Index (TRI)"),
       y = "Behavioural Cluster",
       tag = "E") +
  theme_bw() +
  theme(
    legend.position  = "none",
    panel.grid.minor = element_blank(),
    axis.title       = element_text(size = 14, colour = "#585858"),
    plot.tag     = element_text(size = 14, face = "bold")
  )

print(p_TRI_s)
png("Clustering_Output/Summer_tri.png",
    width  = 8.250000,     # match dev.size() output
    height = 4.756944,
    units  = "in",
    res    = 300,
    bg     = "white")

print(p_TRI_s)

dev.off()


## Grasslands

p_lc10_s <- ggplot(merged, aes(x = landCover110_sum, 
                               y = Cluster_scaled,
                               fill = Cluster_scaled,
                               colour = Cluster_scaled)) +
  # Half-density "cloud" on top
  stat_halfeye(
    adjust = 1,            # bandwidth multiplier -- increase for smoother density
    width = 0.3,           # height of the density relative to row spacing
    justification = -0.1,  # shifts density up so it sits above the points
    .width = 0,            # suppresses the built-in interval/point estimate marks
    point_colour = NA, 
    alpha = 0.75
  ) +
  # Jittered raw points ("rain") below the density
  geom_jitter(
    height = 0.1,          # vertical jitter only -- keeps points near their row
    width = 0,
    size = 0.95,
    alpha = 0.85
  ) +
  scale_colour_manual(values = c(
    "1" = "#5B8FA8",  # rose pink
    "2" = "#af5d63",  # lavender purple  
    "3" = "#FFCC33"   # slate blue
  ))+
  scale_fill_manual(values = c(
    "1" = "#5B8FA8",  # rose pink
    "2" = "#af5d63",  # lavender purple  
    "3" = "#FFCC33"   # slate blue
  ))+
  labs(x = expression(beta~"Summer Grasslands (LC10)"),
       y = "Behavioural Cluster",
       tag = "J") +
  theme_bw() +
  theme(
    legend.position  = "none",
    panel.grid.minor = element_blank(),
    axis.title       = element_text(size = 14, colour = "#585858"),
    plot.tag     = element_text(size = 14, face = "bold")
  )

print(p_lc10_s)
png("Clustering_Output/Summer_lc10.png",
    width  = 8.250000,     # match dev.size() output
    height = 4.756944,
    units  = "in",
    res    = 300,
    bg     = "white")

print(p_lc10_s)

dev.off()

p_lc6_s <- ggplot(merged, aes(x = landCover16_sum, 
                              y = Cluster_scaled,
                              fill = Cluster_scaled,
                              colour = Cluster_scaled)) +
  # Half-density "cloud" on top
  stat_halfeye(
    adjust = 1,            # bandwidth multiplier -- increase for smoother density
    width = 0.3,           # height of the density relative to row spacing
    justification = -0.1,  # shifts density up so it sits above the points
    .width = 0,            # suppresses the built-in interval/point estimate marks
    point_colour = NA, 
    alpha = 0.75
  ) +
  # Jittered raw points ("rain") below the density
  geom_jitter(
    height = 0.1,          # vertical jitter only -- keeps points near their row
    width = 0,
    size = 0.95,
    alpha = 0.85
  ) +
  scale_colour_manual(values = c(
    "1" = "#5B8FA8",  # rose pink
    "2" = "#af5d63",  # lavender purple  
    "3" = "#FFCC33"   # slate blue
  ))+
  scale_fill_manual(values = c(
    "1" = "#5B8FA8",  # rose pink
    "2" = "#af5d63",  # lavender purple  
    "3" = "#FFCC33"   # slate blue
  ))+
  labs(x = expression(beta~"Summer Mixed Forest (LC6)"),
       y = "Behavioural Cluster",
       tag = "F") +
  theme_bw() +
  theme(
    legend.position  = "none",
    panel.grid.minor = element_blank(),
    axis.title       = element_text(size = 14, colour = "#585858"),
    plot.tag     = element_text(size = 14, face = "bold")
  )

print(p_lc6_s)
png("Clustering_Output/Summer_lc6.png",
    width  = 8.250000,     # match dev.size() output
    height = 4.756944,
    units  = "in",
    res    = 300,
    bg     = "white")

print(p_lc6_s)

dev.off()

## shrubland 
p_lc8_s <- ggplot(merged, aes(x = landCover18_sum, 
                              y = Cluster_scaled,
                              fill = Cluster_scaled,
                              colour = Cluster_scaled)) +
  # Half-density "cloud" on top
  stat_halfeye(
    adjust = 1,            # bandwidth multiplier -- increase for smoother density
    width = 0.3,           # height of the density relative to row spacing
    justification = -0.1,  # shifts density up so it sits above the points
    .width = 0,            # suppresses the built-in interval/point estimate marks
    point_colour = NA, 
    alpha = 0.75
  ) +
  # Jittered raw points ("rain") below the density
  geom_jitter(
    height = 0.1,          # vertical jitter only -- keeps points near their row
    width = 0,
    size = 0.95,
    alpha = 0.85
  ) +
  scale_colour_manual(values = c(
    "1" = "#5B8FA8",  # rose pink
    "2" = "#af5d63",  # lavender purple  
    "3" = "#FFCC33"   # slate blue
  ))+
  scale_fill_manual(values = c(
    "1" = "#5B8FA8",  # rose pink
    "2" = "#af5d63",  # lavender purple  
    "3" = "#FFCC33"   # slate blue
  ))+
  labs(x = expression(beta~"Summer Shrubland (LC8)"),
       y = "Behavioural Cluster",
       tag = "I") +
  theme_bw() +
  theme(
    legend.position  = "none",
    panel.grid.minor = element_blank(),
    axis.title       = element_text(size = 14, colour = "#585858"),
    plot.tag     = element_text(size = 14, face = "bold")
  )

print(p_lc8_s)
png("Clustering_Output/Summer_lc8.png",
    width  = 8.250000,     # match dev.size() output
    height = 4.756944,
    units  = "in",
    res    = 300,
    bg     = "white")

print(p_lc8_s)

dev.off()

## needleleaf forests: 
p_lc1_s <- ggplot(merged, aes(x = landCover11_sum, 
                              y = Cluster_scaled,
                              fill = Cluster_scaled,
                              colour = Cluster_scaled)) +
  # Half-density "cloud" on top
  stat_halfeye(
    adjust = 1,            # bandwidth multiplier -- increase for smoother density
    width = 0.3,           # height of the density relative to row spacing
    justification = -0.1,  # shifts density up so it sits above the points
    .width = 0,            # suppresses the built-in interval/point estimate marks
    point_colour = NA, 
    alpha = 0.75
  ) +
  # Jittered raw points ("rain") below the density
  geom_jitter(
    height = 0.1,          # vertical jitter only -- keeps points near their row
    width = 0,
    size = 0.95,
    alpha = 0.85
  ) +
  scale_colour_manual(values = c(
    "1" = "#5B8FA8",  # rose pink
    "2" = "#af5d63",  # lavender purple  
    "3" = "#FFCC33"   # slate blue
  ))+
  scale_fill_manual(values = c(
    "1" = "#5B8FA8",  # rose pink
    "2" = "#af5d63",  # lavender purple  
    "3" = "#FFCC33"   # slate blue
  ))+
  labs(x = expression(beta~"Summer Needleleaf forest (LC1)"),
       y = "Behavioural Cluster",
       tag = "C") +
  theme_bw() +
  theme(
    legend.position  = "none",
    panel.grid.minor = element_blank(),
    axis.title       = element_text(size = 14, colour = "#585858"),
    plot.tag     = element_text(size = 14, face = "bold")
  )

print(p_lc1_s)
png("Clustering_Output/Summer_lc1.png",
    width  = 8.250000,     # match dev.size() output
    height = 4.756944,
    units  = "in",
    res    = 300,
    bg     = "white")

print(p_lc1_s)

dev.off()


## WETLANDS: 
p_lc14_s <- ggplot(merged, aes(x = landCover114_sum, 
                              y = Cluster_scaled,
                              fill = Cluster_scaled,
                              colour = Cluster_scaled)) +
  # Half-density "cloud" on top
  stat_halfeye(
    adjust = 1,            # bandwidth multiplier -- increase for smoother density
    width = 0.3,           # height of the density relative to row spacing
    justification = -0.1,  # shifts density up so it sits above the points
    .width = 0,            # suppresses the built-in interval/point estimate marks
    point_colour = NA, 
    alpha = 0.75
  ) +
  # Jittered raw points ("rain") below the density
  geom_jitter(
    height = 0.1,          # vertical jitter only -- keeps points near their row
    width = 0,
    size = 0.95,
    alpha = 0.85
  ) +
  scale_colour_manual(values = c(
    "1" = "#5B8FA8",  # rose pink
    "2" = "#af5d63",  # lavender purple  
    "3" = "#FFCC33"   # slate blue
  ))+
  scale_fill_manual(values = c(
    "1" = "#5B8FA8",  # rose pink
    "2" = "#af5d63",  # lavender purple  
    "3" = "#FFCC33"   # slate blue
  ))+
  labs(x = expression(beta~"Summer Wetland (LC14)"),
       y = "Behavioural Cluster",
       tag = "D") +
  theme_bw() +
  theme(
    legend.position  = "none",
    panel.grid.minor = element_blank(),
    axis.title       = element_text(size = 14, colour = "#585858"),
    plot.tag     = element_text(size = 14, face = "bold")
  )

print(p_lc14_s)
png("Clustering_Output/Summer_lc14.png",
    width  = 8.250000,     # match dev.size() output
    height = 4.756944,
    units  = "in",
    res    = 300,
    bg     = "white")

print(p_lc14_s)

dev.off()

## shorelines: 
p_shore_s <- ggplot(merged, aes(x = ShoreDist_sum, 
                               y = Cluster_scaled,
                               fill = Cluster_scaled,
                               colour = Cluster_scaled)) +
  # Half-density "cloud" on top
  stat_halfeye(
    adjust = 1,            # bandwidth multiplier -- increase for smoother density
    width = 0.3,           # height of the density relative to row spacing
    justification = -0.1,  # shifts density up so it sits above the points
    .width = 0,            # suppresses the built-in interval/point estimate marks
    point_colour = NA, 
    alpha = 0.75
  ) +
  # Jittered raw points ("rain") below the density
  geom_jitter(
    height = 0.1,          # vertical jitter only -- keeps points near their row
    width = 0,
    size = 0.95,
    alpha = 0.85
  ) +
  scale_colour_manual(values = c(
    "1" = "#5B8FA8",  # rose pink
    "2" = "#af5d63",  # lavender purple  
    "3" = "#FFCC33"   # slate blue
  ))+
  scale_fill_manual(values = c(
    "1" = "#5B8FA8",  # rose pink
    "2" = "#af5d63",  # lavender purple  
    "3" = "#FFCC33"   # slate blue
  ))+
  labs(x = expression(beta~"Summer Distance to Shorelines (m)"),
       y = "Behavioural Cluster",
       tag = "H") +
  theme_bw() +
  theme(
    legend.position  = "none",
    panel.grid.minor = element_blank(),
    axis.title       = element_text(size = 14, colour = "#585858"),
    plot.tag     = element_text(size = 14, face = "bold")
  )

print(p_shore_s)
png("Clustering_Output/Summer_shorelines.png",
    width  = 8.250000,     # match dev.size() output
    height = 4.756944,
    units  = "in",
    res    = 300,
    bg     = "white")

print(p_shore_s)

dev.off()


## rutting ------------------------------- 

# slope:
p_slope_r <- ggplot(merged, aes(x = slope_rut, 
                                y = Cluster_scaled,
                                fill = Cluster_scaled,
                                colour = Cluster_scaled)) +
  # Half-density "cloud" on top
  stat_halfeye(
    adjust = 1,            # bandwidth multiplier -- increase for smoother density
    width = 0.3,           # height of the density relative to row spacing
    justification = -0.1,  # shifts density up so it sits above the points
    .width = 0,            # suppresses the built-in interval/point estimate marks
    point_colour = NA, 
    alpha = 0.75
  ) +
  # Jittered raw points ("rain") below the density
  geom_jitter(
    height = 0.1,          # vertical jitter only -- keeps points near their row
    width = 0,
    size = 0.95,
    alpha = 0.85
  ) +
  scale_colour_manual(values = c(
    "1" = "#5B8FA8",  # rose pink
    "2" = "#af5d63",  # lavender purple  
    "3" = "#FFCC33"   # slate blue
  ))+
  scale_fill_manual(values = c(
    "1" = "#5B8FA8",  # rose pink
    "2" = "#af5d63",  # lavender purple  
    "3" = "#FFCC33"   # slate blue
  ))+
  labs(x = expression(beta~"Rutting Slope"),
       y = "Behavioural Cluster",
       tag = "I") +
  theme_bw() +
  theme(
    legend.position  = "none",
    panel.grid.minor = element_blank(),
    axis.title       = element_text(size = 14, colour = "#585858"),
    plot.tag     = element_text(size = 14, face = "bold")
  )

print(p_slope_r)
png("Clustering_Output/Rutting_slope.png",
    width  = 8.250000,     # match dev.size() output
    height = 4.756944,
    units  = "in",
    res    = 300,
    bg     = "white")

print(p_slope_r)

dev.off()

## aspect E: 
p_east_r <- ggplot(merged, aes(x = eastness_rut, 
                                y = Cluster_scaled,
                                fill = Cluster_scaled,
                                colour = Cluster_scaled)) +
  # Half-density "cloud" on top
  stat_halfeye(
    adjust = 1,            # bandwidth multiplier -- increase for smoother density
    width = 0.3,           # height of the density relative to row spacing
    justification = -0.1,  # shifts density up so it sits above the points
    .width = 0,            # suppresses the built-in interval/point estimate marks
    point_colour = NA, 
    alpha = 0.75
  ) +
  # Jittered raw points ("rain") below the density
  geom_jitter(
    height = 0.1,          # vertical jitter only -- keeps points near their row
    width = 0,
    size = 0.95,
    alpha = 0.85
  ) +
  scale_colour_manual(values = c(
    "1" = "#5B8FA8",  # rose pink
    "2" = "#af5d63",  # lavender purple  
    "3" = "#FFCC33"   # slate blue
  ))+
  scale_fill_manual(values = c(
    "1" = "#5B8FA8",  # rose pink
    "2" = "#af5d63",  # lavender purple  
    "3" = "#FFCC33"   # slate blue
  ))+
  labs(x = expression(beta~"Rutting Aspect (Eastness)"),
       y = "Behavioural Cluster",
       tag = "D") +
  theme_bw() +
  theme(
    legend.position  = "none",
    panel.grid.minor = element_blank(),
    axis.title       = element_text(size = 14, colour = "#585858"),
    plot.tag     = element_text(size = 14, face = "bold")
  )

print(p_east_r)
png("Clustering_Output/Rutting_east.png",
    width  = 8.250000,     # match dev.size() output
    height = 4.756944,
    units  = "in",
    res    = 300,
    bg     = "white")

print(p_east_r)

dev.off()


## elevation: 
p_elev_r <- ggplot(merged, aes(x = elevation_rut, 
                               y = Cluster_scaled,
                               fill = Cluster_scaled,
                               colour = Cluster_scaled)) +
  # Half-density "cloud" on top
  stat_halfeye(
    adjust = 1,            # bandwidth multiplier -- increase for smoother density
    width = 0.3,           # height of the density relative to row spacing
    justification = -0.1,  # shifts density up so it sits above the points
    .width = 0,            # suppresses the built-in interval/point estimate marks
    point_colour = NA, 
    alpha = 0.75
  ) +
  # Jittered raw points ("rain") below the density
  geom_jitter(
    height = 0.1,          # vertical jitter only -- keeps points near their row
    width = 0,
    size = 0.95,
    alpha = 0.85
  ) +
  scale_colour_manual(values = c(
    "1" = "#5B8FA8",  # rose pink
    "2" = "#af5d63",  # lavender purple  
    "3" = "#FFCC33"   # slate blue
  ))+
  scale_fill_manual(values = c(
    "1" = "#5B8FA8",  # rose pink
    "2" = "#af5d63",  # lavender purple  
    "3" = "#FFCC33"   # slate blue
  ))+
  labs(x = expression(beta~"Rutting Elevation"),
       y = "Behavioural Cluster",
       tag = "E") +
  theme_bw() +
  theme(
    legend.position  = "none",
    panel.grid.minor = element_blank(),
    axis.title       = element_text(size = 14, colour = "#585858"),
    plot.tag     = element_text(size = 14, face = "bold")
  )

print(p_elev_r)
png("Clustering_Output/Rutting_elev.png",
    width  = 8.250000,     # match dev.size() output
    height = 4.756944,
    units  = "in",
    res    = 300,
    bg     = "white")

print(p_elev_r)

dev.off()

## TRI: 
p_TRI_r <- ggplot(merged, aes(x = TRI_rut, 
                              y = Cluster_scaled,
                              fill = Cluster_scaled,
                              colour = Cluster_scaled)) +
  # Half-density "cloud" on top
  stat_halfeye(
    adjust = 1,            # bandwidth multiplier -- increase for smoother density
    width = 0.3,           # height of the density relative to row spacing
    justification = -0.1,  # shifts density up so it sits above the points
    .width = 0,            # suppresses the built-in interval/point estimate marks
    point_colour = NA, 
    alpha = 0.75
  ) +
  # Jittered raw points ("rain") below the density
  geom_jitter(
    height = 0.1,          # vertical jitter only -- keeps points near their row
    width = 0,
    size = 0.95,
    alpha = 0.85
  ) +
  scale_colour_manual(values = c(
    "1" = "#5B8FA8",  # rose pink
    "2" = "#af5d63",  # lavender purple  
    "3" = "#FFCC33"   # slate blue
  ))+
  scale_fill_manual(values = c(
    "1" = "#5B8FA8",  # rose pink
    "2" = "#af5d63",  # lavender purple  
    "3" = "#FFCC33"   # slate blue
  ))+
  labs(x = expression(beta~"Rutting Terrain Ruggedness Index (TRI)"),
       y = "Behavioural Cluster",
       tag = "M") +
  theme_bw() +
  theme(
    legend.position  = "none",
    panel.grid.minor = element_blank(),
    axis.title       = element_text(size = 14, colour = "#585858"),
    plot.tag     = element_text(size = 14, face = "bold")
  )

print(p_TRI_r)
png("Clustering_Output/Rutting_tri.png",
    width  = 8.250000,     # match dev.size() output
    height = 4.756944,
    units  = "in",
    res    = 300,
    bg     = "white")

print(p_TRI_r)

dev.off()


## Grasslands

p_lc10_r <- ggplot(merged, aes(x = landCover110_rut, 
                               y = Cluster_scaled,
                               fill = Cluster_scaled,
                               colour = Cluster_scaled)) +
  # Half-density "cloud" on top
  stat_halfeye(
    adjust = 1,            # bandwidth multiplier -- increase for smoother density
    width = 0.3,           # height of the density relative to row spacing
    justification = -0.1,  # shifts density up so it sits above the points
    .width = 0,            # suppresses the built-in interval/point estimate marks
    point_colour = NA, 
    alpha = 0.75
  ) +
  # Jittered raw points ("rain") below the density
  geom_jitter(
    height = 0.1,          # vertical jitter only -- keeps points near their row
    width = 0,
    size = 0.95,
    alpha = 0.85
  ) +
  scale_colour_manual(values = c(
    "1" = "#5B8FA8",  # rose pink
    "2" = "#af5d63",  # lavender purple  
    "3" = "#FFCC33"   # slate blue
  ))+
  scale_fill_manual(values = c(
    "1" = "#5B8FA8",  # rose pink
    "2" = "#af5d63",  # lavender purple  
    "3" = "#FFCC33"   # slate blue
  ))+
  labs(x = expression(beta~"Rutting Grasslands (LC10)"),
       y = "Behavioural Cluster",
       tag = "H") +
  theme_bw() +
  theme(
    legend.position  = "none",
    panel.grid.minor = element_blank(),
    axis.title       = element_text(size = 14, colour = "#585858"),
    plot.tag     = element_text(size = 14, face = "bold")
  )

print(p_lc10_r)
png("Clustering_Output/Rutting_lc10.png",
    width  = 8.250000,     # match dev.size() output
    height = 4.756944,
    units  = "in",
    res    = 300,
    bg     = "white")

print(p_lc10_r)

dev.off()


## Barren forests
p_lc16_r <- ggplot(merged, aes(x = landCover116_rut, 
                              y = Cluster_scaled,
                              fill = Cluster_scaled,
                              colour = Cluster_scaled)) +
  # Half-density "cloud" on top
  stat_halfeye(
    adjust = 1,            # bandwidth multiplier -- increase for smoother density
    width = 0.3,           # height of the density relative to row spacing
    justification = -0.1,  # shifts density up so it sits above the points
    .width = 0,            # suppresses the built-in interval/point estimate marks
    point_colour = NA, 
    alpha = 0.75
  ) +
  # Jittered raw points ("rain") below the density
  geom_jitter(
    height = 0.1,          # vertical jitter only -- keeps points near their row
    width = 0,
    size = 0.95,
    alpha = 0.85
  ) +
  scale_colour_manual(values = c(
    "1" = "#5B8FA8",  # rose pink
    "2" = "#af5d63",  # lavender purple  
    "3" = "#FFCC33"   # slate blue
  ))+
  scale_fill_manual(values = c(
    "1" = "#5B8FA8",  # rose pink
    "2" = "#af5d63",  # lavender purple  
    "3" = "#FFCC33"   # slate blue
  ))+
  labs(x = expression(beta~"Rutting Barren Land (LC16)"),
       y = "Behavioural Cluster",
       tag = "F") +
  theme_bw() +
  theme(
    legend.position  = "none",
    panel.grid.minor = element_blank(),
    axis.title       = element_text(size = 14, colour = "#585858"),
    plot.tag     = element_text(size = 14, face = "bold")
  )

print(p_lc16_r)
png("Clustering_Output/Rutting_lc16.png",
    width  = 8.250000,     # match dev.size() output
    height = 4.756944,
    units  = "in",
    res    = 300,
    bg     = "white")

print(p_lc16_r)

dev.off()

## shrubland 
p_lc8_r <- ggplot(merged, aes(x = landCover18_rut, 
                              y = Cluster_scaled,
                              fill = Cluster_scaled,
                              colour = Cluster_scaled)) +
  # Half-density "cloud" on top
  stat_halfeye(
    adjust = 1,            # bandwidth multiplier -- increase for smoother density
    width = 0.3,           # height of the density relative to row spacing
    justification = -0.1,  # shifts density up so it sits above the points
    .width = 0,            # suppresses the built-in interval/point estimate marks
    point_colour = NA, 
    alpha = 0.75
  ) +
  # Jittered raw points ("rain") below the density
  geom_jitter(
    height = 0.1,          # vertical jitter only -- keeps points near their row
    width = 0,
    size = 0.95,
    alpha = 0.85
  ) +
  scale_colour_manual(values = c(
    "1" = "#5B8FA8",  # rose pink
    "2" = "#af5d63",  # lavender purple  
    "3" = "#FFCC33"   # slate blue
  ))+
  scale_fill_manual(values = c(
    "1" = "#5B8FA8",  # rose pink
    "2" = "#af5d63",  # lavender purple  
    "3" = "#FFCC33"   # slate blue
  ))+
  labs(x = expression(beta~"Rutting Shrubland (LC8)"),
       y = "Behavioural Cluster",
       tag = "C") +
  theme_bw() +
  theme(
    legend.position  = "none",
    panel.grid.minor = element_blank(),
    axis.title       = element_text(size = 14, colour = "#585858"),
    plot.tag     = element_text(size = 14, face = "bold")
  )

print(p_lc8_r)
png("Clustering_Output/Rutting_lc8.png",
    width  = 8.250000,     # match dev.size() output
    height = 4.756944,
    units  = "in",
    res    = 300,
    bg     = "white")

print(p_lc8_r)

dev.off()

## needleleaf forests: 
p_lc1_r <- ggplot(merged, aes(x = landCover11_rut, 
                              y = Cluster_scaled,
                              fill = Cluster_scaled,
                              colour = Cluster_scaled)) +
  # Half-density "cloud" on top
  stat_halfeye(
    adjust = 1,            # bandwidth multiplier -- increase for smoother density
    width = 0.3,           # height of the density relative to row spacing
    justification = -0.1,  # shifts density up so it sits above the points
    .width = 0,            # suppresses the built-in interval/point estimate marks
    point_colour = NA, 
    alpha = 0.75
  ) +
  # Jittered raw points ("rain") below the density
  geom_jitter(
    height = 0.1,          # vertical jitter only -- keeps points near their row
    width = 0,
    size = 0.95,
    alpha = 0.85
  ) +
  scale_colour_manual(values = c(
    "1" = "#5B8FA8",  # rose pink
    "2" = "#af5d63",  # lavender purple  
    "3" = "#FFCC33"   # slate blue
  ))+
  scale_fill_manual(values = c(
    "1" = "#5B8FA8",  # rose pink
    "2" = "#af5d63",  # lavender purple  
    "3" = "#FFCC33"   # slate blue
  ))+
  labs(x = expression(beta~"Rutting Needleleaf forest (LC1)"),
       y = "Behavioural Cluster",
       tag = "B") +
  theme_bw() +
  theme(
    legend.position  = "none",
    panel.grid.minor = element_blank(),
    axis.title       = element_text(size = 14, colour = "#585858"),
    plot.tag     = element_text(size = 14, face = "bold")
  )

print(p_lc1_r)
png("Clustering_Output/Rutting_lc1.png",
    width  = 8.250000,     # match dev.size() output
    height = 4.756944,
    units  = "in",
    res    = 300,
    bg     = "white")

print(p_lc1_r)

dev.off()


## WETLANDS: 
p_lc14_r <- ggplot(merged, aes(x = landCover114_rut, 
                               y = Cluster_scaled,
                               fill = Cluster_scaled,
                               colour = Cluster_scaled)) +
  # Half-density "cloud" on top
  stat_halfeye(
    adjust = 1,            # bandwidth multiplier -- increase for smoother density
    width = 0.3,           # height of the density relative to row spacing
    justification = -0.1,  # shifts density up so it sits above the points
    .width = 0,            # suppresses the built-in interval/point estimate marks
    point_colour = NA, 
    alpha = 0.75
  ) +
  # Jittered raw points ("rain") below the density
  geom_jitter(
    height = 0.1,          # vertical jitter only -- keeps points near their row
    width = 0,
    size = 0.95,
    alpha = 0.85
  ) +
  scale_colour_manual(values = c(
    "1" = "#5B8FA8",  # rose pink
    "2" = "#af5d63",  # lavender purple  
    "3" = "#FFCC33"   # slate blue
  ))+
  scale_fill_manual(values = c(
    "1" = "#5B8FA8",  # rose pink
    "2" = "#af5d63",  # lavender purple  
    "3" = "#FFCC33"   # slate blue
  ))+
  labs(x = expression(beta~"Rutting Wetland (LC14)"),
       y = "Behavioural Cluster",
       tag = "A") +
  theme_bw() +
  theme(
    legend.position  = "none",
    panel.grid.minor = element_blank(),
    axis.title       = element_text(size = 14, colour = "#585858"),
    plot.tag     = element_text(size = 14, face = "bold")
  )

print(p_lc14_r)
png("Clustering_Output/Rutting_lc14.png",
    width  = 8.250000,     # match dev.size() output
    height = 4.756944,
    units  = "in",
    res    = 300,
    bg     = "white")

print(p_lc14_r)

dev.off()

## shorelines: 
p_shore_r <- ggplot(merged, aes(x = ShoreDist_rut, 
                                y = Cluster_scaled,
                                fill = Cluster_scaled,
                                colour = Cluster_scaled)) +
  # Half-density "cloud" on top
  stat_halfeye(
    adjust = 1,            # bandwidth multiplier -- increase for smoother density
    width = 0.3,           # height of the density relative to row spacing
    justification = -0.1,  # shifts density up so it sits above the points
    .width = 0,            # suppresses the built-in interval/point estimate marks
    point_colour = NA, 
    alpha = 0.75
  ) +
  # Jittered raw points ("rain") below the density
  geom_jitter(
    height = 0.1,          # vertical jitter only -- keeps points near their row
    width = 0,
    size = 0.95,
    alpha = 0.85
  ) +
  scale_colour_manual(values = c(
    "1" = "#5B8FA8",  # rose pink
    "2" = "#af5d63",  # lavender purple  
    "3" = "#FFCC33"   # slate blue
  ))+
  scale_fill_manual(values = c(
    "1" = "#5B8FA8",  # rose pink
    "2" = "#af5d63",  # lavender purple  
    "3" = "#FFCC33"   # slate blue
  ))+
  labs(x = expression(beta~"Rutting Distance to Shorelines (m)"),
       y = "Behavioural Cluster",
       tag = "N") +
  theme_bw() +
  theme(
    legend.position  = "none",
    panel.grid.minor = element_blank(),
    axis.title       = element_text(size = 14, colour = "#585858"),
    plot.tag     = element_text(size = 14, face = "bold")
  )

print(p_shore_r)
png("Clustering_Output/Rutting_shorelines.png",
    width  = 8.250000,     # match dev.size() output
    height = 4.756944,
    units  = "in",
    res    = 300,
    bg     = "white")

print(p_shore_r)

dev.off()


## Linear Dist: 
p_linear_r <- ggplot(merged, aes(x = LinearDist_rut, 
                                y = Cluster_scaled,
                                fill = Cluster_scaled,
                                colour = Cluster_scaled)) +
  # Half-density "cloud" on top
  stat_halfeye(
    adjust = 1,            # bandwidth multiplier -- increase for smoother density
    width = 0.3,           # height of the density relative to row spacing
    justification = -0.1,  # shifts density up so it sits above the points
    .width = 0,            # suppresses the built-in interval/point estimate marks
    point_colour = NA, 
    alpha = 0.75
  ) +
  # Jittered raw points ("rain") below the density
  geom_jitter(
    height = 0.1,          # vertical jitter only -- keeps points near their row
    width = 0,
    size = 0.95,
    alpha = 0.85
  ) +
  scale_colour_manual(values = c(
    "1" = "#5B8FA8",  # rose pink
    "2" = "#af5d63",  # lavender purple  
    "3" = "#FFCC33"   # slate blue
  ))+
  scale_fill_manual(values = c(
    "1" = "#5B8FA8",  # rose pink
    "2" = "#af5d63",  # lavender purple  
    "3" = "#FFCC33"   # slate blue
  ))+
  labs(x = expression(beta~"Rutting Distance to Linear Features (m)"),
       y = "Behavioural Cluster",
       tag = "L") +
  theme_bw() +
  theme(
    legend.position  = "none",
    panel.grid.minor = element_blank(),
    axis.title       = element_text(size = 14, colour = "#585858"),
    plot.tag     = element_text(size = 14, face = "bold")
  )

print(p_linear_r)
png("Clustering_Output/Rutting_linear.png",
    width  = 8.250000,     # match dev.size() output
    height = 4.756944,
    units  = "in",
    res    = 300,
    bg     = "white")

print(p_linear_r)

dev.off()

## Sat Soil: 
p_soil_r <- ggplot(merged, aes(x = SatSoilDist_rut, 
                                y = Cluster_scaled,
                                fill = Cluster_scaled,
                                colour = Cluster_scaled)) +
  # Half-density "cloud" on top
  stat_halfeye(
    adjust = 1,            # bandwidth multiplier -- increase for smoother density
    width = 0.3,           # height of the density relative to row spacing
    justification = -0.1,  # shifts density up so it sits above the points
    .width = 0,            # suppresses the built-in interval/point estimate marks
    point_colour = NA, 
    alpha = 0.75
  ) +
  # Jittered raw points ("rain") below the density
  geom_jitter(
    height = 0.1,          # vertical jitter only -- keeps points near their row
    width = 0,
    size = 0.95,
    alpha = 0.85
  ) +
  scale_colour_manual(values = c(
    "1" = "#5B8FA8",  # rose pink
    "2" = "#af5d63",  # lavender purple  
    "3" = "#FFCC33"   # slate blue
  ))+
  scale_fill_manual(values = c(
    "1" = "#5B8FA8",  # rose pink
    "2" = "#af5d63",  # lavender purple  
    "3" = "#FFCC33"   # slate blue
  ))+
  labs(x = expression(beta~"Rutting Distance to Saturated Soils (m)"),
       y = "Behavioural Cluster",
       tag = "K") +
  theme_bw() +
  theme(
    legend.position  = "none",
    panel.grid.minor = element_blank(),
    axis.title       = element_text(size = 14, colour = "#585858"),
    plot.tag     = element_text(size = 14, face = "bold")
  )

print(p_soil_r)
png("Clustering_Output/Rutting_soils.png",
    width  = 8.250000,     # match dev.size() output
    height = 4.756944,
    units  = "in",
    res    = 300,
    bg     = "white")

print(p_soil_r)

dev.off()


## MIXED FORESTS 
p_lc6_r <- ggplot(merged, aes(x = landCover16_rut, 
                                y = Cluster_scaled,
                                fill = Cluster_scaled,
                                colour = Cluster_scaled)) +
  # Half-density "cloud" on top
  stat_halfeye(
    adjust = 1,            # bandwidth multiplier -- increase for smoother density
    width = 0.3,           # height of the density relative to row spacing
    justification = -0.1,  # shifts density up so it sits above the points
    .width = 0,            # suppresses the built-in interval/point estimate marks
    point_colour = NA, 
    alpha = 0.75
  ) +
  # Jittered raw points ("rain") below the density
  geom_jitter(
    height = 0.1,          # vertical jitter only -- keeps points near their row
    width = 0,
    size = 0.95,
    alpha = 0.85
  ) +
  scale_colour_manual(values = c(
    "1" = "#5B8FA8",  # rose pink
    "2" = "#af5d63",  # lavender purple  
    "3" = "#FFCC33"   # slate blue
  ))+
  scale_fill_manual(values = c(
    "1" = "#5B8FA8",  # rose pink
    "2" = "#af5d63",  # lavender purple  
    "3" = "#FFCC33"   # slate blue
  ))+
  labs(x = expression(beta~"Rutting Mixed Forest (LC6)"),
       y = "Behavioural Cluster",
       tag = "G") +
  theme_bw() +
  theme(
    legend.position  = "none",
    panel.grid.minor = element_blank(),
    axis.title       = element_text(size = 14, colour = "#585858"),
    plot.tag     = element_text(size = 14, face = "bold")
  )

print(p_lc6_r)
png("Clustering_Output/Rutting_lc6.png",
    width  = 8.250000,     # match dev.size() output
    height = 4.756944,
    units  = "in",
    res    = 300,
    bg     = "white")

print(p_lc6_r)

dev.off()



## SWE
p_swe_r <- ggplot(merged, aes(x = SWE_rut, 
                                y = Cluster_scaled,
                                fill = Cluster_scaled,
                                colour = Cluster_scaled)) +
  # Half-density "cloud" on top
  stat_halfeye(
    adjust = 1,            # bandwidth multiplier -- increase for smoother density
    width = 0.3,           # height of the density relative to row spacing
    justification = -0.1,  # shifts density up so it sits above the points
    .width = 0,            # suppresses the built-in interval/point estimate marks
    point_colour = NA, 
    alpha = 0.75
  ) +
  # Jittered raw points ("rain") below the density
  geom_jitter(
    height = 0.1,          # vertical jitter only -- keeps points near their row
    width = 0,
    size = 0.95,
    alpha = 0.85
  ) +
  scale_colour_manual(values = c(
    "1" = "#5B8FA8",  # rose pink
    "2" = "#af5d63",  # lavender purple  
    "3" = "#FFCC33"   # slate blue
  ))+
  scale_fill_manual(values = c(
    "1" = "#5B8FA8",  # rose pink
    "2" = "#af5d63",  # lavender purple  
    "3" = "#FFCC33"   # slate blue
  ))+
  labs(x = expression(beta~"Rutting Snow-depth Water Equivalent (SWE)"),
       y = "Behavioural Cluster",
       tag = "J") +
  theme_bw() +
  theme(
    legend.position  = "none",
    panel.grid.minor = element_blank(),
    axis.title       = element_text(size = 14, colour = "#585858"),
    plot.tag     = element_text(size = 14, face = "bold")
  )

print(p_swe_r)
png("Clustering_Output/Rutting_swe.png",
    width  = 8.250000,     # match dev.size() output
    height = 4.756944,
    units  = "in",
    res    = 300,
    bg     = "white")

print(p_swe_r)

dev.off()

## winter ------------------------

# slope:
p_slope_w <- ggplot(merged, aes(x = slope_wint, 
                                y = Cluster_scaled,
                                fill = Cluster_scaled,
                                colour = Cluster_scaled)) +
  # Half-density "cloud" on top
  stat_halfeye(
    adjust = 1,            # bandwidth multiplier -- increase for smoother density
    width = 0.3,           # height of the density relative to row spacing
    justification = -0.1,  # shifts density up so it sits above the points
    .width = 0,            # suppresses the built-in interval/point estimate marks
    point_colour = NA, 
    alpha = 0.75
  ) +
  # Jittered raw points ("rain") below the density
  geom_jitter(
    height = 0.1,          # vertical jitter only -- keeps points near their row
    width = 0,
    size = 0.95,
    alpha = 0.85
  ) +
  scale_colour_manual(values = c(
    "1" = "#5B8FA8",  # rose pink
    "2" = "#af5d63",  # lavender purple  
    "3" = "#FFCC33"   # slate blue
  ))+
  scale_fill_manual(values = c(
    "1" = "#5B8FA8",  # rose pink
    "2" = "#af5d63",  # lavender purple  
    "3" = "#FFCC33"   # slate blue
  ))+
  labs(x = expression(beta~"Winter Slope"),
       y = "Behavioural Cluster",
       tag = "B") +
  theme_bw() +
  theme(
    legend.position  = "none",
    panel.grid.minor = element_blank(),
    axis.title       = element_text(size = 14, colour = "#585858"),
    plot.tag     = element_text(size = 14, face = "bold")
  )

print(p_slope_w)
png("Clustering_Output/Winter_slope.png",
    width  = 8.250000,     # match dev.size() output
    height = 4.756944,
    units  = "in",
    res    = 300,
    bg     = "white")

print(p_slope_w)

dev.off()

## aspect N: 
p_east_w <- ggplot(merged, aes(x = eastness_wint, 
                                y = Cluster_scaled,
                                fill = Cluster_scaled,
                                colour = Cluster_scaled)) +
  # Half-density "cloud" on top
  stat_halfeye(
    adjust = 1,            # bandwidth multiplier -- increase for smoother density
    width = 0.3,           # height of the density relative to row spacing
    justification = -0.1,  # shifts density up so it sits above the points
    .width = 0,            # suppresses the built-in interval/point estimate marks
    point_colour = NA, 
    alpha = 0.75
  ) +
  # Jittered raw points ("rain") below the density
  geom_jitter(
    height = 0.1,          # vertical jitter only -- keeps points near their row
    width = 0,
    size = 0.95,
    alpha = 0.85
  ) +
  scale_colour_manual(values = c(
    "1" = "#5B8FA8",  # rose pink
    "2" = "#af5d63",  # lavender purple  
    "3" = "#FFCC33"   # slate blue
  ))+
  scale_fill_manual(values = c(
    "1" = "#5B8FA8",  # rose pink
    "2" = "#af5d63",  # lavender purple  
    "3" = "#FFCC33"   # slate blue
  ))+
  labs(x = expression(beta~"Winter Aspect (Northness)"),
       y = "Behavioural Cluster",
       tag = "C") +
  theme_bw() +
  theme(
    legend.position  = "none",
    panel.grid.minor = element_blank(),
    axis.title       = element_text(size = 14, colour = "#585858"),
    plot.tag     = element_text(size = 14, face = "bold")
  )

print(p_east_w)
png("Clustering_Output/Winter_east.png",
    width  = 8.250000,     # match dev.size() output
    height = 4.756944,
    units  = "in",
    res    = 300,
    bg     = "white")

print(p_east_w)

dev.off()


## elevation: 
p_elev_w <- ggplot(merged, aes(x = elevation_wint, 
                               y = Cluster_scaled,
                               fill = Cluster_scaled,
                               colour = Cluster_scaled)) +
  # Half-density "cloud" on top
  stat_halfeye(
    adjust = 1,            # bandwidth multiplier -- increase for smoother density
    width = 0.3,           # height of the density relative to row spacing
    justification = -0.1,  # shifts density up so it sits above the points
    .width = 0,            # suppresses the built-in interval/point estimate marks
    point_colour = NA, 
    alpha = 0.75
  ) +
  # Jittered raw points ("rain") below the density
  geom_jitter(
    height = 0.1,          # vertical jitter only -- keeps points near their row
    width = 0,
    size = 0.95,
    alpha = 0.85
  ) +
  scale_colour_manual(values = c(
    "1" = "#5B8FA8",  # rose pink
    "2" = "#af5d63",  # lavender purple  
    "3" = "#FFCC33"   # slate blue
  ))+
  scale_fill_manual(values = c(
    "1" = "#5B8FA8",  # rose pink
    "2" = "#af5d63",  # lavender purple  
    "3" = "#FFCC33"   # slate blue
  ))+
  labs(x = expression(beta~"Winter Elevation"),
       y = "Behavioural Cluster",
       tag = "A") +
  theme_bw() +
  theme(
    legend.position  = "none",
    panel.grid.minor = element_blank(),
    axis.title       = element_text(size = 14, colour = "#585858"),
    plot.tag     = element_text(size = 14, face = "bold")
  )

print(p_elev_w)
png("Clustering_Output/Winter_elev.png",
    width  = 8.250000,     # match dev.size() output
    height = 4.756944,
    units  = "in",
    res    = 300,
    bg     = "white")

print(p_elev_w)

dev.off()

## TRI: 
p_TRI_w <- ggplot(merged, aes(x = TRI_wint, 
                              y = Cluster_scaled,
                              fill = Cluster_scaled,
                              colour = Cluster_scaled)) +
  # Half-density "cloud" on top
  stat_halfeye(
    adjust = 1,            # bandwidth multiplier -- increase for smoother density
    width = 0.3,           # height of the density relative to row spacing
    justification = -0.1,  # shifts density up so it sits above the points
    .width = 0,            # suppresses the built-in interval/point estimate marks
    point_colour = NA, 
    alpha = 0.75
  ) +
  # Jittered raw points ("rain") below the density
  geom_jitter(
    height = 0.1,          # vertical jitter only -- keeps points near their row
    width = 0,
    size = 0.95,
    alpha = 0.85
  ) +
  scale_colour_manual(values = c(
    "1" = "#5B8FA8",  # rose pink
    "2" = "#af5d63",  # lavender purple  
    "3" = "#FFCC33"   # slate blue
  ))+
  scale_fill_manual(values = c(
    "1" = "#5B8FA8",  # rose pink
    "2" = "#af5d63",  # lavender purple  
    "3" = "#FFCC33"   # slate blue
  ))+
  labs(x = expression(beta~"Winter Terrain Ruggedness Index (TRI)"),
       y = "Behavioural Cluster",
       tag = "H") +
  theme_bw() +
  theme(
    legend.position  = "none",
    panel.grid.minor = element_blank(),
    axis.title       = element_text(size = 14, colour = "#585858"),
    plot.tag     = element_text(size = 14, face = "bold")
  )

print(p_TRI_w)
png("Clustering_Output/Winter_tri.png",
    width  = 8.250000,     # match dev.size() output
    height = 4.756944,
    units  = "in",
    res    = 300,
    bg     = "white")

print(p_TRI_w)

dev.off()



##BARREN LANDS
p_lc16_w <- ggplot(merged, aes(x = landCover116_wint, 
                              y = Cluster_scaled,
                              fill = Cluster_scaled,
                              colour = Cluster_scaled)) +
  # Half-density "cloud" on top
  stat_halfeye(
    adjust = 1,            # bandwidth multiplier -- increase for smoother density
    width = 0.3,           # height of the density relative to row spacing
    justification = -0.1,  # shifts density up so it sits above the points
    .width = 0,            # suppresses the built-in interval/point estimate marks
    point_colour = NA, 
    alpha = 0.75
  ) +
  # Jittered raw points ("rain") below the density
  geom_jitter(
    height = 0.1,          # vertical jitter only -- keeps points near their row
    width = 0,
    size = 0.95,
    alpha = 0.85
  ) +
  scale_colour_manual(values = c(
    "1" = "#5B8FA8",  # rose pink
    "2" = "#af5d63",  # lavender purple  
    "3" = "#FFCC33"   # slate blue
  ))+
  scale_fill_manual(values = c(
    "1" = "#5B8FA8",  # rose pink
    "2" = "#af5d63",  # lavender purple  
    "3" = "#FFCC33"   # slate blue
  ))+
  labs(x = expression(beta~"Winter Barren Land (LC16))"),
       y = "Behavioural Cluster",
       tag = "D") +
  theme_bw() +
  theme(
    legend.position  = "none",
    panel.grid.minor = element_blank(),
    axis.title       = element_text(size = 14, colour = "#585858"),
    plot.tag     = element_text(size = 14, face = "bold")
  )

print(p_lc16_w)
png("Clustering_Output/Winter_lc16.png",
    width  = 8.250000,     # match dev.size() output
    height = 4.756944,
    units  = "in",
    res    = 300,
    bg     = "white")

print(p_lc16_w)

dev.off()

## shrubland 
p_lc8_w <- ggplot(merged, aes(x = landCover18_wint, 
                              y = Cluster_scaled,
                              fill = Cluster_scaled,
                              colour = Cluster_scaled)) +
  # Half-density "cloud" on top
  stat_halfeye(
    adjust = 1,            # bandwidth multiplier -- increase for smoother density
    width = 0.3,           # height of the density relative to row spacing
    justification = -0.1,  # shifts density up so it sits above the points
    .width = 0,            # suppresses the built-in interval/point estimate marks
    point_colour = NA, 
    alpha = 0.75
  ) +
  # Jittered raw points ("rain") below the density
  geom_jitter(
    height = 0.1,          # vertical jitter only -- keeps points near their row
    width = 0,
    size = 0.95,
    alpha = 0.85
  ) +
  scale_colour_manual(values = c(
    "1" = "#5B8FA8",  # rose pink
    "2" = "#af5d63",  # lavender purple  
    "3" = "#FFCC33"   # slate blue
  ))+
  scale_fill_manual(values = c(
    "1" = "#5B8FA8",  # rose pink
    "2" = "#af5d63",  # lavender purple  
    "3" = "#FFCC33"   # slate blue
  ))+
  labs(x = expression(beta~"Winter Shrubland (LC8)"),
       y = "Behavioural Cluster",
       tag = "G") +
  theme_bw() +
  theme(
    legend.position  = "none",
    panel.grid.minor = element_blank(),
    axis.title       = element_text(size = 14, colour = "#585858"),
    plot.tag     = element_text(size = 14, face = "bold")
  )

print(p_lc8_w)
png("Clustering_Output/Winter_lc8.png",
    width  = 8.250000,     # match dev.size() output
    height = 4.756944,
    units  = "in",
    res    = 300,
    bg     = "white")

print(p_lc8_w)

dev.off()

## needleleaf forests: 
p_lc1_w <- ggplot(merged, aes(x = landCover11_wint, 
                              y = Cluster_scaled,
                              fill = Cluster_scaled,
                              colour = Cluster_scaled)) +
  # Half-density "cloud" on top
  stat_halfeye(
    adjust = 1,            # bandwidth multiplier -- increase for smoother density
    width = 0.3,           # height of the density relative to row spacing
    justification = -0.1,  # shifts density up so it sits above the points
    .width = 0,            # suppresses the built-in interval/point estimate marks
    point_colour = NA, 
    alpha = 0.75
  ) +
  # Jittered raw points ("rain") below the density
  geom_jitter(
    height = 0.1,          # vertical jitter only -- keeps points near their row
    width = 0,
    size = 0.95,
    alpha = 0.85
  ) +
  scale_colour_manual(values = c(
    "1" = "#5B8FA8",  # rose pink
    "2" = "#af5d63",  # lavender purple  
    "3" = "#FFCC33"   # slate blue
  ))+
  scale_fill_manual(values = c(
    "1" = "#5B8FA8",  # rose pink
    "2" = "#af5d63",  # lavender purple  
    "3" = "#FFCC33"   # slate blue
  ))+
  labs(x = expression(beta~"Winter Needleleaf forest (LC1)"),
       y = "Behavioural Cluster",
       tag = "J") +
  theme_bw() +
  theme(
    legend.position  = "none",
    panel.grid.minor = element_blank(),
    axis.title       = element_text(size = 14, colour = "#585858"),
    plot.tag     = element_text(size = 14, face = "bold")
  )

print(p_lc1_w)
png("Clustering_Output/Winter_lc1.png",
    width  = 8.250000,     # match dev.size() output
    height = 4.756944,
    units  = "in",
    res    = 300,
    bg     = "white")

print(p_lc1_w)

dev.off()


## WETLANDS: 
p_lc14_w <- ggplot(merged, aes(x = landCover114_wint, 
                               y = Cluster_scaled,
                               fill = Cluster_scaled,
                               colour = Cluster_scaled)) +
  # Half-density "cloud" on top
  stat_halfeye(
    adjust = 1,            # bandwidth multiplier -- increase for smoother density
    width = 0.3,           # height of the density relative to row spacing
    justification = -0.1,  # shifts density up so it sits above the points
    .width = 0,            # suppresses the built-in interval/point estimate marks
    point_colour = NA, 
    alpha = 0.75
  ) +
  # Jittered raw points ("rain") below the density
  geom_jitter(
    height = 0.1,          # vertical jitter only -- keeps points near their row
    width = 0,
    size = 0.95,
    alpha = 0.85
  ) +
  scale_colour_manual(values = c(
    "1" = "#5B8FA8",  # rose pink
    "2" = "#af5d63",  # lavender purple  
    "3" = "#FFCC33"   # slate blue
  ))+
  scale_fill_manual(values = c(
    "1" = "#5B8FA8",  # rose pink
    "2" = "#af5d63",  # lavender purple  
    "3" = "#FFCC33"   # slate blue
  ))+
  labs(x = expression(beta~"Winter Wetland (LC14)"),
       y = "Behavioural Cluster",
       tag = "E") +
  theme_bw() +
  theme(
    legend.position  = "none",
    panel.grid.minor = element_blank(),
    axis.title       = element_text(size = 14, colour = "#585858"),
    plot.tag     = element_text(size = 14, face = "bold")
  )

print(p_lc14_w)
png("Clustering_Output/Winter_lc14.png",
    width  = 8.250000,     # match dev.size() output
    height = 4.756944,
    units  = "in",
    res    = 300,
    bg     = "white")

print(p_lc14_w)

dev.off()

## canopy 
p_cancov_w <- ggplot(merged, aes(x = canopyCover_wint, 
                                y = Cluster_scaled,
                                fill = Cluster_scaled,
                                colour = Cluster_scaled)) +
  # Half-density "cloud" on top
  stat_halfeye(
    adjust = 1,            # bandwidth multiplier -- increase for smoother density
    width = 0.3,           # height of the density relative to row spacing
    justification = -0.1,  # shifts density up so it sits above the points
    .width = 0,            # suppresses the built-in interval/point estimate marks
    point_colour = NA, 
    alpha = 0.75
  ) +
  # Jittered raw points ("rain") below the density
  geom_jitter(
    height = 0.1,          # vertical jitter only -- keeps points near their row
    width = 0,
    size = 0.95,
    alpha = 0.85
  ) +
  scale_colour_manual(values = c(
    "1" = "#5B8FA8",  # rose pink
    "2" = "#af5d63",  # lavender purple  
    "3" = "#FFCC33"   # slate blue
  ))+
  scale_fill_manual(values = c(
    "1" = "#5B8FA8",  # rose pink
    "2" = "#af5d63",  # lavender purple  
    "3" = "#FFCC33"   # slate blue
  ))+
  labs(x = expression(beta~"Winter Canopy Cover (%)"),
       y = "Behavioural Cluster",
       tag = "I") +
  theme_bw() +
  theme(
    legend.position  = "none",
    panel.grid.minor = element_blank(),
    axis.title       = element_text(size = 14, colour = "#585858"),
    plot.tag     = element_text(size = 14, face = "bold")
  )

print(p_cancov_w)
png("Clustering_Output/Winter_Canopy.png",
    width  = 8.250000,     # match dev.size() output
    height = 4.756944,
    units  = "in",
    res    = 300,
    bg     = "white")

print(p_cancov_w)

dev.off()

## GRASSLANDS 
p_lc16_w <- ggplot(merged, aes(x = landCover16_wint, 
                               y = Cluster_scaled,
                               fill = Cluster_scaled,
                               colour = Cluster_scaled)) +
  # Half-density "cloud" on top
  stat_halfeye(
    adjust = 1,            # bandwidth multiplier -- increase for smoother density
    width = 0.3,           # height of the density relative to row spacing
    justification = -0.1,  # shifts density up so it sits above the points
    .width = 0,            # suppresses the built-in interval/point estimate marks
    point_colour = NA, 
    alpha = 0.75
  ) +
  # Jittered raw points ("rain") below the density
  geom_jitter(
    height = 0.1,          # vertical jitter only -- keeps points near their row
    width = 0,
    size = 0.95,
    alpha = 0.85
  ) +
  scale_colour_manual(values = c(
    "1" = "#5B8FA8",  # rose pink
    "2" = "#af5d63",  # lavender purple  
    "3" = "#FFCC33"   # slate blue
  ))+
  scale_fill_manual(values = c(
    "1" = "#5B8FA8",  # rose pink
    "2" = "#af5d63",  # lavender purple  
    "3" = "#FFCC33"   # slate blue
  ))+
  labs(x = expression(beta~"Winter Mixed Forest (LC6)"),
       y = "Behavioural Cluster",
       tag = "F") +
  theme_bw() +
  theme(
    legend.position  = "none",
    panel.grid.minor = element_blank(),
    axis.title       = element_text(size = 14, colour = "#585858"),
    plot.tag     = element_text(size = 14, face = "bold")
  )

print(p_lc16_w)
png("Clustering_Output/Winter_lc16.png",
    width  = 8.250000,     # match dev.size() output
    height = 4.756944,
    units  = "in",
    res    = 300,
    bg     = "white")

print(p_lc16_w)

dev.off()

####################

# ------------------------------------
## create mean table for cluster properties : Table 3: 
# ------------------------------------------

# Pull the top 10 variables by MDA
top10_vars <- var_importance_df %>%
  arrange(desc(MDA)) %>%
  pull(Variable)

print(top10_vars)

# Compute mean and 95% CI per cluster for each of these variables
table3_updated <- merged %>%
  select(Cluster_scaled, all_of(top10_vars)) %>%
  pivot_longer(-Cluster_scaled, names_to = "Variable", values_to = "Beta") %>%
  group_by(Variable, Cluster_scaled) %>%
  summarise(
    Mean = mean(Beta, na.rm = TRUE),
    SD   = sd(Beta, na.rm = TRUE),
    n    = n(),
    SE   = SD / sqrt(n),
    CI_lower = Mean - 1.96 * SE,
    CI_upper = Mean + 1.96 * SE,
    .groups = "drop"
  ) %>%
  mutate(across(c(Mean, CI_lower, CI_upper), ~round(.x, 3)))

# Reshape wide, matching your original table layout (k=1, k=2, k=3 side by side)
table3_wide <- table3_updated %>%
  select(Variable, Cluster_scaled, Mean, CI_lower, CI_upper) %>%
  pivot_wider(
    names_from = Cluster_scaled,
    values_from = c(Mean, CI_lower, CI_upper),
    names_glue = "{.value}_k{Cluster_scaled}"
  )

# Order rows to match the variable importance ranking
table3_wide <- table3_wide %>%
  mutate(Variable = factor(Variable, levels = top10_vars)) %>%
  arrange(Variable)

print(table3_wide)
write.csv(table3_wide, "Clustering_Output/Table3_updated.csv", row.names = FALSE)

# ========================================================
## plot distribution of BLUPs for supporting information: 
# ========================================================

## -- Helper: formal variable labels (reuse your earlier lookup) --
base_labels <- c(
  TRI          = "Terrain Ruggedness Index",
  elevation    = "Elevation",
  eastness     = "Aspect (Eastness)",
  northness    = "Aspect (Northness)",
  slope        = "Slope",
  canopyCover  = "Canopy Cover (%)",
  SWE          = "Snow-depth Water Equivalent",
  ShoreDist    = "Distance to Shorelines",
  LinearDist   = "Distance to Linear Features",
  SatSoilDist  = "Distance to Saturated Soils",
  landCover11  = "Needleleaf Forest (LC1)",
  landCover16  = "Mixed Forest (LC6)",
  landCover18  = "Shrubland (LC8)",
  landCover110 = "Grassland (LC10)",
  landCover114 = "Wetland (LC14)",
  landCover116 = "Barren Lands (LC16)"
)

## -- Function: build a distribution figure for one season --
plot_season_distributions <- function(df, suffix, season_label, tag) {
  
  # Select only columns ending in this season's suffix
  season_cols <- names(df)[str_detect(names(df), paste0("_", suffix, "$"))]
  
  season_long <- df %>%
    select(WLH_ID, all_of(season_cols)) %>%
    pivot_longer(-WLH_ID, names_to = "column", values_to = "BLUP") %>%
    mutate(
      base_var = str_remove(column, paste0("_", suffix, "$")),
      Formal_Label = ifelse(base_var %in% names(base_labels),
                            base_labels[base_var], base_var)
    )
  
  p <- ggplot(season_long, aes(x = BLUP)) +
    geom_density(fill = "#5B8FA8", alpha = 0.5, colour = "#5B8FA8") +
    geom_rug(alpha = 0.3, linewidth = 0.2) +
    facet_wrap(~ Formal_Label, scales = "free", ncol = 3) +
    labs(x = "Individual-level selection coefficient (BLUP)",
         y = "Density") +
    theme_bw() +
    theme(
      legend.position  = "none",
      panel.grid.minor = element_blank(),
      axis.title       = element_text(size = 14, colour = "#585858"),
      plot.tag         = element_text(size = 14, face = "bold"),
      strip.text       = element_text(size = 10)
    )
  
  return(p)
}

## -- Build one figure per season --
p_calf <- plot_season_distributions(df, "calf", "Calving")
p_sum  <- plot_season_distributions(df, "sum",  "Summer")
p_rut  <- plot_season_distributions(df, "rut",  "Rutting")
p_wint <- plot_season_distributions(df, "wint", "Winter")

print(p_calf)
print(p_sum)
print(p_rut)
print(p_wint)

png("Manuscript_Figures/FigureS2.7_calving.png",
    width  = 11.739583,     # match dev.size() output
    height = 8.333333,
    units  = "in",
    res    = 300,
    bg     = "white")

print(p_calf)

dev.off()

png("Manuscript_Figures/FigureS2.8_summer.png",
    width  = 11.739583,     # match dev.size() output
    height = 8.333333,
    units  = "in",
    res    = 300,
    bg     = "white")

print(p_sum)

dev.off()

png("Manuscript_Figures/FigureS2.9_rut.png",
    width  = 11.739583,     # match dev.size() output
    height = 8.333333,
    units  = "in",
    res    = 300,
    bg     = "white")

print(p_rut)

dev.off()

png("Manuscript_Figures/FigureS2.10_winter.png",
    width  = 11.739583,     # match dev.size() output
    height = 8.333333,
    units  = "in",
    res    = 300,
    bg     = "white")

print(p_wint)

dev.off()


# ===========================================================================
## making the RSF outputs accessible to understand (i.e., actual values)
## we are going to identify the actual values of environmental variables given the scaling and the identified BLUPS 
## this is done throguh back transforming the BLUPs based on the RAW values we obtained. 
## covariates are z-scored, beta is the change in log-RSS per 1 SD. Dividing by the SD gives us 
## the per-degree, and exponentiating gives the relative selection strength
# ===========================================================================

## this data should have the BLUPs and individual cluster assignment in Cluster_scaled

str(df)

## ==============================================================
## STEP 1: Read in the three files from the backtransform script
## ==============================================================

scaling_ref  <- read.csv("Clustering_Output/scaling_reference_all_seasons.csv")
distrib_all  <- read.csv("Clustering_Output/used_available_OVERALL_all_seasons.csv")
distrib_clust <- read.csv("Clustering_Output/used_available_BY_CLUSTER_all_seasons.csv")

## Standardise season labels to match your df's column suffixes
## (calf, sum, rut, wint)
season_suffix_map <- c(CALVING = "calf", SUMMER = "sum", RUT = "rut", WINTER = "wint")

scaling_ref$suffix   <- season_suffix_map[scaling_ref$Season]
distrib_clust$suffix <- season_suffix_map[distrib_clust$Season]

## ==============================================================
## STEP 2: Compute mean BLUP (β) per cluster/season/variable
## directly from df, so this ties back to your actual model output
## ==============================================================

blup_cols <- setdiff(names(df), c("WLH_ID", "Cluster_scaled", "Long", "Lat", "Population"))

blup_long <- df %>%
  select(WLH_ID, Cluster = Cluster_scaled, all_of(blup_cols)) %>%
  pivot_longer(-c(WLH_ID, Cluster), names_to = "column", values_to = "beta") %>%
  ## split "slope_calf" into Variable = "slope", suffix = "calf"
  mutate(
    suffix   = sub(".*_", "", column),
    Variable = sub("_[^_]+$", "", column)
  ) %>%
  group_by(Cluster, suffix, Variable) %>%
  summarise(Mean_beta = mean(beta, na.rm = TRUE), n_ind = n(), .groups = "drop")

## ==============================================================
## STEP 3: Join mean BLUPs to the scaling reference (Mean/SD used
## to standardise each variable) so betas can be back-transformed
## ==============================================================

backtransform_table <- blup_long %>%
  left_join(
    scaling_ref %>% select(suffix, Variable, Mean_used_for_scaling, SD_used_for_scaling),
    by = c("suffix", "Variable")
  ) %>%
  filter(!is.na(SD_used_for_scaling)) %>%   # drops land cover rows -- no continuous SD to back-transform
  mutate(
    ## Relative selection change per 1 raw unit (e.g., per 1 degree of slope)
    beta_per_unit = Mean_beta / SD_used_for_scaling,
    ## Relative selection change per 10 raw units (e.g., per 10 degrees)
    pct_change_per_10units = (exp(beta_per_unit * 10) - 1) * 100
  )

print(backtransform_table, n = Inf)
write.csv(backtransform_table, "Clustering_Output/backtransformed_beta_by_cluster.csv", row.names = FALSE)


## ==============================================================
## STEP 4: Join in used vs. available raw distributions by cluster
## (this is what lets you report the actual degrees/meters occupied,
## and check where used values stop relative to available)
## ==============================================================

used_avail_wide <- distrib_clust %>%
  select(suffix, Variable, Cluster, Group, Mean, Q97.5, Max) %>%
  pivot_wider(names_from = Group, values_from = c(Mean, Q97.5, Max))

final_table <- backtransform_table %>%
  left_join(used_avail_wide, by = c("suffix", "Variable", "Cluster")) %>%
  select(
    Season = suffix, Variable, Cluster, n_ind, Mean_beta,
    SD_used_for_scaling, beta_per_unit, pct_change_per_10units,
    Used_Mean = Mean_Used, Used_Q97.5 = `Q97.5_Used`, Used_Max = Max_Used,
    Available_Mean = Mean_Available, Available_Q97.5 = `Q97.5_Available`, Available_Max = Max_Available
  ) %>%
  arrange(Season, Variable, Cluster)

print(final_table, n = Inf)


## custum rounding: 
format_sig <- function(x) {
  sapply(x, function(val) {
    if (is.na(val)) return(NA_character_)
    if (abs(val) >= 100) {
      formatC(val, format = "f", digits = 1)
    } else {
      formatC(signif(val, 3), format = "fg", flag = "#")
    }
  })
}

final_table_formatted <- final_table %>%
  mutate(across(
    where(is.numeric),
    ~ format_sig(.x)
  ))

print(final_table_formatted, n = Inf)

write.csv(final_table_formatted, "Clustering_Output/Table_backtransformed_selection_by_cluster.csv", row.names = FALSE)

## do this in wide format keeping only what is needed: 

## Full season names for display (adjust if you prefer keeping calf/sum/rut/wint)
season_labels <- c(calf = "Calving", sum = "Summer", rut = "Rut", wint = "Winter")

table_wide <- final_table_formatted %>%
  select(
    Season, Variable, Cluster,
    pct_change_per_10units,
    Used_Mean, Used_Q97.5, Used_Max,
    Available_Mean, Available_Q97.5, Available_Max
  ) %>%
  mutate(Season = season_labels[Season]) %>%   ## <-- THIS LINE WAS MISSING
  pivot_wider(
    names_from = Cluster,
    values_from = c(pct_change_per_10units, Used_Mean, Used_Q97.5, Used_Max,
                    Available_Mean, Available_Q97.5, Available_Max),
    names_glue = "{.value}_C{Cluster}"
  ) %>%
  mutate(Season = factor(Season, levels = c("Calving", "Summer", "Rut", "Winter"))) %>%
  arrange(Season, Variable)

print(table_wide, n = Inf)

write.csv(table_wide, "Clustering_Output/Table_by_cluster_wide.csv", row.names = FALSE)

table_wide_cluster_major <- table_wide %>%
  select(
    Season, Variable,
    ends_with("_C1.000"),
    ends_with("_C2.000"),
    ends_with("_C3.000")
  )

print(table_wide_cluster_major, n = Inf)
write.csv(table_wide_cluster_major, "Clustering_Output/Table_cluster_major_wide.csv", row.names = FALSE)

distrib_clust <- read.csv("Clustering_Output/used_available_BY_CLUSTER_all_seasons.csv")

distrib_clust <- distrib_clust %>%
  mutate(SEM = SD / sqrt(n))

used_avail_wide <- distrib_clust %>%
  select(Season, Variable, Cluster, Group, Mean, SEM, Q97.5, Max) %>%
  pivot_wider(names_from = Group, values_from = c(Mean, SEM, Q97.5, Max))


print(used_avail_wide)
write.csv(used_avail_wide,file="clustering_Output_Used_Avail_Mean-SEM.csv",
          row.names=FALSE)

## ================================================================
## PCA visualization
## ================================================================

pca_res <- prcomp(cluster_data_scaled)
pca_df <- as.data.frame(pca_res$x[, 1:2])

# Pull cluster assignment from mc_scaled directly (matching row order of
# cluster_data_scaled, which is what prcomp was run on)
pca_df$Cluster <- factor(mc_scaled$classification)

# Sanity check: same length as pca_df
cat("PCA rows:", nrow(pca_df), " | Cluster assignments:", length(mc_scaled$classification), "\n")
merged <- merged %>%
  left_join(cluster_scaled_df %>% select(WLH_ID, Cluster_scaled), by = "WLH_ID")

# Then, if needed elsewhere:
pca_df$Cluster <- factor(merged$Cluster_scaled)


var_explained <- summary(pca_res)$importance[2, 1:2] * 100


# Identify the outliers explicitly rather than just eyeballing them --
# these are the two points with PC2 > 10, clearly separated from the rest
outliers <- pca_df %>% filter(PC2 < -10)
print(outliers)  # confirm which WLH_IDs these are before dropping

# If you added WLH_ID to pca_df already, this will show you who they are.
# If not, add it first so you know which individuals youre excluding:
pca_df$WLH_ID <- merged$WLH_ID  # only if row order still matches merged exactly
outliers <- pca_df %>% filter(PC2 < -10)
print(outliers$WLH_ID)

# Remove them for a re-scaled plot
pca_df_trimmed <- pca_df %>% filter(PC2 >= -10)

p_pca_trimmed <- ggplot(pca_df_trimmed, aes(x = PC1, y = PC2, colour = Cluster)) +
  geom_point(size = 2, alpha = 0.8) +
  labs(title = "PCA of Individual Habitat Selection Coefficients (outliers removed)",
       x = sprintf("PC1 (%.1f%%)", var_explained[1]),
       y = sprintf("PC2 (%.1f%%)", var_explained[2])) +
  theme_bw()

print(p_pca_trimmed)


## =======================================================
## CREATING PCA BIPLOT
## =======================================================

library(ggrepel)
## --- Loadings (arrows) ------
loadings<- as.data.frame(pca_res$rotation[,1:2])
loadings$Variable <- rownames(loadings)

## Scale factor to make arrows visible relative to point spread
## (loadings are usually tiny relative to PC score ranges -- this is
## the standard biplot scaling trick)
arrow_scale <- 18   # adjust up/down until arrows are visually proportionate
loadings$PC1_scaled <- loadings$PC1 * arrow_scale
loadings$PC2_scaled <- loadings$PC2 * arrow_scale

## -- OPTIONAL: only show a subset of variables (the plot above only
## labels ~13 of your 45 total variables -- otherwise arrows become
## unreadable clutter). Pick the ones with the largest loading magnitude.
loadings$magnitude <- sqrt(loadings$PC1^2 + loadings$PC2^2)

# A common rule of thumb: show variables whose loading magnitude on
# EITHER PC exceeds what you'd expect from random/uniform contribution
# across all variables (i.e., 1/sqrt(number of variables))
n_vars <- ncol(cluster_data_scaled)  # 45 in your case
threshold <- 1 / sqrt(n_vars)

cat("Magnitude threshold:", round(threshold, 3), "\n")

top_loadings <- loadings %>% 
  filter(magnitude > threshold)
cat("Number of variables exceeding threshold:", nrow(top_loadings), "\n")


## stricter threshold 
top_loadings <- loadings %>%
  arrange(desc(magnitude)) %>%
  slice_head(n = round(0.40 * n_vars))

print(top_loadings %>% select(Variable, magnitude))
cat("Number of variables exceeding stricter threshold:", nrow(top_loadings), "\n")


## -- Build the plot --
p_biplot <- ggplot(pca_df_trimmed, aes(x = PC1, y = PC2, colour = Cluster)) +
  geom_point(size = 2, alpha = 0.75) +
  stat_ellipse(aes(group = Cluster, fill= Cluster), geom = "polygon",
               type = "norm", level = 0.68, linewidth = 0.6,
               alpha=0.05) +
  geom_segment(data = top_loadings,
               aes(x = 0, y = 0, xend = PC1_scaled, yend = PC2_scaled),
               inherit.aes = FALSE,
               arrow = arrow(length = unit(0.3, "cm")),
               colour = "black", linewidth = 0.85) +
  # geom_text_repel(data = top_loadings,
  #                 aes(x = PC1_scaled, y = PC2_scaled, label = Variable),
  #                 inherit.aes = FALSE,
  #                 size = 3, colour = "black", max.overlaps = 20) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
  scale_colour_manual(values = c(
    "1" = "#5B8FA8",  # rose pink
    "2" = "#af5d63",  # lavender purple  
    "3" = "#FFCC33"   # slate blue
  ))+
  scale_fill_manual(values = c(
    "1" = "#5B8FA8",  # rose pink
    "2" = "#af5d63",  # lavender purple  
    "3" = "#FFCC33"   # slate blue
  ))+
labs(x = sprintf("PC1 (%.1f%%)", var_explained[1]),
       y = sprintf("PC2 (%.1f%%)", var_explained[2]),
       colour = "Cluster") +
  theme_bw() +
  theme(
    legend.position  = "right",
    panel.grid.minor = element_blank(),
    axis.title       = element_text(size = 14, colour = "#585858"),
    legend.text      = element_text(size = 14),
    legend.title     = element_text(size = 14, face = "bold")
  )

print(p_biplot)

## save this plot: 
png("Clustering_Output/KMB_RSF_PCA_nolabels.png",
    width  = 9.590278,     # match dev.size() output
    height = 4.750000,
    units  = "in",
    res    = 300,
    bg     = "white")

print(p_biplot)

dev.off()




str(merged) ## from above 
str(cluster_scaled_df)

clust.dat<-merge(merged,cluster_scaled_df, by="WLH_ID")
str(clust.dat)

## build supplementary table for full loadings: 

## Full loadings table -- ALL variables, not just top_loadings subset
full_loadings_table <- loadings %>%
  select(Variable, PC1, PC2, magnitude) %>%
  arrange(desc(magnitude))

## Round for presentation
full_loadings_table <- full_loadings_table %>%
  mutate(
    PC1 = round(PC1, 3),
    PC2 = round(PC2, 3),
    magnitude = round(magnitude, 3)
  )

## Optional: flag which variables were displayed as arrows in the main figure
full_loadings_table <- full_loadings_table %>%
  mutate(Shown_in_Figure_3 = Variable %in% top_loadings$Variable)

full_loadings_table %>%
  as_tibble() %>%
  print(n = Inf)

## separate our the seasons to make this prettier: 
full_loadings_table <- full_loadings_table %>%
  mutate(
    Season   = str_extract(Variable, "(?<=_)[^_]+$"),   # everything after the LAST underscore
    Variable_base = str_remove(Variable, "_[^_]+$")      # everything before that
  ) %>%
  select(Variable_base, Season, PC1, PC2, magnitude, Shown_in_Figure_3)

full_loadings_table %>%
  as_tibble() %>%
  print(n = Inf)

write.csv(full_loadings_table, 
          "Clustering_Output/Table_S_PCA_loadings_all_variables.csv", 
          row.names = FALSE)

##############################################################
## RECURSIVE SUB-CLUSTERING USING K-MEANS + GAP STATISTIC
##############################################################
##############################################################
## RECURSIVE SUB-CLUSTERING (k-means + gap statistic)
## Using clust.dat (raw BLUPs) as the source data
##############################################################

library(cluster)   # for clusGap()


## -- Step 1: Scale the BLUP data --
vars_to_keep_current <- setdiff(names(clust.dat), c("WLH_ID", "Cluster"))

cluster_data <- clust.dat %>% select(all_of(vars_to_keep_current))
cluster_data_scaled <- scale(cluster_data)
rownames(cluster_data_scaled) <- clust.dat$WLH_ID

# Confirm scaling worked and alignment is correct
cat("Rows match:", nrow(cluster_data_scaled) == nrow(clust.dat), "\n")
cat("IDs aligned:", identical(rownames(cluster_data_scaled), clust.dat$WLH_ID), "\n")
cat("Mean ~0, SD ~1 check (first 3 vars):\n")
print(round(colMeans(cluster_data_scaled)[1:3], 3))
print(round(apply(cluster_data_scaled, 2, sd)[1:3], 3))

## -- Step 2: Recursive sub-clustering function --
recursive_subcluster <- function(data_subset, ids, label_prefix, min_size = 5) {
  
  n <- nrow(data_subset)
  if (n < min_size * 2) {
    return(list(assignment = setNames(rep(label_prefix, n), ids)))
  }
  
  k_max <- min(15, n - 1)
  if (k_max < 2) {
    return(list(assignment = setNames(rep(label_prefix, n), ids)))
  }
  
  gap_sub <- tryCatch(
    clusGap(data_subset, FUN = kmeans, nstart = 25, K.max = k_max, B = 100, iter.max = 50),
    error = function(e) NULL
  )
  
  if (is.null(gap_sub)) {
    return(list(assignment = setNames(rep(label_prefix, n), ids)))
  }
  
  sub_k <- maxSE(gap_sub$Tab[, "gap"], gap_sub$Tab[, "SE.sim"])
  
  if (sub_k == 1) {
    return(list(assignment = setNames(rep(label_prefix, n), ids)))
  }
  
  km_sub <- kmeans(data_subset, centers = sub_k, nstart = 25, iter.max = 50)
  sub_labels <- km_sub$cluster
  
  sub_sizes <- table(sub_labels)
  tiny_clusters <- as.integer(names(sub_sizes)[sub_sizes <= 2])
  
  if (length(tiny_clusters) > 0) {
    outlier_idx <- sub_labels %in% tiny_clusters
    data_no_outliers <- data_subset[!outlier_idx, , drop = FALSE]
    ids_no_outliers  <- ids[!outlier_idx]
    outlier_ids      <- ids[outlier_idx]
    
    if (nrow(data_no_outliers) >= min_size * 2) {
      gap_sub2 <- tryCatch(
        clusGap(data_no_outliers, FUN = kmeans, nstart = 25,
                K.max = min(15, nrow(data_no_outliers) - 1), B = 100, iter.max = 50),
        error = function(e) NULL
      )
      sub_k2 <- if (!is.null(gap_sub2)) maxSE(gap_sub2$Tab[, "gap"], gap_sub2$Tab[, "SE.sim"]) else 1
    } else {
      sub_k2 <- 1
    }
    
    if (sub_k2 == 1) {
      result <- setNames(rep(label_prefix, nrow(data_no_outliers)), ids_no_outliers)
    } else {
      km_sub2 <- kmeans(data_no_outliers, centers = sub_k2, nstart = 25, iter.max = 50)
      result <- setNames(paste0(label_prefix, "_", km_sub2$cluster), ids_no_outliers)
    }
    
    outlier_result <- setNames(rep(paste0(label_prefix, "_outlier"), length(outlier_ids)),
                               outlier_ids)
    sub_labels_final <- c(result, outlier_result)
    
  } else {
    sub_labels_final <- setNames(paste0(label_prefix, "_", sub_labels), ids)
  }
  
  final_assignment <- character(0)
  for (lbl in unique(sub_labels_final)) {
    if (grepl("_outlier$", lbl)) {
      final_assignment <- c(final_assignment, sub_labels_final[sub_labels_final == lbl])
      next
    }
    member_ids <- names(sub_labels_final)[sub_labels_final == lbl]
    if (length(member_ids) < min_size) {
      final_assignment <- c(final_assignment, setNames(rep(lbl, length(member_ids)), member_ids))
    } else {
      sub_data <- data_subset[ids %in% member_ids, , drop = FALSE]
      rec <- recursive_subcluster(sub_data, member_ids, lbl, min_size)
      final_assignment <- c(final_assignment, rec$assignment)
    }
  }
  
  list(assignment = final_assignment)
}

## -- Step 3: Run the recursive sub-clustering on each primary cluster --
set.seed(123)
all_subcluster_labels <- character(0)

for (cl in unique(clust.dat$Cluster)) {
  idx <- clust.dat$Cluster == cl
  sub_data <- cluster_data_scaled[idx, , drop = FALSE]
  sub_ids  <- clust.dat$WLH_ID[idx]
  
  rec_result <- recursive_subcluster(sub_data, sub_ids, label_prefix = paste0("C", cl))
  all_subcluster_labels <- c(all_subcluster_labels, rec_result$assignment)
}

## -- Step 4: Attach results back to clust.dat --
clust.dat$SubCluster <- all_subcluster_labels[clust.dat$WLH_ID]

cat("\nSub-cluster sizes:\n")
print(table(clust.dat$SubCluster))

str(clust.dat)



## -----------------------------------------------------------------------
## UNROOTED DENDOGRAM OF HIERARCHICAL SUB-CLUSTERING
## --------------------------------------------------------------------------------

library(dplyr)

## -- Step 1: Build locations and population lookups  --
locations <- read.csv("Hughes_KMB_RSF_MEM_Rut_Locations.csv")
locs <- read.csv("Clustering_Output/Missing_Rut_Locs_2026.csv")
locations_complete <- bind_rows(locations, locs)
locations_complete_unique <- locations_complete %>%
  distinct(WLH_ID, .keep_all = TRUE)

# Confirm it's clean
locations_complete_unique %>% count(WLH_ID) %>% filter(n > 1)  # should be empty
cat("Rows before dedup:", nrow(locations_complete), "\n")
cat("Rows after dedup:", nrow(locations_complete_unique), "\n")

pops <- read.csv("Clustering_Output/Hughes_2026_Cluster_Revisions_Sample_List.csv")

corrections <- tribble(
  ~WLH_ID,      ~Population_corrected,
  "17-10477",   "Gataga",
  "17-10522",   "Columbia North",
  "17-10736",   "Narraway",
  "17-10748",   "Rainbows",
  "17-10785",   "Charlotte Alplands",
  "19-1776",    "Chinchaga",
  "20-1401",    "Rainbows",
  "21-2140",    "Horseranch",
  "21-2152",    "Horseranch",
  "21-2156",    "Horseranch",
  "21-2160",    "Horseranch"
)

pops_resolved <- pops %>%
  distinct(WLH_ID, Population) %>%
  left_join(corrections, by = "WLH_ID") %>%
  mutate(Population = coalesce(Population_corrected, Population)) %>%
  select(-Population_corrected) %>%
  distinct(WLH_ID, Population)

# Confirm no duplicates before joining
stopifnot(nrow(pops_resolved %>% count(WLH_ID) %>% filter(n > 1)) == 0)

## -- Step 2: Build dat_pop, starting from clust.dat (your k-means source of truth) --
## This attaches Population and Long/Lat onto your 825-individual,
## k-means-clustered dataset, WITHOUT re-inflating row counts,
## since clust.dat drives the join (left table).

dat_pop <- clust.dat %>%
  select(WLH_ID, Cluster, SubCluster) %>%
  left_join(pops_resolved, by = "WLH_ID") %>%
  left_join(locations_complete_unique, by = "WLH_ID")

cat("Rows in dat_pop:", nrow(dat_pop), "\n")  # should now be exactly 825
cat("Individuals missing Population:", sum(is.na(dat_pop$Population)), "\n")
cat("Individuals missing Long/Lat:", sum(is.na(dat_pop$Long)), "\n")


## -- Step 3: Rebuild the scaled matrix from clust.dat for the dendrogram's tree layout --
vars_to_keep_current <- setdiff(names(clust.dat), c("WLH_ID", "Cluster", "SubCluster"))
cluster_data_scaled <- scale(clust.dat %>% select(all_of(vars_to_keep_current)))
rownames(cluster_data_scaled) <- clust.dat$WLH_ID

# Confirm alignment between cluster_data_scaled and dat_pop
identical(rownames(cluster_data_scaled), dat_pop$WLH_ID)

##############################################################
## CREATE UNROOTED CIRCULAR DENDROGRAM
##############################################################



create_custom_palette_dendrogram <- function(scaled_data, dat_pop, 
                                             filename = "custom_palette_dendrogram") {
  library(ape)
  library(RColorBrewer)
  library(colorspace)
  
  library(fastDummies)  # for one-hot encoding cluster membership
  
  ## -- Build an augmented distance matrix that forces cluster separation --
  
  # 1. One-hot encode Cluster (creates Cluster_1, Cluster_2, Cluster_3 columns of 0/1)
  cluster_dummies <- dummy_cols(data.frame(Cluster = dat_pop$Cluster), 
                                select_columns = "Cluster",
                                remove_selected_columns = TRUE)
  
  # 2. Scale the dummy columns UP heavily so cluster membership dominates
  #    the distance calculation (adjust weight higher/lower as needed --
  #    the goal is for between-cluster distance to swamp within-cluster
  #    distance from the real variables)
  cluster_weight <- 15  
  cluster_dummies_weighted <- cluster_dummies * cluster_weight
  
  # 3. Combine the real scaled variables with the weighted cluster dummies
  combined_data <- cbind(scaled_data, cluster_dummies_weighted)
  rownames(combined_data) <- rownames(scaled_data)
  
  # 4. Build the distance matrix and tree from THIS combined data instead
  dist_matrix <- dist(combined_data, method = "euclidean")
  hc <- hclust(dist_matrix, method = "ward.D2")
  phylo_tree <- as.phylo(hc)
  
  
  n_tips <- length(phylo_tree$tip.label)
  phylo_tree$edge.length <- rep(1, nrow(phylo_tree$edge))
  terminal_edges <- phylo_tree$edge[,2] <= n_tips
  phylo_tree$edge.length[terminal_edges] <- 3
  
  CentralMountain <- c("Quintette", "Kennedy Siding", "Narraway", "Scott", "Moberly")
  
  NorthernMountain <- c("Level Kawdy", "Burnt Pine", "Itcha-Ilgachuz", "Wolverine", "Finlay", 
                        "Frog", "Gataga", "Muskwa", "Pink Mountain", "Rabbit", "Graham", 
                        "Atlin", "Carcross", "Liard Plateau", "Little Rancheria", "Swan Lake", 
                        "Telkwa", "Tweedsmuir", "Horseranch", "Spatsizi", "Rainbows", 
                        "Level-Kawdy", "Charlotte Alplands", "Chase")
  
  SouthernMountain <- c("Barkerville", "Wells Gray North", "Columbia North", "South Selkirks",
                        "Central Selkirks", "Purcells South", "Hart Ranges", "North Cariboo", 
                        "Groundhog", "Wells Gray South", "Columbia South", "Narrow Lake", "Narrow Lake ")
  
  Boreal <- c("Parker", "Calendar", "Chinchaga", "Maxhamish", "Snake-Sahtaneh", "Westside Fort Nelson")
  
  spelling_map <- c(
    "Level Kawdy" = "Level Kawdy",
    "Level-Kawdy" = "Level Kawdy",
    "Narrow Lake" = "Narrow Lake",
    "Narrow Lake " = "Narrow Lake"
  )
  
  standardize_names <- function(name_list) {
    standardized <- name_list
    for (i in seq_along(standardized)) {
      if (standardized[i] %in% names(spelling_map)) {
        standardized[i] <- spelling_map[standardized[i]]
      }
    }
    return(unique(standardized))
  }
  
  CentralMountain_std <- standardize_names(CentralMountain)
  NorthernMountain_std <- standardize_names(NorthernMountain)
  SouthernMountain_std <- standardize_names(SouthernMountain)
  Boreal_std <- standardize_names(Boreal)
  
  population_palette <- list(
    "Parker" = "#0072B2", "Calendar" = "#56B4E9", "Chinchaga" = "#003D5C",
    "Maxhamish" = "#80C7EF", "Snake-Sahtaneh" = "#005C8A", "Westside Fort Nelson" = "#A6D8F7",
    
    "Quintette" = "#009E73", "Kennedy Siding" = "#00693E", "Narraway" = "#00BA38",
    "Scott" = "#96ED89", "Moberly" = "#45A247",
    
    "Barkerville" = "#F4C20D", "Wells Gray North" = "#E69F00", "Columbia North" = "#FFC658",
    "South Selkirks" = "#F39C12", "Central Selkirks" = "#FFD700", "Purcells South" = "#FFEC8B",
    "Hart Ranges" = "#D2B48C", "North Cariboo" = "#CD853F", "Groundhog" = "#B8860B",
    "Wells Gray South" = "#DAA520", "Columbia South" = "#F5DEB3", "Narrow Lake" = "#DEB887",
    
    "Itcha-Ilgachuz" = "#000000", "Level Kawdy" = "#E15759", "Burnt Pine" = "#CC79A7",
    "Wolverine" = "#D62728", "Finlay" = "#8B008B", "Frog" = "#FF69B4",
    "Gataga" = "#BA55D3", "Muskwa" = "#9932CC", "Pink Mountain" = "#FF00FF",
    "Rabbit" = "#C71585", "Graham" = "#FF1493", "Atlin" = "#DB7093",
    "Carcross" = "#FFB6C1", "Liard Plateau" = "#7D26CD", "Little Rancheria" = "#9400D3",
    "Swan Lake" = "#8A2BE2", "Telkwa" = "#9370DB", "Tweedsmuir" = "#EE82EE",
    "Horseranch" = "#DA70D6", "Spatsizi" = "#DDA0DD", "Rainbows" = "#D8BFD8",
    "Chase" = "#E6E6FA"
  )
  
  population_palette[["Level-Kawdy"]] <- population_palette[["Level Kawdy"]]
  population_palette[["Narrow Lake "]] <- population_palette[["Narrow Lake"]]
  
  all_population_colors <- unlist(population_palette)
  
  ordered_labels <- phylo_tree$tip.label
  ordered_pops <- dat_pop$Population[match(ordered_labels, dat_pop$WLH_ID)]
  
  cat("Tips with no matched population:", sum(is.na(ordered_pops)), "\n")
  
  tip_colors <- sapply(ordered_pops, function(pop) {
    if (!is.na(pop) && pop %in% names(all_population_colors)) {
      return(all_population_colors[pop])
    } else {
      return("#CCCCCC")
    }
  })
  
  ## -- Cluster ring colors --
  cluster_colors_map <- c("1" = "firebrick", "2" = "forestgreen", "3" = "steelblue")
  cluster_for_tips <- dat_pop$Cluster[match(ordered_labels, dat_pop$WLH_ID)]
  cluster_ring_colors <- cluster_colors_map[as.character(cluster_for_tips)]
  
  cat("Tips with no matched cluster:", sum(is.na(cluster_ring_colors)), "\n")
  
  du_groups <- list(
    "Boreal" = Boreal_std,
    "Central Mountain" = CentralMountain_std, 
    "Southern Mountain" = SouthernMountain_std, 
    "Northern Mountain" = NorthernMountain_std
  )
  
  title_size <- 1.0; item_size <- 0.8; point_size <- 1.5
  y_pos <- 0.95; x_title <- 0.05; x_item <- 0.10; x_col2 <- 0.55; item_gap <- 0.022
  
  draw_legend <- function() {
    y_pos <<- 0.95
    for (du_name in names(du_groups)) {
      pops <- du_groups[[du_name]]
      pops <- pops[pops %in% unique(dat_pop$Population)]
      if (length(pops) == 0) next
      
      text(x_title, y_pos, paste("---", du_name, "---"), font = 2, adj = 0, cex = title_size)
      y_pos <<- y_pos - 0.03
      
      if (du_name == "Northern Mountain") {
        half_point <- ceiling(length(pops) / 2)
        col1_pops <- pops[1:half_point]
        col2_pops <- pops[(half_point+1):length(pops)]
        
        col1_y <- y_pos
        for (pop in col1_pops) {
          pop_color <- if(pop %in% names(all_population_colors)) all_population_colors[pop] else "#CCCCCC"
          points(x_item, col1_y, pch = 19, col = pop_color, cex = point_size)
          text(x_item + 0.03, col1_y, pop, adj = 0, cex = item_size)
          col1_y <- col1_y - item_gap
        }
        
        col2_y <- y_pos
        for (pop in col2_pops) {
          pop_color <- if(pop %in% names(all_population_colors)) all_population_colors[pop] else "#CCCCCC"
          points(x_col2, col2_y, pch = 19, col = pop_color, cex = point_size)
          text(x_col2 + 0.03, col2_y, pop, adj = 0, cex = item_size)
          col2_y <- col2_y - item_gap
        }
        
        y_pos <<- min(col1_y, col2_y)
      } else {
        for (pop in pops) {
          pop_color <- if(pop %in% names(all_population_colors)) all_population_colors[pop] else "#CCCCCC"
          points(x_item, y_pos, pch = 19, col = pop_color, cex = point_size)
          text(x_item + 0.03, y_pos, pop, adj = 0, cex = item_size)
          y_pos <<- y_pos - item_gap
        }
      }
      y_pos <<- y_pos - 0.04
    }
  }
  
  ## ---- PDF ----
  pdf(paste0(filename, ".pdf"), width = 20, height = 16)
  layout(matrix(c(1, 2), nrow = 1, ncol = 2), widths = c(3, 1))
  par(mar = c(0, 0, 0, 0))
  plot(phylo_tree, type = "unrooted", show.tip.label = FALSE, edge.width = 0.5, cex = 2.5)
  tiplabels(pch = 19, col = tip_colors, cex = 1.75)
  par(mar = c(0, 0, 0, 0))
  plot(0, 0, type = "n", axes = FALSE, xlab = "", ylab = "", xlim = c(0, 1), ylim = c(0, 1))
  draw_legend()
  dev.off()
  
  ## ---- PNG ----
  png(paste0(filename, ".png"), width = 2400, height = 1920, res = 200)
  layout(matrix(c(1, 2), nrow = 1, ncol = 2), widths = c(3, 1))
  par(mar = c(0, 0, 0, 0))
  plot(phylo_tree, type = "unrooted", show.tip.label = FALSE, edge.width = 0.5, cex = 2.5)
  tiplabels(pch = 19, col = tip_colors, cex = 1.75)
  par(mar = c(0, 0, 0, 0))
  plot(0, 0, type = "n", axes = FALSE, xlab = "", ylab = "", xlim = c(0, 1), ylim = c(0, 1))
  draw_legend()
  dev.off()
  
  ## ---- TIFF ----
  tiff(paste0(filename, ".tiff"), width = 2400, height = 1920, compression = "lzw", res = 300)
  layout(matrix(c(1, 2), nrow = 1, ncol = 2), widths = c(3, 1))
  par(mar = c(0, 0, 0, 0))
  plot(phylo_tree, type = "unrooted", show.tip.label = FALSE, edge.width = 0.5, cex = 2.5)
  tiplabels(pch = 19, col = tip_colors, cex = 1.75)
  par(mar = c(0, 0, 0, 0))
  plot(0, 0, type = "n", axes = FALSE, xlab = "", ylab = "", xlim = c(0, 1), ylim = c(0, 1))
  draw_legend()
  dev.off()
  
  cat("Custom palette unrooted dendrogram created in PDF, PNG and TIFF formats:", filename, "\n")
  
  return(list(
    hc = hc, 
    phylo = phylo_tree, 
    ordered_pops = ordered_pops,
    population_colors = all_population_colors
  ))
}

##############################################################
## RUN IT
##############################################################

custom_result_updated <- create_custom_palette_dendrogram(
  scaled_data = cluster_data_scaled,
  dat_pop = dat_pop,
  filename = "caribou_custom_palette_dendrogram_KMEANS_UPDATED_v3"
)


#############################################################3
## build cluster membership tables 
#############################################################


table1 <- dat_pop %>%
  count(Population, Cluster) %>%
  group_by(Population) %>%
  mutate(N = sum(n), pct = round(100 * n / N, 1)) %>%
  ungroup() %>%
  select(Population, N, Cluster, pct) %>%
  pivot_wider(names_from = Cluster, values_from = pct, values_fill = 0, 
              names_prefix = "K_") %>%
  arrange(desc(N))

print(table1, n = Inf)

write.csv(table1, "Clustering_Output/Table_population_by_primary_cluster.csv", row.names = FALSE)

table2 <- dat_pop %>%
  count(Population, SubCluster) %>%
  group_by(Population) %>%
  mutate(N = sum(n), pct = round(100 * n / N, 1)) %>%
  ungroup() %>%
  select(Population, N, SubCluster, pct) %>%
  pivot_wider(names_from = SubCluster, values_from = pct, values_fill = 0) %>%
  arrange(desc(N))

print(table2, n = Inf)
write.csv(table2, "Clustering_Output/Table_population_by_subcluster.csv", row.names = FALSE)



## ================================================================
## STEP 6: Random Forest validation of cluster membership +
## variable importance (Mean Decrease Accuracy)
## ================================================================

rf_data <- merged %>%
  select(all_of(vars_to_keep), Cluster_scaled) %>%
  rename(Cluster = Cluster_scaled) %>% 
  mutate(Cluster = factor(Cluster))

names(merged)
str(rf_data)

## 10-fold CV to select mtry
mtry_range <- 1:length(vars_to_keep)
cv_results <- data.frame(mtry = integer(), oob_error = numeric())

set.seed(123)
folds <- sample(rep(1:10, length.out = nrow(rf_data)))

for (m in mtry_range) {
  fold_errors <- numeric(10)
  for (f in 1:10) {
    train <- rf_data[folds != f, ]
    test  <- rf_data[folds == f, ]
    rf_cv <- randomForest(Cluster ~ ., data = train, mtry = m, ntree = 500)
    pred  <- predict(rf_cv, newdata = test)
    fold_errors[f] <- mean(pred != test$Cluster)
  }
  cv_results <- rbind(cv_results, data.frame(mtry = m, oob_error = mean(fold_errors)))
}

best_mtry <- cv_results$mtry[which.min(cv_results$oob_error)]
cat(sprintf("\nOptimal mtry (10-fold CV): %d\n", best_mtry))

## Final RF model with optimal mtry
rf_final <- randomForest(Cluster ~ ., data = rf_data, mtry = best_mtry,
                         ntree = 1000, importance = TRUE)

print(rf_final)  # includes OOB estimate of error rate / confusion matrix

## Variable importance (Mean Decrease Accuracy)
var_importance <- importance(rf_final, type = 1)  # type=1 -> MDA
var_importance_df <- data.frame(
  Variable = rownames(var_importance),
  MDA = var_importance[, 1]
) %>% arrange(desc(MDA))

write.csv(var_importance_df, file.path(out_dir, "variable_importance_MDA.csv"), row.names = FALSE)



## plotting MDA: 
library(stringr)

# Build lookup for the base variable name -> formal name
base_labels <- c(
  TRI          = "Terrain Ruggedness Index",
  elevation    = "Elevation",
  eastness     = "Aspect (Eastness)",
  northness    = "Aspect (Northness)",
  slope        = "Slope",
  canopyCover  = "Canopy Cover (%)",
  SWE          = "Snow-depth Water Equivalent",
  ShoreDist    = "Distance to Shorelines",
  LinearDist   = "Distance to Linear Features",
  SatSoilDist  = "Distance to Saturated Soils",
  landCover11  = "Needleleaf Forest (LC1)",
  landCover16  = "Mixed Forest (LC6)",
  landCover18  = "Shrubland (LC8)",
  landCover110 = "Grassland (LC10)",
  landCover114 = "Wetland (LC14)",
  landCover116 = "Barren Lands (LC16)"
)

season_labels <- c(
  sum  = "Summer",
  wint = "Winter",
  rut  = "Rutting",
  calf = "Calving"
)


# Function to parse "variable_season" into a formal label
make_formal_label <- function(var_name) {
  parts <- str_split(var_name, "_(?=[^_]+$)", n = 2)[[1]]  # split on LAST underscore
  base <- parts[1]
  season <- parts[2]
  
  base_formal <- ifelse(base %in% names(base_labels), base_labels[base], base)
  season_formal <- ifelse(season %in% names(season_labels), season_labels[season], season)
  
  paste0(base_formal, " (", season_formal, ")")
}

var_importance_df$Formal_Label <- sapply(var_importance_df$Variable, make_formal_label)

# Confirm it worked as expected before plotting
print(var_importance_df %>% select(Variable, Formal_Label) %>% head(20))

p_importance <- ggplot(var_importance_df, 
                       aes(x = reorder(Formal_Label, MDA), y = MDA)) +
  geom_point(size = 2.5) +
  coord_flip() +
  labs(x = "Variable", y = "MDA") +
  theme_bw() +
  theme(
    legend.position  = "none",
    panel.grid.minor = element_blank(),
    axis.title       = element_text(size = 14, colour = "#585858"),
    axis.text.x      = element_text(size = 11.5),   # <- controls variable name labels
    axis.text.y      = element_text(size = 11),   # <- controls MDA value labels
    legend.text      = element_text(size = 14),
    legend.title     = element_text(size = 14, face = "bold")
  )

print(p_importance)

dev.size()

## save this plot: 
png("Manuscript_Figures/Figure3.png",
    width  = 11.923611,     # match dev.size() output
    height = 7.256944,
    units  = "in",
    res    = 300,
    bg     = "white")

print(p_importance)

dev.off()

cat("\n=== CLUSTERING PIPELINE COMPLETE ===\n")
cat("Outputs written to:", out_dir, "\n")










## --------------------------------------------------------------------
## MAPPING OF CLUSTER LOCATIONS 
## ---------------------------------------------------------------------

dat_pop<-dat_pop %>% 
  select(-c(id, X))
str(dat_pop)

library(sf)
library(dplyr)
library(ggplot2)
library(elevatr)      # for downloading elevation data
library(terra)        # elevatr returns a SpatRaster by default
library(ggspatial)    # for annotation_scale / annotation_north_arrow

## -- Step 1: Prepare your cluster point data as an sf object --
## dat_pop should have WLH_ID, Cluster, Long, Lat (already built earlier)

points_sf <- dat_pop %>%
  filter(!is.na(Long), !is.na(Lat)) %>%
  st_as_sf(coords = c("Long", "Lat"), crs = 4326)  # WGS84 lat/long

cat("Points with valid coordinates:", nrow(points_sf), "\n")

## -- Step 2: Read in BC boundary (reuse what you already have) --
bc <- st_read("BCBoundary.shp")
bc <- st_transform(bc, crs = 4326)  # match points_sf CRS for now
ab<-st_read("AB_Provincial_Boundary.shp")
ab<- st_transform(ab, crs = 4326)
ak<-st_read("Alaska_State_Boundary.shp")
ak<- st_transform(ak, crs = 4326)
nwt<-st_read("NWT_boundary.shp")
nwt<- st_transform(nwt, crs = 4326)
yk<-st_read("Yukon_Boundary.shp")
yk<- st_transform(yk, crs = 4326)


## -- Step 3: Define map extent from the POINTS (with buffer), not just BC --
## This guarantees every point is visible, regardless of whether it falls
## right at or outside BC's own boundary.

points_bbox <- st_bbox(bc)

buffer_deg <- 1.5   # buffer in decimal degrees -- adjust up/down as needed;
# ~1.5 degrees is roughly 100-150km depending on latitude

map_bbox <- points_bbox
map_bbox["xmin"] <- map_bbox["xmin"] - buffer_deg
map_bbox["xmax"] <- map_bbox["xmax"] + buffer_deg
map_bbox["ymin"] <- map_bbox["ymin"] - buffer_deg
map_bbox["ymax"] <- map_bbox["ymax"] + buffer_deg

map_extent_sf <- st_as_sfc(map_bbox, crs = 4326)

cat("Map extent:\n")
print(map_bbox)

## -- Step 4: Clip all boundaries to this extent (as outlines, not fills) --
bc_clip  <- st_crop(st_boundary(bc),  map_bbox)
ab_clip  <- st_crop(st_boundary(ab),  map_bbox)
ak_clip  <- st_crop(st_boundary(ak),  map_bbox)
nwt_clip <- st_crop(st_boundary(nwt), map_bbox)
yk_clip  <- st_crop(st_boundary(yk),  map_bbox)

## -- Step 5: Download elevation raster for the FULL map extent (not just BC) --
## Build a simple sf polygon from map_bbox to pass to elevatr, so the raster
## covers the entire visible area, including AB/YK/NWT/AK slivers

elev_raster <- get_elev_raster(st_as_sf(map_extent_sf), z = 7, clip = "locations")


## masking elevation by our shape files in order to make this nicer! 
## -- Build a single combined land polygon from all your boundaries --
## (union of BC + AB + AK + NWT + YK, restricted to the map extent)

land_union <- st_union(st_make_valid(bc), st_make_valid(ab)) %>%
  st_union(st_make_valid(ak)) %>%
  st_union(st_make_valid(nwt)) %>%
  st_union(st_make_valid(yk))
# Clip to the map extent so we're not unioning entire massive polygons unnecessarily
land_union_clip <- st_intersection(land_union, st_as_sf(map_extent_sf))

# Convert the RasterLayer to a SpatRaster so it's compatible with terra::mask()
elev_raster_terra <- rast(elev_raster)

# Now mask should work
elev_masked <- mask(elev_raster_terra, vect(land_union_clip))

elev_df <- as.data.frame(elev_masked, xy = TRUE)
names(elev_df)[3] <- "elevation"
elev_df <- elev_df %>% filter(!is.na(elevation))



## -- Step 6: Ensure Cluster is a factor --
points_sf$Cluster <- factor(points_sf$Cluster, levels = c(1, 2, 3))


## -- Step 7: Build the map --
p_cluster_map <- ggplot() +
  geom_raster(data = elev_df, aes(x = x, y = y, fill = elevation)) +
  scale_fill_gradient(low = "white", high = "grey40", name = "Elevation (m)") +
  
  # Boundary outlines -- BC emphasized, neighbors lighter/thinner
  geom_sf(data = bc_clip,  colour = "black",   linewidth = 0.6) +
  geom_sf(data = ab_clip,  colour = "#4f4f4f", linewidth = 0.4) +
  geom_sf(data = ak_clip,  colour = "#4f4f4f", linewidth = 0.4) +
  geom_sf(data = nwt_clip, colour = "#4f4f4f", linewidth = 0.4) +
  geom_sf(data = yk_clip,  colour = "#4f4f4f", linewidth = 0.4) +
  
  new_scale_colour() +
  new_scale_fill() +   ## <-- RESET fill scale here, not colour
  geom_sf(data = points_sf, aes(fill = Cluster), 
          shape = 21, colour = "black", stroke = 0.3,
          size = 1.9, alpha = 0.95) +
  scale_fill_manual(values = c(
    "1" = "#5B8FA8",
    "2" = "#af5d63",
    "3" = "#FFCC33"
  ), name = "Cluster Membership") +
  annotation_north_arrow(
    location = "tr",
    which_north = "true",
    pad_x = unit(0.2, "in"),
    pad_y = unit(0.3, "in"),
    style = north_arrow_fancy_orienteering(
      fill = c("white", "black"),
      line_col = "black",
      text_col = "black",
      text_size = 12
    )
  ) +
  
  annotation_scale(
    location = "bl",
    width_hint = 0.35,
    text_size = 18,
    pad_x = unit(0.25, "in"),
    pad_y = unit(0.25, "in"),
    style = "ticks"
  ) +
  
  coord_sf(
    xlim = c(map_bbox["xmin"], map_bbox["xmax"]),
    ylim = c(map_bbox["ymin"], map_bbox["ymax"]),
    expand = FALSE
  ) +
  labs(tag = "A",
    x = "Longitude", y = "Latitude") +
  theme_minimal() +
  theme(
    legend.position  = "right",
    panel.grid.major = element_line(colour = "grey90"),
    axis.title       = element_text(size = 14, colour = "#585858"),
    legend.text      = element_text(size = 14),
    legend.title     = element_text(size = 14, face = "bold"),
    plot.tag     = element_text(size = 14, face = "bold")
  )

print(p_cluster_map)

png("Clustering_Output/Overall_Cluster_Map-2026.png",
    width  = 9.270833,     # match dev.size() output
    height = 5.986111,
    units  = "in",
    res    = 300,
    bg     = "white")

print(p_cluster_map)

dev.off()

## build the sub-cluster map: 

library(colorspace)
library(scales)

## -- Cluster 1: no sub-clusters, stays exactly as-is --
cluster1_colours <- c("C1" = "#5B8FA8")

## Cluster 2: 9 sub-clusters -- use a full qualitative HCL palette spanning
## distinct hues, rather than shades of one hue. This sacrifices the
## "family" grouping-by-color-similarity, but gains actual distinguishability.
cluster2_colours <- c(
  "C2_1" = "#D62728",  # red
  "C2_2" = "#9467BD",  # purple
  "C2_3" = "#FF7F0E",  # orange
  "C2_4" = "#E377C2",  # pink/magenta
  "C2_5" = "#8C564B",  # brown
  "C2_6" = "#7F0000",  # dark maroon
  "C2_7" = "#C49C94",  # dusty rose/tan (kept far from olive via hue, not just lightness)
  "C2_8" = "#DA70D6",  # orchid (light purple, distinct from #9467BD by lightness)
  "C2_9" = "#B22222"   # firebrick (distinct red-family anchor from C2_1)
)

show_col(cluster2_colours)
show_col(deutan(cluster2_colours))
show_col(protan(cluster2_colours))
show_col(tritan(cluster2_colours))

## Cluster 3: 2 sub-clusters -- keep as shades of yellow (works fine at n=2)
n_c3 <- 2
cluster3_colours <- sequential_hcl(n_c3, h = 85, c = c(70, 40), l = c(55, 85))
names(cluster3_colours) <- paste0("C3_", 1:n_c3)

subcluster_palette <- c(cluster1_colours, cluster2_colours, cluster3_colours)
print(subcluster_palette)

pal<- c("#5B8FA8",
        "#D62728",
        "#9467BD",
        "#FF7F0E",
        "#E377C2",
        "#8C564B",
        "#7F0000",
        "#C49C94",
        "#DA70D6",
        "#B22222",
        "#8A8800",
        "#D8D7A0")


## Preview it
show_col(subcluster_palette)
demoplot(subcluster_palette, type = "pie")

# Simulate under each CVD type
show_col(deutan(subcluster_palette))    # red-green (most common)
show_col(protan(subcluster_palette))
show_col(tritan(subcluster_palette))

# Build a lookup from old SubCluster names to new display labels
label_lookup <- c(
  "C1" = "K = 1",
  setNames(paste0("K = 2.", 1:9), paste0("C2_", 1:9)),
  setNames(paste0("K = 3.", 1:2), paste0("C3_", 1:2))
)

# Recode the factor levels in points_sf
points_sf$SubCluster_label <- factor(
  label_lookup[as.character(points_sf$SubCluster)],
  levels = label_lookup[names(subcluster_palette)]  # preserves original order
)

# Update the palette and shape map to use the NEW labels as names too
names(subcluster_palette) <- label_lookup[names(subcluster_palette)]

shape_map <- c(
  "K = 1"   = 21,
  "K = 2.1" = 21, "K = 2.2" = 21, "K = 2.3" = 21, "K = 2.4" = 21,
  "K = 2.5" = 21, "K = 2.6" = 21, "K = 2.7" = 21, "K = 2.8" = 21, "K = 2.9" = 21,
  "K = 3.1" = 21, "K = 3.2" = 21
)


points_sf$SubCluster <- factor(points_sf$SubCluster, 
                               levels = names(subcluster_palette))

library(ggnewscale)

p_subcluster_map <- ggplot() +
  geom_raster(data = elev_df, aes(x = x, y = y, fill = elevation)) +
  scale_fill_gradient(low = "white", high = "grey40", name = "Elevation (m)") +
  
  geom_sf(data = bc_clip,  colour = "black",   linewidth = 0.6) +
  geom_sf(data = ab_clip,  colour = "#4f4f4f", linewidth = 0.4) +
  geom_sf(data = ak_clip,  colour = "#4f4f4f", linewidth = 0.4) +
  geom_sf(data = nwt_clip, colour = "#4f4f4f", linewidth = 0.4) +
  geom_sf(data = yk_clip,  colour = "#4f4f4f", linewidth = 0.4) +
  
  new_scale_colour() +
  new_scale_fill() +   ## <-- RESET fill scale here, not colour
  
  geom_sf(data = points_sf, 
          aes(fill = SubCluster_label, shape = SubCluster_label), 
          colour = "black", stroke = 0.3,
          size = 1.9, alpha = 0.95) +
  scale_fill_manual(values = subcluster_palette, name = "Sub-cluster") +
  scale_shape_manual(values = shape_map, name = "Sub-cluster", guide = "none") +  # avoid duplicate legend
  
  annotation_north_arrow(
    location = "tr", which_north = "true",
    pad_x = unit(0.2, "in"), pad_y = unit(0.3, "in"),
    style = north_arrow_fancy_orienteering(
      fill = c("white", "black"), line_col = "black",
      text_col = "black", text_size = 12
    )
  ) +
  
  annotation_scale(
    location = "bl", width_hint = 0.35, text_size = 18,
    pad_x = unit(0.25, "in"), pad_y = unit(0.25, "in"), style = "ticks"
  ) +
  
  coord_sf(
    xlim = c(map_bbox["xmin"], map_bbox["xmax"]),
    ylim = c(map_bbox["ymin"], map_bbox["ymax"]),
    expand = FALSE
  ) +
  labs(tag = "B",
    x = "Longitude", y = "Latitude") +
  theme_minimal() +
  theme(
    legend.position  = "right",
    panel.grid.major = element_line(colour = "grey90"),
    axis.title       = element_text(size = 14, colour = "#585858"),
    legend.text      = element_text(size = 12),
    legend.title     = element_text(size = 14, face = "bold"),
    plot.tag     = element_text(size = 14, face = "bold")
  )

print(p_subcluster_map)

png("Clustering_Output/SubCluster_Map-2026.png",
    width = 9.270833,
    height = 5.986111, 
    units = "in", 
    res = 300, 
    bg = "white")
print(p_subcluster_map)
dev.off()




# ------------------------------------------------------------------------------
## CONGRUENCE TABLE BETWEEN CURRENT CLASSIFICATIONS AND CLUSTERS: 
# ------------------------------------------------------------------------------


## -- Step 1: Enter Table 2 data --
## this was originally built as table1
# table1 <- dat_pop %>%
#   count(Population, Cluster) %>%
#   group_by(Population) %>%
#   mutate(N = sum(n), pct = round(100 * n / N, 1)) %>%
#   ungroup() %>%
#   select(Population, N, Cluster, pct) %>%
#   pivot_wider(names_from = Cluster, values_from = pct, values_fill = 0, 
#               names_prefix = "K_") %>%
#   arrange(desc(N))
# 
# print(table1, n = Inf)


CentralMountain <- c("Quintette", "Kennedy Siding", "Narraway", "Scott", "Moberly")

NorthernMountain <- c("Level Kawdy", "Burnt Pine", "Itcha-Ilgachuz", "Wolverine", "Finlay", 
                      "Frog", "Gataga", "Muskwa", "Pink Mountain", "Rabbit", "Graham", 
                      "Atlin", "Carcross", "Liard Plateau", "Little Rancheria", "Swan Lake", 
                      "Telkwa", "Tweedsmuir", "Horseranch", "Spatsizi", "Rainbows", 
                      "Level-Kawdy", "Charlotte Alplands", "Chase")

SouthernMountain <- c("Barkerville", "Wells Gray North", "Columbia North", "South Selkirks",
                      "Central Selkirks", "Purcells South", "Hart Ranges", "North Cariboo", 
                      "Groundhog", "Wells Gray South", "Columbia South", "Narrow Lake", "Narrow Lake ")

Boreal <- c("Parker", "Calendar", "Chinchaga", "Maxhamish", "Snake-Sahtaneh", "Westside Fort Nelson")

table2<-table1

du_lookup <- bind_rows(
  data.frame(Population = CentralMountain, DU = "Central Mountain"),
  data.frame(Population = NorthernMountain, DU = "Northern Mountain"),
  data.frame(Population = SouthernMountain, DU = "Southern Mountain"),
  data.frame(Population = Boreal, DU = "Boreal")
)

du_lookup <- du_lookup %>%
  mutate(Population = trimws(Population),
         Population = recode(Population, "Level-Kawdy" = "Level Kawdy")) %>%
  distinct()

# Sanity check: no population should appear in more than one DU
du_lookup %>% count(Population) %>% filter(n > 1)


table2_check <- table2 %>%
  mutate(Population = trimws(Population)) %>%
  left_join(du_lookup, by = "Population")

unmatched <- table2_check %>% filter(is.na(DU))
print(unmatched)

table2_full <- table2_check %>%
  mutate(
    n1 = round(N * K_1 / 100),
    n2 = round(N * K_2 / 100),
    n3 = N - n1 - n2   # forces exact sum to N despite rounding
  )

expand_population <- function(row) {
  data.frame(
    Population = row$Population,
    Cluster = c(rep(1, row$n1), rep(2, row$n2), rep(3, row$n3)),
    DU = row$DU
  )
}

individual_data <- table2_full %>%
  split(1:nrow(.)) %>%
  lapply(expand_population) %>%
  bind_rows()

cat("Total reconstructed individuals:", nrow(individual_data), "\n")

jaccard_congruence <- function(partition1, partition2) {
  tab <- table(partition1, partition2)
  row_sums <- rowSums(tab)
  col_sums <- colSums(tab)
  
  same_both <- sum(choose(tab, 2))
  same_p1   <- sum(choose(row_sums, 2))
  same_p2   <- sum(choose(col_sums, 2))
  
  same_both / (same_p1 + same_p2 - same_both)
}

jaccard_DU <- jaccard_congruence(individual_data$Cluster, individual_data$DU)
cat("Jaccard Index (Cluster vs. DU):", round(jaccard_DU, 3), "\n")
