# Loading -- Libraries ----------------------------------------------------
# Data management packages
library(tidyverse)
library(data.table)
library(DescTools)
library(scales)
library(readxl)
library(ggVennDiagram)

# bray-curtis and PCOA
library(vegan)
library(ape)

#Stats packages
library(lme4)
library(emmeans)
library(mgcv)
library(gratia)


# Loading -- writing and setting functions --------------------------------
select <- dplyr::select
tidy <- broom::tidy
unite <- tidyr::unite

# This function is used while cleaning the data so that we can identify molecular subnetworks that are dominated by background features
# The inputs are:
# 1) dataframe
# 2) the column name of the subnetwork number, 
# 3) the background column that will say either 'background' or 'real' for each feature
# 4) Percent of the subnetwork that has to be real (e.g. minConsensus = 0.5 means greater than 50% of the subnetwork must be real)
flagBackgroundNetworks <- function(data, networkColumn, backgroundColumn, minConsensus = 0.5) {
  require("tidyverse")
  
  flagNetworks <- data%>%
    mutate(count = 1)%>%
    group_by({{networkColumn}}, {{backgroundColumn}})%>%
    summarize(count = sum(count))%>%
    ungroup()%>%
    group_by({{networkColumn}})%>%
    mutate(subnetworkPercentReal = count/sum(count),
           backgroundNetworks = case_when(subnetworkPercentReal > minConsensus ~ 'real',
                                          TRUE ~ 'background'))%>%
    filter({{backgroundColumn}} == 'real')%>%
    select({{networkColumn}}, subnetworkPercentReal, backgroundNetworks)
  
  join <- enquo(networkColumn)
  
  flagExport <- data%>%
    left_join(flagNetworks, by = quo_name(join))%>%
    mutate(backgroundNetworks = case_when(is.na(backgroundNetworks) ~ 'background',
                                          TRUE ~ backgroundNetworks))
  
}

# Z-scoring hels to standardize across response variables for visualization purposes
zscore <- function(x) {
  (x-mean(x, na.rm = TRUE))/sd(x, na.rm = TRUE)
}

# This is the generic theme I use for plotting so that I dont have to copy and paste it continually throughout the script
genTheme <- function(x) {
  theme(
    legend.position = "top",
    legend.text = element_text(size = 20),
    legend.title = element_text(size = 25),
    legend.key = element_rect(fill = "transparent"),
    legend.key.size = unit(3, 'line'),
    legend.box= "vertical",
    plot.margin = unit(c(1,1,1.5,1.2), 'cm'),
    # plot.margin = margin(2,.8,2,.8, "cm"),
    axis.text.x = element_text(size = 30),
    axis.text.y = element_text(size = 30),
    axis.title = element_text(size = 30),
    panel.background = element_rect(fill = "transparent"), # bg of the panel
    plot.background = element_rect(fill = "transparent", color = NA), # bg of the plot
    panel.border = element_rect(color = 'black', fill = "transparent"))
  # panel.border.y = element_rect(color = 'black', fill = "transparent"))
  # panel.grid.major = element_blank(), # get rid of major grid
  # panel.grid.minor = element_blank()) # get rid of minor grid
}

# Set -- working directory ------------------------------------------------
setwd("~/Documents/GitHub/pyroRemins/data")


# Loading -- Dataframes ---------------------------------------------------
directory <- '~/Documents/GitHub/pyroRemins/data/'

# DOC
docRaw <- read_xlsx('./darkRemin/raw/DOC/NPOC_TN_251205.xlsx')

# Nutrients
nutrientsRaw <- read_xls('./darkRemin/raw/nutrients/nutrients.xls')

nutrientsMetada <- read_csv('./darkRemin/raw/nutrients/nutrientMetadata.csv')%>%
  select(`Sample Number`, Code)%>%
  rename(uniqueID = 1,
         sampleCode = 2)%>%
  separate(sampleCode, c('experiment', 'treatment', 'loading', 'replicate', 'timepoint'), sep = '_')%>%
  mutate(treatment = case_when(treatment == 'I' ~ 'Inorganic',
                               treatment == 'C' ~ 'Control',
                               treatment == 'B' ~ 'Burned',
                               treatment == 'U' ~ 'Unburned'))%>%
  filter(uniqueID != 'R49')

# FCM data
# fcmMetadata <- read_csv('./darkRemin/raw/FCM/FCMSampleList.csv')%>%
#   select(-c(FullCode, `Code...3`, Experiment))%>%
#   rename(Code = `Code...2`)%>%
#   mutate(Code = gsub('R', '', Code),
#          exp = 'R')%>%
#   unite(Code, c(exp, Code), sep = '')
fcmBad <- c('49_DRP_B_0.4_1_T2_dil')

fcmRaw <- read_csv('./darkRemin/raw/FCM/fcmFull.csv')%>%
  mutate(bad = ifelse(treatment == 'B' & loading == 0.4, 'bad', 'good'))%>%
  filter(!sample %in% fcmBad,
         bad != 'bad')%>%
  select(-bad)

fcmDate <- fcmRaw%>%
  select(timepoint)%>%
  unique()%>%
  mutate(hour = case_when(timepoint == 'T0' ~ 0,
                          timepoint == 'T1' ~7,
                          timepoint == 'T2' ~14,
                          timepoint == 'T3' ~20,
                          timepoint == 'T4' ~24,
                          timepoint == 'T5' ~28,
                          timepoint == 'T6' ~32,
                          timepoint == 'T7' ~40,
                          timepoint == 'TF' ~46))

# 16s Amplicon Data
asvRaw <- read_tsv('./darkRemin/raw/16s/ASV_table.tsv')

asvTaxonomy <- read_tsv('./darkRemin/raw/16s/ASV_tax_species.silva_138_2.tsv')

asvMetadata <- read_csv('./darkRemin/raw/16s/ampliconMetadata.csv')%>%
  rename(sampleCode = Code, 
         uniqueID = `MGAL sample label`,
         loading = Concentration,
         replicate = Replicate,
         timepoint = Timepoint,
         collectionDate = CollectionDate)%>%
  select(uniqueID, sampleCode, collectionDate)


# 16s Weighted Unifrac distances
unifracRaw <- read_tsv('./darkRemin/raw/16s/weightedUnifrac.tsv')

# Metabolomics Data
msAll <- read_csv('./darkRemin/raw/Metabolomics/cleanedMSData.csv')

msMetadata <- read_csv('./darkRemin/raw/Metabolomics/msMetadata.csv')%>%
  select(-c(6:ncol(.)))

msNetworking <- read_tsv('./darkRemin/raw/Metabolomics/molecularNetowrking.tsv')%>%
  rename(featureNumber = 1,
         network = 'component')%>%
  select(featureNumber, network)

#SIRIUS/Zodiac/Canopus molecular formula and structures
siriusRaw <- read_tsv('./darkRemin/analysis/formula_identifications.tsv')%>%
  rename(featureNumber = 'mappingFeatureId')%>%
  group_by(featureNumber)%>%
  nest()%>%
  mutate(elementalComposition = map(data, ~CHNOSZ::count.elements(.x$molecularFormula)%>%
                                      as.data.frame()%>%
                                      rename(`number` = 1)%>%
                                      rownames_to_column(var = 'element')%>%
                                      pivot_wider(names_from = 'element', values_from = 'number')))%>%
  unnest(c(data, elementalComposition))%>%
  mutate(C = replace_na(C,0),
         H = replace_na(H,0),
         O = replace_na(O,0),
         S = replace_na(S,0),
         N = replace_na(N,0),
         P = replace_na(P,0))

canopusRaw <- read_tsv('darkRemin/analysis/canopus_structure_summary.tsv')%>%
  rename(featureNumber = 'mappingFeatureId')

classyFireDf <- canopusRaw%>%
  select(featureNumber, `ClassyFire#class`, `ClassyFire#superclass`, `ClassyFire#subclass`, `ClassyFire#level 5`)%>%
  rename(class = 2,
         superclass = 3,
         subclass = 4,
         deep = 5)


# Oxygen data
setwd('~/Documents/GitHub/pyroRemins/data/darkRemin/analysis/autoBOD/')

oxyDataRaw <- dir(path = ".", pattern = "*.csv")%>%
  set_names() %>%
  map_dfr(read_csv, .id = "filename")%>%
  mutate(date = gsub('_autoBOD_rates.csv', '', filename))

setwd(directory)

oxyMetadata <- read_csv('./darkRemin/raw/AutoBOD/AutoBODMetadata.csv')%>%
  select(c(1, 6, 10:ncol(.)))%>%
  rename(treatment = 1,
         loading = 2)%>%
  pivot_longer(3:ncol(.), names_to = 'date', values_to = 'bottle')%>%
  filter(date %like% '%Carousel')%>%
  mutate(date = gsub('Run*..', '', date),
         date = gsub('.Carousel', '', date),
         year = '2025')%>%
  separate(date, c('month', 'day'))%>%
  unite(date, c(year, month, day), sep ='')

# Set -- seed -------------------------------------------------------------

set.seed(112485910)


# Set -- color lists ------------------------------------------------------
controlColor <- c('#00D1FF')
burnedGradient <- c('#37ACBB', '#3E939E', '#3F747B', '#36484B', '#292F30', '#000000') #removing 0.4 treatment
burnedGradient5 <- c('#37ACBB', '#3E939E', '#3F747B', '#36484B', '#292F30', '#1E2122', '#000000')
unburnedGradient <- c('#37BBAC', '#52968E', '#538574', '#4F7556', '#47704A', '#385A3B', '#243C26')
inorganicGradient <- c('#756CB7', '#624F7E', '#6F4F7E', '#794F7E', '#562E5B', '#421A47', '#360D3C')

fullGradient <- c(burnedGradient, controlColor, inorganicGradient, unburnedGradient)
fullGradient5 <- c(burnedGradient5, controlColor, inorganicGradient, unburnedGradient)

fullGradient16s <- c('#37ACBB', '#3E939E', '#3F747B', '#36484B', '#292F30', controlColor, inorganicGradient, unburnedGradient)

treatmentColors <- c('#00D1FF', '#562E5B', '#47704A', '#292F30')
unburnBurnColors <- c('#47704A', '#292F30')

gamColors <- c('#292F30', '#562E5B', '#47704A')
diffColors <- c('#562E5B', '#47704A')



# #                                                    DOC data -----------

# DOC -- Cleaning - adding in metadata ------------------------------------
docClean <- docRaw%>%
  rename(uniqueID = Sample)%>%
  mutate(uniqueID = gsub('R', '', uniqueID),
         r = 'R')%>%
  unite(uniqueID, c(r, uniqueID), sep = '')%>%
  left_join(nutrientsMetada, by = 'uniqueID')%>%
  mutate(treatment = as.factor(treatment),
         treatment = fct_relevel(treatment, 'Control', 'Inorganic', 'Unburned'))%>%
  filter(!uniqueID %in% c('R5', 'R54'))


docDiff <- docClean%>%
  select(-c(uniqueID, TN))%>%
  pivot_wider(names_from = 'timepoint', values_from = 'NPOC')%>%
  mutate(diff = TF-T0,
         diffPrcnt = (TF-T0)/T0,
         logDiff = log10(diff + 1))
  

# DOC -- Visualizations -- bulk DOC --------------------------------------------
pdf('./darkRemin/plots/DOC.pdf', width = 15, height = 10)
docClean%>%
  filter(timepoint == 'T0')%>%
  ggplot(aes(loading, NPOC, color = treatment)) +
  geom_point(stat = 'identity', size = 5) +
  stat_summary(aes(group = treatment), fun = mean, geom = "line", linewidth = 3) +
  scale_color_manual(values = treatmentColors) +
  scale_y_log10() + 
  labs(y = ~Dissolved ~Organic ~Carbon ~(µm ~L^-1), x = ~Loading ~(g ~mL^-1)) +
  genTheme()

docDiff%>%
  ggplot(aes(loading, diffPrcnt, color = treatment)) +
  geom_point(stat = 'identity', size = 5) +
  stat_summary(aes(group = treatment), fun = mean, geom = "line", linewidth = 3) +
  scale_color_manual(values = treatmentColors) +
  # scale_y_log10() +
  labs(y = bquote(atop(~Percent ~Drawdown ~of ~Dissolved, ~Organic ~Carbon ~(Delta ~DOC))), x = ~Loading ~(g ~mL^-1)) +
  genTheme()
dev.off()

# #                                                    Nutrients data --------

# Nutrients -- Cleaning - adding in metadata to the nutrients data --------
nutrientsWdf <- nutrientsRaw%>%
  rename(uniqueID = Sample)%>%
  mutate(uniqueID = gsub('R', '', uniqueID),
         r = 'R')%>%
  unite(uniqueID, c(r, uniqueID), sep = '')%>%
  left_join(nutrientsMetada, by = 'uniqueID')%>%
  mutate(treatment = as.factor(treatment),
         treatment = fct_relevel(treatment, 'Control', 'Inorganic', 'Unburned'))%>%
  filter(uniqueID != 'R5')

startingNitrogen <- nutrientsWdf%>%
  filter(timepoint == 'T0')%>%
  select(treatment, loading, replicate, `Total N`)


# Nutrients -- visualizations -- T0 nutrients -----------------------------

pdf('./darkRemin/plots/T0Nutrients.pdf', width = 15, height = 10)
nutrientsWdf%>%
  filter(timepoint == 'T0')%>%
  ggplot(aes(loading, `Total P`, color = treatment)) +
  geom_point(stat = 'identity', size = 5) +
  stat_summary(aes(group = treatment), fun = mean, geom = "line", linewidth = 3) +
  scale_color_manual(values = treatmentColors) +
  scale_y_log10() +
  labs(y = 'Total Phosphorus', x = bquote(~Loading ~(g ~mL^-1))) +
  genTheme()

nutrientsWdf%>%
  filter(timepoint == 'T0')%>%
  ggplot(aes(loading, `Total N`, color = treatment)) +
  geom_point(stat = 'identity', size = 5) +
  stat_summary(aes(group = treatment), fun = mean, geom = "line", linewidth = 3) +
  scale_color_manual(values = treatmentColors) +
  labs(y = 'Total Nitrogen', x = ~Loading ~(g ~mL^-1)) +
  scale_y_log10() +
  genTheme()
dev.off()



# Nutrients -- visualizations -- ∆TN -------------------------------
pdf('~/Downloads/deltaTN.pdf', width = 12, height = 12)
docClean%>%
  select(TN, treatment, loading, replicate, timepoint)%>%
  filter(!is.na(timepoint),
         loading < 0.15)%>%
  mutate(treatment = as.factor(treatment),
         treatment = fct_relevel(treatment, 'Control', 'Inorganic', 'Unburned'))%>%
  ggplot(aes(loading, TN, color = treatment)) +
  stat_summary(aes(group = treatment), fun = mean, geom = "line", linewidth = 3) +
  scale_color_manual(values = treatmentColors) +
  geom_point(size = 6)  +
  genTheme() +
  facet_wrap(~timepoint)
  # labs(y = 'specific growth rate', x = 'Decreased metabolite intensity between timepoints') +
  # theme(legend.position = 'None')
dev.off()

#                                                    Flow cytometry analysis ------------------------


# FCM -- Visualizations - growth curves ---------------------------------------------------
fcmClean <- fcmRaw%>%
  mutate(logCells = log10(HetBactEventsUL),
         loading = as.factor(loading),
         treatment = case_when(treatment == 'B' ~ 'Burned',
                               treatment == 'C' ~ 'Control',
                               treatment == 'I' ~ 'Inorganic',
                               treatment == 'U' ~ 'Unburned'),
         treatment = as.factor(treatment),
         treatment = fct_relevel(treatment, 'Control', 'Inorganic', 'Unburned', 'Burned'))%>%
  unite(color, c(treatment, loading), sep = '_', remove = FALSE)%>%
  left_join(fcmDate, by = 'timepoint')
  # left_join(startingNitrogen%>%
  #             mutate(replicate = as.numeric(replicate)), by = c('treatment', 'loading', 'replicate'))


pdf('./darkRemin/plots/fcm.pdf', width = 15, height = 10)
fcmClean%>%
  ggplot(aes(hour, HetBactEventsUL, color = color, fill = color)) +
  stat_summary(
    aes(group = loading), fun.data = mean_se, geom = "ribbon", alpha = 0.2, color = NA) +
  geom_point(stat = 'identity', size = 5) +
  facet_wrap(~treatment, nrow = 1) +
  scale_color_manual(values = fullGradient) +
  scale_fill_manual(values = fullGradient) +
  stat_summary(aes(group = loading), fun = mean, geom = "line", linewidth = 3) +
  genTheme() +
  labs(x = 'hour', y = bquote(atop(Heterotrophic ~Bacterial ~Cells, 
                                        ~(Log[10] ~Cells ~µL^-1))),
       color =  bquote(Loading ~(g ~mL^-1))) +
  # scale_y_continuous(breaks = c(0, 1000, 5000, 10000, 15000, 20000, 25000)) +
  scale_y_log10() +
  theme(axis.text.x = element_text(size = 15),
        legend.position = 'None')
dev.off()


# FCM -- Visualization - specific growth rate ----------------------------
sgrDf <- fcmClean%>%
  select(-c(logCells, hour, dilution:`Heterotrophic Bacteria Events`, plate:experiment))%>%
  pivot_wider(names_from = 'timepoint', values_from = 'HetBactEventsUL')%>%
  mutate(sgr = (log(T3) - log(T0))/(20),
         treatment = as.factor(treatment))

pdf('./darkRemin/plots/specificGrowthRate.pdf', width = 15, height = 10)
sgrDf%>%
  ggplot(aes(loading, sgr, color = treatment)) +
  geom_point(stat = 'identity', size = 5) +
  stat_summary(aes(group = treatment), fun = mean, geom = "line", linewidth = 3) +
  scale_color_manual(values = treatmentColors) +
  genTheme() +
  labs(x = bquote(Loading ~(g ~mL^-1)), y = 'Specific Growth Rate' ) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 25))
dev.off()  


# FCM -- Stats - GAMS of specific growth rate -----------------------------
sgrGamDf <- sgrDf%>%
  filter(treatment != 'Control')%>%
  mutate(treatment = as.factor(as.character(treatment)),
         treatment = fct_relevel(treatment, 'Burned'),
         loading = as.numeric(as.character(loading)),
         loadingLog = log10(loading))

sgrGAM <- gam(sgr ~ s(loadingLog, by = treatment, k = 7) + treatment,
              data = sgrGamDf, method = "REML")


sgrGAM.2 <- gam(sgr ~ s(loadingLog, k = 7) + treatment,
                data = sgrGamDf, method = "REML")

sgrGAM.3 <- gam(sgr ~ s(loadingLog, k = 7),
                 data = sgrGamDf, method = "REML")

#Testing which of the three models are a better fit
# The first model is the best with each treatment recieving its own smooth
AIC(sgrGAM, sgrGAM.2, sgrGAM.3)

# Checking that k is not too low and for normality in the data
# all looks good. The k-index is less than 1 which is not ideal but the p-value for residuals is > 0.05 so we are okay here
gam.check(sgrGAM)

# Looking at the summary of the GAM
# burned mean response does not differ from unburned
# burned has non-linear relationship with loading and unburned as quadratic edf = 2.281 p-value <2e-16, burned edf = 3.158 p-value = 0.000486
summary(sgrGAM)

anova.gam(sgrGAM)

concrvity(sgrGAM)


# FCM -- Stats - GAM slope changes specific growth rate -------------------
sgrd1 <- derivatives(sgrGAM, type = "central", order = '1', n = 80)

sgrd2 <- derivatives(sgrGAM, type = "central", order = '2', n = 80)

#This will identify where there are peaks or troughs in the slope (first derivative)
# So when there is a peak or a trough that means that the rate of the slope is changing. ie. it was increasing faster and now it is increasing slower
sgrSlopeChanges <- sgrd1 %>%
  mutate(significant = .lower_ci > 0 | .upper_ci < 0) %>%
  group_by(.smooth) %>%
  mutate(difference = .derivative - lag(.derivative),
         slope_change = sign(difference) != lag(sign(difference)),
         loading = 10^loadingLog)%>%
  filter(slope_change == TRUE)

sgrInflectionPoints <- sgrd2%>%
  mutate(significant = .lower_ci > 0 | .upper_ci < 0) %>%
  group_by(.smooth) %>%
  mutate(difference = .derivative - lag(.derivative),
         slope_change = sign(difference) != lag(sign(difference)),
         loading = 10^loadingLog)%>%
  filter(slope_change == TRUE,
         significant == TRUE)

# FCM -- Visualizations -- GAM sgr ----------------------------------------
draw(sgrGAM)

# Model predictions
sgrSmoothDifferences <- difference_smooths(sgrGAM, smooth = "s(loadingLog)", group_means = TRUE)


sgrSmoothOverlap <- sgrSmoothDifferences%>%
  filter(.level_1 != 'Inorganic')%>%
  mutate(loading = 10^loadingLog,
         significant = .lower_ci > 0 | .upper_ci < 0)%>%
  filter(significant == FALSE)

  
# calculating the intercept and the smooths so that they can be mapped back onto the real data
sgrGAMCoefficients <- coef(sgrGAM)

sgrBurnedIntercept <- sgrGAMCoefficients[1]

sgrUnburnedIntercept <- sgrGAMCoefficients["treatmentUnburned"]

sgrInorganicIntercept <- sgrGAMCoefficients["treatmentInorganic"]

sgrSmooths <- smooth_estimates(sgrGAM) %>%
  add_confint()%>%
  mutate(loading = 10^loadingLog,
         treatment_offset = case_when(treatment == "Burned"   ~ sgrBurnedIntercept,
                                      treatment == "Unburned" ~ sgrBurnedIntercept + sgrUnburnedIntercept,
                                      treatment == 'Inorganic' ~ sgrBurnedIntercept + sgrInorganicIntercept),
         .estimate  = .estimate  + treatment_offset,
         .lower_ci  = .lower_ci  + treatment_offset,
         .upper_ci  = .upper_ci  + treatment_offset)

# plotting the smooths for SGR on top of the raw data
pdf('./darkRemin/plots/specificGrowthRateGAM.pdf', width = 15, height = 10)
sgrd1%>%
  ggplot(aes(10^loadingLog, .derivative, color = treatment)) +
  geom_line(aes(group = treatment), size = 3) +  
  geom_ribbon(aes(color = treatment, fill = treatment, ymin = .lower_ci, ymax = .upper_ci), alpha = 0.2, color = NA) +
  geom_vline(data = sgrSlopeChanges, aes(xintercept = loading, color = treatment), size = 2, linetype = 'dashed') +
  scale_x_log10(breaks = c(0.01, 0.05, 0.075, 0.1, 0.2, 0.4, 0.5)) +
  scale_color_manual(values = gamColors) +
  scale_fill_manual(values = gamColors) +
  genTheme() +
  labs(x = bquote(Loading ~(g ~mL^-1)), y = 'fʻ(Specific Growth Rate)' ) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 25),
        legend.position = 'None')

ggplot() +
  geom_point(data = sgrGamDf, aes(x = loading, y = sgr, color = treatment), size = 4) +
  geom_line(data = sgrSmooths, aes(x = loading, y = .estimate, color = treatment),
          size = 3) +  
  geom_ribbon(data = sgrSmooths, aes(x = loading, y = .estimate, color = treatment, fill = treatment, ymin = .lower_ci, ymax = .upper_ci), 
              alpha = 0.2, color = NA) +
  geom_vline(data = sgrSlopeChanges, aes(xintercept = loading, color = treatment), size = 2, linetype = 'dashed') +
  scale_x_log10(breaks = c(0.01, 0.05, 0.075, 0.1, 0.2, 0.4, 0.5)) +
  scale_color_manual(values = gamColors) +
  scale_fill_manual(values = gamColors) +
  genTheme() +
  labs(x = bquote(Loading ~(g ~mL^-1)), y = 'Specific Growth Rate' ) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 25),
        legend.position = 'None')

sgrSmoothDifferences%>%
  filter(.level_1 != 'Inorganic')%>%
  mutate(loading = 10^loadingLog)%>%
  ggplot(aes(loading, .diff, color = .level_2, fill = .level_2)) +
  geom_hline(yintercept = 0, size = 2, linetype = 'dashed') +
  geom_line(size = 3) +  
  geom_ribbon(aes(ymin = .lower_ci, ymax = .upper_ci),alpha = 0.2, color = NA) +
  scale_color_manual(values = diffColors) +
  scale_fill_manual(values = diffColors) +
  genTheme() +
  scale_x_log10(breaks = c(0.01, 0.05, 0.075, 0.1, 0.2, 0.4, 0.5)) +
  labs(x = bquote(Loading ~(g ~mL^-1)), y = 'Specific Growth Rate difference from Burned' ) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 25),
        legend.position = 'None')
dev.off()


# #                                                    Oxygen Draw --------

# Oxygen -- Visualizations -- oxygen utilization across loadings --------------------------------------------
oxWdf <- oxyDataRaw%>%
  left_join(oxyMetadata, by = c('date', 'bottle'))%>%
  mutate(slopePos = -Slope)

pdf('./darkRemin/plots/oxygenUtilization.pdf')
oxWdf%>%
  mutate(treatment = as.factor(treatment),
         treatment = fct_relevel(treatment, 'Control', 'Inorganic', 'Unburned'))%>%
  ggplot(aes(loading, slopePos, color = treatment)) +
  geom_point(stat = 'identity', size = 5) +
  stat_summary(aes(group = treatment), fun = mean, geom = "line", linewidth = 3) +
  # scale_color_manual(values = c('#00D1FF', '#47704A', '#292F30')) +
  scale_color_manual(values = treatmentColors) +
  scale_x_log10() +
  # scale_y_log10() +
  genTheme() +
  labs(x = bquote(Loading ~(g ~mL^-1)), y = bquote('Rate of oxygen utilization' ~frac('mg', 'L hr') )) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 25),
        legend.position = 'None')
dev.off()


# Oxygen -- Stats -- GAM -----------------------------------------------

oxGamDf <- oxWdf%>%
  filter(treatment != 'Control')%>%
  mutate(log10Slope = log10(slopePos),
         logLoading = log10(loading),
         treatment = as.factor(treatment),
         treatment = fct_relevel(treatment, 'Burned'))
  # aov(log10Slope ~ treatment*loading, data = .)%>%
  # summary()

oxGam1 <-  gam(slopePos ~ s(logLoading, by = treatment, k = 3) + treatment,
               data = oxGamDf, method = "REML")

oxGam2 <-  gam(slopePos ~ s(logLoading, k = 3) + treatment,
    data = oxGamDf, method = "REML")

oxGam3 <-  gam(slopePos ~ s(logLoading, k = 3),
                     data = oxGamDf, method = "REML")


AIC(oxGam1, oxGam2, oxGam3)


gam.check(oxGam1)


# Looking at the summarry of the GAM
# burned mean response does differ from unburned and inorganic p < 6.01e-8
# burned has a linear relationships with laoding (Burned) edf = 1.576 p-value = 0.00126, (Unburned) is quadratic edf = 2.656 p-value < 2e-16
summary(oxGam1)

anova.gam(oxGam1)

concrvity(oxGam1)


# Oxygen -- Stats - GAM slope changes Oxygen Utilization rate -------------------
oxd1 <- derivatives(oxGam1, type = "central", order = '1')

#This will identify where there are peaks or troughs in the slope (first derivative)
# There are none
oxSlopeChanges <- oxd1 %>%
  mutate(significant = .lower_ci > 0 | .upper_ci < 0) %>%
  group_by(.smooth) %>%
  mutate(difference = .derivative - lag(.derivative),
         slope_change = sign(difference) != lag(sign(difference)),
         loading = 10^logLoading)%>%
  filter(slope_change == TRUE)



# Oxygen -- Visualizations -- GAMs ----------------------------------------
draw(oxGam1)

oxSmoothDifferences<- difference_smooths(oxGam1, smooth = "s(logLoading)",  group_means = TRUE)

# calculating the intercept and the smooths so that they can be mapped back onto the real data
#Since there are different intercepts for each smooth we have to calculate the offsets from the burned intercept
oxCoefficientsGAM1 <- coef(oxGam1)

oxBurnedIntercept <- oxCoefficientsGAM1[1]

oxUnburnedIntercept <- oxCoefficientsGAM1["treatmentUnburned"]

oxInorganicIntercept <- oxCoefficientsGAM1["treatmentInorganic"]



oxSmooths <- smooth_estimates(oxGam1) %>%
  add_confint()%>%
  mutate(loading = 10^logLoading,
         treatment_offset = case_when(treatment == "Burned"   ~ oxBurnedIntercept,
                                      treatment == "Unburned" ~ oxBurnedIntercept + oxUnburnedIntercept,
                                      treatment == 'Inorganic' ~ oxBurnedIntercept + oxInorganicIntercept),
         .estimate  = .estimate  + treatment_offset,
         .lower_ci  = .lower_ci  + treatment_offset,
         .upper_ci  = .upper_ci  + treatment_offset)


# plotting the smooths for SGR
pdf('./darkRemin/plots/oxygenGAM.pdf', width = 15, height = 10)
oxd1%>%
  ggplot(aes(10^logLoading, .derivative, color = treatment)) +
  geom_line(aes(group = treatment), size = 3) +  
  geom_ribbon(aes(color = treatment, fill = treatment, ymin = .lower_ci, ymax = .upper_ci), alpha = 0.2, color = NA) +
  geom_vline(data = oxSlopeChanges, aes(xintercept = loading, color = treatment), size = 2, linetype = 'dashed') +
  scale_x_log10(breaks = c(0.01, 0.05, 0.075, 0.1, 0.2, 0.4, 0.5)) +
  scale_color_manual(values = gamColors) +
  scale_fill_manual(values = gamColors) +
  genTheme() +
  labs(x = bquote(Loading ~(g ~mL^-1)), y = 'fʻ(Oxygen Utilization Rate)' ) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 25),
        legend.position = 'None')

ggplot() +
  geom_point(data = oxGamDf, aes(x = loading, y = slopePos, color = treatment), size = 4) +
  geom_line(data = oxSmooths, aes(x = loading, y = .estimate, color = treatment),
            size = 3) +  
  geom_ribbon(data = oxSmooths, aes(x = loading, y = .estimate, color = treatment, fill = treatment, ymin = .lower_ci, ymax = .upper_ci), 
              alpha = 0.2, color = NA) +
  scale_x_log10() +
  scale_color_manual(values = gamColors) +
  scale_fill_manual(values = gamColors) +
  genTheme() +
  labs(x = bquote(Loading ~(g ~mL^-1)), y = 'Oxygen utilization rate') +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 25),
        legend.position = 'None')

oxSmoothDifferences%>%
  filter(.level_1 != 'Inorganic')%>%
  mutate(loading = 10^logLoading)%>%
  ggplot(aes(loading, .diff, color = .level_2, fill = .level_2)) +
  geom_hline(yintercept = 0, size = 2, linetype = 'dashed') +
  geom_line(size = 3) +  
  geom_ribbon(aes(ymin = .lower_ci, ymax = .upper_ci),alpha = 0.2, color = NA) +
  scale_color_manual(values = diffColors) +
  scale_fill_manual(values = diffColors) +
  genTheme() +
  scale_x_log10(breaks = c(0.01, 0.05, 0.075, 0.1, 0.2, 0.4, 0.5)) +
  labs(x = bquote(Loading ~(g ~mL^-1)), y = 'Oxygen utilization rate difference from Burned' ) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 25),
        legend.position = 'None')
dev.off()



#                                                    Mass spectrometry analysis --------------------
# MS -- Cleaning - minRemoval ---------------------------------------------
# Need every feature to pass a minimum xic threshold
minRemoval <- msAll%>%
  filter(!uniqueID %like% 'R%')%>%
  mutate(logXic = log10(xic + 1))%>%
  group_by(featureNumber)%>%
  filter(logXic > mean(logXic, na.rm = TRUE))



# MS -- Cleaning - Plant metabolites --------------------------------------
msNoBlanks <- msAll%>%
  filter(sampleCode %like any% c('DRP%', 'HK%', 'GG%', 'Mi%'),
         !sampleCode %like% c('%Blank%'))%>%
  mutate(logXic = log10(xic + 1))

# minimum removal leaves 12827 features
msNoBlanks$featureNumber%>%
  unique()%>%
  length()


# Separate out the plants from the burned material and separate metadata so they can be joined again
plantWdf <- msNoBlanks%>%
  filter(!uniqueID %like% 'R%')%>%
  separate(sampleCode, c('species', 'replicate', 'treatment'), sep = '_')%>%
  mutate(treatment = case_when(treatment == 'I' ~ 'Inorganic',
                               treatment == 'C' ~ 'Control',
                               treatment == 'B' ~ 'Burned',
                               treatment == 'U' ~ 'Unburned'),
         species = case_when(species == 'GG' ~ 'Guinea Grass',
                             species == 'HK' ~ 'Haole koa',
                             species == 'Mi' ~ 'Milo'))


reminWdf <- msNoBlanks%>%
  filter(uniqueID %like% 'R%')%>%
  separate(sampleCode, c('experiment', 'treatment', 'loading', 'replicate', 'timepoint'), sep = '_')%>%
  mutate(treatment = case_when(treatment == 'I' ~ 'Inorganic',
                               treatment == 'C' ~ 'Control',
                               treatment == 'B' ~ 'Burned',
                               treatment == 'U' ~ 'Unburned'))


# Rejoining to look at overall trends combined
msCombined <- plantWdf%>%
  bind_rows(reminWdf)%>%
  mutate(species = ifelse(is.na(species), 'DOM', species))%>%
  filter(species != 'DOM' | treatment == 'Control')

plantToWater <- msCombined%>%
  group_by(featureNumber, species, treatment)%>%
  summarize_if(is.numeric, mean)%>%
  ungroup()%>%
  select(-c(network, netVals, logXic))%>%
  unite(pivot, c('species', 'treatment'), sep = '_')%>%
  pivot_wider(names_from = 'pivot', values_from = 'xic')%>%
  pivot_longer(3:ncol(.), names_to = 'treatment', values_to = 'xic')%>%
  group_by(featureNumber)%>%
  filter(sum(xic) > 0)%>%
  mutate(logDiff = log2(xic/DOM_Control))%>%
  summarize_if(is.numeric, max, na.rm = TRUE)%>%
  filter(logDiff > 3.3)

plantMetabolites <- plantToWater%>%
  pull(featureNumber)

#There are 9827 plant metabolites
plantMetabolites%>%
  length()

# MS -- Cleaning -- making working dataframe ------------------------------
msWdf <- plantWdf%>%
  bind_rows(reminWdf)%>%
  filter(featureNumber %in% plantMetabolites)%>%
  mutate(species = ifelse(is.na(species), 'DOM', species))%>%
  group_by(uniqueID)%>%
  mutate(ra = xic/sum(xic),
         asin = asin(sqrt(ra)))%>%
  ungroup()



#                                                Visualizations and stats of raw plant material  --------
# MS -- Visualization - PCoA combined plant vs. remin ---------------------
fullPcoaDf <- msWdf%>%
  unite(sample, c('species', 'treatment', 'loading', 'replicate', 'timepoint'), sep = '_')%>%
  select(sample, featureNumber, asin)%>%
  pivot_wider(names_from = 'featureNumber', values_from = 'asin')%>%
  column_to_rownames(var = 'sample')%>%
  vegdist()%>%
  pcoa()

speciesLevels <- msWdf%>%
  pull(species)%>%
  unique()

pdf('./darkRemin/plots/msPcoACombined.pdf', width = 15, height = 10)
fullPcoaDf$vectors%>%
  as.data.frame()%>%
  rownames_to_column(var = "sample")%>%
  separate(sample, c('species', 'treatment', 'loading', 'replicate', 'timepoint'), sep = '_')%>%
  mutate(species = as.factor(species),
         species = fct_relevel(species, speciesLevels),
         treatment = as.factor(treatment),
         treatment = fct_relevel(treatment, 'Control', 'Inorganic', 'Unburned', 'Burned'))%>%
  ggplot(., aes(x = Axis.1, y = Axis.2, color = treatment, shape = species)) +
  geom_point(size = 8) +
  scale_color_manual(values = treatmentColors) +
  theme(
    panel.background = element_rect(fill = "transparent"), # bg of the panel
    plot.background = element_rect(fill = "transparent", color = NA), # bg of the plot
    panel.grid.major.y = element_line(size = 0.2, linetype = 'solid',colour = "gray"), # get rid of major grid
    panel.grid.major.x = element_line(size = 0.2, linetype = 'solid',colour = "gray"), # get rid of minor grid
    legend.background = element_rect(fill = "transparent"), # get rid of legend bg
    legend.box.background = element_rect(fill = "transparent"), # get rid of legend panel bg
    legend.text = element_text(face = "italic"),
    axis.text = element_text(size = 25),
    axis.title = element_text(size = 25)) +
  xlab(str_c("Axis 1", " (", round(fullPcoaDf$values$Relative_eig[1], digits = 4)*100, "%)", sep = "")) +
  ylab(str_c("Axis 2", " (", round(fullPcoaDf$values$Relative_eig[2], digits = 4)*100, "%)", sep = ""))
dev.off()



# MS -- visualization - plant metabolites venn diagrams and metabolite counts -----------------------------------------
## 8000 unburned metabolites across all plants
unburnedMetabolites <- msWdf%>%
  filter(species != 'DOM',
         treatment == 'Unburned')%>%
  mutate(binary = ifelse(xic > 0, 1, 0))%>%
  select(featureNumber, species, treatment, replicate, binary)%>%
  unique()%>%
  filter(binary == 1)

unburnedMetaboliteMeans <- unburnedMetabolites%>%
  group_by(featureNumber, species, treatment)%>%
  summarize_if(is.numeric, mean)%>%
  ungroup()

#How many metabolites were found across all three species in unburned metabolites?
unburnedMetaboliteMeans$featureNumber%>%
  unique()%>% 
  length()

#Separate out each group into their own lists for the venn diagram
#Haole koa
hk <- unburnedMetaboliteMeans%>%
  filter(species == 'Haole koa')%>%
  pull(featureNumber)

#5010 metabolites in hk
hk%>% length()

#Guinea grass
gg <- unburnedMetaboliteMeans%>%
  filter(species == 'Guinea Grass')%>%
  pull(featureNumber)

#5230 metabolites in hk
gg%>% length()

#Milo
mi <- unburnedMetaboliteMeans%>%
  filter(species == 'Milo')%>%
  pull(featureNumber)

#3774 metabolites in hk
mi%>% length()

pdf('./darkRemin/plots/unburnedVennDiagram.pdf', width = 12, height = 10)
ggVennDiagram(x = list(hk, gg, mi),
              category.names = c('Haole koa', 'Guinea Grass', 'Milo')) +
  scale_fill_gradient(low = "#F4FAFE", high = "#4981BF")
dev.off()


pdf('./darkRemin/plots/unburnedPlantFeatures.pdf', width = 8, height = 8)
unburnedMetabolites%>%
  group_by(species, replicate)%>%
  summarize_if(is.numeric, sum)%>%
  ungroup()%>%
  ggplot(aes(species, binary)) +
  geom_violin(fill = '#47704A') +
  geom_point(stat = 'identity', color = 'white') +
  labs(x = 'Species', y = 'Number of Features') +
  genTheme()


msWdf%>%
  filter(species != 'DOM',
         treatment == 'Unburned')%>%
  group_by(species, replicate)%>%
  summarize_if(is.numeric, sum)%>%
  ungroup()%>%
  mutate(logXic = log10(xic))%>%
  ggplot(aes(species, logXic)) +
  geom_violin(fill = '#47704A') +
  geom_point(stat = 'identity', color = 'white') +
  genTheme() +
  labs(y = bquote(Total ~feature ~intensity ~(log[10] ~TIC)), x = 'Species')
dev.off()

# MS -- Visualization - burned plan metabolites -------------------------------------------
# 9133 metabolites across all burned plants
burnUnburnMetabolites <- msWdf%>%
  filter(species != 'DOM')%>%
  mutate(binary = ifelse(xic > 0, 1, 0))%>%
  select(featureNumber, replicate, species, treatment, binary)%>%
  unique()%>%
  filter(binary == 1)


burnUnburnMetaboliteMeans <- burnUnburnMetabolites%>%
  group_by(featureNumber, replicate, species, treatment, binary)%>%
  summarize_if(is.numeric, mean)%>%
  ungroup()

# Count number of metabolites in burned plants
burnUnburnMetaboliteMeans%>%
  # filter(treatment == 'Burned')%>%
  pull(featureNumber)%>%
  unique()%>%
  length()


# In each plant, the fewest metabolite were found in unburned plants
# This suggests that burning increases the molecular diversity 
pdf('./darkRemin/plots/burnedVennDiagram.pdf', width = '10', height = '10')
ggVennDiagram(x = list(burnUnburnMetaboliteMeans%>% filter(species == "Haole koa", treatment == 'Unburned')%>% pull(featureNumber),
                       burnUnburnMetaboliteMeans%>% filter(species == "Haole koa", treatment == 'Burned')%>% pull(featureNumber)),
              category.names = c('unburned', 'burned')) +
  scale_fill_gradient(low = "#47704A", high = "#292F30")


ggVennDiagram(x = list(burnUnburnMetaboliteMeans%>% filter(species == "Guinea Grass", treatment == 'Unburned')%>% pull(featureNumber),
                       burnUnburnMetaboliteMeans%>% filter(species == "Guinea Grass", treatment == 'Burned')%>% pull(featureNumber)),
              category.names = c('unburned', 'burned')) +
  scale_fill_gradient(low = "#47704A", high = "#292F30")


ggVennDiagram(x = list(burnUnburnMetaboliteMeans%>% filter(species == "Milo", treatment == 'Unburned')%>% pull(featureNumber),
                       burnUnburnMetaboliteMeans%>% filter(species == "Milo", treatment == 'Burned')%>% pull(featureNumber)),
              category.names = c('unburned', 'burned')) +
  scale_fill_gradient(low = "#47704A", high = "#292F30")
dev.off()

pdf('./darkRemin/plots/burnUnburnFeatures.pdf', width = 8, height = 8)
burnUnburnMetabolites%>%
  filter(species != 'DOM')%>%
  group_by(species, treatment, replicate)%>%
  summarize_if(is.numeric, sum)%>%
  ungroup()%>%
  mutate(treatment = as.factor(treatment),
         treatment = fct_relevel(treatment, 'Unburned'))%>%
  ggplot(aes(treatment, binary, fill = treatment)) +
  facet_wrap(~species) +
  scale_fill_manual(values = c('#47704A', '#292F30')) +
  geom_violin() +
  geom_point(stat = 'identity', color = 'white') +
  genTheme() +
  labs(y = 'Number of Features', x = 'Treatment')


msWdf%>%
  filter(species != 'DOM')%>%
  group_by(species, treatment, replicate)%>%
  summarize_if(is.numeric, sum)%>%
  ungroup()%>%
  mutate(logXic = log10(xic),
         treatment = as.factor(treatment),
         treatment = fct_relevel(treatment, 'Unburned'))%>%
  ggplot(aes(treatment, logXic, fill = treatment)) +
  facet_wrap(~species) +
  scale_fill_manual(values = c('#47704A', '#292F30')) +
  geom_violin() +
  geom_point(stat = 'identity', color = 'white') +
  genTheme() +
  labs(y = bquote(Total ~feature ~intensity ~(log[10] ~TIC)), x = 'Treatment')
dev.off()


# MS -- stats - defining burned plant metabolites -------------------------
allPlantMetabolites <- burnUnburnMetaboliteMeans%>%
  pull(featureNumber)%>%
  unique()

burnedMetabolites <- burnUnburnMetaboliteMeans%>%
  filter(treatment == 'Burned')%>%
  pull(featureNumber)%>%
  unique()

ggBurned <- burnUnburnMetaboliteMeans%>%
  filter(treatment == 'Burned',
         species == 'Guinea Grass')%>%
  pull(featureNumber)%>%
  unique()

hkBurned <- burnUnburnMetaboliteMeans%>%
  filter(treatment == 'Burned',
         species == 'Haole koa')%>%
  pull(featureNumber)%>%
  unique()

miBurned <- burnUnburnMetaboliteMeans%>%
  filter(treatment == 'Burned',
         species == 'Milo')%>%
  pull(featureNumber)%>%
  unique()

# MS -- Visualizations - Diversity and evenness of plant metabolites --------
unburnedPlantDiversity <- msWdf%>%
  filter(species != 'DOM')%>%
  select(-c(network:logXic, collectionDate, experiment:timepoint, asin))%>%
  pivot_wider(names_from = 'featureNumber', values_from = 'ra')%>%
  group_by(species, uniqueID, replicate, treatment)%>%
  nest()%>%
  mutate(shannon = map(data, ~ diversity(.x, index = 'shannon')),
         specN = map(data, ~ rowSums(.x > 0, na.rm = TRUE)))%>%
  unnest(c(shannon, specN))%>%
  mutate(eveness = shannon/log(specN))


unburnedPlantDiversity%>%
  filter(treatment == 'Unburned')%>%
  ggplot(aes(species, eveness)) +
  geom_boxplot() +
  genTheme()

#Increased diversity of lower intensity features in guinea grass and milo
pdf('./darkRemin/plots/shannonDiversity.pdf', width = 8, height = 8)
unburnedPlantDiversity%>%
  mutate(treatment = as.factor(treatment),
         treatment = fct_relevel(treatment, 'Unburned'))%>%
  ggplot(aes(treatment, shannon, fill = treatment)) +
  facet_wrap(~species) +
  scale_fill_manual(values = c('#47704A', '#292F30')) +
  geom_violin() +
  geom_point(stat = 'identity', color = 'white') +
  genTheme() +
  labs(y = 'Shannon Diversity Index', x = 'Treatment')
dev.off()


# MS -- Stats - ANOVA Diversity, number and intensity of metabolites -------------------------------------
#Shannon diversity anova
shannonAov <- unburnedPlantDiversity%>%
  aov(shannon ~ species*treatment, data = .)%>%
  tidy()

#NumFeatures anova
numFeaturesAov <- burnUnburnMetabolites%>%
  filter(species != 'DOM')%>%
  group_by(species, treatment, replicate)%>%
  summarize_if(is.numeric, sum)%>%
  ungroup()%>%
  aov(binary ~ species*treatment, data = .)%>%
  tidy()

#feature intensity anova
featureIntensityAov<- msWdf%>%
  filter(species != 'DOM')%>%
  group_by(species, treatment, replicate)%>%
  summarize_if(is.numeric, sum)%>%
  ungroup()%>%
  mutate(logXic = log10(xic))%>%
  aov(logXic ~ species*treatment, data = .)%>%
  tidy()

#Combining all three of these and correcting for false discovery
combinedShannonFeaturesFdr <- shannonAov%>%
  filter(term != 'Residuals')%>%
  mutate(test = 'shannon')%>%
  bind_rows(numFeaturesAov%>%
              filter(term != 'Residuals')%>%
              mutate(test = 'numFeatures'),
            featureIntensityAov%>%
              filter(term != 'Residuals')%>%
              mutate(test = 'intensity'))%>%
  mutate(fdr = p.adjust(p.value, method = 'BH'))


# MS -- Stats - Tukey Diversity, number and intensity of metabolites --------
# compare species number of features
numFeaturesTukey <- burnUnburnMetabolites%>%
  filter(species != 'DOM',
         treatment == 'Unburned')%>%
  group_by(species, replicate)%>%
  summarize_if(is.numeric, sum)%>%
  ungroup()%>%
  aov(binary ~ species, data = .)%>%
  TukeyHSD()%>%
  tidy()

# shannon diversity by species
shannonTukeyFdr <- unburnedPlantDiversity%>%
  group_by(species)%>%
  nest()%>%
  mutate(data = map(data, ~ aov(shannon ~ treatment, data = .x)%>%
                      TukeyHSD()%>%
                      tidy()))%>%
  unnest(data)%>%
  mutate(test = 'shannon')

# number of features by species
numFeaturesTukeyFDR <- burnUnburnMetabolites%>%
  filter(species != 'DOM')%>%
  group_by(species, treatment, replicate)%>%
  summarize_if(is.numeric, sum)%>%
  ungroup()%>%
  group_by(species)%>%
  nest()%>%
  mutate(data = map(data, ~ aov(binary ~ treatment, data = .x)%>%
                      TukeyHSD()%>%
                      tidy()))%>%
  unnest(data)%>%
  mutate(test = 'numFeatures')

# feature intensity by species                
featureIntensityTukeyFdr <- msWdf%>%
  filter(species != 'DOM')%>%
  group_by(species, treatment, replicate)%>%
  summarize_if(is.numeric, sum)%>%
  ungroup()%>%
  mutate(logXic = log10(xic))%>%
  group_by(species)%>%
  nest()%>%
  mutate(data = map(data, ~ aov(logXic ~ treatment, data = .x)%>%
                      TukeyHSD()%>%
                      tidy()))%>%
  unnest(data)%>%
  mutate(test = 'intensity')


combinedTukeyFdr <- shannonTukeyFdr%>%
  bind_rows(numFeaturesTukeyFDR,
            featureIntensityAov)%>%
  mutate(fdr = p.adjust(adj.p.value, method = 'BH'))







# MS -- Visualizations - hierarchical clustering of burned and unburned plant metabolites --------------------------
burnUnburnHcaDf <- msWdf%>%
  filter(species != 'DOM')%>%
  select(-c(network:logXic, collectionDate, experiment:timepoint, ra, uniqueID))%>%
  group_by(featureNumber)%>%
  mutate(asin = zscore(asin))%>%
  pivot_wider(names_from = 'featureNumber', values_from = 'asin')%>%
  unite(sample, c('species', 'treatment', 'replicate'), sep = '_')%>%
  column_to_rownames(var = 'sample')


dendo <- pheatmap::pheatmap(burnUnburnHcaDf)$tree_row
dendo <- dendextend::rotate(dendo, order = c('Haole koa_Unburned_5','Haole koa_Unburned_4', 'Haole koa_Unburned_1','Haole koa_Unburned_3', 'Haole koa_Unburned_2',
                                             'Guinea Grass_Unburned_1', 'Guinea Grass_Burned_5', 'Guinea Grass_Unburned_2', 'Guinea Grass_Unburned_3','Guinea Grass_Unburned_4', 'Guinea Grass_Unburned_5',
                                             'Milo_Unburned_2', 'Milo_Unburned_4', 'Milo_Unburned_3', 'Milo_Unburned_1', 'Milo_Unburned_5',
                                             'Milo_Burned_1', 'Milo_Burned_4', 'Milo_Burned_5', 'Milo_Burned_3', 'Milo_Burned_2',
                                             'Haole koa_Burned_2', 'Haole koa_Burned_5', 'Haole koa_Burned_1', 'Haole koa_Burned_3', 'Haole koa_Burned_4',
                                             'Guinea Grass_Burned_1', 'Guinea Grass_Burned_3','Guinea Grass_Burned_2', 'Guinea Grass_Burned_4'))

annotations <- burnUnburnHcaDf%>%
  rownames_to_column(var = 'sample')%>%
  separate(sample, c('species', 'treatment', 'replicate'), sep = '_', remove = FALSE)%>%
  column_to_rownames(var = 'sample')%>%
  select(-c(3:ncol(.)))

annotationColors <- list(treatment = c('Unburned' = '#47704A', 'Burned' = '#292F30'),
                         species = c('Milo' = '#793E0E', 'Haole koa' = '#B4D699', 'Guinea Grass' = '#B19A04'))

burnUnburnClusterDendo<- pheatmap::pheatmap(burnUnburnHcaDf, cluster_rows = dendo, 
                                            color = brewer.pal(n = 9, name = "Greys"),
                                            annotation_color = annotationColors,
                                            annotation_row = annotations,
                                            angle_col = 45)

pdf('./darkRemin/plots/burnUnburnHCA.pdf', width = 15, height = 25)
burnUnburnClusterDendo
dev.off()





# MS -- Visualizations - NOSC, N, P of burned plants ----------------------
burnUnburnElementalComp <- msWdf%>%
  filter(species != 'DOM')%>%
  left_join(siriusRaw%>%
              select(featureNumber, C:P), by = 'featureNumber')%>%
  group_by(uniqueID, species, replicate, treatment)%>%
  mutate(p2c = P/C,
         n2c = N/C,
         o2c = O/C,
         h2c = H/C,
         propXic = xic/sum(xic),
         NOSC = (-((4*C + H - 3*N - 2*O + 5*P - 2*S)/C)+4),
         NOSC = ifelse(NOSC <= -4 | NOSC >= 4 , NA_real_, NOSC),
         # x = xic*C,
         # weight = x/sum(x, na.rm = TRUE),
         gCOX = (60.3) - 28.5*NOSC,
         weightN2c = n2c*propXic,
         weightP2c = p2c*propXic,
         weightO2c = o2c*propXic,
         weightH2c = h2c*propXic,
         weightNOSC = NOSC*propXic,
         weightGcox = gCOX*propXic)%>%
  filter(n2c < 1)%>%
  summarize_if(is.numeric, sum, na.rm = TRUE)%>%
  ungroup()%>%
  mutate(treatment = as.factor(treatment),
         treatment = fct_relevel(treatment, 'Unburned'))
  
pdf('./darkRemin/plots/burnUnburnO2cVsN2c.pdf', width = 15, height = 10)
burnUnburnElementalComp%>%
  ggplot(aes(weightO2c, weightN2c, color = treatment)) +
  # facet_wrap(~species) +
  # geom_violin() +
  geom_point(stat = 'identity', size = 10) +
  geom_point(aes(color = species), stat = 'identity', size = 5) +
  scale_color_manual(values = c('#47704A', '#292F30','#B19A04', '#B4D699',  '#793E0E')) +
  genTheme()
dev.off()

pdf('./darkRemin/plots/burnUnburnElementViolins.pdf', width = 8, height = 8)
burnUnburnElementalComp%>%
  ggplot(aes(treatment, weightN2c, fill = treatment)) +
  facet_wrap(~species) +
  scale_fill_manual(values = c('#47704A', '#292F30')) +
  geom_violin() +
  geom_point(stat = 'identity', color = 'white') +
  genTheme()


burnUnburnElementalComp%>%
  ggplot(aes(treatment, weightO2c, fill = treatment)) +
  facet_wrap(~species) +
  scale_fill_manual(values = c('#47704A', '#292F30')) +
  geom_violin() +
  geom_point(stat = 'identity', color = 'white') +
  genTheme() 

burnUnburnElementalComp%>%
  ggplot(aes(treatment, weightP2c, fill = treatment)) +
  facet_wrap(~species) +
  scale_fill_manual(values = c('#47704A', '#292F30')) +
  geom_violin() +
  geom_point(stat = 'identity', color = 'white') +
  genTheme() 

burnUnburnElementalComp%>%
  ggplot(aes(treatment, weightH2c, fill = treatment)) +
  facet_wrap(~species) +
  scale_fill_manual(values = c('#47704A', '#292F30')) +
  geom_violin() +
  geom_point(stat = 'identity', color = 'white') +
  genTheme() 
dev.off()

pdf('./darkRemin/plots/burnUnburnNOSC.pdf', width = 15, height = 10)
burnUnburnElementalComp%>%
  ggplot(aes(treatment, weightNOSC, fill = treatment)) +
  facet_wrap(~species) +
  scale_fill_manual(values = c('#47704A', '#292F30')) +
  geom_violin() +
  geom_point(stat = 'identity', color = 'white') +
  genTheme() 
dev.off()

# MS -- Stats - elemental Composition -------------------------------------
plantElementalCompAovDf <- burnUnburnElementalComp%>%
  select(uniqueID, species, replicate, treatment, weightN2c, weightP2c, weightO2c, weightH2c, weightNOSC)%>%
  pivot_longer(weightN2c:weightNOSC, names_to = 'responseVar', values_to = 'vals')

plantElementalCompAov <- plantElementalCompAovDf%>%
  group_by(responseVar)%>%
  nest()%>%
  mutate(aov = map(data, ~aov(vals ~ species*treatment, data = .x)%>%
                      tidy()%>%
                     filter(term != 'Residuals')))

plantElementalCompAov%>%
  unnest(aov)%>%
  ungroup()%>%
  mutate(fdr = p.adjust(p.value, method = 'BH'))%>%
  filter(fdr < 0.05)

plantElementalCompTukey <- plantElementalCompAovDf%>%
  filter(responseVar %in% c('weightN2c', 'weightO2c', 'weightNOSC'))%>%
  group_by(responseVar, species)%>%
  nest()%>%
  mutate(aov = map(data, ~aov(vals ~ treatment, data = .x)%>%
                     TukeyHSD()%>%
                     tidy()))

plantElementalCompTukey%>%
  unnest(aov)%>%
  ungroup()%>%
  mutate(fdr = p.adjust(adj.p.value, method = 'BH'))
  

#                                              Mass spec of remineralization bottles --------
# MS -- Visualizations - expectation for lability of dissolved metabolites at T0  --------
solubleMetaboliteElements <- msWdf%>%
  filter(species == 'DOM',
         timepoint == 'T0',
         featureNumber %in% allPlantMetabolites)%>%
  left_join(siriusRaw%>%
              select(featureNumber, C:P), by = 'featureNumber')%>%
  group_by(uniqueID, replicate, treatment, loading, timepoint)%>%
  mutate(p2c = P/C,
         n2c = N/C,
         o2c = O/C,
         h2c = H/C,
         propXic = xic/sum(xic),
         NOSC = (-((4*C + H - 3*N - 2*O + 5*P - 2*S)/C)+4),
         NOSC = ifelse(NOSC <= -4 | NOSC >= 4 , NA_real_, NOSC),
         # x = xic*C,
         # weight = x/sum(x, na.rm = TRUE),
         gCOX = (60.3) - 28.5*NOSC,
         weightN2c = n2c*propXic,
         weightP2c = p2c*propXic,
         weightO2c = o2c*propXic,
         weightH2c = h2c*propXic,
         weightNOSC = NOSC*propXic,
         weightGcox = gCOX*propXic)%>%
  ungroup()%>%
  group_by(uniqueID, replicate, treatment, loading, timepoint)%>%
  filter(n2c < 1)%>%
  summarize_if(is.numeric, sum, na.rm = TRUE)%>%
  ungroup()%>%
  mutate(treatment = as.factor(treatment),
         treatment = fct_relevel(treatment, 'Control', 'Inorganic', 'Unburned'))%>%
  left_join(startingNitrogen, by = c('treatment', 'loading' , 'replicate'))

pdf('./darkRemin/plots/solubleMetaboliteNOSC.pdf', width = 15, height = 10)
solubleMetaboliteElements%>%
  ggplot(aes(treatment, weightNOSC, fill = treatment)) +
  geom_violin() +
  geom_point(size = 6) +
  scale_fill_manual(values = treatmentColors) +
  genTheme()
dev.off()

pdf('./darkRemin/plots/solubleMetaboliteElements.pdf', width = 8, height = 10)
solubleMetaboliteElements%>%
  ggplot(aes(treatment, weightN2c, fill = treatment)) +
  geom_violin() +
  geom_point(size = 6) +
  scale_fill_manual(values = treatmentColors) +
  genTheme()

solubleMetaboliteElements%>%
  ggplot(aes(treatment, weightO2c, fill = treatment)) +
  geom_violin() +
  geom_point(size = 6) +
  scale_fill_manual(values = treatmentColors) +
  genTheme()

solubleMetaboliteElements%>%
  ggplot(aes(treatment, weightH2c, fill = treatment)) +
  geom_violin() +
  geom_point(size = 6) +
  scale_fill_manual(values = treatmentColors) +
  genTheme()

solubleMetaboliteElements%>%
  ggplot(aes(treatment, weightP2c, fill = treatment)) +
  geom_violin() +
  geom_point(size = 6) +
  scale_fill_manual(values = treatmentColors) +
  genTheme()
dev.off()

pdf('./darkRemin/plots/solubleMetaboliteXIC.pdf', width = 15, height = 10)
solubleMetaboliteElements%>%
  mutate(log10 = log10(xic))%>%
  ggplot(aes(loading, log10, color = treatment)) +
  geom_point(size = 6) +
  stat_summary(aes(group = treatment), fun = mean, geom = "line", linewidth = 3) +
  scale_color_manual(values = treatmentColors) +
  genTheme()
dev.off()


# MS -- Stats -- GAM soluble metabolites at T0 ----------------------------
solubleMetabolitesGAMdf <- solubleMetaboliteElements%>%
  filter(treatment != 'Control')%>%
  mutate(log10 = log10(xic),
         loading = as.numeric(loading),
         loadingLog = log10(loading),
         treatment = as.factor(as.character(treatment)),
         treatment = fct_relevel(treatment, 'Burned'))


# Running the three GAM models to check for fit
solubleGAM1 <-  gam(log10 ~ s(loadingLog, by = treatment, k = 7) + treatment,
                    data = solubleMetabolitesGAMdf, method = "REML")

solubleGAM2 <-  gam(log10 ~ s(loadingLog, k = 7) + treatment,
                    data = solubleMetabolitesGAMdf, method = "REML")

solubleGAM3 <-  gam(log10 ~ s(loadingLog, k = 7),
                    data = solubleMetabolitesGAMdf, method = "REML")

# Again the first model (most comlex) is the best fit
AIC(solubleGAM1, solubleGAM2, solubleGAM3)

# Checking that k is not too low and for normality in the data
# all looks good. The k-index is less than 1 which is not ideal but the p-value for residuals is > 0.05 so we are okay here
gam.check(solubleGAM1)

# Looking at the summarry of the GAM
# burned mean response does differ from unburned and inorganic p < 5.37e-5
# burned and unburned have quadratic relationships with laoding (Burned) edf = 2.384 p-value <2e-16, (Unburned) edf = 2.582 p-value <2e-16
summary(solubleGAM1)

anova.gam(solubleGAM1)

concrvity(solubleGAM1)

# MS -- Stats - GAM slope changes soluble metabolites at T0 -------------------
solubleMetabolitesd1 <- derivatives(solubleGAM1, type = "central", order = '1')

#This will identify where there are peaks or troughs in the slope (first derivative)
# So when there is a peak or a trough that means that the acceleration is direction is changing. ie. it was increasing and now it is decreasing.
solubleSlopeChanges <- solubleMetabolitesd1 %>%
  mutate(significant = .lower_ci > 0 | .upper_ci < 0) %>%
  group_by(.smooth) %>%
  mutate(difference = .derivative - lag(.derivative),
         slope_change = sign(difference) != lag(sign(difference)),
         loading = 10^loadingLog)%>%
  filter(slope_change == TRUE)

# MS -- Visualiztaion -- GAM solubleMetabolites ----------------------------------------
draw(solubleGAM1)

#Checking for overlap between the smooths
solubleMetabolitesSmoothDifferences <- difference_smooths(solubleGAM1, smooth = "s(loadingLog)", group_means = TRUE)

solubleMetabolitesSmoothDifferences%>%
  filter(.level_1 != 'Inorganic')%>%
  mutate(loading = 10^loadingLog,
         significant = .lower_ci > 0 | .upper_ci < 0)%>%
  filter(significant == FALSE)

# calculating the intercept and the smooths so that they can be mapped back onto the real data
#Since there are different intercepts for each smooth we have to calculate the offsets from the burned intercept
solubleMetabolitesCoefficients <- coef(solubleGAM1)

solubleMetaboliteBurnedIntercept <- solubleMetabolitesCoefficients[1]

solubleMetaboliteUnburnedIntercept <- solubleMetabolitesCoefficients["treatmentUnburned"]

solubleMetaboliteInorganicIntercept <- solubleMetabolitesCoefficients["treatmentInorganic"]



solubleMetaboliteSmooths <- smooth_estimates(solubleGAM1) %>%
  add_confint()%>%
  mutate(loading = 10^loadingLog,
         treatment_offset = case_when(treatment == "Burned"   ~ solubleMetaboliteBurnedIntercept,
                                      treatment == "Unburned" ~ solubleMetaboliteBurnedIntercept + solubleMetaboliteUnburnedIntercept,
                                      treatment == 'Inorganic' ~ solubleMetaboliteBurnedIntercept + solubleMetaboliteInorganicIntercept),
         .estimate  = .estimate  + treatment_offset,
         .lower_ci  = .lower_ci  + treatment_offset,
         .upper_ci  = .upper_ci  + treatment_offset)



# plotting the smooths for soluble Metabolites on raw data
pdf('./darkRemin/plots/solubleMetabolitesGAM.pdf', width = 15, height = 10)
solubleMetabolitesd1%>%
  ggplot(aes(10^loadingLog, .derivative, color = treatment)) +
  geom_line(aes(group = treatment), size = 3) +  
  geom_ribbon(aes(color = treatment, fill = treatment, ymin = .lower_ci, ymax = .upper_ci), alpha = 0.2, color = NA) +
  geom_vline(data = solubleSlopeChanges, aes(xintercept = loading, color = treatment), size = 2, linetype = 'dashed') +
  scale_x_log10(breaks = c(0.01, 0.05, 0.075, 0.1, 0.2, 0.4, 0.5)) +
  scale_color_manual(values = gamColors) +
  scale_fill_manual(values = gamColors) +
  genTheme() +
  labs(x = bquote(Loading ~(g ~mL^-1)), y = 'fʻ(Soluble Metabolites)' ) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 25),
        legend.position = 'None')

ggplot() +
  geom_point(data = solubleMetabolitesGAMdf, aes(x = loading, y = log10, color = treatment), size = 4) +
  geom_line(data = solubleMetaboliteSmooths, aes(x = loading, y = .estimate, color = treatment),
            size = 3) +  
  geom_ribbon(data = solubleMetaboliteSmooths, aes(x = loading, y = .estimate, color = treatment, fill = treatment, ymin = .lower_ci, ymax = .upper_ci), 
              alpha = 0.2, color = NA) +
  scale_x_log10(breaks = c(0.01, 0.05, 0.075, 0.1, 0.2, 0.4, 0.5)) +
  scale_color_manual(values = gamColors) +
  scale_fill_manual(values = gamColors) +
  genTheme() +
  labs(x = bquote(Loading ~(g ~mL^-1)), y = bquote(atop(Soluble ~Metabolite ~Intensity, ~(log[10] ~XIC)))) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 25),
        legend.position = 'None')

solubleMetabolitesSmoothDifferences%>%
  filter(.level_1 != 'Inorganic')%>%
  mutate(loading = 10^loadingLog)%>%
  ggplot(aes(loading, .diff, color = .level_2, fill = .level_2)) +
  geom_hline(yintercept = 0, size = 2, linetype = 'dashed') +
  geom_line(size = 3) +  
  geom_ribbon(aes(ymin = .lower_ci, ymax = .upper_ci),alpha = 0.2, color = NA) +
  scale_color_manual(values = diffColors) +
  scale_fill_manual(values = diffColors) +
  genTheme() +
  scale_x_log10(breaks = c(0.01, 0.05, 0.075, 0.1, 0.2, 0.4, 0.5)) +
  labs(x = bquote(Loading ~(g ~mL^-1)), y = 'Soluble Metabolite difference from Burned' ) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 25),
        legend.position = 'None')
dev.off()


# MS -- Stats - lmer elements between treatments at T0 --------------------------
solubleElementLmer <- solubleMetaboliteElements%>%
  select(replicate, treatment, loading, timepoint, weightNOSC, weightN2c, weightP2c, weightO2c, weightH2c)%>%
  pivot_longer(weightNOSC:weightH2c, names_to = 'variable', values_to = 'values')%>%
  filter(timepoint == 'T0')%>%
  group_by(variable)%>%
  nest()%>%
  mutate(lmer = map(data, ~lmer(values ~ treatment + (1|loading), data = .x)%>%
                      car::Anova()),
         emmeans = map(data, ~lmer(values ~ treatment + (1|loading), data = .x)%>%
           emmeans(pairwise ~ treatment, adjust = "tukey")%>%
             summary()%>%
             as.data.frame(.$contrasts)))
  

solubleElementLmer%>%
  unnest(lmer)%>%
  ungroup()%>%
  mutate(lmerFDR = p.adjust(`Pr(>Chisq)`, method = 'BH'))

solubleElementsReportTable <- solubleElementLmer%>%
  unnest(lmer)%>%
  ungroup()%>%
  mutate(lmerFDR = p.adjust(`Pr(>Chisq)`, method = 'BH'))%>%
  select(variable, Chisq, Df, `Pr(>Chisq)`, lmerFDR, emmeans)%>%
  unnest(emmeans)%>%
  ungroup()%>%
  mutate(emmeansFDR = p.adjust(p.value, method = 'BH'))

# MS -- Stats - lmer remineralization T0-TF ------------------------------
# Out of the 9,827 observed plant metabolites, 6,962 were observable at any concentration once dissolved in seawater
degradationLmer <- msWdf%>%
  filter(species == 'DOM',
         featureNumber %in% allPlantMetabolites)%>%
  group_by(featureNumber)%>%
  filter(sum(xic) > 0)%>%
  nest()%>%
  mutate(data = map(data, ~ lmer(asin ~ timepoint + (1|treatment) + (1|loading), data = .x)),
         pvals = map(data, ~ car::Anova(.x)%>%
                      .[['Pr(>Chisq)']]),
         direction = map(data, ~ coef(.x)))


# Need to identify which features are utilized by the microbial community from T0 to TF
degradationDirection <- degradationLmer%>%
  select(-c(data, pvals))%>%
  mutate(direction = map(direction, ~ .x[["treatment"]]%>%
                           rownames_to_column(var = 'treatment')))%>%
  unnest(direction)%>%
  filter(treatment %in% c('Unburned', 'Burned'))

degradationTest <- degradationDirection%>%
  mutate(direction = case_when(timepointTF < 0 ~ 'Decrease',
                               timepointTF >= 0 ~ 'Increase'))%>%
  select(featureNumber, direction)%>%
  unique()

decreasingFeatures <- degradationTest%>%
  filter(direction == 'Decrease')%>%
  pull(featureNumber)

increasingFeatures <- degradationTest%>%
  filter(direction == 'Increase')%>%
  pull(featureNumber)

# Filter to only features which change significantly
degradationPvalues <- degradationLmer%>%
  select(-c(data, direction))%>%
  unnest(pvals)%>%
  ungroup()%>%
  mutate(fdr = p.adjust(pvals, method = 'BH'))%>%
  filter(fdr < 0.05)

# 752 features significantly decrease from T0 to TF (10.8% of plant metabolites were labile)
sigDecrease <- degradationPvalues%>%
  filter(featureNumber %in% decreasingFeatures)%>%
  pull(featureNumber)

# 262 features significantly increase from T0 to TF
sigIncrease <- degradationPvalues%>%
  filter(featureNumber %in% increasingFeatures)%>%
  pull(featureNumber)




# MS -- Stats - counting how many of each plants metabolites were labile --------
#unburned metabolites
intersect(hk, sigDecrease)%>%
  length()

intersect(hkBurned, sigDecrease)%>%
  length()

intersect(gg, sigDecrease)%>%
  length()

intersect(ggBurned, sigDecrease)%>%
  length()


intersect(mi, sigDecrease)%>%
  length()

intersect(miBurned, sigDecrease)%>%
  length()

combined <- unique(c(hk, gg, mi))

combinedBurned <- unique(c(hkBurned, ggBurned, miBurned))



#Counting conglomerate number of plants
intersect(combined, sigDecrease)%>%
  length()

intersect(combinedBurned, sigDecrease)%>%
  length()

intersect(intersect(combinedBurned, combined), sigDecrease)%>%
  length()




# MS -- Visualizations - decreased xic in remin ---------------------------
reminWdf <- msWdf%>%
  filter(species == 'DOM',
         featureNumber %in% allPlantMetabolites)%>%
  left_join(siriusRaw%>%
              select(featureNumber, C:P), by = 'featureNumber')%>%
  mutate(activity = case_when(featureNumber %in% sigDecrease ~ 'labile',
                              featureNumber %in% sigIncrease ~ 'acumulite',
                              TRUE ~ 'recalcitrant'))%>%
  group_by(uniqueID, replicate, treatment, loading, activity, timepoint)%>%
  mutate(p2c = P/C,
         n2c = N/C,
         o2c = O/C,
         h2c = H/C,
         propXic = xic/sum(xic),
         NOSC = (-((4*C + H - 3*N - 2*O + 5*P - 2*S)/C)+4),
         NOSC = ifelse(NOSC <= -4 | NOSC >= 4 , NA_real_, NOSC),
         # x = xic*C,
         # weight = x/sum(x, na.rm = TRUE),
         gCOX = (60.3) - 28.5*NOSC,
         weightN2c = n2c*propXic,
         weightP2c = p2c*propXic,
         weightO2c = o2c*propXic,
         weightH2c = h2c*propXic,
         weightNOSC = NOSC*propXic,
         weightGcox = gCOX*propXic)%>%
  ungroup()

decreaseDf <- reminWdf%>%
  filter(activity == 'labile')%>%
  mutate(treatment = as.factor(treatment),
         treatment = fct_relevel(treatment, 'Control', 'Inorganic', 'Unburned'))%>%
  group_by(uniqueID, replicate, treatment, loading, timepoint)%>%
  summarize_if(is.numeric, sum)%>%
  ungroup()%>%
  # mutate(logXic = log10(xic))%>%
  select(treatment, timepoint, replicate, loading, xic)%>%
  pivot_wider(names_from = 'timepoint', values_from = xic)%>%
  mutate(deltaXic = T0-TF,
         logXic = log10(deltaXic),
         loading = as.numeric(loading))


pdf('./darkRemin/plots/individualPlantLabileDecrease.pdf', width = 15, height = 10)
decreaseDf%>%
  ggplot(aes(loading, logXic, color = treatment)) +
  geom_point(size = 6) +
  stat_summary(aes(group = treatment), fun = mean, geom = "line", linewidth = 3) +
  scale_color_manual(values = treatmentColors) +
  scale_x_log10() +
  # facet_wrap(~loading) +
  genTheme() +
  labs(y = bquote(atop('Decreased metabolite', 'intensity between timepoints')), x = 'Loading')

reminWdf%>%
  filter(activity == 'labile',
         featureNumber %in% hk | featureNumber %in% hkBurned)%>%
  mutate(treatment = as.factor(treatment),
         treatment = fct_relevel(treatment, 'Control', 'Inorganic', 'Unburned'))%>%
  group_by(uniqueID, replicate, treatment, loading, timepoint)%>%
  summarize_if(is.numeric, sum)%>%
  ungroup()%>%
  mutate(loading = as.numeric(loading))%>%
  select(treatment, timepoint, replicate, loading, xic)%>%
  pivot_wider(names_from = 'timepoint', values_from = xic)%>%
  mutate(deltaXic = T0-TF,
         logXic = log10(deltaXic))%>%
  ggplot(aes(loading, logXic, color = treatment)) +
  geom_point(size = 6) +
  stat_summary(aes(group = treatment), fun = mean, geom = "line", linewidth = 3) +
  scale_color_manual(values = treatmentColors) +
  scale_x_log10() +
  # facet_wrap(~loading) +
  genTheme() +
  labs(y = bquote(atop('Decreased metabolite', 'intensity between timepoints')), x = 'Loading')

reminWdf%>%
  filter(activity == 'labile',
         featureNumber %in% gg | featureNumber %in% ggBurned)%>%
  mutate(treatment = as.factor(treatment),
         treatment = fct_relevel(treatment, 'Control', 'Inorganic', 'Unburned'))%>%
  group_by(uniqueID, replicate, treatment, loading, timepoint)%>%
  summarize_if(is.numeric, sum)%>%
  ungroup()%>%
  mutate(loading = as.numeric(loading))%>%
  select(treatment, timepoint, replicate, loading, xic)%>%
  pivot_wider(names_from = 'timepoint', values_from = xic)%>%
  mutate(deltaXic = T0-TF,
         logXic = log10(deltaXic))%>%
  ggplot(aes(loading, logXic, color = treatment)) +
  geom_point(size = 6) +
  stat_summary(aes(group = treatment), fun = mean, geom = "line", linewidth = 3) +
  scale_color_manual(values = treatmentColors) +
  scale_x_log10() +
  # facet_wrap(~loading) +
  genTheme() +
  labs(y = bquote(atop('Decreased metabolite', 'intensity between timepoints')), x = 'Loading')

reminWdf%>%
  filter(activity == 'labile')%>%
  mutate(treatment = as.factor(treatment),
         treatment = fct_relevel(treatment, 'Control', 'Inorganic', 'Unburned'))%>%
  group_by(uniqueID, replicate, treatment, loading, timepoint)%>%
  summarize_if(is.numeric, sum)%>%
  ungroup()%>%
  mutate(loading = as.numeric(loading))%>%
  select(treatment, timepoint, replicate, loading, xic)%>%
  pivot_wider(names_from = 'timepoint', values_from = xic)%>%
  mutate(deltaXic = T0-TF,
         logXic = log10(deltaXic))%>%
  ggplot(aes(loading, logXic, color = treatment)) +
  geom_point(size = 6) +
  stat_summary(aes(group = treatment), fun = mean, geom = "line", linewidth = 3) +
  scale_color_manual(values = treatmentColors) +
  scale_x_log10() +
  # facet_wrap(~loading) +
  genTheme() +
  labs(y = bquote(atop('Decreased metabolite', 'intensity between timepoints')), x = 'Loading')
dev.off()


# MS -- Stats -- GAM of decreased xic in remin ----------------------------
decreaseGAMdf <- decreaseDf%>%
  filter(treatment != 'Control',
         !is.na(logXic))%>%
  mutate(loading = as.numeric(loading),
         loadingLog = log10(loading),
         treatment = as.factor(as.character(treatment)),
         treatment = fct_relevel(treatment, 'Burned'))


# Running the three GAM models to check for fit
decreaseGAM1 <-  gam(logXic ~ s(loadingLog, by = treatment, k = 7) + treatment,
                    data = decreaseGAMdf, method = "REML")

decreaseGAM2 <-  gam(logXic ~ s(loadingLog, k = 7) + treatment,
                    data = decreaseGAMdf, method = "REML")

decreaseGAM3 <-  gam(logXic ~ s(loadingLog, k = 7),
                    data = decreaseGAMdf, method = "REML")

# Again the first model (most comlex) is the best fit
AIC(decreaseGAM1, decreaseGAM2, decreaseGAM3)

# Checking that k is not too low and for normality in the data
# all looks good. The k-index is less than 1 which is not ideal but the p-value for residuals is > 0.05 so we are okay here
gam.check(decreaseGAM1)

# Looking at the summarry of the GAM
# burned mean response does differ from unburned and inorganic p < 6.01e-8
# burned has a linear relationships with laoding (Burned) edf = 1.576 p-value = 0.00126, (Unburned) is quadratic edf = 2.656 p-value < 2e-16
summary(decreaseGAM1)

anova.gam(decreaseGAM1)

concrvity(decreaseGAM1)

# MS -- Stats - GAM slope changes of decreased xic in remin-------------------
decreaseMetabolitesd1 <- derivatives(decreaseGAM1, type = "central", order = '1')

#This will identify where there are peaks or troughs in the slope (first derivative)
# So when there is a peak or a trough that means that the acceleration is direction is changing. ie. it was increasing and now it is decreasing.
decreaseSlopeChanges <- decreaseMetabolitesd1 %>%
  mutate(significant = .lower_ci > 0 | .upper_ci < 0) %>%
  group_by(.smooth) %>%
  mutate(difference = .derivative - lag(.derivative),
         slope_change = sign(difference) != lag(sign(difference)),
         loading = 10^loadingLog)%>%
  filter(slope_change == TRUE)


# MS -- Visualiztaion -- GAM decreassing metabolites ----------------------------------------
draw(decreaseGAM1)

#Checking for significant differences between the smooths
decreaseSmoothDifferences <- difference_smooths(decreaseGAM1, smooth = "s(loadingLog)", group_means = TRUE)


decreaseSmoothDifferences%>%
  filter(.level_1 != 'Inorganic')%>%
  mutate(loading = 10^loadingLog,
         significant = .lower_ci > 0 | .upper_ci < 0)%>%
  filter(significant == FALSE)


# calculating the intercept and the smooths so that they can be mapped back onto the real data
#Since there are different intercepts for each smooth we have to calculate the offsets from the burned intercept
decreaseCoefficientsGAM1 <- coef(decreaseGAM1)

decreaseBurnedIntercept <- decreaseCoefficientsGAM1[1]

decreaseUnburnedIntercept <- decreaseCoefficientsGAM1["treatmentUnburned"]

decreaseInorganicIntercept <- decreaseCoefficientsGAM1["treatmentInorganic"]



decreaseSmooths <- smooth_estimates(decreaseGAM1) %>%
  add_confint()%>%
  mutate(loading = 10^loadingLog,
         treatment_offset = case_when(treatment == "Burned"   ~ decreaseBurnedIntercept,
                                      treatment == "Unburned" ~ decreaseBurnedIntercept + decreaseUnburnedIntercept,
                                      treatment == 'Inorganic' ~ decreaseBurnedIntercept + decreaseInorganicIntercept),
         .estimate  = .estimate  + treatment_offset,
         .lower_ci  = .lower_ci  + treatment_offset,
         .upper_ci  = .upper_ci  + treatment_offset)



# plotting the smooths for SGR
pdf('./darkRemin/plots/decreaseReminGAM.pdf', width = 15, height = 10)
decreaseMetabolitesd1%>%
  ggplot(aes(10^loadingLog, .derivative, color = treatment)) +
  geom_line(aes(group = treatment), size = 3) +  
  geom_ribbon(aes(color = treatment, fill = treatment, ymin = .lower_ci, ymax = .upper_ci), alpha = 0.2, color = NA) +
  geom_vline(data = decreaseSlopeChanges, aes(xintercept = loading, color = treatment), size = 2, linetype = 'dashed') +
  scale_x_log10(breaks = c(0.01, 0.05, 0.075, 0.1, 0.2, 0.4, 0.5)) +
  scale_color_manual(values = gamColors) +
  scale_fill_manual(values = gamColors) +
  genTheme() +
  labs(x = bquote(Loading ~(g ~mL^-1)), y = 'fʻ(depleted metabolite intensity)' ) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 25),
        legend.position = 'None')


ggplot() +
  geom_point(data = decreaseGAMdf, aes(x = loading, y = logXic, color = treatment), size = 4) +
  geom_line(data = decreaseSmooths, aes(x = loading, y = .estimate, color = treatment),
            size = 3) +  
  geom_ribbon(data = decreaseSmooths, aes(x = loading, y = .estimate, color = treatment, fill = treatment, ymin = .lower_ci, ymax = .upper_ci), 
              alpha = 0.2, color = NA) +
  geom_vline(data = decreaseSlopeChanges, aes(xintercept = loading, color = treatment), size = 2, linetype = 'dashed') +
  scale_x_log10(breaks = c(0.01, 0.05, 0.075, 0.1, 0.2, 0.4, 0.5)) +

  scale_color_manual(values = gamColors) +
  scale_fill_manual(values = gamColors) +
  genTheme() +
  labs(x = bquote(Loading ~(g ~mL^-1)), y = bquote(atop('Decreased metabolite', 'intensity between timepoints'))) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 25),
        legend.position = 'None')

decreaseSmoothDifferences%>%
  filter(.level_1 != 'Inorganic')%>%
  mutate(loading = 10^loadingLog)%>%
  ggplot(aes(loading, .diff, color = .level_2, fill = .level_2)) +
  geom_hline(yintercept = 0, size = 2, linetype = 'dashed') +
  geom_line(size = 3) +  
  geom_ribbon(aes(ymin = .lower_ci, ymax = .upper_ci), alpha = 0.2, color = NA) +
  scale_color_manual(values = diffColors) +
  scale_fill_manual(values = diffColors) +
  genTheme() +
  scale_x_log10(breaks = c(0.01, 0.05, 0.075, 0.1, 0.2, 0.4, 0.5)) +
  labs(x = bquote(Loading ~(g ~mL^-1)), y = 'Depleated metabolite intensity difference from Burned' ) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 25),
        legend.position = 'None')
dev.off()


# MS -- Stats - regression -- ratio of soluble metabolites to decreased metabolites --------
ratioGamdf <- decreaseGAMdf%>%
  select(treatment, replicate, loading, loadingLog, logXic)%>%
  rename(decreaseLog = logXic)%>%
  left_join(solubleMetabolitesGAMdf%>%
              select(replicate, treatment, loading, log10)%>%
              rename(solubleLog = log10),
            by = c('treatment', 'replicate', 'loading'))


ratioGamdf%>%
  group_by(treatment)%>%
  nest()%>%
  mutate(data = map(data, ~ lm(decreaseLog ~ solubleLog, data = .x)%>%
                                 summary()),
                    fullSum = map(data, ~tidy(.x)%>%
                                    filter(term == 'solubleLog')),
                    r2 = map(data, ~.x$r.squared),
                    df = map(data, ~.x$df[[2]]))%>%
           unnest(c(fullSum, df, r2))%>%
           ungroup()%>%
           mutate(FDR = p.adjust(p.value, method = 'BH'))


# MS -- Visualization - regression of soluble vs decreased metabolites --------
pdf('./darkRemin/plots/solubleVsLabile.pdf', width = 15, height = 10)
ratioGamdf%>%
  ggplot(aes(solubleLog, decreaseLog, color = treatment)) +
  geom_smooth(aes(group = treatment), method = 'lm', size = 3) +
  geom_point(size = 2) +
  scale_color_manual(values = gamColors) +
  scale_fill_manual(values = gamColors) +
  genTheme() +
  labs(y = 'Intensity of metabolites degraded', x = 'Intensity of soluble metabolites') +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 25),
        legend.position = 'None')
dev.off()

# MS -- Stats - decreased SAMPLE intensity explained by elements and NOSC ----------
decreaseVsElements <- decreaseDf%>%
  select(treatment, replicate, loading, logXic)%>%
  left_join(solubleMetaboliteElements%>%
              filter(timepoint == 'T0')%>%
              select(uniqueID, replicate, treatment, loading, weightNOSC, weightN2c, weightP2c, weightH2c, weightO2c)%>%
              mutate(loading = as.numeric(loading)),
            by = c('treatment', 'replicate', 'loading'))%>%
  filter(!is.na(logXic))
  

lmTest <- lm(logXic ~ weightNOSC + weightN2c + weightP2c + weightH2c + weightO2c, data = decreaseVsElements)

# Using dredge for parameterization
# AICc < 2 to select parameters to use
options(na.action = na.fail)
MuMIn::dredge(lmTest)

lm(logXic ~ weightNOSC + weightN2c + weightP2c + weightH2c + weightO2c, data = decreaseVsElements)%>%
  summary()


# MS -- Stats - decreased METABOLITE intensity explained by element --------
decreaseMetabolites <- reminWdf%>%
  filter(activity == 'labile')%>%
  mutate(treatment = as.factor(treatment),
         treatment = fct_relevel(treatment, 'Control', 'Inorganic', 'Unburned'))%>%
  select(treatment, featureNumber, timepoint, replicate, loading, xic)%>%
  pivot_wider(names_from = 'timepoint', values_from = xic)%>%
  mutate(deltaXic = T0-TF,
         logXic = log10(deltaXic + 1))%>%
  filter(!is.na(logXic))


modelingMetaboliteLability <- msWdf%>%
  filter(species == 'DOM',
         timepoint == 'T0',
         featureNumber %in% allPlantMetabolites)%>%
  left_join(siriusRaw%>%
              select(featureNumber, C:P), by = 'featureNumber')%>%
  group_by(uniqueID, replicate, treatment, loading, timepoint)%>%
  mutate(p2c = P/C,
         n2c = N/C,
         o2c = O/C,
         h2c = H/C,
         propXic = xic/sum(xic),
         NOSC = (-((4*C + H - 3*N - 2*O + 5*P - 2*S)/C)+4),
         NOSC = ifelse(NOSC <= -4 | NOSC >= 4 , NA_real_, NOSC),
         # x = xic*C,
         # weight = x/sum(x, na.rm = TRUE),
         gCOX = (60.3) - 28.5*NOSC,
         weightN2c = n2c*propXic,
         weightP2c = p2c*propXic,
         weightO2c = o2c*propXic,
         weightH2c = h2c*propXic,
         weightNOSC = NOSC*propXic,
         weightGcox = gCOX*propXic)%>%
  ungroup()%>%
  group_by(uniqueID, replicate, treatment, loading, timepoint)%>%
  filter(n2c < 1)%>%
  select(-logXic)%>%
  inner_join(decreaseMetabolites,
             by = c('featureNumber', 'treatment', 'replicate', 'loading'))

metabolitelmTest <- lm(logXic ~ weightNOSC + weightN2c + weightP2c + weightH2c + weightO2c, data = modelingMetaboliteLability)

# Using dredge for parameterization
# AICc < 2 to select parameters to use
MuMIn::dredge(metabolitelmTest)

lm(logXic ~ weightNOSC + weightN2c + weightP2c + weightH2c + weightO2c, data = modelingMetaboliteLability)%>%
  summary()

# MS -- Visualization - proportion of soluble xic that is labile ----------------------------
reminWdf%>%
  group_by(uniqueID, replicate, treatment, loading, timepoint)%>%
  mutate(ra = xic/sum(xic))%>%
  ungroup()%>%
  group_by(uniqueID, replicate, treatment, loading, timepoint, activity)%>%
  summarize_if(is.numeric, sum)%>%
  ungroup()%>%
  filter(timepoint == 'T0',
         activity == 'labile')%>%
  mutate(logXic = log10(xic))%>%
  ggplot(aes(loading, logXic, color = treatment)) +
  geom_point(size = 6) +
  stat_summary(aes(group = treatment), fun = mean, geom = "line", linewidth = 3) +
  scale_color_manual(values = treatmentColors) +
  # facet_wrap(~loading) +
  genTheme()


# MS -- Visualizations - labile vs specific growth rate --------------------------------------
pdf('./darkRemin/plots/reminLabileVsSgr.pdf', width = 12, height = 10)
reminWdf%>%
  filter(activity == 'labile')%>%
  mutate(treatment = as.factor(treatment),
         treatment = fct_relevel(treatment, 'Control', 'Inorganic', 'Unburned'))%>%
  group_by(uniqueID, replicate, treatment, loading, timepoint)%>%
  summarize_if(is.numeric, sum)%>%
  ungroup()%>%
  # mutate(logXic = log10(xic))%>%
  select(treatment, timepoint, replicate, loading, xic)%>%
  pivot_wider(names_from = 'timepoint', values_from = xic)%>%
  mutate(deltaXic = T0-TF,
         logDeltaXic = log10(deltaXic))%>%
  left_join(sgrDf%>%
              mutate(replicate = as.character(replicate)), by = c('replicate', 'loading', 'treatment'))%>%
  group_by(treatment, loading)%>%
  mutate(n = 1,
         n = sum(n),
         xerr = sd(logDeltaXic)/sqrt(n),
         yerr = sd(sgr)/sqrt(n))%>%
  summarize_if(is.numeric, mean, na.rm = TRUE)%>%
  ungroup()%>%
  unite(color, c(treatment, loading), sep = '_', remove = FALSE)%>%
  ggplot(aes(logDeltaXic, sgr, color = treatment)) +
  stat_summary(aes(group = treatment), fun = mean, geom = "line", linewidth = 3) +
  scale_color_manual(values = treatmentColors) +
  geom_point(aes(color = color), size = 6) +
  scale_color_manual(values = c(treatmentColors, fullGradient5)) +
  geom_errorbar(aes(ymin = sgr - yerr, ymax = sgr + yerr), linewidth = 2) +
  geom_errorbarh(aes(xmin = logDeltaXic - xerr, xmax = logDeltaXic + xerr), linewidth = 2) +
  # facet_wrap(~loading) +
  genTheme() +
  labs(y = 'specific growth rate', x = 'Decreased metabolite intensity between timepoints') +
  theme(legend.position = 'None')
dev.off()



# MS -- Stats - regression - oxygen depletion vs decreasing labile meta --------
oxDecreasedf <- oxGamDf%>%
  select(treatment, log10Slope, logLoading, log10Slope)%>%
  rename(loadingLog = logLoading)%>%
  left_join(decreaseGAMdf%>%
              select(treatment, loading, logXic, loadingLog)%>%
              group_by(treatment, loading, loadingLog)%>%
              summarize_if(is.numeric, mean)%>%
              ungroup(),
            by = c('loadingLog', 'treatment'))

oxDecreasedf%>%
  group_by(treatment)%>%
  nest()%>%
  mutate(data = map(data, ~lm(logXic ~ log10Slope, data = .x)%>%
                      summary()),
         fullSum = map(data, ~tidy(.x)%>%
                         filter(term == 'log10Slope')),
         r2 = map(data, ~.x$r.squared),
         df = map(data, ~.x$df[[2]]))%>%
  unnest(c(fullSum, df, r2))%>%
  ungroup()%>%
  mutate(FDR = p.adjust(p.value, method = 'BH'))


# MS -- Visualizations - regression - oxygen depletion vs decreasing labile meta --------
oxDecreaseInrganic <- oxDecreasedf%>%
  filter(treatment == 'Inorganic')

pdf('./darkRemin/plots/oxygenVsmetaboliteDepletion.pdf', width = 15, height = 10)
oxDecreasedf%>%
  filter(treatment != 'Inorganic')%>%
  ggplot(aes(log10Slope, logXic, color = treatment)) +
  geom_smooth(aes(group = treatment), method = 'lm', size = 3) +
  geom_point(size = 2) +
  geom_smooth(data = oxDecreaseInrganic, aes(group = treatment), method = 'lm', se = FALSE, size = 3, linetype = 'dashed') +
  geom_point(data = oxDecreaseInrganic, size = 2) +
  scale_color_manual(values = gamColors) +
  scale_fill_manual(values = gamColors) +
  genTheme() +
  labs(y = 'Depletion of Metabolite intensity', x = 'Oxygen utilization rate') +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 25),
        legend.position = 'None')
dev.off()

  

# MS -- Visualization -- psuedo Metabolite utilization efficiency ---------------
pdf('./darkRemin/plots/psuedoMicrobialGrowthEfficiency.pdf', width = 15, height = 10)
reminWdf%>%
  filter(activity == 'labile')%>%
         # treatment != 'Inorganic')%>%
  mutate(treatment = as.factor(treatment),
         treatment = fct_relevel(treatment, 'Control', 'Inorganic', 'Unburned'))%>%
  group_by(uniqueID, replicate, treatment, loading, timepoint)%>%
  summarize_if(is.numeric, sum)%>%
  ungroup()%>%
  select(treatment, timepoint, replicate, loading, xic)%>%
  pivot_wider(names_from = 'timepoint', values_from = xic)%>%
  mutate(deltaXic = T0-TF,
         logDeltaXic = log10(deltaXic))%>%
  left_join(sgrDf%>%
              mutate(replicate = as.character(replicate)), by = c('replicate', 'loading', 'treatment'))%>%
  mutate(growthEfficiency = sgr/deltaXic)%>%
  ggplot(aes(loading, growthEfficiency, color = treatment)) +
  geom_point(stat = 'identity', size = 5) +
  stat_summary(aes(group = treatment), fun = mean, geom = "line", linewidth = 3) +
  # scale_color_manual(values = c('#00D1FF', '#47704A', '#292F30')) +
  scale_color_manual(values = treatmentColors) +
  scale_y_log10() +
  genTheme() +
  labs(x = bquote(Loading ~(g ~mL^-1)), y = bquote(atop('Metabolite Utilization Efficiency (MUE)', frac(paste(Delta, ' Specific growth rate'), 
                                                                                            paste(Delta, ' metabolite utilization'))))) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 25))
dev.off()


# MS -- Stats - GAM metabolite utilization efficiency ---------------------------
cueGAMdf <- reminWdf%>%
  filter(activity == 'labile')%>%
  # treatment != 'Inorganic')%>%
  mutate(treatment = as.factor(treatment),
         treatment = fct_relevel(treatment, 'Control', 'Inorganic', 'Unburned'))%>%
  group_by(uniqueID, replicate, treatment, loading, timepoint)%>%
  summarize_if(is.numeric, sum)%>%
  ungroup()%>%
  select(treatment, timepoint, replicate, loading, xic)%>%
  pivot_wider(names_from = 'timepoint', values_from = xic)%>%
  mutate(deltaXic = T0-TF,
         logDeltaXic = log10(deltaXic))%>%
  left_join(sgrDf%>%
              mutate(replicate = as.character(replicate)), by = c('replicate', 'loading', 'treatment'))%>%
  mutate(growthEfficiency = sgr/deltaXic)%>%
  filter(treatment != 'Control')%>%
  mutate(loading = as.numeric(loading),
         loadingLog = log10(loading),
         logGrowth = log10(growthEfficiency),
         treatment = as.factor(as.character(treatment)),
         treatment = fct_relevel(treatment, 'Burned'))%>%
  filter(!is.na(logGrowth))


# Running the three GAM models to check for fit
cueGAM1 <-  gam(logGrowth ~ s(loadingLog, by = treatment, k = 7) + treatment,
                     data = cueGAMdf, method = "REML")

cueGAM2 <-  gam(logGrowth ~ s(loadingLog, k = 7) + treatment,
                     data = cueGAMdf, method = "REML")

cueGAM3 <-  gam(logGrowth ~ s(loadingLog, k = 7),
                     data = cueGAMdf, method = "REML")

# Again the first model (most comlex) is the best fit
AIC(cueGAM1, cueGAM2, cueGAM3)

# Checking that k is not too low and for normality in the data
# all looks good. The k-index is less than 1 which is not ideal but the p-value for residuals is > 0.05 so we are okay here
gam.check(cueGAM1)

# Looking at the summarry of the GAM
# burned mean response does differ from unburned and inorganic p < 1.54e-7
# burned has a linear relationships with laoding (Burned) edf = 1 p-value = 0.00555, (Unburned) is quadratic edf = 2.658 p-value < 2e-16
summary(cueGAM1)

concrvity(cueGAM1, full = FALSE)


# MS -- Stats - GAM slope changes metabolite utilization efficiency -------------------
cued1 <- derivatives(cueGAM1, type = "central", order = '1', n = 80)

#This will identify where there are peaks or troughs in the slope (first derivative)
# So when there is a peak or a trough that means that the acceleration is direction is changing. ie. it was increasing and now it is decreasing.
cueSlopeChanges <- cued1 %>%
  mutate(significant = .lower_ci > 0 | .upper_ci < 0) %>%
  group_by(.smooth) %>%
  mutate(difference = .derivative - lag(.derivative),
         slope_change = sign(difference) != lag(sign(difference)),
         loading = 10^loadingLog)%>%
  filter(slope_change == TRUE)

# MS -- Visualiztaion -- GAM solubleMetabolites ----------------------------------------
draw(cueGAM1)

cueSmoothDifferences<- difference_smooths(cueGAM1, smooth = "s(loadingLog)",  group_means = TRUE)

cueSmoothDifferences%>%
  filter(.level_1 != 'Inorganic')%>%
  mutate(loading = 10^loadingLog,
         significant = .lower_ci > 0 | .upper_ci < 0)%>%
  filter(significant == FALSE)


# calculating the intercept and the smooths so that they can be mapped back onto the real data
#Since there are different intercepts for each smooth we have to calculate the offsets from the burned intercept
cueCoefficientsGAM1 <- coef(cueGAM1)

cueBurnedIntercept <- cueCoefficientsGAM1[1]

cueUnburnedIntercept <- cueCoefficientsGAM1["treatmentUnburned"]

cueInorganicIntercept <- cueCoefficientsGAM1["treatmentInorganic"]



cueSmooths <- smooth_estimates(cueGAM1) %>%
  add_confint()%>%
  mutate(loading = 10^loadingLog,
         treatment_offset = case_when(treatment == "Burned"   ~ cueBurnedIntercept,
                                      treatment == "Unburned" ~ cueBurnedIntercept + cueUnburnedIntercept,
                                      treatment == 'Inorganic' ~ cueBurnedIntercept + cueInorganicIntercept),
         .estimate  = .estimate  + treatment_offset,
         .lower_ci  = .lower_ci  + treatment_offset,
         .upper_ci  = .upper_ci  + treatment_offset)



# plotting the smooths for SGR
pdf('./darkRemin/plots/cueGAM.pdf', width = 15, height = 10)
cued1%>%
  ggplot(aes(10^loadingLog, .derivative, color = treatment)) +
  geom_line(aes(group = treatment), size = 3) +  
  geom_ribbon(aes(color = treatment, fill = treatment, ymin = .lower_ci, ymax = .upper_ci), alpha = 0.2, color = NA) +
  geom_vline(data = cueSlopeChanges, aes(xintercept = loading, color = treatment), size = 2, linetype = 'dashed') +
  scale_x_log10(breaks = c(0.01, 0.05, 0.075, 0.1, 0.2, 0.4, 0.5)) +
  scale_color_manual(values = gamColors) +
  scale_fill_manual(values = gamColors) +
  genTheme() +
  labs(x = bquote(Loading ~(g ~mL^-1)), y = 'fʻ(Metabolite utilization rate)' ) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 25),
        legend.position = 'None')

ggplot() +
  geom_point(data = cueGAMdf, aes(x = loading, y = logGrowth, color = treatment), size = 4) +
  geom_line(data = cueSmooths, aes(x = loading, y = .estimate, color = treatment),
            size = 3) +  
  geom_ribbon(data = cueSmooths, aes(x = loading, y = .estimate, color = treatment, fill = treatment, ymin = .lower_ci, ymax = .upper_ci), 
              alpha = 0.2, color = NA) +
  scale_x_log10(breaks = c(0.01, 0.05, 0.075, 0.1, 0.2, 0.4, 0.5)) +
  scale_color_manual(values = gamColors) +
  scale_fill_manual(values = gamColors) +
  genTheme() +
  labs(x = bquote(Loading ~(g ~mL^-1)), y = bquote(atop('Metabolite Utilization Efficiency (MUE)', ~log[10] ~frac(paste(Delta, ' Specific growth rate'), 
                                                                                                    paste(Delta, ' metabolite utilization'))))) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 25),
        legend.position = 'None')

cueSmoothDifferences%>%
  filter(.level_1 != 'Inorganic')%>%
  mutate(loading = 10^loadingLog)%>%
  ggplot(aes(loading, .diff, color = .level_2, fill = .level_2)) +
  geom_hline(yintercept = 0, size = 2, linetype = 'dashed') +
  geom_line(size = 3) +  
  geom_ribbon(aes(ymin = .lower_ci, ymax = .upper_ci),alpha = 0.2, color = NA) +
  scale_color_manual(values = diffColors) +
  scale_fill_manual(values = diffColors) +
  genTheme() +
  scale_x_log10(breaks = c(0.01, 0.05, 0.075, 0.1, 0.2, 0.4, 0.5)) +
  labs(x = bquote(Loading ~(g ~mL^-1)), y = 'Metabolite utilization rate difference from Burned' ) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 25),
        legend.position = 'None')
dev.off()

# MS -- Visualizations - changing elemental composition of bottles --------
elementState <- reminWdf%>%
  group_by(uniqueID, replicate, treatment, loading, timepoint, activity)%>%
  filter(n2c < 1)%>%
  summarize_if(is.numeric, sum, na.rm = TRUE)%>%
  ungroup()%>%
  mutate(treatment = as.factor(treatment),
         treatment = fct_relevel(treatment, 'Control', 'Inorganic', 'Unburned'))

elementState%>%
  filter(timepoint == 'T0',
         activity != 'acumulite',
         loading %in% c(0.01, 0.1),
         treatment != 'Inorganic')%>%
  mutate(loading = as.factor(loading),
         loading = fct_relevel(loading, '0.01', '0.1'))%>%
  ggplot(aes(loading, weightO2c, fill = treatment)) +
  scale_fill_manual(values = unburnBurnColors) +
  geom_violin() +
  geom_point(color = 'white') +
  facet_wrap(~activity, ncol = 2) +
  genTheme()

elementState%>%
  filter(timepoint == 'T0',
         activity == 'labile',
         loading %in% c(0, 0.01, 0.1))%>%
  mutate(loading = as.factor(loading),
        loading = fct_relevel(loading, '0', '0.01', '0.1'))%>%
  ggplot(aes(loading, weightN2c, fill = treatment)) +
  scale_fill_manual(values = treatmentColors) +
  geom_violin() +
  geom_point(color = 'white') +
  facet_wrap(~activity, ncol = 2) +
  genTheme()

elementState%>%
  filter(timepoint == 'T0',
         activity == 'labile',
         loading %in% c(0, 0.01, 0.1))%>%
  mutate(loading = as.factor(loading),
         loading = fct_relevel(loading, '0', '0.01', '0.1'))%>%
  ggplot(aes(loading, weightO2c, fill = treatment)) +
  scale_fill_manual(values = treatmentColors) +
  geom_violin() +
  geom_point(color = 'white') +
  facet_wrap(~activity, ncol = 2) +
  genTheme()

elementState%>%
  filter(timepoint == 'T0',
         activity == 'labile',
         loading %in% c(0, 0.01, 0.1))%>%
  mutate(loading = as.factor(loading),
         loading = fct_relevel(loading, '0', '0.01', '0.1'))%>%
  ggplot(aes(loading, weightP2c, fill = treatment)) +
  scale_fill_manual(values = treatmentColors) +
  geom_violin() +
  geom_point(color = 'white') +
  facet_wrap(~activity, ncol = 2) +
  genTheme()

elementState%>%
  filter(timepoint == 'T0',
         activity == 'labile',
         loading %in% c(0, 0.01, 0.1))%>%
  mutate(loading = as.factor(loading),
         loading = fct_relevel(loading, '0', '0.01', '0.1'))%>%
  ggplot(aes(loading, weightH2c, fill = treatment)) +
  scale_fill_manual(values = treatmentColors) +
  geom_violin() +
  geom_point(color = 'white') +
  facet_wrap(~activity, ncol = 2) +
  genTheme()









# MS -- Visualizations -- degraded metabolite structures ------------------
decreasedStructures <- reminWdf%>%
  filter(activity == 'labile')%>%
  mutate(treatment = as.factor(treatment),
         treatment = fct_relevel(treatment, 'Control', 'Inorganic', 'Unburned'))%>%
  left_join(classyFireDf, by = 'featureNumber')

decreasedStructures%>%
  filter(timepoint == 'T0')%>%
  select(replicate, treatment, loading, timepoint, collectionDate, superclass, xic)%>%
  group_by(replicate, treatment, loading, timepoint, collectionDate, superclass)%>%
  summarize_if(is.numeric, sum, na.rm = TRUE)%>%
  ungroup()%>%
  mutate(treatment = as.factor(treatment),
         treatment = fct_relevel(treatment, 'Control', 'Inorganic', 'Unburned'))%>%
  ggplot(aes(treatment, xic, fill = treatment)) +
  geom_violin() +
  geom_point(color = 'white') +
  scale_fill_manual(values = treatmentColors) +
  facet_wrap(~superclass, scales = 'free_y') +
  genTheme() +
  scale_y_log10()
    
  
decreasedStructures%>%
  filter(timepoint == 'T0')%>%
  group_by(uniqueID, replicate, treatment, loading, timepoint, activity, superclass)%>%
  filter(n2c < 1)%>%
  summarize_if(is.numeric, sum, na.rm = TRUE)%>%
  ungroup()%>%
  ggplot(aes(treatment, weightNOSC, fill = treatment)) +
  scale_fill_manual(values = treatmentColors) +
  geom_violin() +
  geom_point(color = 'white') +
  # scale_y_log10() +
  facet_wrap(~superclass, scales = 'free_y') +
  genTheme() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 9))


# #                                              16s Amplicon analysis --------

# 16s - Cleaning -- minimum removal ----------------------------------------------------------------
asvUnclean <- asvRaw%>%
  pivot_longer(2:ncol(.), names_to = 'uniqueID', values_to = 'reads')%>%
  left_join(asvTaxonomy%>%
              unite(taxonomy, c('Kingdom', 'Phylum', 'Class', 'Order', 'Family', 'Genus', 'Species', 'Species_exact', 'ASV_ID'), remove = FALSE, sep = ';')%>%
              select(ASV_ID, taxonomy),
            by = 'ASV_ID')%>%
  select(uniqueID, taxonomy, reads)%>%
  filter(uniqueID %like% 'Py%')%>%
  left_join(asvMetadata, by = 'uniqueID')%>%
  separate(sampleCode, c('experiment', 'treatment', 'loading', 'replicate', 'timepoint'), sep = '_')%>%
  mutate(treatment = case_when(treatment == 'I' ~ 'Inorganic',
                               treatment == 'C' ~ 'Control',
                               treatment == 'B' ~ 'Burned',
                               treatment == 'U' ~ 'Unburned',
                               treatment == 'S' ~ 'Seawater'))%>%
  group_by(taxonomy)%>%
  filter(sum(reads > 0) >= 3)%>%
  ungroup()%>%
  group_by(uniqueID)%>%
  mutate(ra = reads/sum(reads))%>%
  ungroup()



asvWdf <- asvUnclean%>%
  select(-reads)%>%
  group_by(taxonomy, treatment, loading, replicate, timepoint)%>%
  summarize_if(is.numeric, sum, na.rm = TRUE)%>%
  ungroup()%>%
  mutate(asin = asin(sqrt(ra)))

asvUnclean%>%
  pull(taxonomy)%>%
  unique()%>%
  length()

asvTF <- asvWdf%>%
  filter(timepoint != 'T0',
         treatment != 'Seawater')%>%
  separate(taxonomy, c('Kingdom', 'Phylum', 'Class', 'Order', 'Family', 'Genus', 'Species', 'Species_exact', 'ASV_ID'), 
           remove = FALSE, sep = ';')

# 16s - Visualization -- asv PCoA -------------------------------------------------
seawaterPcoa <- asvWdf%>%
  select(taxonomy, treatment, loading, replicate, timepoint, asin)%>%
  unite(sample, c('treatment', 'loading', 'replicate', 'timepoint'), sep = '_')%>%
  pivot_wider(names_from = 'taxonomy', values_from = asin)%>%
  column_to_rownames(var = 'sample')%>%
  vegdist()%>%
  pcoa()


pdf('./darkRemin/plots/16sSeawaterPCoA.pdf', width = 15, height = 10)
seawaterPcoa$vectors%>%
  as.data.frame()%>%
  rownames_to_column(var = "sample")%>%
  separate(sample, c('treatment', 'loading', 'replicate', 'timepoint'), sep = '_')%>%
  mutate(treatment = as.factor(treatment),
         treatment = fct_relevel(treatment, 'Control', 'Inorganic', 'Unburned', 'Burned'))%>%
  ggplot(., aes(x = Axis.1, y = Axis.2, color = treatment, shape = timepoint)) +
  geom_point(size = 8) +
  scale_color_manual(values = c(treatmentColors, 'deepskyblue4')) +
  theme(
    panel.background = element_rect(fill = "transparent"), # bg of the panel
    plot.background = element_rect(fill = "transparent", color = NA), # bg of the plot
    panel.grid.major.y = element_line(size = 0.2, linetype = 'solid',colour = "gray"), # get rid of major grid
    panel.grid.major.x = element_line(size = 0.2, linetype = 'solid',colour = "gray"), # get rid of minor grid
    legend.background = element_rect(fill = "transparent"), # get rid of legend bg
    legend.box.background = element_rect(fill = "transparent"), # get rid of legend panel bg
    legend.text = element_text(face = "italic"),
    axis.text = element_text(size = 25),
    axis.title = element_text(size = 25)) +
  xlab(str_c("Axis 1", " (", round(seawaterPcoa$values$Relative_eig[1], digits = 4)*100, "%)", sep = "")) +
  ylab(str_c("Axis 2", " (", round(seawaterPcoa$values$Relative_eig[2], digits = 4)*100, "%)", sep = ""))
dev.off()


#Without the seawater samples that were used for the oxygen testing
asvPcoaDf <- asvWdf%>%
  filter(treatment != 'Seawater')%>%
  select(taxonomy, treatment, loading, replicate, timepoint, asin)%>%
  unite(sample, c('treatment', 'loading', 'replicate', 'timepoint'), sep = '_')%>%
  pivot_wider(names_from = 'taxonomy', values_from = asin)%>%
  column_to_rownames(var = 'sample')%>%
  vegdist()%>%
  pcoa()


pdf('./darkRemin/plots/16sPcoa.pdf', width = 15, height = 10)
asvPcoaDf$vectors%>%
  as.data.frame()%>%
  rownames_to_column(var = "sample")%>%
  separate(sample, c('treatment', 'loading', 'replicate', 'timepoint'), sep = '_')%>%
  unite(color, c(treatment, loading), sep = '_', remove = FALSE)%>%
  mutate(treatment = as.factor(treatment),
         treatment = fct_relevel(treatment, 'Control', 'Inorganic', 'Unburned', 'Burned'))%>%
  ggplot(., aes(x = Axis.1, y = Axis.2, shape = timepoint)) +
  geom_point(aes(color = color), size = 8) +
  geom_point(aes(color = treatment), size = 5) +
  scale_color_manual(values = c(treatmentColors, fullGradient5)) +
  theme(
    panel.background = element_rect(fill = "transparent"), # bg of the panel
    plot.background = element_rect(fill = "transparent", color = NA), # bg of the plot
    panel.grid.major.y = element_line(size = 0.2, linetype = 'solid',colour = "gray"), # get rid of major grid
    panel.grid.major.x = element_line(size = 0.2, linetype = 'solid',colour = "gray"), # get rid of minor grid
    legend.background = element_rect(fill = "transparent"), # get rid of legend bg
    legend.box.background = element_rect(fill = "transparent"), # get rid of legend panel bg
    legend.text = element_text(face = "italic"),
    axis.text = element_text(size = 25),
    axis.title = element_text(size = 25)) +
  xlab(str_c("Axis 1", " (", round(asvPcoaDf$values$Relative_eig[1], digits = 4)*100, "%)", sep = "")) +
  ylab(str_c("Axis 2", " (", round(asvPcoaDf$values$Relative_eig[2], digits = 4)*100, "%)", sep = ""))
dev.off()

# Only looking at the TF communities
asvTFPcoa <- asvTF%>%
  select(taxonomy, treatment, loading, replicate, timepoint, asin)%>%
  unite(sample, c('treatment', 'loading', 'replicate', 'timepoint'), sep = '_')%>%
  pivot_wider(names_from = 'taxonomy', values_from = asin)%>%
  column_to_rownames(var = 'sample')%>%
  vegdist()%>%
  pcoa()

pdf('./darkRemin/plots/16sPcoaTF.pdf', width = 15, height = 10)
asvTFPcoa$vectors%>%
  as.data.frame()%>%
  rownames_to_column(var = "sample")%>%
  separate(sample, c('treatment', 'loading', 'replicate', 'timepoint'), sep = '_')%>%
  unite(color, c(treatment, loading), sep = '_', remove = FALSE)%>%
  mutate(treatment = as.factor(treatment),
         treatment = fct_relevel(treatment, 'Control', 'Inorganic', 'Unburned', 'Burned'))%>%
  ggplot(., aes(x = Axis.1, y = Axis.2)) +
  geom_point(aes(color = color), size = 8) +
  geom_point(aes(color = treatment), size = 5) +
  scale_color_manual(values = c(treatmentColors, fullGradient16s)) +
  theme(
    panel.background = element_rect(fill = "transparent"), # bg of the panel
    plot.background = element_rect(fill = "transparent", color = NA), # bg of the plot
    panel.grid.major.y = element_line(size = 0.2, linetype = 'solid',colour = "gray"), # get rid of major grid
    panel.grid.major.x = element_line(size = 0.2, linetype = 'solid',colour = "gray"), # get rid of minor grid
    legend.background = element_rect(fill = "transparent"), # get rid of legend bg
    legend.box.background = element_rect(fill = "transparent"), # get rid of legend panel bg
    legend.text = element_text(face = "italic"),
    axis.text = element_text(size = 25),
    axis.title = element_text(size = 25)) +
  xlab(str_c("Axis 1", " (", round(asvTFPcoa$values$Relative_eig[1], digits = 4)*100, "%)", sep = "")) +
  ylab(str_c("Axis 2", " (", round(asvTFPcoa$values$Relative_eig[2], digits = 4)*100, "%)", sep = ""))
dev.off()


# 16s - Stats -- PERMANOVA ------------------------------------------------
microbePermanovaDf <- asvWdf%>%
  filter(treatment != 'Seawater')%>%
  select(taxonomy, treatment, loading, replicate, timepoint, asin)%>%
  pivot_wider(names_from = 'taxonomy', values_from = asin)

microbePermanovaDf%>%
  adonis2(.[5:ncol(.)] ~ treatment*timepoint, data = ., distance = 'bray')

# comparing seawater inocculum vs all other treatments
microbeallPermanova <- asvWdf%>%
  # filter(treatment != 'Seawater')%>%
  select(taxonomy, treatment, loading, replicate, timepoint, asin)%>%
  pivot_wider(names_from = 'taxonomy', values_from = asin)

microbeallPermanova%>%
  adonis2(.[5:ncol(.)] ~ treatment*timepoint, data = ., distance = 'bray')

# 16s - Visualization -- weighted unifrac PCoA -------------------------------------------------
unifracClean <- unifracRaw%>%
  filter(SubjectID1 %like% 'Py%',
         SubjectID2 %like% 'Py%')%>%
  select(-c(1, Group1, Group2))

unifracTail <- unifracClean%>%
  rename(SubjectID2 = 1,
         SubjectID1 = 2)

unifracCombined <- unifracClean%>%
  bind_rows(unifracTail)%>%
  unique()%>%
  pivot_wider(names_from = 'SubjectID2', values_from ='Distance')%>%
  column_to_rownames(var = 'SubjectID1')
  

unifracCombined[is.na(unifracCombined)] <- 1

unifracPcoa <- unifracCombined%>%
  nmds()

plot(unifracPcoa)


# 16s - Visualization -- sum relative abundance ---------------------------
microbeClass <- asvTF%>%
  group_by(Class, treatment, loading, replicate, timepoint)%>%
  mutate(Class = case_when(max(ra) < 0.05 ~ 'other',
                           is.na(Class) ~ 'other',
                           TRUE ~ Class))%>%
  summarize_if(is.numeric, sum, na.rm = TRUE)%>%
  ungroup()%>%
  group_by(Class)%>%
  filter(sum(ra) > 0)%>%
  ungroup()%>%
  select(-asin)%>%
  pivot_wider(names_from = 'Class', values_from = 'ra')%>% # doing this so that we can get zero values for when a class doesn't appear in one of the replicates
  pivot_longer(Alphaproteobacteria:other, names_to = 'Class', values_to = 'ra')%>%
  mutate(ra = replace_na(ra, 0))%>% # replacing all NA values in ra with 0
  group_by(Class,  treatment, loading, timepoint)%>%
  summarize_if(is.numeric, mean)%>%
  ungroup()

pdf('./darkRemin/plots/16sClassBarplots.pdf', width = 16, height = 8)
microbeClass%>%
  mutate(treatment = as.factor(treatment),
         treatment = fct_relevel(treatment, 'Control', 'Inorganic'))%>%
  ggplot(aes(loading, ra, fill = Class)) +
  geom_bar(stat = 'identity', position = 'stack') +
  facet_wrap(~treatment, scales = 'free_y', nrow = 1) +
  scale_fill_manual(values = rev(wesanderson::wes_palette('Darjeeling1', 5))) +
  genTheme() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 12)) +
  labs(y = "Relative Abundance", x = bquote(Loading ~(g ~mL^-1)))
dev.off()


# 16s -- Visualization -- enrichmentPlot ----------------------------------
microbeEnrichment <- asvTF%>%
  # filter(taxonomy %in% sigMicrobes)%>%
  unite(taxa, c(Kingdom, Phylum, Class, Order, Family, Genus), sep = ' ')%>%
  group_by(taxa, treatment, loading, replicate)%>%
  summarize_if(is.numeric, sum, na.rm = TRUE)%>%
  ungroup()%>%
  group_by(taxa)%>%
  filter(sum(ra) > 0)%>%
  mutate(zscore = zscore(ra))%>%
  select(-c(ra, asin))%>%
  unite(sample, c(treatment, loading, replicate), sep = "_")%>%
  pivot_wider(names_from = 'sample', values_from = 'zscore')%>%
  column_to_rownames(var = 'taxa')

microbeHCList <- microbeEnrichment%>%
  pivot_longer(1:ncol(.), names_to = 'sample', values_to = 'zscore')%>%
  select(sample)%>%
  unique()%>%
  separate(sample, c('treatment', 'loading', 'replicate'), sep = "_", remove = FALSE)%>%
  column_to_rownames(var = 'sample')%>%
  select(-c(replicate))
  
microbeHCColors <- list(treatment = c('Control' = '#00D1FF', 'Inorganic' = '#562E5B', 'Unburned' = '#47704A', 'Burned' = '#292F30'),
                        loading = c('0' = "#FFFFFF", '0.01' =  "#CCCCCC", '0.05' = "#666666", '0.075' =  "#333333",
                                    '0.1' = "#262626", '0.2' = "#191919", '0.4' = "#050505", '0.5' = "#000000"))



pdf('./darkRemin/plots/16sGenusHierarchicalClustering.pdf', width = 15, height = 15)
pheatmap::pheatmap(microbeEnrichment, color = brewer_pal(palette = "Greys")(9), clustering_method = 'ward.D2', 
                   annotation_col = microbeHCList,
                   annotation_colors = microbeHCColors,
                   fontsize_row = 8,
                     angle_col = 45)
dev.off()

  
tree <- pheatmap::pheatmap(microbeEnrichment, clustering_method = 'ward.D2', 
                   annotation_col = microbeHCList,
                   annotation_colors = microbeHCColors,
                   angle_col = 45)

tree <- cutree(tree$tree_row, k = 3)

cluster_df <- data.frame(cluster = tree)%>%
  filter(cluster == 3)%>%
  rownames_to_column(var = 'taxa')%>%
  pull(taxa)
