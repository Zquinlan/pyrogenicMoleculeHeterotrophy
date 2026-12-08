# Loading -- Libraries ----------------------------------------------------
# Data management packages
library(tidyverse)
library(data.table)
library(DescTools)
library(scales)
library(readxl)
library(ggVennDiagram)
library(RColorBrewer)

# bray-curtis and PCOA
library(vegan)
library(ape)
library(ComplexHeatmap)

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
# asvRaw <- read_tsv('./darkRemin/raw/16s/ASV_table.tsv')

# asvTaxonomy <- read_tsv('./darkRemin/raw/16s/ASV_tax_species.silva_138_2.tsv')

asvMetadata <- read_csv('./darkRemin/raw/16s/ampliconMetadata.csv')%>%
  rename(sampleCode = Code, 
         uniqueID = `MGAL sample label`,
         loading = Concentration,
         replicate = Replicate,
         timepoint = Timepoint,
         collectionDate = CollectionDate)%>%
  select(uniqueID, sampleCode, collectionDate)


# otuRaw <- read_tsv('./darkRemin/raw/16s/out98Table.tsv')
otuRaw <- read_tsv('~/Documents/GitHub/pyroDarkReminData/16s/rel-table-ASV_with-DADA2-tax.tsv')

#16S predicted metagenomes from PiCrust
picrustRaw <- read_tsv('~/Documents/SOEST/projects/SA1.1_DarkRemineralization/MGAL/cmaikiOutput/picrust/EC_pred_metagenome_unstrat_descrip.tsv')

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
         P = replace_na(P,0),
         Cl = replace_na(Cl,0),
         Br = replace_na(Br,0),
         I = replace_na(I,0),
         `F` = replace_na(`F`,0))

canopusRaw <- read_tsv('darkRemin/analysis/canopus_structure_summary.tsv')%>%
  rename(featureNumber = 'mappingFeatureId')%>%
  rename(superclass = `ClassyFire#superclass`,
         class = `ClassyFire#class`,
         subclass = `ClassyFire#subclass`)

classyFireDf <- canopusRaw%>%
  select(featureNumber, `class`, `superclass`, `subclass`, `ClassyFire#level 5`)%>%
  rename(deep = 5)


# Oxygen data
setwd('~/Documents/GitHub/pyroRemins/data/darkRemin/analysis/autoBOD/')

oxyDataRaw <- dir(path = ".", pattern = "*.csv")%>%
  set_names() %>%
  map_dfr(read_csv, .id = "filename")%>%
  mutate(date = gsub('_autoBOD_rates.csv', '', filename))

setwd('~/Documents/GitHub/pyroRemins/data/darkRemin/analysis/autoBOD/minimum/')

oxyMinimumRaw <- dir(path = ".", pattern = "*.csv")%>%
  set_names() %>%
  map_dfr(read_csv, .id = "filename")%>%
  mutate(date = gsub('_autoBOD_min_o2.csv', '', filename))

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

treatmentColors <- c('Control' = '#00D1FF', 'Inorganic' = '#794F7E', 'Unburned' = '#B4D699', 'Burned' = '#1E2122')
unburnBurnColors <- c('#B4D699', '#1E2122')

gamColors <- c('#1E2122', '#794F7E', '#B4D699')
diffColors <- c('#794F7E', '#B4D699')


timepointTreatmentColors <- c('Control T0' = '#00D1FF', 'Control TF' = '#3E939E', 
                              'Inorganic T0' = '#794F7E','Inorganic TF' = '#624F7E',
                              'Unburned T0' = '#B4D699', 'Unburned TF' = '#4F7556',
                              'Bunred T0' =  'grey', 'Burned TF' = '#1E2122')



# Set -- GAM functions ----------------------------------------------------
gamAIC <- function(data, value, loading) {
  require(rlang)
  
  y <- as_string(ensym(value))
  x <- as_string(ensym(loading))
  
  f1 <- as.formula(paste0(y, " ~ s(", x, ", by = treatment, k = 3, bs = 'cr') + treatment"))
  f2 <- as.formula(paste0(y, " ~ s(", x, ", k = 3, bs = 'cr') + treatment"))
  f3 <- as.formula(paste0(y, " ~ s(", x, ", k = 3, bs = 'cr')"))
  
  gam1 <- gam(f1, data = data, method = "REML")
  gam2 <- gam(f2, data = data, method = "REML")
  gam3 <- gam(f3, data = data, method = "REML")
  
  AIC(gam1, gam2, gam3)
  
  
  knotFormulas <- map(c(3:6), ~as.formula(paste0(y, " ~ s(", x, ", k =", .x,", bs = 'cr')")))
  knotFormulas
  
  gamKnots <- data%>%
    group_by(treatment)%>%
    nest()%>%
    mutate(gam3 = map(data, ~ gam(knotFormulas[[1]], data = .x, method = 'REML')),
           gam4 = map(data, ~ gam(knotFormulas[[2]], data = .x, method = 'REML')),
           gam5 = map(data, ~ gam(knotFormulas[[3]], data = .x, method = 'REML')),
           gam6 = map(data, ~ gam(knotFormulas[[4]], data = .x, method = 'REML')))
  
  tibble(
    model = c('combined', '3 knots', '4 knots', '5 knots', '6 knots'),
    AIC   = c(AIC(gam1),
              sum(map_dbl(gamKnots$gam3, AIC)),
              sum(map_dbl(gamKnots$gam4, AIC)),
              sum(map_dbl(gamKnots$gam5, AIC)),
              sum(map_dbl(gamKnots$gam6, AIC))),
    df    = c(attr(logLik(gam1), "df"),
              sum(map_dbl(gamKnots$gam3, ~ attr(logLik(.x), "df"))),
              sum(map_dbl(gamKnots$gam4, ~ attr(logLik(.x), "df"))),
              sum(map_dbl(gamKnots$gam5, ~ attr(logLik(.x), "df"))),
              sum(map_dbl(gamKnots$gam6, ~ attr(logLik(.x), "df"))))
  )
}
uniqueKnots <- function(data, value, loading){
  require("tidyverse")
  require(rlang)
  
  y <- as_string(ensym(value))
  x <- as_string(ensym(loading))
  
  f <- as.formula(paste0(y, " ~ s(", x, ", k = 3, bs = 'cr')"))
  
  dataTested <- data%>%
    mutate(data = map(data, ~ gam(f,
                                  data = .x, method = 'REML')),
           check = map(data, ~gam.check(.x)),
           summary = map(data, ~summary(.x)),
           knots = map(data, ~.x$smooth[[1]]$xp%>%
                         as.data.frame()%>%
                         rename('logLoading' = 1)%>%
                         mutate(loading = 10^logLoading)),
           derivatives = map(data, ~derivatives(.x, type = "central", order = '1', n = 80)%>%
                               mutate(loadingMg = 10^loadingLog)),
    )
}



runGams <- function(data, value, loading){
  require("tidyverse")
  require(rlang)
  
  y <- as_string(ensym(value))
  x <- as_string(ensym(loading))
  
  z = as_string(paste0("s(",loading,')'))
  
  f <- as.formula(paste0(y, " ~ s(", x, ", by = treatment, k = 3, bs = 'cr') + treatment"))
  
  dataTested <- data%>%
    mutate(gam = map(data, ~ gam(f, 
                                 data = .x, method = 'REML')
                     ),
           check = map(gam, ~gam.check(.x)),
           summary = map(gam, ~summary(.x)),
           knots = map(gam, ~.x$smooth[[1]]$xp%>%
                         as.data.frame()%>%
                         rename('logLoading' = 1)%>%
                         mutate(loading = 10^logLoading)
                       ),
           derivatives = map(gam, ~derivatives(.x, type = "central", order = '1', n = 80)%>%
                               mutate(loadingMg = 10^logLoading)
                             ),
           differences = map(gam, ~difference_smooths(.x, smooth = 's(logLoading)', group_means = TRUE)),
           differencesFromBurned = map(differences, ~filter(.x, .level_1 != 'Inorganic')%>%
                                         mutate(loading = 10^logLoading,
                                                significant = .lower_ci > 0 | .upper_ci < 0)%>%
                                         filter(significant == FALSE)
                                       ),
           coeff = map(gam, ~coef(.x)),
           plotData = map2(gam, coeff, ~ smooth_estimates(.x) %>%
                             add_confint()%>%
                             mutate(loading = 10^logLoading,
                                    treatment_offset = case_when(treatment == "Burned"   ~ .y[1],
                                                                 treatment == "Unburned" ~ .y[1] + .y[2],
                                                                 treatment == 'Inorganic' ~ .y[1] + .y[3]),
                                    .estimate  = .estimate  + treatment_offset,
                                    .lower_ci  = .lower_ci  + treatment_offset,
                                    .upper_ci  = .upper_ci  + treatment_offset)
                           ),
           plotGam = map2(data, plotData, ~.x%>%
                            ggplot() +
                            geom_point(data = .x, aes(x = x, y = y, color = treatment), size = 8) +
                            geom_line(data = .y, aes(x = loading, y = .estimate, color = treatment),
                                      size = 3) +  
                            geom_ribbon(data = .y, aes(x = loading, y = .estimate, color = treatment, fill = treatment, ymin = .lower_ci, ymax = .upper_ci), 
                                        alpha = 0.2, color = NA) +
                            scale_x_log10(breaks = c(10, 50, 75, 100, 200, 400, 500)) +
                            scale_color_manual(values = gamColors) +
                            scale_fill_manual(values = gamColors) +
                            genTheme() +
                            # labs(x = bquote(Loading ~(mg ~L^-1)), y = bquote(atop(Soluble ~Metabolite ~Intensity, ~(log[10] ~XIC)))) +
                            theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 25),
                                  legend.position = 'None')
                          )
           )
}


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

docControl <- docClean%>%
  filter(treatment == 'Control',
         timepoint == 'T0')%>%
  summarize(DOC = mean(NPOC))%>%
  pull(DOC)
  

docDiff <- docClean%>%
  select(-c(uniqueID, TN))%>%
  filter(!treatment %in% c('Control', 'Inorganic'))%>%
  pivot_wider(names_from = 'timepoint', values_from = 'NPOC')%>%
  mutate(T0 = T0 -docControl,
         TF = TF -docControl,
         diff = T0-TF,
         diffPrcnt = (TF-T0)/T0,
         # logDiff = log10(diff + 1),
         loadingMg = as.numeric(loading)*1000)

docControl <- docClean%>%
  filter(treatment == 'Control',
         timepoint == 'T0')%>%
  select(-c(treatment, loading, experiment, TN, uniqueID))%>%
  rename(controlDOC = NPOC)

docAddition <- docClean%>%
  select(-c(uniqueID, TN))%>%
  filter(treatment != 'Control',
         timepoint == 'T0')%>%
  left_join(docControl, by = c('timepoint', 'replicate'))%>%
  mutate(docAddition = NPOC-controlDOC)%>%
  group_by(treatment, loading)%>%
  mutate(n = 1,
         n = sum(n),
         sderr = sd(docAddition, na.rm = TRUE)/sqrt(n))%>%
  summarize_if(is.numeric, mean)
  
#calculating to DOC values at T0 and ∆DOC values for the control
controlDoc <- docClean%>%
  filter(timepoint == 'T0',
         treatment == 'Control')%>%
  summarise(DOC = mean(NPOC),
            serr = sd(NPOC)/sqrt(n()))

controlDOCMean <- controlDoc$DOC

controlDeltaDOC <- docDiff%>%
  filter(treatment == 'Control',
         diff > 0)%>%
  mutate(sd = sd(diff))%>%
  summarise(diff = mean(diff),
            n = n(),
            serr = mean(sd)/sqrt(n))

controldeltaDOCMean <- controlDeltaDOC$diff




# DOC -- Visualizations -- bulk DOC --------------------------------------------
pdf('./darkRemin/plots/DOC.pdf', width = 25, height = 10)
docClean%>%
  filter(timepoint == 'T0',
         treatment != 'Control')%>%
  mutate(loadingMg = as.numeric(as.character(loading))*1000 + 1,
         treatment = as.factor(treatment),
         treatment = fct_relevel(treatment, 'Burned'))%>%
  ggplot(aes(loadingMg, NPOC, color = treatment)) +
  geom_point(stat = 'identity', size = 5) +
  stat_summary(aes(group = treatment), fun = mean, geom = "line", linewidth = 3) +
  scale_color_manual(values = gamColors) +
  geom_hline(yintercept = controlDOCMean, linetype = 'dashed', color = '#00D1FF', size = 2) +
  geom_rect(data = controlDoc, aes(ymin = DOC - serr, ymax = DOC + serr, xmin = 8, xmax = 700), 
            inherit.aes = FALSE, fill = '#00D1FF', alpha = 0.5)+
  scale_y_log10(limits = c(60,1000), breaks = c(70, 100, 200, 300, 500, 1000)) +
  scale_x_log10(limits = c(8, 700), breaks = c(10, 50, 75, 100, 200, 400, 500)) + 
  coord_cartesian(xlim = c(10, 500)) +
  labs(y = ~Dissolved ~Organic ~Carbon ~(µM ~C), x = ~Loading ~(mg ~L^-1)) +
  genTheme() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = 'None')

docDiff%>%
  # mutate(treatment = as.factor(treatment),
  #        treatment = fct_relevel(treatment, 'Burned'))%>%
  ggplot(aes(loadingMg, diffPrcnt, color = treatment)) +
  geom_point(stat = 'identity', size = 5) +
  stat_summary(data = docDiff%>%
                 filter(diffPrcnt < -.05),
               aes(group = treatment), fun = mean, geom = "line", linewidth = 3) +
  scale_color_manual(values = unburnBurnColors) +
  # geom_hline(yintercept = controldeltaDOCMean, linetype = 'dashed', color = '#00D1FF', size = 2) +
  # geom_rect(data = controlDeltaDOC, 
  #           aes(ymin = diff - serr, ymax = diff + serr, 
  #               xmin = 8, xmax = 700), 
  #           inherit.aes = FALSE, fill = '#00D1FF', alpha = 0.5)
  # scale_y_log10(breaks = c(1, 3, 10, 50, 100, 500)) +
  scale_x_log10(limits = c(8, 700), breaks = c(10, 50, 75, 100, 200, 400, 500)) +
  # coord_cartesian(xlim = c(10, 500)) +
  # labs(y = bquote(atop(~Dissolved ~Organic ~Carbon ~Removed, ~(Delta ~µM ~C))), x = ~Loading ~(mg ~L^-1)) +
  genTheme() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
        # legend.position = 'None')
dev.off()


# DOC -- Stats -- lm ------------------------------------------------------
docClean%>%
  mutate(loading = as.numeric(as.character(loading)))%>%
  filter(timepoint == 'T0')%>%
  group_by(treatment)%>%
  nest()%>%
  mutate(data = map(data, ~lm(NPOC ~ loading, data = .x)%>%
                      summary()),
         fullSum = map(data, ~tidy(.x)%>%
                         filter(term == 'loading')),
         r2 = map(data, ~.x$r.squared),
         df = map(data, ~.x$df[[2]]))%>%
  unnest(c(fullSum, df, r2))%>%
  ungroup()%>%
  mutate(FDR = p.adjust(p.value, method = 'BH'))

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
pDiff <- docClean%>%
  select(-c(uniqueID, NPOC))%>%
  pivot_wider(names_from = 'timepoint', values_from = 'TN')%>%
  mutate(diff = T0-TF,
         diffPrcnt = (TF-T0)/T0,
         logDiff = log10(diff + 1),
         loadingMg = as.numeric(loading)*1000)%>%
  filter(diff > 0)


# meanControl
meanTN <- nutrientsWdf%>%
  mutate(loadingMg = as.numeric(as.character(loading))*1000 + 1)%>%
  filter(timepoint == 'T0',
         treatment == 'Control')%>%
  summarize(TN = mean(`Total N`),
            serr = sd(`Total N`)/sqrt(n()),
            TP = mean(`Total P`),
            TPserr = sd(`Total P`)/sqrt(n()))

meanTNMean <- meanTN$TN

meanTPMean <- meanTN$TP

pdf('./darkRemin/plots/T0Nutrients.pdf', width = 25, height = 10)
nutrientsWdf%>%
  filter(treatment != 'Control')%>%
  mutate(loadingMg = as.numeric(as.character(loading))*1000 + 1)%>%
  filter(timepoint == 'T0')%>%
  ggplot(aes(loadingMg, `Total P`, color = treatment)) +
  geom_point(stat = 'identity', size = 5) +
  stat_summary(aes(group = treatment), fun = mean, geom = "line", linewidth = 3) +
  scale_color_manual(values = gamColors) +
  geom_hline(yintercept = meanTPMean, linetype = 'dashed', color = '#00D1FF', size = 1) +
  geom_rect(data = meanTN, 
            aes(ymin = TP - TPserr, ymax = TP + TPserr, 
                xmin = 8, xmax = 700), 
            inherit.aes = FALSE, fill = '#00D1FF', alpha = 0.5)+
  scale_x_log10(limits = c(8, 700), breaks = c(10, 50, 75, 100, 200, 400, 500)) + 
  coord_cartesian(xlim = c(10, 500)) +
  labs(y = 'Total Phosphorus', x = bquote(~Loading ~(mg ~L^-1))) +
  genTheme() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = 'None')+

nutrientsWdf%>%
  filter(treatment != 'Control')%>%
  mutate(loadingMg = as.numeric(as.character(loading))*1000 + 1)%>%
  filter(timepoint == 'T0')%>%
  ggplot(aes(loadingMg, `Total N`, color = treatment)) +
  geom_point(stat = 'identity', size = 5) +
  stat_summary(aes(group = treatment), fun = mean, geom = "line", linewidth = 3) +
  scale_color_manual(values = gamColors) +
  geom_hline(yintercept = meanTNMean, linetype = 'dashed', color = '#00D1FF', size = 2) +
  geom_rect(data = meanTN, 
            aes(ymin = TN - serr, ymax = TN + serr, 
                xmin = 8, xmax = 700), 
            inherit.aes = FALSE, fill = '#00D1FF', alpha = 0.5)+
  scale_x_log10(limits = c(8, 700), breaks = c(10, 50, 75, 100, 200, 400, 500)) + 
  coord_cartesian(xlim = c(10, 500)) +
  labs(y = 'Total Nitrogen', x = ~Loading ~(mg ~L^-1)) +
  scale_y_log10() +
  genTheme() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = 'None')

# pDiff%>%
#   filter(diff > 0,
#          treatment != 'Control')%>%
# 
#   ggplot(aes(loadingMg, diff, color = treatment)) +
#   geom_point(stat = 'identity', size = 5) +
#   stat_summary(aes(group = treatment), fun = mean, geom = "line", linewidth = 3) +
#   scale_color_manual(values = unburnBurnColors) +
#   # geom_hline(yintercept = controldeltaDOCMean, linetype = 'dashed', color = '#00D1FF', size = 2) +
#   # geom_rect(data = controlDeltaDOC, 
#   #           aes(ymin = diff - serr, ymax = diff + serr, 
#   #               xmin = 8, xmax = 700), 
#   #           inherit.aes = FALSE, fill = '#00D1FF', alpha = 0.5)+
#   scale_y_log10(breaks = c(1, 3, 10, 50, 100, 500)) +
#   scale_x_log10(limits = c(8, 700), breaks = c(10, 50, 75, 100, 200, 400, 500)) + 
#   coord_cartesian(xlim = c(10, 500)) +
#   # labs(y = bquote(atop(~Dissolved ~Organic ~Carbon ~Removed, ~(Delta ~µM ~C))), x = ~Loading ~(mg ~L^-1)) +
#   genTheme() +
#   theme(axis.text.x = element_text(angle = 45, hjust = 1),
#         legend.position = 'None')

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
         # loading = as.factor(loading),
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

fcmPeakLoad <- fcmClean%>%
  mutate(loadingMg = loading*1000,
         logLoading = log10(loadingMg),
         logCells = log10(HetBactEventsUL),
         treatment = as.factor(treatment),
         treatment = fct_relevel(treatment, 'Burned'))%>%
  filter(timepoint == 'T3',
         treatment != 'Control')

fcmPeakNested <- fcmPeakLoad%>%
  group_by(treatment)%>%
  nest()
  



fcmPeakLoad%>%
  ggplot(aes(loadingMg, logCells, color = treatment)) +
  geom_smooth(aes(group = treatment), method = 'lm', linewidth = 3) +
  geom_point(stat = 'identity', size = 5) +
  scale_color_manual(values = gamColors) +
  # geom_smooth(aes(group = loading), method = mean, geom = "line", linewidth = 3) +
  genTheme() +
  scale_x_log10(breaks = c(10, 50, 75, 100, 200, 400, 500)) +
  labs(x = 'Loading', y = bquote(atop(Heterotrophic ~Bacterial ~Cells,
                                      ~(Log[10] ~Cells ~µL^-1))))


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
       color =  bquote(Loading ~(mg ~L^-1))) +
  # scale_y_continuous(breaks = c(0, 1000, 5000, 10000, 15000, 20000, 25000)) +
  scale_y_log10() +
  theme(axis.text.x = element_text(size = 15),
        legend.position = 'None')
dev.off()


# FCM -- Stats -- GAM peak load -------------------------------------------------
gamAIC(fcmPeakLoad, logCells, logLoading)

fcmKnots <- uniqueKnots(fcmPeakNested, logCells, logLoading)

fcmKnots%>%
  unnest(knots)

fcmPeakGam <- gam(logCells ~ s(logLoading, by = treatment, k = 3, bs = 'cr') + treatment,
                  data = fcmPeakLoad, method = "REML")

#Differences between the treatments
fcmSmoothDifferences<- difference_smooths(fcmPeakGam, smooth = "s(logLoading)",  group_means = TRUE)

# calculating the intercept and the smooths so that they can be mapped back onto the real data
#Since there are different intercepts for each smooth we have to calculate the offsets from the burned intercept
fcmPeakCoefficientsGAM1 <- coef(fcmPeakGam)

fcmPeakBurnedIntercept <- fcmPeakCoefficientsGAM1[1]

fcmPeakUnburnedIntercept <- fcmPeakCoefficientsGAM1["treatmentUnburned"]

fcmPeakInorganicIntercept <- fcmPeakCoefficientsGAM1["treatmentInorganic"]



fcmPeakSmooths <- smooth_estimates(fcmPeakGam) %>%
  add_confint()%>%
  mutate(loading = 10^logLoading - 1,
         treatment_offset = case_when(treatment == "Burned"   ~ fcmPeakBurnedIntercept,
                                      treatment == "Unburned" ~ fcmPeakBurnedIntercept + fcmPeakUnburnedIntercept,
                                      treatment == 'Inorganic' ~ fcmPeakBurnedIntercept + fcmPeakInorganicIntercept),
         .estimate  = .estimate  + treatment_offset,
         .lower_ci  = .lower_ci  + treatment_offset,
         .upper_ci  = .upper_ci  + treatment_offset)



# FCM -- Visualization -- GAM peak load -----------------------------------
ggplot() +
  geom_point(data = fcmPeakLoad, aes(x = loadingMg, y = 10^logCells, color = treatment), size = 4) +
  geom_line(data = fcmPeakSmooths, aes(x = loading, y = 10^.estimate, color = treatment),
            size = 3) +  
  geom_ribbon(data = fcmPeakSmooths, aes(x = loading, y = 10^.estimate, color = treatment, fill = treatment, ymin = 10^.lower_ci, ymax = 10^.upper_ci), 
              alpha = 0.2, color = NA) +
  scale_x_log10(breaks = c(10, 50, 75, 100, 200, 400, 500)) +
  scale_color_manual(values = gamColors) +
  scale_fill_manual(values = gamColors) +
  genTheme() +
  labs(x = bquote(Loading ~(mg ~L^-1)), y = 'log10 Cells') +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 25),
        legend.position = 'None')

fcmSmoothDifferences%>%
  filter(.level_1 != 'Inorganic')%>%
  mutate(loading = 10^logLoading)%>%
  ggplot(aes(loading, .diff, color = .level_2, fill = .level_2)) +
  geom_hline(yintercept = 0, size = 2, linetype = 'dashed') +
  geom_line(size = 3) +  
  geom_ribbon(aes(ymin = .lower_ci, ymax = .upper_ci),alpha = 0.2, color = NA) +
  scale_color_manual(values = diffColors) +
  scale_fill_manual(values = diffColors) +
  genTheme() +
  scale_x_log10(breaks = c(10, 50, 75, 100, 200, 400, 500)) +
  labs(x = bquote(Loading ~(mg ~L^-1)), y = 'Microbial load difference from Burned' ) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 25),
        legend.position = 'None')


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
  labs(x = bquote(Loading ~(mg ~L^-1)), y = 'Specific Growth Rate' ) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 25))
dev.off()  


# FCM -- Stats - GAMS of specific growth rate -----------------------------
sgrGamDf <- sgrDf%>%
  filter(treatment != 'Control')%>%
  mutate(loading = as.numeric(as.character(loading)))%>%
  # bind_rows(sgr0Add)%>%
  mutate(loadingMg = loading*1000,
         loadingLog = log10(loadingMg + 1))%>%
  mutate(treatment = as.factor(as.character(treatment)),
         treatment = fct_relevel(treatment, 'Burned'))

gamAIC(sgrGamDf, sgr, loading)

sgrGAM <- gam(sgr ~ s(loadingLog, by = treatment, k = 3, bs = 'cr') + treatment,
              data = sgrGamDf, method = "REML")

sgrGAM.2 <- gam(sgr ~ s(loadingLog, k = 3, bs = 'cr') + treatment,
                data = sgrGamDf, method = "REML")
# 
sgrGAM.3 <- gam(sgr ~ s(loadingLog, k = 3, bs = 'cr'),
                 data = sgrGamDf, method = "REML")

#Finding the knots when we independently model each smooth
sgrGamSolo <- sgrGamDf%>%
  group_by(treatment)%>%
  nest()

sgrUniqueSmooths <- uniqueKnots(sgrGamSolo, sgr, loadingLog)

sgrUniqueSmooths%>%
  unnest(knots)%>%
  select(-c(data, check, summary, logLoading))%>%
  rename(knotLocations = loading)

# Testing which of the three models are a better fit
# The first model is the best with each treatment receiving its own smooth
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
sgrd1 <- derivatives(sgrGAM, type = "central", order = '1', n = 80)%>%
  mutate(loadingMg = 10^loadingLog)

sgrd2 <- derivatives(sgrGAM, type = "central", order = '2', n = 80)

#nThis will identify where there are peaks or troughs in the slope (first derivative)
# So when there is a peak or a trough that means that the rate of the slope is changing. ie. it was increasing faster and now it is increasing slower
sgrSlopeChanges <- sgrd1 %>%
  mutate(significant = .lower_ci > 0 | .upper_ci < 0) %>%
  group_by(.smooth) %>%
  mutate(difference = .derivative - lag(.derivative),
         slope_change = sign(difference) != lag(sign(difference)),
         loading = 10^loadingLog - 1)%>%
  filter(slope_change == TRUE,
         significant == TRUE)

sgrInflectionPoints <- sgrd2%>%
  mutate(significant = .lower_ci > 0 | .upper_ci < 0) %>%
  group_by(.smooth) %>%
  mutate(difference = .derivative - lag(.derivative),
         slope_change = sign(difference) != lag(sign(difference)),
         loading = 10^loadingLog - 1)%>%
  filter(slope_change == TRUE,
         significant == TRUE)

# FCM -- Visualizations -- GAM sgr ----------------------------------------
draw(sgrGAM)

# Model predictions
sgrSmoothDifferences <- difference_smooths(sgrGAM, smooth = "s(loadingLog)", group_means = TRUE)

sgrSmoothOverlap <- sgrSmoothDifferences%>%
  filter(.level_1 != 'Inorganic')%>%
  mutate(loading = 10^loadingLog - 1,
         significant = .lower_ci > 0 | .upper_ci < 0)%>%
  filter(significant == FALSE)


sgrSmoothOverlapUnburned <- sgrSmoothDifferences%>%
  filter(.level_1 == 'Inorganic')%>%
  mutate(loading = 10^loadingLog - 1,
         significant = .lower_ci > 0 | .upper_ci < 0)%>%
  filter(significant == FALSE)
  
# calculating the intercept and the smooths so that they can be mapped back onto the real data
sgrGAMCoefficients <- coef(sgrGAM)

sgrBurnedIntercept <- sgrGAMCoefficients[1]

sgrUnburnedIntercept <- sgrGAMCoefficients["treatmentUnburned"]

sgrInorganicIntercept <- sgrGAMCoefficients["treatmentInorganic"]

sgrSmooths <- smooth_estimates(sgrGAM) %>%
  add_confint()%>%
  mutate(loading = 10^loadingLog-1,
         treatment_offset = case_when(treatment == "Burned"   ~ sgrBurnedIntercept,
                                      treatment == "Unburned" ~ sgrBurnedIntercept + sgrUnburnedIntercept,
                                      treatment == 'Inorganic' ~ sgrBurnedIntercept + sgrInorganicIntercept),
         .estimate  = .estimate  + treatment_offset,
         .lower_ci  = .lower_ci  + treatment_offset,
         .upper_ci  = .upper_ci  + treatment_offset)

#Trying to visualize GAMS with only a single knot
sgrSoloVis <- sgrUniqueSmooths%>%
  mutate(coef = map(data, ~ coef(.x)[1]),
         smooths = map2(data, coef, ~smooth_estimates(.x)%>%
                          add_confint()%>%
                          mutate(loading = 10^loadingLog-1,
                                 treatment_offset = .y,
                                 .estimate  = .estimate  + treatment_offset,
                                 .lower_ci  = .lower_ci  + treatment_offset,
                                 .upper_ci  = .upper_ci  + treatment_offset)))%>%
  unnest(smooths)

# plotting the smooths for SGR on top of the raw data
pdf('./darkRemin/plots/specificGrowthRateGAM.pdf', width = 15, height = 10)
sgrd1%>%
  ggplot(aes(loadingMg, .derivative, color = treatment)) +
  geom_line(aes(group = treatment), size = 3) +  
  geom_ribbon(aes(color = treatment, fill = treatment, ymin = .lower_ci, ymax = .upper_ci), alpha = 0.2, color = NA) +
  # geom_vline(data = sgrSlopeChanges, aes(xintercept = loading, color = treatment), size = 2, linetype = 'dashed') +
  scale_x_log10(breaks = c(1, 10, 50, 75, 100, 200, 400, 500)) +
  # scale_x_log10(breaks = c(0.01, 0.05, 0.075, 0.1, 0.2, 0.4, 0.5)) +
  scale_color_manual(values = gamColors) +
  scale_fill_manual(values = gamColors) +
  genTheme() +
  labs(x = bquote(Loading ~(mg ~L^-1)), y = 'fʻ(Specific Growth Rate)' ) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 25),
        legend.position = 'None')
  

ggplot() +
  geom_point(data = sgrGamDf, aes(x = loadingMg, y = sgr, color = treatment), size = 8) +
  geom_line(data = sgrSmooths, aes(x = loading, y = .estimate, color = treatment),
          size = 3) +  
  geom_ribbon(data = sgrSmooths, aes(x = loading, y = .estimate, color = treatment, fill = treatment, ymin = .lower_ci, ymax = .upper_ci), 
              alpha = 0.2, color = NA) +
  # geom_hline(yintercept = sgr0Mean, size = 2, linetype = 'dashed', color = '#00D1FF') +
  # geom_ribbon(data = sgrRng, aes(x = loading, y = .estimate, ymin = .lower_ci, ymax = .upper_ci), 
  #             alpha = 0.2, fill = '#00D1FF')+ 
  # scale_x_log10(breaks = c(0, 0.01, 0.05, 0.075, 0.1, 0.2, 0.4, 0.5)) +
  scale_x_log10(breaks = c(10, 50, 75, 100, 200, 400, 500)) +
  scale_color_manual(values = gamColors) +
  scale_fill_manual(values = gamColors) +
  genTheme() +
  labs(x = bquote(Loading ~(mg ~L^-1)), y = 'Specific Growth Rate' ) +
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
  scale_x_log10(breaks = c(10, 50, 75, 100, 200, 400, 500)) +
  # scale_x_log10(breaks = c(0.01, 0.05, 0.075, 0.1, 0.2, 0.4, 0.5)) +
  labs(x = bquote(Loading ~(mg ~L^-1)), y = 'Specific Growth Rate difference from Burned' ) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 25),
        legend.position = 'None')

sgrSmoothDifferences%>%
  filter(.level_1 == 'Inorganic')%>%
  mutate(loading = 10^loadingLog -1)%>%
  ggplot(aes(loading, .diff, color = .level_2, fill = .level_2)) +
  geom_hline(yintercept = 0, size = 2, linetype = 'dashed') +
  geom_line(size = 3) +  
  geom_ribbon(aes(ymin = .lower_ci, ymax = .upper_ci),alpha = 0.2, color = NA) +
  scale_color_manual(values = '#B4D699') +
  scale_fill_manual(values = '#B4D699') +
  genTheme() +
  scale_x_log10(breaks = c(10, 50, 75, 100, 200, 400, 500)) +
  # scale_x_log10(breaks = c(0.01, 0.05, 0.075, 0.1, 0.2, 0.4, 0.5)) +
  labs(x = bquote(Loading ~(mg ~L^-1)), y = 'Specific Growth Rate difference from Burned' ) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 25),
        legend.position = 'None')
dev.off()


# DOC -- Stats - bacterial growth efficiency ------------------------------
# ticDiff <- reminWdf%>%
#   # filter(timepoint == 'T0')%>%
#   mutate(treatment = as.factor(treatment),
#          treatment = fct_relevel(treatment, 'Control', 'Inorganic', 'Unburned'))%>%
#   group_by(uniqueID, replicate, timepoint, treatment, loading)%>%
#   summarize_if(is.numeric, sum)%>%
#   ungroup()%>%
#   select(treatment,timepoint, replicate, loading, xic)%>%
#   mutate(log10 = log10(xic + 1),
#          loading = as.numeric(loading),
#          loadingMg = loading*1000,
#          loadingLog = log10(loadingMg),
#          treatment = as.factor(as.character(treatment)),
#          treatment = fct_relevel(treatment, 'Burned'))%>%
#   select(treatment, timepoint, replicate, loadingMg, xic)%>%
#   pivot_wider(values_from = 'xic', names_from = 'timepoint')%>%
#   rename(TIC_t0 = T0,
#          TIC_tf = TF)


# bge <- docDiff%>%
#   mutate(loadingMg = as.numeric(loading)*1000)%>%
#   select(treatment, loading, loadingMg, replicate, T0, TF)%>%
#   left_join(sgrDf%>%
#               mutate(replicate = as.character(replicate))%>%
#               select(treatment, loading, replicate, T0, T3, sgr)%>%
#               rename(cells_t0 = T0,
#                      cells_t3 = T3),
#             by = c('treatment', 'loading', 'replicate'))%>%
#   rename(DOC_t0 = T0,
#          DOC_tf = TF)%>%
#   filter(!is.na(treatment),
#          !is.na(DOC_tf),
#          !is.na(DOC_t0))%>%
#   left_join(ticDiff, by = c('treatment', 'replicate', 'loadingMg'))%>%
#   left_join(decreaseGAMdf%>%
#               select(treatment, replicate, loadingMg, T0, TF)%>%
#               rename(labileTIC_t0 = T0,
#                      labileTIC_tf = TF),
#             by = c('treatment', 'replicate', 'loadingMg'))
#   

# bge%>%
#   ggplot(aes(treatment, bge, color = treatment)) +
#   geom_violin() +
#   geom_point(stat = 'identity', size = 5) +
#   # stat_summary(aes(group = treatment), fun = mean, geom = "line", linewidth = 3) +
#   scale_color_manual(values = unburnBurnColors)
# # scale_x_log10(breaks = c(10, 50, 75, 100, 200, 400, 500)) 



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
  labs(x = bquote(Loading ~(mg ~L^-1)), y = bquote('Rate of oxygen utilization' ~frac('mg', 'L hr') )) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 25),
        legend.position = 'None')
dev.off()

# Oxygen -- Visualization -- oxygen minimums across loadings------------------------------
oxMinWdf <- oxyMinimumRaw%>%
  left_join(oxyMetadata, by = c('date', 'bottle'))

oxMinMeans <- oxMinWdf%>%
  group_by(treatment, loading)%>%
  mutate(sd = sd(Min_O2))%>%
  summarize_if(is.numeric, mean)%>%
  ungroup()

oxMinControl <- oxMinWdf%>%
  filter(treatment == 'Control')%>%
  summarise(mean = mean(Min_O2),
            serr = sd(Min_O2)/sqrt(n()))

oxMinControlMean <- oxMinControl$mean

pdf('./darkRemin/plots/oxygenMinimum.pdf', width = 12, height = 10)
oxMinWdf%>%
  filter(treatment != 'Control')%>%
  mutate(treatment = as.factor(treatment),
         treatment = fct_relevel(treatment, 'Burned'),
         loadingMg = loading*1000 + 1)%>%
  ggplot(aes(loadingMg, Min_O2, color = treatment)) +
  geom_point(stat = 'identity', size = 5) +
  geom_smooth(method = 'lm', linewidth = 3) +
  geom_point(stat = 'identity', size = 5) +
  scale_color_manual(values = gamColors) +
  geom_hline(yintercept = oxMinControlMean, linetype = 'dashed', color = '#00D1FF', size = 2) +
  geom_rect(data = oxMinControl, 
            aes(ymin = mean - serr, ymax = mean + serr, 
                xmin = 8, xmax = 700), 
            inherit.aes = FALSE, fill = '#00D1FF', alpha = 0.5)+
  scale_x_log10(limits = c(8, 700), breaks = c(10, 50, 75, 100, 200, 400, 500)) + 
  coord_cartesian(xlim = c(75, 500)) +
  genTheme() +
  labs(x = bquote(Loading ~(mg ~L^-1)), y = bquote('Minimum Oxygen' ~frac('mg', 'L') )) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 25),
        legend.position = 'None')
dev.off()

# Oxygen -- Stats -- GAM -----------------------------------------------
# ox0 <- oxWdf%>%
#   filter(treatment == 'Control')%>%
#   mutate(logLoading = 0,
#          serr = sd(slopePos)/sqrt(3))%>%
#   summarize_if(is.numeric, mean)

# oxControlList <- list(ox0$slopePos, 
#                       ox0$slopePos + ox0$serr, 
#                       ox0$slopePos - ox0$serr)%>%
#   sample()
# 
# ox0Add <- data.frame(treatment = c('Inorganic', 'Burned', 'Unburned'), 
#                      slopePos = c(oxControlList[[1]], oxControlList[[2]], oxControlList[[3]]), 
#                       loading = 0)

oxGamDf <- oxWdf%>%
  filter(treatment != 'Control')%>%
  # bind_rows(ox0Add)%>%
  mutate(log10Slope = log10(slopePos),
         loadingMg = loading*1000,
         logLoading = log10(loadingMg + 1),
         treatment = as.factor(treatment),
         treatment = fct_relevel(treatment, 'Burned'))
  # aov(log10Slope ~ treatment*loading, data = .)%>%
  # summary()

oxGam1 <-  gam(slopePos ~ s(logLoading, by = treatment, k = 3, bs = 'cr') + treatment,
               data = oxGamDf, method = "REML")

oxGam2 <-  gam(slopePos ~ s(logLoading, k = 3, bs = 'cr') + treatment,
    data = oxGamDf, method = "REML")

oxGam3 <-  gam(slopePos ~ s(logLoading, k = 3, bs = 'cr'),
                     data = oxGamDf, method = "REML")

#Which model is best?
AIC(oxGam1, oxGam2, oxGam3)

#Finding the knots when we independently model each smooth
oxGamSolo <- oxGamDf%>%
  group_by(treatment)%>%
  nest()%>%
  mutate(data = map(data, ~ gam(slopePos ~ s(logLoading, k = 2, bs = 'cr'), 
                                data = .x, method = 'REML')),
         check = map(data, ~gam.check(.x)),
         summary = map(data, ~summary(.x)),
         knots = map(data, ~.x$smooth[[1]]$xp%>%
                       as.data.frame()%>%
                       rename('logLoading' = 1)%>%
                       mutate(loading = 10^logLoading)))%>%
  unnest(knots)





gam.check(oxGam1)


# Looking at the summarry of the GAM
# burned mean response does differ from unburned and inorganic p < 6.01e-8
# burned has a linear relationships with laoding (Burned) edf = 1.576 p-value = 0.00126, (Unburned) is quadratic edf = 2.656 p-value < 2e-16
summary(oxGam1)

anova.gam(oxGam1)

concrvity(oxGam1)


# Oxygen -- Stats - GAM slope changes Oxygen Utilization rate -------------------
oxd1 <- derivatives(oxGam1, type = "central", order = '1')%>%
  mutate(loadingMg = 10^logLoading)

#This will identify where there are peaks or troughs in the slope (first derivative)
# There are none
oxSlopeChanges <- oxd1 %>%
  mutate(significant = .lower_ci > 0 | .upper_ci < 0) %>%
  group_by(.smooth) %>%
  mutate(difference = .derivative - lag(.derivative),
         slope_change = sign(difference) != lag(sign(difference)),
         loading = 10^logLoading - 1)%>%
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
  mutate(loading = 10^logLoading - 1,
         treatment_offset = case_when(treatment == "Burned"   ~ oxBurnedIntercept,
                                      treatment == "Unburned" ~ oxBurnedIntercept + oxUnburnedIntercept,
                                      treatment == 'Inorganic' ~ oxBurnedIntercept + oxInorganicIntercept),
         .estimate  = .estimate  + treatment_offset,
         .lower_ci  = .lower_ci  + treatment_offset,
         .upper_ci  = .upper_ci  + treatment_offset)


# plotting the smooths for SGR
pdf('./darkRemin/plots/oxygenGAM.pdf', width = 15, height = 10)
oxd1%>%
  ggplot(aes(loadingMg, .derivative, color = treatment)) +
  geom_line(aes(group = treatment), size = 3) +  
  geom_ribbon(aes(color = treatment, fill = treatment, ymin = .lower_ci, ymax = .upper_ci), alpha = 0.2, color = NA) +
  # geom_vline(data = oxSlopeChanges, aes(xintercept = loading, color = treatment), size = 2, linetype = 'dashed') +
  # scale_x_log10(breaks = c(0.01, 0.05, 0.075, 0.1, 0.2, 0.4, 0.5)) +
  scale_x_log10(breaks = c(10, 50, 75, 100, 200, 400, 500)) +
  scale_color_manual(values = gamColors) +
  scale_fill_manual(values = gamColors) +
  genTheme() +
  labs(x = bquote(Loading ~(mg ~L^-1)), y = 'fʻ(Oxygen Utilization Rate)' ) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 25),
        legend.position = 'None')

ggplot() +
  geom_point(data = oxGamDf, aes(x = loadingMg, y = slopePos, color = treatment), size = 4) +
  geom_line(data = oxSmooths, aes(x = loading, y = .estimate, color = treatment),
            size = 3) +  
  geom_ribbon(data = oxSmooths, aes(x = loading, y = .estimate, color = treatment, fill = treatment, ymin = .lower_ci, ymax = .upper_ci), 
              alpha = 0.2, color = NA) +
  scale_x_log10(breaks = c(10, 50, 75, 100, 200, 400, 500)) +
  scale_color_manual(values = gamColors) +
  scale_fill_manual(values = gamColors) +
  genTheme() +
  labs(x = bquote(Loading ~(mg ~L^-1)), y = 'Oxygen utilization rate') +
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
  scale_x_log10(breaks = c(10, 50, 75, 100, 200, 400, 500)) +
  labs(x = bquote(Loading ~(mg ~L^-1)), y = 'Oxygen utilization rate difference from Burned' ) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 25),
        legend.position = 'None')
dev.off()



#                                                    Mass spectrometry analysis --------------------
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
  scale_fill_gradient(low = "#F4FAFE", high = "#4F7556")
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

# MS -- Visualization - burned plant metabolites -------------------------------------------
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
  scale_fill_manual(values = unburnBurnColors) +
  geom_violin() +
  geom_point(stat = 'identity', color = 'grey', size = 5) +
  geom_point(stat = 'identity', color = 'white', size = 3) +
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
  scale_fill_manual(values = unburnBurnColors) +
  geom_violin() +
  geom_point(stat = 'identity', color = 'grey', size = 5) +
  geom_point(stat = 'identity', color = 'white', size = 3) +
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


richness <- burnUnburnMetabolites%>%
  filter(species != 'DOM')%>%
  group_by(species, treatment, replicate)%>%
  summarize_if(is.numeric, sum)%>%
  ungroup()%>%
  left_join(unburnedPlantDiversity, by = c('species', 'replicate', 'treatment'))

summ <- richness %>%
  group_by(species, treatment) %>%
  summarise(x = mean(binary), 
            y = mean(eveness),
            xse = sd(binary)/sqrt(n()), 
            yse = sd(eveness)/sqrt(n()),
            .groups = "drop")

ggplot(richness, aes(binary, eveness, colour = species, shape = treatment)) +
  geom_point(size = 2.5, alpha = 0.3) +
  geom_errorbar(data = summ, inherit.aes = FALSE,
                aes(x = x, ymin = y - yse, ymax = y + yse, colour = species), width = 0) +
  geom_errorbarh(data = summ, inherit.aes = FALSE,
                 aes(y = y, xmin = x - xse, xmax = x + xse, colour = species), height = 0) +
  geom_point(data = summ, aes(x, y), size = 5) +
  theme_bw()

#Richness vs eveness
pdf('./darkRemin/plots/RichnessVsEveness.pdf', width = 15, height = 10)
richness%>%
  mutate(treatment = as.factor(treatment),
         treatment = fct_relevel(treatment, 'Unburned'))%>%
  ggplot(aes(binary, eveness, color = species, shape = treatment)) +
  stat_ellipse(aes(fill = species, color = treatment), geom = 'polygon', alpha = 0.4, size = 3) +
  geom_point(stat = 'identity', size = 15, , alpha = 0.6) +
  # geom_errorbar(data = summ, inherit.aes = FALSE,
                # aes(x = x, ymin = y - yse, ymax = y + yse, colour = species), width = 0, size = 3) +
  # geom_errorbarh(data = summ, inherit.aes = FALSE,
                 # aes(y = y, xmin = x - xse, xmax = x + xse, colour = species), width = 0, size = 3) +
  # geom_point(data = summ, aes(x, y), size = 15) +
  scale_color_manual(values = c('white', 'black', '#F5D76E', '#0F9176',  '#793E0E')) +
  # scale_color_manual(values = c( '#B19A04', '#25C55B',  '#793E0E')) +
  scale_fill_manual(values = c('#F5D76E', '#0F9176',  '#793E0E')) +
  genTheme() +
  labs(y = 'Molecular Feature Eveness', x = 'Molecular Feature Richness') +
  theme(legend.position = "None")
dev.off()

#Increased diversity of lower intensity features in guinea grass and milo
pdf('./darkRemin/plots/shannonDiversity.pdf', width = 8, height = 8)
unburnedPlantDiversity%>%
  mutate(treatment = as.factor(treatment),
         treatment = fct_relevel(treatment, 'Unburned'))%>%
  ggplot(aes(treatment, shannon, fill = treatment)) +
  facet_wrap(~species) +
  scale_fill_manual(values = unburnBurnColors) +
  geom_violin() +
  geom_point(stat = 'identity', color = 'grey', size = 5) +
  geom_point(stat = 'identity', color = 'white', size = 3) +
  genTheme() +
  labs(y = 'Shannon Diversity Index', x = 'Treatment')
dev.off()


# MS -- Stats - ANOVA Diversity, number and intensity of metabolites -------------------------------------
#Shannon diversity anova
evennessAov <- unburnedPlantDiversity%>%
  aov(eveness ~ species*treatment, data = .)%>%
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
combinedShannonFeaturesFdr <- evennessAov%>%
  filter(term != 'Residuals')%>%
  mutate(test = 'evenness')%>%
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

annotationColors <- list(treatment = c('Unburned' = '#B4D699', 'Burned' = '#292F30'),
                         species = c('Milo' = '#793E0E', 'Haole koa' = '#129176', 'Guinea Grass' = '#F5D76E'))

burnUnburnClusterDendo<- pheatmap::pheatmap(burnUnburnHcaDf, cluster_rows = dendo, 
                                            color = brewer.pal(n = 9, name = "Greys"),
                                            annotation_color = annotationColors,
                                            annotation_row = annotations,
                                            angle_col = 45)

pdf('./darkRemin/plots/burnUnburnHCA.pdf', width = 15, height = 25)
burnUnburnClusterDendo
dev.off()


# MS -- Visualizations - NOSC, N, P of burned plants ----------------------
burnUnburnElements <- msWdf%>%
  filter(species != 'DOM')%>%
  left_join(siriusRaw%>%
              select(featureNumber, C:P), by = 'featureNumber')%>%
  group_by(uniqueID, loading, species, replicate, treatment)%>%
  mutate(p2c = P/C,
         n2c = N/C,
         o2c = O/C,
         h2c = H/C,
         propXic = xic/sum(xic),
         NOSC = (-((4*C + H - 3*N - 2*O + 5*P - 2*S)/C)+4),
         NOSC = ifelse(NOSC <= -4 | NOSC >= 4 , NA_real_, NOSC),
         x = xic*C,
         weight = x/sum(x, na.rm = TRUE),
         gCOX = (60.3) - 28.5*NOSC,
         weightN2c = n2c*propXic,
         weightP2c = p2c*propXic,
         weightO2c = o2c*propXic,
         weightH2c = h2c*propXic,
         weightNOSC = NOSC*weight,
         weightGcox = gCOX*propXic)%>%
  filter(n2c < 1)

burnUnburnElementalComp <- burnUnburnElements%>%
  summarize_if(is.numeric, mean, na.rm = TRUE)%>%
  ungroup()%>%
  mutate(treatment = as.factor(treatment),
         treatment = fct_relevel(treatment, 'Unburned'))

burnUnburnNOSC <- burnUnburnElements%>%
  summarize_if(is.numeric, sum, na.rm = TRUE)%>%
  ungroup()%>%
  mutate(treatment = as.factor(treatment),
         treatment = fct_relevel(treatment, 'Unburned'))

# Calculating the mean values to plot on the scatter instead of ellipses
meanPointsN2c <- burnUnburnElementalComp%>%
  group_by(species, treatment) %>%
  summarise(x = mean(weightO2c), 
            y = mean(weightN2c),
            xse = sd(weightO2c)/sqrt(n()), 
            yse = sd(weightN2c)/sqrt(n()),
            .groups = "drop")

pdf('./darkRemin/plots/burnUnburnO2cVsN2c.pdf', width = 15, height = 10)
burnUnburnElementalComp%>%
  ggplot(aes(weightO2c, weightN2c, shape = treatment)) +
  # facet_wrap(~species) +
  # geom_violin() +
  # geom_point(stat = 'identity', size = 10) +
  geom_point(aes(color = species), stat = 'identity', size = 15, alpha = 0.6) +
  stat_ellipse(aes(fill = species, color = treatment), geom = 'polygon', alpha = 0.2, size = 3) +
  # geom_errorbar(data = meanPointsN2c, inherit.aes = FALSE,
                # aes(x = x, ymin = y - yse, ymax = y + yse, colour = species), width = 0, size = 3) +
  # geom_errorbarh(data = meanPointsN2c, inherit.aes = FALSE,
                 # aes(y = y, xmin = x - xse, xmax = x + xse, colour = species), width = 0, size = 3) +
  # geom_point(data = meanPointsN2c, aes(x, y, color = species), size = 15) +
  scale_color_manual(values = c('grey', 'black', '#F5D76E', '#129176',  '#793E0E')) +
  # scale_color_manual(values = c('#B19A04', '#25C55B',  '#793E0E')) +
  scale_fill_manual(values = c('#F5D76E', '#129176',  '#793E0E')) +
  genTheme() +
  theme(legend.position = 'None')
dev.off()


pdf('./darkRemin/plots/burnUnburnElementViolins.pdf', width = 8, height = 8)
burnUnburnElementalComp%>%
  ggplot(aes(treatment, weightN2c, fill = treatment)) +
  facet_wrap(~species) +
  scale_fill_manual(values = unburnBurnColors) +
  geom_violin() +
  geom_point(stat = 'identity', color = 'white') +
  scale_y_continuous(limits = c(1.4e-5,2.5e-6), breaks = c(1.25E-5, 7.5e-6, 2.5e-6)) +
  genTheme()


burnUnburnElementalComp%>%
  ggplot(aes(treatment, weightO2c, fill = treatment)) +
  facet_wrap(~species) +
  scale_fill_manual(values = unburnBurnColors) +
  geom_violin() +
  scale_y_continuous(limits = c(4.4e-5,3.0e-5), breaks = c(4.4e-5, 4.0e-5, 3.6e-5, 3.2e-5)) +
  geom_point(stat = 'identity', color = 'white') +
  genTheme() 

burnUnburnElementalComp%>%
  ggplot(aes(treatment, weightP2c, fill = treatment)) +
  facet_wrap(~species) +
  scale_fill_manual(values = unburnBurnColors) +
  geom_violin() +
  geom_point(stat = 'identity', color = 'white') +
  genTheme() 

burnUnburnElementalComp%>%
  ggplot(aes(treatment, weightH2c, fill = treatment)) +
  facet_wrap(~species) +
  scale_fill_manual(values = unburnBurnColors) +
  geom_violin() +
  geom_point(stat = 'identity', color = 'white') +
  genTheme() 
dev.off()

pdf('./darkRemin/plots/burnUnburnNOSC.pdf', width = 15, height = 10)
burnUnburnNOSC%>%
  ggplot(aes(treatment, weightNOSC, fill = treatment)) +
  facet_wrap(~species) +
  scale_fill_manual(values = unburnBurnColors) +
  geom_boxplot(color = 'white') +
  geom_point(aes(shape = treatment), stat = 'identity', color = 'grey', size = 15) +
  geom_point(aes(shape = treatment), stat = 'identity', color = 'white', size = 10) +
  genTheme() 

burnUnburnElementalComp%>%
  ggplot(aes(weightN2c, weightNOSC, shape = treatment)) +
  # facet_wrap(~species) +
  # geom_violin() +
  # geom_point(stat = 'identity', size = 10) +
  geom_point(aes(color = species), stat = 'identity', size = 15) +
  stat_ellipse(aes(fill = species, color = treatment), geom = 'polygon', alpha = 0.2, size = 3) +
  scale_color_manual(values = c('white', 'black', '#F5D76E', '#129176',  '#793E0E')) +
  scale_fill_manual(values = c('#F5D76E', '#129176',  '#793E0E')) +
  genTheme() +
  theme(legend.position = 'None')
dev.off()

# MS -- Stats - elemental Composition -------------------------------------
plantElementalCompAovDf <- burnUnburnElementalComp%>%
  select(-weightNOSC)%>%
  left_join(burnUnburnNOSC%>%
              select(species, replicate, treatment, weightNOSC),
            by = c('species', 'replicate', 'treatment'))%>%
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
# MS -- Visualizations - NOSC, N, P, expectation for lability of dissolved metabolites at T0  --------
solubleMetaboliteElementsDf <- msWdf%>%
  filter(species == 'DOM',
         # timepoint == 'T0',
         featureNumber %in% allPlantMetabolites)%>%
  left_join(siriusRaw%>%
              select(featureNumber, C:I), by = 'featureNumber')%>%
  group_by(uniqueID, replicate, treatment, loading, timepoint)%>%
  mutate(p2c = P/C,
         n2c = N/C,
         o2c = O/C,
         h2c = H/C,
         propXic = xic/sum(xic),
         NOSC = (-((4*C + H - 3*N - 2*O + 5*P - 2*S)/C)+4),
         NOSC = ifelse(NOSC <= -4 | NOSC >= 4 , NA_real_, NOSC),
         AI = (1 + C - O - S - H/2)/(C - O - S - N - P),
         x = xic*C,
         weight = x/sum(x, na.rm = TRUE),
         gCOX = (60.3) - 28.5*NOSC,
         weightN2c = n2c*propXic,
         weightP2c = p2c*propXic,
         weightO2c = o2c*propXic,
         weightH2c = h2c*propXic,
         weightNOSC = NOSC*weight,
         weightGcox = gCOX*propXic,
         weightAI = AI*weight)%>%
  ungroup()%>%
  group_by(uniqueID, replicate, treatment, loading, timepoint)%>%
  filter(n2c < 1)

solubleMetaboliteNOSC <- solubleMetaboliteElementsDf%>%
  summarize_if(is.numeric, sum, na.rm = TRUE)%>%
  ungroup()%>%
  mutate(treatment = as.factor(treatment),
         treatment = fct_relevel(treatment, 'Control', 'Inorganic', 'Unburned'))%>%
  left_join(startingNitrogen, by = c('treatment', 'loading' , 'replicate'))

solubleMetaboliteAI <- solubleMetaboliteElementsDf%>%
  filter(timepoint == 'T0')%>%
  filter(!is.na(AI),
         !is.infinite(AI))%>%
  summarize_if(is.numeric, mean, na.rm = TRUE)%>%
  ungroup()%>%
  mutate(treatment = as.factor(treatment),
         treatment = fct_relevel(treatment, 'Control', 'Inorganic', 'Unburned'))
  
  
solubleMetaboliteElements <- solubleMetaboliteElementsDf%>%
  filter(timepoint == 'T0')%>%
  summarize_if(is.numeric, sum, na.rm = TRUE)%>%
    ungroup()%>%
    mutate(treatment = as.factor(treatment),
           treatment = fct_relevel(treatment, 'Control', 'Inorganic', 'Unburned'))%>%
    left_join(startingNitrogen, by = c('treatment', 'loading' , 'replicate'))

solubleAiControl <- solubleMetaboliteAI%>%
  filter(treatment == 'Control')%>%
  summarize(mean = mean(weightAI),
            serr = sd(weightAI)/sqrt(n()))

solubleNOSCControl <- solubleMetaboliteNOSC%>%
  filter(treatment == 'Control')%>%
  summarize(mean = mean(weightNOSC),
            serr = sd(weightNOSC)/sqrt(n()))

pdf('./darkRemin/plots/solubleMetaboliteNOSC.pdf', width = 20, height = 10)
solubleMetaboliteNOSC%>%
  filter(timepoint == 'T0',
         !treatment %in% c('Control', 'Inorganic'))%>%
  ggplot(aes(treatment, weightNOSC, fill = treatment)) +
  geom_hline(yintercept = solubleNOSCControl$mean, linetype = 'dashed', color = '#00D1FF', size = 2) +
  geom_rect(data = solubleNOSCControl, aes(ymin = mean - serr, ymax = mean + serr, xmin = -Inf, xmax = Inf), 
            inherit.aes = FALSE, fill = '#00D1FF', alpha = 0.5)+
  geom_violin() +
  geom_point(stat = 'identity', color = 'grey', size = 5) +
  geom_point(stat = 'identity', color = 'white', size = 3) +
  scale_fill_manual(values = unburnBurnColors) +
  genTheme() +
  theme(legend.position = 'None') + 

solubleMetaboliteAI%>%
  filter(!treatment %in% c('Control', 'Inorganic'))%>%
  ggplot(aes(treatment, weightAI, fill = treatment)) +
  geom_hline(yintercept = solubleAiControl$mean, linetype = 'dashed', color = '#00D1FF', size = 2) +
  geom_rect(data = solubleAiControl, aes(ymin = mean - serr, ymax = mean + serr, xmin = -Inf, xmax = Inf), 
            inherit.aes = FALSE, fill = '#00D1FF', alpha = 0.5)+
  geom_violin() +
  geom_point(stat = 'identity', color = 'grey', size = 5) +
  geom_point(stat = 'identity', color = 'white', size = 3) +
  scale_fill_manual(values = unburnBurnColors) +
  genTheme() +
  theme(legend.position = 'None')
# 
# solubleMetaboliteNOSC%>%
#   filter(treatment %in% c('Unburned', 'Burned'))%>%
#   ggplot(aes(timepoint, weightNOSC, fill = treatment)) +
#   geom_violin() +
#   geom_point(stat = 'identity', color = 'grey', size = 5) +
#   geom_point(stat = 'identity', color = 'white', size = 3) +
#   scale_fill_manual(values = unburnBurnColors) +
#   genTheme() +
#   facet_wrap(~treatment) +
#   theme(legend.position = 'None')
dev.off()

#Here I am plotting the leachates directly next to the plant ratios

pdf('./darkRemin/plots/solubleMetaboliteElements.pdf', width = 16, height = 10)
burnUnburnElementalComp%>%
  ggplot(aes(treatment, weightN2c, fill = treatment)) +
  facet_wrap(~species) +
  scale_fill_manual(values = unburnBurnColors) +
  geom_violin() +
  geom_point(stat = 'identity', color = 'white') +
  scale_y_continuous(limits = c(1.4e-5,2.5e-6), breaks = c(1.25E-5, 7.5e-6, 2.5e-6)) +
  genTheme()+
  labs(y = 'N:C per molecule') +
  theme(legend.position = 'None',
        axis.text.y = element_text(size = 25),
        axis.text.x = element_text(angle = 45, hjust = 1)) +

solubleMetaboliteElements%>%
  ggplot(aes(treatment, weightN2c, fill = treatment)) +
  geom_violin() +
  geom_point(stat = 'identity', color = 'grey', size = 5) +
  geom_point(stat = 'identity', color = 'white', size = 3) +
  scale_y_continuous(limits = c(1.4e-5,2.5e-6), breaks = c(1.25E-5, 7.5e-6, 2.5e-6)) +
  scale_fill_manual(values = treatmentColors) +
  genTheme() +
  labs(y = '') +
  theme(legend.position = 'None',
        axis.text.y = element_text(size = 0),
        axis.text.x = element_text(angle = 45, hjust = 1)) 
 


burnUnburnElementalComp%>%
  ggplot(aes(treatment, weightO2c, fill = treatment)) +
  facet_wrap(~species) +
  scale_fill_manual(values = unburnBurnColors) +
  geom_violin() +
  scale_y_continuous(limits = c(4.4e-5,3.0e-5), breaks = c(4.4e-5, 4.0e-5, 3.6e-5, 3.2e-5)) +
  geom_point(stat = 'identity', color = 'white') +
  genTheme() +
  labs(y = 'O:C per molecule') +
  theme(legend.position = 'None',
        axis.text.y = element_text(size = 25),
        axis.text.x = element_text(angle = 45, hjust = 1)) +

solubleMetaboliteElements%>%
  ggplot(aes(treatment, weightO2c, fill = treatment)) +
  geom_violin() +
  geom_point(stat = 'identity', color = 'grey', size = 5) +
  geom_point(stat = 'identity', color = 'white', size = 3) +
  scale_fill_manual(values = treatmentColors) +
  scale_y_continuous(limits = c(4.4e-5,3.0e-5), breaks = c(4.4e-5, 4.0e-5, 3.6e-5, 3.2e-5)) +
  genTheme()+
  labs(y = '') +
  theme(legend.position = 'None',
        axis.text.y = element_text(size = 0),
        axis.text.x = element_text(angle = 45, hjust = 1)) 

burnUnburnElementalComp%>%
  ggplot(aes(treatment, weightH2c, fill = treatment)) +
  facet_wrap(~species) +
  scale_fill_manual(values = unburnBurnColors) +
  scale_y_continuous(labels = label_scientific(), limits = c(1.65e-4, 1.15e-4), breaks = c(1.2e-4, 1.4e-4, 1.6e-4)) +
  geom_violin() +
  geom_point(stat = 'identity', color = 'white') +
  genTheme() +
  labs(y = 'H:C per molecule') +
  theme(legend.position = 'None',
        axis.text.y = element_text(size = 25),
        axis.text.x = element_text(angle = 45, hjust = 1)) +

solubleMetaboliteElements%>%
  ggplot(aes(treatment, weightH2c, fill = treatment)) +
  geom_violin() +
  scale_y_continuous(labels = label_scientific(), limits = c(1.65e-4, 1.15e-4), breaks = c(1.2e-4, 1.4e-4, 1.6e-4)) +
  geom_point(stat = 'identity', color = 'grey', size = 5) +
  geom_point(stat = 'identity', color = 'white', size = 3) +
  scale_fill_manual(values = treatmentColors) +
  genTheme()+
  labs(y = '') +
  theme(legend.position = 'None',
        axis.text.y = element_text(size = 0),
        axis.text.x = element_text(angle = 45, hjust = 1)) 


burnUnburnElementalComp%>%
  ggplot(aes(treatment, weightP2c, fill = treatment)) +
  facet_wrap(~species) +
  scale_fill_manual(values = unburnBurnColors) +
  scale_y_continuous(limits = c(3.1e-7, 1e-8)) +
  geom_violin() +
  geom_point(stat = 'identity', color = 'white') +
  genTheme() +
  labs(y = 'P:C per molecule') +
  theme(legend.position = 'None',
        axis.text.y = element_text(size = 25),
        axis.text.x = element_text(angle = 45, hjust = 1)) +

solubleMetaboliteElements%>%
  ggplot(aes(treatment, weightP2c, fill = treatment)) +
  geom_violin() +
  scale_y_continuous(limits = c(3.1e-7, 1e-8)) +
  geom_point(stat = 'identity', color = 'grey', size = 5) +
  geom_point(stat = 'identity', color = 'white', size = 3) +
  scale_fill_manual(values = treatmentColors) +
  genTheme()+
  labs(y = '') +
  theme(legend.position = 'None',
        axis.text.y = element_text(size = 0),
        axis.text.x = element_text(angle = 45, hjust = 1)) 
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

solubleMetaboliteElements%>%
  left_join(docClean, by = c('treatment', 'loading', 'replicate', 'timepoint'))%>%
  mutate(log10 = log10(xic),
         log10Doc = log10(NPOC))%>%
  group_by(treatment, loading, timepoint)%>%
  summarize_if(is.numeric, mean, na.rm = TRUE)%>%
  ungroup()%>%
  ggplot(aes(log10Doc, log10, color = treatment)) +
  geom_point(size = 6) +
  geom_smooth(method = 'lm') +
  scale_color_manual(values = treatmentColors) +
  genTheme()

docVsSolubleLm <- solubleMetaboliteElements%>%
  left_join(docClean, by = c('treatment', 'loading', 'replicate', 'timepoint'))%>%
  mutate(log10 = log10(xic),
         log10Doc = log10(NPOC))%>%
  group_by(treatment, loading, timepoint)%>%
  summarize_if(is.numeric, mean, na.rm = TRUE)%>%
  ungroup()%>%
  filter(treatment != 'Control')%>%
  group_by(treatment)%>%
  nest()%>%
  mutate(data = map(data, ~lm(log10 ~ log10Doc, data = .x)%>%
                      summary()),
         fullSum = map(data, ~tidy(.x)%>%
                         filter(term == 'log10Doc')),
         r2 = map(data, ~.x$r.squared),
         df = map(data, ~.x$df[[2]]))%>%
  unnest(c(fullSum, df, r2))%>%
  ungroup()%>%
  mutate(FDR = p.adjust(p.value, method = 'BH'))


# MS -- Stats -- soluble molecule compound classes ---------
solubleCompoundClasses <- msWdf%>%
  filter(species == 'DOM',
         timepoint == 'T0',
         featureNumber %in% allPlantMetabolites)%>%
  left_join(canopusRaw%>%
              select(featureNumber, superclass, class, subclass),
            by = 'featureNumber')%>%
  group_by(treatment, loading, replicate, superclass)%>%
  summarize_if(is.numeric, sum)%>%
  ungroup()%>%
  mutate(treatment = as.factor(treatment),
         treatment = fct_relevel(treatment, 'Control', 'Inorganic', 'Unburned'))

compoundClassLmer <- solubleCompoundClasses%>%
  mutate(asin = asin(sqrt(ra)))%>%
  group_by(superclass)%>%
  filter(sum(ra) > 0)%>%
  nest()%>%
  mutate(lmer = map(data, ~lmer(asin ~ treatment + (1|loading), data = .x)%>%
                      car::Anova()),
         emmeans = map(data, ~lmer(asin ~ treatment + (1|loading), data = .x)%>%
                         emmeans(pairwise ~ treatment, adjust = "tukey")%>%
                         summary()%>%
                         as.data.frame(.$contrasts)))

compoundClassLmerPvals <- compoundClassLmer%>%
  unnest(lmer)%>%
  ungroup()%>%
  mutate(fdr = p.adjust(`Pr(>Chisq)`, method = 'BH'))%>%
  filter(fdr < 0.05)

sigSuperclasses <- compoundClassLmerPvals%>%
  pull(superclass)


compoundClassEmmeansPvals <- compoundClassLmer%>%
  filter(superclass %in% sigSuperclasses)%>%
  unnest(emmeans)%>%
  ungroup()%>%
  filter(!is.na(p.value))%>%
  mutate(fdr = p.adjust(p.value, method = 'BH'))%>%
  filter(fdr < 0.05)

compoundClassLimiter <- compoundClassEmmeansPvals%>%
  # group_by(superclass)%>%
  # filter(contrast %in% c('Inorganic - Unburned', 'Control - Unburned', 'Control - Burned', 'Inorganic - Burned'),
         # min(estimate) < 0)%>%
  pull(superclass)%>%
  unique()

compoundClassEmmeansPvals%>%
  filter(superclass %in% compoundClassLimiter)


# MS -- Visualizations -- PCA of enriched superclasses --------------------
pcaDf <- solubleCompoundClasses%>%
  filter(superclass %in% compoundClassLimiter)%>%
  select(treatment, loading, replicate, superclass, asin)%>%
  pivot_wider(names_from = 'superclass', values_from = 'asin')
  # unite(sample, c('treatment', 'loading', 'replicate'), sep = '_')%>%
  # column_to_rownames(var = 'sample')

pca <- prcomp(pcaDf[4:ncol(pcaDf)], center = TRUE, scale. = TRUE)

pcagg <- as.data.frame(pca$x)
pcagg$treatment <- pcaDf$treatment
pcagg$loading <- pcaDf$loading

varExplained <- pca$sdev^2 / sum(pca$sdev^2)

pcagg%>%
  ggplot(aes(PC1, PC2, color = treatment)) +
  geom_point(size = 15) +
  scale_color_manual(values = treatmentColors) +
  labs(x = sprintf("PC1 (%.1f%%)", 100 * varExplained[1]),
       y = sprintf("PC2 (%.1f%%)", 100 * varExplained[2])) +
  genTheme()

pdf('./darkRemin/plots/pcaSuperclassEnrichment.pdf', width = 15, height = 10)
factoextra::fviz_pca_biplot(pca, habillage = pcaDf$treatment,
                            addEllipses = TRUE, label = 'none',
                            palette = treatmentColors,
                            pointsize = 15,    
                            pointshape = 19,   
                            arrowsize = 0, 
                            alpha.ind = 0.9,
                            mean.point = FALSE,
                            legend.position = NULL,
                            ggtheme = genTheme()) +
  theme(legend.position = "none") +
factoextra::fviz_pca_var(pca, label = 'none',
                         ggtheme = genTheme())
  # theme(panel.grid.major = element_line(color = "grey80", linewidth = 0.5),
  #       panel.grid.minor = element_line(color = "grey90", linewidth = 0.25))
factoextra::fviz_pca_var(pca, ggtheme = genTheme()) 
dev.off()

# MS -- Visualizations -- soluble heterocyclic compounds ---------

pdf('./darkRemin/plots/solubleCompoundClasses.pdf', width = 15, height = 10)
solubleCompoundClasses%>%
  filter(superclass %in% compoundClassLimiter)%>%
  ggplot(aes(treatment, ra, fill = treatment)) +
  geom_boxplot() +
  geom_point(stat = 'identity', color = 'grey', size = 5) +
  geom_point(stat = 'identity', color = 'white', size = 3) +
  scale_fill_manual(values = treatmentColors) +
  genTheme()+
  facet_wrap(~superclass, scales = 'free_y') +
  theme(legend.position = 'None') +
  labs(y = 'Relative abundance')
dev.off()


# MS -- Stats -- soluble heterocyclic compounds ---------------------------
solubleCompoundClasses%>%
  filter(superclass %like% '%heterocyc%')%>%
  mutate(asin = asin(sqrt(ra)))%>%
  lmer(asin ~ treatment + (1|loading), data = .)%>%
  car::Anova()

solubleCompoundClasses%>%
  filter(superclass %like% '%heterocyc%')%>%
  mutate(asin = asin(sqrt(ra)))%>%
  lmer(asin ~ treatment + (1|loading), data = .)%>%
  emmeans(pairwise ~ treatment, adjust = "tukey")%>%
  summary()%>%
  as.data.frame(.$contrasts)


# MS -- Stats -- GAM soluble metabolites at T0 ----------------------------
solubleMetabolitesGAMdf <- reminWdf%>%
  filter(timepoint == 'T0')%>%
  mutate(treatment = as.factor(treatment),
         treatment = fct_relevel(treatment, 'Control', 'Inorganic', 'Unburned'))%>%
  group_by(uniqueID, replicate, treatment, loading)%>%
  summarize_if(is.numeric, sum)%>%
  ungroup()%>%
  select(treatment, replicate, loading, xic)%>%
  filter(treatment != 'Control')%>%
  mutate(log10 = log10(xic + 1),
         loading = as.numeric(loading),
         loadingMg = loading*1000,
         loadingLog = log10(loadingMg),
         treatment = as.factor(as.character(treatment)),
         treatment = fct_relevel(treatment, 'Burned'))




# Running the three GAM models to check for fit
solubleGAM1 <-  gam(log10 ~ s(loadingLog, by = treatment, k = 3, bs = 'cr') + treatment,
                    data = solubleMetabolitesGAMdf, method = "REML")

solubleGAM2 <-  gam(log10 ~ s(loadingLog, k = 7) + treatment,
                    data = solubleMetabolitesGAMdf, method = "REML")

solubleGAM3 <-  gam(log10 ~ s(loadingLog, k = 7),
                    data = solubleMetabolitesGAMdf, method = "REML")

solubleUniqueKnots <- solubleMetabolitesGAMdf%>%
  group_by(treatment)%>%
  nest()%>%
  uniqueKnots(log10, loadingLog)

solubleUniqueKnots%>%
  unnest(knots)%>%
  select(-c(data, check, summary, logLoading))%>%
  rename(knotLocations = loading)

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
solubleMetabolitesd1 <- derivatives(solubleGAM1, type = "central", order = '1')%>%
  mutate(loadingMg = 10^loadingLog)

#This will identify where there are peaks or troughs in the slope (first derivative)
# So when there is a peak or a trough that means that the acceleration is direction is changing. ie. it was increasing and now it is decreasing.
solubleSlopeChanges <- solubleMetabolitesd1 %>%
  mutate(significant = .lower_ci > 0 | .upper_ci < 0) %>%
  group_by(.smooth) %>%
  mutate(difference = .derivative - lag(.derivative),
         slope_change = sign(difference) != lag(sign(difference)),
         loading = 10^loadingLog - 1)%>%
  filter(slope_change == TRUE)

# MS -- Visualiztaion -- GAM solubleMetabolites ----------------------------------------
#Checking for overlap between the smooths
solubleMetabolitesSmoothDifferences <- difference_smooths(solubleGAM1, smooth = "s(loadingLog)", group_means = TRUE)

solubleMetabolitesSmoothCompare <- solubleMetabolitesSmoothDifferences%>%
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
  ggplot(aes(loadingMg, .derivative, color = treatment)) +
  geom_line(aes(group = treatment), size = 3) +  
  geom_ribbon(aes(color = treatment, fill = treatment, ymin = .lower_ci, ymax = .upper_ci), alpha = 0.2, color = NA) +
  # geom_vline(data = solubleSlopeChanges, aes(xintercept = loading, color = treatment), size = 2, linetype = 'dashed') +
  scale_x_log10(breaks = c(10, 50, 75, 100, 200, 400, 500)) +
  scale_color_manual(values = gamColors) +
  scale_fill_manual(values = gamColors) +
  genTheme() +
  labs(x = bquote(Loading ~(mg ~L^-1)), y = 'fʻ(Soluble Metabolites)' ) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 25),
        legend.position = 'None')


ggplot() +
  geom_point(data = solubleMetabolitesGAMdf, aes(x = loadingMg, y = log10, color = treatment), size = 8) +
  geom_line(data = solubleMetaboliteSmooths, aes(x = loading, y = .estimate, color = treatment),
            size = 3) +  
  geom_ribbon(data = solubleMetaboliteSmooths, aes(x = loading, y = .estimate, color = treatment, fill = treatment, ymin = .lower_ci, ymax = .upper_ci), 
              alpha = 0.2, color = NA) +
  scale_x_log10(breaks = c(10, 50, 75, 100, 200, 400, 500)) +
  scale_color_manual(values = gamColors) +
  scale_fill_manual(values = gamColors) +
  genTheme() +
  labs(x = bquote(Loading ~(mg ~L^-1)), y = bquote(atop(Soluble ~Metabolite ~Intensity, ~(log[10] ~XIC)))) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 25),
        legend.position = 'None')

  solubleMetabolitesSmoothDifferences%>%
  filter(.level_1 != 'Inorganic')%>%
  mutate(loading = 10^loadingLog - 1)%>%
  ggplot(aes(loading, .diff, color = .level_2, fill = .level_2)) +
  geom_hline(yintercept = 0, size = 2, linetype = 'dashed') +
  geom_line(size = 3) +  
  geom_ribbon(aes(ymin = .lower_ci, ymax = .upper_ci),alpha = 0.2, color = NA) +
  scale_color_manual(values = diffColors) +
  scale_fill_manual(values = diffColors) +
  genTheme() +
  scale_x_log10(breaks = c(10, 50, 75, 100, 200, 400, 500)) +
  labs(x = bquote(Loading ~(mg ~L^-1)), y = 'Soluble Metabolite difference from Burned' ) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 25),
        legend.position = 'None')
dev.off()


# MS -- Stats - lmer elements between treatments at T0 --------------------------
solubleElementLmer <- solubleMetaboliteElements%>%
  select(replicate, treatment, loading, timepoint, weightN2c, weightP2c, weightO2c, weightH2c)%>%
  pivot_longer(weightN2c:weightH2c, names_to = 'variable', values_to = 'values')%>%
  filter(timepoint == 'T0',
         treatment != 'Inorganic')%>%
  group_by(variable)%>%
  nest()%>%
  mutate(lmer = map(data, ~lmer(values ~ treatment + (1|loading), data = .x)%>%
                      car::Anova()),
         emmeans = map(data, ~lmer(values ~ treatment + (1|loading), data = .x)%>%
           emmeans(pairwise ~ treatment, adjust = "tukey")%>%
             summary()%>%
             as.data.frame(.$contrasts)))


## Now the same stats for NOSC
solubleNOSCLmer <- solubleMetaboliteNOSC%>%
  select(replicate, treatment, loading, timepoint, weightNOSC)%>%
  mutate(variable = 'NOSC')%>%
  filter(timepoint == 'T0',
         treatment != 'Inorganic')%>%
  group_by(variable)%>%
  nest()%>%
  mutate(lmer = map(data, ~lmer(weightNOSC ~ treatment + (1|loading), data = .x)%>%
                      car::Anova()),
         emmeans = map(data, ~lmer(weightNOSC ~ treatment + (1|loading), data = .x)%>%
                         emmeans(pairwise ~ treatment, adjust = "tukey")%>%
                         summary()%>%
                         as.data.frame(.$contrasts)))

## Now the same stats for 
solubleAILmer <- solubleMetaboliteAI%>%
  select(replicate, treatment, loading, timepoint, AI, weightAI)%>%
  mutate(variable = 'AI')%>%
  filter(timepoint == 'T0',
         treatment != 'Inorganic')%>%
  group_by(variable)%>%
  nest()%>%
  mutate(lmer = map(data, ~lmer(weightAI ~ treatment + (1|loading), data = .x)%>%
                      car::Anova()),
         emmeans = map(data, ~lmer(weightAI ~ treatment + (1|loading), data = .x)%>%
                         emmeans(pairwise ~ treatment, adjust = "tukey")%>%
                         summary()%>%
                         as.data.frame(.$contrasts)))

# Joining elements and NOSC together for FDR corrections
solubleNOSCLmer%>%
  bind_rows(solubleElementLmer, solubleAILmer)%>%
  unnest(lmer)%>%
  ungroup()%>%
  mutate(lmerFDR = p.adjust(`Pr(>Chisq)`, method = 'BH'))

solubleElementsReportTable <- solubleNOSCLmer%>%
  bind_rows(solubleElementLmer, solubleAILmer)%>%
  unnest(lmer)%>%
  ungroup()%>%
  mutate(lmerFDR = p.adjust(`Pr(>Chisq)`, method = 'BH'))%>%
  select(variable, Chisq, Df, `Pr(>Chisq)`, lmerFDR, emmeans)%>%
  unnest(emmeans)%>%
  ungroup()%>%
  mutate(emmeansFDR = p.adjust(p.value, method = 'BH'))


# MS -- Stats - bioavailability lmer remineralization T0-TF ------------------------------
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

# 819 features significantly decrease from T0 to TF (10.8% of plant metabolites were labile)
sigDecrease <- degradationPvalues%>%
  filter(featureNumber %in% decreasingFeatures)%>%
  pull(featureNumber)

# 308 features significantly increase from T0 to TF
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


# MS -- Stats - Counting how many burned metabolites are labile -----------
msWdf%>%
  filter(species == 'DOM',
         treatment == 'Burned',
         !featureNumber %in% combined,
         featureNumber %in% allPlantMetabolites)%>%
  group_by(featureNumber)%>%
  filter(sum(xic) > 0)%>%
  ungroup()%>%
  pull(featureNumber)%>%
  unique()%>%
  length()

# MS -- Visualizations - decreased xic in remin ---------------------------
reminWdf <- msWdf%>%
  filter(species == 'DOM',
         uniqueID != 'R40',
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

totalDecreaseDf <- reminWdf%>%
  # filter(activity == 'recalcitrant')%>%
  mutate(treatment = as.factor(treatment),
         treatment = fct_relevel(treatment, 'Control', 'Inorganic', 'Unburned'))%>%
  group_by(uniqueID, replicate, treatment, loading, timepoint)%>%
  summarize_if(is.numeric, sum)%>%
  ungroup()%>%
  # mutate(logXic = log10(xic))%>%
  select(treatment, timepoint, replicate, loading, xic)%>%
  pivot_wider(names_from = 'timepoint', values_from = xic)%>%
  mutate(deltaXic = TF-T0,
         percentDecrease = deltaXic/T0,
         # logXic = log10(deltaXic),
         loading = as.numeric(loading))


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


labileVsTotal <- totalDecreaseDf%>%
  select(treatment, replicate, loading, deltaXic)%>%
  left_join(decreaseDf%>%
              select(treatment, replicate, loading, deltaXic)%>%
              mutate(deltaXic = -deltaXic)%>%
              rename(labileChange = deltaXic),
            by = c('treatment', 'replicate', 'loading'))
  



pdf('./darkRemin/plots/individualPlantLabileDecrease.pdf', width = 15, height = 10)
decreaseDf%>%
  filter(treatment != 'Control')%>%
  mutate(loadingMg = loading*1000,
         treatment == as.factor(treatment),
         treatment = fct_relevel(treatment, 'Burned'))%>%
  ggplot(aes(loadingMg, logXic, color = treatment)) +
  geom_point(size = 6) +
  stat_summary(aes(group = treatment), fun = mean, geom = "line", linewidth = 3) +
  scale_color_manual(values = gamColors) +
  scale_x_log10(breaks = c(10, 50, 75, 100, 200, 400, 500)) +
  # facet_wrap(~loading) +
  genTheme() +
  labs(y = bquote(atop('Decreased metabolite', 'intensity between timepoints')), x = 'Loading')

totalDecreaseDf%>%
  filter(treatment != 'Control')%>%
  mutate(loadingMg = loading*1000,
         treatment == as.factor(treatment),
         treatment = fct_relevel(treatment, 'Burned'))%>%
  ggplot(aes(loadingMg, deltaXic, color = treatment)) +
  geom_point(size = 6) +
  stat_summary(aes(group = treatment), fun = mean, geom = "line", linewidth = 3) +
  scale_color_manual(values = gamColors) +
  scale_x_log10(breaks = c(10, 50, 75, 100, 200, 400, 500)) +
  # facet_wrap(~loading) +
  genTheme() +
  labs(y = bquote(atop('Decreased metabolite', 'intensity between timepoints')), x = 'Loading')

labileVsTotal%>%
  filter(treatment != 'Control',
         !is.na(deltaXic))%>%
  mutate(loadingMg = loading*1000,
         treatment == as.factor(treatment),
         treatment = fct_relevel(treatment, 'Burned'))%>%
  ggplot(aes(deltaXic, labileChange, color = treatment)) +
  geom_point(size = 6) +
  stat_summary(aes(group = treatment), fun = mean, geom = "line", linewidth = 3) +
  scale_color_manual(values = gamColors) +
  scale_x_log10(breaks = c(10, 50, 75, 100, 200, 400, 500)) +
  # facet_wrap(~loading) +
  genTheme()
  # labs(y = bquote(atop('Decreased metabolite', 'intensity between timepoints')), x = 'Loading')

# reminWdf%>%
#   filter(activity == 'labile',
#          featureNumber %in% hk | featureNumber %in% hkBurned)%>%
#   mutate(treatment = as.factor(treatment),
#          treatment = fct_relevel(treatment, 'Control', 'Inorganic', 'Unburned'))%>%
#   group_by(uniqueID, replicate, treatment, loading, timepoint)%>%
#   summarize_if(is.numeric, sum)%>%
#   ungroup()%>%
#   mutate(loading = as.numeric(loading))%>%
#   select(treatment, timepoint, replicate, loading, xic)%>%
#   pivot_wider(names_from = 'timepoint', values_from = xic)%>%
#   mutate(deltaXic = T0-TF,
#          logXic = log10(deltaXic))%>%
#   ggplot(aes(loading, logXic, color = treatment)) +
#   geom_point(size = 6) +
#   stat_summary(aes(group = treatment), fun = mean, geom = "line", linewidth = 3) +
#   scale_color_manual(values = treatmentColors) +
#   scale_x_log10() +
#   # facet_wrap(~loading) +
#   genTheme() +
#   labs(y = bquote(atop('Decreased metabolite', 'intensity between timepoints')), x = 'Loading')
# 
# reminWdf%>%
#   filter(activity == 'labile',
#          featureNumber %in% gg | featureNumber %in% ggBurned)%>%
#   mutate(treatment = as.factor(treatment),
#          treatment = fct_relevel(treatment, 'Control', 'Inorganic', 'Unburned'))%>%
#   group_by(uniqueID, replicate, treatment, loading, timepoint)%>%
#   summarize_if(is.numeric, sum)%>%
#   ungroup()%>%
#   mutate(loading = as.numeric(loading))%>%
#   select(treatment, timepoint, replicate, loading, xic)%>%
#   pivot_wider(names_from = 'timepoint', values_from = xic)%>%
#   mutate(deltaXic = T0-TF,
#          logXic = log10(deltaXic))%>%
#   ggplot(aes(loading, logXic, color = treatment)) +
#   geom_point(size = 6) +
#   stat_summary(aes(group = treatment), fun = mean, geom = "line", linewidth = 3) +
#   scale_color_manual(values = treatmentColors) +
#   scale_x_log10() +
#   # facet_wrap(~loading) +
#   genTheme() +
#   labs(y = bquote(atop('Decreased metabolite', 'intensity between timepoints')), x = 'Loading')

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
         loadingMg = loading*1000,
         loadingLog = log10(loadingMg + 1),
         treatment = as.factor(as.character(treatment)),
         treatment = fct_relevel(treatment, 'Burned'))


# Running the three GAM models to check for fit
decreaseGAM1 <-  gam(logXic ~ s(loadingLog, by = treatment, k = 3, bs = 'cr') + treatment,
                    data = decreaseGAMdf, method = "REML")

decreaseGAM2 <-  gam(logXic ~ s(loadingLog, k = 3) + treatment,
                    data = decreaseGAMdf, method = "REML")

decreaseGAM3 <-  gam(logXic ~ s(loadingLog, k = 3),
                    data = decreaseGAMdf, method = "REML")


decreaseuniqueSmooths <- decreaseGAMdf%>%
  group_by(treatment)%>%
  nest()%>%
  uniqueKnots(logXic, loadingLog)


decreaseuniqueSmooths%>%
  unnest(knots)%>%
  select(-c(data, check, summary, logLoading))%>%
  rename(knotLocations = loading)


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
decreaseMetabolitesd1 <- derivatives(decreaseGAM1, type = "central", order = '1')%>%
  mutate(loadingMg = 10^loadingLog)

#This will identify where there are peaks or troughs in the slope (first derivative)
# So when there is a peak or a trough that means that the acceleration is direction is changing. ie. it was increasing and now it is decreasing.
decreaseSlopeChanges <- decreaseMetabolitesd1 %>%
  mutate(significant = .lower_ci > 0 | .upper_ci < 0) %>%
  group_by(.smooth) %>%
  mutate(difference = .derivative - lag(.derivative),
         slope_change = sign(difference) != lag(sign(difference)),
         loading = 10^loadingLog)%>%
  filter(slope_change == TRUE)


# MS -- Visualiztaion -- GAM decreasing metabolites ----------------------------------------
draw(decreaseGAM1)

#Checking for significant differences between the smooths
decreaseSmoothDifferences <- difference_smooths(decreaseGAM1, smooth = "s(loadingLog)", group_means = TRUE)


decreaseSmoothCompare <- decreaseSmoothDifferences%>%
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



# plotting the smooths for decreased remin
pdf('./darkRemin/plots/decreaseReminGAM.pdf', width = 15, height = 10)
decreaseMetabolitesd1%>%
  ggplot(aes(loadingMg, .derivative, color = treatment)) +
  geom_line(aes(group = treatment), size = 3) +  
  geom_ribbon(aes(color = treatment, fill = treatment, ymin = .lower_ci, ymax = .upper_ci), alpha = 0.2, color = NA) +
  scale_x_log10(breaks = c(0, 10, 50, 75, 100, 200, 400, 500)) +
  scale_color_manual(values = gamColors) +
  scale_fill_manual(values = gamColors) +
  genTheme() +
  labs(x = bquote(Loading ~(mg ~L^-1)), y = 'fʻ(depleted metabolite intensity)' ) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 25),
        legend.position = 'None')


ggplot() +
  geom_point(data = decreaseGAMdf, aes(x = loadingMg, y = logXic, color = treatment), size = 8) +
  geom_line(data = decreaseSmooths, aes(x = loading, y = .estimate, color = treatment),
            size = 3) +  
  geom_ribbon(data = decreaseSmooths, aes(x = loading, y = .estimate, color = treatment, fill = treatment, ymin = .lower_ci, ymax = .upper_ci), 
              alpha = 0.2, color = NA) +
  scale_x_log10(breaks = c(10, 50, 75, 100, 200, 400, 500)) +
  scale_color_manual(values = gamColors) +
  scale_fill_manual(values = gamColors) +
  genTheme() +
  labs(x = bquote(Loading ~(mg ~L^-1)), y = bquote(atop('Decreased metabolite', 'intensity between timepoints'))) +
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
  scale_x_log10(breaks = c(10, 50, 75, 100, 200, 400, 500)) +
  labs(x = bquote(Loading ~(mg ~L^-1)), y = 'Depleated metabolite intensity difference from Burned' ) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 25),
        legend.position = 'None')
dev.off()


# MS -- Stats - regression -- ratio of soluble metabolites to decreased metabolites --------
ratioGamdf <- decreaseGAMdf%>%
  select(treatment, replicate, loading, T0, deltaXic, logXic)%>%
  rename(decreaseLog = logXic)%>%
  mutate(
         percentUtilization = deltaXic/T0,
         # startingLogXic = log10(T0 + 1),
         loadingMg = loading*1000,
         logLoading = log10(loadingMg))%>%
  left_join(solubleMetabolitesGAMdf%>%
              mutate(startingLogXic = log10)%>%
              select(replicate, treatment, loading, startingLogXic),
            by = c('treatment', 'replicate', 'loading'))


ratioGamdf%>%
  group_by(treatment)%>%
  nest()%>%
  mutate(data = map(data, ~ lm(decreaseLog ~ startingLogXic, data = .x)%>%
                      summary()),
         fullSum = map(data, ~tidy(.x)%>%
                         filter(term == 'startingLogXic')),
         r2 = map(data, ~.x$r.squared),
         df = map(data, ~.x$df[[2]]))%>%
           unnest(c(fullSum, df, r2))%>%
           ungroup()%>%
           mutate(FDR = p.adjust(p.value, method = 'BH'))

gamAIC(ratioGamdf, percentUtilization, logLoading)



ratioBurned <- ratioGamdf%>%
  filter(treatment != 'Unburned')

# MS -- Visualization - regression of soluble vs decreased metabolites --------
pdf('./darkRemin/plots/solubleVsLabile.pdf', width = 15, height = 10)
ratioGamdf%>%
  ggplot(aes(x = startingLogXic, y= decreaseLog, color = treatment)) +
  geom_smooth(aes(group = treatment), method = 'lm', size = 3) +
  geom_point(size = 8, color = 'black') +
  geom_point(aes(color = treatment), size = 6) +
  scale_color_manual(values = gamColors) +
  scale_fill_manual(values = gamColors) +
  genTheme() +
  labs(y = bquote(atop(Labile ~molecular ~features ~degradation, ~(log[10] ~Delta~XIC))), x = 'Intensity of soluble metabolites') +
  theme(axis.text.x = element_text(angle = 45, hjust  = 1, size = 25),
        legend.position = 'None')
# 
# ratioGamdf%>%
#   filter(treatment == 'Unburned')%>%
#   ggplot(aes(x = loadingMg, y= percentUtilization, color = treatment)) +
#   geom_smooth(aes(group = treatment), method = 'lm', size = 3) +
#   geom_point(size = 6) +
#   geom_smooth(data = ratioBurned, method = 'lm', size = 3, linetype = 'dashed') +
#   scale_color_manual(values = gamColors) +
#   scale_fill_manual(values = gamColors) +
#   scale_x_log10(breaks = c(10, 50, 75, 100, 200, 400, 500)) +
#   genTheme() +
#   labs(y = 'Percent of labile XIC degraded', x = bquote(~Loading ~mg ~L^-1)) +
#   theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 25),
#         legend.position = 'None')
dev.off()

# MS -- Stats - GAM percent Utilization -----------------------------------
utilGam <- ratioGamdf%>%
  group_by(treatment)%>%
  nest()%>%
  mutate(data = map(data, ~ gam(percentUtilization ~ s(logLoading, k = 3, bs = 'cr'),
                                data = .x, method = 'REML')),
         check = map(data, ~gam.check(.x)),
         summary = map(data, ~summary(.x)),
         knots = map(data, ~.x$smooth[[1]]$xp%>%
                       as.data.frame()%>%
                       rename('logLoading' = 1)%>%
                       mutate(loading = 10^logLoading)))

utilGam%>%
  unnest(knots)

sgrGAM <- gam(sgr ~ s(loadingLog, by = treatment, k = 7, bs = 'cr') + treatment,
              data = sgrGamDf, method = "REML")

utilGamCheck <- gam(percentUtilization ~ s(logLoading, by = treatment, k = 3, bs = 'cr') + treatment,
    data = ratioGamdf, method = 'REML')

summary(utilGamCheck)

utilVis <- utilGam%>%
  mutate(coef = map(data, ~ coef(.x)[1]),
         smooths = map2(data, coef, ~smooth_estimates(.x)%>%
                          add_confint()%>%
                          mutate(loading = 10^logLoading-1,
                                 treatment_offset = .y,
                                 .estimate  = .estimate  + treatment_offset,
                                 .lower_ci  = .lower_ci  + treatment_offset,
                                 .upper_ci  = .upper_ci  + treatment_offset)))%>%
  unnest(smooths)


pdf('~/Downloads/minimumKnots.pdf', width = 15, height = 10)
ggplot() +
  geom_point(data = ratioGamdf, aes(x = loadingMg, y = percentUtilization, color = treatment), size = 8) +
  geom_line(data = utilVis, aes(x = loading, y = .estimate, color = treatment),
            size = 3) +  
  geom_ribbon(data = utilVis, aes(x = loading, y = .estimate, color = treatment, fill = treatment, ymin = .lower_ci, ymax = .upper_ci), 
              alpha = 0.2, color = NA) +
  # geom_hline(yintercept = sgr0Mean, size = 2, linetype = 'dashed', color = '#00D1FF') +
  # geom_ribbon(data = sgrRng, aes(x = loading, y = .estimate, ymin = .lower_ci, ymax = .upper_ci), 
  #             alpha = 0.2, fill = '#00D1FF')+ 
  # scale_x_log10(breaks = c(0, 0.01, 0.05, 0.075, 0.1, 0.2, 0.4, 0.5)) +
  scale_x_log10(breaks = c(10, 50, 75, 100, 200, 400, 500)) +
  scale_color_manual(values = gamColors) +
  scale_fill_manual(values = gamColors) +
  genTheme() +
  labs(x = bquote(Loading ~(mg ~L^-1)), y = 'Percent Utilization of labile XIC' ) +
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
# pdf('./darkRemin/plots/reminLabileVsSgr.pdf', width = 12, height = 10)
# reminWdf%>%
#   filter(activity == 'labile')%>%
#   mutate(treatment = as.factor(treatment),
#          treatment = fct_relevel(treatment, 'Control', 'Inorganic', 'Unburned'))%>%
#   group_by(uniqueID, replicate, treatment, loading, timepoint)%>%
#   summarize_if(is.numeric, sum)%>%
#   ungroup()%>%
#   # mutate(logXic = log10(xic))%>%
#   select(treatment, timepoint, replicate, loading, xic)%>%
#   pivot_wider(names_from = 'timepoint', values_from = xic)%>%
#   mutate(deltaXic = T0-TF,
#          logDeltaXic = log10(deltaXic))%>%
#   left_join(sgrDf%>%
#               mutate(replicate = as.character(replicate)), by = c('replicate', 'loading', 'treatment'))%>%
#   group_by(treatment, loading)%>%
#   mutate(n = 1,
#          n = sum(n),
#          xerr = sd(logDeltaXic)/sqrt(n),
#          yerr = sd(sgr)/sqrt(n))%>%
#   summarize_if(is.numeric, mean, na.rm = TRUE)%>%
#   ungroup()%>%
#   unite(color, c(treatment, loading), sep = '_', remove = FALSE)%>%
#   ggplot(aes(logDeltaXic, sgr, color = treatment)) +
#   stat_summary(aes(group = treatment), fun = mean, geom = "line", linewidth = 3) +
#   scale_color_manual(values = treatmentColors) +
#   geom_point(aes(color = color), size = 6) +
#   scale_color_manual(values = c(treatmentColors, fullGradient5)) +
#   geom_errorbar(aes(ymin = sgr - yerr, ymax = sgr + yerr), linewidth = 2) +
#   geom_errorbarh(aes(xmin = logDeltaXic - xerr, xmax = logDeltaXic + xerr), linewidth = 2) +
#   # facet_wrap(~loading) +
#   genTheme() +
#   labs(y = 'specific growth rate', x = 'Decreased metabolite intensity between timepoints') +
#   theme(legend.position = 'None')
# dev.off()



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
  geom_point(size = 6) +
  geom_smooth(data = oxDecreaseInrganic, aes(group = treatment), method = 'lm', se = FALSE, size = 3, linetype = 'dashed') +
  geom_point(data = oxDecreaseInrganic, size = 6) +
  scale_color_manual(values = c('#1E2122', '#B4D699', '#794F7E')) +
  scale_fill_manual(values = c('#1E2122', '#B4D699', '#794F7E')) +
  genTheme() +
  labs(y = 'Depletion of Metabolite intensity', x = 'Oxygen utilization rate') +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 25),
        legend.position = 'None')
dev.off()

  

# MS -- Visualization -- psuedo Metabolite utilization efficiency ---------------
pdf('./darkRemin/plots/psuedoMicrobialGrowthEfficiency.pdf', width = 15, height = 10)
reminWdf%>%
  filter(activity == 'labile')%>%
  filter(treatment != 'Inorganic')%>%
  mutate(treatment = as.factor(treatment),
         treatment = fct_relevel(treatment, 'Control', 'Unburned'))%>%
  group_by(uniqueID, replicate, treatment, loading, timepoint)%>%
  summarize_if(is.numeric, sum)%>%
  ungroup()%>%
  select(treatment, timepoint, replicate, loading, xic)%>%
  pivot_wider(names_from = 'timepoint', values_from = xic)%>%
  mutate(deltaXic = T0-TF,
         logDeltaXic = (log(T0) - log(TF))/36)%>%
  left_join(sgrDf%>%
              mutate(replicate = as.character(replicate)), by = c('replicate', 'loading', 'treatment'))%>%
  mutate(growthEfficiency = sgr/logDeltaXic,
         loadingMg = as.numeric(loading)*1000)%>%
  ggplot(aes(treatment, growthEfficiency, fill = treatment)) +
  geom_violin() +
  geom_point(size = 5, color = 'white') +
  # ggplot(aes(loadingMg, growthEfficiency, color = treatment)) +
  # geom_point(stat = 'identity', size = 5) +
  # stat_summary(aes(group = treatment), fun = mean, geom = "line", linewidth = 3) +
  scale_fill_manual(values = c('#00D1FF', '#47704A', '#292F30')) 
  # # scale_color_manual(values = ) +
  # # scale_y_log10() +
  # scale_x_log10(breaks = c(10, 50, 75, 100, 200, 400, 500)) +
  # genTheme() +
  # # labs(x = bquote(Loading ~(mg ~L^-1)), y = bquote(atop('Metabolite Utilization Efficiency (MUE)', frac(paste(Delta, ' Specific growth rate'), 
  # #                                                                                           paste(Delta, ' metabolite utilization'))))) +
  # theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 25))
dev.off()


# MS -- Stats - GAM metabolite utilization efficiency ---------------------------
cueGAMdf <- reminWdf%>%
  # filter(activity == 'labile')%>%
  # treatment != 'Inorganic')%>%
  mutate(treatment = as.factor(treatment),
         treatment = fct_relevel(treatment, 'Control', 'Inorganic', 'Unburned'))%>%
  group_by(uniqueID, replicate, treatment, loading, timepoint)%>%
  summarize_if(is.numeric, sum)%>%
  ungroup()%>%
  select(treatment, timepoint, replicate, loading, xic)%>%
  pivot_wider(names_from = 'timepoint', values_from = xic)%>%
  mutate(deltaXic = T0-TF,
         # logDeltaXic = log10(deltaXic),
         specificXic = (log(T0) - log(TF))/36)%>%
  left_join(sgrDf%>%
              mutate(replicate = as.character(replicate),
                     B = T0*20)%>%
              select(replicate, treatment, loading, B, sgr),
            by = c('replicate', 'loading', 'treatment'))%>%
  mutate(growthEfficiency = (B*(1-sgr))/specificXic)%>%
  filter(treatment != 'Control')%>%
  mutate(loading = as.numeric(loading),
         loadingMg = loading*1000,
         loadingLog = log10(loadingMg),
         # logGrowth = log10(growthEfficiency),
         treatment = as.factor(as.character(treatment)),
         treatment = fct_relevel(treatment, 'Burned'))%>%
  filter(!is.na(growthEfficiency))


# Running the three GAM models to check for fit
cueGAM1 <-  gam(growthEfficiency ~ s(loadingLog, by = treatment, k = 7) + treatment,
                     data = cueGAMdf, method = "REML")

cueGAM2 <-  gam(growthEfficiency ~ s(loadingLog, k = 7) + treatment,
                     data = cueGAMdf, method = "REML")

cueGAM3 <-  gam(growthEfficiency ~ s(loadingLog, k = 7),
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
cued1 <- derivatives(cueGAM1, type = "central", order = '1', n = 80)%>%
  mutate(loadingMg = 10^loadingLog)

#This will identify where there are peaks or troughs in the slope (first derivative)
# So when there is a peak or a trough that means that the acceleration is direction is changing. ie. it was increasing and now it is decreasing.
cueSlopeChanges <- cued1 %>%
  mutate(significant = .lower_ci > 0 | .upper_ci < 0) %>%
  group_by(.smooth) %>%
  mutate(difference = .derivative - lag(.derivative),
         slope_change = sign(difference) != lag(sign(difference)),
         loading = 10^loadingLog - 1)%>%
  filter(slope_change == TRUE)

# MS -- Visualiztaion -- GAM MUE ----------------------------------------
draw(cueGAM1)

cueSmoothDifferences<- difference_smooths(cueGAM1, smooth = "s(loadingLog)",  group_means = TRUE)

cueSmoothCompare <- cueSmoothDifferences%>%
  filter(.level_1 != 'Inorganic')%>%
  mutate(loading = 10^loadingLog - 1,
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
  ggplot(aes(loadingMg, .derivative, color = treatment)) +
  geom_line(aes(group = treatment), size = 3) +  
  geom_ribbon(aes(color = treatment, fill = treatment, ymin = .lower_ci, ymax = .upper_ci), alpha = 0.2, color = NA) +
  # geom_vline(data = cueSlopeChanges, aes(xintercept = loading, color = treatment), size = 2, linetype = 'dashed') +
  scale_x_log10(breaks = c(10, 50, 75, 100, 200, 400, 500)) +
  scale_color_manual(values = gamColors) +
  scale_fill_manual(values = gamColors) +
  genTheme() +
  labs(x = bquote(Loading ~(mg ~L^-1)), y = 'fʻ(Metabolite utilization rate)' ) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 25),
        legend.position = 'None')

ggplot() +
  geom_point(data = cueGAMdf, aes(x = loadingMg, y = growthEfficiency, color = treatment), size = 8) +
  geom_line(data = cueSmooths, aes(x = loading, y = .estimate, color = treatment),
            size = 3) +  
  geom_ribbon(data = cueSmooths, aes(x = loading, y = .estimate, color = treatment, fill = treatment, ymin = .lower_ci, ymax = .upper_ci), 
              alpha = 0.2, color = NA) +
  scale_x_log10(breaks = c(10, 50, 75, 100, 200, 400, 500)) +
  scale_color_manual(values = gamColors) +
  scale_fill_manual(values = gamColors) +
  genTheme() +
  # labs(x = bquote(Loading ~(mg ~L^-1)), y = bquote(atop('Metabolite Utilization Efficiency (MUE)', ~log[10] ~frac(paste(Delta, ' Specific growth rate'), 
                                                                                                    # paste(Delta, ' metabolite utilization'))))) +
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
  scale_x_log10(breaks = c(10, 50, 75, 100, 200, 400, 500)) +
  labs(x = bquote(Loading ~(mg ~L^-1)), y = 'Metabolite utilization rate difference from Burned' ) +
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










# MS -- Stats -- ANOVA of recalcitrant molecules to characterize molecules only bioavailable in burned --------
burnedReduced <- reminWdf%>%
  filter(!activity %in% c('labile', 'acumulite'))%>%
  mutate(treatment = as.factor(treatment),
         treatment = fct_relevel(treatment, 'Control', 'Inorganic', 'Unburned'))

burnedReducedAnova <- burnedReduced%>%
  group_by(featureNumber)%>%
  filter(sum(xic) > 0, 
         loading > 0.075)%>%
  nest()%>%
  mutate(data = map(data, ~aov(asin ~timepoint*treatment, data = .x)%>%
           tidy()))%>%
  unnest(data)%>%
  ungroup()%>%
  mutate(fdr = p.adjust(p.value, method = 'BH'))%>%
  filter(term == 'timepoint:treatment',
         fdr < 0.05)

burnedReducedAnovaSigs <- burnedReducedAnova%>%
  pull(featureNumber)%>%
  unique()
  
burnReducedTimepoint <- burnedReduced%>%
  group_by(featureNumber, treatment)%>%
  filter(sum(xic) > 0, 
         loading > 0.075,
         featureNumber %in% burnedReducedAnovaSigs)%>%
  nest()%>%
  mutate(data = map(data, ~ aov(asin ~ timepoint, data = .x)),
         pvalue = map(data, ~ tidy(.x)),
         estimate = map(data, ~coef(.x)[[2]]))
         # pvals = map(data, ~ car::Anova(.x)%>%
         #               .[['Pr(>Chisq)']]),
         # direction = map(data, ~ coef(.x)))

sigBurnReduced <- burnReducedTimepoint%>% 
  unnest(c(pvalue, estimate))%>% 
  ungroup()%>%
  filter(estimate < 0,
         term != 'Residuals')%>%
  mutate(fdr = p.adjust(p.value, method = 'BH'))%>%
  select(-c(data:estimate))%>%
  pivot_wider(names_from = 'treatment', values_from = 'fdr')%>%
  filter(Burned < 0.05, Inorganic > 0.05 | is.na(Inorganic), Unburned > 0.05 | is.na(Unburned))%>%
  pull(featureNumber)%>%
  unique()



# Visualization -- composition of sigDecreaseMolecules -------------------------------------
mostAbunBurnedBioavailable <- reminWdf%>%
  left_join(canopusRaw%>%
              select(featureNumber, superclass, class, subclass),
            by = 'featureNumber')%>%
  filter(featureNumber %in% sigBurnReduced)%>%
  mutate(loadingGroup = ifelse(loading > 0.075, '≥ 100 mg/L', '≤ 75 mg/L'))%>%
  unite(color, c(treatment, timepoint), sep = ' ', remove = FALSE)%>%
  mutate(loadingGroup = ifelse(loading > 0.075, '≥ 100 mg/L', '≤ 75 mg/L'),
         color = as.factor(color),
         color = fct_relevel(color, 'Control T0',  'Control TF', 'Inorganic T0', 'Inorganic TF', 'Unburned T0', 'Unburned TF'))%>%
  unite(feature, c(superclass, featureNumber), sep = ' ', remove = FALSE)%>%
  summarize(ra = sum(ra), .by = c(treatment, loading, timepoint, replicate, superclass, loadingGroup, color))%>%
  summarize(ra = mean(ra), 
            sd = sd(ra), .by = c(treatment, timepoint, superclass, loadingGroup))




pdf('./darkRemin/plots/sigDecreaseBurnedMolecules.pdf', width = 25, height = 40)
reminWdf%>%
  left_join(canopusRaw%>%
              select(featureNumber, superclass, class, subclass),
            by = 'featureNumber')%>%
  filter(featureNumber %in% sigBurnReduced)%>%
  mutate(loadingGroup = ifelse(loading > 0.075, '≥ 100 mg/L', '≤ 75 mg/L'))%>%
  unite(color, c(treatment, timepoint), sep = ' ', remove = FALSE)%>%
  mutate(loadingGroup = ifelse(loading > 0.075, '≥ 100 mg/L', '≤ 75 mg/L'),
         color = as.factor(color),
         color = fct_relevel(color, 'Control T0',  'Control TF', 'Inorganic T0', 'Inorganic TF', 'Unburned T0', 'Unburned TF'))%>%
  unite(feature, c(superclass, featureNumber), sep = ' ', remove = FALSE)%>%
  # summarize(ra = sum(ra), .by = c(treatment, loading, timepoint, replicate, superclass, loadingGroup, color))%>%
  ggplot(aes(color, ra)) +
  stat_summary(aes(group = treatment, color = treatment), fun = 'mean', geom = 'line', linewidth = 2) +
  stat_summary(aes(color = color), fun = 'mean', position = position_dodge(width = 0.75), size = 2) +
  geom_point(color = 'black', stat = 'identity', size = 5, alpha = 0.4, position = position_dodge(width = 0.75)) +
  geom_point(aes(color = color), stat = 'identity', size = 3, alpha = 0.4, position = position_dodge(width = 0.75)) +
  facet_wrap(feature~loadingGroup, scales = 'free_y', ncol = 10) +
  scale_color_manual(values = c(treatmentColors, timepointTreatmentColors)) +
  genTheme() +
  labs(y = 'Relative Abundance', x = 'Treatment') +
  theme(axis.text.x = element_text(size = 8, angle = 45, hjust = 1),
        axis.text.y = element_text(size = 8),
        legend.position = 'None')
dev.off()

pdf('./darkRemin/plots/sigDecreaseBurnedSuperclass.pdf', width = 15, height = 18)
reminWdf%>%
  left_join(canopusRaw%>%
              select(featureNumber, superclass, class, subclass),
            by = 'featureNumber')%>%
  filter(featureNumber %in% sigBurnReduced)%>%
  unite(color, c(treatment, timepoint), sep = ' ', remove = FALSE)%>%
  mutate(loadingGroup = ifelse(loading > 0.075, '≥ 100 mg/L', '≤ 75 mg/L'),
         color = as.factor(color),
         color = fct_relevel(color, 'Control T0',  'Control TF', 'Inorganic T0', 'Inorganic TF', 'Unburned T0', 'Unburned TF'))%>%
  summarize(ra = sum(ra), .by = c(treatment, loading, timepoint, replicate, superclass, loadingGroup, color))%>%
  ggplot(aes(color, ra)) +
  stat_summary(aes(group = treatment, color = treatment), fun = 'mean', geom = 'line', linewidth = 2) +
  stat_summary(aes(color = color), fun = 'mean', position = position_dodge(width = 0.75), size = 2) +
  geom_point(color = 'black', stat = 'identity', size = 5, alpha = 0.4, position = position_dodge(width = 0.75)) +
  geom_point(aes(color = color), stat = 'identity', size = 3, alpha = 0.4, position = position_dodge(width = 0.75)) +
  facet_wrap(superclass~loadingGroup, scales = 'free_y', ncol = 4) +
  scale_color_manual(values = c(treatmentColors, timepointTreatmentColors)) +
  genTheme() +
  labs(y = 'Superclass Relative Abundance', x = 'Treatment') +
  theme(axis.text.x = element_text(size = 8, angle = 45, hjust = 1),
        axis.text.y = element_text(size = 14),
        legend.position = 'None')
dev.off()



aromaticityMolecules<- reminWdf%>%
  filter(featureNumber %in% sigBurnReduced)%>%
  group_by(uniqueID, replicate, treatment, loading, timepoint)%>%
  mutate(p2c = P/C,
         n2c = N/C,
         o2c = O/C,
         h2c = H/C,
         propXic = xic/sum(xic),
         NOSC = (-((4*C + H - 3*N - 2*O + 5*P - 2*S)/C)+4),
         NOSC = ifelse(NOSC <= -4 | NOSC >= 4 , NA_real_, NOSC),
         AI = (1 + C - O - S - H/2)/(C - O - S - N - P),
         x = xic*C,
         weight = x/sum(x, na.rm = TRUE),
         gCOX = (60.3) - 28.5*NOSC,
         weightN2c = n2c*propXic,
         weightP2c = p2c*propXic,
         weightO2c = o2c*propXic,
         weightH2c = h2c*propXic,
         weightNOSC = NOSC*weight,
         weightGcox = gCOX*propXic,
         weightAI = AI*weight)%>%
  ungroup()%>%
  filter(n2c < 1,
         !is.infinite(AI))%>%
  select(featureNumber, replicate, treatment, timepoint, loading, ra, AI, NOSC)%>%
  pivot_wider(names_from = 'timepoint', values_from = 'ra')%>%
  mutate(diff = (TF-T0),
         percentDiff = diff/T0,
         loadingGroup = ifelse(loading > 0.075, '≥ 100 mg/L', '≤ 75 mg/L'))%>%
  summarize(diff = mean(diff, na.rm = TRUE),
            serr = sd(diff, na.rm = TRUE)/sqrt(n()),
            AI = mean(AI),
            NOSC = mean(NOSC),
            .by = c(treatment, featureNumber, loadingGroup))

aromaticityMolecules%>%
  ggplot(aes(reorder(featureNumber, diff), diff, color = treatment)) +
  geom_point(size = 3) +
  geom_errorbar(aes(ymin = diff - serr, ymax = diff + serr), width = 0) +
  scale_color_manual(values = treatmentColors) +
  facet_wrap(~loadingGroup)


# #                                              16s Amplicon analysis --------

# 16s - Cleaning -- minimum removal ----------------------------------------------------------------
otuUnclean <- otuRaw%>%
  select(-c(confidence, sequence))%>%
  unite(taxonomy, c('Kingdom', 'Phylum', 'Class', 'Order', 'Family', 'Genus', 'Species', 'Species_exact', 'ID'), sep = ';')%>%
  pivot_longer(2:ncol(.), names_to = 'uniqueID', values_to = 'ra')%>%
  mutate(uniqueID = ifelse(uniqueID == 'Py50R', 'Py50', uniqueID))%>%
  filter(uniqueID %like% 'Py%',
         !uniqueID %like% '%N')%>%
  left_join(asvMetadata, by = 'uniqueID')%>%
  separate(sampleCode, c('experiment', 'treatment', 'loading', 'replicate', 'timepoint'), sep = '_')%>%
  mutate(treatment = case_when(treatment == 'I' ~ 'Inorganic',
                               treatment == 'C' ~ 'Control',
                               treatment == 'B' ~ 'Burned',
                               treatment == 'U' ~ 'Unburned',
                               treatment == 'S' ~ 'Seawater'))%>%
  group_by(taxonomy)%>%
  filter(sum(ra > 0, na.rm = TRUE) >= 3)%>%
  ungroup()

# otuReRunCheck <- otuUnclean%>%
  # filter(uniqueID %like any% c('%37%', '%45%', '%46%', '%47%', '%50%'))

# otuReRunCheck%>%
#   separate(taxonomy, c('Kingdom', 'Phylum', 'Class', 'Order', 'Family', 'Genus', 'Species', 'Species_exact', 'ASV_ID'))%>%
#   group_by(uniqueID, Class, Order)%>%
#   summarize_if(is.numeric, sum)%>%
#   ungroup()%>%
#   ggplot(aes(uniqueID, ra, fill = Class)) +
#   geom_bar(stat = 'identity', position = 'stack')
  
asvWdf <- otuUnclean%>%
  # select(-reads)%>%
  group_by(taxonomy, treatment, loading, replicate, timepoint)%>%
  summarize_if(is.numeric, sum, na.rm = TRUE)%>%
  ungroup()%>%
  mutate(asin = asin(sqrt(ra)))

otuUnclean%>%
  pull(taxonomy)%>%
  unique()%>%
  length()

asvTF <- asvWdf%>%
  filter(timepoint != 'T0',
         treatment != 'Seawater')%>%
  separate(taxonomy, c('Kingdom', 'Phylum', 'Class', 'Order', 'Family', 'Genus', 'Species', 'Species_exact', 'ASV_ID'), 
           remove = FALSE, sep = ';')

# 16s - Visualization -- otu PCoA -------------------------------------------------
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
  scale_color_manual(values = c(treatmentColors, fullGradient)) +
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



# 16s - Visualization -- Class sum relative abundance ---------------------------
microbeClass <- asvTF%>%
  group_by(Order)%>%
  mutate(Order = case_when(max(ra) < 0.05 ~ 'other',
                           is.na(Order) ~ 'other',
                           TRUE ~ Order))%>%
  group_by(Order, treatment, loading, replicate, timepoint)%>%
  summarize_if(is.numeric, sum, na.rm = TRUE)%>%
  ungroup()%>%
  group_by(Order)%>%
  filter(sum(ra) > 0)%>%
  ungroup()%>%
  select(-asin)%>%
  pivot_wider(names_from = 'Order', values_from = 'ra')%>% # doing this so that we can get zero values for when a class doesn't appear in one of the replicates
  pivot_longer(Bacteriovoracales:other, names_to = 'Order', values_to = 'ra')%>%
  mutate(ra = replace_na(ra, 0))%>% # replacing all NA values in ra with 0
  group_by(Order,  treatment, loading, timepoint)%>%
  summarize_if(is.numeric, mean)%>%
  ungroup()

pdf('./darkRemin/plots/16sOrderBarplots.pdf', width = 18, height = 8)
microbeClass%>%
  mutate(treatment = as.factor(treatment),
         treatment = fct_relevel(treatment, 'Control', 'Inorganic'),
         Order = as.factor(Order),
         Order = fct_relevel(Order, 'Bacteriovoracales', 'Enterobacterales', 'Flavobacteriales', 'Rhodobacterales', 'Pseudomonadales'))%>%
  ggplot(aes(loading, ra, fill = Order)) +
  geom_bar(stat = 'identity', position = 'stack') +
  facet_wrap(~treatment, scales = 'free_y', nrow = 1) +
  scale_fill_manual(values = c(rev(wesanderson::wes_palette('Darjeeling1', 5)), 'grey')) +
  genTheme() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 12),
        legend.position = 'None') +
  labs(y = "Relative Abundance", x = bquote(Loading ~(mg ~L^-1)))
dev.off()


# 16s - Stats -- Linear model Class sum relative abundance ------------------ --------
orderStats <- asvTF%>%
  group_by(Order)%>%
  mutate(Order = case_when(max(ra) < 0.05 ~ 'other',
                           is.na(Order) ~ 'other',
                           TRUE ~ Order))%>%
  group_by(Order, treatment, loading, replicate, timepoint)%>%
  summarize_if(is.numeric, sum, na.rm = TRUE)%>%
  ungroup()%>%
  group_by(Order)%>%
  filter(sum(ra) > 0)%>%
  ungroup()%>%
  select(-asin)%>%
  # filter(Order == 'Flavobacteriales',
  filter(timepoint == 'TF')%>%
         # loading < 0.4)%>%
  mutate(treatment = as.factor(treatment),
         treatment = fct_relevel(treatment, 'Control', 'Inorganic', 'Unburned'))

orderStats%>%
  ggplot(aes(treatment, ra, fill = treatment)) +
  geom_violin() +
  geom_point(size = 6) +
  facet_wrap(~Order, scale = 'free_y') +
  scale_fill_manual(values = treatmentColors) +
  genTheme()
  

orderStats%>%
  mutate(asin = asin(sqrt(ra)),
         logLoading = log10(as.numeric(as.character(loading))*1000))%>%
  group_by(Order)%>%
  nest()%>%
  mutate(data = map(data, ~ lmer(asin ~ treatment + (1|loading), data = .x)%>%
                      car::Anova()))%>%
  unnest(data)%>%
  mutate(fdr = p.adjust(`Pr(>Chisq)`, method = 'BH'))
  

orderEmmeans <- orderStats%>%
  filter(Order != 'Flavobacteriales')%>%
  mutate(asin = asin(sqrt(ra)),
         logLoading = log10(as.numeric(as.character(loading))*1000))%>%
  group_by(Order)%>%
  nest()%>%
  mutate(data = map(data, ~ lmer(asin ~ treatment + (1|loading), data = .x)%>%
                      emmeans(pairwise ~ treatment, adjust = "tukey")%>%
                      summary()%>%
                      as.data.frame(.$contrasts)))%>%
  unnest(data)%>%
  filter(!is.na(p.value))%>%
  mutate(fdr = p.adjust(p.value, method = 'BH'))
  


# 16s -- Visualization -- hierarchical clustering ----------------------------------
#Only want to look at the microbes taht have an abundance > 0.001
microbeEnrichment <- asvTF%>%
  unite(taxa, c(Kingdom, Phylum, Class, Order, Family, Genus, Species, ASV_ID), sep = '; ')%>%
  # unite(taxa, c(Kingdom, Phylum, Class, Order, Family, Genus), sep = ' ')%>%
  group_by(taxa, treatment, loading, replicate)%>%
  summarize_if(is.numeric, sum, na.rm = TRUE)%>%
  ungroup()%>%
  group_by(taxa)%>%
  filter(sum(ra) > 0,
         max(ra) > 0.001)%>%
  mutate(zscore = zscore(ra))%>%
  select(-c(ra, asin))%>%
  unite(sample, c(treatment, loading, replicate), sep = "_")%>%
  pivot_wider(names_from = 'sample', values_from = 'zscore')%>%
  column_to_rownames(var = 'taxa')%>%
  as.matrix()

microbeHCList <- microbeEnrichment%>%
  as.data.frame()%>%
  pivot_longer(1:ncol(.), names_to = 'sample', values_to = 'zscore')%>%
  select(sample)%>%
  unique()%>%
  separate(sample, c('treatment', 'loading', 'replicate'), sep = "_", remove = FALSE)%>%
  column_to_rownames(var = 'sample')%>%
  select(-c(replicate))
  
microbeHCColors <- list(treatment = c('Control' = '#00D1FF', 'Inorganic' = '#562E5B', 'Unburned' = '#B4D699', 'Burned' = '#292F30'),
                        loading = c('0' = "#F5D76D", '0.01' =  "#DEBE5D", '0.05' = "#C7A54F", '0.075' =  "#B08C40",
                                    '0.1' = "#997331", '0.2' = "#825A22", '0.4' = "#6B4113", '0.5' = "#542804"))



ht <- Heatmap(
  microbeEnrichment,
  col = colorRampPalette(RColorBrewer::brewer.pal(9, "Greys"))(100),
  cluster_columns = FALSE,
  clustering_method_rows = "ward.D2",
  # clustering_method_columns = "ward.D2",
  top_annotation = HeatmapAnnotation(df = microbeHCList, col = microbeHCColors),
  row_names_gp = grid::gpar(fontsize = 12),
  column_names_rot = 45,
  row_names_max_width = unit(25, "cm")
)

pdf('./darkRemin/plots/16sSpeciesHierarchicalClustering.pdf', width = 25, height = 25)
ComplexHeatmap::draw(ht,
     heatmap_legend_side = "left",
     annotation_legend_side = "left")
dev.off()


# 16S -- Visualization -- relative abundance plots ------------------------
clusteredMicrobesOrder <- read_csv('~/Documents/GitHub/pyroRemins/data/darkRemin/analysis/clusteredMicrobes.csv')
# clusteredMicrobesOrder <- read_csv('~/Documents/GitHub/pyroRemins/data/darkRemin/analysis/panelB_OTU_groups.csv')

clusteredMicrobesShortenedList <- clusteredMicrobesOrder%>%
  separate(taxonomy, c('Kingdom', 'Phylyum', 'Class', 'Order', 'Family', 'Genus', 'Species', 'TaxaID'), sep = '; ')%>%
  unite(taxa, c(Class, Order, Family, Genus, Species), sep = ' ')

clusteredMicrobesJoin <- clusteredMicrobesOrder%>%
  select(row_order, enrichment, loading_group, taxonomy)%>%
  separate(taxonomy, c('Kingdom', 'Phylum', 'Class', 'Order', 'Family', 'Genus', 'Species', 'ASV_ID'), sep = ';')%>%
  unite(taxa, c(Kingdom, Phylum, Class, Order, Family, Genus, Species, ASV_ID), sep = '; ')
  # unite(taxa, c(taxonomy, asv_hash), sep = '; ')


clusteredMicrobes <- clusteredMicrobesJoin%>%
  pull(taxa)

otuRa <- asvTF%>%
  unite(taxa, c(Kingdom, Phylum, Class, Order, Family, Genus, Species, ASV_ID), sep = '; ')%>%
  group_by(taxa, treatment, loading, replicate)%>%
  summarize_if(is.numeric, sum, na.rm = TRUE)%>%
  ungroup()%>%
  group_by(taxa)%>%
  filter(sum(ra) > 0,
         max(ra) > 0.001,
         taxa %in% clusteredMicrobes,
         treatment != 'Control')%>%
  mutate(loadingMg = as.numeric(as.character(loading))*1000,
         treatment = as.factor(treatment),
         treament = fct_relevel(treatment, 'Burned'),
         loadingLog = log10(loadingMg + 1))%>%
  left_join(clusteredMicrobesJoin, by = 'taxa')%>%
  group_by(enrichment, loading_group, treatment, replicate, loadingMg)%>%
  summarize(ra = sum(ra, na.rm = TRUE))

pdf('./darkRemin/plots/16sSumRaEnrichmentGroups.pdf', width = 8, height = 30)
otuRa%>%
  mutate(loading_group = as.factor(loading_group),
         loading_group = fct_relevel(loading_group, '10', '50-100', '>=200', '>=400'))%>%
  # filter(loading_group == '>=200', enrichment == 'Burned')%>%
  ggplot(aes(loadingMg, ra, color = treatment)) +
  geom_point(size = 5) +
  stat_summary(aes(group = treatment), fun = mean, geom = "line", linewidth = 3) +
  scale_color_manual(values = gamColors) +
  facet_wrap(~ enrichment + loading_group, scales = 'free_y',
             ncol = 1) +
  # facet_wrap(~ taxa, scales = 'free_y') +
  scale_x_log10(breaks = c(10, 50, 75, 100, 200, 400, 500)) +
  genTheme()
dev.off()



# 16s -- Stats -- GAM -----------------------------------------------------
otuGAMS <- asvTF%>%
  unite(taxa, c(Kingdom, Phylum, Class, Order, Family, Genus, Species, ASV_ID), sep = '; ')%>%
  group_by(taxa, treatment, loading, replicate)%>%
  summarize_if(is.numeric, sum, na.rm = TRUE)%>%
  ungroup()%>%
  group_by(taxa)%>%
  filter(sum(ra) > 0,
         max(ra) > 0.001,
         taxa %in% clusteredMicrobes,
         treatment != 'Control')%>%
  mutate(loadingMg = as.numeric(as.character(loading))*1000,
         treatment = as.factor(treatment),
         treament = fct_relevel(treatment, 'Burned'),
         loadingLog = log10(loadingMg + 1))%>%
  group_by(taxa)%>%
  nest()%>%
  mutate(data = map(data, ~ gam(ra ~ s(loadingLog, by = treatment, k = 7) + treatment,
                                data = .x, method = "REML")),
         summary = map(data, ~summary(.x)),
         diff = map(data, ~difference_smooths(.x, smooth = "s(loadingLog)", group_means = TRUE)),
         plotDiff = map(diff, ~.x%>%
                          filter(.level_1 != 'Inorganic')%>%
                          mutate(loading = 10^loadingLog-1)%>%
                          ggplot(aes(loading, .diff, color = .level_2, fill = .level_2)) +
                          geom_hline(yintercept = 0, size = 2, linetype = 'dashed') +
                          geom_line(size = 3) +  
                          geom_ribbon(aes(ymin = .lower_ci, ymax = .upper_ci),alpha = 0.2, color = NA) +
                          scale_color_manual(values = diffColors) +
                          scale_fill_manual(values = diffColors) +
                          genTheme() +
                          scale_x_log10(breaks = c(10, 50, 75, 100, 200, 400, 500)) +
                          labs(x = bquote(Loading ~(mg ~L^-1)), y = 'Relative Abundance' ) +
                          theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 25),
                                legend.position = 'None')))%>%
  left_join(clusteredMicrobesJoin, by = 'taxa')%>%
  arrange(row_order)%>%
  separate(taxa, c('Kingdom', 'Phylyum', 'Class', 'Order', 'Family', 'Genus', 'Species', 'TaxaID'), sep = '; ')%>%
  mutate(Species = case_when(is.na(Species) & !is.na(Genus) ~ 'sp.',
                            TRUE ~ Species))%>%
  unite(taxa, c(Class, Order, Family, Genus, Species), sep = ' ', remove = FALSE)%>%
  unite(group, c(enrichment, loading_group), sep = '  ')
  # unite(label, c(group, taxa), sep = '/n')
         

titleColors <- otuGAMS%>%
  select(Class)%>%
  mutate(color = case_when(Class == 'Alphaproteobacteria' ~ '#5BBCD6',
                           Class == 'Gammaproteobacteria' ~ '#00A08A',
                           Class == 'Bacteroidia' ~ '#F98401',
                           Class == 'Bdellovibrionia' ~ '#F2AD00',
                           TRUE ~ '#FF0000'))%>%
  pull(color)
         
tittledPlots <- pmap(list(otuGAMS$plotDiff, otuGAMS$group, otuGAMS$taxa, titleColors), 
                     function(plot, topLabel, label, color) {
                       plot +
                         ggtitle(paste0(topLabel, "\n", str_wrap(label, width = 33))) +
                         theme(axis.text.x = element_text(size = 30),
                               axis.text.y = element_text(size = 30),
                               plot.title = element_text(size = 35, color = color),
                               axis.title = element_blank())
                     })

p1 <- patchwork::wrap_plots(tittledPlots[1:20], ncol = 5)
p2 <- patchwork::wrap_plots(tittledPlots[21:40], ncol = 5)
p3 <- patchwork::wrap_plots(tittledPlots[41:60], ncol = 5)
p4 <- patchwork::wrap_plots(tittledPlots[61:68], ncol = 5)

png('~/Documents/GitHub/pyroRemins/data/darkRemin/plots/otuGAMDiffsPart1.png', width = 45, height = 45, units = 'in', res = 150)
print(p1)
dev.off()

png('~/Documents/GitHub/pyroRemins/data/darkRemin/plots/otuGAMDiffsPart2.png', width = 45, height = 45, units = 'in', res = 150)
print(p2)
dev.off()

png('~/Documents/GitHub/pyroRemins/data/darkRemin/plots/otuGAMDiffsPart3.png', width = 45, height = 45, units = 'in', res = 150)
print(p3)
dev.off()

png('~/Documents/GitHub/pyroRemins/data/darkRemin/plots/otuGAMDiffsPart4.png', width = 45, height = 34, units = 'in', res = 150)
print(p4)
dev.off()
