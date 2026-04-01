# Loading -- Libraries ----------------------------------------------------
# Data management packages
library(tidyverse)
library(data.table)
library(DescTools)
library(scales)
library(readxl)

# bray-curtis and PCOA
library(vegan)
library(ape)

#Stats packages
library(lme4)
library(emmeans)

select <- dplyr::select
tidy <- broom::tidy

# Set -- working directory ------------------------------------------------
setwd("~/Documents/GitHub/pyroRemins/data")


# Loading -- Dataframes ---------------------------------------------------
# FCM data
fcmMetadata <- read_csv('./darkRemin/raw/FCM/FCMSampleList.csv')%>%
  select(-c(FullCode, `Code...3`, Experiment))%>%
  rename(Code = `Code...2`)%>%
  mutate(Code = gsub('R', '', Code),
         exp = 'R')%>%
  unite(Code, c(exp, Code), sep = '')

fcmDate <- fcmMetadata%>%
  select(Timepoint, Date)%>%
  unique()%>%
  mutate(hour = case_when(Timepoint == 'T0' ~ 0,
                          Timepoint == 'T1' ~7,
                          Timepoint == 'T2' ~14,
                          Timepoint == 'T3' ~20,
                          Timepoint == 'T4' ~24,
                          Timepoint == 'T5' ~28,
                          Timepoint == 'T6' ~32,
                          Timepoint == 'T7' ~40,
                          Timepoint == 'TF' ~46))%>%
  rename(timepoint = Timepoint)

# fcmMainMetadata <- fcmMetadata%>%
#   select(-c(Timepoint, Date))%>%
#   unique()

fcmRaw <- read_csv('./darkRemin/raw/FCM/CleanT0_4_F.csv')%>%
  select(treatment, loading, replicate, timepoint, `HetBact_Events/uL`)%>%
  left_join(fcmDate, by = 'timepoint')%>%
  mutate(bad = ifelse(treatment == 'B' & loading == 0.4, 'bad', 'good'))%>%
    filter(bad != 'bad')%>%
    select(-bad)
  

# fcmRaw <- read_xlsx('./darkRemin/raw/FCM/DRP_fcm_data.xlsx')%>%
#   separate(Sample, c('experiment', 'number', 'experiment2', 'treatment', 'loading', 'replicate', 'timepoint'), sep = '_')%>%
#   unite(Code, c('experiment', 'number'), sep = '')%>%
#   select(-c(experiment2:timepoint))%>%
#   mutate(Code = gsub('DRP', '', Code),
#          Code = gsub('R', '', Code),
#          exp = 'R')%>%
#   unite(Code, c(exp, Code), sep = '')%>%
#   left_join(fcmMainMetadata, by = 'Code')%>%
#   left_join(fcmDate, by = 'Timepoint')%>%
#   # mutate(bad = ifelse(Treatment == 'B' & Concentration == 0.4, 'bad', 'good'))%>%
#   # filter(`Tube Name` != '02-Well-G3',
#   #        bad != 'bad')%>%
#   # select(-bad)%>%
#   select(Code, Treatment, Concentration, Replicate, Timepoint, Date, hour, everything())


# Metabolomics Data
msQuantRaw <- read_csv('./darkRemin/raw/Metabolomics/pyroDOM_gnps_quant.csv')%>%
  select(-c(`row m/z`:`neutral M mass`, 238))%>%
  rename(featureNumber = 1)%>%
  pivot_longer(2:ncol(.), names_to = 'fileName', values_to = 'xic')

msMetadata <- read_csv('./darkRemin/raw/Metabolomics/msMetadata.csv')%>%
  select(-c(5:ncol(.)))

# Set -- seed -------------------------------------------------------------

set.seed(112485910)


# Set -- color lists ------------------------------------------------------
controlColor <- c('#00D1FF')
burnedGradient <- c('#37ACBB', '#3E939E', '#3F747B', '#36484B', '#292F30', '#000000') #removing 0.4 treatment
# burnedGradient <- c('#37ACBB', '#3E939E', '#3F747B', '#36484B', '#292F30', '#1E2122', '#000000')
unburnedGradient <- c('#37BBAC', '#52968E', '#538574', '#4F7556', '#47704A', '#385A3B', '#243C26')
inorganicGradient <- c('#756CB7', '#624F7E', '#6F4F7E', '#794F7E', '#562E5B', '#421A47', '#360D3C')

fullGradient <- c(burnedGradient, controlColor, inorganicGradient, unburnedGradient)

treatmentColors <- c('#00D1FF', '#562E5B', '#47704A', '#292F30')

# FCM -- Visualizations - growth curves ---------------------------------------------------
fcmClean <- fcmRaw%>%
  # rename(loading = Concentration,
  #        treatment = Treatment,
  #        replicate = Replicate, 
  #        timepoint = Timepoint,
  #        date = Date)%>%
  # select(treatment:hour, `HetBact_Events/uL`)%>%
  mutate(logCells = log10(`HetBact_Events/uL`),
         loading = as.factor(loading),
         treatment = case_when(treatment == 'B' ~ 'Burned',
                               treatment == 'C' ~ 'Control',
                               treatment == 'I' ~ 'Inorganic',
                               treatment == 'U' ~ 'Unburned'),
         treatment = as.factor(treatment),
         treatment = fct_relevel(treatment, 'Control', 'Inorganic', 'Unburned', 'Burned'))%>%
  unite(color, c(treatment, loading), sep = '_', remove = FALSE)


pdf('./darkRemin/plots/fcm.pdf', width = 15, height = 10)
fcmClean%>%
  ggplot(aes(timepoint, `HetBact_Events/uL`, color = color, fill = color)) +
  stat_summary(
    aes(group = loading), fun.data = mean_se, geom = "ribbon", alpha = 0.2, color = NA) +
  geom_point(stat = 'identity', size = 5) +
  facet_wrap(~treatment, nrow = 1) +
  scale_color_manual(values = fullGradient) +
  scale_fill_manual(values = fullGradient) +
  stat_summary(aes(group = loading), fun = mean, geom = "line", linewidth = 3) +
  genTheme() +
  labs(x = 'Timepoint', y = bquote(atop(Heterotrophic ~Bacterial ~Cells, 
                                        ~(Log[10] ~Cells ~µL^-1))),
       color =  bquote(Loading ~(g ~mL^-1))) +
  scale_y_continuous(breaks = c(0, 1000, 5000, 10000, 15000, 20000, 25000)) +
  # scale_y_log10() +
  theme(axis.text.x = element_text(size = 15),
        legend.position = 'None')
dev.off()


# FCM -- Visualization - specific growth rate ----------------------------
sgrDf <- fcmClean%>%
  # filter(timepoint %in% c('T0', 'T3'))%>%
  select(-c(logCells, Date, hour))%>%
  pivot_wider(names_from = 'timepoint', values_from = 'HetBact_Events/uL')%>%
  mutate(sgr = (log(T3) - log(T0))/(20))

pdf('./darkRemin/plots/specificGrowthRate.pdf', width = 10, height = 6)
sgrDf%>%
  ggplot(aes(loading, sgr, color = treatment)) +
  geom_point(stat = 'identity', size = 5) +
  stat_summary(aes(group = treatment), fun = mean, geom = "line", linewidth = 3) +
  scale_color_manual(values = treatmentColors) +
  genTheme() +
  labs(x = bquote(Loading ~(g ~mL^-1)), y = 'Specific Growth Rate' ) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 25))
dev.off()  


# MS -- Cleaning - merge metadata -----------------------------------------
msClean <- msQuantRaw%>%
  mutate(fileName = gsub(' Peak area', '', fileName))%>%
  left_join(msMetadata, by = 'fileName')









