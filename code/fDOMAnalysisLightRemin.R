# Load libraries ----------------------------------------------------------
library(tidyverse)
library(broom)
library(RColorBrewer)
library(vegan)
library(ape)

select <- dplyr::select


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


# Load in data ------------------------------------------------------------
fdomRaw <- read_csv('~/Documents/GitHub/pyroRemins/data/lightRemin/raw/fDOMwdf.csv')


# Cleaning -- making the data long format and tidy ------------------------
fdomClean <- fdomRaw%>%
  select(treatment:Fpeak)%>%
  pivot_longer(CobleA:Fpeak, names_to = 'index', values_to = 'fluorescence')%>%
  unite(color, c(treatment, loading), sep = '_', remove = FALSE)%>%
  mutate(log10 = log10(fluorescence + 1),
         color = as.factor(color),
         color = fct_relevel(color, 'C_0'))
  


# Colors  -----------------------------------------------------------------
allColors <- c('#00D1FF', '#3F747B', '#2F3A3B', '#1E2122', '#756CB7', '#794F7E', '#763F7E')

threeColors <- c('#00D1FF', '#2F3A3B', '#794F7E')

# setSeed -----------------------------------------------------------------
set.seed(1740034)



# Statistics -- anova -----------------------------------------------------
fdomStats <- fdomClean%>%
  group_by(index)%>%
  nest()%>%
  mutate(data = map(data, ~aov(log10 ~ treatment*loading*timepoint, data = .x)%>%
                       tidy()))



# Visualizatin -- PCoA --------------------------------------------------------------------
clusterDf <- fdomClean%>%
  select(-fluorescence)%>%
  pivot_wider(names_from = 'index', values_from = 'log10')%>%
  select(-c(color))%>%
  unite(sample, c(treatment, loading, replicate, timepoint), sep = '_')%>%
  column_to_rownames(var = 'sample')

pcoaDf <- clusterDf %>%
  vegdist(method = 'euclidian')%>%
  pcoa()

pcoaDf$vectors%>%
  as.data.frame()%>%
  rownames_to_column(var = "sample")%>%
  separate(sample, c('treatment', 'loading', 'replicate', 'timepoint'), sep = '_')%>%
  unite(color, c(treatment, loading), sep = '_', remove = FALSE)%>%
  mutate(color = as.factor(color),
         color = fct_relevel(color, 'C_0'))%>%
  ggplot(., aes(x = Axis.1, y = Axis.2, color = color)) +
  geom_point(size = 10) +
  geom_text(aes(label = timepoint), color = 'white') +
  scale_color_manual(values = allColors) +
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
  xlab(str_c("Axis 1", " (", round(pcoaDf$values$Relative_eig[1], digits = 4)*100, "%)", sep = "")) +
  ylab(str_c("Axis 2", " (", round(pcoaDf$values$Relative_eig[2], digits = 4)*100, "%)", sep = ""))


# Hierarchical clustering -------------------------------------------------
hClusterDf <- fdomClean%>%
  select(-fluorescence)%>%
  filter(loading %in% c(0, 0.05))%>%
  group_by(index)%>%
  mutate(log10 = zscore(log10))%>%
  ungroup()%>%
  pivot_wider(names_from = 'index', values_from = 'log10')%>%
  select(-c(color))%>%
  unite(sample, c(treatment, loading, replicate, timepoint), sep = '_')%>%
  column_to_rownames(var = 'sample')


hClusterDf%>%
  pheatmap::pheatmap()

# Visualizations -- decreases with time----------------------------------------------------
facetOrder <- fdomClean%>%
  select(index, loading)%>%
  unique()%>%
  mutate(index = case_when(index == 'CobleA' ~ 'Ultra Violet Humic-like',
                           index == 'CobleC' ~ 'Visible Humic-like',
                           index == 'CobleM' ~ 'Marine Humic-like',
                           index == 'CobleB' ~ 'Tyrosine-like',
                           index == 'CobleT' ~ 'Tryptophan-like',
                           index == 'Fpeak' ~ 'Phenylalanine-like'),
         index = as.factor(index),
         index = fct_relevel(index, 'Ultra Violet Humic-like',
                            'Visible Humic-like',
                            'Marine Humic-like',
                            'Tryptophan-like',
                            'Tyrosine-like'))%>%
  arrange(index)%>%
  unite(facet, c(index, loading), sep = '_')%>%
  pull(facet)


pdf('~/Documents/GitHub/pyroRemins/data/lightRemin/plots/fdomDrawdown.pdf', width = 15, height = 25)
fdomClean%>%
  group_by(treatment, timepoint, color, loading, index)%>%
  mutate(n = 1,
         n = sum(n),
         serr = sd(log10)/sqrt(n))%>%
  summarize_if(is.numeric, mean)%>%
  ungroup()%>%
  mutate(index = case_when(index == 'CobleA' ~ 'Ultra Violet Humic-like',
                           index == 'CobleC' ~ 'Visible Humic-like',
                           index == 'CobleM' ~ 'Marine Humic-like',
                           index == 'CobleB' ~ 'Tyrosine-like',
                           index == 'CobleT' ~ 'Tryptophan-like',
                           index == 'Fpeak' ~ 'Phenylalanine-like'))%>%
  # filter(loading %in% c(0, 0.05))%>%
  unite(facet, c(index, loading), sep = '_', remove = FALSE)%>%
  mutate(facet = as.factor(facet),
         facet = fct_relevel(facet, facetOrder))%>%
  ggplot(aes(timepoint, log10, color = color)) +
  geom_point(stat = 'identity', size = 6) +
  geom_line(aes(group = color), size = 4, alpha = 0.8) +
  geom_errorbar(aes(ymin = log10-serr, ymax = log10 + serr), size = 3) +
  scale_color_manual(values = allColors) +
  facet_wrap(~facet, ncol = 4) +
  labs(y = bquote(Fluorescence ~(Log[10] ~Raman ~Units)), x = 'Timepoint') +
  genTheme()
dev.off()



