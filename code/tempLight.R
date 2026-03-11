
# Loading -- Libraries --------------------------------------


library(tidyverse)
library(broom)

library(RColorBrewer)

select <- dplyr::select


# Loading -- Dataframes ---------------------------------------------------
tempRaw <- read_csv('~/Documents/GitHub/pyroRemins/data/lightRemin/raw/controller23 SP and PV Time Series-data-as-joinbyfield-2026-03-06 14_11_47.csv')

parRaw <- read_csv('~/Documents/GitHub/pyroRemins/data/lightRemin/raw/Photosynthetic Active Radiation IN AIR (AIR-PAR)-data-as-joinbyfield-2026-03-06 14_12_03.csv')


# Writing functions ------------------------------------------------------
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


# Visualization -- temp ---------------------------------------------------
pdf('~/Documents/GitHub/pyroRemins/data/lightRemin/plots/temperature.pdf', width = 12, height = 12)
tempRaw%>%
  mutate(temp = as.numeric(gsub(' °C', '', PV)))%>%
  ggplot(aes(Time, temp)) +
  geom_line() +
  genTheme() +
  labs(x = 'Time', y = 'Temperature (˚C)')
dev.off()


# Visualization -- PAR ----------------------------------------------------
pdf('~/Documents/GitHub/pyroRemins/data/lightRemin/plots/PAR.pdf', width = 12, height = 12)
parRaw%>%
  mutate(par = as.numeric(gsub(' PAR', '', PAR)),
         par = par*1.25 + 1)%>%
  ggplot(aes(Time, par)) +
  geom_line() +
  genTheme() +
  scale_y_log10() +
  labs(x = 'Time', y = 'Photosynthetically available radiation (PAR)')
dev.off()
