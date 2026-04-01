#Loading in packages
library(tidyverse)

# Loading in Sean Swift's analysis code which is based off Quinlan/Nelson's Matlab processing code
source("~/Documents/GitHub/pyroRemins/code/aqualog/process_aqualog_functions.R")
source("~/Documents/GitHub/pyroRemins/code/aqualog/eem_plot_functions.R")

#read in metadata
fdomMeta <- read_csv('~/Documents/GitHub/pyroRemins/data/lightRemin/raw/fDOMmetadata.csv')

# process runs
run1 = process_aqualog(data_directory = "run1",
                       run_name = "run1",
                       sample_key_file = "SampleDataSheet - Run1.tsv")

run2 = process_aqualog(data_directory = "run2",
                       run_name = "run2",
                       sample_key_file = "SampleDataSheet - Run2.tsv",
                       org_file = "run2_sample_sheet.csv")

# plot an EEM from each run
plot_eem(run1$EEMs[[12]], rows_as_names = T, 
         sample_name = names(run1$EEMs)[12])

plot_eem(run2$EEMs[[5]], rows_as_names = T, 
         sample_name = names(run2$EEMs)[5])


# combining the two runs into a single one
sdm1 <- read_csv('run1/processed_data/run1_fDOM_indices_out.csv')

sdm2 <- read_csv('run2/processed_data/run2_fDOM_indices_out.csv')

sdmCombined <- sdm1%>%
  bind_rows(sdm2)%>%
  left_join(fdomMeta, by = 'UniqueID')%>%
  select(UniqueID, treatment, loading, replicate, timepoint, everything())%>%
  filter(!UniqueID %in% c('GLUE1', 'GLUE2'))

write_csv(sdmCombined, '~/Documents/GitHub/pyroRemins/data/lightRemin/raw/fDOMwdf.csv')
