library("tidyverse")

# Import quantification results from Salmon.
# From every samples, the quantity results were combined into a single file for convenience.
map.sample <- read_tsv("./combined_quant.tsv")

# Reformatting data 
df_cleaned <- map.sample %>%
  mutate(bin_name = str_remove(Name, "_\\d+$")) %>% 
  # Basically combine values from different configs of a bin together.
  group_by(Sample_ID, bin_name) %>% 
  mutate(sum_TPM = sum(TPM),
         sum_NumReads = sum(NumReads)) %>% 
  select(Sample_ID, bin_name, sum_TPM, sum_NumReads) %>% 
  unique() %>% ungroup() %>% 
  group_by(Sample_ID) %>% 
  # Calculate relative abundance.
  mutate(RA = sum_NumReads/sum(sum_NumReads)) %>% ungroup()

# Import metadata
metadata <- read.csv("./rosetta_stone_w_clinical.csv")
metadata <- metadata %>% 
  mutate(file_name = str_remove(file_name, "_PlusPFP_bracken"))

filename <- metadata %>% select(file_name, external_name) %>% rename("Sample_ID" = file_name)

# Link metadata to the abundance.
# Remove low abundance bins.
abun_01 <- df_cleaned %>% 
  mutate(Sample_ID = str_remove(Sample_ID, "_R1$")) %>% 
  left_join(., filename, by ="Sample_ID") %>% 
  select(bin_name, external_name, RA) %>% 
  filter(RA>0.001)

write.csv(x = abun_01, file = "./22072025_abundance_sample_mag_01cutoff.csv", row.names = FALSE)