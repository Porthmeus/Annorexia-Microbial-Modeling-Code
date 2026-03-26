library(tidyverse)

# Import annotation results from Kraken2 and GTDBTk.
# For Kraken2, the results were combined into a singlw file for convenience.
kraken_res <- read.csv("./combined_kraken_reports.csv")

gtdbtk_res = read_tsv("./gtdbtk.bac120.summary.tsv")
gtdbtk_res <- gtdbtk_res %>% rename(bin = user_genome)

# Joint between Kraken2 and GTDBTk results
kraken_gtdbtk_res <- kraken_res %>% 
  left_join(gtdbtk_res, by = "bin") %>% 
  separate(
    classification,
    into = c("domain", "phylum", "class", "order", "family", "genus", "species"),
    sep = ";"
  )

# Selecting representative species for bins
annotation_table <- kraken_gtdbtk_res %>%
  filter(taxonomy_lvl == "S") %>%
  group_by(bin) %>%
  # Select the highest percentage matching
  slice_max(percentage, n = 1, with_ties = FALSE) %>%  
  mutate(percentage = as.numeric(percentage)) %>% 
  select(name, genus, species, percentage, bin) %>% 
  rename(
    Kraken_species = name,
    GTDBtk_species = species,
    GTDBtk_genus = genus
  ) %>% 
  mutate(
    GTDBtk_genus = sub("^g__", "", GTDBtk_genus),
    GTDBtk_species = if_else(GTDBtk_species == "s__", GTDBtk_genus, GTDBtk_species)
  ) %>% 
  # Decide whether to use Kraken or GTDBTk annotation
  mutate(
    GTDBtk_species = sub("^s__", "", GTDBtk_species),
    source  = if_else(is.na(GTDBtk_species),"Kraken2", if_else(percentage > 30, "Kraken2", "GTDBtk")),
    species = if_else(is.na(GTDBtk_species),Kraken_species, if_else(percentage > 30, Kraken_species, GTDBtk_species))
  ) 

write.csv(x = annotation_table, 
          file = "./21012026_bin_annotation_table_Kraken&GTDKtk.csv")