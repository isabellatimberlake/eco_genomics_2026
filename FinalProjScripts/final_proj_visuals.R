'''
Script for visualizing the relative abundance data from HumanN
'''
library(dplyr)
library(tidyr)
library(stringr)
library(forcats)
library(ggplot2)
library(readr)

setwd("/users/i/t/itimberl/eco_genomics_projects/eco_genomics_2026/FinalProj/mydata/Output/joint_files")
OUTDIR="/users/i/t/itimberl/eco_genomics_projects/eco_genomics_2026/FinalProj/plots"

#### Top Gene Families ####

# 1. Load the merged HUMAnN table
gf_raw <- read.delim("/users/i/t/itimberl/eco_genomics_projects/eco_genomics_2026/FinalProj/mydata/Output/joint_files/combined_samples_unnorm.tsv", check.names = FALSE)
colnames(gf_raw)[1] <- "Feature"

gf_unmapped <- gf_raw |> filter(Feature == "UNMAPPED")|>
  pivot_longer(-Feature, names_to = "Sample", values_to = "Unmapped") |>
  mutate(Sample = str_remove(Sample, "_Abundance-RPKs$"))

library(janitor)
rawwtots <- gf_raw %>%
     adorn_totals("row")
gf_unmapped <- rawwtots|> filter(Feature %in% c("UNMAPPED", "Total"))|>
  pivot_longer(-Feature, names_to = "Sample", values_to = "Reads") |>
  mutate(Sample = str_remove(Sample, "_Abundance-RPKs$"))#|>
 # mutate("Mapped" = Total)

ggplot(gf_unmapped, aes(x = Sample, y = Reads, fill = Feature)) +
  geom_col(position = "dodge") +
  scale_fill_manual(values = c("Total" = "darkgreen", "UNMAPPED" = "grey60")) +
  labs(x = "Sample", y = "Abundance",
       title = "Total vs Unmapped Reads per Sample") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))


#only unmapped
ggplot(gf_unmapped, aes(x = Sample, y = Unmapped)) +
  geom_col(fill="darkgreen") +
  labs(x = "Sample", y = "UNMAPPED abundance",
       title = "Unmapped Reads per Sample") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))




gf_raw2 <- read.delim("/users/i/t/itimberl/eco_genomics_projects/eco_genomics_2026/FinalProj/mydata/Output/joint_files/combined_samples_GO.tsv", check.names = FALSE)
colnames(gf_raw2)[1] <- "Feature"
# Remove UNMAPPED/UNGROUPED and species-stratified rows (containing "|")
gf_raw2 <- dplyr::filter(
  gf_raw2,
  !Feature %in% c("UNMAPPED", "UNGROUPED") & !str_detect(Feature, "\\|")
)
# 2. Identify the top 10 gene families by total abundance across all samples
top10_names <- gf_raw2 %>%
  mutate(Total_Abundance = rowSums(across(where(is.numeric)), na.rm = TRUE)) %>%
  slice_max(order_by = Total_Abundance, n = 10) %>%
  pull(Feature)

# 3. Reshape to long format and plot stacked bar chart by sample
gf_raw2 %>%
  dplyr::filter(Feature %in% top10_names) %>%
  pivot_longer(
    cols = -Feature,
    names_to = "Sample",
    values_to = "Abundance"
  ) %>%
  # Clean up long sample column names if needed
  mutate(Sample = str_remove(Sample, "_Abundance.*|_RPKs.*")) %>%
  ggplot(aes(x = Abundance, y = fct_reorder(Feature, Abundance, .fun = sum), fill = Sample)) +
  geom_col() +
  scale_fill_brewer(palette = "Set2") +
  labs(
    title = "Top 10 HUMAnN Gene Families Across Samples",
    x = "Abundance (RPK / CPM)",
    y = "Gene Family",
    fill = "Sample"
  ) +
  theme_minimal() +
  theme(
    axis.text.y = element_text(size = 9),
    panel.grid.major.y = element_blank()
  )
#### GO Plots #### 

go_name <- read.delim("go_named.tsv", check.names = FALSE)

# Rename the first column to 'Feature' regardless of what HUMAnN named it
colnames(go_name)[1] <- "Feature"

go_combined <- go_name %>%
  # 1. Reshape to long format
  pivot_longer(
    cols = -Feature,
    names_to = "Raw_Sample",
    values_to = "Abundance"
  ) %>%
  # 2. Strip forward/reverse read suffixes AND HUMAnN suffixes to get the base sample ID
  mutate(
    Sample = Raw_Sample %>%
      str_remove("_Abundance.*|_genefamilies.*") %>%
      # Removes _R1, _R2, _1, _2, .R1, .R2 at the end of the sample name
      str_remove("([._]R?[12])$")
  ) %>%
  # 3. Group by Feature and the clean Sample ID, then sum R1 + R2 abundances
  group_by(Feature, Sample) %>%
  summarise(Abundance = sum(Abundance, na.rm = TRUE), .groups = "drop")

# 2. Clean and reshape to long format
go_long <- go_name %>%
  # Remove UNMAPPED, UNGROUPED, and species-stratified rows (which contain '|')
  dplyr::filter(
    !str_detect(Feature, "^UNMAPPED|^UNGROUPED"),
    !str_detect(Feature, "\\|")
  ) %>%
  # Pivot all sample columns into 'Sample' and 'Abundance'
  pivot_longer(
    cols = -Feature,
    names_to = "Sample",
    values_to = "Abundance"
  ) %>%
  # Clean up sample names (removes common HUMAnN suffixes like _Abundance-RPKs)
  mutate(Sample = str_remove(Sample, "_Abundance.*|_genefamilies.*"))

# 3. Extract the union of the Top 5 GO terms in each sample
top5_terms <- go_long %>%
  group_by(Sample) %>%
  slice_max(order_by = Abundance, n = 5, with_ties = FALSE) %>%
  pull(Feature) %>%
  unique()

# Filter the long dataset to keep those terms across ALL samples for comparison
plot_data <- go_long %>%
  dplyr::filter(Feature %in% top5_terms) %>%
  mutate(
    # Shorten overly long GO descriptions so the y-axis stays readable
    Feature_short = str_trunc(Feature, width = 55),
    # Order GO terms from lowest to highest overall abundance
    Feature_short = fct_reorder(Feature_short, Abundance, .fun = sum)
  )

# 4. Generate the Bubble Plot
ggplot(plot_data, aes(x = Sample, y = Feature_short)) +
  geom_point(aes(size = Abundance, color = Abundance), alpha = 0.85) +
  scale_x_discrete(
    labels = c(
      "D_W1.bacteria" = "W1",
      "D_W2.bacteria" = "W2",
      "D_W3.bacteria" = "W3",
      "D_W4.bacteria" = "W4",
      "D_W5.bacteria" = "W5"
    )
  ) +
  scale_size_continuous(range = c(2, 10), name = "Abundance") +
  scale_color_viridis_c(option = "viridis", name = "Abundance") +
  theme_minimal(base_size = 12) +
  labs(
    title = "Top 10 GO Terms per Sample",
    subtitle = "Community-level totals (excluding UNMAPPED, UNGROUPED, and stratified rows)",
    x = "Sample",
    y = "Gene Ontology (GO) Term"
  ) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
    panel.grid.major = element_line(color = "grey90", linetype = "dashed"),
    plot.title = element_text(face = "bold")
  )


# Filter out unmapped/ungrouped and species-stratified rows
go_clean <- go_combined %>%
  dplyr::filter(
    !str_detect(Feature, "^UNMAPPED|^UNGROUPED"),
    !str_detect(Feature, "\\|")
  )

# Find top 5 GO terms per combined sample
top5_terms <- go_clean %>%
  group_by(Sample) %>%
  slice_max(order_by = Abundance, n = 5, with_ties = FALSE) %>%
  pull(Feature) %>%
  unique()

# Prepare plot data and run your ggplot code from earlier
plot_data <- go_clean %>%
  dplyr::filter(Feature %in% top5_terms) %>%
  mutate(
    Feature_short = str_trunc(Feature, width = 55),
    Feature_short = fct_reorder(Feature_short, Abundance, .fun = sum)
  )
ggsave(paste0(OUTDIR, "10GO.png"), width =8, height =6)

#### Bar plot pathway abundance #### 

# Read your joined HUMAnN pathway abundance table
# Assumes column 1 is "# Pathway" and remaining columns are samples
humann_pathways <- read_tsv("combined_samples_summed_abundance.tsv") %>%
  rename(Pathway = 1)

top5_per_sample <- humann_pathways %>%
  # Remove UNMAPPED, UNINTEGRATED, and species-stratified rows (containing "|")
  dplyr::filter(
    !Pathway %in% c("UNMAPPED", "UNINTEGRATED"),
    !str_detect(Pathway, "\\|")
  ) %>%
  # Convert wide sample columns into long format
  pivot_longer(
    cols = -Pathway,
    names_to = "Sample",
    values_to = "Abundance"
  ) %>%
  # Clean up default HUMAnN column suffixes if present
  mutate(Sample = str_remove(Sample, "_Abundance.*")) %>%
  # Select the top 5 pathways within each sample
  group_by(Sample) %>%
  slice_max(order_by = Abundance, n = 5, with_ties = FALSE) %>%
  ungroup()

ggplot(top5_per_sample, aes(x = Abundance, y = reorder(Pathway, Abundance), fill = Sample)) +
  geom_col(show.legend = FALSE) +
  facet_wrap(~ Sample, scales = "free_y", ncol = 2) +
  labs(
    title = "Top 5 Most Abundant Pathways per Sample",
    x = "Abundance (RPK or Relative Abundance)",
    y = NULL
  ) +
  theme_minimal() +
  theme(
    strip.text = element_text(face = "bold", size = 11),
    axis.text.y = element_text(size = 8)
  )
ggsave(paste0(OUTDIR, "Abundance_bar.png"), width =8, height =6)



'''  
for x in colnames(gene_fams):
  
'''


  # Bubble plot
  ggplot(
    go_top10,
    aes(
      x = minusLogP,
      y = Term
    )
  ) +
  geom_point(
    aes(
      size = Significant,
      color = minusLogP
    )
  ) +
  scale_color_viridis_c() +
  theme_bw(base_size = 14) +
  labs(
    title = "Top GO Terms: OWA vs AM",
    x = expression(-logp),
    y = "GO Term",
    color = expression(-logp),
    size = "Significant\nGenes"
  )



# come back to this later
UNMAPPED <- gene_fams |> filter(GeneFam == "UNMAPPED")
UNMAPPED <- t(UNMAPPED)
UNMAPPED <- UNMAPPED |> row_to_names(row_number = 1)
UNMAPPED <- UNMAPPED |> rename(percentage = 'UNMAPPED')  
rownames(UNMAPPED)
colnames(UNMAPPED)



                   