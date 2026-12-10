##***************************
## Group 9
##
## Enike Grace, Shariq, Luis, Minaal
##
## 2026-12-06
##
##***************************
## Biological Question: Do transposable-element (TE) sequence profiles differ among encapsulated and non-encapsulated Trichinella taxa, and are these differences associated with climatic distribution and evolutionary relationships?

## _ Packages used -------
library(tidyverse)
conflicted::conflicts_prefer(dplyr::filter())
conflicted::conflicts_prefer(dplyr::desc())
library(viridis)
library(Biostrings)
library(ape)
library(fs)

rm(list = ls())
## Loading the data files

### Encapsulated species/genotypes
trich_t2 <- read_csv("data/GCA_001447565.2.csv")
trich_t2

trich_t3 <- read_csv("data/GCA_001447585.1.csv")
trich_t3

trich_t5 <- read_csv("data/GCA_001447425.1.csv")
trich_t5

trich_t6 <- read_csv("data/GCA_001447435.1.csv")
trich_t6

## Non-encapsulated species/genotypes
trich_t4 <- read_csv("data/GCA_001447575.1.csv")
trich_t4

trich_t10 <- read_csv("data/GCA_001447755.1.csv")
trich_t10

trich_t11 <- read_csv("data/GCA_001447665.1.csv")
trich_t11

### Creating a list of the trich species we are working with.

trich_datasets <- list(
  T2 = trich_t2,
  T3 = trich_t3,
  T4 = trich_t4,
  T5 = trich_t5,
  T6 = trich_t6,
  T10 = trich_t10,
  T11 = trich_t11
)

## Exploring the datasets. The addition of the print() function ensures that the results are printed out, rather than having just the output of the last line in the function. 

data_summary <- function(dataset) {
  print(dim(dataset))
  print(summary(dataset))
  print(sort(table(dataset$matching_class), decreasing = TRUE))
}

## The loop allows for iteration through all datasets in the list to generate their summaries, rather than calling data_summary() independently for each of them.

for (i in names(trich_datasets)) {
  print(i)
  data_summary(trich_datasets[[i]]) |> 
    print()
}

# Observation: Simple_repeat and Low_complexity had the highest number of observations in the T1 dataset, indicating an uneven distribution across the different TE classes.


## Grouping trichinella species by matching class.

### Looping through the datasets.

for (i in names(trich_datasets)) {
  print(i)
  trich_datasets[[i]] |> 
    group_by(matching_class) |> 
    count() |> 
    arrange(desc(n)) |> 
    print()
}

## Creating a character vector containing all the non_tes after identification using Copilot. 

non_te <- c("Simple_repeat",
            "Low_complexity", "Satellite",
            "rRNA", "snRNA", "ARTEFACT",
            "Unknown")
non_te

## Using lapply() to iterate over each dataset in trich_datasets and apply the same filtering operation. For each dataset, filter() removes rows whose matching_class belongs to the non_te vector.The filtered datasets are returned as a list and stored in trich_te.

trich_te <- lapply(trich_datasets, function(dataset) {
  dataset |> 
    filter(matching_class %notin% non_te)
})

trich_te 

## Checking the dimensions of the filtered datasets.

lapply(trich_te, dim)

## Inspect the filtered datasets individually using View(), since each species has a different number of observations. This contains TE annotations and their associated nucleotide sequences. 

View(trich_te$T2)
View(trich_te$T3)
View(trich_te$T4)
View(trich_te$T5)
View(trich_te$T6)
View(trich_te$T10)
View(trich_te$T11)


## Combining all filtered TE datasets into one data frame. The .id argument creates a new column called "species", which identifies the original dataset each row came from.

trich_te_combined <- bind_rows(trich_te, .id = "species")

## Viewing the combined data frame

trich_te_combined |> view()

## Grouping the combined dataset by species and matching_class. Counting the number of occurrences of each TE class within each species. Arranging the results in descending order of count.

te_counts <- trich_te_combined |> 
  group_by(species, matching_class) |> 
  count() |> 
  arrange(desc(n))

te_counts |> view()

## Visualizing the distribution and abundance of TE classes across the Trichinella taxa. Each bar represents a taxon, with different colours representing different TE classes.

ggplot(te_counts, aes(x = species, y = n, fill = matching_class)) +
  geom_col() +
  labs(
    title = "TE Composition Across Trichinella Species",
    x = "Species",
    y = "Number of TE Observations",
    fill = "TE Class"
  ) +
  theme_minimal()

## Examining the relationship between sequence divergence and percentage deletions. Sequence divergence values are divided into 5% intervals using cut(). 
## Boxplots display the distribution of percentage deletions within each divergence group. facet_wrap() creates separate panels for each species, allowing comparisons between taxa.

ggplot(trich_te_combined, aes(
  x = cut(perc_div, breaks = seq(0, 40, by = 5)),
  y = perc_del
)) +
  geom_boxplot() +
  facet_wrap(~species) +
  labs(
    title = "TE Percentage Deletions Across Sequence Divergence Groups",
    x = "Percentage Divergence (%)",
    y = "Percentage Deletions (%)"
  ) +
  theme_minimal()

## Creating a data frame containing only non-TE annotations.
## Filtering the combined dataset to retain only non-TE annotations. Counting the number of observations belonging to each non-TE class within each taxon.

non_te_counts <- bind_rows(
  T2 = trich_t2,
  T3 = trich_t3,
  T4 = trich_t4,
  T5 = trich_t5,
  T6 = trich_t6,
  T10 = trich_t10,
  T11 = trich_t11,
  .id = "species"
) |>
  filter(matching_class %in% non_te) |>
  count(species, matching_class, sort = TRUE)

## Viewing the summarized non-TE annotations
non_te_counts |> view()

## Visualizing the distribution and abundance of non-TE annotation classes across the taxa.

ggplot(non_te_counts, aes(x = species, y = n, fill = matching_class)) +
  geom_col() +
  labs(
    title = "Non-TE Composition Across Trichinella Species",
    x = "Species",
    y = "Number of Observations",
    fill = "Non-TE Class"
  ) +
  theme_minimal()


## PCA OF TE SEQUENCE CHARACTERISTICS ******

## Selecting numerical variables that describe the sequence characteristics of the annotated transposable elements. These variables were selected because they capture different aspects
## of the TE alignments:
## sw_score: alignment score
## perc_div: percentage sequence divergence
## perc_del: percentage deletions
## perc_insert: percentage insertions
## qry_width: width of the aligned query sequence.

te_pca_input <- trich_te_combined |>
  select(
    sw_score,
    perc_div,
    perc_del,
    perc_insert,
    qry_width
  )


## Inspecting the selected variables before PCA.
## summary() provides the distribution of each numerical variable,
## while colSums(is.na()) identifies missing values in each column.

summary(te_pca_input)

colSums(is.na(te_pca_input))


## Summarizing numerical TE sequence characteristics for each species.

te_pca_data <- trich_te_combined |>
  group_by(species) |>
  summarise(
    mean_sw_score = mean(sw_score, na.rm = TRUE),
    mean_perc_div = mean(perc_div, na.rm = TRUE),
    mean_perc_del = mean(perc_del, na.rm = TRUE),
    mean_perc_insert = mean(perc_insert, na.rm = TRUE),
    mean_qry_width = mean(qry_width, na.rm = TRUE),
    .groups = "drop"
  )

te_pca_data

## Removing the species identifier before PCA because it is not a numerical vector.

pca_matrix <- te_pca_data |>
  select(-species)

pca_matrix

## Performing PCA after centering and scaling the variables.

te_pca <- prcomp(
  pca_matrix,
  center = TRUE,
  scale. = TRUE
)

te_pca

## Extracting the PCA coordinates for each species.

pca_scores <- as.data.frame(te_pca$x) |>
  mutate(species = te_pca_data$species)

pca_scores

## Visualizing species distribution across the first two principal components.

ggplot(pca_scores, aes(
  x = PC1,
  y = PC2,
  label = species
)) +
  geom_point(size = 3) +
  geom_text(nudge_y = 0.3) +
  labs(
    title = "PCA of TE Sequence Characteristics Across Trichinella Taxa",
    x = "Principal Component 1",
    y = "Principal Component 2"
  ) +
  theme_minimal()

## Comparing PC1 with each of the remaining principal components.The loop generates four scatterplots - PC1 vs PC2, PC1 vs PC3, PC1 vs PC4 and PC1 vs PC5.

## Create a list. 

pc_comparisons <- list(
  c("PC1", "PC2"),
  c("PC1", "PC3"),
  c("PC1", "PC4"),
  c("PC1", "PC5")
)

## Looping

for (comparison in pc_comparisons) {
  
  p <- ggplot(pca_scores, aes(
    x = pca_scores[[comparison[1]]],
    y = pca_scores[[comparison[2]]],
    colour = species,
    label = species
  )) +
    geom_point(size = 3) +
    geom_text(nudge_y = 0.1, show.legend = FALSE) +
    labs(
      title = paste(comparison[1], "vs", comparison[2]),
      x = comparison[1],
      y = comparison[2]
    ) +
    theme_minimal()
  
  print(p)
}

## Calculating the proportion of variance explained by each principal component.

summary(te_pca)

## Examining the loadings to identify which variables contribute
## to each principal component.

te_pca$rotation

## 
trich_datasets <- list(
  T2 = trich_t2,
  T3 = trich_t3,
  T4 = trich_t4,
  T5 = trich_t5,
  T6 = trich_t6,
  T10 = trich_t10,
  T11 = trich_t11
)

## Converting nucleotide sequences in each dataset into DNAStringSet objects.

trich_sequences <- lapply(trich_datasets, function(dataset) {
  DNAStringSet(dataset$nucl_seq)
})

## Checking the number of nucleotide sequences in each taxon.

lapply(trich_sequences, length)

## Identifying repeat IDs found in multiple Trichinella taxa.

repeat_id_comparison <- trich_te_combined |>
  group_by(repeat_id) |>
  summarise(
    number_of_taxa = n_distinct(species),
    .groups = "drop"
  ) |>
  arrange(desc(number_of_taxa))

repeat_id_comparison |> view()

## Checking the number of sequences available for the selected repeat ID (which belongs to the matching class PLE) in each taxon.

trich_te_combined |>
  filter(repeat_id == "DF003447430") |>
  group_by(species) |>
  summarise(
    number_of_sequences = n(),
    .groups = "drop"
  ) |>
  arrange(species)

## Selecting the 44 longest sequences for each taxon. This number was chosen because T6 has the fewest available sequences (44).

df_DF003447430 <- trich_te_combined |>
  filter(repeat_id == "DF003447430") |>
  group_by(species) |>
  arrange(desc(qry_width)) |>
  dplyr::slice(1:44) |>
  as.data.frame()
df_DF003447430

## Investigating the nucleotide sequences.
df_DF003447430 |>
  group_by(species) |>
  summarise(
    total_sequences = n(),
    unique_sequences = n_distinct(nucl_seq)
  )

df_DF003447430 |>
  count(species)

## Identify identical sequences shared across species. This analysis identifies exact nucleotide sequences shared across different Trich. species/genotypes within the selected TE repeat family. This allows us to investigate patterns of sequence sharing across encapsulated and non-encapsulated clades. 

df_DF003447430 |>
  group_by(nucl_seq) |>
  summarise(
    number_of_taxa = n_distinct(species),
    trich = paste(unique(species), collapse = ", "),
    .groups = "drop"
  ) |>
  filter(number_of_taxa > 1)

### Result there are shared nucleotide sequences especially amongst the encapsulated clade. The non-encapsulated was not captured. 

# Extract all available nucleotide sequences belonging to repeat ID DF003447430 (PLE) across the seven Trichinella taxa.

df_DF003447430_full <- trich_te_combined |>
  filter(repeat_id == "DF003447430") |>
  as.data.frame()

# Check the number of sequences available per taxon.

df_DF003447430_full |>
  count(species)

# Determine the number of unique nucleotide sequences
# within the complete dataset for each taxon.

df_DF003447430_full |>
  group_by(species) |>
  summarise(
    total_sequences = n(),
    unique_sequences = n_distinct(nucl_seq),
    .groups = "drop"
  )

# Group identical nucleotide sequences and identify
# how many different taxa contain each sequence.

shared_sequences <- df_DF003447430_full |>
  group_by(nucl_seq) |>
  summarise(
    number_of_taxa = n_distinct(species),
    trich = paste(sort(unique(species)), collapse = ", "),
    total_occurrences = n(),
    .groups = "drop"
  ) 

shared_sequences |> view()

# Retain sequences occurring in more than one taxon.

shared_sequences |>
  filter(number_of_taxa > 1) |>
  arrange(desc(number_of_taxa)) |> view()

## Visualizing the shared sequences between each Trichinella species

shared_sequences |>
  filter(number_of_taxa > 1) |>
  count(trich, name = "sequence_variants") |>
  ggplot(aes(x = reorder(trich, sequence_variants),
             y = sequence_variants)) +
  geom_col() +
  coord_flip() +
  labs(
    title = "Sequence Sharing Between Trichinella Taxa",
    subtitle = "PLE repeat family: DF003447430",
    x = "Taxa sharing sequences",
    y = "Number of shared sequence variants"
  ) +
  theme_minimal()

# Convert nucleotide sequences into a DNAStringSet object.

df_DF003447430_full$nucl_seq2 <- DNAStringSet(
  df_DF003447430_full$nucl_seq
)

# Assign unique sequence names containing taxon and annotation information
names(df_DF003447430_full$nucl_seq2) = str_c(
  df_DF003447430_full$species,
  df_DF003447430_full$matching_class,
  df_DF003447430_full$repeat_id,
  df_DF003447430_full$qry_id,
  df_DF003447430_full$qry_start,
  sep = "-"
)

# Align the nucleotide sequences using MUSCLE.
aligned_sequences <- muscle::muscle(
  df_DF003447430_full$nucl_seq2,
  maxiters = 2
)

## This code converts aligned sequences to DNAbin, calculates pairwise genetic distances, and performs hierarchical clustering simultaneously.

sequence_clusters <- aligned_sequences |>
  DNAStringSet() |> 
  ape::as.DNAbin() |>
  ape::dist.dna(pairwise.deletion = TRUE,
                model = "raw"
  ) 

##Hierarchical clustering was attempted using the aligned PLE nucleotide sequences (DF003447430). However, pairwise genetic distance calculations using the raw distance model and pairwise deletion produced 515 missing distance values. These missing values prevented the hierarchical clustering algorithm from executing successfully. There was no dendrogram or clustering-based conclusions drawn from this analysis.

### Classifiction of TE classes. 

## Checking the frequency of matching class

trich_te_combined |>
  count(matching_class, sort = TRUE) |> view()

trich_te_combined |>
  group_by(species, matching_class) |>
  summarise(count = n(), .groups = "drop") |>
  arrange(species, matching_class) |> view()

## Distinct matching classes

matching_classes <- trich_te_combined |>
  distinct(species, matching_class) |> view()

## Visualizing the Distribution of TE matching class.

ggplot(matching_classes, aes(x = species, y = matching_class)) +
  geom_tile(fill = "mediumpurple", color = "white") +
  labs(
    title = "Distribution of TE Matching Classes Across Trichinella Taxa",
    x = "Species",
    y = "Matching Class"
  ) +
  theme_minimal() +
  theme(axis.text.y = element_text(size = 8))

# Analysis of Transposable Element Sequence characteristics using FASTA (FNA) Files

# Arrange FNA files in numerical order
fna_file_path <- dir_ls("fna_files/")

fna_content <- list()

for (i in seq_along(fna_file_path)){
  fna_content[[i]] <- readDNAStringSet(
    file = fna_file_path[[i]]
    )
}

fna_content <- set_names(
  fna_content,
  paste0("FNA_trich", c(5, 6, 2, 4, 3, 11, 10))
)

# Inspect the number of sequences in each FNA dataset
lengths(fna_content)

# Calculate sequence lengths for each taxon
sequence_lengths <- lapply(fna_content, width)


# Summarise sequence length
sequence_length_summary <- lapply(sequence_lengths, summary) 

sequence_length_summary$FNA_trich2
sequence_length_summary$FNA_trich3
sequence_length_summary$FNA_trich4
sequence_length_summary$FNA_trich5
sequence_length_summary$FNA_trich6
sequence_length_summary$FNA_trich10
sequence_length_summary$FNA_trich11

# 4-mer Frequency Analysis Across Trichinella Genome Assemblies

kmer_frequency <- list()

for (i in seq_along(fna_content)) {
  kmer_frequency[[i]] <- oligonucleotideFrequency(
    fna_content[[i]],
    width = 4,
    as.prob = TRUE
  )
}
kmer_frequency <- set_names(
  kmer_frequency,
  names(fna_content)
)

# Summarising 4-mer Frequencies Across Trichinella Taxa
kmer_summary <- list()

for (i in seq_along(kmer_frequency)) {
  kmer_summary[[i]] <- colMeans(kmer_frequency[[i]])
}

kmer_summary <- set_names(kmer_summary, names(fna_content))

# 4-mer Frequency Across Trichinella Taxa

kmer_plot_data <- bind_rows(kmer_summary, .id = "taxon") |>
  pivot_longer(
    cols = -taxon,
    names_to = "kmer",
    values_to = "frequency"
  )

ggplot(kmer_plot_data, aes(x = taxon, y = kmer, fill = frequency)) +
  geom_tile() +
  labs(
    title = "4-mer Frequency Across Trichinella Taxa",
    x = "Taxon",
    y = "4-mer",
    fill = "Frequency"
  ) +
  theme_minimal() +
  theme(axis.text.y = element_blank())


# The original heatmap contained all 256 possible 4-mers making the plot crowded and difficult to interpret. To navigate this we identified the 20 4-mers with the greatest variation in frequency across taxa

top_kmers <- kmer_plot_data |>
  group_by(kmer) |>
  summarise(variation = max(frequency) - min(frequency)) |>
  slice_max(variation, n = 20) |>
  pull(kmer)

# Visualize the most variable 4-mer frequencies across Trichinella taxa

kmer_plot_data |>
  filter(kmer %in% top_kmers) |>
  ggplot(aes(x = taxon, y = kmer, fill = frequency)) +
  geom_tile(color = "white") +
  scale_fill_viridis_c() +
  labs(
    title = "Most Variable 4-mer Frequencies Across Trichinella Taxa",
    x = "Taxon",
    y = "4-mer",
    fill = "Frequency"
  ) +
  theme_minimal()
