### ========================================================================
### Day 3 — Importing and exploring RNA-Seq data in R
### RNA-Seq for Beginners — Physalia Courses
### Instructor: Dr. Marco Chierici
###
### >>> FULL VERSION — includes exercise solutions <<<
###
### In this script we:
###   1. Load the count matrix produced by featureCounts (Day 2)
###   2. Learn how to read, inspect, and subset data frames and matrices
###   3. Load the sample and gene metadata
###   4. Practice these skills in a hands-on exercise
###
### Data files (in the data/ folder):
###   counts_featureCounts.txt — featureCounts output (tab-delimited)
###   sample_metadata.csv      — sample information
###   gene_metadata.csv        — gene annotations
### ========================================================================


### ========================================================================
### PART 1 — Reading files into R
### ========================================================================

# --- Importing text files ------------------------------------------------

# Text-based data files come in several flavours:
#   .csv  — comma-separated values        → read.csv()
#   .tsv  — tab-separated values           → read.delim()
#   .txt  — could be anything              → read.table() with arguments
#
# They all belong to the read.table() family, which gives you full control
# over the delimiter (sep), header, row names, comment characters, etc.

# Let's start with the sample metadata — a simple CSV file.
sample_meta <- read.csv("data/sample_metadata.csv")

# Always inspect what you just loaded:
sample_meta          # print the whole thing (it's small enough)
class(sample_meta)   # "data.frame"
dim(sample_meta)     # rows x columns
str(sample_meta)     # compact overview of structure and types

# --- Loading the featureCounts output ------------------------------------

# The file produced by featureCounts has two quirks:
#   1. A comment line at the top (starting with #)
#   2. Six annotation columns before the actual counts
# Let's read it, telling R to skip comment lines:
fc_raw <- read.delim("data/counts_featureCounts.txt", comment.char = "#")

# What did we get?
dim(fc_raw)
head(fc_raw[, 1:8])   # first 8 columns: annotation + first 2 samples
colnames(fc_raw)

# The first 6 columns are annotation (Geneid, Chr, Start, End, Strand,
# Length). The remaining columns are the per-sample read counts.
# We need to separate these to get a clean numeric count matrix.

# Step 1: set the gene IDs as row names
rownames(fc_raw) <- fc_raw$Geneid

# Step 2: keep only the count columns (columns 7 onward)
count_df <- fc_raw[, 7:ncol(fc_raw)]
head(count_df)

# Step 3: convert to a matrix — count data are purely numeric, and many
# Bioconductor functions expect a matrix rather than a data frame.
count_matrix <- as.matrix(count_df)
class(count_matrix)   # "matrix" "array"
dim(count_matrix)     # genes x samples

# Quick look at the top-left corner
count_matrix[1:5, 1:4]

# Tip: we could also keep the gene lengths for later (TPM calculation)
gene_lengths_fc <- fc_raw$Length
names(gene_lengths_fc) <- fc_raw$Geneid
head(gene_lengths_fc)


### ========================================================================
### PART 2 — Exploring data frames
### ========================================================================

# Data frames are R's workhorse for tabular data — like a spreadsheet
# where each column is a vector of one type.

# Let's practice with the sample metadata.

# --- Dimensions and structure --------------------------------------------
nrow(sample_meta)
ncol(sample_meta)
dim(sample_meta)

# --- Column names --------------------------------------------------------
colnames(sample_meta)   # same as names(sample_meta)

# --- First and last rows -------------------------------------------------
head(sample_meta)       # first 6 rows by default
head(sample_meta, 3)    # first 3 rows
tail(sample_meta, 2)    # last 2 rows

# --- Structure and summary -----------------------------------------------
str(sample_meta)        # types of each column
summary(sample_meta)    # quick statistics / counts per column

# --- Accessing columns ---------------------------------------------------
# Four ways to get a column — know the difference!

sample_meta["condition"]        # result is a data.frame (preserves)
sample_meta[, "condition"]      # result is a vector (simplifies)
sample_meta[["condition"]]      # result is a vector (simplifies)
sample_meta$condition           # result is a vector (simplifies)

# For interactive exploration, $ is the most convenient.
# For programming (e.g. inside functions), [[ ]] is safer.

# --- Indexing with [row, col] --------------------------------------------
sample_meta[1, 1]              # first row, first column
sample_meta[1:3, ]             # first 3 rows, all columns
sample_meta[, c("sample_id", "condition")]   # specific columns

# --- Conditional subsetting ----------------------------------------------
# Which samples are treated with dexamethasone?
sample_meta[sample_meta$condition == "dexamethasone", ]

# Equivalently, with subset():
subset(sample_meta, condition == "dexamethasone")

# How many samples per condition?
table(sample_meta$condition)


### ========================================================================
### PART 3 — Exploring matrices (the count matrix)
### ========================================================================

# A matrix is like a data frame, but ALL elements must be the same type.
# Count data are integers → a numeric matrix is the natural container.

dim(count_matrix)
class(count_matrix)

# --- Indexing works the same as data frames: [row, col] ------------------
count_matrix[1:3, 1:4]            # top-left corner
count_matrix["ENSG00000000003", ] # one gene, all samples (by name)
count_matrix[1, ]                 # first gene, all samples (by position)

# --- Per-sample summary statistics ---------------------------------------
# Total counts per sample (library sizes) — very important in RNA-Seq!
lib_sizes <- colSums(count_matrix)
lib_sizes

# Total counts per gene (across all samples)
gene_totals <- rowSums(count_matrix)
head(sort(gene_totals, decreasing = TRUE), 10)  # top 10 most expressed

# How many genes have zero counts in ALL samples?
sum(gene_totals == 0)

# --- apply() — run a function over rows or columns ----------------------
# MARGIN = 1 → rows (genes), MARGIN = 2 → columns (samples)

# Mean expression per sample
apply(count_matrix, MARGIN = 2, FUN = mean)

# Median expression per gene (first 10 genes)
apply(count_matrix[1:10, ], MARGIN = 1, FUN = median)

# How many genes are expressed (count > 0) in each sample?
apply(count_matrix > 0, MARGIN = 2, FUN = sum)


### ========================================================================
### PART 4 — Loading the gene metadata
### ========================================================================

gene_meta <- read.csv("data/gene_metadata.csv")
dim(gene_meta)
head(gene_meta)
str(gene_meta)

# What gene biotypes are represented?
table(gene_meta$gene_biotype)

# How many protein-coding genes?
sum(gene_meta$gene_biotype == "protein_coding", na.rm = TRUE)

# Are the gene IDs in the metadata in the same order as in the count matrix?
# This is crucial — we'll need them aligned when we build our analysis object.
all(gene_meta$gene_id == rownames(count_matrix))
# If TRUE, we're good. If FALSE, we'd need to reorder (we'll learn how soon).


### ========================================================================
### PART 5 — A brief note on factors (for RNA-Seq)
### ========================================================================

# The "condition" column was imported as character. For statistical modeling
# (Day 4), we need it to be a factor — R's way of representing categorical
# variables.

class(sample_meta$condition)   # currently "character"

# Convert to factor
sample_meta$condition <- factor(sample_meta$condition)
levels(sample_meta$condition)

# By default, levels are alphabetical: "dexamethasone" before "untreated".
# In DE analysis, the FIRST level is the reference (baseline) group.
# We want "untreated" as reference, so let's reorder:
sample_meta$condition <- factor(sample_meta$condition,
                                levels = c("untreated", "dexamethasone"))
levels(sample_meta$condition)   # now "untreated" is the reference

# This may seem like a detail, but it determines the direction of your
# fold changes on Day 4. Get it right now and save yourself confusion later!


### ========================================================================
### PART 6 — Exporting data
### ========================================================================

# After cleaning or transforming data, you may want to save it for later.
# write.csv() and write.table() are the counterparts of read.csv/read.table.

# Example: save the cleaned count matrix (without featureCounts annotations)
# to a new CSV file
dir.create("data_output", showWarnings = FALSE)
write.csv(count_matrix, file = "data_output/clean_counts.csv")

# For R-specific objects (e.g. a list, a complex object), use saveRDS/readRDS
saveRDS(sample_meta, file = "data_output/sample_metadata_clean.rds")
# Later: sample_meta <- readRDS("data_output/sample_metadata_clean.rds")


### ========================================================================
###
### YOUR TURN — Explore the count matrix
###
### ========================================================================
###
### You've seen how I loaded and explored the data. Now it's your turn to
### practice and answer some questions about our airway dataset.
###
### The data comes from Himes et al. (2014):
###   - 4 human airway smooth muscle cell lines
###   - each treated with dexamethasone (a corticosteroid) or untreated
###   - 8 samples total, RNA-Seq with Illumina
###
### Start from a clean slate (you can reuse the objects already in your
### environment, or re-import the files if you prefer).
###
### (1) How many genes and how many samples does the count matrix contain?
###
### (2) What is the total library size for each sample?
###     Which sample has the largest library? Which has the smallest?
###     Hint: colSums(), which.max(), which.min()
###
### (3) How many genes have zero counts across ALL 8 samples?
###     What percentage of total genes does that represent?
###     Hint: rowSums()
###
### (4) Filter the count matrix to remove those all-zero genes.
###     Store the result in a new object called count_matrix_filtered.
###     How many genes remain?
###
### (5) Find the 5 genes with the highest total counts (across all samples)
###     in the filtered matrix. What are their Ensembl IDs?
###     Bonus: can you find their gene names using gene_meta?
###     Hint: sort(..., decreasing=TRUE), head(), names()
###
### (6) In the sample metadata, which cell lines were used?
###     How many samples come from each cell line?
###     Hint: table()
###
### (7) Subset the sample metadata to keep only the untreated samples.
###     Then use the sample IDs from that subset to extract the
###     corresponding columns from count_matrix_filtered.
###     Store the result in count_untreated.
###     What are its dimensions?
###
### (8) What class is the "condition" column in sample_meta right now?
###     If it's not a factor, convert it (with "untreated" as reference).
###     Verify with levels().
###


# Write your code below:
# (1)

# (2)

# (3)

# (4)

# (5)

# (6)

# (7)

# (8)



### ========================================================================
### SOLUTIONS
### ========================================================================

# (1) Dimensions of the count matrix
dim(count_matrix)
# 64102 genes x 8 samples
nrow(count_matrix)  # 64102
ncol(count_matrix)  # 8

# (2) Library sizes
lib_sizes <- colSums(count_matrix)
lib_sizes

which.max(lib_sizes)   # sample with largest library
which.min(lib_sizes)   # sample with smallest library

# (3) Genes with zero counts in all samples
all_zero <- rowSums(count_matrix) == 0
sum(all_zero)                           # number of all-zero genes
sum(all_zero) / nrow(count_matrix) * 100  # percentage
# It is normal that a number of genes have no counts at all

# (4) Filter out all-zero genes
count_matrix_filtered <- count_matrix[!all_zero, ]
dim(count_matrix_filtered)
# ~33K genes remain (exact number depends on the data)

# (5) Top 5 genes by total counts
gene_totals_filt <- rowSums(count_matrix_filtered)
top5 <- head(sort(gene_totals_filt, decreasing = TRUE), 5)
top5
names(top5)

# Bonus: look up their gene names
gene_meta[gene_meta$gene_id %in% names(top5), c("gene_id", "gene_name")]

# (6) Cell lines
table(sample_meta$cell_line)
# 4 cell lines, 2 samples each (one treated, one untreated)

# (7) Subset untreated samples
untreated_meta <- sample_meta[sample_meta$condition == "untreated", ]
# or: untreated_meta <- subset(sample_meta, condition == "untreated")
untreated_ids <- untreated_meta$sample_id

count_untreated <- count_matrix_filtered[, untreated_ids]
dim(count_untreated)
# same number of genes, but only 4 samples

# (8) Check / convert condition to factor
class(sample_meta$condition)
# If it's already a factor (from Part 5), check levels:
levels(sample_meta$condition)

# If it's still character, convert:
# sample_meta$condition <- factor(sample_meta$condition,
#                                 levels = c("untreated", "dexamethasone"))
# levels(sample_meta$condition)
# [1] "untreated"     "dexamethasone"


### ========================================================================
### Coming up next: SummarizedExperiment — packing all this together
### ========================================================================

### License ---------------------------------------------------------------
# Partially adapted from Bradley Boehmke (Creative Commons Attribution 4.0
# International: https://creativecommons.org/licenses/by/4.0/) and Software
# Carpentries (Creative Commons Attribution-ShareAlike 4.0 International:
# https://creativecommons.org/licenses/by-sa/4.0/).
