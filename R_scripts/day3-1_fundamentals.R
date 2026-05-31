### ========================================================================
### Day 3 — R refresher for RNA-Seq analysis
### RNA-Seq for Beginners — Physalia Courses
### Instructor: Dr. Marco Chierici
###
### >>> FULL VERSION — includes exercise solutions <<<
###
### This is a warm-up to refresh the R essentials you'll
### use throughout the rest of the course. All examples are drawn from
### RNA-Seq / transcriptomics contexts.
###
### If you completed the pre-course R materials, most of this will feel
### familiar — that's the point! We're making sure everyone starts from
### the same page before we explore the data.
### ========================================================================


### Convenient RStudio keyboard shortcuts ---------------------------------
# Run the current line or selection
#   Ctrl+Enter (Win/Linux) / Command+Return (Mac)
# Insert the assignment operator <-
#   Alt+- (Win/Linux) / Option+- (Mac)
# Comment/uncomment selected lines
#   Ctrl+Shift+C (Win/Linux/Mac)
# See also: Tools > Keyboard Shortcuts Help


### Assignment and objects -------------------------------------------------

# The assignment operator <- stores a value in a named object.
n_samples <- 8
n_genes <- 64102

# Quick sanity check — just type the name to see the value
n_samples
n_genes

# Objects can be updated
n_genes <- n_genes - 3000   # e.g. after filtering low-count genes
n_genes

# R is case sensitive!
# N_samples   # this would give an error — capital N


### R as a (genomics) calculator ------------------------------------------

# How many total measurements in a count matrix?
n_genes * n_samples

# Reads per million: if a gene has 350 reads out of 20 million total
350 / 20e6 * 1e6

# log2 is everywhere in RNA-Seq (fold changes, expression plots)
log2(350)
log2(1)    # zero — the "no change" baseline
log2(0)    # -Inf! This is why we often add a pseudocount:
log2(0 + 1)


### Getting help -----------------------------------------------------------

# Two ways to open the help page for a function
?log2
help(log2)

# See the arguments a function expects
args(log2)
args(round)


### Vectors — the building block of R ------------------------------------

# A vector is a 1D sequence of elements, all of the same type.
# In RNA-Seq, almost everything is a vector: gene names, counts, p-values.

# Create with c() — short for "combine"
gene_names <- c("ORMDL3", "CLEC16A", "TSPAN6", "BRCA1", "TP53")
gene_names

raw_counts <- c(512, 3, 1045, 87, 230)
raw_counts

# Quick ways to create numeric sequences
1:10
seq(from = 0, to = 100, by = 10)

# Useful properties
length(gene_names)
class(gene_names)     # "character"
class(raw_counts)     # "numeric"

# VECTORIZATION — arithmetic works element-by-element, no loops needed.
# Example: convert raw counts to log2 (with a pseudocount of 1)
log2_expr <- log2(raw_counts + 1)
log2_expr

# Another example: compute CPM (counts per million) in one line.
# Total library size (sum of all counts in this toy example):
lib_size <- sum(raw_counts)
cpm <- raw_counts / lib_size * 1e6
cpm


### Subsetting vectors ----------------------------------------------------

# By position (R counts from 1, not 0!)
gene_names[1]         # first gene
gene_names[c(2, 4)]   # second and fourth

# Negative index = exclude
gene_names[-1]        # everything except the first

# By logical condition — very common in RNA-Seq filtering
raw_counts > 100
raw_counts[raw_counts > 100]
gene_names[raw_counts > 100]   # which genes pass the filter?

# Combine conditions with & (AND) and | (OR)
raw_counts[raw_counts > 50 & raw_counts < 1000]

# %in% is your friend for matching against a set of names
genes_of_interest <- c("BRCA1", "TP53", "EGFR")
gene_names %in% genes_of_interest
gene_names[gene_names %in% genes_of_interest]


### Named vectors ---------------------------------------------------------

# Names make vectors self-documenting — very useful for gene data.
names(raw_counts) <- gene_names
raw_counts

# Now you can subset by name
raw_counts["TP53"]
raw_counts[c("BRCA1", "TP53")]


### Missing data (NA) -----------------------------------------------------

# In real data, some values may be missing — R represents these as NA.
# Example: adjusted p-values often have NAs for low-count filtered genes.
padj <- c(0.001, NA, 0.23, NA, 0.04)
names(padj) <- gene_names
padj

# Many functions refuse to work if NAs are present
mean(padj)            # returns NA!
mean(padj, na.rm = TRUE)  # na.rm = TRUE ignores NAs

# Detect NAs
is.na(padj)
padj[!is.na(padj)]   # keep only non-missing values


### Data types & coercion -------------------------------------------------

# Vectors must hold a single type. If you mix types, R silently coerces.
mixed <- c(1, 2, "three")
mixed       # everything became character!
class(mixed)

# Logical values have a useful numeric interpretation: TRUE = 1, FALSE = 0
is_significant <- c(TRUE, FALSE, FALSE, FALSE, TRUE)
sum(is_significant)     # how many TRUE? 2
mean(is_significant)    # proportion of TRUE? 0.4


### Factors — categorical variables in R ----------------------------------

# Factors represent categorical data with a fixed set of levels.
# In RNA-Seq, experimental conditions are almost always factors.
condition <- c("untreated", "untreated", "dexamethasone", "dexamethasone",
               "untreated", "untreated", "dexamethasone", "dexamethasone")
condition <- factor(condition)
condition

levels(condition)   # alphabetical by default: "dexamethasone", "untreated"
nlevels(condition)  # 2

# The order of levels matters for statistical modeling!
# In DE analysis, the FIRST level is treated as the reference.
# Alphabetically, "dexamethasone" comes first — probably not what we want.
# Let's set "untreated" as the reference:
condition <- factor(condition, levels = c("untreated", "dexamethasone"))
levels(condition)   # now "untreated" is first = reference

# Quick summary
table(condition)
plot(condition)   # base R bar plot


### Packages — extending R ------------------------------------------------

# Install from CRAN (do this once):
# install.packages("tidyverse")

# Install from Bioconductor (do this once):
# BiocManager::install("edgeR")

# Load a package for the current session:
# library(tidyverse)
# library(edgeR)

# Tip: to call a single function from a package without loading it:
# edgeR::cpm(my_counts)


## ========================================================================
## YOUR TURN — Mini-exercise
## ========================================================================
##
## We have 5 genes with the following raw counts in a single sample:
gene_counts <- c(GAPDH = 15230, ACTB = 12870, TP53 = 340, MYC = 89, BRCA2 = 12)
## and the total library size is:
total_reads <- 20e6   # 20 million
##
## Tasks:
## (1) Compute the CPM for each gene. Store it in a variable called my_cpm.
##     Hint: CPM = (counts / total reads) * 1,000,000
##
## (2) Compute the log2-CPM (use a pseudocount of 1). Store it in log2_cpm.
##     Hint: log2(cpm + 1)
##
## (3) Which genes have a CPM greater than 1? Use a logical condition to
##     find out; then use that condition to extract the gene names.
##
## (4) What proportion of genes have CPM > 1?
##     Hint: think about the logical-to-numeric trick we just saw.
##

### SOLUTIONS ##############################################################

# (1)
my_cpm <- gene_counts / total_reads * 1e6
my_cpm
##    GAPDH     ACTB     TP53      MYC    BRCA2
## 761.5000 643.5000  17.0000   4.4500   0.6000

# (2)
log2_cpm <- log2(my_cpm + 1)
log2_cpm
##     GAPDH      ACTB      TP53       MYC     BRCA2
## 9.574964  9.331793  4.169925  2.446439  0.678072

# (3)
my_cpm > 1
names(my_cpm)[my_cpm > 1]
## [1] "GAPDH" "ACTB"  "TP53"  "MYC"
# or equivalently:
my_cpm[my_cpm > 1]

# (4)
mean(my_cpm > 1)
## [1] 0.8  — i.e. 80% of genes (4 out of 5) have CPM > 1

### END SOLUTIONS ##########################################################


### ========================================================================
### That's it for the warm-up!
### Next up: we load the actual count matrix from our RNA-Seq experiment.
### ========================================================================

### License ---------------------------------------------------------------
# Partially adapted from Bradley Boehmke (Creative Commons Attribution 4.0
# International: https://creativecommons.org/licenses/by/4.0/) and Software
# Carpentries (Creative Commons Attribution-ShareAlike 4.0 International:
# https://creativecommons.org/licenses/by-sa/4.0/).
