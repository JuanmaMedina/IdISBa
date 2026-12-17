# CNV calling in exomes and gene panels (> 20 genes) based on RD 

library("ExomeDepth")

## WARNING: RangedData objects are deprecated

# hg19 exons (no 'chr' string): from ENSEMBL database version 71
# Format: chr / start / end / gene name
data("exons.hg19") 

# Visualize exons belonging to CHEK2
exons.hg19[grep(pattern = "CHEK2", x = exons.hg19$name), ]

# Preparation of the aggregate reference set ("control exome")
## Built with 5-10 exomes from the same batch
## CNV of interest absent (exclude case samples and related individuals)


## 1. Depth of coverage calculations (based on samtools, SLOW) ## 

# 1.a. CONTROL (aggregate reference) # 

# GenomicRanges object with the counts data per sample & per exon for 11 negative control panels
control_counts <- getBamCounts(
  
  # Define the exonic regions
  bed.frame = exons.hg19,
  
  # List of .bams and .bais as vectors of characters
  bam.files = c(as.character(read.table(
    "/home/genomica/Juanma/CNV_analysis/ExomeDepth/ts_cancer_exp_42_antonia/bam_control_list.txt", 
    header = FALSE)[, 1])),
  index.files = c(as.character(read.table(
    "/home/genomica/Juanma/CNV_analysis/ExomeDepth/ts_cancer_exp_42_antonia/bai_control_list.txt", 
    header = FALSE)[, 1])),
  
  min.mapq = 20,
  
  # Add the 'chr' string to the .bed exon file
  include.chr = T,
  
  # Inpute the reference genome to compute GC content
  referenceFasta = "/home/genomica/Almacen/ref/hg19/genome.fa")

# Convert into DF, removing 'chr' string
control_counts_df <- as(control_counts[, colnames(control_counts)], 'data.frame')
control_counts_df$chromosome <- gsub(as.character(control_counts_df$space), 
                                     pattern = 'chr', 
                                     replacement = '')

## Filter DF for panelled genes (> 20 average-across-samples mapping reads)
control_counts_df <- control_counts_df[rowMeans(control_counts_df[7:17])>=25,]

# QC: check RD around CHEK2 in the control panels
control_counts_df[grep(pattern = "CHEK2", x = control_counts_df$names), ]

# 1.b. CASE #

case_counts <- getBamCounts(
  
  # Define the exonic regions
  bed.frame = exons.hg19,
  
  # List of .bams and .bais as vectors of characters
  bam.files = c(as.character(read.table(
    "/home/genomica/Juanma/CNV_analysis/ExomeDepth/ts_cancer_exp_42_antonia/bam_case_sample.txt", 
    header = FALSE)[, 1])),
  index.files = c(as.character(read.table(
    "/home/genomica/Juanma/CNV_analysis/ExomeDepth/ts_cancer_exp_42_antonia/bai_case_sample.txt", 
    header = FALSE)[, 1])),
  
  min.mapq = 20,
  
  # Add the 'chr' string to the .bed exon file
  include.chr = T,
  
  # Inpute the reference genome to compute GC content
  referenceFasta = "/home/genomica/Almacen/ref/hg19/genome.fa")

case_counts_df <- as(case_counts[, colnames(case_counts)], 'data.frame')
case_counts_df$chromosome <- gsub(as.character(case_counts_df$space), 
                             pattern = 'chr', 
                             replacement = '')

# Filter DF for panelled genes (> 100 mapping reads)
case_counts_df <- case_counts_df[rowMeans(case_counts_df[7])>=20,]

# QC: check RD around CHEK2 in the case panel
case_counts_df[grep(pattern = "CHEK2", x = case_counts_df$names), ]

# # This function reads a case sample exome and returns a GenomicRanges object with the counts
# # data per sample & per exon with the getBamCounts function from ExomeDepth package
# case_counts <- function(bam, bai){
#   
#   # Path to the input sorted.bam
#   case_bam <- paste("Juanma/CNV_analysis/ExomeDepth/ts_cancer_exp_42_antonia/", 
#                     bam, 
#                     ".bam", 
#                     sep = "")
#   
#   # Path to the input sorted.bam.bai
#   case_bai <- paste("Juanma/CNV_analysis/ExomeDepth/ts_cancer_exp_42_antonia/", 
#                     bai, 
#                     ".bam.bai", 
#                     sep = "")
#   
#   # Read count data calculation
#   counts <- getBamCounts(
#     
#     # Define the exonic regions
#     bed.frame = exons.hg19, 
#     
#     # .bam / .bai as character vectors
#     bam.files = as.character(case_bam), 
#     index.files = as.character(case_bai), 
#     
#     min.mapq = 20, 
#     
#     # Add the 'chr' string to the .bed exon file 
#     include.chr = TRUE, 
#     
#     # To compute GC content
#     referenceFasta = "/home/genomica/Almacen/ref/hg19/genome.fa")
#   
#   # Convert into DF
#   counts_df <- as(counts[, colnames(counts)], 'data.frame')
#   counts_df$chromosome <- gsub(as.character(counts_df$space), 
#                                pattern = 'chr', 
#                                replacement = '')
#   
#   # Filter DF for panelled genes (> 100 mapping reads)
#   counts_df <- counts_df[rowMeans(counts_df[7])>=20,]
#   
#   print(paste("The number of genes included in the case panel is:", nrow(counts_df))) 
#   
#   return(counts_df)
#   
# }
# 
# # Affected case: 19-373-NE_S8.bam
# case_counts_df <- case_counts(bam = "19-373-NE_S8", bai = "19-373-NE_S8")
# 
# # QC: check RD around CHEK2 in the case panel
# case_counts_df[grep(pattern = "CHEK2", x = case_counts_df$names), ]

  
## 2. Construction of the best reference dataset ##

# Compare the case exome with the most correlated control exomes from the aggregate reference set
# (optimized aggregate reference set)

# Reference exomes IDs 
reference_exomes <- colnames(control_counts_df[c(7,8,9,10,11,12,13,14,15,16,17)])

# Optimization function (BE)
reference_exomes_subset <- as.matrix(control_counts_df[, reference_exomes])
reference_exomes_subset <- select.reference.set (test.counts = case_counts_df$X19.373.NE_S8.bam,
                                reference.counts = reference_exomes_subset,
                                bin.length = (control_counts_df$end - control_counts_df$start) / 1000,
                                # formula = 'cbind(test, reference) ~ 1', 
                                n.bins.reduced = 10000)

print(paste("The number of reference_subset_matrix exomes that were included to build the reference is:", 
            length(reference_exomes_subset[[1]])))
                        
# Reference set
reference_subset_matrix <- as.matrix(
  control_counts_df[, reference_exomes_subset$reference.reference_exomes_subset, drop = FALSE])

reference_subset_matrix <- apply(X = reference_subset_matrix, MAR = 1, FUN = sum)



## 3. CNV calling ##

# Apply beta-binomial model to the full set of exons to create an ExomeDepth object
# including the computed LHs
comparison <- new('ExomeDepth',
                  test = case_counts_df$X19.373.NE_S8.bam,
                  reference = reference_subset_matrix,
                  formula = 'cbind(test, reference) ~ 1')

# CNV calling in the affected case: 19-373-NE_S8.bam
# This function fits a HMM to the read depth data with three hidden states (Nor, Del, Dup)
calls_19_373 <- CallCNVs(x = comparison,
                       chromosome = control_counts_df$space,
                       start = control_counts_df$start,
                       end = control_counts_df$end,
                       name = control_counts_df$names,
                       
                       # Transition probabilities from the normal CN state to a deletion/duplication
                       transition.probability = 10^-4, 
                       
                       # Used in Viterbi to compute the transition between states
                       expected.CNV.length = 50000)


# For meaningful results, the correlation between reference and test should be > 0.97
# Sort by Bayes factor = log10 LHR (CNV call (ALT. HIP.) / null call (NULL HIP.))
# e.g. BF = 38 means the presence of a CNV is 10**38 times more likely than no CNV
# This can be unconvincing, specially for short CNVs
# BF should be used to gain specificity over the aggressive sensitivity of this method

head(calls_19_373@CNV.calls)

nrow(calls_19_373@CNV.calls)
head(calls_19_373@CNV.calls[order(calls_19_373@CNV.calls$BF, decreasing = T),])






