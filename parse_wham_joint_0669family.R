library("stringr")

# Parse VCF output from WHAM to get SVs
df <- read.table("~/Juanma/CNV_analysis/WGS/wham_res/joint_call_0669_family/parsed_joint_call_0669_family.vcf")

# Rename cols
colnames(df) <- c("chr","start","freqs","end","sv","s06690","s06692","s06693")

# Select calls where 100% reads support the SV (INFO CW subcolumn)
pattern <- c("CW=1,0,0,0,0", "CW=0,1,0,0,0", "CW=0,0,1,0,0", "CW=0,0,0,1,0", "CW=0,0,0,0,1")
df <- df[(grep(paste(pattern,collapse="|"), df$freqs)), ]  

# Remove pattern on read-per-sample counts
df$s06690 <- sub(pattern = "\\.:.:", replacement = "", x = df$s06690)
df$s06692 <- sub(pattern = "\\.:.:", replacement = "", x = df$s06692)
df$s06693 <- sub(pattern = "\\.:.:", replacement = "", x = df$s06693)

# Remove calls with no shared calls between samples (i.e. rowSums(0) >= 2)
df <- df[rowSums(df == 0) < 2, ]

# Re-format columns
# Why as.numeric(as.character))? 
# https://stackoverflow.com/questions/30525292/
df$start <- as.numeric(as.character(df$start))
df$end <- as.numeric(as.character(gsub("END=", "", df$end)))
df$sv <- gsub("SVTYPE=", "", df$sv)

# SV length
df$size <- df$end - df$start

# Remove INS (all are reported as indels, with 0 lenth) and 
# 100 bp < CALL < 5.000.000 (from 117k SVs to 35k)
df <- df[!df$sv == "INS", ]
df <- df[df$size > 50 & df$size < 2000000, ]

df <- df[, c("chr","start","end","sv","size","s06690","s06692","s06693")]
write.table(df, 
            file = "~/Juanma/CNV_analysis/WGS/wham_res/joint_call_0669_family/joint_call0669.bed", 
            quote = F, row.names = F, col.names = F, sep = "\t")
  
  