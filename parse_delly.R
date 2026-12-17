library("stringr")

# Parse VCF output from DELLY to get SVs

parser <- function(x){
  df <- read.table(x)
  
  # Rename cols
  colnames(df) <- c("chr","start","sv","end_PE_MAPQ","heterozigosity")
  
  ### Reformat cols ###
  df$sv <- gsub("<|>", "", df$sv)
  
  # Extract end coordinate and SV type from INFO .vcf column (8)
  df$end <- str_match(string = df$end_PE_MAPQ, "END=(.+?)\\;")[,2]
  df$numberPE <- str_match(string = df$end_PE_MAPQ, "PE=(.+?)\\;")[,2]
  df$mapq <- str_match(string = df$end_PE_MAPQ, "MAPQ=(.+?\\;)")[,2]
  
  # Extract heterozigosity from SAMPLE .vcf column (10)
  df$heterozigosity <- substr(df$heterozigosity, start = 1, stop = 3)
  
  # Remove calls with not enough PEs and/or SRs, low MAPQ and less than 5 supporting PE
  df <- df[df$mapq >= 20 & df$numberPE >= 5, ]

  # SV length
  df$start <- as.numeric(as.character(df$start))
  df$end <- as.numeric(as.character(df$end))
  df$size <- df$end - df$start
  
  # Separate TRANS, reorder columns and remove genotypic metadata and MAPQ
  # Remove abnormally long INV, DEL, DUPs (> 1kk)
  # sv_notrans <- df[df$sv == "INV" | df$sv == "DEL" | df$sv == "DUP", c(1,2,5,3,9)]
  # sv_notrans <- sv_notrans[sv_notrans$size > 100 & sv_notrans$size < 1000000, ]
  
  # sv_trans <- df[!df$sv == "INV" & !df$sv == "DEL" & !df$sv == "DUP", c(1,2,5,3)]
  
  # return((list(sv_notrans,sv_trans)))
  
  # CALL < 5 kk bps (unrealistic long calls)
  df <- df[df$size < 5000000, ]
  
  # Reorder and return
  df <- df[, c("chr","start","end","sv","size","heterozigosity")]
  return(df)
  
}

sv_06690 <- parser("~/Almacen/seq/familias_cardio_SEQ/WGS/delly_res/06690_delly_parsed.vcf")
sv_06692 <- parser("~/Almacen/seq/familias_cardio_SEQ/WGS/delly_res/06692_delly_parsed.vcf")
sv_06693 <- parser("~/Almacen/seq/familias_cardio_SEQ/WGS/delly_res/06693_delly_parsed.vcf")
sv_1752 <- parser("~/Almacen/seq/familias_cardio_SEQ/WGS/delly_res/1752_delly_parsed.vcf")
sv_1756 <- parser("~/Almacen/seq/familias_cardio_SEQ/WGS/delly_res/1756_delly_parsed.vcf")
sv_1765 <- parser("~/Almacen/seq/familias_cardio_SEQ/WGS/delly_res/1765_delly_parsed.vcf")

write.table(sv_06690, 
            file = "~/Almacen/seq/familias_cardio_SEQ/WGS/delly_res/sv_06690.bed", 
            quote = F, row.names = F, col.names = F, sep = "\t")
write.table(sv_06692, 
            file = "~/Almacen/seq/familias_cardio_SEQ/WGS/delly_res/sv_06692.bed", 
            quote = F, row.names = F, col.names = F, sep = "\t")
write.table(sv_06693, 
            file = "~/Almacen/seq/familias_cardio_SEQ/WGS/delly_res/sv_06693.bed", 
            quote = F, row.names = F, col.names = F, sep = "\t")
write.table(sv_1752, 
            file = "~/Almacen/seq/familias_cardio_SEQ/WGS/delly_res/sv_1752.bed", 
            quote = F, row.names = F, col.names = F, sep = "\t")
write.table(sv_1756, 
            file = "~/Almacen/seq/familias_cardio_SEQ/WGS/delly_res/sv_1756.bed", 
            quote = F, row.names = F, col.names = F, sep = "\t")
write.table(sv_1765, 
            file = "~/Almacen/seq/familias_cardio_SEQ/WGS/delly_res/sv_1765.bed", 
            quote = F, row.names = F, col.names = F, sep = "\t")


