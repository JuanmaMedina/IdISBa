parser <- function(x){
  
  df <- read.table(x)
  # This function ingests a TIDDIT  -generated .vcf and parses it to a .bed formatted file
  
  # Rename cols
  colnames(df) <- c("chr","start","end","sv_type","heterozigosity")
  
  # Reformat cols
  df$end <- gsub("END=", "", df$end)
  df$sv_type <- gsub("<|>", "", df$sv_type)
  
  # Extract heterozigosity from SAMPLE .vcf column (10)
  df$heterozigosity <- substr(df$heterozigosity, start = 1, stop = 3)
  
  # SV length
  df$size <- as.numeric(as.character(df$end)) - as.numeric(as.character(df$start))
  
  # CALL < 1 kk bps (unrealistic long calls)
  # df <- df[df$size < 1000000, ]
  
  # Reorder and output
  df <- df[, c("chr","start","end","sv_type","size","heterozigosity")]
      
  return(df)
  
}

sv_06690 <- parser("~/Almacen/seq/familias_cardio_SEQ/WGS/tiddit_res/06690_parsed.vcf")
sv_06692 <- parser("~/Almacen/seq/familias_cardio_SEQ/WGS/tiddit_res/06692_parsed.vcf")
sv_06693 <- parser("~/Almacen/seq/familias_cardio_SEQ/WGS/tiddit_res/06693_parsed.vcf")
sv_1752 <- parser("~/Almacen/seq/familias_cardio_SEQ/WGS/tiddit_res/1752_parsed.vcf")
sv_1756 <- parser("~/Almacen/seq/familias_cardio_SEQ/WGS/tiddit_res/1756_parsed.vcf")
sv_1765 <- parser("~/Almacen/seq/familias_cardio_SEQ/WGS/tiddit_res/1765_parsed.vcf")

write.table(sv_06690, 
            file = "~/Almacen/seq/familias_cardio_SEQ/WGS/tiddit_res/sv_06690.bed", 
            quote = F, row.names = F, col.names = F, sep = "\t")
write.table(sv_06692, 
            file = "~/Almacen/seq/familias_cardio_SEQ/WGS/tiddit_res/sv_06692.bed", 
            quote = F, row.names = F, col.names = F, sep = "\t")
write.table(sv_06693, 
            file = "~/Almacen/seq/familias_cardio_SEQ/WGS/tiddit_res/sv_06693.bed", 
            quote = F, row.names = F, col.names = F, sep = "\t")
write.table(sv_1752, 
            file = "~/Almacen/seq/familias_cardio_SEQ/WGS/tiddit_res/sv_1752.bed", 
            quote = F, row.names = F, col.names = F, sep = "\t")
write.table(sv_1756, 
            file = "~/Almacen/seq/familias_cardio_SEQ/WGS/tiddit_res/sv_1756.bed", 
            quote = F, row.names = F, col.names = F, sep = "\t")
write.table(sv_1765, 
            file = "~/Almacen/seq/familias_cardio_SEQ/WGS/tiddit_res/sv_1765.bed", 
            quote = F, row.names = F, col.names = F, sep = "\t")
