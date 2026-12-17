library("stringr")

# Parse VCF output from WHAM to get SVs

parser <- function(x){
  # This function ingests a manta-generated .vcf and parses it to a .bed formatted file
  
  df <- read.table(x)
  
  # Rename cols
  colnames(df) <- c("chr","start","freqs","end","sv")
  
  # Select calls where 100% reads support the SV (INFO CW subcolumn)
  pattern <- c("CW=1,0,0,0,0", "CW=0,1,0,0,0", "CW=0,0,1,0,0", "CW=0,0,0,1,0", "CW=0,0,0,0,1")
  
  df <- df[(grep(paste(pattern,collapse="|"), df$freqs)), ]
  
  # Re-format columns
  # Why as.numeric(as.character))? 
  # https://stackoverflow.com/questions/30525292/
  df$start <- as.numeric(as.character(df$start))
  df$end <- as.numeric(as.character(gsub("END=", "", df$end)))
  df$sv <- gsub("SVTYPE=", "", df$sv)

  # SV length
  df$size <- df$end - df$start
  
  # Remove INS and 
  # 100 bp < CALL < 5.000.000 (from 117k SVs to 35k)
  df <- df[df$size > 100 & df$size < 5000000, ]
  df <- df[!df$sv == "INS", ]
  
  return(df[, c("chr", "start", "end", "sv", "size")])

}

sv_1752 <- parser("~/Almacen/seq/familias_cardio_SEQ/WGS/wham_res/1752_wham_parsed.vcf")
sv_1756 <- parser("~/Almacen/seq/familias_cardio_SEQ/WGS/wham_res/1756_wham_parsed.vcf")
sv_1765 <- parser("~/Almacen/seq/familias_cardio_SEQ/WGS/wham_res/1765_wham_parsed.vcf")
sv_06690 <- parser("~/Almacen/seq/familias_cardio_SEQ/WGS/wham_res/06690_wham_parsed.vcf")
sv_06692 <- parser("~/Almacen/seq/familias_cardio_SEQ/WGS/wham_res/06692_wham_parsed.vcf")
sv_06693 <- parser("~/Almacen/seq/familias_cardio_SEQ/WGS/wham_res/06693_wham_parsed.vcf")

write.table(sv_1752, file = "~/Almacen/seq/familias_cardio_SEQ/WGS/wham_res/sv_1752.bed", quote = F, row.names = F, col.names = F, sep = "\t")
write.table(sv_1756, file = "~/Almacen/seq/familias_cardio_SEQ/WGS/wham_res/sv_1756.bed", quote = F, row.names = F, col.names = F, sep = "\t")
write.table(sv_1765, file = "~/Almacen/seq/familias_cardio_SEQ/WGS/wham_res/sv_1765.bed", quote = F, row.names = F, col.names = F, sep = "\t")
write.table(sv_06690, file = "~/Almacen/seq/familias_cardio_SEQ/WGS/wham_res/sv_06690.bed", quote = F, row.names = F, col.names = F, sep = "\t")
write.table(sv_06692, file = "~/Almacen/seq/familias_cardio_SEQ/WGS/wham_res/sv_06692.bed", quote = F, row.names = F, col.names = F, sep = "\t")
write.table(sv_06693, file = "~/Almacen/seq/familias_cardio_SEQ/WGS/wham_res/sv_06693.bed", quote = F, row.names = F, col.names = F, sep = "\t")