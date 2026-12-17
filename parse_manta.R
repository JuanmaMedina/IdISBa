library("stringr")

parser <- function(x){
  # This function ingests a manta-generated .vcf and parses it to a .bed formatted file
  
  df <- read.table(x)
  
  # Rename cols
  colnames(df) <- c("chr","start","end_svtype_svlen","heterozigosity")
  # colnames(df) <- c("chr","start","end","sv_type")
  
  ### Reformat cols ###
  
  # Extract end coordinate, SV type and SV length from INFO .vcf column (8)
  df$end <- str_match(string = df$end_svtype_svlen, "END=(.+?)\\;")[,2]
  df$sv_type <- str_match(string = df$end_svtype_svlen, "SVTYPE=(.+?)\\;")[,2]
  df$sv_len <- str_match(string = df$end_svtype_svlen, pattern = "SVLEN=[-0-9]+")
  
  # Convert lengths to positive values
  df$sv_len <- abs(as.numeric(gsub("SVLEN=", "", df$sv_len)))
  
  # Extract heterozigosity from SAMPLE .vcf column (10)
  df$heterozigosity <- substr(df$heterozigosity, start = 1, stop = 3)
  
  # df$sv_type <- gsub("SVTYPE=", "", df$sv_type)
  
  # Remove calls with not enough PEs and/or SRs, low MAPQ and less than 5 supporting PE
  # df <- df[df$sv_qual == "PASS" & df$mapq >= 20 & df$numberPE >= 5, ]

  # SV length
  # df$size <- as.numeric(as.character(df$end)) - as.numeric(as.character(df$start))
  
  # CALL > 100 bps (from 5 k to 2.5 k, too many short calls)
  # df <- df[df$size > 100, ]
  
  # Reorder and output
  df <- df[, c("chr","start","end","sv_type","sv_len","heterozigosity")]
  
  return(df)
}

# Apply parser on Pep neuro-pedigree patients
sv_1 <- parser("/media/genomica/seagate_backup/Data/F18FTSEUHT1587/result/1CAE_diploidSV_parsed.vcf")
sv_2 <- parser("/media/genomica/seagate_backup/Data/F18FTSEUHT1587/result/2AAE_diploidSV_parsed.vcf")
sv_3 <- parser("/media/genomica/seagate_backup/Data/F18FTSEUHT1587/result/3MAE_diploidSV_parsed.vcf")
sv_4 <- parser("/media/genomica/seagate_backup/Data/F18FTSEUHT1587/result/4CAZ_diploidSV_parsed.vcf")
sv_5 <- parser("/media/genomica/seagate_backup/Data/F18FTSEUHT1587/result/5FAZ_diploidSV_parsed.vcf")
sv_6 <- parser("/media/genomica/seagate_backup/Data/F18FTSEUHT1587/result/6DAZ_diploidSV_parsed.vcf")
sv_7 <- parser("/media/genomica/seagate_backup/Data/F18FTSEUHT1587/result/7ATA_diploidSV_parsed.vcf")
sv_8 <- parser("/media/genomica/seagate_backup/Data/F18FTSEUHT1587/result/8FVA_diploidSV_parsed.vcf")
sv_9 <- parser("/media/genomica/seagate_backup/Data/F18FTSEUHT1587/result/9EAA_diploidSV_parsed.vcf")
sv_10 <- parser("/media/genomica/seagate_backup/Data/F18FTSEUHT1587/result/10MHS_diploidSV_parsed.vcf")
sv_11 <- parser("/media/genomica/seagate_backup/Data/F18FTSEUHT1587/result/11ERA_diploidSV_parsed.vcf")
sv_12 <- parser("/media/genomica/seagate_backup/Data/F18FTSEUHT1587/result/12BAZ_diploidSV_parsed.vcf")



write.table(sv_1, file = "/media/genomica/seagate_backup/Data/F18FTSEUHT1587/result/1CAE.bed", 
            quote = F, row.names = F, col.names = F, sep = "\t")
write.table(sv_2, file = "/media/genomica/seagate_backup/Data/F18FTSEUHT1587/result/2AAE.bed", 
            quote = F, row.names = F, col.names = F, sep = "\t")
write.table(sv_3, file = "/media/genomica/seagate_backup/Data/F18FTSEUHT1587/result/3MAE.bed", 
            quote = F, row.names = F, col.names = F, sep = "\t")
write.table(sv_4, file = "/media/genomica/seagate_backup/Data/F18FTSEUHT1587/result/4CAZ.bed", 
            quote = F, row.names = F, col.names = F, sep = "\t")
write.table(sv_5, file = "/media/genomica/seagate_backup/Data/F18FTSEUHT1587/result/5FAZ.bed", 
            quote = F, row.names = F, col.names = F, sep = "\t")
write.table(sv_6, file = "/media/genomica/seagate_backup/Data/F18FTSEUHT1587/result/6DAZ.bed", 
            quote = F, row.names = F, col.names = F, sep = "\t")
write.table(sv_7, file = "/media/genomica/seagate_backup/Data/F18FTSEUHT1587/result/7ATA.bed", 
            quote = F, row.names = F, col.names = F, sep = "\t")
write.table(sv_8, file = "/media/genomica/seagate_backup/Data/F18FTSEUHT1587/result/8FVA.bed", 
            quote = F, row.names = F, col.names = F, sep = "\t")
write.table(sv_9, file = "/media/genomica/seagate_backup/Data/F18FTSEUHT1587/result/9EAA.bed", 
            quote = F, row.names = F, col.names = F, sep = "\t")
write.table(sv_10, file = "/media/genomica/seagate_backup/Data/F18FTSEUHT1587/result/10MHS.bed", 
            quote = F, row.names = F, col.names = F, sep = "\t")
write.table(sv_11, file = "/media/genomica/seagate_backup/Data/F18FTSEUHT1587/result/11ERA.bed", 
            quote = F, row.names = F, col.names = F, sep = "\t")
write.table(sv_12, file = "/media/genomica/seagate_backup/Data/F18FTSEUHT1587/result/12BAZ.bed", 
            quote = F, row.names = F, col.names = F, sep = "\t")