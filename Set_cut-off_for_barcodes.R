rm(list = ls())

library(data.table)
library(writexl)
library(readxl)
library(tidyverse)
library(dplyr)
library(tidyr)
library(spgs)
library(ggplot2)
library(devtools)
library(doMC)
options(cores = 4)
registerDoMC()



gRNA_bc_combinations_all_in_one_sequences <- function(gRNA, barcode_final){
  gRNA_bc <- merge(gRNA, barcode_final[, c(1,3)], by = "read_nr")
  gRNA_bc$combined_gRNA_bc <- paste(gRNA_bc$gRNA, gRNA_bc$bc, sep = "")
  gRNA_bc <- gRNA_bc[,-1]
  count_reads <- as.data.frame(table(gRNA_bc$combined_gRNA_bc))
  colnames(count_reads) <- c("combined_gRNA_bc", "reads_per_gRNA-bc")
  gRNA_bc <- merge(gRNA_bc, count_reads, by = "combined_gRNA_bc")
  gRNA_bc_unique <- unique(gRNA_bc)
  
  bc_counts_per_gRNA <- data.frame()
  top_one_perc_list <- data.frame()
  median_of_top_one_perc_list <- data.frame()
  all_gRNA_BC_combinations <- data.frame()
  # split combinations by gRNA
  combination_list <- split(gRNA_bc_unique, f = gRNA_bc_unique$gRNA)
  for (i in 1:length(combination_list)){
    # remove all combinations with one read
    combination <- as.data.frame(combination_list[[i]])
    remove_1 <- filter(combination, combination$`reads_per_gRNA-bc` > 1)
    # get median of read counts of the top one percent of gRNAs with most reads
    length_of_bc <- nrow(remove_1)
    one_perc_of_row <- (length_of_bc*0.01)
    remove_1 <- remove_1[order(remove_1$`reads_per_gRNA-bc`, decreasing = TRUE), ]
    top_one_perc <- remove_1[c(1:one_perc_of_row),]
    count_of_top_one_perc <- nrow(top_one_perc)
    top_one_perc_list[i,1] <- remove_1[1,2]
    top_one_perc_list[i,2] <- count_of_top_one_perc
    median_of_top_one_perc <- median(top_one_perc$`reads_per_gRNA-bc`)
    # get ten percent of the median
    ten_perc_of_med <- (median_of_top_one_perc*0.1)
    median_of_top_one_perc_list[i,1] <- remove_1[1,2] 
    median_of_top_one_perc_list[i,2] <- ten_perc_of_med
    # remove all reads under ten percent of median
    remove_1 <- filter(remove_1, remove_1$`reads_per_gRNA-bc` >= ten_perc_of_med)
    bc_counts_per_gRNA[i,1] <- remove_1[1,2]
    bc_counts_per_gRNA[i,2] <- nrow(remove_1)
    all_gRNA_BC_combinations <- rbind(all_gRNA_BC_combinations, remove_1)
  }
  output <- list(top_one_perc_list, median_of_top_one_perc_list, bc_counts_per_gRNA, all_gRNA_BC_combinations)
  return(output)
}

#plasmid
setwd("~/Plasmid")
barcode <- fread("barcode.txt", sep = ":")
barcode_cut <- fread("barcode_cut.txt", header = FALSE)

barcode_final <- cbind(barcode, barcode_cut)
colnames(barcode_final) <- c("read_nr", "pattern_bc", "bc")

gRNA <- fread("gRNA.txt", sep = ":")
colnames(gRNA) <- c("read_nr", "gRNA")

gRNA_bc_comb <- gRNA_bc_combinations_all_in_one_sequences(gRNA, barcode_final)
write_xlsx(gRNA_bc_comb[[1]], "~/Plasmid/Plasmid_top_one_perc_list.xlsx")
write_xlsx(gRNA_bc_comb[[2]], "~/Plasmid/Plasmid_median_of_top_one_perc_list.xlsx")
write_xlsx(gRNA_bc_comb[[3]], "~/Plasmid/Plasmid_bc_counts_per_gRNA.xlsx")
write.table(gRNA_bc_comb[[4]], "~/Plasmid/Plasmid_all_gRNA_BC_combinations.txt", quote = FALSE, row.names = FALSE, col.names = TRUE)


#M1
setwd("~/X205SC22120249-Z01-F001/01.RawData/M1")
barcode <- fread("barcode.txt", sep = ":")
barcode_cut <- fread("barcode_cut.txt", header = FALSE)

barcode_final <- cbind(barcode, barcode_cut)
colnames(barcode_final) <- c("read_nr", "pattern_bc", "bc")

gRNA <- fread("gRNA.txt", sep = ":")
colnames(gRNA) <- c("read_nr", "gRNA")

gRNA_bc_comb <- gRNA_bc_combinations_all_in_one_sequences(gRNA, barcode_final)
write_xlsx(gRNA_bc_comb[[1]], "~/X205SC22120249-Z01-F001/01.RawData/M1/M1_top_one_perc_list.xlsx")
write_xlsx(gRNA_bc_comb[[2]], "~/X205SC22120249-Z01-F001/01.RawData/M1/M1_median_of_top_one_perc_list.xlsx")
write_xlsx(gRNA_bc_comb[[3]], "~/X205SC22120249-Z01-F001/01.RawData/M1/M1_bc_counts_per_gRNA.xlsx")
write.table(gRNA_bc_comb[[4]], "~/X205SC22120249-Z01-F001/01.RawData/M1/M1_all_gRNA_BC_combinations.txt", quote = FALSE, row.names = FALSE, col.names = TRUE)

#M2
setwd("~/X205SC22120249-Z01-F001/01.RawData/M2")
barcode <- fread("barcode.txt", sep = ":")
barcode_cut <- fread("barcode_cut.txt", header = FALSE)

barcode_final <- cbind(barcode, barcode_cut)
colnames(barcode_final) <- c("read_nr", "pattern_bc", "bc")

gRNA <- fread("gRNA.txt", sep = ":")
colnames(gRNA) <- c("read_nr", "gRNA")

gRNA_bc_comb <- gRNA_bc_combinations_all_in_one_sequences(gRNA, barcode_final)
write_xlsx(gRNA_bc_comb[[1]], "~/X205SC22120249-Z01-F001/01.RawData/M2/M2_top_one_perc_list.xlsx")
write_xlsx(gRNA_bc_comb[[2]], "~/X205SC22120249-Z01-F001/01.RawData/M2/M2_median_of_top_one_perc_list.xlsx")
write_xlsx(gRNA_bc_comb[[3]], "~/X205SC22120249-Z01-F001/01.RawData/M2/M2_bc_counts_per_gRNA.xlsx")
write.table(gRNA_bc_comb[[4]], "~/X205SC22120249-Z01-F001/01.RawData/M2/M2_all_gRNA_BC_combinations.txt", quote = FALSE, row.names = FALSE, col.names = TRUE)

#M3
setwd("~/X205SC22120249-Z01-F001/01.RawData/M3")
barcode <- fread("barcode.txt", sep = ":")
barcode_cut <- fread("barcode_cut.txt", header = FALSE)

barcode_final <- cbind(barcode, barcode_cut)
colnames(barcode_final) <- c("read_nr", "pattern_bc", "bc")

gRNA <- fread("gRNA.txt", sep = ":")
colnames(gRNA) <- c("read_nr", "gRNA")

gRNA_bc_comb <- gRNA_bc_combinations_all_in_one_sequences(gRNA, barcode_final)
write_xlsx(gRNA_bc_comb[[1]], "~/X205SC22120249-Z01-F001/01.RawData/M3/M3_top_one_perc_list.xlsx")
write_xlsx(gRNA_bc_comb[[2]], "~/X205SC22120249-Z01-F001/01.RawData/M3/M3_median_of_top_one_perc_list.xlsx")
write_xlsx(gRNA_bc_comb[[3]], "~/X205SC22120249-Z01-F001/01.RawData/M3/M3_bc_counts_per_gRNA.xlsx")
write.table(gRNA_bc_comb[[4]], "~/X205SC22120249-Z01-F001/01.RawData/M3/M3_all_gRNA_BC_combinations.txt", quote = FALSE, row.names = FALSE, col.names = TRUE)

#M4
setwd("~/X205SC22120249-Z01-F001/01.RawData/M4")
barcode <- fread("barcode.txt", sep = ":")
barcode_cut <- fread("barcode_cut.txt", header = FALSE)

barcode_final <- cbind(barcode, barcode_cut)
colnames(barcode_final) <- c("read_nr", "pattern_bc", "bc")

gRNA <- fread("gRNA.txt", sep = ":")
colnames(gRNA) <- c("read_nr", "gRNA")

gRNA_bc_comb <- gRNA_bc_combinations_all_in_one_sequences(gRNA, barcode_final)
write_xlsx(gRNA_bc_comb[[1]], "~/X205SC22120249-Z01-F001/01.RawData/M4/M4_top_one_perc_list.xlsx")
write_xlsx(gRNA_bc_comb[[2]], "~/X205SC22120249-Z01-F001/01.RawData/M4/M4_median_of_top_one_perc_list.xlsx")
write_xlsx(gRNA_bc_comb[[3]], "~/X205SC22120249-Z01-F001/01.RawData/M4/M4_bc_counts_per_gRNA.xlsx")
write.table(gRNA_bc_comb[[4]], "~/X205SC22120249-Z01-F001/01.RawData/M4/M4_all_gRNA_BC_combinations.txt", quote = FALSE, row.names = FALSE, col.names = TRUE)

#M5
setwd("~/X205SC22120249-Z01-F001/01.RawData/M5")
barcode <- fread("barcode.txt", sep = ":")
barcode_cut <- fread("barcode_cut.txt", header = FALSE)

barcode_final <- cbind(barcode, barcode_cut)
colnames(barcode_final) <- c("read_nr", "pattern_bc", "bc")

gRNA <- fread("gRNA.txt", sep = ":")
colnames(gRNA) <- c("read_nr", "gRNA")

gRNA_bc_comb <- gRNA_bc_combinations_all_in_one_sequences(gRNA, barcode_final)
write_xlsx(gRNA_bc_comb[[1]], "~/X205SC22120249-Z01-F001/01.RawData/M5/M5_top_one_perc_list.xlsx")
write_xlsx(gRNA_bc_comb[[2]], "~/X205SC22120249-Z01-F001/01.RawData/M5/M5_median_of_top_one_perc_list.xlsx")
write_xlsx(gRNA_bc_comb[[3]], "~/X205SC22120249-Z01-F001/01.RawData/M5/M5_bc_counts_per_gRNA.xlsx")
write.table(gRNA_bc_comb[[4]], "~/X205SC22120249-Z01-F001/01.RawData/M5/M5_all_gRNA_BC_combinations.txt", quote = FALSE, row.names = FALSE, col.names = TRUE)

#M6
setwd("~/X205SC22120249-Z01-F001/01.RawData/M6")
barcode <- fread("barcode.txt", sep = ":")
barcode_cut <- fread("barcode_cut.txt", header = FALSE)

barcode_final <- cbind(barcode, barcode_cut)
colnames(barcode_final) <- c("read_nr", "pattern_bc", "bc")

gRNA <- fread("gRNA.txt", sep = ":")
colnames(gRNA) <- c("read_nr", "gRNA")

gRNA_bc_comb <- gRNA_bc_combinations_all_in_one_sequences(gRNA, barcode_final)
write_xlsx(gRNA_bc_comb[[1]], "~/X205SC22120249-Z01-F001/01.RawData/M6/M6_top_one_perc_list.xlsx")
write_xlsx(gRNA_bc_comb[[2]], "~/X205SC22120249-Z01-F001/01.RawData/M6/M6_median_of_top_one_perc_list.xlsx")
write_xlsx(gRNA_bc_comb[[3]], "~/X205SC22120249-Z01-F001/01.RawData/M6/M6_bc_counts_per_gRNA.xlsx")
write.table(gRNA_bc_comb[[4]], "~/X205SC22120249-Z01-F001/01.RawData/M6/M6_all_gRNA_BC_combinations.txt", quote = FALSE, row.names = FALSE, col.names = TRUE)

#M7
setwd("~/X205SC22120249-Z01-F001/01.RawData/M7")
barcode <- fread("barcode.txt", sep = ":")
barcode_cut <- fread("barcode_cut.txt", header = FALSE)

barcode_final <- cbind(barcode, barcode_cut)
colnames(barcode_final) <- c("read_nr", "pattern_bc", "bc")

gRNA <- fread("gRNA.txt", sep = ":")
colnames(gRNA) <- c("read_nr", "gRNA")

gRNA_bc_comb <- gRNA_bc_combinations_all_in_one_sequences(gRNA, barcode_final)
write_xlsx(gRNA_bc_comb[[1]], "~/X205SC22120249-Z01-F001/01.RawData/M7/M7_top_one_perc_list.xlsx")
write_xlsx(gRNA_bc_comb[[2]], "~/X205SC22120249-Z01-F001/01.RawData/M7/M7_median_of_top_one_perc_list.xlsx")
write_xlsx(gRNA_bc_comb[[3]], "~/X205SC22120249-Z01-F001/01.RawData/M7/M7_bc_counts_per_gRNA.xlsx")
write.table(gRNA_bc_comb[[4]], "~/X205SC22120249-Z01-F001/01.RawData/M7/M7_all_gRNA_BC_combinations.txt", quote = FALSE, row.names = FALSE, col.names = TRUE)

#M8
setwd("~/X205SC22120249-Z01-F001/01.RawData/M8")
barcode <- fread("barcode.txt", sep = ":")
barcode_cut <- fread("barcode_cut.txt", header = FALSE)

barcode_final <- cbind(barcode, barcode_cut)
colnames(barcode_final) <- c("read_nr", "pattern_bc", "bc")

gRNA <- fread("gRNA.txt", sep = ":")
colnames(gRNA) <- c("read_nr", "gRNA")

gRNA_bc_comb <- gRNA_bc_combinations_all_in_one_sequences(gRNA, barcode_final)
write_xlsx(gRNA_bc_comb[[1]], "~/X205SC22120249-Z01-F001/01.RawData/M8/M8_top_one_perc_list.xlsx")
write_xlsx(gRNA_bc_comb[[2]], "~/X205SC22120249-Z01-F001/01.RawData/M8/M8_median_of_top_one_perc_list.xlsx")
write_xlsx(gRNA_bc_comb[[3]], "~/X205SC22120249-Z01-F001/01.RawData/M8/M8_bc_counts_per_gRNA.xlsx")
write.table(gRNA_bc_comb[[4]], "~/X205SC22120249-Z01-F001/01.RawData/M8/M8_all_gRNA_BC_combinations.txt", quote = FALSE, row.names = FALSE, col.names = TRUE)

#M9
setwd("~/X205SC22120249-Z01-F001/01.RawData/M9")
barcode <- fread("barcode.txt", sep = ":")
barcode_cut <- fread("barcode_cut.txt", header = FALSE)

barcode_final <- cbind(barcode, barcode_cut)
colnames(barcode_final) <- c("read_nr", "pattern_bc", "bc")

gRNA <- fread("gRNA.txt", sep = ":")
colnames(gRNA) <- c("read_nr", "gRNA")

gRNA_bc_comb <- gRNA_bc_combinations_all_in_one_sequences(gRNA, barcode_final)
write_xlsx(gRNA_bc_comb[[1]], "~/X205SC22120249-Z01-F001/01.RawData/M9/M9_top_one_perc_list.xlsx")
write_xlsx(gRNA_bc_comb[[2]], "~/X205SC22120249-Z01-F001/01.RawData/M9/M9_median_of_top_one_perc_list.xlsx")
write_xlsx(gRNA_bc_comb[[3]], "~/X205SC22120249-Z01-F001/01.RawData/M9/M9_bc_counts_per_gRNA.xlsx")
write.table(gRNA_bc_comb[[4]], "~/X205SC22120249-Z01-F001/01.RawData/M9/M9_all_gRNA_BC_combinations.txt", quote = FALSE, row.names = FALSE, col.names = TRUE)


#M10
setwd("~/X205SC22120249-Z01-F001/01.RawData/M10")
barcode <- fread("barcode.txt", sep = ":")
barcode_cut <- fread("barcode_cut.txt", header = FALSE)

barcode_final <- cbind(barcode, barcode_cut)
colnames(barcode_final) <- c("read_nr", "pattern_bc", "bc")

gRNA <- fread("gRNA.txt", sep = ":")
colnames(gRNA) <- c("read_nr", "gRNA")

gRNA_bc_comb <- gRNA_bc_combinations_all_in_one_sequences(gRNA, barcode_final)
write_xlsx(gRNA_bc_comb[[1]], "~/X205SC22120249-Z01-F001/01.RawData/M10/M10_top_one_perc_list.xlsx")
write_xlsx(gRNA_bc_comb[[2]], "~/X205SC22120249-Z01-F001/01.RawData/M10/M10_median_of_top_one_perc_list.xlsx")
write_xlsx(gRNA_bc_comb[[3]], "~/X205SC22120249-Z01-F001/01.RawData/M10/M10_bc_counts_per_gRNA.xlsx")
write.table(gRNA_bc_comb[[4]], "~/X205SC22120249-Z01-F001/01.RawData/M10/M10_all_gRNA_BC_combinations.txt", quote = FALSE, row.names = FALSE, col.names = TRUE)


#M11
setwd("~/X205SC22120249-Z01-F001/01.RawData/M11")
barcode <- fread("barcode.txt", sep = ":")
barcode_cut <- fread("barcode_cut.txt", header = FALSE)

barcode_final <- cbind(barcode, barcode_cut)
colnames(barcode_final) <- c("read_nr", "pattern_bc", "bc")

gRNA <- fread("gRNA.txt", sep = ":")
colnames(gRNA) <- c("read_nr", "gRNA")

gRNA_bc_comb <- gRNA_bc_combinations_all_in_one_sequences(gRNA, barcode_final)
write_xlsx(gRNA_bc_comb[[1]], "~/X205SC22120249-Z01-F001/01.RawData/M11/M11_top_one_perc_list.xlsx")
write_xlsx(gRNA_bc_comb[[2]], "~/X205SC22120249-Z01-F001/01.RawData/M11/M11_median_of_top_one_perc_list.xlsx")
write_xlsx(gRNA_bc_comb[[3]], "~/X205SC22120249-Z01-F001/01.RawData/M11/M11_bc_counts_per_gRNA.xlsx")
write.table(gRNA_bc_comb[[4]], "~/X205SC22120249-Z01-F001/01.RawData/M11/M11_all_gRNA_BC_combinations.txt", quote = FALSE, row.names = FALSE, col.names = TRUE)


#M12
setwd("~/X205SC22120249-Z01-F001/01.RawData/M12")
barcode <- fread("barcode.txt", sep = ":")
barcode_cut <- fread("barcode_cut.txt", header = FALSE)

barcode_final <- cbind(barcode, barcode_cut)
colnames(barcode_final) <- c("read_nr", "pattern_bc", "bc")

gRNA <- fread("gRNA.txt", sep = ":")
colnames(gRNA) <- c("read_nr", "gRNA")

gRNA_bc_comb <- gRNA_bc_combinations_all_in_one_sequences(gRNA, barcode_final)
write_xlsx(gRNA_bc_comb[[1]], "~/X205SC22120249-Z01-F001/01.RawData/M12/M12_top_one_perc_list.xlsx")
write_xlsx(gRNA_bc_comb[[2]], "~/X205SC22120249-Z01-F001/01.RawData/M12/M12_median_of_top_one_perc_list.xlsx")
write_xlsx(gRNA_bc_comb[[3]], "~/X205SC22120249-Z01-F001/01.RawData/M12/M12_bc_counts_per_gRNA.xlsx")
write.table(gRNA_bc_comb[[4]], "~/X205SC22120249-Z01-F001/01.RawData/M12/M12_all_gRNA_BC_combinations.txt", quote = FALSE, row.names = FALSE, col.names = TRUE)

#M13
setwd("~/X205SC22120249-Z01-F001/01.RawData/M13")
barcode <- fread("barcode.txt", sep = ":")
barcode_cut <- fread("barcode_cut.txt", header = FALSE)

barcode_final <- cbind(barcode, barcode_cut)
colnames(barcode_final) <- c("read_nr", "pattern_bc", "bc")

gRNA <- fread("gRNA.txt", sep = ":")
colnames(gRNA) <- c("read_nr", "gRNA")

gRNA_bc_comb <- gRNA_bc_combinations_all_in_one_sequences(gRNA, barcode_final)
write_xlsx(gRNA_bc_comb[[1]], "~/X205SC22120249-Z01-F001/01.RawData/M13/M13_top_one_perc_list.xlsx")
write_xlsx(gRNA_bc_comb[[2]], "~/X205SC22120249-Z01-F001/01.RawData/M13/M13_median_of_top_one_perc_list.xlsx")
write_xlsx(gRNA_bc_comb[[3]], "~/X205SC22120249-Z01-F001/01.RawData/M13/M13_bc_counts_per_gRNA.xlsx")
write.table(gRNA_bc_comb[[4]], "~/X205SC22120249-Z01-F001/01.RawData/M13/M13_all_gRNA_BC_combinations.txt", quote = FALSE, row.names = FALSE, col.names = TRUE)


#M14
setwd("~/X205SC22120249-Z01-F001/01.RawData/M14")
barcode <- fread("barcode.txt", sep = ":")
barcode_cut <- fread("barcode_cut.txt", header = FALSE)

barcode_final <- cbind(barcode, barcode_cut)
colnames(barcode_final) <- c("read_nr", "pattern_bc", "bc")

gRNA <- fread("gRNA.txt", sep = ":")
colnames(gRNA) <- c("read_nr", "gRNA")

gRNA_bc_comb <- gRNA_bc_combinations_all_in_one_sequences(gRNA, barcode_final)
write_xlsx(gRNA_bc_comb[[1]], "~/X205SC22120249-Z01-F001/01.RawData/M14/M14_top_one_perc_list.xlsx")
write_xlsx(gRNA_bc_comb[[2]], "~/X205SC22120249-Z01-F001/01.RawData/M14/M14_median_of_top_one_perc_list.xlsx")
write_xlsx(gRNA_bc_comb[[3]], "~/X205SC22120249-Z01-F001/01.RawData/M14/M14_bc_counts_per_gRNA.xlsx")
write.table(gRNA_bc_comb[[4]], "~/X205SC22120249-Z01-F001/01.RawData/M14/M14_all_gRNA_BC_combinations.txt", quote = FALSE, row.names = FALSE, col.names = TRUE)


#M15
setwd("~/X205SC22120249-Z01-F001/01.RawData/M15")
barcode <- fread("barcode.txt", sep = ":")
barcode_cut <- fread("barcode_cut.txt", header = FALSE)

barcode_final <- cbind(barcode, barcode_cut)
colnames(barcode_final) <- c("read_nr", "pattern_bc", "bc")

gRNA <- fread("gRNA.txt", sep = ":")
colnames(gRNA) <- c("read_nr", "gRNA")

gRNA_bc_comb <- gRNA_bc_combinations_all_in_one_sequences(gRNA, barcode_final)
write_xlsx(gRNA_bc_comb[[1]], "~/X205SC22120249-Z01-F001/01.RawData/M15/M15_top_one_perc_list.xlsx")
write_xlsx(gRNA_bc_comb[[2]], "~/X205SC22120249-Z01-F001/01.RawData/M15/M15_median_of_top_one_perc_list.xlsx")
write_xlsx(gRNA_bc_comb[[3]], "~/X205SC22120249-Z01-F001/01.RawData/M15/M15_bc_counts_per_gRNA.xlsx")
write.table(gRNA_bc_comb[[4]], "~/X205SC22120249-Z01-F001/01.RawData/M15/M15_all_gRNA_BC_combinations.txt", quote = FALSE, row.names = FALSE, col.names = TRUE)


#M16
setwd("~/X205SC22120249-Z01-F001/01.RawData/M16")
barcode <- fread("barcode.txt", sep = ":")
barcode_cut <- fread("barcode_cut.txt", header = FALSE)

barcode_final <- cbind(barcode, barcode_cut)
colnames(barcode_final) <- c("read_nr", "pattern_bc", "bc")

gRNA <- fread("gRNA.txt", sep = ":")
colnames(gRNA) <- c("read_nr", "gRNA")

gRNA_bc_comb <- gRNA_bc_combinations_all_in_one_sequences(gRNA, barcode_final)
write_xlsx(gRNA_bc_comb[[1]], "~/X205SC22120249-Z01-F001/01.RawData/M16/M16_top_one_perc_list.xlsx")
write_xlsx(gRNA_bc_comb[[2]], "~/X205SC22120249-Z01-F001/01.RawData/M16/M16_median_of_top_one_perc_list.xlsx")
write_xlsx(gRNA_bc_comb[[3]], "~/X205SC22120249-Z01-F001/01.RawData/M16/M16_bc_counts_per_gRNA.xlsx")
write.table(gRNA_bc_comb[[4]], "~/X205SC22120249-Z01-F001/01.RawData/M16/M16_all_gRNA_BC_combinations.txt", quote = FALSE, row.names = FALSE, col.names = TRUE)

#M17
setwd("~/X205SC22120249-Z01-F001/01.RawData/M17")
barcode <- fread("barcode.txt", sep = ":")
barcode_cut <- fread("barcode_cut.txt", header = FALSE)

barcode_final <- cbind(barcode, barcode_cut)
colnames(barcode_final) <- c("read_nr", "pattern_bc", "bc")

gRNA <- fread("gRNA.txt", sep = ":")
colnames(gRNA) <- c("read_nr", "gRNA")

gRNA_bc_comb <- gRNA_bc_combinations_all_in_one_sequences(gRNA, barcode_final)
write_xlsx(gRNA_bc_comb[[1]], "~/X205SC22120249-Z01-F001/01.RawData/M17/M17_top_one_perc_list.xlsx")
write_xlsx(gRNA_bc_comb[[2]], "~/X205SC22120249-Z01-F001/01.RawData/M17/M17_median_of_top_one_perc_list.xlsx")
write_xlsx(gRNA_bc_comb[[3]], "~/X205SC22120249-Z01-F001/01.RawData/M17/M17_bc_counts_per_gRNA.xlsx")
write.table(gRNA_bc_comb[[4]], "~/X205SC22120249-Z01-F001/01.RawData/M17/M17_all_gRNA_BC_combinations.txt", quote = FALSE, row.names = FALSE, col.names = TRUE)

#M18
setwd("~/X205SC22120249-Z01-F001/01.RawData/M18")
barcode <- fread("barcode.txt", sep = ":")
barcode_cut <- fread("barcode_cut.txt", header = FALSE)

barcode_final <- cbind(barcode, barcode_cut)
colnames(barcode_final) <- c("read_nr", "pattern_bc", "bc")

gRNA <- fread("gRNA.txt", sep = ":")
colnames(gRNA) <- c("read_nr", "gRNA")

gRNA_bc_comb <- gRNA_bc_combinations_all_in_one_sequences(gRNA, barcode_final)
write_xlsx(gRNA_bc_comb[[1]], "~/X205SC22120249-Z01-F001/01.RawData/M18/M18_top_one_perc_list.xlsx")
write_xlsx(gRNA_bc_comb[[2]], "~/X205SC22120249-Z01-F001/01.RawData/M18/M18_median_of_top_one_perc_list.xlsx")
write_xlsx(gRNA_bc_comb[[3]], "~/X205SC22120249-Z01-F001/01.RawData/M18/M18_bc_counts_per_gRNA.xlsx")
write.table(gRNA_bc_comb[[4]], "~/X205SC22120249-Z01-F001/01.RawData/M18/M18_all_gRNA_BC_combinations.txt", quote = FALSE, row.names = FALSE, col.names = TRUE)

#M19
setwd("~/X205SC22120249-Z01-F001/01.RawData/M19")
barcode <- fread("barcode.txt", sep = ":")
barcode_cut <- fread("barcode_cut.txt", header = FALSE)

barcode_final <- cbind(barcode, barcode_cut)
colnames(barcode_final) <- c("read_nr", "pattern_bc", "bc")

gRNA <- fread("gRNA.txt", sep = ":")
colnames(gRNA) <- c("read_nr", "gRNA")

gRNA_bc_comb <- gRNA_bc_combinations_all_in_one_sequences(gRNA, barcode_final)
write_xlsx(gRNA_bc_comb[[1]], "~/X205SC22120249-Z01-F001/01.RawData/M19/M19_top_one_perc_list.xlsx")
write_xlsx(gRNA_bc_comb[[2]], "~/X205SC22120249-Z01-F001/01.RawData/M19/M19_median_of_top_one_perc_list.xlsx")
write_xlsx(gRNA_bc_comb[[3]], "~/X205SC22120249-Z01-F001/01.RawData/M19/M19_bc_counts_per_gRNA.xlsx")
write.table(gRNA_bc_comb[[4]], "~/X205SC22120249-Z01-F001/01.RawData/M19/M19_all_gRNA_BC_combinations.txt", quote = FALSE, row.names = FALSE, col.names = TRUE)

#M20
setwd("~/X205SC22120249-Z01-F001/01.RawData/M20")
barcode <- fread("barcode.txt", sep = ":")
barcode_cut <- fread("barcode_cut.txt", header = FALSE)

barcode_final <- cbind(barcode, barcode_cut)
colnames(barcode_final) <- c("read_nr", "pattern_bc", "bc")

gRNA <- fread("gRNA.txt", sep = ":")
colnames(gRNA) <- c("read_nr", "gRNA")

gRNA_bc_comb <- gRNA_bc_combinations_all_in_one_sequences(gRNA, barcode_final)
write_xlsx(gRNA_bc_comb[[1]], "~/X205SC22120249-Z01-F001/01.RawData/M20/M20_top_one_perc_list.xlsx")
write_xlsx(gRNA_bc_comb[[2]], "~/X205SC22120249-Z01-F001/01.RawData/M20/M20_median_of_top_one_perc_list.xlsx")
write_xlsx(gRNA_bc_comb[[3]], "~/X205SC22120249-Z01-F001/01.RawData/M20/M20_bc_counts_per_gRNA.xlsx")
write.table(gRNA_bc_comb[[4]], "~/X205SC22120249-Z01-F001/01.RawData/M20/M20_all_gRNA_BC_combinations.txt", quote = FALSE, row.names = FALSE, col.names = TRUE)

#M21
setwd("~/X205SC22120249-Z01-F001/01.RawData/M21")
barcode <- fread("barcode.txt", sep = ":")
barcode_cut <- fread("barcode_cut.txt", header = FALSE)

barcode_final <- cbind(barcode, barcode_cut)
colnames(barcode_final) <- c("read_nr", "pattern_bc", "bc")

gRNA <- fread("gRNA.txt", sep = ":")
colnames(gRNA) <- c("read_nr", "gRNA")

gRNA_bc_comb <- gRNA_bc_combinations_all_in_one_sequences(gRNA, barcode_final)
write_xlsx(gRNA_bc_comb[[1]], "~/X205SC22120249-Z01-F001/01.RawData/M21/M21_top_one_perc_list.xlsx")
write_xlsx(gRNA_bc_comb[[2]], "~/X205SC22120249-Z01-F001/01.RawData/M21/M21_median_of_top_one_perc_list.xlsx")
write_xlsx(gRNA_bc_comb[[3]], "~/X205SC22120249-Z01-F001/01.RawData/M21/M21_bc_counts_per_gRNA.xlsx")
write.table(gRNA_bc_comb[[4]], "~/X205SC22120249-Z01-F001/01.RawData/M21/M21_all_gRNA_BC_combinations.txt", quote = FALSE, row.names = FALSE, col.names = TRUE)

#M22
setwd("~/X205SC22120249-Z01-F001/01.RawData/M22")
barcode <- fread("barcode.txt", sep = ":")
barcode_cut <- fread("barcode_cut.txt", header = FALSE)

barcode_final <- cbind(barcode, barcode_cut)
colnames(barcode_final) <- c("read_nr", "pattern_bc", "bc")

gRNA <- fread("gRNA.txt", sep = ":")
colnames(gRNA) <- c("read_nr", "gRNA")

gRNA_bc_comb <- gRNA_bc_combinations_all_in_one_sequences(gRNA, barcode_final)
write_xlsx(gRNA_bc_comb[[1]], "~/X205SC22120249-Z01-F001/01.RawData/M22/M22_top_one_perc_list.xlsx")
write_xlsx(gRNA_bc_comb[[2]], "~/X205SC22120249-Z01-F001/01.RawData/M22/M22_median_of_top_one_perc_list.xlsx")
write_xlsx(gRNA_bc_comb[[3]], "~/X205SC22120249-Z01-F001/01.RawData/M22/M22_bc_counts_per_gRNA.xlsx")
write.table(gRNA_bc_comb[[4]], "~/X205SC22120249-Z01-F001/01.RawData/M22/M22_all_gRNA_BC_combinations.txt", quote = FALSE, row.names = FALSE, col.names = TRUE)

#M23
setwd("~/X205SC22120249-Z01-F001/01.RawData/M23")
barcode <- fread("barcode.txt", sep = ":")
barcode_cut <- fread("barcode_cut.txt", header = FALSE)

barcode_final <- cbind(barcode, barcode_cut)
colnames(barcode_final) <- c("read_nr", "pattern_bc", "bc")

gRNA <- fread("gRNA.txt", sep = ":")
colnames(gRNA) <- c("read_nr", "gRNA")

gRNA_bc_comb <- gRNA_bc_combinations_all_in_one_sequences(gRNA, barcode_final)
write_xlsx(gRNA_bc_comb[[1]], "~/X205SC22120249-Z01-F001/01.RawData/M23/M23_top_one_perc_list.xlsx")
write_xlsx(gRNA_bc_comb[[2]], "~/X205SC22120249-Z01-F001/01.RawData/M23/M23_median_of_top_one_perc_list.xlsx")
write_xlsx(gRNA_bc_comb[[3]], "~/X205SC22120249-Z01-F001/01.RawData/M23/M23_bc_counts_per_gRNA.xlsx")
write.table(gRNA_bc_comb[[4]], "~/X205SC22120249-Z01-F001/01.RawData/M23/M23_all_gRNA_BC_combinations.txt", quote = FALSE, row.names = FALSE, col.names = TRUE)

#M24
setwd("~/X205SC22120249-Z01-F001/01.RawData/M24")
barcode <- fread("barcode.txt", sep = ":")
barcode_cut <- fread("barcode_cut.txt", header = FALSE)

barcode_final <- cbind(barcode, barcode_cut)
colnames(barcode_final) <- c("read_nr", "pattern_bc", "bc")

gRNA <- fread("gRNA.txt", sep = ":")
colnames(gRNA) <- c("read_nr", "gRNA")

gRNA_bc_comb <- gRNA_bc_combinations_all_in_one_sequences(gRNA, barcode_final)
write_xlsx(gRNA_bc_comb[[1]], "~/X205SC22120249-Z01-F001/01.RawData/M24/M24_top_one_perc_list.xlsx")
write_xlsx(gRNA_bc_comb[[2]], "~/X205SC22120249-Z01-F001/01.RawData/M24/M24_median_of_top_one_perc_list.xlsx")
write_xlsx(gRNA_bc_comb[[3]], "~/X205SC22120249-Z01-F001/01.RawData/M24/M24_bc_counts_per_gRNA.xlsx")
write.table(gRNA_bc_comb[[4]], "~/X205SC22120249-Z01-F001/01.RawData/M24/M24_all_gRNA_BC_combinations.txt", quote = FALSE, row.names = FALSE, col.names = TRUE)

#M25
setwd("~/X205SC22120249-Z01-F001/01.RawData/M25")
barcode <- fread("barcode.txt", sep = ":")
barcode_cut <- fread("barcode_cut.txt", header = FALSE)

barcode_final <- cbind(barcode, barcode_cut)
colnames(barcode_final) <- c("read_nr", "pattern_bc", "bc")

gRNA <- fread("gRNA.txt", sep = ":")
colnames(gRNA) <- c("read_nr", "gRNA")

gRNA_bc_comb <- gRNA_bc_combinations_all_in_one_sequences(gRNA, barcode_final)
write_xlsx(gRNA_bc_comb[[1]], "~/X205SC22120249-Z01-F001/01.RawData/M25/M25_top_one_perc_list.xlsx")
write_xlsx(gRNA_bc_comb[[2]], "~/X205SC22120249-Z01-F001/01.RawData/M25/M25_median_of_top_one_perc_list.xlsx")
write_xlsx(gRNA_bc_comb[[3]], "~/X205SC22120249-Z01-F001/01.RawData/M25/M25_bc_counts_per_gRNA.xlsx")
write.table(gRNA_bc_comb[[4]], "~/X205SC22120249-Z01-F001/01.RawData/M25/M25_all_gRNA_BC_combinations.txt", quote = FALSE, row.names = FALSE, col.names = TRUE)

#M26
setwd("~/X205SC22120249-Z01-F001/01.RawData/M26")
barcode <- fread("barcode.txt", sep = ":")
barcode_cut <- fread("barcode_cut.txt", header = FALSE)

barcode_final <- cbind(barcode, barcode_cut)
colnames(barcode_final) <- c("read_nr", "pattern_bc", "bc")

gRNA <- fread("gRNA.txt", sep = ":")
colnames(gRNA) <- c("read_nr", "gRNA")

gRNA_bc_comb <- gRNA_bc_combinations_all_in_one_sequences(gRNA, barcode_final)
write_xlsx(gRNA_bc_comb[[1]], "~/X205SC22120249-Z01-F001/01.RawData/M26/M26_top_one_perc_list.xlsx")
write_xlsx(gRNA_bc_comb[[2]], "~/X205SC22120249-Z01-F001/01.RawData/M26/M26_median_of_top_one_perc_list.xlsx")
write_xlsx(gRNA_bc_comb[[3]], "~/X205SC22120249-Z01-F001/01.RawData/M26/M26_bc_counts_per_gRNA.xlsx")
write.table(gRNA_bc_comb[[4]], "~/X205SC22120249-Z01-F001/01.RawData/M26/M26_all_gRNA_BC_combinations.txt", quote = FALSE, row.names = FALSE, col.names = TRUE)


#M27
setwd("~/X205SC22120249-Z01-F001/01.RawData/M27")
barcode <- fread("barcode.txt", sep = ":")
barcode_cut <- fread("barcode_cut.txt", header = FALSE)

barcode_final <- cbind(barcode, barcode_cut)
colnames(barcode_final) <- c("read_nr", "pattern_bc", "bc")

gRNA <- fread("gRNA.txt", sep = ":")
colnames(gRNA) <- c("read_nr", "gRNA")

gRNA_bc_comb <- gRNA_bc_combinations_all_in_one_sequences(gRNA, barcode_final)
write_xlsx(gRNA_bc_comb[[1]], "~/X205SC22120249-Z01-F001/01.RawData/M27/M27_top_one_perc_list.xlsx")
write_xlsx(gRNA_bc_comb[[2]], "~/X205SC22120249-Z01-F001/01.RawData/M27/M27_median_of_top_one_perc_list.xlsx")
write_xlsx(gRNA_bc_comb[[3]], "~/X205SC22120249-Z01-F001/01.RawData/M27/M27_bc_counts_per_gRNA.xlsx")
write.table(gRNA_bc_comb[[4]], "~/X205SC22120249-Z01-F001/01.RawData/M27/M27_all_gRNA_BC_combinations.txt", quote = FALSE, row.names = FALSE, col.names = TRUE)

#M28
setwd("~/X205SC22120249-Z01-F001/01.RawData/M28")
barcode <- fread("barcode.txt", sep = ":")
barcode_cut <- fread("barcode_cut.txt", header = FALSE)

barcode_final <- cbind(barcode, barcode_cut)
colnames(barcode_final) <- c("read_nr", "pattern_bc", "bc")

gRNA <- fread("gRNA.txt", sep = ":")
colnames(gRNA) <- c("read_nr", "gRNA")

gRNA_bc_comb <- gRNA_bc_combinations_all_in_one_sequences(gRNA, barcode_final)
write_xlsx(gRNA_bc_comb[[1]], "~/X205SC22120249-Z01-F001/01.RawData/M28/M28_top_one_perc_list.xlsx")
write_xlsx(gRNA_bc_comb[[2]], "~/X205SC22120249-Z01-F001/01.RawData/M28/M28_median_of_top_one_perc_list.xlsx")
write_xlsx(gRNA_bc_comb[[3]], "~/X205SC22120249-Z01-F001/01.RawData/M28/M28_bc_counts_per_gRNA.xlsx")
write.table(gRNA_bc_comb[[4]], "~/X205SC22120249-Z01-F001/01.RawData/M28/M28_all_gRNA_BC_combinations.txt", quote = FALSE, row.names = FALSE, col.names = TRUE)

#M29
setwd("~/X205SC22120249-Z01-F001/01.RawData/M29")
barcode <- fread("barcode.txt", sep = ":")
barcode_cut <- fread("barcode_cut.txt", header = FALSE)

barcode_final <- cbind(barcode, barcode_cut)
colnames(barcode_final) <- c("read_nr", "pattern_bc", "bc")

gRNA <- fread("gRNA.txt", sep = ":")
colnames(gRNA) <- c("read_nr", "gRNA")

gRNA_bc_comb <- gRNA_bc_combinations_all_in_one_sequences(gRNA, barcode_final)
write_xlsx(gRNA_bc_comb[[1]], "~/X205SC22120249-Z01-F001/01.RawData/M29/M29_top_one_perc_list.xlsx")
write_xlsx(gRNA_bc_comb[[2]], "~/X205SC22120249-Z01-F001/01.RawData/M29/M29_median_of_top_one_perc_list.xlsx")
write_xlsx(gRNA_bc_comb[[3]], "~/X205SC22120249-Z01-F001/01.RawData/M29/M29_bc_counts_per_gRNA.xlsx")
write.table(gRNA_bc_comb[[4]], "~/X205SC22120249-Z01-F001/01.RawData/M29/M29_all_gRNA_BC_combinations.txt", quote = FALSE, row.names = FALSE, col.names = TRUE)

#M30
setwd("~/X205SC22120249-Z01-F001/01.RawData/M30")
barcode <- fread("barcode.txt", sep = ":")
barcode_cut <- fread("barcode_cut.txt", header = FALSE)

barcode_final <- cbind(barcode, barcode_cut)
colnames(barcode_final) <- c("read_nr", "pattern_bc", "bc")

gRNA <- fread("gRNA.txt", sep = ":")
colnames(gRNA) <- c("read_nr", "gRNA")

gRNA_bc_comb <- gRNA_bc_combinations_all_in_one_sequences(gRNA, barcode_final)
write_xlsx(gRNA_bc_comb[[1]], "~/X205SC22120249-Z01-F001/01.RawData/M30/M30_top_one_perc_list.xlsx")
write_xlsx(gRNA_bc_comb[[2]], "~/X205SC22120249-Z01-F001/01.RawData/M30/M30_median_of_top_one_perc_list.xlsx")
write_xlsx(gRNA_bc_comb[[3]], "~/X205SC22120249-Z01-F001/01.RawData/M30/M30_bc_counts_per_gRNA.xlsx")
write.table(gRNA_bc_comb[[4]], "~/X205SC22120249-Z01-F001/01.RawData/M30/M30_all_gRNA_BC_combinations.txt", quote = FALSE, row.names = FALSE, col.names = TRUE)


#M31
setwd("~/X205SC22120249-Z01-F002/01.RawData/M31")
barcode <- fread("barcode.txt", sep = ":")
barcode_cut <- fread("barcode_cut.txt", header = FALSE)

barcode_final <- cbind(barcode, barcode_cut)
colnames(barcode_final) <- c("read_nr", "pattern_bc", "bc")

gRNA <- fread("gRNA.txt", sep = ":")
colnames(gRNA) <- c("read_nr", "gRNA")

gRNA_bc_comb <- gRNA_bc_combinations_all_in_one_sequences(gRNA, barcode_final)
write_xlsx(gRNA_bc_comb[[1]], "~/X205SC22120249-Z01-F002/01.RawData/M31/M31_top_one_perc_list.xlsx")
write_xlsx(gRNA_bc_comb[[2]], "~/X205SC22120249-Z01-F002/01.RawData/M31/M31_median_of_top_one_perc_list.xlsx")
write_xlsx(gRNA_bc_comb[[3]], "~/X205SC22120249-Z01-F002/01.RawData/M31/M31_bc_counts_per_gRNA.xlsx")
write.table(gRNA_bc_comb[[4]], "~/X205SC22120249-Z01-F002/01.RawData/M31/M31_all_gRNA_BC_combinations.txt", quote = FALSE, row.names = FALSE, col.names = TRUE)


#M32
setwd("~/X205SC22120249-Z01-F002/01.RawData/M32")
barcode <- fread("barcode.txt", sep = ":")
barcode_cut <- fread("barcode_cut.txt", header = FALSE)

barcode_final <- cbind(barcode, barcode_cut)
colnames(barcode_final) <- c("read_nr", "pattern_bc", "bc")

gRNA <- fread("gRNA.txt", sep = ":")
colnames(gRNA) <- c("read_nr", "gRNA")

gRNA_bc_comb <- gRNA_bc_combinations_all_in_one_sequences(gRNA, barcode_final)
write_xlsx(gRNA_bc_comb[[1]], "~/X205SC22120249-Z01-F002/01.RawData/M32/M32_top_one_perc_list.xlsx")
write_xlsx(gRNA_bc_comb[[2]], "~/X205SC22120249-Z01-F002/01.RawData/M32/M32_median_of_top_one_perc_list.xlsx")
write_xlsx(gRNA_bc_comb[[3]], "~/X205SC22120249-Z01-F002/01.RawData/M32/M32_bc_counts_per_gRNA.xlsx")
write.table(gRNA_bc_comb[[4]], "~/X205SC22120249-Z01-F002/01.RawData/M32/M32_all_gRNA_BC_combinations.txt", quote = FALSE, row.names = FALSE, col.names = TRUE)


#M33
setwd("~/X205SC22120249-Z01-F001/01.RawData/M33")
barcode <- fread("barcode.txt", sep = ":")
barcode_cut <- fread("barcode_cut.txt", header = FALSE)

barcode_final <- cbind(barcode, barcode_cut)
colnames(barcode_final) <- c("read_nr", "pattern_bc", "bc")

gRNA <- fread("gRNA.txt", sep = ":")
colnames(gRNA) <- c("read_nr", "gRNA")

gRNA_bc_comb <- gRNA_bc_combinations_all_in_one_sequences(gRNA, barcode_final)
write_xlsx(gRNA_bc_comb[[1]], "~/X205SC22120249-Z01-F001/01.RawData/M33/M33_top_one_perc_list.xlsx")
write_xlsx(gRNA_bc_comb[[2]], "~/X205SC22120249-Z01-F001/01.RawData/M33/M33_median_of_top_one_perc_list.xlsx")
write_xlsx(gRNA_bc_comb[[3]], "~/X205SC22120249-Z01-F001/01.RawData/M33/M33_bc_counts_per_gRNA.xlsx")
write.table(gRNA_bc_comb[[4]], "~/X205SC22120249-Z01-F001/01.RawData/M33/M33_all_gRNA_BC_combinations.txt", quote = FALSE, row.names = FALSE, col.names = TRUE)

#M34
setwd("~/X205SC22120249-Z01-F002/01.RawData/M34")
barcode <- fread("barcode.txt", sep = ":")
barcode_cut <- fread("barcode_cut.txt", header = FALSE)

barcode_final <- cbind(barcode, barcode_cut)
colnames(barcode_final) <- c("read_nr", "pattern_bc", "bc")

gRNA <- fread("gRNA.txt", sep = ":")
colnames(gRNA) <- c("read_nr", "gRNA")

gRNA_bc_comb <- gRNA_bc_combinations_all_in_one_sequences(gRNA, barcode_final)
write_xlsx(gRNA_bc_comb[[1]], "~/X205SC22120249-Z01-F002/01.RawData/M34/M34_top_one_perc_list.xlsx")
write_xlsx(gRNA_bc_comb[[2]], "~/X205SC22120249-Z01-F002/01.RawData/M34/M34_median_of_top_one_perc_list.xlsx")
write_xlsx(gRNA_bc_comb[[3]], "~/X205SC22120249-Z01-F002/01.RawData/M34/M34_bc_counts_per_gRNA.xlsx")
write.table(gRNA_bc_comb[[4]], "~/X205SC22120249-Z01-F002/01.RawData/M34/M34_all_gRNA_BC_combinations.txt", quote = FALSE, row.names = FALSE, col.names = TRUE)

#M35
setwd("~/X205SC22120249-Z01-F002/01.RawData/M35")
barcode <- fread("barcode.txt", sep = ":")
barcode_cut <- fread("barcode_cut.txt", header = FALSE)

barcode_final <- cbind(barcode, barcode_cut)
colnames(barcode_final) <- c("read_nr", "pattern_bc", "bc")

gRNA <- fread("gRNA.txt", sep = ":")
colnames(gRNA) <- c("read_nr", "gRNA")

gRNA_bc_comb <- gRNA_bc_combinations_all_in_one_sequences(gRNA, barcode_final)
write_xlsx(gRNA_bc_comb[[1]], "~/X205SC22120249-Z01-F002/01.RawData/M35/M35_top_one_perc_list.xlsx")
write_xlsx(gRNA_bc_comb[[2]], "~/X205SC22120249-Z01-F002/01.RawData/M35/M35_median_of_top_one_perc_list.xlsx")
write_xlsx(gRNA_bc_comb[[3]], "~/X205SC22120249-Z01-F002/01.RawData/M35/M35_bc_counts_per_gRNA.xlsx")
write.table(gRNA_bc_comb[[4]], "~/X205SC22120249-Z01-F002/01.RawData/M35/M35_all_gRNA_BC_combinations.txt", quote = FALSE, row.names = FALSE, col.names = TRUE)

#M36
setwd("~/X205SC22120249-Z01-F002/01.RawData/M36")
barcode <- fread("barcode.txt", sep = ":")
barcode_cut <- fread("barcode_cut.txt", header = FALSE)

barcode_final <- cbind(barcode, barcode_cut)
colnames(barcode_final) <- c("read_nr", "pattern_bc", "bc")

gRNA <- fread("gRNA.txt", sep = ":")
colnames(gRNA) <- c("read_nr", "gRNA")

gRNA_bc_comb <- gRNA_bc_combinations_all_in_one_sequences(gRNA, barcode_final)
write_xlsx(gRNA_bc_comb[[1]], "~/X205SC22120249-Z01-F002/01.RawData/M36/M36_top_one_perc_list.xlsx")
write_xlsx(gRNA_bc_comb[[2]], "~/X205SC22120249-Z01-F002/01.RawData/M36/M36_median_of_top_one_perc_list.xlsx")
write_xlsx(gRNA_bc_comb[[3]], "~/X205SC22120249-Z01-F002/01.RawData/M36/M36_bc_counts_per_gRNA.xlsx")
write.table(gRNA_bc_comb[[4]], "~/X205SC22120249-Z01-F002/01.RawData/M36/M36_all_gRNA_BC_combinations.txt", quote = FALSE, row.names = FALSE, col.names = TRUE)


#M37
setwd("~/X205SC22120249-Z01-F001/01.RawData/M37")
barcode <- fread("barcode.txt", sep = ":")
barcode_cut <- fread("barcode_cut.txt", header = FALSE)

barcode_final <- cbind(barcode, barcode_cut)
colnames(barcode_final) <- c("read_nr", "pattern_bc", "bc")

gRNA <- fread("gRNA.txt", sep = ":")
colnames(gRNA) <- c("read_nr", "gRNA")

gRNA_bc_comb <- gRNA_bc_combinations_all_in_one_sequences(gRNA, barcode_final)
write_xlsx(gRNA_bc_comb[[1]], "~/X205SC22120249-Z01-F001/01.RawData/M37/M37_top_one_perc_list.xlsx")
write_xlsx(gRNA_bc_comb[[2]], "~/X205SC22120249-Z01-F001/01.RawData/M37/M37_median_of_top_one_perc_list.xlsx")
write_xlsx(gRNA_bc_comb[[3]], "~/X205SC22120249-Z01-F001/01.RawData/M37/M37_bc_counts_per_gRNA.xlsx")
write.table(gRNA_bc_comb[[4]], "~/X205SC22120249-Z01-F001/01.RawData/M37/M37_all_gRNA_BC_combinations.txt", quote = FALSE, row.names = FALSE, col.names = TRUE)

#M38
setwd("~/X205SC22120249-Z01-F002/01.RawData/M38")
barcode <- fread("barcode.txt", sep = ":")
barcode_cut <- fread("barcode_cut.txt", header = FALSE)

barcode_final <- cbind(barcode, barcode_cut)
colnames(barcode_final) <- c("read_nr", "pattern_bc", "bc")

gRNA <- fread("gRNA.txt", sep = ":")
colnames(gRNA) <- c("read_nr", "gRNA")

gRNA_bc_comb <- gRNA_bc_combinations_all_in_one_sequences(gRNA, barcode_final)
write_xlsx(gRNA_bc_comb[[1]], "~/X205SC22120249-Z01-F002/01.RawData/M38/M38_top_one_perc_list.xlsx")
write_xlsx(gRNA_bc_comb[[2]], "~/X205SC22120249-Z01-F002/01.RawData/M38/M38_median_of_top_one_perc_list.xlsx")
write_xlsx(gRNA_bc_comb[[3]], "~/X205SC22120249-Z01-F002/01.RawData/M38/M38_bc_counts_per_gRNA.xlsx")
write.table(gRNA_bc_comb[[4]], "~/X205SC22120249-Z01-F002/01.RawData/M38/M38_all_gRNA_BC_combinations.txt", quote = FALSE, row.names = FALSE, col.names = TRUE)


#M39
setwd("~/X205SC22120249-Z01-F001/01.RawData/M39")
barcode <- fread("barcode.txt", sep = ":")
barcode_cut <- fread("barcode_cut.txt", header = FALSE)

barcode_final <- cbind(barcode, barcode_cut)
colnames(barcode_final) <- c("read_nr", "pattern_bc", "bc")

gRNA <- fread("gRNA.txt", sep = ":")
colnames(gRNA) <- c("read_nr", "gRNA")

gRNA_bc_comb <- gRNA_bc_combinations_all_in_one_sequences(gRNA, barcode_final)
write_xlsx(gRNA_bc_comb[[1]], "~/X205SC22120249-Z01-F001/01.RawData/M39/M39_top_one_perc_list.xlsx")
write_xlsx(gRNA_bc_comb[[2]], "~/X205SC22120249-Z01-F001/01.RawData/M39/M39_median_of_top_one_perc_list.xlsx")
write_xlsx(gRNA_bc_comb[[3]], "~/X205SC22120249-Z01-F001/01.RawData/M39/M39_bc_counts_per_gRNA.xlsx")
write.table(gRNA_bc_comb[[4]], "~/X205SC22120249-Z01-F001/01.RawData/M39/M39_all_gRNA_BC_combinations.txt", quote = FALSE, row.names = FALSE, col.names = TRUE)

#M40
setwd("~/X205SC22120249-Z01-F001/01.RawData/M40")
barcode <- fread("barcode.txt", sep = ":")
barcode_cut <- fread("barcode_cut.txt", header = FALSE)

barcode_final <- cbind(barcode, barcode_cut)
colnames(barcode_final) <- c("read_nr", "pattern_bc", "bc")

gRNA <- fread("gRNA.txt", sep = ":")
colnames(gRNA) <- c("read_nr", "gRNA")

gRNA_bc_comb <- gRNA_bc_combinations_all_in_one_sequences(gRNA, barcode_final)
write_xlsx(gRNA_bc_comb[[1]], "~/X205SC22120249-Z01-F001/01.RawData/M40/M40_top_one_perc_list.xlsx")
write_xlsx(gRNA_bc_comb[[2]], "~/X205SC22120249-Z01-F001/01.RawData/M40/M40_median_of_top_one_perc_list.xlsx")
write_xlsx(gRNA_bc_comb[[3]], "~/X205SC22120249-Z01-F001/01.RawData/M40/M40_bc_counts_per_gRNA.xlsx")
write.table(gRNA_bc_comb[[4]], "~/X205SC22120249-Z01-F001/01.RawData/M40/M40_all_gRNA_BC_combinations.txt", quote = FALSE, row.names = FALSE, col.names = TRUE)

#M41
setwd("~/X205SC22120249-Z01-F001/01.RawData/M41")
barcode <- fread("barcode.txt", sep = ":")
barcode_cut <- fread("barcode_cut.txt", header = FALSE)

barcode_final <- cbind(barcode, barcode_cut)
colnames(barcode_final) <- c("read_nr", "pattern_bc", "bc")

gRNA <- fread("gRNA.txt", sep = ":")
colnames(gRNA) <- c("read_nr", "gRNA")

gRNA_bc_comb <- gRNA_bc_combinations_all_in_one_sequences(gRNA, barcode_final)
write_xlsx(gRNA_bc_comb[[1]], "~/X205SC22120249-Z01-F001/01.RawData/M41/M41_top_one_perc_list.xlsx")
write_xlsx(gRNA_bc_comb[[2]], "~/X205SC22120249-Z01-F001/01.RawData/M41/M41_median_of_top_one_perc_list.xlsx")
write_xlsx(gRNA_bc_comb[[3]], "~/X205SC22120249-Z01-F001/01.RawData/M41/M41_bc_counts_per_gRNA.xlsx")
write.table(gRNA_bc_comb[[4]], "~/X205SC22120249-Z01-F001/01.RawData/M41/M41_all_gRNA_BC_combinations.txt", quote = FALSE, row.names = FALSE, col.names = TRUE)

#M42
setwd("~/X205SC22120249-Z01-F001/01.RawData/M42")
barcode <- fread("barcode.txt", sep = ":")
barcode_cut <- fread("barcode_cut.txt", header = FALSE)

barcode_final <- cbind(barcode, barcode_cut)
colnames(barcode_final) <- c("read_nr", "pattern_bc", "bc")

gRNA <- fread("gRNA.txt", sep = ":")
colnames(gRNA) <- c("read_nr", "gRNA")

gRNA_bc_comb <- gRNA_bc_combinations_all_in_one_sequences(gRNA, barcode_final)
write_xlsx(gRNA_bc_comb[[1]], "~/X205SC22120249-Z01-F001/01.RawData/M42/M42_top_one_perc_list.xlsx")
write_xlsx(gRNA_bc_comb[[2]], "~/X205SC22120249-Z01-F001/01.RawData/M42/M42_median_of_top_one_perc_list.xlsx")
write_xlsx(gRNA_bc_comb[[3]], "~/X205SC22120249-Z01-F001/01.RawData/M42/M42_bc_counts_per_gRNA.xlsx")
write.table(gRNA_bc_comb[[4]], "~/X205SC22120249-Z01-F001/01.RawData/M42/M42_all_gRNA_BC_combinations.txt", quote = FALSE, row.names = FALSE, col.names = TRUE)

#M44
setwd("~/X205SC22120249-Z01-F003/01.RawData/M44")
barcode <- fread("barcode.txt", sep = ":")
barcode_cut <- fread("barcode_cut.txt", header = FALSE)

barcode_final <- cbind(barcode, barcode_cut)
colnames(barcode_final) <- c("read_nr", "pattern_bc", "bc")

gRNA <- fread("gRNA.txt", sep = ":")
colnames(gRNA) <- c("read_nr", "gRNA")

gRNA_bc_comb <- gRNA_bc_combinations_all_in_one_sequences(gRNA, barcode_final)
write_xlsx(gRNA_bc_comb[[1]], "~/X205SC22120249-Z01-F003/01.RawData/M44/M44_top_one_perc_list.xlsx")
write_xlsx(gRNA_bc_comb[[2]], "~/X205SC22120249-Z01-F003/01.RawData/M44/M44_median_of_top_one_perc_list.xlsx")
write_xlsx(gRNA_bc_comb[[3]], "~/X205SC22120249-Z01-F003/01.RawData/M44/M44_bc_counts_per_gRNA.xlsx")
write.table(gRNA_bc_comb[[4]], "~/X205SC22120249-Z01-F003/01.RawData/M44/M44_all_gRNA_BC_combinations.txt", quote = FALSE, row.names = FALSE, col.names = TRUE)

#M45
setwd("~/X205SC22120249-Z01-F003/01.RawData/M45")
barcode <- fread("barcode.txt", sep = ":")
barcode_cut <- fread("barcode_cut.txt", header = FALSE)

barcode_final <- cbind(barcode, barcode_cut)
colnames(barcode_final) <- c("read_nr", "pattern_bc", "bc")

gRNA <- fread("gRNA.txt", sep = ":")
colnames(gRNA) <- c("read_nr", "gRNA")

gRNA_bc_comb <- gRNA_bc_combinations_all_in_one_sequences(gRNA, barcode_final)
write_xlsx(gRNA_bc_comb[[1]], "~/X205SC22120249-Z01-F003/01.RawData/M45/M45_top_one_perc_list.xlsx")
write_xlsx(gRNA_bc_comb[[2]], "~/X205SC22120249-Z01-F003/01.RawData/M45/M45_median_of_top_one_perc_list.xlsx")
write_xlsx(gRNA_bc_comb[[3]], "~/X205SC22120249-Z01-F003/01.RawData/M45/M45_bc_counts_per_gRNA.xlsx")
write.table(gRNA_bc_comb[[4]], "~/X205SC22120249-Z01-F003/01.RawData/M45/M45_all_gRNA_BC_combinations.txt", quote = FALSE, row.names = FALSE, col.names = TRUE)

#M46
setwd("~/X205SC22120249-Z01-F003/01.RawData/M46")
barcode <- fread("barcode.txt", sep = ":")
barcode_cut <- fread("barcode_cut.txt", header = FALSE)

barcode_final <- cbind(barcode, barcode_cut)
colnames(barcode_final) <- c("read_nr", "pattern_bc", "bc")

gRNA <- fread("gRNA.txt", sep = ":")
colnames(gRNA) <- c("read_nr", "gRNA")

gRNA_bc_comb <- gRNA_bc_combinations_all_in_one_sequences(gRNA, barcode_final)
write_xlsx(gRNA_bc_comb[[1]], "~/X205SC22120249-Z01-F003/01.RawData/M46/M46_top_one_perc_list.xlsx")
write_xlsx(gRNA_bc_comb[[2]], "~/X205SC22120249-Z01-F003/01.RawData/M46/M46_median_of_top_one_perc_list.xlsx")
write_xlsx(gRNA_bc_comb[[3]], "~/X205SC22120249-Z01-F003/01.RawData/M46/M46_bc_counts_per_gRNA.xlsx")
write.table(gRNA_bc_comb[[4]], "~/X205SC22120249-Z01-F003/01.RawData/M46/M46_all_gRNA_BC_combinations.txt", quote = FALSE, row.names = FALSE, col.names = TRUE)

###### merge all counts
plasmid_bc_counts <- read_xlsx("~/Plasmid/Plasmid_bc_counts_per_gRNA.xlsx")
plasmid_top_one_perc <- read_xlsx("~/Plasmid/Plasmid_top_one_perc_list.xlsx")
plasmid_median_of_top <- read_xlsx("~/Plasmid/Plasmid_median_of_top_one_perc_list.xlsx")
plasmid_all_combinations <- read.table("/Users/jasmine/Documents/Projekte/UKH_Seq/CRISPR_Screen_Manish/barcode_analysis/new_analysis_with_cutoff_10_perc_of_mdeian_from_top_one_perc/Plasmid_all_gRNA_BC_combinations.txt", header = TRUE)
colnames(plasmid_bc_counts) <- c("sgRNA","plasmid_bc_counts")
colnames(plasmid_top_one_perc) <- c("sgRNA","plasmid_top_one_perc")
colnames(plasmid_median_of_top) <- c("sgRNA","plasmid_median_of_top")

M1_bc_counts <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M1/M1_bc_counts_per_gRNA.xlsx")
M1_top_one_perc <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M1/M1_top_one_perc_list.xlsx")
M1_median_of_top <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M1/M1_median_of_top_one_perc_list.xlsx")
M1_all_combinations <- read.table("~/X205SC22120249-Z01-F001/01.RawData/M1/M1_all_gRNA_BC_combinations.txt", header = TRUE)
colnames(M1_bc_counts) <- c("sgRNA","M1_bc_counts")
colnames(M1_top_one_perc) <- c("sgRNA","M1_top_one_perc")
colnames(M1_median_of_top) <- c("sgRNA","M1_median_of_top")


M2_bc_counts <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M2/M2_bc_counts_per_gRNA.xlsx")
M2_top_one_perc <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M2/M2_top_one_perc_list.xlsx")
M2_median_of_top <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M2/M2_median_of_top_one_perc_list.xlsx")
M2_all_combinations <- read.table("~/X205SC22120249-Z01-F001/01.RawData/M2/M2_all_gRNA_BC_combinations.txt", header = TRUE)
colnames(M2_bc_counts) <- c("sgRNA","M2_bc_counts")
colnames(M2_top_one_perc) <- c("sgRNA","M2_top_one_perc")
colnames(M2_median_of_top) <- c("sgRNA","M2_median_of_top")

M3_bc_counts <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M3/M3_bc_counts_per_gRNA.xlsx")
M3_top_one_perc <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M3/M3_top_one_perc_list.xlsx")
M3_median_of_top <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M3/M3_median_of_top_one_perc_list.xlsx")
M3_all_combinations <- read.table("~/X205SC22120249-Z01-F001/01.RawData/M3/M3_all_gRNA_BC_combinations.txt", header = TRUE)
colnames(M3_bc_counts) <- c("sgRNA","M3_bc_counts")
colnames(M3_top_one_perc) <- c("sgRNA","M3_top_one_perc")
colnames(M3_median_of_top) <- c("sgRNA","M3_median_of_top")


M4_bc_counts <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M4/M4_bc_counts_per_gRNA.xlsx")
M4_top_one_perc <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M4/M4_top_one_perc_list.xlsx")
M4_median_of_top <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M4/M4_median_of_top_one_perc_list.xlsx")
M4_all_combinations <- read.table("~/X205SC22120249-Z01-F001/01.RawData/M4/M4_all_gRNA_BC_combinations.txt", header = TRUE)
colnames(M4_bc_counts) <- c("sgRNA","M4_bc_counts")
colnames(M4_top_one_perc) <- c("sgRNA","M4_top_one_perc")
colnames(M4_median_of_top) <- c("sgRNA","M4_median_of_top")


M5_bc_counts <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M5/M5_bc_counts_per_gRNA.xlsx")
M5_top_one_perc <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M5/M5_top_one_perc_list.xlsx")
M5_median_of_top <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M5/M5_median_of_top_one_perc_list.xlsx")
M5_all_combinations <- read.table("~/X205SC22120249-Z01-F001/01.RawData/M5/M5_all_gRNA_BC_combinations.txt", header = TRUE)
colnames(M5_bc_counts) <- c("sgRNA","M5_bc_counts")
colnames(M5_top_one_perc) <- c("sgRNA","M5_top_one_perc")
colnames(M5_median_of_top) <- c("sgRNA","M5_median_of_top")


M6_bc_counts <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M6/M6_bc_counts_per_gRNA.xlsx")
M6_top_one_perc <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M6/M6_top_one_perc_list.xlsx")
M6_median_of_top <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M6/M6_median_of_top_one_perc_list.xlsx")
M6_all_combinations <- read.table("~/X205SC22120249-Z01-F001/01.RawData/M6/M6_all_gRNA_BC_combinations.txt", header = TRUE)
colnames(M6_bc_counts) <- c("sgRNA","M6_bc_counts")
colnames(M6_top_one_perc) <- c("sgRNA","M6_top_one_perc")
colnames(M6_median_of_top) <- c("sgRNA","M6_median_of_top")


M7_bc_counts <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M7/M7_bc_counts_per_gRNA.xlsx")
M7_top_one_perc <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M7/M7_top_one_perc_list.xlsx")
M7_median_of_top <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M7/M7_median_of_top_one_perc_list.xlsx")
M7_all_combinations <- read.table("~/X205SC22120249-Z01-F001/01.RawData/M7/M7_all_gRNA_BC_combinations.txt", header = TRUE)
colnames(M7_bc_counts) <- c("sgRNA","M7_bc_counts")
colnames(M7_top_one_perc) <- c("sgRNA","M7_top_one_perc")
colnames(M7_median_of_top) <- c("sgRNA","M7_median_of_top")


M8_bc_counts <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M8/M8_bc_counts_per_gRNA.xlsx")
M8_top_one_perc <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M8/M8_top_one_perc_list.xlsx")
M8_median_of_top <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M8/M8_median_of_top_one_perc_list.xlsx")
M8_all_combinations <- read.table("~/X205SC22120249-Z01-F001/01.RawData/M8/M8_all_gRNA_BC_combinations.txt", header = TRUE)
colnames(M8_bc_counts) <- c("sgRNA","M8_bc_counts")
colnames(M8_top_one_perc) <- c("sgRNA","M8_top_one_perc")
colnames(M8_median_of_top) <- c("sgRNA","M8_median_of_top")


M9_bc_counts <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M9/M9_bc_counts_per_gRNA.xlsx")
M9_top_one_perc <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M9/M9_top_one_perc_list.xlsx")
M9_median_of_top <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M9/M9_median_of_top_one_perc_list.xlsx")
M9_all_combinations <- read.table("~/X205SC22120249-Z01-F001/01.RawData/M9/M9_all_gRNA_BC_combinations.txt", header = TRUE)
colnames(M9_bc_counts) <- c("sgRNA","M9_bc_counts")
colnames(M9_top_one_perc) <- c("sgRNA","M9_top_one_perc")
colnames(M9_median_of_top) <- c("sgRNA","M9_median_of_top")


M10_bc_counts <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M10/M10_bc_counts_per_gRNA.xlsx")
M10_top_one_perc <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M10/M10_top_one_perc_list.xlsx")
M10_median_of_top <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M10/M10_median_of_top_one_perc_list.xlsx")
M10_all_combinations <- read.table("~/X205SC22120249-Z01-F001/01.RawData/M10/M10_all_gRNA_BC_combinations.txt", header = TRUE)
colnames(M10_bc_counts) <- c("sgRNA","M10_bc_counts")
colnames(M10_top_one_perc) <- c("sgRNA","M10_top_one_perc")
colnames(M10_median_of_top) <- c("sgRNA","M10_median_of_top")


M11_bc_counts <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M11/M11_bc_counts_per_gRNA.xlsx")
M11_top_one_perc <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M11/M11_top_one_perc_list.xlsx")
M11_median_of_top <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M11/M11_median_of_top_one_perc_list.xlsx")
M11_all_combinations <- read.table("~/X205SC22120249-Z01-F001/01.RawData/M11/M11_all_gRNA_BC_combinations.txt", header = TRUE)
colnames(M11_bc_counts) <- c("sgRNA","M11_bc_counts")
colnames(M11_top_one_perc) <- c("sgRNA","M11_top_one_perc")
colnames(M11_median_of_top) <- c("sgRNA","M11_median_of_top")


M12_bc_counts <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M12/M12_bc_counts_per_gRNA.xlsx")
M12_top_one_perc <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M12/M12_top_one_perc_list.xlsx")
M12_median_of_top <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M12/M12_median_of_top_one_perc_list.xlsx")
M12_all_combinations <- read.table("~/X205SC22120249-Z01-F001/01.RawData/M12/M12_all_gRNA_BC_combinations.txt", header = TRUE)
colnames(M12_bc_counts) <- c("sgRNA","M12_bc_counts")
colnames(M12_top_one_perc) <- c("sgRNA","M12_top_one_perc")
colnames(M12_median_of_top) <- c("sgRNA","M12_median_of_top")


M13_bc_counts <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M13/M13_bc_counts_per_gRNA.xlsx")
M13_top_one_perc <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M13/M13_top_one_perc_list.xlsx")
M13_median_of_top <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M13/M13_median_of_top_one_perc_list.xlsx")
M13_all_combinations <- read.table("~/X205SC22120249-Z01-F001/01.RawData/M13/M13_all_gRNA_BC_combinations.txt", header = TRUE)
colnames(M13_bc_counts) <- c("sgRNA","M13_bc_counts")
colnames(M13_top_one_perc) <- c("sgRNA","M13_top_one_perc")
colnames(M13_median_of_top) <- c("sgRNA","M13_median_of_top")


M14_bc_counts <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M14/M14_bc_counts_per_gRNA.xlsx")
M14_top_one_perc <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M14/M14_top_one_perc_list.xlsx")
M14_median_of_top <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M14/M14_median_of_top_one_perc_list.xlsx")
M14_all_combinations <- read.table("~/X205SC22120249-Z01-F001/01.RawData/M14/M14_all_gRNA_BC_combinations.txt", header = TRUE)
colnames(M14_bc_counts) <- c("sgRNA","M14_bc_counts")
colnames(M14_top_one_perc) <- c("sgRNA","M14_top_one_perc")
colnames(M14_median_of_top) <- c("sgRNA","M14_median_of_top")


M15_bc_counts <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M15/M15_bc_counts_per_gRNA.xlsx")
M15_top_one_perc <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M15/M15_top_one_perc_list.xlsx")
M15_median_of_top <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M15/M15_median_of_top_one_perc_list.xlsx")
M15_all_combinations <- read.table("~/X205SC22120249-Z01-F001/01.RawData/M15/M15_all_gRNA_BC_combinations.txt", header = TRUE)
colnames(M15_bc_counts) <- c("sgRNA","M15_bc_counts")
colnames(M15_top_one_perc) <- c("sgRNA","M15_top_one_perc")
colnames(M15_median_of_top) <- c("sgRNA","M15_median_of_top")


M16_bc_counts <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M16/M16_bc_counts_per_gRNA.xlsx")
M16_top_one_perc <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M16/M16_top_one_perc_list.xlsx")
M16_median_of_top <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M16/M16_median_of_top_one_perc_list.xlsx")
M16_all_combinations <- read.table("~/X205SC22120249-Z01-F001/01.RawData/M16/M16_all_gRNA_BC_combinations.txt", header = TRUE)
colnames(M16_bc_counts) <- c("sgRNA","M16_bc_counts")
colnames(M16_top_one_perc) <- c("sgRNA","M16_top_one_perc")
colnames(M16_median_of_top) <- c("sgRNA","M16_median_of_top")


M17_bc_counts <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M17/M17_bc_counts_per_gRNA.xlsx")
M17_top_one_perc <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M17/M17_top_one_perc_list.xlsx")
M17_median_of_top <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M17/M17_median_of_top_one_perc_list.xlsx")
M17_all_combinations <- read.table("~/X205SC22120249-Z01-F001/01.RawData/M17/M17_all_gRNA_BC_combinations.txt", header = TRUE)
colnames(M17_bc_counts) <- c("sgRNA","M17_bc_counts")
colnames(M17_top_one_perc) <- c("sgRNA","M17_top_one_perc")
colnames(M17_median_of_top) <- c("sgRNA","M17_median_of_top")


M18_bc_counts <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M18/M18_bc_counts_per_gRNA.xlsx")
M18_top_one_perc <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M18/M18_top_one_perc_list.xlsx")
M18_median_of_top <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M18/M18_median_of_top_one_perc_list.xlsx")
M18_all_combinations <- read.table("~/X205SC22120249-Z01-F001/01.RawData/M18/M18_all_gRNA_BC_combinations.txt", header = TRUE)
colnames(M18_bc_counts) <- c("sgRNA","M18_bc_counts")
colnames(M18_top_one_perc) <- c("sgRNA","M18_top_one_perc")
colnames(M18_median_of_top) <- c("sgRNA","M18_median_of_top")


M19_bc_counts <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M19/M19_bc_counts_per_gRNA.xlsx")
M19_top_one_perc <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M19/M19_top_one_perc_list.xlsx")
M19_median_of_top <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M19/M19_median_of_top_one_perc_list.xlsx")
M19_all_combinations <- read.table("~/X205SC22120249-Z01-F001/01.RawData/M19/M19_all_gRNA_BC_combinations.txt", header = TRUE)
colnames(M19_bc_counts) <- c("sgRNA","M19_bc_counts")
colnames(M19_top_one_perc) <- c("sgRNA","M19_top_one_perc")
colnames(M19_median_of_top) <- c("sgRNA","M19_median_of_top")


M20_bc_counts <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M20/M20_bc_counts_per_gRNA.xlsx")
M20_top_one_perc <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M20/M20_top_one_perc_list.xlsx")
M20_median_of_top <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M20/M20_median_of_top_one_perc_list.xlsx")
M20_all_combinations <- read.table("~/X205SC22120249-Z01-F001/01.RawData/M20/M20_all_gRNA_BC_combinations.txt", header = TRUE)
colnames(M20_bc_counts) <- c("sgRNA","M20_bc_counts")
colnames(M20_top_one_perc) <- c("sgRNA","M20_top_one_perc")
colnames(M20_median_of_top) <- c("sgRNA","M20_median_of_top")


M21_bc_counts <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M21/M21_bc_counts_per_gRNA.xlsx")
M21_top_one_perc <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M21/M21_top_one_perc_list.xlsx")
M21_median_of_top <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M21/M21_median_of_top_one_perc_list.xlsx")
M21_all_combinations <- read.table("~/X205SC22120249-Z01-F001/01.RawData/M21/M21_all_gRNA_BC_combinations.txt", header = TRUE)
colnames(M21_bc_counts) <- c("sgRNA","M21_bc_counts")
colnames(M21_top_one_perc) <- c("sgRNA","M21_top_one_perc")
colnames(M21_median_of_top) <- c("sgRNA","M21_median_of_top")



M22_bc_counts <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M22/M22_bc_counts_per_gRNA.xlsx")
M22_top_one_perc <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M22/M22_top_one_perc_list.xlsx")
M22_median_of_top <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M22/M22_median_of_top_one_perc_list.xlsx")
M22_all_combinations <- read.table("~/X205SC22120249-Z01-F001/01.RawData/M22/M22_all_gRNA_BC_combinations.txt", header = TRUE)
colnames(M22_bc_counts) <- c("sgRNA","M22_bc_counts")
colnames(M22_top_one_perc) <- c("sgRNA","M22_top_one_perc")
colnames(M22_median_of_top) <- c("sgRNA","M22_median_of_top")


M23_bc_counts <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M23/M23_bc_counts_per_gRNA.xlsx")
M23_top_one_perc <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M23/M23_top_one_perc_list.xlsx")
M23_median_of_top <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M23/M23_median_of_top_one_perc_list.xlsx")
M23_all_combinations <- read.table("~/X205SC22120249-Z01-F001/01.RawData/M23/M23_all_gRNA_BC_combinations.txt", header = TRUE)
colnames(M23_bc_counts) <- c("sgRNA","M23_bc_counts")
colnames(M23_top_one_perc) <- c("sgRNA","M23_top_one_perc")
colnames(M23_median_of_top) <- c("sgRNA","M23_median_of_top")


M24_bc_counts <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M24/M24_bc_counts_per_gRNA.xlsx")
M24_top_one_perc <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M24/M24_top_one_perc_list.xlsx")
M24_median_of_top <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M24/M24_median_of_top_one_perc_list.xlsx")
M24_all_combinations <- read.table("~/X205SC22120249-Z01-F001/01.RawData/M24/M24_all_gRNA_BC_combinations.txt", header = TRUE)
colnames(M24_bc_counts) <- c("sgRNA","M24_bc_counts")
colnames(M24_top_one_perc) <- c("sgRNA","M24_top_one_perc")
colnames(M24_median_of_top) <- c("sgRNA","M24_median_of_top")


M25_bc_counts <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M25/M25_bc_counts_per_gRNA.xlsx")
M25_top_one_perc <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M25/M25_top_one_perc_list.xlsx")
M25_median_of_top <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M25/M25_median_of_top_one_perc_list.xlsx")
M25_all_combinations <- read.table("~/X205SC22120249-Z01-F001/01.RawData/M25/M25_all_gRNA_BC_combinations.txt", header = TRUE)
colnames(M25_bc_counts) <- c("sgRNA","M25_bc_counts")
colnames(M25_top_one_perc) <- c("sgRNA","M25_top_one_perc")
colnames(M25_median_of_top) <- c("sgRNA","M25_median_of_top")


M26_bc_counts <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M26/M26_bc_counts_per_gRNA.xlsx")
M26_top_one_perc <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M26/M26_top_one_perc_list.xlsx")
M26_median_of_top <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M26/M26_median_of_top_one_perc_list.xlsx")
M26_all_combinations <- read.table("~/X205SC22120249-Z01-F001/01.RawData/M26/M26_all_gRNA_BC_combinations.txt", header = TRUE)
colnames(M26_bc_counts) <- c("sgRNA","M26_bc_counts")
colnames(M26_top_one_perc) <- c("sgRNA","M26_top_one_perc")
colnames(M26_median_of_top) <- c("sgRNA","M26_median_of_top")


M27_bc_counts <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M27/M27_bc_counts_per_gRNA.xlsx")
M27_top_one_perc <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M27/M27_top_one_perc_list.xlsx")
M27_median_of_top <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M27/M27_median_of_top_one_perc_list.xlsx")
M27_all_combinations <- read.table("~/X205SC22120249-Z01-F001/01.RawData/M27/M27_all_gRNA_BC_combinations.txt", header = TRUE)
colnames(M27_bc_counts) <- c("sgRNA","M27_bc_counts")
colnames(M27_top_one_perc) <- c("sgRNA","M27_top_one_perc")
colnames(M27_median_of_top) <- c("sgRNA","M27_median_of_top")



M28_bc_counts <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M28/M28_bc_counts_per_gRNA.xlsx")
M28_top_one_perc <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M28/M28_top_one_perc_list.xlsx")
M28_median_of_top <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M28/M28_median_of_top_one_perc_list.xlsx")
M28_all_combinations <- read.table("~/X205SC22120249-Z01-F001/01.RawData/M28/M28_all_gRNA_BC_combinations.txt", header = TRUE)
colnames(M28_bc_counts) <- c("sgRNA","M28_bc_counts")
colnames(M28_top_one_perc) <- c("sgRNA","M28_top_one_perc")
colnames(M28_median_of_top) <- c("sgRNA","M28_median_of_top")



M29_bc_counts <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M29/M29_bc_counts_per_gRNA.xlsx")
M29_top_one_perc <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M29/M29_top_one_perc_list.xlsx")
M29_median_of_top <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M29/M29_median_of_top_one_perc_list.xlsx")
M29_all_combinations <- read.table("~/X205SC22120249-Z01-F001/01.RawData/M29/M29_all_gRNA_BC_combinations.txt", header = TRUE)
colnames(M29_bc_counts) <- c("sgRNA","M29_bc_counts")
colnames(M29_top_one_perc) <- c("sgRNA","M29_top_one_perc")
colnames(M29_median_of_top) <- c("sgRNA","M29_median_of_top")


M30_bc_counts <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M30/M30_bc_counts_per_gRNA.xlsx")
M30_top_one_perc <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M30/M30_top_one_perc_list.xlsx")
M30_median_of_top <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M30/M30_median_of_top_one_perc_list.xlsx")
M30_all_combinations <- read.table("~/X205SC22120249-Z01-F001/01.RawData/M30/M30_all_gRNA_BC_combinations.txt", header = TRUE)
colnames(M30_bc_counts) <- c("sgRNA","M30_bc_counts")
colnames(M30_top_one_perc) <- c("sgRNA","M30_top_one_perc")
colnames(M30_median_of_top) <- c("sgRNA","M30_median_of_top")


M31_bc_counts <- read_xlsx("~/X205SC22120249-Z01-F002/01.RawData/M31/M31_bc_counts_per_gRNA.xlsx")
M31_top_one_perc <- read_xlsx("~/X205SC22120249-Z01-F002/01.RawData/M31/M31_top_one_perc_list.xlsx")
M31_median_of_top <- read_xlsx("~/X205SC22120249-Z01-F002/01.RawData/M31/M31_median_of_top_one_perc_list.xlsx")
M31_all_combinations <- read.table("~/X205SC22120249-Z01-F002/01.RawData/M31/M31_all_gRNA_BC_combinations.txt", header = TRUE)
colnames(M31_bc_counts) <- c("sgRNA","M31_bc_counts")
colnames(M31_top_one_perc) <- c("sgRNA","M31_top_one_perc")
colnames(M31_median_of_top) <- c("sgRNA","M31_median_of_top")


M32_bc_counts <- read_xlsx("~/X205SC22120249-Z01-F002/01.RawData/M32/M32_bc_counts_per_gRNA.xlsx")
M32_top_one_perc <- read_xlsx("~/X205SC22120249-Z01-F002/01.RawData/M32/M32_top_one_perc_list.xlsx")
M32_median_of_top <- read_xlsx("~/X205SC22120249-Z01-F002/01.RawData/M32/M32_median_of_top_one_perc_list.xlsx")
M32_all_combinations <- read.table("~/X205SC22120249-Z01-F002/01.RawData/M32/M32_all_gRNA_BC_combinations.txt", header = TRUE)
colnames(M32_bc_counts) <- c("sgRNA","M32_bc_counts")
colnames(M32_top_one_perc) <- c("sgRNA","M32_top_one_perc")
colnames(M32_median_of_top) <- c("sgRNA","M32_median_of_top")


M33_bc_counts <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M33/M33_bc_counts_per_gRNA.xlsx")
M33_top_one_perc <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M33/M33_top_one_perc_list.xlsx")
M33_median_of_top <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M33/M33_median_of_top_one_perc_list.xlsx")
M33_all_combinations <- read.table("~/X205SC22120249-Z01-F001/01.RawData/M33/M33_all_gRNA_BC_combinations.txt", header = TRUE)
colnames(M33_bc_counts) <- c("sgRNA","M33_bc_counts")
colnames(M33_top_one_perc) <- c("sgRNA","M33_top_one_perc")
colnames(M33_median_of_top) <- c("sgRNA","M33_median_of_top")



M34_bc_counts <- read_xlsx("~/X205SC22120249-Z01-F002/01.RawData/M34/M34_bc_counts_per_gRNA.xlsx")
M34_top_one_perc <- read_xlsx("~/X205SC22120249-Z01-F002/01.RawData/M34/M34_top_one_perc_list.xlsx")
M34_median_of_top <- read_xlsx("~/X205SC22120249-Z01-F002/01.RawData/M34/M34_median_of_top_one_perc_list.xlsx")
M34_all_combinations <- read.table("~/X205SC22120249-Z01-F002/01.RawData/M34/M34_all_gRNA_BC_combinations.txt", header = TRUE)
colnames(M34_bc_counts) <- c("sgRNA","M34_bc_counts")
colnames(M34_top_one_perc) <- c("sgRNA","M34_top_one_perc")
colnames(M34_median_of_top) <- c("sgRNA","M34_median_of_top")


M35_bc_counts <- read_xlsx("~/X205SC22120249-Z01-F002/01.RawData/M35/M35_bc_counts_per_gRNA.xlsx")
M35_top_one_perc <- read_xlsx("~/X205SC22120249-Z01-F002/01.RawData/M35/M35_top_one_perc_list.xlsx")
M35_median_of_top <- read_xlsx("~/X205SC22120249-Z01-F002/01.RawData/M35/M35_median_of_top_one_perc_list.xlsx")
M35_all_combinations <- read.table("~/X205SC22120249-Z01-F002/01.RawData/M35/M35_all_gRNA_BC_combinations.txt", header = TRUE)
colnames(M35_bc_counts) <- c("sgRNA","M35_bc_counts")
colnames(M35_top_one_perc) <- c("sgRNA","M35_top_one_perc")
colnames(M35_median_of_top) <- c("sgRNA","M35_median_of_top")

M36_bc_counts <- read_xlsx("~/X205SC22120249-Z01-F002/01.RawData/M36/M36_bc_counts_per_gRNA.xlsx")
M36_top_one_perc <- read_xlsx("~/X205SC22120249-Z01-F002/01.RawData/M36/M36_top_one_perc_list.xlsx")
M36_median_of_top <- read_xlsx("~/X205SC22120249-Z01-F002/01.RawData/M36/M36_median_of_top_one_perc_list.xlsx")
M36_all_combinations <- read.table("~/X205SC22120249-Z01-F002/01.RawData/M36/M36_all_gRNA_BC_combinations.txt", header = TRUE)
colnames(M36_bc_counts) <- c("sgRNA","M36_bc_counts")
colnames(M36_top_one_perc) <- c("sgRNA","M36_top_one_perc")
colnames(M36_median_of_top) <- c("sgRNA","M36_median_of_top")


M37_bc_counts <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M37/M37_bc_counts_per_gRNA.xlsx")
M37_top_one_perc <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M37/M37_top_one_perc_list.xlsx")
M37_median_of_top <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M37/M37_median_of_top_one_perc_list.xlsx")
M37_all_combinations <- read.table("~/X205SC22120249-Z01-F001/01.RawData/M37/M37_all_gRNA_BC_combinations.txt", header = TRUE)
colnames(M37_bc_counts) <- c("sgRNA","M37_bc_counts")
colnames(M37_top_one_perc) <- c("sgRNA","M37_top_one_perc")
colnames(M37_median_of_top) <- c("sgRNA","M37_median_of_top")


M38_bc_counts <- read_xlsx("~/X205SC22120249-Z01-F002/01.RawData/M38/M38_bc_counts_per_gRNA.xlsx")
M38_top_one_perc <- read_xlsx("~/X205SC22120249-Z01-F002/01.RawData/M38/M38_top_one_perc_list.xlsx")
M38_median_of_top <- read_xlsx("~/X205SC22120249-Z01-F002/01.RawData/M38/M38_median_of_top_one_perc_list.xlsx")
M38_all_combinations <- read.table("~/X205SC22120249-Z01-F002/01.RawData/M38/M38_all_gRNA_BC_combinations.txt", header = TRUE)
colnames(M38_bc_counts) <- c("sgRNA","M38_bc_counts")
colnames(M38_top_one_perc) <- c("sgRNA","M38_top_one_perc")
colnames(M38_median_of_top) <- c("sgRNA","M38_median_of_top")


M39_bc_counts <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M39/M39_bc_counts_per_gRNA.xlsx")
M39_top_one_perc <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M39/M39_top_one_perc_list.xlsx")
M39_median_of_top <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M39/M39_median_of_top_one_perc_list.xlsx")
M39_all_combinations <- read.table("~/X205SC22120249-Z01-F001/01.RawData/M39/M39_all_gRNA_BC_combinations.txt", header = TRUE)
colnames(M39_bc_counts) <- c("sgRNA","M39_bc_counts")
colnames(M39_top_one_perc) <- c("sgRNA","M39_top_one_perc")
colnames(M39_median_of_top) <- c("sgRNA","M39_median_of_top")



M40_bc_counts <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M40/M40_bc_counts_per_gRNA.xlsx")
M40_top_one_perc <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M40/M40_top_one_perc_list.xlsx")
M40_median_of_top <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M40/M40_median_of_top_one_perc_list.xlsx")
M40_all_combinations <- read.table("~/X205SC22120249-Z01-F001/01.RawData/M40/M40_all_gRNA_BC_combinations.txt", header = TRUE)
colnames(M40_bc_counts) <- c("sgRNA","M40_bc_counts")
colnames(M40_top_one_perc) <- c("sgRNA","M40_top_one_perc")
colnames(M40_median_of_top) <- c("sgRNA","M40_median_of_top")



M41_bc_counts <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M41/M41_bc_counts_per_gRNA.xlsx")
M41_top_one_perc <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M41/M41_top_one_perc_list.xlsx")
M41_median_of_top <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M41/M41_median_of_top_one_perc_list.xlsx")
M41_all_combinations <- read.table("~/X205SC22120249-Z01-F001/01.RawData/M41/M41_all_gRNA_BC_combinations.txt", header = TRUE)
colnames(M41_bc_counts) <- c("sgRNA","M41_bc_counts")
colnames(M41_top_one_perc) <- c("sgRNA","M41_top_one_perc")
colnames(M41_median_of_top) <- c("sgRNA","M41_median_of_top")


M42_bc_counts <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M42/M42_bc_counts_per_gRNA.xlsx")
M42_top_one_perc <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M42/M42_top_one_perc_list.xlsx")
M42_median_of_top <- read_xlsx("~/X205SC22120249-Z01-F001/01.RawData/M42/M42_median_of_top_one_perc_list.xlsx")
M42_all_combinations <- read.table("~/X205SC22120249-Z01-F001/01.RawData/M42/M42_all_gRNA_BC_combinations.txt", header = TRUE)
colnames(M42_bc_counts) <- c("sgRNA","M42_bc_counts")
colnames(M42_top_one_perc) <- c("sgRNA","M42_top_one_perc")
colnames(M42_median_of_top) <- c("sgRNA","M42_median_of_top")


M44_bc_counts <- read_xlsx("~/X205SC22120249-Z01-F003/01.RawData/M44/M44_bc_counts_per_gRNA.xlsx")
M44_top_one_perc <- read_xlsx("~/X205SC22120249-Z01-F003/01.RawData/M44/M44_top_one_perc_list.xlsx")
M44_median_of_top <- read_xlsx("~/X205SC22120249-Z01-F003/01.RawData/M44/M44_median_of_top_one_perc_list.xlsx")
M44_all_combinations <- read.table("~/X205SC22120249-Z01-F003/01.RawData/M44/M44_all_gRNA_BC_combinations.txt", header = TRUE)
colnames(M44_bc_counts) <- c("sgRNA","M44_bc_counts")
colnames(M44_top_one_perc) <- c("sgRNA","M44_top_one_perc")
colnames(M44_median_of_top) <- c("sgRNA","M44_median_of_top")


M45_bc_counts <- read_xlsx("~/X205SC22120249-Z01-F003/01.RawData/M45/M45_bc_counts_per_gRNA.xlsx")
M45_top_one_perc <- read_xlsx("~/X205SC22120249-Z01-F003/01.RawData/M45/M45_top_one_perc_list.xlsx")
M45_median_of_top <- read_xlsx("~/X205SC22120249-Z01-F003/01.RawData/M45/M45_median_of_top_one_perc_list.xlsx")
M45_all_combinations <- read.table("~/X205SC22120249-Z01-F003/01.RawData/M45/M45_all_gRNA_BC_combinations.txt", header = TRUE)
colnames(M45_bc_counts) <- c("sgRNA","M45_bc_counts")
colnames(M45_top_one_perc) <- c("sgRNA","M45_top_one_perc")
colnames(M45_median_of_top) <- c("sgRNA","M45_median_of_top")


M46_bc_counts <- read_xlsx("~/X205SC22120249-Z01-F003/01.RawData/M46/M46_bc_counts_per_gRNA.xlsx")
M46_top_one_perc <- read_xlsx("~/X205SC22120249-Z01-F003/01.RawData/M46/M46_top_one_perc_list.xlsx")
M46_median_of_top <- read_xlsx("~/X205SC22120249-Z01-F003/01.RawData/M46/M46_median_of_top_one_perc_list.xlsx")
M46_all_combinations <- read.table("~/X205SC22120249-Z01-F003/01.RawData/M46/M46_all_gRNA_BC_combinations.txt", header = TRUE)
colnames(M46_bc_counts) <- c("sgRNA","M46_bc_counts")
colnames(M46_top_one_perc) <- c("sgRNA","M46_top_one_perc")
colnames(M46_median_of_top) <- c("sgRNA","M46_median_of_top")



all_sample_list <- list(plasmid_bc_counts, plasmid_top_one_perc, plasmid_median_of_top, M1_bc_counts, M1_top_one_perc, M1_median_of_top, M2_bc_counts, M2_top_one_perc, M2_median_of_top, M3_bc_counts, M3_top_one_perc, M3_median_of_top, M4_bc_counts, M4_top_one_perc, M4_median_of_top, M5_bc_counts, M5_top_one_perc, M5_median_of_top,
                        M6_bc_counts, M6_top_one_perc, M6_median_of_top, M7_bc_counts, M7_top_one_perc, M7_median_of_top, M8_bc_counts, M8_top_one_perc, M8_median_of_top, M9_bc_counts, M9_top_one_perc, M9_median_of_top, M10_bc_counts, M10_top_one_perc, M10_median_of_top,
                        M11_bc_counts, M11_top_one_perc, M11_median_of_top, M12_bc_counts, M12_top_one_perc, M12_median_of_top, M13_bc_counts, M13_top_one_perc, M13_median_of_top, M14_bc_counts, M14_top_one_perc, M14_median_of_top, M15_bc_counts, M15_top_one_perc, M15_median_of_top,
                        M16_bc_counts, M16_top_one_perc, M16_median_of_top, M17_bc_counts, M17_top_one_perc, M17_median_of_top, M18_bc_counts, M18_top_one_perc, M18_median_of_top, M19_bc_counts, M19_top_one_perc, M19_median_of_top, M20_bc_counts, M20_top_one_perc, M20_median_of_top,
                        M21_bc_counts, M21_top_one_perc, M21_median_of_top, M22_bc_counts, M22_top_one_perc, M22_median_of_top, M23_bc_counts, M23_top_one_perc, M23_median_of_top, M24_bc_counts, M24_top_one_perc, M24_median_of_top, M25_bc_counts, M25_top_one_perc, M25_median_of_top,
                        M26_bc_counts, M26_top_one_perc, M26_median_of_top, M27_bc_counts, M27_top_one_perc, M27_median_of_top, M28_bc_counts, M28_top_one_perc, M28_median_of_top, M29_bc_counts, M29_top_one_perc, M29_median_of_top, M30_bc_counts, M30_top_one_perc, M30_median_of_top,
                        M31_bc_counts, M31_top_one_perc, M31_median_of_top, M32_bc_counts, M32_top_one_perc, M32_median_of_top, M33_bc_counts, M33_top_one_perc, M33_median_of_top, M34_bc_counts, M34_top_one_perc, M34_median_of_top, M35_bc_counts, M35_top_one_perc, M35_median_of_top,
                        M36_bc_counts, M36_top_one_perc, M36_median_of_top, M37_bc_counts, M37_top_one_perc, M37_median_of_top, M38_bc_counts, M38_top_one_perc, M38_median_of_top, M39_bc_counts, M39_top_one_perc, M39_median_of_top, M40_bc_counts, M40_top_one_perc, M40_median_of_top,
                        M41_bc_counts, M41_top_one_perc, M41_median_of_top, M42_bc_counts, M42_top_one_perc, M42_median_of_top, M44_bc_counts, M44_top_one_perc, M44_median_of_top, M45_bc_counts, M45_top_one_perc, M45_median_of_top, M46_bc_counts, M46_top_one_perc, M46_median_of_top)

all_samples <- Reduce(function(x,y)merge(x,y,all =TRUE), all_sample_list)

write_xlsx(all_samples, "~/all_samples_bc_counts_with_cutoff_10_perc_of_median_from_top_one_perc.xlsx")

plasmid_all_combinations <- read.table("~/Plasmid_all_gRNA_BC_combinations.txt", header = TRUE)
plasmid_dist <- filter(plasmid_all_combinations, plasmid_all_combinations$gRNA == "TAAGTGCTCCTACTACATCG")
plasmid_read_count <- as.data.frame(plasmid_dist[,4])
colnames(plasmid_read_count) <- "read_per_gRNA_bc"
plasmid_read_count$Freq <- 1:nrow(plasmid_read_count)
pdf("~/plasmid_4_single_gRNA.pdf")
barplot(height = plasmid_read_count$read_per_gRNA_bc, names.arg = plasmid_read_count$Freq, main = "Plasmid (TAAGTGCTCCTACTACATCG)", ylab = "read counts of gRNA-BC", xlab= "number of BC")
dev.off()

M1_all_combinations <- read.table("/Users/jasmine/Documents/Projekte/UKH_Seq/CRISPR_Screen_Manish/barcode_analysis/new_analysis_with_cutoff_10_perc_of_mdeian_from_top_one_perc/M1_all_gRNA_BC_combinations.txt", header = TRUE)
M1_all_combinations <- M1_all_combinations[,c(1,4)]
M1_all_combinations <- M1_all_combinations[order(M1_all_combinations$reads_per_gRNA.bc, decreasing = TRUE),]
M1_all_combinations$nr_of_BC <- 1:nrow(M1_all_combinations)
M1_all_combinations <- M1_all_combinations[,c(2,3)]
pdf("~/M1.pdf")
barplot(height = M1_all_combinations$reads_per_gRNA.bc, names.arg = M1_all_combinations$nr_of_BC, main = "M1 - HCT8 D0-12", xlab = "number of BC", ylab = "read counts of gRNA-BC")
dev.off()

M1_dist <- filter(M1_all_combinations, M1_all_combinations$gRNA == "TCAACACTCCTGCAGCACCA")
M1_read_count <- as.data.frame(M1_dist[,4])
colnames(M1_read_count) <- "read_per_gRNA_bc"
M1_read_count$Freq <- 1:nrow(M1_read_count)
pdf("~/M1_single_gRNA.pdf")
barplot(height = M1_read_count$read_per_gRNA_bc, names.arg = M1_read_count$Freq, main = "M1 - HCT8 D0-12 (TCAACACTCCTGCAGCACCA)", ylab = "read counts of gRNA-BC", xlab= "number of BC")
dev.off()

M2_all_combinations <- M2_all_combinations[,c(1,4)]
M2_all_combinations <- M2_all_combinations[order(M2_all_combinations$reads_per_gRNA.bc, decreasing = TRUE),]
M2_all_combinations$nr_of_BC <- 1:nrow(M2_all_combinations)
M2_all_combinations <- M2_all_combinations[,c(2,3)]
pdf("~/M2.pdf")
barplot(height = M2_all_combinations$reads_per_gRNA.bc, names.arg = M2_all_combinations$nr_of_BC, main = "M2 - HT29 D0-12", xlab = "number of BC", ylab = "read counts of gRNA-BC")
dev.off()

M3_all_combinations <- M3_all_combinations[,c(1,4)]
M3_all_combinations <- M3_all_combinations[order(M3_all_combinations$reads_per_gRNA.bc, decreasing = TRUE),]
M3_all_combinations$nr_of_BC <- 1:nrow(M3_all_combinations)
M3_all_combinations <- M3_all_combinations[,c(2,3)]
pdf("~/M3.pdf")
barplot(height = M3_all_combinations$reads_per_gRNA.bc, names.arg = M3_all_combinations$nr_of_BC, main = "M3 - DLD1 D0-12", xlab = "number of BC", ylab = "read counts of gRNA-BC")
dev.off()

M4_all_combinations <- M4_all_combinations[,c(1,4)]
M4_all_combinations <- M4_all_combinations[order(M4_all_combinations$reads_per_gRNA.bc, decreasing = TRUE),]
M4_all_combinations$nr_of_BC <- 1:nrow(M4_all_combinations)
M4_all_combinations <- M4_all_combinations[,c(2,3)]
pdf("~/M4.pdf")
barplot(height = M4_all_combinations$reads_per_gRNA.bc, names.arg = M4_all_combinations$nr_of_BC, main = "M4 - HCT8 D0", xlab = "number of BC", ylab = "read counts of gRNA-BC")
dev.off()


M4_dist <- filter(M4_all_combinations, M4_all_combinations$gRNA == "TCAACACTCCTGCAGCACCA")
M4_read_count <- as.data.frame(M4_dist[,4])
colnames(M4_read_count) <- "read_per_gRNA_bc"
M4_read_count$Freq <- 1:nrow(M4_read_count)
pdf("~/M4_single_gRNA.pdf")
barplot(height = M4_read_count$read_per_gRNA_bc, names.arg = M4_read_count$Freq, main = "M4 - HCT8 D0 (TCAACACTCCTGCAGCACCA)", ylab = "read counts of gRNA-BC", xlab= "number of BC")
dev.off()

M5_all_combinations <- M5_all_combinations[,c(1,4)]
M5_all_combinations <- M5_all_combinations[order(M5_all_combinations$reads_per_gRNA.bc, decreasing = TRUE),]
M5_all_combinations$nr_of_BC <- 1:nrow(M5_all_combinations)
M5_all_combinations <- M5_all_combinations[,c(2,3)]
pdf("~/M5.pdf")
barplot(height = M5_all_combinations$reads_per_gRNA.bc, names.arg = M5_all_combinations$nr_of_BC, main = "M5 - HT29 D0", xlab = "number of BC", ylab = "read counts of gRNA-BC")
dev.off()

M6_all_combinations <- M6_all_combinations[,c(1,4)]
M6_all_combinations <- M6_all_combinations[order(M6_all_combinations$reads_per_gRNA.bc, decreasing = TRUE),]
M6_all_combinations$nr_of_BC <- 1:nrow(M6_all_combinations)
M6_all_combinations <- M6_all_combinations[,c(2,3)]
pdf("~/M6.pdf")
barplot(height = M6_all_combinations$reads_per_gRNA.bc, names.arg = M6_all_combinations$nr_of_BC, main = "M6 - DLD1 D0", xlab = "number of BC", ylab = "read counts of gRNA-BC")
dev.off()

M7_all_combinations <- M7_all_combinations[,c(1,4)]
M7_all_combinations <- M7_all_combinations[order(M7_all_combinations$reads_per_gRNA.bc, decreasing = TRUE),]
M7_all_combinations$nr_of_BC <- 1:nrow(M7_all_combinations)
M7_all_combinations <- M7_all_combinations[,c(2,3)]
pdf("~/M7.pdf")
barplot(height = M7_all_combinations$reads_per_gRNA.bc, names.arg = M7_all_combinations$nr_of_BC, main = "M7 - HCT8 D5 1", xlab = "number of BC", ylab = "read counts of gRNA-BC")
dev.off()

M8_all_combinations <- M8_all_combinations[,c(1,4)]
M8_all_combinations <- M8_all_combinations[order(M8_all_combinations$reads_per_gRNA.bc, decreasing = TRUE),]
M8_all_combinations$nr_of_BC <- 1:nrow(M8_all_combinations)
M8_all_combinations <- M8_all_combinations[,c(2,3)]
pdf("~/M8.pdf")
barplot(height = M8_all_combinations$reads_per_gRNA.bc, names.arg = M8_all_combinations$nr_of_BC, main = "M8 - HCT8 D5 2", xlab = "number of BC", ylab = "read counts of gRNA-BC")
dev.off()

M9_all_combinations <- M9_all_combinations[,c(1,4)]
M9_all_combinations <- M9_all_combinations[order(M9_all_combinations$reads_per_gRNA.bc, decreasing = TRUE),]
M9_all_combinations$nr_of_BC <- 1:nrow(M9_all_combinations)
M9_all_combinations <- M9_all_combinations[,c(2,3)]
pdf("~/M9.pdf")
barplot(height = M9_all_combinations$reads_per_gRNA.bc, names.arg = M9_all_combinations$nr_of_BC, main = "M9 - HCT8 D5 M1", xlab = "number of BC", ylab = "read counts of gRNA-BC")
dev.off()

M10_all_combinations <- M10_all_combinations[,c(1,4)]
M10_all_combinations <- M10_all_combinations[order(M10_all_combinations$reads_per_gRNA.bc, decreasing = TRUE),]
M10_all_combinations$nr_of_BC <- 1:nrow(M10_all_combinations)
M10_all_combinations <- M10_all_combinations[,c(2,3)]
pdf("~/M10.pdf")
barplot(height = M10_all_combinations$reads_per_gRNA.bc, names.arg = M10_all_combinations$nr_of_BC, main = "M10 - HCT8 D5 M2", xlab = "number of BC", ylab = "read counts of gRNA-BC")
dev.off()

M11_all_combinations <- M11_all_combinations[,c(1,4)]
M11_all_combinations <- M11_all_combinations[order(M11_all_combinations$reads_per_gRNA.bc, decreasing = TRUE),]
M11_all_combinations$nr_of_BC <- 1:nrow(M11_all_combinations)
M11_all_combinations <- M11_all_combinations[,c(2,3)]
pdf("~/M11.pdf")
barplot(height = M11_all_combinations$reads_per_gRNA.bc, names.arg = M11_all_combinations$nr_of_BC, main = "M11 - HT29 D5 1", xlab = "number of BC", ylab = "read counts of gRNA-BC")
dev.off()

M12_all_combinations <- M12_all_combinations[,c(1,4)]
M12_all_combinations <- M12_all_combinations[order(M12_all_combinations$reads_per_gRNA.bc, decreasing = TRUE),]
M12_all_combinations$nr_of_BC <- 1:nrow(M12_all_combinations)
M12_all_combinations <- M12_all_combinations[,c(2,3)]
pdf("~/M12.pdf")
barplot(height = M12_all_combinations$reads_per_gRNA.bc, names.arg = M12_all_combinations$nr_of_BC, main = "M12 - HT29 D5 2", xlab = "number of BC", ylab = "read counts of gRNA-BC")
dev.off()

M13_all_combinations <- M13_all_combinations[,c(1,4)]
M13_all_combinations <- M13_all_combinations[order(M13_all_combinations$reads_per_gRNA.bc, decreasing = TRUE),]
M13_all_combinations$nr_of_BC <- 1:nrow(M13_all_combinations)
M13_all_combinations <- M13_all_combinations[,c(2,3)]
pdf("~/M13.pdf")
barplot(height = M13_all_combinations$reads_per_gRNA.bc, names.arg = M13_all_combinations$nr_of_BC, main = "M13 - HT29 D5 M1", xlab = "number of BC", ylab = "read counts of gRNA-BC")
dev.off()

M14_all_combinations <- M14_all_combinations[,c(1,4)]
M14_all_combinations <- M14_all_combinations[order(M14_all_combinations$reads_per_gRNA.bc, decreasing = TRUE),]
M14_all_combinations$nr_of_BC <- 1:nrow(M14_all_combinations)
M14_all_combinations <- M14_all_combinations[,c(2,3)]
pdf("~/M14.pdf")
barplot(height = M14_all_combinations$reads_per_gRNA.bc, names.arg = M14_all_combinations$nr_of_BC, main = "M14 - HT29 D5 M2", xlab = "number of BC", ylab = "read counts of gRNA-BC")
dev.off()

M15_all_combinations <- M15_all_combinations[,c(1,4)]
M15_all_combinations <- M15_all_combinations[order(M15_all_combinations$reads_per_gRNA.bc, decreasing = TRUE),]
M15_all_combinations$nr_of_BC <- 1:nrow(M15_all_combinations)
M15_all_combinations <- M15_all_combinations[,c(2,3)]
pdf("~/M15.pdf")
barplot(height = M15_all_combinations$reads_per_gRNA.bc, names.arg = M15_all_combinations$nr_of_BC, main = "M15 - DLD1 D5 1", xlab = "number of BC", ylab = "read counts of gRNA-BC")
dev.off()

M16_all_combinations <- M16_all_combinations[,c(1,4)]
M16_all_combinations <- M16_all_combinations[order(M16_all_combinations$reads_per_gRNA.bc, decreasing = TRUE),]
M16_all_combinations$nr_of_BC <- 1:nrow(M16_all_combinations)
M16_all_combinations <- M16_all_combinations[,c(2,3)]
pdf("~/M16.pdf")
barplot(height = M16_all_combinations$reads_per_gRNA.bc, names.arg = M16_all_combinations$nr_of_BC, main = "M16 - DLD1 D5 2", xlab = "number of BC", ylab = "read counts of gRNA-BC")
dev.off()

M17_all_combinations <- M17_all_combinations[,c(1,4)]
M17_all_combinations <- M17_all_combinations[order(M17_all_combinations$reads_per_gRNA.bc, decreasing = TRUE),]
M17_all_combinations$nr_of_BC <- 1:nrow(M17_all_combinations)
M17_all_combinations <- M17_all_combinations[,c(2,3)]
pdf("~/M17.pdf")
barplot(height = M17_all_combinations$reads_per_gRNA.bc, names.arg = M17_all_combinations$nr_of_BC, main = "M17 - DLD1 D5 M1", xlab = "number of BC", ylab = "read counts of gRNA-BC")
dev.off()

M18_all_combinations <- M18_all_combinations[,c(1,4)]
M18_all_combinations <- M18_all_combinations[order(M18_all_combinations$reads_per_gRNA.bc, decreasing = TRUE),]
M18_all_combinations$nr_of_BC <- 1:nrow(M18_all_combinations)
M18_all_combinations <- M18_all_combinations[,c(2,3)]
pdf("~/M18.pdf")
barplot(height = M18_all_combinations$reads_per_gRNA.bc, names.arg = M18_all_combinations$nr_of_BC, main = "M18 - DLD1 D5 M2", xlab = "number of BC", ylab = "read counts of gRNA-BC")
dev.off()

M19_all_combinations <- M19_all_combinations[,c(1,4)]
M19_all_combinations <- M19_all_combinations[order(M19_all_combinations$reads_per_gRNA.bc, decreasing = TRUE),]
M19_all_combinations$nr_of_BC <- 1:nrow(M19_all_combinations)
M19_all_combinations <- M19_all_combinations[,c(2,3)]
pdf("~/M19.pdf")
barplot(height = M19_all_combinations$reads_per_gRNA.bc, names.arg = M19_all_combinations$nr_of_BC, main = "M19 - HT29 D10 1", xlab = "number of BC", ylab = "read counts of gRNA-BC")
dev.off()

M20_all_combinations <- M20_all_combinations[,c(1,4)]
M20_all_combinations <- M20_all_combinations[order(M20_all_combinations$reads_per_gRNA.bc, decreasing = TRUE),]
M20_all_combinations$nr_of_BC <- 1:nrow(M20_all_combinations)
M20_all_combinations <- M20_all_combinations[,c(2,3)]
pdf("~/M20.pdf")
barplot(height = M20_all_combinations$reads_per_gRNA.bc, names.arg = M20_all_combinations$nr_of_BC, main = "M20 - HT29 D10 2", xlab = "number of BC", ylab = "read counts of gRNA-BC")
dev.off()

M21_all_combinations <- M21_all_combinations[,c(1,4)]
M21_all_combinations <- M21_all_combinations[order(M21_all_combinations$reads_per_gRNA.bc, decreasing = TRUE),]
M21_all_combinations$nr_of_BC <- 1:nrow(M21_all_combinations)
M21_all_combinations <- M21_all_combinations[,c(2,3)]
pdf("~/M21.pdf")
barplot(height = M21_all_combinations$reads_per_gRNA.bc, names.arg = M21_all_combinations$nr_of_BC, main = "M21 - HT29 D10 M1", xlab = "number of BC", ylab = "read counts of gRNA-BC")
dev.off()

M22_all_combinations <- M22_all_combinations[,c(1,4)]
M22_all_combinations <- M22_all_combinations[order(M22_all_combinations$reads_per_gRNA.bc, decreasing = TRUE),]
M22_all_combinations$nr_of_BC <- 1:nrow(M22_all_combinations)
M22_all_combinations <- M22_all_combinations[,c(2,3)]
pdf("~/M22.pdf")
barplot(height = M22_all_combinations$reads_per_gRNA.bc, names.arg = M22_all_combinations$nr_of_BC, main = "M22 - HT29 D10 M2", xlab = "number of BC", ylab = "read counts of gRNA-BC")
dev.off()

M23_all_combinations <- M23_all_combinations[,c(1,4)]
M23_all_combinations <- M23_all_combinations[order(M23_all_combinations$reads_per_gRNA.bc, decreasing = TRUE),]
M23_all_combinations$nr_of_BC <- 1:nrow(M23_all_combinations)
M23_all_combinations <- M23_all_combinations[,c(2,3)]
pdf("~/M23.pdf")
barplot(height = M23_all_combinations$reads_per_gRNA.bc, names.arg = M23_all_combinations$nr_of_BC, main = "M23 - DLD1 D10 1", xlab = "number of BC", ylab = "read counts of gRNA-BC")
dev.off()

M24_all_combinations <- M24_all_combinations[,c(1,4)]
M24_all_combinations <- M24_all_combinations[order(M24_all_combinations$reads_per_gRNA.bc, decreasing = TRUE),]
M24_all_combinations$nr_of_BC <- 1:nrow(M24_all_combinations)
M24_all_combinations <- M24_all_combinations[,c(2,3)]
pdf("~/M24.pdf")
barplot(height = M24_all_combinations$reads_per_gRNA.bc, names.arg = M24_all_combinations$nr_of_BC, main = "M22 - DLD1 D10 2", xlab = "number of BC", ylab = "read counts of gRNA-BC")
dev.off()

M25_all_combinations <- M25_all_combinations[,c(1,4)]
M25_all_combinations <- M25_all_combinations[order(M25_all_combinations$reads_per_gRNA.bc, decreasing = TRUE),]
M25_all_combinations$nr_of_BC <- 1:nrow(M25_all_combinations)
M25_all_combinations <- M25_all_combinations[,c(2,3)]
pdf("~/M25.pdf")
barplot(height = M25_all_combinations$reads_per_gRNA.bc, names.arg = M25_all_combinations$nr_of_BC, main = "M25 - DLD1 D10 M1", xlab = "number of BC", ylab = "read counts of gRNA-BC")
dev.off()

M26_all_combinations <- M26_all_combinations[,c(1,4)]
M26_all_combinations <- M26_all_combinations[order(M26_all_combinations$reads_per_gRNA.bc, decreasing = TRUE),]
M26_all_combinations$nr_of_BC <- 1:nrow(M26_all_combinations)
M26_all_combinations <- M26_all_combinations[,c(2,3)]
pdf("~/M26.pdf")
barplot(height = M26_all_combinations$reads_per_gRNA.bc, names.arg = M26_all_combinations$nr_of_BC, main = "M26 - DLD1 D10 M2", xlab = "number of BC", ylab = "read counts of gRNA-BC")
dev.off()

M27_all_combinations <- M27_all_combinations[,c(1,4)]
M27_all_combinations <- M27_all_combinations[order(M27_all_combinations$reads_per_gRNA.bc, decreasing = TRUE),]
M27_all_combinations$nr_of_BC <- 1:nrow(M27_all_combinations)
M27_all_combinations <- M27_all_combinations[,c(2,3)]
pdf("~/M27.pdf")
barplot(height = M27_all_combinations$reads_per_gRNA.bc, names.arg = M27_all_combinations$nr_of_BC, main = "M27 - HCT8 D17 1", xlab = "number of BC", ylab = "read counts of gRNA-BC")
dev.off()

M28_all_combinations <- M28_all_combinations[,c(1,4)]
M28_all_combinations <- M28_all_combinations[order(M28_all_combinations$reads_per_gRNA.bc, decreasing = TRUE),]
M28_all_combinations$nr_of_BC <- 1:nrow(M28_all_combinations)
M28_all_combinations <- M28_all_combinations[,c(2,3)]
pdf("~/M28.pdf")
barplot(height = M28_all_combinations$reads_per_gRNA.bc, names.arg = M28_all_combinations$nr_of_BC, main = "M28 - HCT8 D17 2", xlab = "number of BC", ylab = "read counts of gRNA-BC")
dev.off()

M29_all_combinations <- M29_all_combinations[,c(1,4)]
M29_all_combinations <- M29_all_combinations[order(M29_all_combinations$reads_per_gRNA.bc, decreasing = TRUE),]
M29_all_combinations$nr_of_BC <- 1:nrow(M29_all_combinations)
M29_all_combinations <- M29_all_combinations[,c(2,3)]
pdf("~/M29.pdf")
barplot(height = M29_all_combinations$reads_per_gRNA.bc, names.arg = M29_all_combinations$nr_of_BC, main = "M29 - HCT8 D17 M1", xlab = "number of BC", ylab = "read counts of gRNA-BC")
dev.off()

M30_all_combinations <- M30_all_combinations[,c(1,4)]
M30_all_combinations <- M30_all_combinations[order(M30_all_combinations$reads_per_gRNA.bc, decreasing = TRUE),]
M30_all_combinations$nr_of_BC <- 1:nrow(M30_all_combinations)
M30_all_combinations <- M30_all_combinations[,c(2,3)]
pdf("~/M30.pdf")
barplot(height = M30_all_combinations$reads_per_gRNA.bc, names.arg = M30_all_combinations$nr_of_BC, main = "M30 - HCT8 D17 M2", xlab = "number of BC", ylab = "read counts of gRNA-BC")
dev.off()

M31_all_combinations <- M31_all_combinations[,c(1,4)]
M31_all_combinations <- M31_all_combinations[order(M31_all_combinations$reads_per_gRNA.bc, decreasing = TRUE),]
M31_all_combinations$nr_of_BC <- 1:nrow(M31_all_combinations)
M31_all_combinations <- M31_all_combinations[,c(2,3)]
pdf("~/M31.pdf")
barplot(height = M31_all_combinations$reads_per_gRNA.bc, names.arg = M31_all_combinations$nr_of_BC, main = "M31 - HCT8 xeno 1", xlab = "number of BC", ylab = "read counts of gRNA-BC")
dev.off()

M31_dist <- filter(M31_all_combinations, M31_all_combinations$gRNA == "TCAACACTCCTGCAGCACCA")
M31_read_count <- as.data.frame(M31_dist[,4])
colnames(M31_read_count) <- "read_per_gRNA_bc"
M31_read_count$Freq <- 1:nrow(M31_read_count)
pdf("~/M31_single_gRNA.pdf")
barplot(height = M31_read_count$read_per_gRNA_bc, names.arg = M31_read_count$Freq, main = "M31 - HCT8 xeno 1 (TCAACACTCCTGCAGCACCA)", ylab = "read counts of gRNA-BC", xlab= "number of BC")
dev.off()

M32_all_combinations <- M32_all_combinations[,c(1,4)]
M32_all_combinations <- M32_all_combinations[order(M32_all_combinations$reads_per_gRNA.bc, decreasing = TRUE),]
M32_all_combinations$nr_of_BC <- 1:nrow(M32_all_combinations)
M32_all_combinations <- M32_all_combinations[,c(2,3)]
pdf("~/M32.pdf")
barplot(height = M32_all_combinations$reads_per_gRNA.bc, names.arg = M32_all_combinations$nr_of_BC, main = "M32 - HCT8 xeno 2", xlab = "number of BC", ylab = "read counts of gRNA-BC")
dev.off()

M33_all_combinations <- M33_all_combinations[,c(1,4)]
M33_all_combinations <- M33_all_combinations[order(M33_all_combinations$reads_per_gRNA.bc, decreasing = TRUE),]
M33_all_combinations$nr_of_BC <- 1:nrow(M33_all_combinations)
M33_all_combinations <- M33_all_combinations[,c(2,3)]
pdf("~/M33.pdf")
barplot(height = M33_all_combinations$reads_per_gRNA.bc, names.arg = M33_all_combinations$nr_of_BC, main = "M33 - HT29 xeno M1", xlab = "number of BC", ylab = "read counts of gRNA-BC")
dev.off()

M34_all_combinations <- M34_all_combinations[,c(1,4)]
M34_all_combinations <- M34_all_combinations[order(M34_all_combinations$reads_per_gRNA.bc, decreasing = TRUE),]
M34_all_combinations$nr_of_BC <- 1:nrow(M34_all_combinations)
M34_all_combinations <- M34_all_combinations[,c(2,3)]
pdf("~/M34.pdf")
barplot(height = M34_all_combinations$reads_per_gRNA.bc, names.arg = M34_all_combinations$nr_of_BC, main = "M34 - HCT8 xeno M2", xlab = "number of BC", ylab = "read counts of gRNA-BC")
dev.off()

M35_all_combinations <- M35_all_combinations[,c(1,4)]
M35_all_combinations <- M35_all_combinations[order(M35_all_combinations$reads_per_gRNA.bc, decreasing = TRUE),]
M35_all_combinations$nr_of_BC <- 1:nrow(M35_all_combinations)
M35_all_combinations <- M35_all_combinations[,c(2,3)]
pdf("~/M35.pdf")
barplot(height = M35_all_combinations$reads_per_gRNA.bc, names.arg = M35_all_combinations$nr_of_BC, main = "M35 - HT29 xeno 1", xlab = "number of BC", ylab = "read counts of gRNA-BC")
dev.off()

M36_all_combinations <- M36_all_combinations[,c(1,4)]
M36_all_combinations <- M36_all_combinations[order(M36_all_combinations$reads_per_gRNA.bc, decreasing = TRUE),]
M36_all_combinations$nr_of_BC <- 1:nrow(M36_all_combinations)
M36_all_combinations <- M36_all_combinations[,c(2,3)]
pdf("~/M36.pdf")
barplot(height = M36_all_combinations$reads_per_gRNA.bc, names.arg = M36_all_combinations$nr_of_BC, main = "M36 - HT29 xeno 2", xlab = "number of BC", ylab = "read counts of gRNA-BC")
dev.off()

M37_all_combinations <- M37_all_combinations[,c(1,4)]
M37_all_combinations <- M37_all_combinations[order(M37_all_combinations$reads_per_gRNA.bc, decreasing = TRUE),]
M37_all_combinations$nr_of_BC <- 1:nrow(M37_all_combinations)
M37_all_combinations <- M37_all_combinations[,c(2,3)]
pdf("~/M37.pdf")
barplot(height = M37_all_combinations$reads_per_gRNA.bc, names.arg = M37_all_combinations$nr_of_BC, main = "M37 - HCT8 xeno M1", xlab = "number of BC", ylab = "read counts of gRNA-BC")
dev.off()

M38_all_combinations <- M38_all_combinations[,c(1,4)]
M38_all_combinations <- M38_all_combinations[order(M38_all_combinations$reads_per_gRNA.bc, decreasing = TRUE),]
M38_all_combinations$nr_of_BC <- 1:nrow(M38_all_combinations)
M38_all_combinations <- M38_all_combinations[,c(2,3)]
pdf("~/M38.pdf")
barplot(height = M38_all_combinations$reads_per_gRNA.bc, names.arg = M38_all_combinations$nr_of_BC, main = "M38 - HT29 xeno M2", xlab = "number of BC", ylab = "read counts of gRNA-BC")
dev.off()

M39_all_combinations <- M39_all_combinations[,c(1,4)]
M39_all_combinations <- M39_all_combinations[order(M39_all_combinations$reads_per_gRNA.bc, decreasing = TRUE),]
M39_all_combinations$nr_of_BC <- 1:nrow(M39_all_combinations)
M39_all_combinations <- M39_all_combinations[,c(2,3)]
pdf("~/M39.pdf")
barplot(height = M39_all_combinations$reads_per_gRNA.bc, names.arg = M39_all_combinations$nr_of_BC, main = "M39 - DLD1 xeno 1", xlab = "number of BC", ylab = "read counts of gRNA-BC")
dev.off()

M40_all_combinations <- M40_all_combinations[,c(1,4)]
M40_all_combinations <- M40_all_combinations[order(M40_all_combinations$reads_per_gRNA.bc, decreasing = TRUE),]
M40_all_combinations$nr_of_BC <- 1:nrow(M40_all_combinations)
M40_all_combinations <- M40_all_combinations[,c(2,3)]
pdf("~/M40.pdf")
barplot(height = M40_all_combinations$reads_per_gRNA.bc, names.arg = M40_all_combinations$nr_of_BC, main = "M40 - DLD1 xeno 2", xlab = "number of BC", ylab = "read counts of gRNA-BC")
dev.off()

M41_all_combinations <- M41_all_combinations[,c(1,4)]
M41_all_combinations <- M41_all_combinations[order(M41_all_combinations$reads_per_gRNA.bc, decreasing = TRUE),]
M41_all_combinations$nr_of_BC <- 1:nrow(M41_all_combinations)
M41_all_combinations <- M41_all_combinations[,c(2,3)]
pdf("~/M41.pdf")
barplot(height = M41_all_combinations$reads_per_gRNA.bc, names.arg = M41_all_combinations$nr_of_BC, main = "M41 - DLD1 xeno M1", xlab = "number of BC", ylab = "read counts of gRNA-BC")
dev.off()

M42_all_combinations <- M42_all_combinations[,c(1,4)]
M42_all_combinations <- M42_all_combinations[order(M42_all_combinations$reads_per_gRNA.bc, decreasing = TRUE),]
M42_all_combinations$nr_of_BC <- 1:nrow(M42_all_combinations)
M42_all_combinations <- M42_all_combinations[,c(2,3)]
pdf("~/M42.pdf")
barplot(height = M42_all_combinations$reads_per_gRNA.bc, names.arg = M42_all_combinations$nr_of_BC, main = "M42 - DLD1 xeno M2", xlab = "number of BC", ylab = "read counts of gRNA-BC")
dev.off()

M44_all_combinations <- M44_all_combinations[,c(1,4)]
M44_all_combinations <- M44_all_combinations[order(M44_all_combinations$reads_per_gRNA.bc, decreasing = TRUE),]
M44_all_combinations$nr_of_BC <- 1:nrow(M44_all_combinations)
M44_all_combinations <- M44_all_combinations[,c(2,3)]
pdf("~/M44.pdf")
barplot(height = M44_all_combinations$reads_per_gRNA.bc, names.arg = M44_all_combinations$nr_of_BC, main = "M44 - HCT8 xeno 1", xlab = "number of BC", ylab = "read counts of gRNA-BC")
dev.off()

M45_all_combinations <- M45_all_combinations[,c(1,4)]
M45_all_combinations <- M45_all_combinations[order(M44_all_combinations$reads_per_gRNA.bc, decreasing = TRUE),]
M45_all_combinations$nr_of_BC <- 1:nrow(M45_all_combinations)
M45_all_combinations <- M45_all_combinations[,c(2,3)]
pdf("~/M45.pdf")
barplot(height = M45_all_combinations$reads_per_gRNA.bc, names.arg = M45_all_combinations$nr_of_BC, main = "M45 - HCT8 xeno M1", xlab = "number of BC", ylab = "read counts of gRNA-BC")
dev.off()

M46_all_combinations <- M46_all_combinations[,c(1,4)]
M46_all_combinations <- M46_all_combinations[order(M46_all_combinations$reads_per_gRNA.bc, decreasing = TRUE),]
M46_all_combinations$nr_of_BC <- 1:nrow(M46_all_combinations)
M46_all_combinations <- M46_all_combinations[,c(2,3)]
pdf("~/M46.pdf")
barplot(height = M46_all_combinations$reads_per_gRNA.bc, names.arg = M46_all_combinations$nr_of_BC, main = "M46 - HCT8 xeno M2", xlab = "number of BC", ylab = "read counts of gRNA-BC")
dev.off()
