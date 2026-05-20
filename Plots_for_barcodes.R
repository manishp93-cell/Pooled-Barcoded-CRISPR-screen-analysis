library(readxl)
library(huxtable)
library(ggplot2)
library(forcats)
library(dplyr)
library(corrplot)
library(devtools)
library(stringr)
library(reshape2)
library(tibble)
library(writexl)
library(scales)

setwd("~/new_analysis_with_cutoff_10_perc_of_median_from_top_one_perc")

bc_counts <- read_xlsx("all_samples_bc_counts_with_cutoff_10_perc_of_median_from_top_one_perc.xlsx", sheet = "Only BC counts")
mageck_read_counts <- read_xlsx("all_samples_bc_counts_with_cutoff_10_perc_of_median_from_top_one_perc.xlsx", sheet = "read counts MAGeCK") 

library_ref <- read.table("~/library_reference.txt")
colnames(library_ref) <- c("sgRNA", "sgRNA_sequence", "Gene")

mageck_read_counts <- merge(library_ref, mageck_read_counts, by = c("sgRNA", "Gene"))
mageck_read_counts <- filter(mageck_read_counts, mageck_read_counts$sgRNA != "PDGFB_4")
colnames(mageck_read_counts) <- paste(colnames(mageck_read_counts),"mageck_counts",sep="_")
colnames(mageck_read_counts)[1] <- "sgRNA"
colnames(mageck_read_counts)[2] <- "Gene"
colnames(mageck_read_counts)[3] <- "sgRNA_sequence"

bc_counts <- merge(mageck_read_counts[,c(1:3)], bc_counts, by = "sgRNA_sequence")

### HCT8 
HCT8_bc_counts <- bc_counts[,c(1,2,3,4,7,10,11,12,13,30,31,32,33,34,35,37,40,46,47,48)]
HCT8_bc_counts_corr <- HCT8_bc_counts[,c(4:20)]
HCT8_bc_counts_corr <- as.matrix(round(cor(HCT8_bc_counts_corr, method = "spearman"),2))
HCT8_bc_counts_corr <- HCT8_bc_counts_corr^2
#col <- colorRampPalette(c("#BB4444", "#EE9988", "#FFFFFF", "#77AADD", "#4477AA"))

HCT8_mageck_counts <- mageck_read_counts[,c(1,2,3,4,7,10,11,12,13,30,31,32,33,34,35,37,40,46,47,48)]
HCT8_mageck_with_BC_count <- merge(HCT8_bc_counts, HCT8_mageck_counts, by = c("sgRNA_sequence","sgRNA","Gene"))
HCT8_mageck_with_BC_count <- HCT8_mageck_with_BC_count[,c(4:37)]
HCT8_mageck_with_BC_count_corr <- as.matrix(round(cor(HCT8_mageck_with_BC_count, method = "spearman"),2))
HCT8_mageck_with_BC_count_corr <- HCT8_mageck_with_BC_count_corr[-c(1:17), -c(18:34)]
HCT8_mageck_with_BC_count_corr <- HCT8_mageck_with_BC_count_corr^2

# correlation of BC counts
pdf("~/Corrplot_HCT8_BC_counts.pdf")
corrplot(HCT8_bc_counts_corr, method = "color", is.corr = FALSE, col = COL2("RdBu"), col.lim = c(0.75,1),
         type="lower", order = 'original',
         addCoef.col = "black", # Add coefficient of correlation
         tl.col="black", tl.srt=10, #Text label color and rotation
         # hide correlation coefficient on the principal diagonal
         diag=TRUE,  number.digits = 2, number.cex = 0.55, tl.cex = 0.7, number.font = 0.3)
dev.off()

# correlation of BC counts with mageck read ocunts
pdf("~/Corrplot_HCT8_BC_counts_with_MAGeCK_counts.pdf")
corrplot(HCT8_mageck_with_BC_count_corr, method = "color", is.corr = FALSE, col = COL2("RdBu"), col.lim = c(0.75,1),
         type="lower", order = 'original',
         addCoef.col = "black", # Add coefficient of correlation
         tl.col="black", tl.srt=10, #Text label color and rotation
         # hide correlation coefficient on the principal diagonal
         diag=TRUE,  number.digits = 2, number.cex = 0.55, tl.cex = 0.7, number.font = 0.3)
dev.off()


# z score calculation
HCT8_bc_counts_scale <- HCT8_bc_counts[,-c(1:3)]
HCT8_bc_counts_scale <- as.data.frame(scale(HCT8_bc_counts_scale, center = TRUE, scale = TRUE))
write_xlsx(HCT8_bc_counts_scale, "HCT8_z_scores.xlsx")

# barplots
HCT8_barplot <- read_xlsx("all_samples_bc_counts_with_cutoff_10_perc_of_median_from_top_one_perc.xlsx", sheet = "HCT8")
HCT8_invivo_vs_invitro <- HCT8_barplot[,c(1,2)]
HCT8_invivo_vs_invitro <- melt(HCT8_invivo_vs_invitro)
colnames(HCT8_invivo_vs_invitro) <- c("Sample", "BC counts")
pdf("~/Barplot_HCT8_invivo_vs_invitro.pdf")
ggplot(HCT8_invivo_vs_invitro, aes(Sample, `BC counts`)) + geom_bar(stat = "summary", col = "black", fill="grey") + geom_point() + theme_classic() + scale_y_continuous(labels = comma_format(big.mark = ".",decimal.mark = ",")) +
  theme(axis.text=element_text(size=16), axis.title=element_text(size=18,face="bold"))
dev.off()

HCT8_barplot <- read_xlsx("all_samples_bc_counts_with_cutoff_10_perc_of_median_from_top_one_perc.xlsx", sheet = "HCT8")
HCT8_xeno_vs_xeno_MSC <- HCT8_barplot[,c(3,4)]
HCT8_xeno_vs_xeno_MSC <- melt(HCT8_xeno_vs_xeno_MSC)
colnames(HCT8_xeno_vs_xeno_MSC) <- c("Sample", "BC counts")
pdf("~/Barplot_HCT8_xeno_vs_xeno_MSC.pdf")
ggplot(HCT8_xeno_vs_xeno_MSC, aes(Sample, `BC counts`)) + geom_bar(stat = "summary", col = "black", fill="grey") + geom_point() + theme_classic() + scale_y_continuous(labels = comma_format(big.mark = ".",decimal.mark = ",")) +
  theme(axis.text=element_text(size=16), axis.title=element_text(size=18,face="bold"))
dev.off()

### HT29 
HT29_bc_counts <- bc_counts[,c(1,2,3,5,8,14,15,16,17,22,23,24,25,36,38,39,41)]
HT29_bc_counts_corr <- HT29_bc_counts[,c(4:17)]
HT29_bc_counts_corr[is.na(HT29_bc_counts_corr)] <- 0
HT29_bc_counts_corr <- as.matrix(round(cor(HT29_bc_counts_corr, method = "spearman"),2))
HT29_bc_counts_corr <- HT29_bc_counts_corr^2

HT29_mageck_counts <- mageck_read_counts[,c(1,2,3,5,8,14,15,16,17,22,23,24,25,36,38,39,41)]
HT29_mageck_with_BC_count <- merge(HT29_bc_counts, HT29_mageck_counts, by = c("sgRNA_sequence","sgRNA","Gene"))
HT29_mageck_with_BC_count <- HT29_mageck_with_BC_count[,c(4:31)]
HT29_mageck_with_BC_count[is.na(HT29_mageck_with_BC_count)] <- 0
HT29_mageck_with_BC_count_corr <- as.matrix(round(cor(HT29_mageck_with_BC_count, method = "spearman"),2))
HT29_mageck_with_BC_count_corr <- HT29_mageck_with_BC_count_corr[-c(1:14), -c(15:28)]
HT29_mageck_with_BC_count_corr <- HT29_mageck_with_BC_count_corr^2

# correlation of BC counts
pdf("~/Corrplot_HT29_BC_counts.pdf")
corrplot(HT29_bc_counts_corr, method = "color", is.corr = FALSE, col = COL2("RdBu"), col.lim = c(0.75,1),
         type="lower", order = 'original',
         addCoef.col = "black", # Add coefficient of correlation
         tl.col="black", tl.srt=10, #Text label color and rotation
         # hide correlation coefficient on the principal diagonal
         diag=TRUE,  number.digits = 2, number.cex = 0.55, tl.cex = 0.7, number.font = 0.3)
dev.off()

# correlation of BC counts with mageck read ocunts
pdf("~/Corrplot_HT29_BC_counts_with_MAGeCK_counts.pdf")
corrplot(HT29_mageck_with_BC_count_corr,method = "color", is.corr = FALSE, col = COL2("RdBu"), col.lim = c(0.75,1),
         type="lower", order = 'original',
         addCoef.col = "black", # Add coefficient of correlation
         tl.col="black", tl.srt=10, #Text label color and rotation
         # hide correlation coefficient on the principal diagonal
         diag=TRUE,  number.digits = 2, number.cex = 0.55, tl.cex = 0.7, number.font = 0.3)
dev.off()


# z score calculation
HT29_bc_counts_scale <- HT29_bc_counts[,-c(1:3)]
HT29_bc_counts_scale <- as.data.frame(scale(HT29_bc_counts_scale, center = TRUE, scale = TRUE))
write_xlsx(HT29_bc_counts_scale, "HT29_z_scores.xlsx")

# barplots
HT29_barplot <- read_xlsx("all_samples_bc_counts_with_cutoff_10_perc_of_median_from_top_one_perc.xlsx", sheet = "HT29")
HT29_invivo_vs_invitro <- HT29_barplot[,c(1,2)]
HT29_invivo_vs_invitro <- melt(HT29_invivo_vs_invitro)
colnames(HT29_invivo_vs_invitro) <- c("Sample", "BC counts")
pdf("~/Barplot_HT29_invivo_vs_invitro.pdf")
ggplot(HT29_invivo_vs_invitro, aes(Sample, `BC counts`)) + geom_bar(stat = "summary", col = "black", fill="grey") + geom_point() + theme_classic() + scale_y_continuous(labels = comma_format(big.mark = ".",decimal.mark = ",")) +
  theme(axis.text=element_text(size=16), axis.title=element_text(size=18,face="bold"))
dev.off()

HT29_barplot <- read_xlsx("all_samples_bc_counts_with_cutoff_10_perc_of_median_from_top_one_perc.xlsx", sheet = "HT29")
HT29_xeno_vs_xeno_MSC <- HT29_barplot[,c(3,4)]
HT29_xeno_vs_xeno_MSC <- melt(HT29_xeno_vs_xeno_MSC)
colnames(HT29_xeno_vs_xeno_MSC) <- c("Sample", "BC counts")
pdf("~/Barplot_HT29_xeno_vs_xeno_MSC.pdf")
ggplot(HT29_xeno_vs_xeno_MSC, aes(Sample, `BC counts`)) + geom_bar(stat = "summary", col = "black", fill="grey") + geom_point() + theme_classic() + scale_y_continuous(labels = comma_format(big.mark = ".",decimal.mark = ",")) +
  theme(axis.text=element_text(size=16), axis.title=element_text(size=18,face="bold"))
dev.off()

### DLD1 
DLD1_bc_counts <- bc_counts[,c(1,2,3,6,9,18,19,20,21,26,27,28,29,42,43,44,45)]
DLD1_bc_counts_corr <- DLD1_bc_counts[,c(4:17)]
DLD1_bc_counts_corr[is.na(DLD1_bc_counts_corr)] <- 0
DLD1_bc_counts_corr <- as.matrix(round(cor(DLD1_bc_counts_corr, method = "spearman"),2))
DLD1_bc_counts_corr <- DLD1_bc_counts_corr^2

DLD1_mageck_counts <- mageck_read_counts[,c(1,2,3,6,9,18,19,20,21,26,27,28,29,42,43,44,45)]
DLD1_mageck_with_BC_count <- merge(DLD1_bc_counts, DLD1_mageck_counts, by = c("sgRNA_sequence","sgRNA","Gene"))
DLD1_mageck_with_BC_count <- DLD1_mageck_with_BC_count[,c(4:31)]
DLD1_mageck_with_BC_count[is.na(DLD1_mageck_with_BC_count)] <- 0
DLD1_mageck_with_BC_count_corr <- as.matrix(round(cor(DLD1_mageck_with_BC_count, method = "spearman"),2))
DLD1_mageck_with_BC_count_corr <- DLD1_mageck_with_BC_count_corr[-c(1:14), -c(15:28)]
DLD1_mageck_with_BC_count_corr <- DLD1_mageck_with_BC_count_corr^2

# correlation of BC counts
pdf("~/Corrplot_DLD1_BC_counts.pdf")
corrplot(DLD1_bc_counts_corr, method = "color", is.corr = FALSE, col = COL2("RdBu"), col.lim = c(0.75,1),
         type="lower", order = 'original',
         addCoef.col = "black", # Add coefficient of correlation
         tl.col="black", tl.srt=10, #Text label color and rotation
         # hide correlation coefficient on the principal diagonal
         diag=TRUE,  number.digits = 2, number.cex = 0.55, tl.cex = 0.7, number.font = 0.3)
dev.off()

# correlation of BC counts with mageck read ocunts
pdf("~/Corrplot_DLD1_BC_counts_with_MAGeCK_counts.pdf")
corrplot(DLD1_mageck_with_BC_count_corr, method = "color", is.corr = FALSE, col = COL2("RdBu"), col.lim = c(0.75,1),
         type="lower", order = 'original',
         addCoef.col = "black", # Add coefficient of correlation
         tl.col="black", tl.srt=10, #Text label color and rotation
         # hide correlation coefficient on the principal diagonal
         diag=TRUE,  number.digits = 2, number.cex = 0.55, tl.cex = 0.7, number.font = 0.3)
dev.off()


# z score calculation
DLD1_bc_counts_scale <- DLD1_bc_counts[,-c(1:3)]
DLD1_bc_counts_scale <- as.data.frame(scale(DLD1_bc_counts_scale, center = TRUE, scale = TRUE))
write_xlsx(DLD1_bc_counts_scale, "DLD1_z_scores.xlsx")

# barplots
DLD1_barplot <- read_xlsx("all_samples_bc_counts_with_cutoff_10_perc_of_median_from_top_one_perc.xlsx", sheet = "DLD1")
DLD1_invivo_vs_invitro <- DLD1_barplot[,c(1,2)]
DLD1_invivo_vs_invitro <- melt(DLD1_invivo_vs_invitro)
colnames(DLD1_invivo_vs_invitro) <- c("Sample", "BC counts")
pdf("~/Barplot_DLD1_invivo_vs_invitro.pdf")
ggplot(DLD1_invivo_vs_invitro, aes(Sample, `BC counts`)) + geom_bar(stat = "summary", col = "black", fill="grey") + geom_point() + theme_classic() + scale_y_continuous(labels = comma_format(big.mark = ".",decimal.mark = ",")) +
  theme(axis.text=element_text(size=16), axis.title=element_text(size=18,face="bold"))
dev.off()

DLD1_barplot <- read_xlsx("all_samples_bc_counts_with_cutoff_10_perc_of_median_from_top_one_perc.xlsx", sheet = "DLD1")
DLD1_xeno_vs_xeno_MSC <- DLD1_barplot[,c(3,4)]
DLD1_xeno_vs_xeno_MSC <- melt(DLD1_xeno_vs_xeno_MSC)
colnames(DLD1_xeno_vs_xeno_MSC) <- c("Sample", "BC counts")
pdf("~/Barplot_DLD1_xeno_vs_xeno_MSC.pdf")
ggplot(DLD1_xeno_vs_xeno_MSC, aes(Sample, `BC counts`)) + geom_bar(stat = "summary", col = "black", fill="grey") + geom_point() + theme_classic() + scale_y_continuous(labels = comma_format(big.mark = ".",decimal.mark = ",")) +
  theme(axis.text=element_text(size=16), axis.title=element_text(size=18,face="bold"))
dev.off()

### all barplots in one plot
all_barplot <- read_xlsx("all_samples_bc_counts_with_cutoff_10_perc_of_median_from_top_one_perc.xlsx", sheet = "all_samples")
all <- melt(all_barplot)
colnames(all) <- c("Sample", "BC counts")
all[c('Cell_line', 'sample')] <- str_split_fixed(all$Sample, ' ', 2)
pdf("~/Barplot_all_samples.pdf")
ggplot(all, aes(x=Sample, y=`BC counts`, fill = Cell_line)) + geom_bar(stat = "summary", col = "black") + geom_point() + theme_classic() + scale_y_continuous(labels = comma_format(big.mark = ".",decimal.mark = ",")) +
  theme(axis.text=element_text(size=14), axis.title=element_text(size=16,face="bold"), axis.text.x = element_text(angle = 45, hjust=1))
dev.off()

# Man_Whitney-U Test
HCT8_inv <- all_barplot[,c(3,4)]
HCT8_inv <- melt(HCT8_inv)
HCT8_inv <- na.omit(HCT8_inv)
wilcox.test(HCT8_inv$value ~ HCT8_inv$variable) 

HT29_inv <- all_barplot[,c(7,8)]
HT29_inv <- melt(HT29_inv)
HT29_inv <- na.omit(HT29_inv)
wilcox.test(HT29_inv$value ~ HT29_inv$variable) 

DLD1_inv <- all_barplot[,c(10,11)]
DLD1_inv <- melt(DLD1_inv)
DLD1_inv <- na.omit(DLD1_inv)
wilcox.test(DLD1_inv$value ~ DLD1_inv$variable) 

test <- read.table("~/Abbildungen_with_cutoff_10_perc_of_median_of_top_one_perc/M32_combinations_remove1.txt", header = TRUE)
