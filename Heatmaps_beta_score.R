library(data.table)
library(tibble)
library(tidyverse)
library(pheatmap)
library(dplyr)
library(readxl)

make_bold_names <- function(mat, row_or_col, rc_names) {
  bold_names <- row_or_col(mat)
  ids <- rc_names %>% match(row_or_col(mat))
  ids %>%
    walk(
      function(i)
        bold_names[i] <<-
        bquote(bold(.(row_or_col(mat)[i]))) %>%
        as.expression()
    )
  bold_names
}


setwd("~/DepMap_data/")

# CSV files downloaded from DepMap
CRISPR_gene_effect <- fread("CRISPR_gene_effect.csv", sep = ",")
cell_line <- read.csv("sample_info.csv", sep = ",")


# DLD1: ACH-001061
# HT29: ACH-000552
# HCT8: ACH-001084

## filter genes and cell lines

CRISPR_gene_effect <- filter(CRISPR_gene_effect, CRISPR_gene_effect$DepMap_ID == "ACH-001061" | CRISPR_gene_effect$DepMap_ID == "ACH-000552" | CRISPR_gene_effect$DepMap_ID == "ACH-001084")
CRISPR_gene_effect <- t(CRISPR_gene_effect)
colnames(CRISPR_gene_effect) <- CRISPR_gene_effect[1,]
CRISPR_gene_effect <- CRISPR_gene_effect[-1, ] 
rownames_gene_list <- as.data.frame(gsub(" .*", "", rownames(CRISPR_gene_effect)))
rownames(CRISPR_gene_effect) <- rownames_gene_list[,1]
CRISPR_gene_effect <- as.data.frame(CRISPR_gene_effect)
CRISPR_gene_effect <- rownames_to_column(CRISPR_gene_effect, "gene")


library_ref <- read.table("library_reference.txt")
library_ref <- as.list(library_ref$V3)

CRISPR_gene_effect <- CRISPR_gene_effect[CRISPR_gene_effect$gene %in% library_ref, ]
colnames(CRISPR_gene_effect) <- c("Gene", "HT29", "DLD1")
CRISPR_gene_effect$HT29 <- as.numeric(CRISPR_gene_effect$HT29)
CRISPR_gene_effect$DLD1 <- as.numeric(CRISPR_gene_effect$DLD1)
CRISPR_gene_effect2 <- CRISPR_gene_effect[,-1]
rownames(CRISPR_gene_effect2) <- CRISPR_gene_effect[,1]
CRISPR_gene_effect2 <- as.matrix(CRISPR_gene_effect2)


#pheatmap(CRISPR_gene_effect2, fontsize = 3, cellwidth = 5, cellheight = 5, cluster_rows = T, cluster_cols = F)

setwd("~/heatmaps/")

## only DLD1
DLD1 <- read_xlsx("DLD1_mle_output.xlsx")
DLD1 %<>% remove_rownames %>% column_to_rownames(var="Gene")
DLD1 <- DLD1[,c(1,6,11,16,21,26,31,36,41,46)]
DLD1 <- DLD1[,c(10,2,1)]
DLD1 <- as.matrix(DLD1)
colnames(DLD1) <- gsub("beta", "", colnames(DLD1))
colnames(DLD1) <- gsub("[|]", "", colnames(DLD1))
DLD1_filter <- merge(DLD1, CRISPR_gene_effect2, by = 'row.names', all = FALSE)
DLD1 <- t(DLD1)
rownames_all <- rownames(DLD1)
colnames_all <- colnames(DLD1)
pheatmap(DLD1, fontsize = 7, cellwidth = 8, cellheight = 8, cluster_rows = F, cluster_cols = T, labels_row = make_bold_names(DLD1, rownames, rownames_all),
         labels_col = make_bold_names(DLD1, colnames, colnames_all))


colnames(DLD1_filter)[1] <- "Gene" 
DLD1_filter <- DLD1_filter[,-12]
colnames(DLD1_filter)[12] <- "DLD1_DepMap"
DLD1_filter %<>% remove_rownames %>% column_to_rownames(var="Gene")
DLD1_filter <- t(DLD1_filter)
rownames_all <- rownames(DLD1_filter)
colnames_all <- colnames(DLD1_filter)
pheatmap(DLD1_filter, fontsize = 7, cellwidth = 8, cellheight = 8, cluster_rows = T, cluster_cols = T, labels_row = make_bold_names(DLD1_filter, rownames, rownames_all),
         labels_col = make_bold_names(DLD1_filter, colnames, colnames_all))

## only HT29
HT29 <- read_xlsx("HT29_mle_output.xlsx")
HT29 %<>% remove_rownames %>% column_to_rownames(var="Gene")
HT29 <- HT29[,c(1,6,11,16,21,26,31,36,41,46)]
HT29 <- HT29[,c(10,2,1)]
HT29 <- as.matrix(HT29)
colnames(HT29) <- gsub("beta", "", colnames(HT29))
colnames(HT29) <- gsub("[|]", "", colnames(HT29))
HT29_filter <- merge(HT29, CRISPR_gene_effect2, by = 'row.names', all = FALSE)
HT29 <- t(HT29)
rownames_all <- rownames(HT29)
colnames_all <- colnames(HT29)
pheatmap(HT29, fontsize = 7, cellwidth = 8, cellheight = 8, cluster_rows = F, cluster_cols = T, labels_row = make_bold_names(HT29, rownames, rownames_all),
         labels_col = make_bold_names(HT29, colnames, colnames_all))


colnames(HT29_filter)[1] <- "Gene" 
HT29_filter <- HT29_filter[,-13]
colnames(HT29_filter)[12] <- "HT29_DepMap"
HT29_filter %<>% remove_rownames %>% column_to_rownames(var="Gene")
HT29_filter <- t(HT29_filter)
rownames_all <- rownames(HT29_filter)
colnames_all <- colnames(HT29_filter)
pheatmap(HT29_filter, fontsize = 7, cellwidth = 8, cellheight = 8, cluster_rows = T, cluster_cols = T, labels_row = make_bold_names(HT29_filter, rownames, rownames_all),
         labels_col = make_bold_names(HT29_filter, colnames, colnames_all))

## only HCT8
HCT8 <- read_xlsx("HCT8_mle_output.xlsx")
HCT8 %<>% remove_rownames %>% column_to_rownames(var="Gene")
HCT8 <- HCT8[,c(1,6,11,16,21,26,31,36,41,46)]
HCT8 <- HCT8[,c(10,2,1)]
HCT8 <- as.matrix(HCT8)
colnames(HCT8) <- gsub("beta", "", colnames(HCT8))
colnames(HCT8) <- gsub("[|]", "", colnames(HCT8))
HCT8 <- t(HCT8)
rownames_all <- rownames(HCT8)
colnames_all <- colnames(HCT8)
pheatmap(HCT8, fontsize = 7, cellwidth = 8, cellheight = 8, cluster_rows = F, cluster_cols = T, labels_row = make_bold_names(HCT8, rownames, rownames_all),
         labels_col = make_bold_names(HCT8, colnames, colnames_all))

