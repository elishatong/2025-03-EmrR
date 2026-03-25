
# -- 1.1 The setup

setwd("/Users/elishatong/Desktop/Intro-to-R/emrR")

# download important packages
library(tidyverse)
library(dplyr)
library(clusterProfiler)
library(org.EcK12.eg.db)
library(AnnotationDbi)

# read in all genes and subset data into useful columns
df <- read.csv("data/All-Genes-37.tsv", header = TRUE, sep = "\t")
View(df)
df <- df[,c(1,2,3,5,6,7)]

# -- 1.2 Filtering and subsetting the data from the data

# make vector of all gene names -- note: may need to change stuff around based on how it works with package
all_genes <- df$Gene

# add a column for up/down/no for differential expression
df <- df %>% mutate(diffexpressed = case_when(
  logFC > 1 & PValue < 0.05 ~ 'Up',
  logFC < -1 & PValue < 0.05 ~ 'Down',
  PValue > 0.05 | abs(logFC) < 1 ~ 'NO'
))


# count up how many are in each column
diffexpressed_count <- factor(df$diffexpressed)
summary(diffexpressed_count)

# remove non-significant genes
df <- df[df$diffexpressed != 'NO',]
degs <- df$Gene # a vector of all of the differentially expressed genes

# create df_degs_up as a data frame of only upregulated genes, create a vector of all the upreg gene names
df_degs_up <- df[df$diffexpressed == 'Up',]
nrow(df_degs_up)
degs_up <- df_degs_up$Gene

# create df_degs_down as a data frame of only downregulated genes, create a vector of all the downreg gene names
df_degs_down <- df[df$diffexpressed == 'Down',]
nrow(df_degs_down)
degs_down <- df_degs_down$Gene


# -- 1.3 Convert gene names to EntrezID using org.EcK12.eg.db library

# -- 1.3.1 all genes

# start by converting all gene names to EntrezID
head(all_genes)
all_genes_table <- AnnotationDbi::select(org.EcK12.eg.db, keys=all_genes, columns=c('ENTREZID'), 
                                    keytype = 'SYMBOL')
View(all_genes_table)

sum(is.na(all_genes_table$ENTREZID))
nrow(all_genes_table)
334/4212


all_genes_table <- all_genes_table %>% drop_na(ENTREZID) # remove the na values from the table

# -- 1.3.2 all differentially expressed genes

degs_table <- AnnotationDbi::select(org.EcK12.eg.db, keys=degs, columns=c('ENTREZID'), 
                                    keytype = 'SYMBOL')
View(degs_table)
sum(is.na(degs_table$ENTREZID))
nrow(degs_table)
23/191

degs_table <- degs_table %>% drop_na(ENTREZID) # remove the na values from the table

# -- 1.3.3 upregulated genes only

degs_up_table <- AnnotationDbi::select(org.EcK12.eg.db, keys=degs_up, columns=c('ENTREZID'), 
                                       keytype = 'SYMBOL')
sum(is.na(degs_up_table$ENTREZID))
nrow(degs_up_table)
8/106

degs_up_table <- degs_up_table %>% drop_na(ENTREZID) # remove the na values from the table

# -- 1.3.4 downregulated genes only

degs_down_table <- AnnotationDbi::select(org.EcK12.eg.db, keys=degs_down, columns=c('ENTREZID'), 
                                          keytype = 'SYMBOL')
sum(is.na(degs_down_table$ENTREZID))
nrow(degs_down_table)
15/85

degs_down_table <- degs_down_table %>% drop_na(ENTREZID) # remove the na values from the table

# -- 1.4 extract EntrezID for each category of gene

entrez_all_genes <- all_genes_table$ENTREZID
entrez_degs <- degs_table$ENTREZID
entrez_degs_up <- degs_up_table$ENTREZID
entrez_degs_down <- degs_down_table$ENTREZID


# -- 1.5 Gene ontology

# -- 1.5.1 compare degs to all_genes
# biological process
BP_ego <- enrichGO(gene=entrez_degs, universe=entrez_all_genes, OrgDb=org.EcK12.eg.db, 
                keyType = "ENTREZID", ont="BP", pvalueCutoff=0.05, minGSSize = 5)

head(data.frame(BP_ego))


# trying to look at specific genes in a category
slotNames(BP_ego)
target_genes <- BP_ego@result$geneID[1] # to access genes in the first enriched term
target_genes_list <- unlist(strsplit(target_genes, split = "/"))

target_genes_table <- AnnotationDbi::select(org.EcK12.eg.db, keys=target_genes_list, columns=c('SYMBOL'), 
                                            keytype = 'ENTREZID')
View(target_genes_table)



barplot(BP_ego, showCategory = 10)

# molecular function
MF_ego <- enrichGO(gene=entrez_degs, universe=entrez_all_genes, OrgDb=org.EcK12.eg.db, 
                   keyType = "ENTREZID", ont="MF", pvalueCutoff=0.05, minGSSize = 5)
barplot(MF_ego, showCategory = 10)

# cellular component
CC_ego <- enrichGO(gene=entrez_degs, universe=entrez_all_genes, OrgDb=org.EcK12.eg.db, 
                   keyType = "ENTREZID", ont="CC", pvalueCutoff=0.05, minGSSize = 5)
barplot(CC_ego, showCategory = 10)


# -- 1.5.2 compare degs_up to all_genes
# biological process
BP_up_ego <- enrichGO(gene=entrez_degs_up, universe=entrez_all_genes, OrgDb=org.EcK12.eg.db, 
                      keyType = "ENTREZID", ont="BP", pvalueCutoff=0.05, minGSSize = 5)
dotplot(BP_up_ego, showCategory = 20)
# emapplot(BP_up_ego, showCategory = 10)

# molecular function
MF_up_ego <- enrichGO(gene=entrez_degs_up, universe=entrez_all_genes, OrgDb=org.EcK12.eg.db, 
                      keyType = "ENTREZID", ont="MF", pvalueCutoff=0.05, minGSSize = 5)
dotplot(MF_up_ego, showCategory = 20)

# cellular component
CC_up_ego <- enrichGO(gene=entrez_degs_up, universe=entrez_all_genes, OrgDb=org.EcK12.eg.db, 
                      keyType = "ENTREZID", ont="CC", pvalueCutoff=0.05, minGSSize = 5)
dotplot(CC_up_ego, showCategory = 20)


# -- 1.5.3 compare degs_down to all_genes
# biological process
BP_down_ego <- enrichGO(gene=entrez_degs_down, universe=entrez_all_genes, OrgDb=org.EcK12.eg.db, 
                      keyType = "ENTREZID", ont="BP", pvalueCutoff=0.05, minGSSize = 5)
dotplot(BP_down_ego, showCategory = 10)

# molecular function
MF_down_ego <- enrichGO(gene=entrez_degs_down, universe=entrez_all_genes, OrgDb=org.EcK12.eg.db, 
                        keyType = "ENTREZID", ont="MF", pvalueCutoff=0.05, minGSSize = 5)
dotplot(MF_down_ego, showCategory = 10)

# cellular component
CC_down_ego <- enrichGO(gene=entrez_degs_down, universe=entrez_all_genes, OrgDb=org.EcK12.eg.db, 
                        keyType = "ENTREZID", ont="CC", pvalueCutoff=0.05, minGSSize = 5)
dotplot(CC_down_ego, showCategory = 10)



# next steps -- 
# still need to make a good version of gene ids where mprA and other miswritten genes still register
# identify specific genes that belong to each category
# understand importance of GO, look at other papers?

