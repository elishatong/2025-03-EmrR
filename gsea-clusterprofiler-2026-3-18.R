# BiocManager::install("clusterProfiler")
library(clusterProfiler)
library(mgsa)
library(tidyverse)
library(dplyr)

# file.exists("ecocyc.gaf")
# ?file.exists
# file.access("ecocyc.gaf")
# file.exists()

setwd("/Users/elishatong/Desktop/Intro-to-R/emrR")




# ______

# E. coli genome annotation
# BiocManager::install("org.EcK12.eg.db")
library(org.EcK12.eg.db)
# org.EcK12.eg()
head(as.list(org.EcK12.egSYMBOL)) # convert the objects to lists directly
mapIds(org.EcK12.eg.db, 'yaaJ', 'ENTREZID', keytype='SYMBOL') # or use mapIds function
keytypes(org.EcK12.eg.db)
columns(org.EcK12.eg.db)


# uniKeys <- head(keys(org.EcK12.eg.db, keytype="GENENAME"))
# cols <- c("SYMBOL", "PATH","ACCNUM","ALIAS","ENTREZID")
# select(org.EcK12.eg.db, keys=uniKeys, columns=cols, keytype="GENENAME")

# ?select
# 
# ?bitr
# help("SYMBOL")
# 
# help("org.EcK12.eg.db")

# --- practice
# 
# BiocManager::install("org.Hs.eg.db")
# library(org.Hs.eg.db)
# columns(org.Hs.eg.db)
# keytypes(org.Hs.eg.db)
# uniKeys <- head(keys(org.Hs.eg.db, keytype = "UNIPROT"))
# cols <- c("SYMBOL","PATH","GO")
# select(org.Hs.eg.db, keys=uniKeys, columns=cols, keytype="UNIPROT")


# x <- org.EcK12.egACCNUM
# # Get the entrez gene identifiers that are mapped to an ACCNUM
# mapped_genes <- mappedkeys(x)
# # Convert to a list
# xx <- as.list(x[mapped_genes])
# if(length(xx) > 0) {
#   # Get the ACCNUM for the first five genes
#   xx[1:5]
#   # Get the first one
#   xx[[1]]
# }
# 
# #For the reverse map ACCNUM2EG:
# # Convert to a list
# xx <- as.list(org.EcK12.egACCNUM2EG)
# if(length(xx) > 0){
#   # Gets the entrez gene identifiers for the first five Entrez Gene IDs
#   xx[1:5]
#   # Get the first one
#   xx[[1]]
# }


# ______


# read in all genes and subset data into useful columns
df <- read.csv("data/All-Genes-37.tsv", header = TRUE, sep = "\t")
View(df)
df <- df[,c(1,2,3,5,6,7)]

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
degs <- df$Gene

# split the data frame into sub data frames: 1 down 1 up
deg_results_list <- split(df, df$diffexpressed)

??enrichGO


# ------- attempting to convert between gene name & ensembl ID
library(org.EcK12.eg.db)
library(AnnotationDbi)


head(all_genes)
gene_table <- AnnotationDbi::select(org.EcK12.eg.db, keys=all_genes, columns=c('ENTREZID'), 
                      keytype = 'SYMBOL')

View(gene_table)

sum(is.na(gene_table$ENTREZID))
nrow(gene_table)
334/4212
?sum
??select

# remove the na values from the table
gene_table <- gene_table %>% drop_na(ENTREZID)


deg_gene_table <- AnnotationDbi::select(org.EcK12.eg.db, keys=degs, columns=c('ENTREZID'), 
                                    keytype = 'SYMBOL')
sum(is.na(deg_gene_table$ENTREZID))
nrow(deg_gene_table)
23/191
View(deg_gene_table)
deg_gene_table <- deg_gene_table %>% drop_na(ENTREZID)


# note: may need to manually add in specific genes like emrR
emrR <- "mprA"
AnnotationDbi::select(org.EcK12.eg.db, keys=emrR, columns=c('ENTREZID'), 
                                        keytype = 'SYMBOL')


flhE <- '946094' # didn't register b/c written as 'flhe' and not 'flhE'
AnnotationDbi::select(org.EcK12.eg.db, keys=flhE, columns=c('SYMBOL'), 
                                        keytype = 'ENTREZID')

entrez_allgenes <- gene_table$ENTREZID
entrez_degs <- deg_gene_table$ENTREZID
entrez_allgenes
entrez_degs

# now trying gene ontology
# universe=all_genes, 
ego <- enrichGO(gene=entrez_degs, OrgDb=org.EcK12.eg.db, keyType = "ENTREZID",
                ont="BP", pvalueCutoff=0.05, minGSSize = 5)

head(data.frame(ego))

barplot(ego, showCategory = 10)
dotplot(ego, showCategory = 20)
goplot(ego, showCategory = 10)
heatplot(ego, showCategory= 20)

?enrichGO

MF_ego <- enrichGO(gene=entrez_degs, OrgDb=org.EcK12.eg.db, keyType = "ENTREZID",
                ont="MF", pvalueCutoff=0.05, minGSSize = 5)

CC_ego <- enrichGO(gene=entrez_degs, OrgDb=org.EcK12.eg.db, keyType = "ENTREZID",
                ont="CC", pvalueCutoff=0.05, minGSSize = 5)

head(data.frame(MF_ego))
barplot(MF_ego, showCategory = 10)
dotplot(MF_ego, showCategory = 15)



head(data.frame(CC_ego))
barplot(CC_ego, showCategory = 10)
dotplot(CC_ego, showCategory = 15)

?enrichGO

# notes/to do
# update some of the NA genes to replace their names
# 
