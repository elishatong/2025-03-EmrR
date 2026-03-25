
library(ggplot2)
library(DESeq2)
library(dplyr)
library(readr) # necessary for read_delim function

# need to change working directory for this new project
getwd()
?setwd
setwd("/Users/elishatong/Desktop/Intro-to-R/emrR")
getwd()


# load tsv containing differentially expressed 37 genes
# Note: this is not all of the sequenced gene possibilities!
DEG_rna_data <- read_delim("data/DEG_191.tsv",col_names=TRUE, delim="\t")

head(DEG_rna_data)
View(DEG_rna_data)
?plotPCA

# dds_object_rna_data <- rlog(rna_data)

# ncol(rna_data)
# 
# rna_data_counts_only <- rna_data[,8:13]
# View(rna_data_counts_only)

# str(mtcars)
# head(mtcars)

# subset the DEG dataframe so only the columns with normalized values and gene names remain
colnames(DEG_rna_data)
which(colnames(DEG_rna_data) == "37_dE_3")

DEG_subset <- DEG_rna_data[,c(1,8:13)]
View(DEG_subset)
class(DEG_subset)

df_DEG_subset <- as.data.frame(DEG_subset)
View(df_DEG_subset)
class(df_DEG_subset)


# export the Locustag column as a vector of characters titled row_name_DEG
row_name_DEG <- df_DEG_subset$Locustag
nrow(df_DEG_subset)

rownames(df_DEG_subset) <- row_name_DEG


# transpose the rows and columns of teh DEG_subset tibble
df_t <- t(df_DEG_subset)

View(df_t)
str(df_t)

DEG_data_only <- df_t[2:7,]

View(DEG_data_only)

df_DEG_data_only <- as.data.frame(DEG_data_only)

View(df_DEG_data_only)
class(df_DEG_data_only)
str(df_DEG_data_only)

df_DEG_data_only_2 <- sapply(df_DEG_data_only, as.numeric)
?sapply
sapply(df_DEG_data_only_2,class)


# article on prcomp() and rnaseq
# https://divingintogeneticsandgenomics.com/post/understanding-prcomp-center-scale-arguments/

pca_result <- prcomp(df_DEG_data_only_2, scale.=TRUE, center=TRUE)
summary(pca_result)

pca_result$rotation

biplot(pca_result, main = "Biplot of Principal Components", scale = 0)
