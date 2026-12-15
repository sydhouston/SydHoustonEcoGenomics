
library(DESeq2)

# Load the featureCounts text file

fc_output <- read.table("/gpfs1/home/s/r/srhousto/SydHoustonEcoGenomics/Homework/myresults/featureCounts/gene_counts.txt", header = TRUE, sep = "\t", skip = 1, row.names = 1)

##################################################################################################
# Extract only the sample count columns (Column 6 onwards)
fc_output <- as.matrix(fc_output[, 6:ncol(fc_output)])

# Clean sample names (remove file paths/extensions from BAM headers)
colnames(fc_output) <- sub(".*\\.Star\\.\\.", "", colnames(fc_output))
colnames(fc_output) <- sub("_trim.*", "", colnames(fc_output))

# remove partial files. Merged versions already exist in matrix
drop <- c("F_7_1", "F_7_2", "F_32_1", "F_32_2", "F_33_1", "F_33_2")
fc_output <- fc_output[, !(colnames(fc_output) %in% drop)]

# create metadata
meta <- read.delim("/gpfs1/home/s/r/srhousto/SydHoustonEcoGenomics/Homework/mydata/sampleTable.txt")
meta$sampleName <- sub(".*_(F_.*)\\.counts$", "\\1", meta$sampleName)

num <- as.numeric(gsub("\\D", "", meta$sampleName))
isdup <- grepl("dup", meta$sampleName)
meta <- meta[order(num, isdup), ]

# make metadata sampleName the rowname
meta$sampleName <- sub("F_22_dup" , "F_22dup", meta$sampleName)
rownames(meta) <- meta$sampleName
fc_output <- fc_output[, rownames(meta)]
all(meta$sampleName == colnames(fc_output))

#make column in meta called treatment, combining condition and type
meta$treatment <- paste(meta$type, meta$condition, sep = "_")
head(meta)

#look into counts distriburtion
colSums(fc_output)
mean(colSums(fc_output))
range(colSums(fc_output))

# make Deseq object
dds <- DESeqDataSetFromMatrix(countData = fc_output, colData=meta, 
                              design= ~ treatment)
# Filter out genes with too few reads - remove all genes with counts < 15 in more than 75% of samples, so ~28)
dds <- dds[rowSums(counts(dds) >= 15) >= 28,]
nrow(dds) 
resultsNames(dds)

#save dds
saveRDS(dds, file = "dds.rds")

saveRDS(fc_output, file = "fc_output.rds")

saveRDS(meta, file = "meta.rds")
