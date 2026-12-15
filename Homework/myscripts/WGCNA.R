# Setting the working directory
setwd("~/SydHoustonEcoGenomics/Homework/myresults")

library(WGCNA); options(stringsAsFactors = FALSE);
library(DESeq2)
library(ggplot2)
library(tidyverse)
library(CorLevelPlot) 
library(gridExtra)
library(Rmisc) 

# 1. Imported the dds file and preform deseq ----------------------------------
counts_matrix <- readRDS("fc_output.rds")
dds <- readRDS("deseq/dds.rds")
sample_metadata <- as.data.frame(colData(dds))

dim(counts_matrix) # 54646 x 37
dim(dds) # 12608 x 37

# Run the DESeq model to test for differential gene expression
dds <- DESeq(dds)

# 2. QC - outlier detection ---------------------------------------------------
gsg <- goodSamplesGenes(t(counts_matrix))
summary(gsg)
      #             Length  Class  Mode   
      # goodGenes   54646  -none- logical
      # goodSamples    37  -none- logical
      # allOK           1  -none- logical
gsg$allOK # FALSE
table(gsg$goodGenes)
table(gsg$goodSamples) # TRUE = 37, all 37 samples passed (some genes did not though)

# Detect outlier samples - hierarchical clustering - method 1
htree <- hclust(dist(t(counts_matrix)), method = "average")
plot(htree)
# shows that f49 and f3 (mostly f49) may be outlier samples

# pca, also checking for outliers
pca <- prcomp(t(counts_matrix))
pca.dat <- pca$x
pca.var <- pca$sdev^2
pca.var.percent <- round(pca.var/sum(pca.var)*100, digits = 2)
pca.dat <- as.data.frame(pca.dat)
ggplot(pca.dat, aes(PC1, PC2)) +
  geom_point() +
  geom_text(label = rownames(pca.dat)) +
  labs(x = paste0('PC1: ', pca.var.percent[1], ' %'),
       y = paste0('PC2: ', pca.var.percent[2], ' %'))

# f3 and f49 are also outliers again

# 3. Normalization -----------------------------------------------------------------------------
colData <- row.names(sample_metadata)

# Check if all samples are present in both
all(colData %in% colnames(counts_matrix))

# Check if all samples are in the same order
all(colData == colnames(counts_matrix))

# Perform variance stabilization
dds_norm <- vst(dds)

# Get normalized counts
norm.counts <- assay(dds_norm) %>% 
  t()

# Checking genes again after normalization
goodSamplesGenes(norm.counts)$allOK # TRUE

# 4. Network Construction  ---------------------------------------------------
# Choose a set of soft-thresholding powers
power <- c(c(1:10), seq(from = 12, to = 50, by = 2))

# Call the network topology analysis function; this step takes a couple minutes
sft <- pickSoftThreshold(norm.counts,
                         powerVector = power,
                         networkType = "signed",
                         verbose = 5)


sft.data <- sft$fitIndices 

# visualization to pick power

a1 <- ggplot(sft.data, aes(Power, SFT.R.sq, label = Power)) +
  geom_point() +
  geom_text(nudge_y = 0.1) +
  geom_hline(yintercept = 0.8, color = 'red') +
  labs(x = 'Power', y = 'Scale free topology model fit, signed R^2') +
  theme_classic()


a2 <- ggplot(sft.data, aes(Power, mean.k., label = Power)) +
  geom_point() +
  geom_text(nudge_y = 0.1) +
  labs(x = 'Power', y = 'Mean Connectivity') +
  theme_classic()

grid.arrange(a1, a2, nrow = 2)

# choosing a power of 18 because it is the first point over the red threshold line. 

# Convert matrix to numeric
norm.counts[] <- sapply(norm.counts, as.numeric)

soft_power <- 18 # First tested power with R^2 above 0.8

temp_cor <- cor
cor <- WGCNA::cor


bwnet <- blockwiseModules(norm.counts,
                          maxBlockSize = 13000,
                          minModuleSize = 30,
                          reassignThreshold = 0,
                          networkType = "signed",
                          TOMType = "signed",
                          power = soft_power,
                          mergeCutHeight = 0.25,
                          numericLabels = F,
                          randomSeed = 1234,
                          verbose = 3)

saveRDS(bwnet, file = "bwnet.rds")

bwnet <- readRDS("bwnet.rds")

cor <- temp_cor

# 5. Module Eigengenes ---------------------------------------------------------
module_eigengenes <- bwnet$MEs

# Assign module membership to each gene
module.gene.mapping <- as.data.frame(bwnet$colors)
head(module_eigengenes)

# get number of genes for each module
table(bwnet$colors)

# Plot the dendrogram and the module colors before and after merging underneath
plotDendroAndColors(bwnet$dendrograms[[1]], cbind(bwnet$unmergedColors, bwnet$colors),
                    c("unmerged", "merged"),
                    dendroLabels = FALSE,
                    addGuide = TRUE,
                    hang= 0.03,
                    guideHang = 0.05)

# grey module = all genes that doesn't fall into other modules were assigned to the grey module
# with higher soft power, more genes fall into the grey module

# Now working on comparing WGCNA results between the groups --------------------

# getting rid of the values that arent assigned 
ME <- module_eigengenes[, colnames(module_eigengenes) != "MEgrey"]

# listing out all of the comparisons
comparisons <- list(
   # Within size selection treatments
  SS_LPS_vs_SS_Saline = c("SS_LPS", "SS_Saline"),
  RS_LPS_vs_RS_Saline = c("RS_LPS", "RS_Saline"),
  LS_LPS_vs_LS_Saline = c("LS_LPS", "LS_Saline"),
  
  # Between size selection treatments: LPS
  SS_vs_RS_LPS = c("SS_LPS", "RS_LPS"),
  LS_vs_RS_LPS = c("LS_LPS", "RS_LPS"),
  
  # Between size selection treatments: Saline
  SS_vs_RS_Saline = c("SS_Saline", "RS_Saline"),
  LS_vs_RS_Saline = c("LS_Saline", "RS_Saline"))

# make a plot to save the results later on
pairwise_effects <- matrix(NA_real_,
                           nrow = ncol(ME),
                           ncol = length(comparisons),
                           dimnames = list(colnames(ME), names(comparisons)))

pairwise.pvals <- pairwise_effects

# Perform t-tests for each module and comparison

# using "a nested for-loop"

# colnames(ME): has the names of all 22 modules. This loop goes through every
# modules one at a time and does all 7 experimental comparisons inside of them.
# then the difference in mean eigengene values is calculated to determine the magnitude
# and direction of the difference between treatment groups, and then also perform a t-test
# to assess statistical significance. then the results for both of those are stored in their 
# matricies. (i think 154 total comparisons)


for (module in colnames(ME)) {
  for (comparison in names(comparisons)) {
    group1 <- ME[sample_metadata$treatment == comparisons[[comparison]][1], module]
    group2 <- ME[sample_metadata$treatment == comparisons[[comparison]][2], module]
    
    pairwise_effects[module, comparison] <- mean(group1) - mean(group2)
    
    pairwise.pvals[module, comparison] <- t.test(group1, group2)$p.value
  }
}

round(pairwise_effects, 3)
round(pairwise.pvals, 4)

# adding stars to the significant p values
stars <- ifelse(pairwise.pvals < 0.05, "★", "")

# Center the color scale around zero
max_effect <- max(abs(pairwise_effects))

# loading pretty heatmaps
library(pheatmap)

# Define heatmap colors
heat_colors <- colorRampPalette(c("dodgerblue3", "lightblue1",
                                  "white", "pink", "red4"))(100)

# Plot pairwise comparisons
heatmap <- pheatmap(pairwise_effects,
                    scale = "none",
                    color = heat_colors,
                    cluster_rows = FALSE,
                    cluster_cols = FALSE,
                    display_numbers = stars,
                    number_color = "black",
                    border_color = "grey60",
                    gaps_col = c(3, 5),
                    cellheight = 15,
                    fontsize = 10,
                    fontsize_number = 12,
                    main = "Eigengene Module Differences Between Treatments")

heatmap

ggsave("WGCNA_pairwise_heatmap.png",
       plot = heatmap$gtable,
       width = 10,
       height = 10,
       units = "in",
       dpi = 300,
       bg = "white")

# significant cells from this: ss immune/midnight blue, ss immune/light green, 
# ss immune/light yellow, ss vs rs saline/pink, ss vs rs saline/tan

# pulling out the p values that were significant (listed above)
sig <- which(pairwise.pvals < 0.05, arr.ind = TRUE)

# making a new table of these comparisons that has everything im gonna need
sig_results <- data.frame(
  module = rownames(pairwise.pvals)[sig[,1]],
  comparison = colnames(pairwise.pvals)[sig[,2]],
  effect = pairwise_effects[sig],
  pvalue = pairwise.pvals[sig]
)

sig_results

# using the significant results to now investigate the hub genes from their modules

# getting the top hub genes for each module
hubs <- chooseTopHubInEachModule(norm.counts, bwnet$colors,
                                 power = soft_power,
                                 type = "signed", omitColors = "")

# getting hub genes for modules of interest (the significant ones)
hubs["lightyellow"] # "hspe1"
hubs["lightgreen"] # "cyba" 
hubs["midnightblue"] # "tap1" 
hubs["tan"] # "heatr3"
hubs["pink"] # "ergic3" 

# combining the module eigengene values with the sample metadata
groups <- sample_metadata[, c("type", "condition")]

module_eigengene.metadata <- merge(groups, module_eigengenes,
                                   by = "row.names")

# light yellow -------------------------------------
MElightyellow_summary <- summarySE(module_eigengene.metadata,
                                   measurevar = "MElightyellow",
                                   groupvars = c("type", "condition"))

p_lightyellow <- ggplot(MElightyellow_summary,
                        aes(x = as.factor(type), y = MElightyellow,
                            color = condition, fill = condition, shape = condition)) +
  geom_hline(yintercept = 0, linetype = "dashed",
             color = "grey50", linewidth = 0.5) +
  geom_point(size = 5, stroke = 1.5) +
  geom_errorbar(aes(ymin = MElightyellow-se,
                    ymax = MElightyellow+se), width = .15) +
  geom_line(aes(group = condition)) +
  scale_color_manual(values = c("red4", "dodgerblue3"),
                     aesthetics = c("color", "fill")) +
  scale_shape_manual(values = c(21,22)) +
  xlab("Size Selection Treatment") +
  ylab("Module Eigengene") +
  ggtitle("Light Yellow (71 Genes)") +
  annotate("text", x = 3,
           y = max(with(subset(MElightyellow_summary, type == "SS"),
                        MElightyellow + se)) + 0.02,
           label = "★", size = 9) +
  theme_classic() +
  theme(
    plot.title = element_text(face = "bold", size = 18, hjust = 0.5),
    axis.title = element_text(face = "bold", size = 14),
    axis.text = element_text(size = 12, color = "black"),
    axis.line = element_line(linewidth = 0.8),
    plot.margin = margin(0,6,0,6),
    legend.position = "none"
  )

p_lightyellow

# light green -------------------------------------
MElightgreen_summary <- summarySE(module_eigengene.metadata,
                                  measurevar = "MElightgreen",
                                  groupvars = c("type", "condition"))

p_lightgreen <- ggplot(MElightgreen_summary,
                       aes(x = as.factor(type), y = MElightgreen,
                           color = condition, fill = condition, shape = condition)) +
  geom_hline(yintercept = 0, linetype = "dashed",
             color = "grey50", linewidth = 0.5) +
  geom_point(size = 5, stroke = 1.5) +
  geom_errorbar(aes(ymin = MElightgreen-se,
                    ymax = MElightgreen+se), width = .15) +
  geom_line(aes(group = condition)) +
  scale_color_manual(values = c("red4", "dodgerblue3"),
                     aesthetics = c("color", "fill")) +
  scale_shape_manual(values = c(21,22)) +
  xlab("Size Selection Treatment") +
  ylab("Module Eigengene") +
  ggtitle("Light Green (80 Genes)") +
  annotate("text", x = 3,
           y = max(with(subset(MElightgreen_summary, type == "SS"),
                        MElightgreen + se)) + 0.02,
           label = "★", size = 9) +
  theme_classic() +
  theme(
    plot.title = element_text(face = "bold", size = 18, hjust = 0.5),
    axis.title = element_text(face = "bold", size = 14),
    axis.text = element_text(size = 12, color = "black"),
    axis.line = element_line(linewidth = 0.8),
    plot.margin = margin(0,6,0,6),
    legend.position = "none"
  )

p_lightgreen

# midnight blue  ----------------------------------
MEmidnightblue_summary <- summarySE(module_eigengene.metadata,
                                    measurevar = "MEmidnightblue",
                                    groupvars = c("type", "condition"))

p_midnightblue <- ggplot(MEmidnightblue_summary,
                         aes(x = as.factor(type), y = MEmidnightblue,
                             color = condition, fill = condition, shape = condition)) +
  geom_hline(yintercept = 0, linetype = "dashed",
             color = "grey50", linewidth = 0.5) +
  geom_point(size = 5, stroke = 1.5) +
  geom_errorbar(aes(ymin = MEmidnightblue-se,
                    ymax = MEmidnightblue+se), width = .15) +
  geom_line(aes(group = condition)) +
  scale_color_manual(values = c("red4", "dodgerblue3"),
                     aesthetics = c("color", "fill")) +
  scale_shape_manual(values = c(21,22)) +
  xlab("Size Selection Treatment") +
  ylab("Module Eigengene") +
  ggtitle("Midnight Blue (291 Genes)") +
  annotate("text", x = 3,
           y = max(with(subset(MEmidnightblue_summary, type == "SS"),
                        MEmidnightblue + se)) + 0.02,
           label = "★", size = 9) +
  theme_classic() +
  theme(
    plot.title = element_text(face = "bold", size = 18, hjust = 0.5),
    axis.title = element_text(face = "bold", size = 14),
    axis.text = element_text(size = 12, color = "black"),
    axis.line = element_line(linewidth = 0.8),
    plot.margin = margin(0,6,0,6),
    legend.position = "none"
  )

p_midnightblue

# tan ---------------------------------------------
MEtan_summary <- summarySE(module_eigengene.metadata,
                           measurevar = "MEtan",
                           groupvars = c("type", "condition"))

# calculating the significance bracket height, using a bracket because the 
# significant difference is between size treatment for the next 2, not the 
# eigengene difference. 
tan_height <- max(with(subset(MEtan_summary,
                              type %in% c("RS", "SS") &
                                condition == "Saline"),
                       MEtan + se)) + 0.02

p_tan <- ggplot(MEtan_summary,
                aes(x = as.factor(type), y = MEtan,
                    color = condition, fill = condition, shape = condition)) +
  geom_hline(yintercept = 0, linetype = "dashed",
             color = "grey50", linewidth = 0.5) +
  geom_point(size = 5, stroke = 1.5) +
  geom_errorbar(aes(ymin = MEtan-se,
                    ymax = MEtan+se), width = .15) +
  geom_line(aes(group = condition)) +
  scale_color_manual(values = c("red4", "dodgerblue3"),
                     aesthetics = c("color", "fill")) +
  scale_shape_manual(values = c(21,22)) +
  xlab("Size Selection Treatment") +
  ylab("Module Eigengene") +
  ggtitle("Tan (397 Genes)") +
  annotate("segment", x = 2, xend = 3,
           y = tan_height, yend = tan_height) +
  annotate("segment", x = c(2,3), xend = c(2,3),
           y = tan_height, yend = tan_height - 0.01) +
  annotate("text", x = 2.5, y = tan_height + 0.02,
           label = "★", size = 9, color = "dodgerblue3") +
  theme_classic() +
  theme(
    plot.title = element_text(face = "bold", size = 18, hjust = 0.5),
    axis.title = element_text(face = "bold", size = 14),
    axis.text = element_text(size = 12, color = "black"),
    axis.line = element_line(linewidth = 0.8),
    plot.margin = margin(0,6,0,6),
    legend.position = "none"
  )

p_tan

# pink --------------------------------------------
MEpink_summary <- summarySE(module_eigengene.metadata,
                            measurevar = "MEpink",
                            groupvars = c("type", "condition"))

# calculating significance bracket height (same reason as above)
pink_height <- max(with(subset(MEpink_summary,
                               type %in% c("RS", "SS") &
                                 condition == "Saline"),
                        MEpink + se)) + 0.02

p_pink <- ggplot(MEpink_summary,
                 aes(x = as.factor(type), y = MEpink,
                     color = condition, fill = condition, shape = condition)) +
  geom_hline(yintercept = 0, linetype = "dashed",
             color = "grey50", linewidth = 0.5) +
  geom_point(size = 5, stroke = 1.5) +
  geom_errorbar(aes(ymin = MEpink-se,
                    ymax = MEpink+se), width = .15) +
  geom_line(aes(group = condition)) +
  scale_color_manual(values = c("red4", "dodgerblue3"),
                     aesthetics = c("color", "fill")) +
  scale_shape_manual(values = c(21,22)) +
  xlab("Size Selection Treatment") +
  ylab("Module Eigengene") +
  ggtitle("Pink (757 Genes)") +
  annotate("segment", x = 2, xend = 3,
           y = pink_height, yend = pink_height) +
  annotate("segment", x = c(2,3), xend = c(2,3),
           y = pink_height, yend = pink_height - 0.01) +
  annotate("text", x = 2.5, y = pink_height + 0.02,
           label = "★", size = 9, color = "dodgerblue3") +
  theme_classic() +
  theme(
    plot.title = element_text(face = "bold", size = 18, hjust = 0.5),
    axis.title = element_text(face = "bold", size = 14),
    axis.text = element_text(size = 12, color = "black"),
    axis.line = element_line(linewidth = 0.8),
    plot.margin = margin(0,6,0,6),
    legend.position = "none"
  )

p_pink

# combining the graphs into figures
library(patchwork)

# first figure - the three modules with significant 
# differences between LPS and saline within SS.

figure1 <- (p_lightyellow + p_lightgreen + p_midnightblue) +
  plot_layout(ncol = 3, guides = "collect") &
  theme(legend.position = "bottom")

figure1

# figure 2 - the modules with SS vs RS differences under Saline conditions
figure2 <- (p_tan + p_pink) +
  plot_layout(ncol = 2, guides = "collect") &
  theme(legend.position = "bottom")

figure2

# saving both of the figures yayyyyy

ggsave("../myresults/figures/WGCNA_LPS_vs_Saline_modules.png",
       plot = figure1,
       width = 13, height = 6,
       units = "in", dpi = 300, bg = "white")

ggsave("../myresults/figures/WGCNA_SS_vs_RS_Saline_modules.png",
       plot = figure2,
       width = 9, height = 6,
       units = "in", dpi = 300, bg = "white")

# Writing CSVs for Emma to preform topGO on

# Extract gene IDs for each module
lightyellow_shortIDs <- names(bwnet$colors)[bwnet$colors == "lightyellow"]
lightgreen_shortIDs <- names(bwnet$colors)[bwnet$colors == "lightgreen"]
midnightblue_shortIDs <- names(bwnet$colors)[bwnet$colors == "midnightblue"]
tan_shortIDs <- names(bwnet$colors)[bwnet$colors == "tan"]
pink_shortIDs <- names(bwnet$colors)[bwnet$colors == "pink"]

write.csv(data.frame(shortID = lightyellow_shortIDs),
          "wgcna/lightyellow_module_genes.csv", row.names = FALSE)

write.csv(data.frame(shortID = lightgreen_shortIDs),
          "wgcna/lightgreen_module_genes.csv", row.names = FALSE)

write.csv(data.frame(shortID = midnightblue_shortIDs),
          "wgcna/midnightblue_module_genes.csv", row.names = FALSE)

write.csv(data.frame(shortID = tan_shortIDs),
          "wgcna/tan_module_genes.csv", row.names = FALSE)

write.csv(data.frame(shortID = pink_shortIDs),
          "wgcna/pink_module_genes.csv", row.names = FALSE)


# trying to use module membership -----------------------------------------------

# [gene significance vs module membership]
# how closely each gene is correlated with each module eigengene
geneModuleMembership <- WGCNA::cor(norm.counts,
                                   module_eigengenes,
                                   use = "p")

# calculate gene significance for LPS vs saline within SS
SS_samples <- sample_metadata$treatment %in% c("SS_LPS", "SS_Saline")
SS_trait <- as.numeric(sample_metadata$condition[SS_samples] == "LPS")
GS_SS <- WGCNA::cor(norm.counts[SS_samples, ],
                    SS_trait, use = "p")

# calculate gene significance for SS vs RS within saline
Saline_samples <- sample_metadata$treatment %in% c("SS_Saline", "RS_Saline")
Saline_trait <- as.numeric(sample_metadata$type[Saline_samples] == "SS")

GS_Saline <- WGCNA::cor(norm.counts[Saline_samples, ],
                        Saline_trait, use = "p")

# make a dataframe for each module with its genes, MM, and GS
# light yellow
moduleGenes <- bwnet$colors == "lightyellow"
lightyellow_GSMM <- data.frame(
  gene = colnames(norm.counts)[moduleGenes],
  MM = abs(geneModuleMembership[moduleGenes, "MElightyellow"]),
  GS = abs(GS_SS[moduleGenes, 1])
)

# light green
moduleGenes <- bwnet$colors == "lightgreen"
lightgreen_GSMM <- data.frame(
  gene = colnames(norm.counts)[moduleGenes],
  MM = abs(geneModuleMembership[moduleGenes, "MElightgreen"]),
  GS = abs(GS_SS[moduleGenes, 1])
)

# midnight blue
moduleGenes <- bwnet$colors == "midnightblue"
midnightblue_GSMM <- data.frame(
  gene = colnames(norm.counts)[moduleGenes],
  MM = abs(geneModuleMembership[moduleGenes, "MEmidnightblue"]),
  GS = abs(GS_SS[moduleGenes, 1])
)

# tan
moduleGenes <- bwnet$colors == "tan"
tan_GSMM <- data.frame(
  gene = colnames(norm.counts)[moduleGenes],
  MM = abs(geneModuleMembership[moduleGenes, "MEtan"]),
  GS = abs(GS_Saline[moduleGenes, 1])
)

# pink
moduleGenes <- bwnet$colors == "pink"
pink_GSMM <- data.frame(
  gene = colnames(norm.counts)[moduleGenes],
  MM = abs(geneModuleMembership[moduleGenes, "MEpink"]),
  GS = abs(GS_Saline[moduleGenes, 1]))

# now plotting each data frame (gene significane vs module membership)

# light yellow
lightyellow_cor <- cor.test(lightyellow_GSMM$MM, lightyellow_GSMM$GS)

GSMM_lightyellow <- ggplot(lightyellow_GSMM, aes(x = MM, y = GS)) +
  geom_point(color = "goldenrod3", size = 1.2,
             shape = 1, stroke = 0.5, alpha = 0.7) +
  geom_smooth(method = "lm", color = "black",
              se = FALSE, linewidth = 0.6) +
  geom_label(data = subset(lightyellow_GSMM, gene == hubs["lightyellow"]),
             aes(label = gene), fill = "white", color = "black",
             size = 3.5, fontface = "bold", vjust = -0.8) +
  xlab("Module Membership") +
  ylab("Gene Significance") +
  ggtitle("Light Yellow (71 Genes)",
          subtitle = paste0("r = ", round(lightyellow_cor$estimate, 2),
                            ", p = ", signif(lightyellow_cor$p.value, 2))) +
  coord_cartesian(xlim = c(0.2, 1)) +
  ylim(0, 1) +
  theme_classic() +
  theme(
    plot.title = element_text(face = "bold", size = 14, hjust = 0.5),
    plot.subtitle = element_text(size = 11, hjust = 0.5),
    axis.title = element_text(face = "bold", size = 12),
    axis.text = element_text(size = 10, color = "black")
  )

GSMM_lightyellow

# light green
lightgreen_cor <- cor.test(lightgreen_GSMM$MM, lightgreen_GSMM$GS)

GSMM_lightgreen <- ggplot(lightgreen_GSMM, aes(x = MM, y = GS)) +
  geom_point(color = "darkolivegreen3", size = 1.2,
             shape = 1, stroke = 0.5, alpha = 0.7) +
  geom_smooth(method = "lm", color = "black",
              se = FALSE, linewidth = 0.6) +
  geom_label(data = subset(lightgreen_GSMM, gene == hubs["lightgreen"]),
             aes(label = gene), fill = "white", color = "black",
             size = 3.5, fontface = "bold", vjust = -0.8) +
  xlab("Module Membership") +
  ylab("Gene Significance") +
  ggtitle("Light Green (80 Genes)",
          subtitle = paste0("r = ", round(lightgreen_cor$estimate, 2),
                            ", p = ", signif(lightgreen_cor$p.value, 2))) +
  coord_cartesian(xlim = c(0.2, 1)) +
  ylim(0, 1) +
  theme_classic() +
  theme(
    plot.title = element_text(face = "bold", size = 14, hjust = 0.5),
    plot.subtitle = element_text(size = 11, hjust = 0.5),
    axis.title = element_text(face = "bold", size = 12),
    axis.text = element_text(size = 10, color = "black")
  )

GSMM_lightgreen

# midnight blue
midnightblue_cor <- cor.test(midnightblue_GSMM$MM, midnightblue_GSMM$GS)

GSMM_midnightblue <- ggplot(midnightblue_GSMM, aes(x = MM, y = GS)) +
  geom_point(color = "dodgerblue4", size = 1.2,
             shape = 1, stroke = 0.5, alpha = 0.7) +
  geom_smooth(method = "lm", color = "black",
              se = FALSE, linewidth = 0.6) +
  geom_label(data = subset(midnightblue_GSMM, gene == hubs["midnightblue"]),
             aes(label = gene), fill = "white", color = "black",
             size = 3.5, fontface = "bold", vjust = -0.8) +
  xlab("Module Membership") +
  ylab("Gene Significance") +
  ggtitle("Midnight Blue (291 Genes)",
          subtitle = paste0("r = ", round(midnightblue_cor$estimate, 2),
                            ", p = ", signif(midnightblue_cor$p.value, 2))) +
  coord_cartesian(xlim = c(0.2, 1)) +
  ylim(0, 1) +
  theme_classic() +
  theme(
    plot.title = element_text(face = "bold", size = 14, hjust = 0.5),
    plot.subtitle = element_text(size = 11, hjust = 0.5),
    axis.title = element_text(face = "bold", size = 12),
    axis.text = element_text(size = 10, color = "black")
  )

GSMM_midnightblue

# tan
tan_cor <- cor.test(tan_GSMM$MM, tan_GSMM$GS)

GSMM_tan <- ggplot(tan_GSMM, aes(x = MM, y = GS)) +
  geom_point(color = "tan", size = 1.2,
             shape = 1, stroke = 0.5, alpha = 0.7) +
  geom_smooth(method = "lm", color = "black",
              se = FALSE, linewidth = 0.6) +
  geom_label(data = subset(tan_GSMM, gene == hubs["tan"]),
             aes(label = gene), fill = "white", color = "black",
             size = 3.5, fontface = "bold", vjust = -0.8) +
  xlab("Module Membership") +
  ylab("Gene Significance") +
  ggtitle("Tan (397 Genes)",
          subtitle = paste0("r = ", round(tan_cor$estimate, 2),
                            ", p = ", signif(tan_cor$p.value, 2))) +
  coord_cartesian(xlim = c(0.2, 1)) +
  ylim(0, 1) +
  theme_classic() +
  theme(
    plot.title = element_text(face = "bold", size = 14, hjust = 0.5),
    plot.subtitle = element_text(size = 11, hjust = 0.5),
    axis.title = element_text(face = "bold", size = 12),
    axis.text = element_text(size = 10, color = "black")
  )

GSMM_tan

# pink
pink_cor <- cor.test(pink_GSMM$MM, pink_GSMM$GS)

GSMM_pink <- ggplot(pink_GSMM, aes(x = MM, y = GS)) +
  geom_point(color = "lightpink1", size = 1.2,
             shape = 1, stroke = 0.5, alpha = 0.7) +
  geom_smooth(method = "lm", color = "black",
              se = FALSE, linewidth = 0.6) +
  geom_label(data = subset(pink_GSMM, gene == hubs["pink"]),
             aes(label = gene), fill = "white", color = "black",
             size = 3.5, fontface = "bold", vjust = -0.8) +
  xlab("Module Membership") +
  ylab("Gene Significance") +
  ggtitle("Pink (757 Genes)",
          subtitle = paste0("r = ", round(pink_cor$estimate, 2),
                            ", p = ", signif(pink_cor$p.value, 2))) +
  coord_cartesian(xlim = c(0.2, 1)) +
  ylim(0, 1) +
  theme_classic() +
  theme(
    plot.title = element_text(face = "bold", size = 14, hjust = 0.5),
    plot.subtitle = element_text(size = 11, hjust = 0.5),
    axis.title = element_text(face = "bold", size = 12),
    axis.text = element_text(size = 10, color = "black")
  )

GSMM_pink

# now combining all 5 using patchwork again
library(patchwork)

# first row is LPS vs saline within SS
# second row is SS vs RS within saline
GSMM_figure <- (GSMM_lightyellow + GSMM_lightgreen + GSMM_midnightblue) /
  (GSMM_tan + GSMM_pink + plot_spacer())

GSMM_figure

# save combined figure
ggsave("../myresults/figures/GS_vs_MM_all_modules.png",
       plot = GSMM_figure,
       width = 18, height = 10,
       units = "in", dpi = 300, bg = "white")

