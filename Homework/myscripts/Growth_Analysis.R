# 6A. Relate modules to growth traits -------------------------------------------

setwd("~/SydHoustonEcoGenomics/Homework/myresults")

library(DESeq2)
library(WGCNA)
library(tidyverse)
library(Rmisc)
library(patchwork)

# loading everything back in so i dont have to rerun all of the 
# previous deseq and wgcna stuff again

# load deseq data and sample metadata
dds <- readRDS("deseq/dds.rds")
sample_metadata <- as.data.frame(colData(dds))

# load existing wgcna results
bwnet <- readRDS("rds/bwnet.rds")
module_eigengenes <- bwnet$MEs

# load growth data
growth_data <- read.csv("~/SydHoustonEcoGenomics/Homework/mydata/Growthdata_LPS.csv")

# load fish metadata
fish_metadata <- read.csv("~/SydHoustonEcoGenomics/Homework/mydata/RNAMeta.csv")

# there were some inconsistancies between the sample names in the 
# new metadata and the original metadata so fixing those here first

# correct differences in sample names
fish_metadata$sample_ID <- dplyr::recode(
  fish_metadata$sample_ID,
  "SS1_LPS_10.counts" = "SS1_LPS_F_10.counts",
  "SS1_Saline_F_22dup.counts" = "SS1_Saline_F_22_dup.counts",
  "LS2_LPS_F34.counts" = "LS2_LPS_F_34.counts",
  "LS2_LPS_F_45_dup.counts" = "LS2_LPS_F_45dup.counts"
)

# check that all sample names match
stopifnot(anyDuplicated(fish_metadata$sample_ID) == 0)
stopifnot(all(sample_metadata$fileName %in% fish_metadata$sample_ID))

# match fish metadata to rna-seq sample order
fish_metadata <- fish_metadata[
  match(sample_metadata$fileName, fish_metadata$sample_ID), ]

# confirm sample order matches
all(sample_metadata$fileName == fish_metadata$sample_ID)

# this should return TRUE which means all the samples are in the 
# same order and i can add the new columns without mixing up fish

# add line and replicate information
sample_metadata$Line <- fish_metadata$Genotype
sample_metadata$Rep <- fish_metadata$Replicate

# check updated metadata
head(sample_metadata)
dim(sample_metadata)

table(sample_metadata$Line, sample_metadata$condition)

# save updated metadata
saveRDS(sample_metadata, "sample_metadata_updated.rds")

# originally wanted to correlate the module eigengenes with the growth
# of each individual fish but was having issues matching the replicate
# numbers between the two datasets. instead im going to look at the
# growth data seperately and see if there are any similar patterns
# between the growth results and what i found in the wgcna analysis


# prepare growth data ----------------------------------------------------------

# set selection treatment order
growth_data$Selection <- factor(
  substr(growth_data$Line, 1, 2),
  levels = c("LS", "RS", "SS")
)

# using the first two letters of the line to group the fish into 
# their respective size selection treatments. also want the order
# to be LS, RS, SS so its consistent with my other figures

# create unique fish ids
growth_data$Fish_ID <- interaction(growth_data$Line,
                                   growth_data$Rep)

# the replicate numbers are repeated across the different lines
# so combining line and rep gives each fish in the growth data its own id

# check growth data
head(growth_data)
table(growth_data$Week, growth_data$Treatment)

# weeks 1-3 are all pre exposure and weeks 4-8 are split into 
# LPS and saline. want to keep the pre exposure data in the figures
# so we can also see what growth looked like before the injections

# summarize weight by week and treatment
weight_summary <- summarySE(
  growth_data,
  measurevar = "Weight",
  groupvars = c("Selection", "Treatment", "Week"),
  na.rm = TRUE
)

# summarize length by week and treatment
length_summary <- summarySE(
  growth_data,
  measurevar = "Length",
  groupvars = c("Selection", "Treatment", "Week"),
  na.rm = TRUE
)

head(weight_summary)
head(length_summary)

# summarySE calculates the mean, standard deviation, standard error,
# etc for each of the groups. doing this for both weight and length
# so i can plot the mean values over time with error bars.
# na.rm = TRUE because there are some missing measurments in the data


# test for significant differences ---------------------------------------------

# now want to see if there are significant differences between
# the LPS and saline fish within each size selection treatment.
# doing this for each week after exposure for both weight and length

# subset post-exposure measurements
growth_post <- growth_data %>%
  dplyr::filter(Treatment %in% c("LPS", "Saline"))

# dont need the pre exposure weeks for these specific comparisons
# since the fish havent been split into LPS and saline yet in this dataset

# compare weight between lps and saline
weight_tests <- growth_post %>%
  dplyr::group_by(Selection, Week) %>%
  dplyr::summarise(
    p.value = t.test(Weight ~ Treatment)$p.value,
    .groups = "drop"
  )

# compare length between lps and saline
length_tests <- growth_post %>%
  dplyr::group_by(Selection, Week) %>%
  dplyr::summarise(
    p.value = t.test(Length ~ Treatment)$p.value,
    .groups = "drop"
  )

# basically grouping the data by the selection treatment and week
# and then running a t test comparing LPS and saline within each group.
# there are 3 selection treatments and 5 weeks after exposure so
# this ends up being 15 comparisons for weight and 15 for length

# correct for multiple comparisons
weight_tests$FDR <- p.adjust(weight_tests$p.value,
                             method = "BH")

length_tests$FDR <- p.adjust(length_tests$p.value,
                             method = "BH")

# since im doing a bunch of comparisons i also want to look at the
# adjusted p values to see if anything is still significant after
# accounting for multiple testing

# view all comparisons
weight_tests
length_tests

# pull out significant unadjusted p values
weight_sig <- weight_tests %>%
  dplyr::filter(p.value < 0.05)

length_sig <- length_tests %>%
  dplyr::filter(p.value < 0.05)

# view significant comparisons
weight_sig
length_sig

# nothing significant for weight but there are 4 nominally significant
# comparisons for length which are all in the SS fish!!
# weeks 4, 5, 7, and 8 had p values less than 0.05
# interesting because alot of the differences i found in the wgcna
# analysis were also in the SS fish

# check significance after fdr correction
weight_tests[weight_tests$FDR < 0.05, ]
length_tests[length_tests$FDR < 0.05, ]

# nothing remains significant after fdr correction for either trait.
# still going to plot the unadjusted significant comparisons to see
# the patterns but need to make sure i mention this when interpreting
# the results. also these tests dont account for the replicate lines
# or the fact that we are measuring the same fish over time


# position significance stars --------------------------------------------------

# want to add stars to the graphs like i did with the module eigengene
# figures. need to figure out where to put them so they are above the
# highest error bar for that specific week and selection treatment

# position weight significance stars
weight_positions <- weight_summary %>%
  dplyr::group_by(Selection, Week) %>%
  dplyr::summarise(
    y = max(Weight + se, na.rm = TRUE) +
      0.05 * diff(range(growth_data$Weight, na.rm = TRUE)),
    .groups = "drop"
  )

# position length significance stars
length_positions <- length_summary %>%
  dplyr::group_by(Selection, Week) %>%
  dplyr::summarise(
    y = max(Length + se, na.rm = TRUE) +
      0.05 * diff(range(growth_data$Length, na.rm = TRUE)),
    .groups = "drop"
  )

# adding a little extra space above the error bars so the stars
# arent overlapping with the points or lines

# match significance results to plotting positions
weight_sig <- dplyr::left_join(
  weight_sig, weight_positions,
  by = c("Selection", "Week")
)

length_sig <- dplyr::left_join(
  length_sig, length_positions,
  by = c("Selection", "Week")
)

# now the significant comparisons have both an x position (week)
# and a y position for plotting the stars. weight_sig is empty
# so there shouldnt be any stars on the weight figure


# plot weight over time --------------------------------------------------------

# making line graphs instead of the heatmap because i think its
# alot easier to interpret the actual changes in growth over time.
# splitting the figure into 3 panels for LS, RS, and SS and using
# the same colors and shapes as my module eigengene plots

p_weight <- ggplot(weight_summary,
                   aes(x = Week, y = Weight,
                       color = Treatment,
                       fill = Treatment,
                       shape = Treatment,
                       group = Treatment)) +
  geom_vline(xintercept = 3.5,
             linetype = "dashed",
             color = "grey50") +
  geom_line(linewidth = 0.8) +
  geom_point(size = 4, stroke = 1.2) +
  geom_errorbar(aes(ymin = Weight - se,
                    ymax = Weight + se),
                width = 0.15) +
  geom_text(data = weight_sig,
            aes(x = Week, y = y),
            label = "★",
            color = "black",
            size = 6,
            inherit.aes = FALSE) +
  facet_wrap(~Selection, nrow = 1) +
  scale_color_manual(
    values = c("LPS" = "red4",
               "Saline" = "dodgerblue3",
               "PreExposure" = "grey50"),
    aesthetics = c("color", "fill")
  ) +
  scale_shape_manual(
    values = c("LPS" = 21,
               "Saline" = 22,
               "PreExposure" = 21)
  ) +
  scale_x_continuous(breaks = 1:8) +
  xlab("Week") +
  ylab("Mean Weight") +
  ggtitle("Weight Over Time") +
  theme_classic() +
  theme(
    plot.title = element_text(face = "bold",
                              size = 18, hjust = 0.5),
    axis.title = element_text(face = "bold", size = 14),
    axis.text = element_text(size = 12, color = "black"),
    axis.line = element_line(linewidth = 0.8),
    strip.text = element_text(face = "bold", size = 14),
    strip.background = element_blank(),
    legend.position = "bottom"
  )

p_weight

# the dashed line at 3.5 seperates the pre exposure period from
# the exposure period. grey is pre exposure, red is LPS and blue
# is saline. error bars are +/- standard error

# interesting that the LS saline fish seem to consistently have
# a higher mean weight than the LS LPS fish after exposure.
# none of the individual weeks were significant though.
# might be worth looking at the overall treatment effect rather
# than just comparing each week individually


# plot length over time --------------------------------------------------------

# doing the exact same thing but with length instead of weight
# so that the two figures are directly comparable in terms of
# their layout and formatting

p_length <- ggplot(length_summary,
                   aes(x = Week, y = Length,
                       color = Treatment,
                       fill = Treatment,
                       shape = Treatment,
                       group = Treatment)) +
  geom_vline(xintercept = 3.5,
             linetype = "dashed",
             color = "grey50") +
  geom_line(linewidth = 0.8) +
  geom_point(size = 4, stroke = 1.2) +
  geom_errorbar(aes(ymin = Length - se,
                    ymax = Length + se),
                width = 0.15) +
  geom_text(data = length_sig,
            aes(x = Week, y = y),
            label = "★",
            color = "black",
            size = 9,
            inherit.aes = FALSE) +
  facet_wrap(~Selection, nrow = 1) +
  scale_color_manual(
    values = c("LPS" = "red4",
               "Saline" = "dodgerblue3",
               "PreExposure" = "grey50"),
    aesthetics = c("color", "fill")
  ) +
  scale_shape_manual(
    values = c("LPS" = 21,
               "Saline" = 22,
               "PreExposure" = 21)
  ) +
  scale_x_continuous(breaks = 1:8) +
  xlab("Week") +
  ylab("Mean Length") +
  ggtitle("Length Over Time") +
  theme_classic() +
  theme(
    plot.title = element_text(face = "bold",
                              size = 18, hjust = 0.5),
    axis.title = element_text(face = "bold", size = 14),
    axis.text = element_text(size = 12, color = "black"),
    axis.line = element_line(linewidth = 0.8),
    strip.text = element_text(face = "bold", size = 14),
    strip.background = element_blank(),
    legend.position = "bottom"
  )

p_length

# the SS fish have 4 stars in this figure and none in the other
# selection treatments. whats interesting is that the LPS fish
# actually have a higher mean length than the saline fish.
# this wasnt necessarily what i was expecting

# need to be careful not to say that the LPS fish grew more because
# they could have already been longer before exposure. the tests
# are comparing length at each week and not actual growth rates


# combine growth plots ---------------------------------------------------------

# putting weight and length into one figure using patchwork
# and collecting the legends so there is only one at the bottom
# instead of having the same legend twice

growth_figure <- (p_weight / p_length) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom")

growth_figure


# save growth figures ----------------------------------------------------------

# saving the figures both individually and together 

# save weight figure
ggsave("wgcna/Weight_over_time.png",
       plot = p_weight,
       width = 12, height = 5,
       units = "in", dpi = 300, bg = "white")

# save length figure
ggsave("wgcna/Length_over_time.png",
       plot = p_length,
       width = 12, height = 5,
       units = "in", dpi = 300, bg = "white")

# save combined figure
ggsave("wgcna/Growth_over_time.png",
       plot = growth_figure,
       width = 12, height = 8,
       units = "in", dpi = 300, bg = "white")


# save statistical results -----------------------------------------------------

# saving all the p values and adjusted p values so i can refer
# back to them later without having to rerun all the tests

write.csv(weight_tests,
          "wgcna/Weight_pairwise_tests.csv",
          row.names = FALSE)

write.csv(length_tests,
          "wgcna/Length_pairwise_tests.csv",
          row.names = FALSE)

