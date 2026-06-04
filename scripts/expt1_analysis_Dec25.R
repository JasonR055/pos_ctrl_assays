library(ggplot2)
library(readr)
library(readxl)
library(writexl)
library(scales)
library(ggpubr)
library(tidyr)
library(dplyr)
library(tidyverse)
library(reshape2)
library(patchwork)
library(viridis)
library(RColorBrewer)
library(gridExtra)
library(grid)
library(gplots)
library(officer)
library(magrittr)

################################################################################

# Universal settings

templates <- c("Bis Fully-meth"="Bis FM",
               "Bis Unmeth"="Bis UM",
               "Bis Roche Blood"="Bis Blood",
               "Bis Liver"="Bis Liver",
               "Bis Colon"="Bis Colon",
               "Unconverted RB (10ng)"="Blood 10",
               "Unconverted RB (100ng)"="Blood 100",
               "NTC"="NTC")

# Define custom colors for specific templates
custom_colours <- c("Bis FM"="#1B9E77",
                    "Bis UM"="#e6ab02",
                    "Bis Blood"="#d95f02",
                    "Bis Liver"="#66a61e",
                    "Bis Colon"="#a6761d",
                    "Blood 10"="#7570B3",
                    "Blood 100"="#e7298a",
                    "NTC"="#666666")

#primer_order <- c("ACTB_C11", "ACTB_D13", "ACTB_P15", "ACTB_P23a", "ACTB_P23b",
#                  "COL2A1_C14", "COL2A1_K08", "COL2A1_V26", "ZGPAT_L26",
#                  "C-LESS-C1_W08", "cfUQ02_J22", "cfUQ11_J22")

primer_order <- c("ACTB-C", "ACTB-D", "ACTB-P1", "ACTB-P2", "ACTB-P3",
                  "COL2A1-C", "COL2A1-K", "COL2A1-V", "ZGPAT",
                  "C-LESS-C1-CFF", "cfUQ02-CFF", "cfUQ11-CFF")


# Read and setup data

path_project <- "/datasets/hb-multicancer-dpcr/work/publications/Positive_control_assays"
path_data <- file.path(path_project, "data")
path_results <- file.path(path_project, "results")

data1 <- read_excel(file.path(path_data, "experiment1_stress_test", "expt1_KC_cq_data_long.xlsx"))
data1$Cq <- as.numeric(data1$Cq)

data2 <- read_excel(file.path(path_data, "experiment1_stress_test", "expt1_AA_cq_data_long.xlsx"))
data2$Cq <- as.numeric(data2$Cq)

naming <- read_excel(file.path(path_data, "naming.xlsx"))
naming <- naming[!is.na(naming$publication_name), ]
naming$name = sub("_[FR]", "", naming$name)

# sanity checks
stopifnot(sum(naming$publication_name %in% primer_order) == length(primer_order))
stopifnot(sum(naming$name %in% unique(data1$PrimerPair)) == nrow(naming))

renaming <- naming$publication_name
names(renaming) = naming$name
data1$old_name = data1$PrimerPair
data1$PrimerPair = as.character(renaming[data1$PrimerPair])
data2$old_name = data2$PrimerPair
data2$PrimerPair = as.character(renaming[data2$PrimerPair])
data1$plate = "KC"
data2$plate = "AA"

pcr_data = rbind(data1, data2)
pcr_data$PrimerPair <- factor(pcr_data$PrimerPair, levels = primer_order, ordered=TRUE)
pcr_data$Class <- factor(pcr_data$Template %in% c("Unconverted RB (10ng)", "Unconverted RB (100ng)", "NTC"))
levels(pcr_data$Class) = c("Converted", "Control")

pcr_data$old_Template <- pcr_data$Template
pcr_data$Template <- as.character(templates[pcr_data$Template])
pcr_data$Template <- factor(pcr_data$Template, levels = as.character(templates), ordered=TRUE)

pcr_data$no_product = is.nan(pcr_data$Cq)

rm(data1, data2, renaming)

# Randomly assign missing values (NaNs) in the Cq column of our data using rnorm

pcr_data_original = pcr_data

set.seed(123)
pcr_data$Cq <- ifelse(
  is.na(pcr_data$Cq),
  rnorm(sum(is.na(pcr_data$Cq)), mean = 51.5, sd = 0.35),  
  pcr_data$Cq 
)


# Plot scatter graphs 

p1 <- ggplot(pcr_data, aes(x = PrimerPair, y = Cq, colour = Template, shape=Class)) +
  annotate("rect", xmin = 0.5, xmax = 12.5, ymin = 50, ymax = 53, alpha = 0.2, fill = "gray80", color = "grey20") +
  geom_jitter(width = 0.2, show.legend = TRUE) +
  scale_y_continuous(breaks = seq(0, max(pcr_data$Cq, na.rm = TRUE) + 10, by = 5)) +
  scale_color_manual(values = scales::alpha(custom_colours, 0.6)) +
  #  geom_hline(yintercept = 50, color = "#CC4444", linetype = "dashed", alpha = 0.6) +
  labs(x = "", y = "Cq value") +  # tag = "a", 
  theme_light() +
  theme(axis.text.x = element_text(angle = 70, vjust = 0.5),  # , vjust = 0.5, hjust = 1
        legend.position = "bottom",
        axis.title = element_text(size = 9), # Decrease font size for axis titles
        axis.text = element_text(size = 9), # Decrease font size for axis tick labels
        legend.text = element_text(size = 8), # Decrease font size for legend labels
        legend.title = element_text(size = 8)) # Decrease font size for legend labels
p1

ggsave(filename = file.path(path_results, "Figure 2.pdf"),
       plot=p1, dpi=600, width=176, height=235, units="mm")



# Coefficient of variation
cov <- function(x) {
  sd(x, na.rm=TRUE) / mean(x, na.rm=TRUE) * 100
}

cq_stats_old = lapply(levels(pcr_data$Template)[1:7], function(x) {
  
  means = round(tapply(pcr_data$Cq[pcr_data$Template == x], pcr_data$PrimerPair[pcr_data$Template == x], mean, na.rm=TRUE), 1)
  covs = round(tapply(pcr_data$Cq[pcr_data$Template == x], pcr_data$PrimerPair[pcr_data$Template == x], cov), 1)
  df = data.frame(means = paste0(means, " (", covs, ")"),
                  row.names = names(means))
  colnames(df) = paste(x, "mean")
  df
})


cq_stats = lapply(levels(pcr_data$Template)[1:7], function(x) {
  
  means = round(tapply(pcr_data$Cq[pcr_data$Template == x], pcr_data$PrimerPair[pcr_data$Template == x], mean, na.rm=TRUE), 1)
  sd = round(tapply(pcr_data$Cq[pcr_data$Template == x], pcr_data$PrimerPair[pcr_data$Template == x], sd, na.rm=TRUE), 1)
  df = data.frame(means = paste0(means, " (", sd, ")"),
                  row.names = names(means))
  colnames(df) = paste(x, "mean")
  #colnames(df) = x
  df
})


cq_stats_original = lapply(levels(pcr_data_original$Template)[1:7], function(x) {
  
    means = round(tapply(pcr_data_original$Cq[pcr_data_original$Template == x], pcr_data_original$PrimerPair[pcr_data_original$Template == x], mean, na.rm=TRUE), 1)
    #covs = round(tapply(pcr_data_original$Cq[pcr_data_original$Template == x], pcr_data_original$PrimerPair[pcr_data_original$Template == x], cov), 1)
    sd = round(tapply(pcr_data_original$Cq[pcr_data_original$Template == x], pcr_data_original$PrimerPair[pcr_data_original$Template == x], sd, na.rm=TRUE), 1)
    df = data.frame(means = paste0(means, " (", sd, ")"),
                    row.names = names(means))
    colnames(df) = paste(x, "mean")
    df
})

#cq_table_original = do.call("cbind", cq_stats_original)
#cq_table = do.call("cbind", cq_stats)
cq_table = do.call("cbind", cq_stats_original)
cq_table = cbind("Amplicon"=rownames(cq_table), cq_table)

#cff = c("C-LESS-C1_W08", "cfUQ02_J22", "cfUQ11_J22")
cff = c("C-LESS-C1-CFF", "cfUQ02-CFF", "cfUQ11-CFF")

cq_table[!rownames(cq_table) %in% cff, colnames(cq_table) %in% c("Blood 10 mean", "Blood 100 mean")] = "-"

cq_table$NTC_pct = tapply(!pcr_data$no_product[pcr_data$Template == "NTC"], pcr_data$PrimerPair[pcr_data$Template == "NTC"], sum) / 8 * 100
cq_table$NTC_pct = round(cq_table$NTC_pct, 0)

cq_table$Off_target_pct = tapply(!pcr_data$Cq[pcr_data$Template %in% c("Blood 10", "Blood 100")] > 50,
                                 pcr_data$PrimerPair[pcr_data$Template %in% c("Blood 10", "Blood 100")], sum) / 16 * 100

cq_table$Off_target_pct = round(cq_table$Off_target_pct, 0)
cq_table[rownames(cq_table) %in% cff, colnames(cq_table) == "Off_target_pct"] = "-"

write_xlsx(cq_table, path=file.path(path_results, "cq_table.xlsx"))

rm(cq_table, cq_stats)


################################ Melt curve ####################################

melt1 <- read_csv(file.path(path_data, "experiment1_stress_test", "plate1(KC)", "csv_export",
                            "20240103-AA-pos-ctrl_20240103_141819_796BR02678_ADMIN -  Melt Curve RFU Results_SYBR.csv"),
                  col_select = -1)

melt2 <- read_csv(file.path(path_data, "experiment1_stress_test", "plate2(AA)", "csv_export",
                            "20240103-AA-pos-ctrl_20240103_120836_796BR02678_ADMIN -  Melt Curve RFU Results_SYBR.csv"),
                  col_select = -1)

melt1$plate = "KC"
melt2$plate = "AA"
#melt <- rbind(melt1, melt2)

cols_block1 = LETTERS[seq(1,15, 2)]
cols_block2 = LETTERS[seq(2,16, 2)]

selections <- list(
  `COL2A1-C` = paste0(rep(cols_block1, each=4), 1:4),
  `COL2A1-V` = paste0(rep(cols_block1, each=4), 5:8),
  `COL2A1-K` = paste0(rep(cols_block1, each=4), 9:12),
  `ACTB-P1` = paste0(rep(cols_block1, each=4), 13:16),
  `ACTB-D` = paste0(rep(cols_block1, each=4), 17:20),
  `ACTB-C` = paste0(rep(cols_block1, each=4), 21:24),
  
  `ACTB-P2` = paste0(rep(cols_block2, each=4), 1:4),
  `ACTB-P3` = paste0(rep(cols_block2, each=4), 5:8),
  `C-LESS-C1-CFF` = paste0(rep(cols_block2, each=4), 9:12),
  ZGPAT = paste0(rep(cols_block2, each=4), 13:16),
  `cfUQ02-CFF` = paste0(rep(cols_block2, each=4), 17:20),
  `cfUQ11-CFF` = paste0(rep(cols_block2, each=4), 21:24)
)


selections = selections[primer_order]

# Function to plot melt curve
plot_melt_curves <- function(selection_name, these = templates) {
  
  # Match well to template
  well_to_template <- rep(as.character(templates), each=4)
  
  cols <- selections[[selection_name]]
  data_subset <- list(melt1 %>% select(all_of(c("Temperature", cols))),
                      melt2 %>% select(all_of(c("Temperature", cols))))
  names(data_subset) <- c(melt1$plate[1], melt2$plate[1])
  # Calculate the derivative of the fluorescence data for melt peak
  
  make_derivative = function(this_subset) {
    derivatives = apply(this_subset[, -1], 2, function(x) -diff(x) / diff(this_subset$Temperature))
    as_tibble(data.frame(Temperature = this_subset$Temperature[-1], derivatives))
  }
  
  data_derivatives = lapply(data_subset, make_derivative)
  # Rename well identifier to template name
  #for(this in names(data_derivatives)) {
  #  colnames(data_derivatives[[this]])[2:ncol(data_derivatives[[this]])] = well_to_template
  #}
  
  # Convert the derivative data to a long format
  data_derivative_long <- lapply(data_derivatives, function(this_plate) melt(this_plate,
                                                                             id.vars = c("Temperature"),
                                                                             variable.name = "Well",
                                                                             value.name = "derivative"))
  #data_derivative_long$Temperature <- rep(temperature_mid, ncol(data_derivative))
  
  key = rep(well_to_template, each = nrow(data_derivatives[[1]]))
  
  data_derivative_long$KC$Template = factor(key, levels = as.character(these), ordered=TRUE)
  data_derivative_long$AA$Template = factor(key, levels = as.character(these), ordered=TRUE)
  
  data_derivative_long$KC$Well = paste(data_derivative_long$KC$Well, "KC")
  data_derivative_long$AA$Well = paste(data_derivative_long$AA$Well, "AA")
  
  data_derivative_long = do.call("rbind", data_derivative_long)
  
  # Subset if required
  if(length(these) < length(templates)) {
    data_derivative_long = data_derivative_long[data_derivative_long$Template %in% these, ]
  }
  
  max_derivative = max(data_derivative_long[data_derivative_long$Template == these[1], ]$derivative)
  max_derivative_temp = data_derivative_long$Temperature[data_derivative_long$Template == these[1] & data_derivative_long$derivative == max_derivative]
  
  if(selection_name %in% primer_order[10:12]) {
    x_name = "Temperature (°C)"
  } else {
    x_name = ""
  }
  
  # Plot melt peak
  melt_peak_plot <- ggplot(data_derivative_long, aes(x = Temperature, y = derivative, group = Well, color = Template)) +
    geom_vline(xintercept = max_derivative_temp, colour = "grey70", linetype = 2, linewidth=0.25) + 
    geom_line(linewidth=0.5) +
    scale_color_manual(values = scales::alpha(custom_colours, 0.5)) +
    theme_minimal() +
    scale_x_continuous(name = x_name, limits=c(65, 95), breaks = c(70, 80, 90)) +
    labs(title = paste(selection_name), y = "-(dRFU/dT)") +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(color = "grey90", linewidth = 0.25),
      title = element_text(size = 7), # Decrease font size for axis titles
      legend.position = "bottom",
      axis.title = element_text(size = 8), # Decrease font size for axis titles
      axis.text = element_text(size = 5.5), # Decrease font size for axis tick labels
      axis.text.x = element_text(angle = 0), # Decrease font size for axis tick labels
      legend.text = element_text(size = 8), # Decrease font size for legend labels
      legend.title = element_text(size = 8), # Decrease font size for legend labels
      strip.text = element_text(size = 6) # Decrease font size for facet labels
    ) +
    facet_wrap(~Template, nrow=2, ncol=4)
  #guides(color = guide_legend(override.aes = list(linetype = 1)))
  return(melt_peak_plot)
}


#axis.title = element_text(size = 8), # Decrease font size for axis titles
#axis.text = element_text(size = 8), # Decrease font size for axis tick labels
#legend.text = element_text(size = 8), # Decrease font size for legend labels
#legend.title = element_text(size = 8)) # Decrease font size for legend labels


melt_peak_plots <- list()
# Loop over selections and generate plots
for (selection_name in names(selections)) {
  melt_peak_plots[[selection_name]] <- plot_melt_curves(selection_name)
}


# Combine all melt peak plots into a single figure for plate
final_plot <- wrap_plots(melt_peak_plots) + 
  plot_layout(ncol = 3, guides = 'collect') & 
  theme(legend.position = 'bottom')

ggsave(filename = file.path(path_results, "Figure 3 Supplementary.pdf"),
       plot=final_plot, dpi=600, width=176, height=235, units="mm")


melt_peak_plots_sml <- list()
templates_sml = templates[c("Bis Fully-meth", "Bis Roche Blood", "Unconverted RB (100ng)", "NTC")]
# Loop over selections and generate plots
# Cut down to four amplicons
these_four = c("ACTB-C", "ACTB-P3", "ZGPAT", "cfUQ11-CFF")

for (selection_name in these_four) {
  melt_peak_plots_sml[[selection_name]] <- plot_melt_curves(selection_name, these = templates_sml)
}


# Combine all melt peak plots into a single figure for plate
final_sml_plot <- wrap_plots(melt_peak_plots_sml) + 
  plot_layout(ncol = 2, guides = 'collect') & 
  theme(legend.position = 'bottom')

ggsave(filename = file.path(path_results, "Figure 3.pdf"),
       plot=final_sml_plot, dpi=600, width=176, height=100, units="mm")


################################ Amp curve ####################################


amp1 <- read_csv(file.path(path_data, "experiment1_stress_test", "plate1(KC)", "csv_export",
                           "20240103-AA-pos-ctrl_20240103_141819_796BR02678_ADMIN -  Quantification Amplification Results_SYBR.csv"),
                 col_select = -1)

amp2 <- read_csv(file.path(path_data, "experiment1_stress_test", "plate2(AA)", "csv_export",
                           "20240103-AA-pos-ctrl_20240103_120836_796BR02678_ADMIN -  Quantification Amplification Results_SYBR.csv"),
                 col_select = -1)

# Colouring scheme and selections

template_mapping <- data.frame(
  Well = c(
    paste0("A", 1:24), paste0("B", 1:24), # Wells A1-B24 for 'Bis Meth'
    paste0("C", 1:24), paste0("D", 1:24), # Wells C1-D24 for 'Bis Unmeth'
    paste0("E", 1:24), paste0("F", 1:24), # Wells E1-F24 for 'Bis Blood'
    paste0("G", 1:24), paste0("H", 1:24), # Wells G1-H24 for 'Bis Liver'
    paste0("I", 1:24), paste0("J", 1:24), # Wells I1-J24 for 'Bis Colon'
    paste0("K", 1:24), paste0("L", 1:24), # Wells K1-L24 for 'Unconverted Blood (10ng)'
    paste0("M", 1:24), paste0("N", 1:24), # Wells M1-N24 for 'Unconverted Blood (100ng)'
    paste0("O", 1:24), paste0("P", 1:24)  # Wells O1-P24 for 'NTC'
  ),
  Template = rep(as.character(templates), each=48)
)

template_mapping$PrimerPair = rep(rep(naming$publication_name, each=4), times=8)


# Convert data from wide to long format
amp_file1 <- amp1 %>%
  pivot_longer(cols = -Cycle, names_to = "Well", values_to = "RFU") %>%
  mutate(RFU = as.numeric(RFU) / 1000) %>%
  left_join(template_mapping, by = "Well")

amp_file2 <- amp2 %>%
  pivot_longer(cols = -Cycle, names_to = "Well", values_to = "RFU") %>%
  mutate(RFU = as.numeric(RFU) / 1000) %>%
  left_join(template_mapping, by = "Well")

amp_file1$PrimerPair <- factor(amp_file1$PrimerPair, levels = primer_order, ordered=TRUE)
amp_file2$PrimerPair <- factor(amp_file2$PrimerPair, levels = primer_order, ordered=TRUE)

amp_file1$Well_by_plate = paste0(amp_file1$Well, "_KC")
amp_file2$Well_by_plate = paste0(amp_file2$Well, "_AA")

amp_file1$plate = "KC"
amp_file2$plate = "AA"

amp_file = rbind(amp_file1, amp_file2)

amp_file$strip = paste0(amp_file$PrimerPair, " plate", as.integer(factor(amp_file$plate, levels=c("KC", "AA"), ordered=TRUE)))
amp_file$strip = factor(amp_file$strip, levels = paste0(rep(primer_order, each=2), c(" plate1", " plate2")), ordered=TRUE)

amp_file$Template = factor(amp_file$Template, levels=names(custom_colours), ordered = TRUE)
amp_file$Bisulphite = factor(amp_file$Template %in% c("Blood 10", "Blood 100"))
levels(amp_file$Bisulphite) = c("Converted", "Unconverted")

#amp_file$lty = c("longdash", "solid")[factor(amp_file$Template %in% c("Blood 10", "Blood 100"))]

# Plot both amp curves

p3 <- ggplot(amp_file, aes(x = Cycle, y = RFU, group = Well, color = Template, linetype = Bisulphite)) +
  geom_line(linewidth=0.5) +
  scale_color_manual(values = scales::alpha(custom_colours, 0.5)) +
  labs(x = "Cycles", y = "RFU (10³)") +
  facet_wrap(~ strip, scales = "free_y", ncol = 4) +
  theme_minimal() +
  theme(legend.position = "bottom",
        panel.grid.minor = element_blank(),
        #strip.background = element_rect(colour = "grey30", fill = "white"),
        strip.text =  element_text(colour = "black", size = 8, hjust = 0),
        axis.title = element_text(size = 8), # Decrease font size for axis titles
        axis.text = element_text(size = 8), # Decrease font size for axis tick labels
        legend.text = element_text(size = 8),
        legend.title = element_text(size = 8)) # Decrease font size for legend labels

p3

ggsave(filename = file.path(path_results, "Figure 1_Supplementary.pdf"),
       plot=p3, dpi=600, width=176, height=264, units="mm")


these_four = c("ACTB-C", "ACTB-P3", "ZGPAT", "cfUQ11-CFF")

amp_four = amp_file[amp_file$PrimerPair %in% these_four, ]

p4 <- ggplot(amp_four, aes(x = Cycle, y = RFU, group = Well_by_plate, color = Template, linetype = Bisulphite)) +
  geom_line(linewidth=0.5) +
  scale_color_manual(values = scales::alpha(custom_colours, 0.5)) +
  labs(x = "Cycles", y = "RFU (10³)") +
  facet_wrap(~ PrimerPair, scales = "free_y", ncol = 4) +
  theme_minimal() +
  theme(legend.position = "bottom",
        panel.grid.minor = element_blank(),
        #strip.background = element_rect(colour = "grey30", fill = "white"),
        strip.text =  element_text(colour = "black", size = 8, hjust = 0),
        axis.title = element_text(size = 8), # Decrease font size for axis titles
        axis.text = element_text(size = 8), # Decrease font size for axis tick labels
        legend.text = element_text(size = 8),
        legend.title = element_text(size = 8)) # Decrease font size for legend labels

p4

ggsave(filename = file.path(path_results, "Figure 1.pdf"),
       plot=p4, dpi=600, width=176, height=88, units="mm")

