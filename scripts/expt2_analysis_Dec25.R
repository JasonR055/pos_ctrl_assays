library(dplyr)
library(ggplot2)
library(tidyverse)
library(reshape2)
library(patchwork)
library(RColorBrewer)
library(readxl)
library(writexl)


##############################  Load and process  ####################################

path_project <- "/datasets/hb-multicancer-dpcr/work/publications/Positive_control_assays"
path_data <- file.path(path_project, "data")
path_results <- file.path(path_project, "results")

# Read and setup data 

data1 <- read_excel(file.path(path_data, "experiment2_primer_efficiency", "expt2_KC_cq_data_long.xlsx"))
data1$Cq <- as.numeric(data1$Cq)
#data1$Cq <- round(data1$Cq, 2)

data2 <- read_excel(file.path(path_data, "experiment2_primer_efficiency", "expt2_AA_cq_data_long.xlsx"))
data2$Cq <- as.numeric(data2$Cq)
#data2$Cq <- round(data2$Cq, 2)

naming <- read_excel(file.path(path_data, "naming.xlsx"))
naming <- naming[!is.na(naming$publication_name), ]
naming$name = sub("_[FR]", "", naming$name)


#primer_order <- c("ACTB_C11", "ACTB_D13", "ACTB_P15", "ACTB_P23b",
#                  "COL2A1_V26", "ZGPAT_L26",
#                  "cfUQ02_J22", "cfUQ11_J22")

primer_order <- c("ACTB-C", "ACTB-D", "ACTB-P1", "ACTB-P3",
                  "COL2A1-V", "ZGPAT",
                  "cfUQ02-CFF", "cfUQ11-CFF")


#renaming <- c("COL2A1_CSIRO"="COL2A1_V26",
#              "ACTB_CG-Epigen-Oslo"="ACTB_P15",
#              "ACTB_CG-Epigen-Epigen"="ACTB_D13",
#              "ACTB_Oslo"="ACTB_C11",
#              "ACTB_Petit2"="ACTB_P23b",
#              "ZGPAT_CS"="ZGPAT_L26",
#              "cfQU02"="cfUQ02_J22",
#              "cfQU11"="cfUQ11_J22")

renaming <- c("COL2A1_CSIRO"="COL2A1-V",
              "ACTB_CG-Epigen-Oslo"="ACTB-P1",
              "ACTB_CG-Epigen-Epigen"="ACTB-D",
              "ACTB_Oslo"="ACTB-C",
              "ACTB_Petit2"="ACTB-P3",
              "ZGPAT_CS"="ZGPAT",
              "cfQU02"="cfUQ02-CFF",
              "cfQU11"="cfUQ11-CFF")


data1$old_name = data1$PrimerPair
data1$PrimerPair = as.character(renaming[data1$PrimerPair])
data2$old_name = data2$PrimerPair
data2$PrimerPair = as.character(renaming[data2$PrimerPair])
data1$plate = "Plate 1"
data2$plate = "Plate 2"

#table(data1$PrimerPair, data1$old_name)

data1$PrimerPair <- factor(data1$PrimerPair, levels = primer_order, ordered = TRUE)
data2$PrimerPair <- factor(data2$PrimerPair, levels = primer_order, ordered = TRUE)

# Replate 0 with NTC in 'Dilution_concentration' column

data1 <- data1 %>%
  mutate(Dilution_concentration = ifelse(Dilution_concentration == '0', 'NTC', Dilution_concentration))

data2 <- data2 %>%
  mutate(Dilution_concentration = ifelse(Dilution_concentration == '0', 'NTC', Dilution_concentration))


##############################  Standard curves  ####################################

# Plot cq comparison for both plates

data1_filtered <- data1 %>% filter(Dilution_concentration != "NTC")
data2_filtered <- data2 %>% filter(Dilution_concentration != "NTC")

data1_filtered$Dilution_concentration = as.numeric(data1_filtered$Dilution_concentration)
data2_filtered$Dilution_concentration = as.numeric(data2_filtered$Dilution_concentration)



curve_stats = function(curve_data) {
  
  primers_models = list()
  
  cov <- function(x) {
    sd(x) / mean(x) * 100
  }
  
  for(pp in levels(curve_data$PrimerPair)) {
    #pp=levels(curve_data$PrimerPair)[1]
    primer_specific_data <- subset(curve_data, PrimerPair == pp)
    primers_models[[pp]] = lm(Cq ~ log10(Dilution_concentration), data = primer_specific_data)
  }
  
  curve_stats = data.frame(PrimerPair = levels(curve_data$PrimerPair),
                           plate = curve_data$plate[1],
                           mean_cq_50ng = round(tapply(curve_data$Cq[curve_data$Dilution_concentration == 50], curve_data$PrimerPair[curve_data$Dilution_concentration == 50], mean), 1),
                           cov_cq_50ng = round(tapply(curve_data$Cq[curve_data$Dilution_concentration == 50], curve_data$PrimerPair[curve_data$Dilution_concentration == 50], cov), 1),
                           slope = round(sapply(primers_models, function(x) coef(x)["log10(Dilution_concentration)"]), 3),
                           intercept = round(sapply(primers_models, function(x) coef(x)["(Intercept)"]), 3),
                           r_sq = round(sapply(primers_models, function(x) summary(x)$r.squared), 3),
                           rmse = round(sapply(primers_models, function(x) sqrt(mean(x$residuals^2))), 3)
  )
  curve_stats$efficiency = round((10^(-1/curve_stats$slope) - 1) * 100, 1)
  curve_stats
}

curve_table <- rbind(curve_stats(data1_filtered),
                     curve_stats(data2_filtered))

write_xlsx(curve_table, path=file.path(path_results, "std_curve_table.xlsx"))


data_filtered <- rbind(data1_filtered, data2_filtered)
data_filtered$plate <- factor(data_filtered$plate)
#levels(data_filtered$plate) <- c("Plate 2", "Plate 1")

p1 <- ggplot(data = data_filtered, aes(x = log10(Dilution_concentration), y = Cq)) +
  geom_smooth(method = "lm", se = FALSE, color = "grey70", linewidth=0.5) +  # Plot the regression line
  geom_point(size=0.4) +  # Plot the actual data points
  facet_wrap(~PrimerPair + plate, scales = "free") +
  labs(x = "Log10(Dilution Concentration [ng])", y = "Cq Value") +
  theme_minimal() 
p1

ggsave(filename = file.path(path_results, "Supp_Figure_StdCurves.pdf"),
       plot=p1, dpi=600, width=176, height=176, units="mm")


################################ Melt curve ####################################

melt1 <- read_csv(file.path(path_data, "experiment2_primer_efficiency", "plate1(KC)", "csv_export",
                            "20240118-KC-expt2-pos-ctrl_20240118_093502_796BR02678_ADMIN -  Melt Curve RFU Results_SYBR.csv"),
                  col_select = -1)

melt2 <- read_csv(file.path(path_data, "experiment2_primer_efficiency", "plate2(AA)", "csv_export",
                            "20240118-KC-expt2-pos-ctrl_20240415_amali -  Melt Curve RFU Results_SYBR.csv"),
                  col_select = -1)

#temp1 <- data$Temperature
#temp2 <- data2$Temperature

melt1$plate = "KC"
melt2$plate = "AA"

selections <- list(
  `COL2A1-V` = c(paste0("A", 1:24), paste0("B", 1:8)),
  `ACTB-P1` = c(paste0("C", 1:24), paste0("D", 1:8)),
  `ACTB-D` = c(paste0("E", 1:24), paste0("F", 1:8)),
  `ACTB-C` = c(paste0("G", 1:24), paste0("H", 1:8)),
  
  `ACTB-P3` = c(paste0("I", 1:24), paste0("J", 1:8)),
  `ZGPAT` = c(paste0("K", 1:24), paste0("L", 1:8)),
  `cfUQ02-CFF` = c(paste0("M", 1:24), paste0("N", 1:8)),
  `cfUQ11-CFF` = c(paste0("O", 1:24), paste0("P", 1:8))
)

#selections = selections[primer_order]

custom_colours <- c(
  "50"    = "#d95f02",  
  "20"    = "#d95f02",  
  "8"     = "#d95f02",  
  "3.2"   = "#d95f02",  
  "1.28"  = "#d95f02",  
  "0.512" = "#d95f02",  
  "0.2048"= "#d95f02", 
  "NTC"   = "#666666")



# Function to plot melt curve
plot_melt_curves <- function(selection_name) {
  
  # Match well to template
  #well_to_template <- rep(as.character(templates), each=4)
  # Link well to dilution
  templates <- c("50", "20", "8", "3.2", "1.28", "0.512", "0.2048", "NTC")
  well_to_dilution <- rep(templates, each=4)
  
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
  
  # Convert the derivative data to a long format
  data_derivative_long <- lapply(data_derivatives, function(this_plate) melt(this_plate, id.vars = c("Temperature"), variable.name = "Well", value.name = "derivative"))
  #data_derivative_long$Temperature <- rep(temperature_mid, ncol(data_derivative))
  key = rep(well_to_dilution, each = nrow(data_derivatives[[1]]))
  
  data_derivative_long$KC$Template = factor(key, levels = as.character(templates), ordered=TRUE)
  data_derivative_long$AA$Template = factor(key, levels = as.character(templates), ordered=TRUE)
  
  data_derivative_long$KC$Well = paste(data_derivative_long$KC$Well, "KC")
  data_derivative_long$AA$Well = paste(data_derivative_long$AA$Well, "AA")
  
  data_derivative_long = do.call("rbind", data_derivative_long)
  max_derivative = max(data_derivative_long[data_derivative_long$Template == templates[1], ]$derivative)
  max_derivative_temp = data_derivative_long$Temperature[data_derivative_long$Template == templates[1] & data_derivative_long$derivative == max_derivative]
  
    if(selection_name %in% primer_order[6:8]) {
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



melt_peak_plots <- list()

# Loop over selections and generate plots
for (selection_name in names(selections)) {
  melt_peak_plots[[selection_name]] <- plot_melt_curves(selection_name)
}


# Combine all melt peak plots into a single figure for plate
final_plot <- wrap_plots(melt_peak_plots) + 
  plot_layout(ncol = 3, guides = 'collect') & 
  theme(legend.position = 'bottom')

ggsave(filename = file.path(path_results, "Supp Figure StdCurves_Melt.pdf"),
       plot=final_plot, dpi=600, width=176, height=176, units="mm")



