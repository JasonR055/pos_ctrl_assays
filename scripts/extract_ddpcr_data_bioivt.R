library(ggplot2)
library(readr)
library(tidyverse)
library(readxl)
library(reshape2)
library(gridExtra)


#####  Functions  #####

read_biorad_amplitude_csv = function(file) {
  lines <- readLines(file, warn = FALSE)
  
  header_line = grep("^Ch[0-9]+Amplitude", lines)[1]
  if (is.na(header_line)) {
    stop("Could not find amplitude header in: ", file)
  }
  
  well = str_extract(basename(file), "(?<=_)([A-H]\\d{2})(?=_Amplitude\\.csv$)")
    
  if (is.na(well)) {
    stop("Could not extract well ID from filename: ", basename(file))
  }
  
  read_csv(file, skip = header_line - 1, show_col_types = FALSE) |>
    select(!matches("^\\.\\.\\.[0-9]+$")) |>
    mutate(file = basename(file), well = well, droplet_id = row_number(), .before = 1)
}


read_biorad_experiment = function(csv_path) {
  
  files = list.files(csv_path, pattern = "_analysis_[A-H]\\d{2}_Amplitude\\.csv$", full.names = TRUE)
  
  ddpcr_list = lapply(files, read_biorad_amplitude_csv)
  names(ddpcr_list) = sapply(ddpcr_list, function(x) x$well[1])
  # Create a 96 well map in the order the plate is read
  well_map = paste0(rep(LETTERS[1:8], each=12), sprintf("%02d", 1:12))
  # Subset to which wells are present
  well_map = well_map[well_map %in% names(ddpcr_list)]
  # Use the well map to reorder
  ddpcr_list = ddpcr_list[well_map]
  ddpcr_list
}


ddpcr_as_tibble = function(ddpcr_list) {
  
  ddpcr_wide = list_rbind(ddpcr_list)
  
  # Deal with typo in BioIVT naming
  if("LXH2)U1" %in% colnames(ddpcr_wide)) {
    colnames(ddpcr_wide)[colnames(ddpcr_wide) == "LXH2)U1"] = "LXH2_U1"
    colnames(ddpcr_wide)[colnames(ddpcr_wide) == "ZGPAT_CS20e1"] = "ZGPAT_CS_20e1"    
  }
  
  ddpcr = tibble(droplet_order = 1:nrow(ddpcr_wide),
                 well = ddpcr_wide$well,
                 droplet_id = ddpcr_wide$droplet_id,
                 FAM = ddpcr_wide$Ch1Amplitude,
                 HEX = ddpcr_wide$Ch2Amplitude,
                 Cy5 = ddpcr_wide$Ch3Amplitude,
                 `Cy5.5` = ddpcr_wide$Ch4Amplitude,
                 ROX = ddpcr_wide$Ch5Amplitude,
                 ATTO590 = ddpcr_wide$Ch6Amplitude,
                 FAM_mask = as.logical(ddpcr_wide$LXH2_U1_as) | as.logical(ddpcr_wide$LXH2_U1),
                 HEX_mask = as.logical(ddpcr_wide$CUEDC1_as) | as.logical(ddpcr_wide$CUEDC1),
                 Cy5_mask = as.logical(ddpcr_wide$COL2A1),
                 Cy5.5_mask = as.logical(ddpcr_wide$NCAN_27mer),
                 ROX_mask = as.logical(ddpcr_wide$ZGPAT_CS_20e1),
                 ATTO590_mask = as.logical(ddpcr_wide$NCAN_as))

  ddpcr
}


ddpcr_plot_bioivt = function(ddpcr, well_coords, templates, dye, ylims = c(0, 5800), title = "") {
  
  mask = paste0(dye, "_mask")
  
  if(dye == "Cy5") this_tag = "(A)"
  if(dye == "ROX") this_tag = "(B)"
  
  midpoints = (well_coords[-1] + well_coords[-length(well_coords)]) / 2
  
  p = ggplot(ddpcr, aes(x = droplet_order, y = .data[[dye]], group = well, colour = .data[[mask]])) +
    geom_point(size = 0.05, alpha = 0.2) +
    scale_colour_manual(values = as.vector(dpcr_cols[c("negative", dye)])) +
    geom_vline(xintercept = well_coords, linewidth = 0.3, linetype = 4, colour = "#B0B0B0") +
    theme_light() + 
    labs(title = title, tag = this_tag) +
    coord_cartesian(ylim = ylims, expand = FALSE, clip = "off") +
    theme(legend.position = "none",
          plot.margin = margin(0.3, 1, 2, 1, "lines"),
          axis.title.x = element_blank(),
          axis.text.x = element_blank(),
          axis.ticks = element_blank()) +
    scale_x_continuous(breaks = as.vector(well_coords[seq(3, 48, 3)])) +
    annotate(geom = "text", x = midpoints, y = -175, hjust = 1,
             label = templates, size = 2.4, angle = 90)
    #annotate(geom = "text", x = well_coords, y = -300, hjust = 1,
    #         label = names(well_coords), size = 2.4, angle = 60)
  p
}


#####  Paths  #####

path_project <- "/datasets/hb-multicancer-dpcr/work/publications/Positive_control_assays"
path_data <- file.path(path_project, "data")
path_ddpcr <- file.path(path_project, "data", "ddPCR")
path_results <- file.path(path_project, "results")


#####  Global parameters  #####

dpcr_cols = c("FAM" = "#0066A3", "HEX"= "#007B33",
              "Cy5"= "#BB0031", "Cy5.5" = "#53377A",
              "ROX" = "#B3446C", "ATTO590" = "#44A4B2",
              "negative" = "#B0B0B0")

amplicons = c("FAM" = "LHX2", "HEX" = "CUEDC1",
              "Cy5" = "COL2A1-V", "Cy5.5" = "NCAN_s",
              "ROX" = "ZGPAT", "ATTO590" = "NCAN_as")


#####  Load summary files and define templates  #####

# Tissues 
ddpcr_summary_tissue = read_csv(file.path(path_ddpcr, "Tissues", "20241205-predict-tbi-tissue-screen_20241205_analysis.csv"))
well_tissues = unique(ddpcr_summary_tissue[, c("Well", "Sample description 1")])

templates = well_tissues$`Sample description 1`[seq(1, 96, 3)]
templates[templates == "Breast1"] = "Breast"
templates[templates == "Brain"] = "Brain NOS"
templates[templates == "CpG000"] = "UM"
templates[templates == "CpG100"] = "FM"
templates[templates == "Small intestine"] = "Sml intestine"


# BioIVT
ddpcr_summary_bioivt = read_csv(file.path(path_ddpcr, "BioIVT", "20241216-predict-tbi-bioivt-plate2_analysis.csv"))
well_tissues_bioivt = unique(ddpcr_summary_bioivt[, c("Well", "Sample description 1")])

templates_bioivt = well_tissues_bioivt$`Sample description 1`
templates_bioivt[templates_bioivt == "CpG000"] = "UM"
templates_bioivt[templates_bioivt == "CpG100"] = "FM"
templates_bioivt[templates_bioivt == "BioIVT"] = ""
templates_bioivt[templates_bioivt == "Whole Blood"] = "Blood"

names(templates_bioivt) = well_tissues_bioivt$Well

processing_bioivt = read_xlsx(path = file.path(path_ddpcr, "BioIVT", "BioIVT_Sample_TrackingAndNotes.xlsx"))

layout_bioivt_raw = read_xlsx(path = file.path(path_ddpcr, "BioIVT", "20241216-predict-tbi-bis-bioivt-plate-layout.xlsx"), skip = 1)
layout_bioivt = data.frame(layout_bioivt_raw[2:9, 4:9])
rownames(layout_bioivt) = layout_bioivt_raw$...3[2:9]
colnames(layout_bioivt) = paste0("0", as.vector(unlist(layout_bioivt_raw[, 4:9][1, ])))

layout_long = data.frame(
  Well = paste0(
    rownames(layout_bioivt)[row(layout_bioivt)],
    colnames(layout_bioivt)[col(layout_bioivt)]
  ),
  Sample = as.vector(as.matrix(layout_bioivt)),
  row.names = NULL
)
rownames(layout_long) = layout_long$Well

processing_bioivt = left_join(processing_bioivt, layout_long, by=join_by(`Sample description 1` == Sample))
rm(layout_bioivt_raw, layout_bioivt, layout_long)

ddpcr_summary_bioivt = left_join(ddpcr_summary_bioivt, processing_bioivt, by="Well")


#####  Read in ddPCR amplitude data  #####

# Tissues
ddpcr_list_tissue = read_biorad_experiment(file.path(path_ddpcr, "Tissues"))
well_coords = c("00"=0, cumsum(sapply(ddpcr_list_tissue, nrow)))
ddpcr_tissue = ddpcr_as_tibble(ddpcr_list_tissue)

copies_tissue = ddpcr_summary_tissue

copies_tissue = copies_tissue[copies_tissue$Well %in% names(ddpcr_list_tissue), ]
copies_tissue = copies_tissue[copies_tissue$Target %in% c("ZGPAT_CS_20e1", "COL2A1"), ] 

copies_tissue = copies_tissue %>%
  mutate(
    Target = recode(
      Target,
      "COL2A1" = "COL2A1-V",
      "ZGPAT_CS_20e1" = "ZGPAT"
    )
  )

copies_tissue = copies_tissue[copies_tissue$`Sample description 1` != "NTC", ]
copies_tissue$`Conc(copies/µL)`[copies_tissue$Target == "COL2A1-V"] / copies_tissue$`Conc(copies/µL)`[copies_tissue$Target == "ZGPAT"]


# BioIVT cfDNA
ddpcr_list_bioivt = read_biorad_experiment(file.path(path_ddpcr, "BioIVT"))

well_coords_bioivt = c("00"=0, cumsum(sapply(ddpcr_list_bioivt, nrow)))

ddpcr_bioivt = ddpcr_as_tibble(ddpcr_list_bioivt)

copies_bioivt = ddpcr_summary_bioivt[, c("Sample description 1.x", "Sample description 1.y", "Well", 
                                         "Sample ID", "Target", "Tube #", "Plasma Volume (mL)", "Elution Vol ul",
                                         "Notes", "DNA con (ng/ul) Qubit", "Copies/20µLWell", "Conc(copies/µL)")]
#View(copies_bioivt)

copies_bioivt = copies_bioivt[copies_bioivt$Well %in% names(ddpcr_list_bioivt), ]
# Remove tissue positive controls
copies_bioivt = copies_bioivt[!is.na(copies_bioivt$`Sample description 1.y`), ]
# Remove amplicons other than ZGPAT and COL2A1
copies_bioivt = copies_bioivt[copies_bioivt$Target %in% c("ZGPAT_CS20e1", "COL2A1"), ] 
# Remove 3 outlier samples with poor Qubit data
table(copies_bioivt$`DNA con (ng/ul) Qubit` > 3)
copies_bioivt = copies_bioivt[copies_bioivt$`DNA con (ng/ul) Qubit` < 3, ]
# Adjust input DNA to the amount used for each reaction. 17.5 uL of input template solution.
copies_bioivt$input_dna = copies_bioivt$`DNA con (ng/ul) Qubit` * 17.5

copies_bioivt = copies_bioivt %>%
  mutate(
    Target = recode(
      Target,
      "COL2A1" = "COL2A1-V",
      "ZGPAT_CS20e1" = "ZGPAT"
    )
  )

length(unique(copies_bioivt$`Sample description 1.y`))


#####  Stats  #####

fits = list(COL2A1=lm(`Copies/20µLWell` ~ 0 + input_dna, data=copies_bioivt[copies_bioivt$Target == "COL2A1-V", ]),
            ZGPAT=lm(`Copies/20µLWell` ~ 0 + input_dna, data=copies_bioivt[copies_bioivt$Target == "ZGPAT", ]))

lapply(fits, summary)

t.test(`Conc(copies/µL)` ~ Target, data=copies_tissue[copies_tissue$Target %in% c("COL2A1-V", "ZGPAT"), ])
wilcox.test(`Conc(copies/µL)` ~ Target, data=copies_tissue[copies_tissue$Target %in% c("COL2A1-V", "ZGPAT"), ])

median(copies_tissue$`Conc(copies/µL)`[copies_tissue$Target == "COL2A1-V"])
median(copies_tissue$`Conc(copies/µL)`[copies_tissue$Target == "ZGPAT"])


######################
#####  Plotting  #####
######################

#####  1-D plots  #####

# BioIVT
plots_1d_bioivt = list()

templates_bioivt = templates_bioivt[names(templates_bioivt) %in% ddpcr_bioivt$well]

for(i in c(3, 5)) {
  dye = names(dpcr_cols)[i]
  plots_1d_bioivt[[dye]] = ddpcr_plot_bioivt(ddpcr = ddpcr_bioivt,
                                             well_coords = well_coords_bioivt,
                                             templates = templates_bioivt,
                                             dye = dye, title = amplicons[dye])
}


#####  2D plot  #####

# Capture COL2A1-V and ZGPAT dye info
# Create a colour mask by negative, dye, or both dyes

ddpcr_bioivt$detected = "negative"
ddpcr_bioivt$detected[ddpcr_bioivt$Cy5_mask] = "COL2A1-V"
ddpcr_bioivt$detected[ddpcr_bioivt$ROX_mask] = "ZGPAT"
ddpcr_bioivt$detected[ddpcr_bioivt$Cy5_mask & ddpcr_bioivt$ROX_mask] = "Both"
ddpcr_bioivt$detected = factor(ddpcr_bioivt$detected, levels=c("negative", "COL2A1-V", "ZGPAT", "Both"))


pp_c = ggplot(ddpcr_bioivt[ddpcr_bioivt$well %in% copies_bioivt$Well, ], mapping = aes(x = ROX, y = Cy5, colour = detected)) +
  geom_point(size = 0.05, alpha = 0.2) + 
  scale_colour_manual(values = c("negative" = "#B0B0B0", "COL2A1-V"= "#BB0031", "ZGPAT" = "#B3446C", "Both" = "#f03b20")) +
  labs(x = "ZGPAT (ROX)", y = "COL2A1 (Cy5)", tag = "(C)") +
  theme_light() + 
  theme(legend.position = "none")


#####  Fit with Qubit plot  #####

pp_d = ggplot(copies_bioivt, aes(x = input_dna, y = `Copies/20µLWell`, colour = Target)) +
  geom_line(aes(group = `Sample description 1.y`), colour = "grey70", alpha = 0.6) +
  geom_point(size = 2) + 
  scale_colour_manual(values = c("#1b9e77", "#7570b3")) +
  geom_smooth(aes(group = Target, colour = Target),
              method = "lm",
              formula = y ~ 0 + x,
              se = FALSE) +
  theme_light() +
  theme(legend.position = "none") +
  labs(x = "Qubit DNA (ng)",
       y = "ddPCR (copies / 20µL well)",
       tag = "(D)",
       colour = "Amplicon") +
  annotate("text", x = 18, y = 5200, hjust = 1, colour = "#1b9e77", label = deparse(bquote(
    COL2A1 ~ R^2 == .(round(summary(fits$COL2A1)$r.squared, 3))
  )), parse = TRUE) +
  annotate("text", x = 18, y = 4900, hjust = 1, colour = "#7570b3", label = deparse(bquote(
    ZGPAT ~ R^2 == .(round(summary(fits$ZGPAT)$r.squared, 3))
  )), parse = TRUE)


#####  Construct a panel and output as TIFF  #####

pp_bioivt = gridExtra::grid.arrange(grobs = list(plots_1d_bioivt[[1]], pp_c, plots_1d_bioivt[[2]], pp_d), nrow = 2)

ggsave(filename = file.path(path_results, "Figure_4_ddPCR_BioIVT.tiff"),
       plot=pp_bioivt, dpi=600, width=176, height=176, units="mm", compression = "lzw")


#####  Boxplot of tissue data  #####

p_supp_boxplot = ggplot(copies_tissue[copies_tissue$Target %in% c("COL2A1-V", "ZGPAT"), ],
                        mapping = aes(x = Target, y =`Conc(copies/µL)`, colour=Target)) +
  geom_line(mapping = aes(group=Well), colour="grey90") + 
  geom_boxplot(fill = NA) + 
  geom_point() + 
  scale_colour_manual(values = c("#1b9e77", "#7570b3")) +
  theme_light() +
  theme(legend.position = "None") +
  labs(x="Amplicon")

ggsave(filename = file.path(path_results, "Supplemental_Figure_ddPCR_boxplot.pdf"),
       plot=p_supp_boxplot, width=176, height=176, units="mm")

