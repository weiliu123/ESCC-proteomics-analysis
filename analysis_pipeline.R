# =============================================================================#
# analysis_pipeline.R
# =============================================================================#
# Description:
#   Custom R scripts for the associated manuscript: "Proteomic analysis across
# Healthy–NAT–Tumor tissues uncovers clinically relevant biological events in
# esophageal squamous cell carcinoma".
#
# Notes on data availability:
#   This repository contains analysis code only. Raw/identifiable patient-level
#   data are not included and should be obtained from the authors upon reasonable
#   request (subject to ethics/IRB restrictions), or replaced with user-provided
#   input files following the documented directory structure.
# =============================================================================#

# ***************** Processing proteomics data **************-------

##1: Load paired NAT–Tumor TMT datasets (124 pairs),FDR Confidence == High, ratio ------

#================== load ESCC-TMT-1.xlsx
ESCC_TMT_1_csv <- read.csv(
  file = paste(getwd(), "/ESCC-TMT/ESCC-TMT-1.csv", sep = ""),
  stringsAsFactors = FALSE,
  check.names = FALSE
)

# Filter proteins with high confidence only
ESCC_TMT_1_csv_high <- ESCC_TMT_1_csv[which(ESCC_TMT_1_csv[, "Protein FDR Confidence: Combined"] == "High"), ]
ESCC_TMT_1_ratio <- ESCC_TMT_1_csv_high[, 24:33]

colnames(ESCC_TMT_1_ratio) <- c(
  "5B0890_1N",
  "5B0890_1T",
  "5B0892_2N",
  "5B0892_2T",
  "5B0842_3N",
  "5B0842_3T",
  "5B0852_4N",
  "5B0852_4T",
  "5B0918_6N",
  "5B0918_6T"
)
rownames(ESCC_TMT_1_ratio) <- ESCC_TMT_1_csv_high[, "Accession"]

#=================== load ESCC-TMT-2.xlsx
ESCC_TMT_2_csv <- read.csv(
  file = paste(getwd(), "/ESCC-TMT/ESCC-TMT-2.csv", sep = ""),
  stringsAsFactors = FALSE,
  check.names = FALSE
)

# Filter proteins with high confidence only
ESCC_TMT_2_csv_high <- ESCC_TMT_2_csv[which(ESCC_TMT_2_csv[, "Protein FDR Confidence: Combined"] == "High"), ]
ESCC_TMT_2_ratio <- ESCC_TMT_2_csv_high[, 19:28]

colnames(ESCC_TMT_2_ratio) <- c(
  "5B0936_8N",
  "5B0936_8T",
  "5B0880_5N",
  "5B0880_5T",
  "5B0633_9N",
  "5B0633_9T",
  "5B0610_10N",
  "5B0610_10T",
  "5B0780_11N",
  "5B0780_11T"
)
rownames(ESCC_TMT_2_ratio) <- ESCC_TMT_2_csv_high[, "Accession"]

#=================== load ESCC-TMT-3.xlsx
ESCC_TMT_3_csv <- read.csv(
  file = paste(getwd(), "/ESCC-TMT/ESCC-TMT-3.csv", sep = ""),
  stringsAsFactors = FALSE,
  check.names = FALSE
)

# Filter proteins with high confidence only
ESCC_TMT_3_csv_high <- ESCC_TMT_3_csv[which(ESCC_TMT_3_csv[, "Protein FDR Confidence: Combined"] == "High"), ]
ESCC_TMT_3_ratio <- ESCC_TMT_3_csv_high[, 19:28]

colnames(ESCC_TMT_3_ratio) <- c(
  "5B0589_18N",
  "5B0589_18T",
  "5B0593_19N",
  "5B0593_19T",
  "5B0916_20N",
  "5B0916_20T",
  "5B0855_21N",
  "5B0855_21T",
  "5B0891_22N",
  "5B0891_22T"
)
rownames(ESCC_TMT_3_ratio) <- ESCC_TMT_3_csv_high[, "Accession"]

#=================== load ESCC-TMT-4.xlsx
ESCC_TMT_4_csv <- read.csv(
  file = paste(getwd(), "/ESCC-TMT/ESCC-TMT-4.csv", sep = ""),
  stringsAsFactors = FALSE,
  check.names = FALSE
)

# Filter proteins with high confidence only
ESCC_TMT_4_csv_high <- ESCC_TMT_4_csv[which(ESCC_TMT_4_csv[, "Protein FDR Confidence: Combined"] == "High"), ]
ESCC_TMT_4_ratio <- ESCC_TMT_4_csv_high[, 19:28]

colnames(ESCC_TMT_4_ratio) <- c(
  "5B0765_24N",
  "5B0765_24T",
  "5B0630_25N",
  "5B0630_25T",
  "5B0641_26N",
  "5B0641_26T",
  "5B0768_27N",
  "5B0768_27T",
  "5B0581_28N",
  "5B0581_28T"
)
rownames(ESCC_TMT_4_ratio) <- ESCC_TMT_4_csv_high[, "Accession"]

#=================== load ESCC-TMT-7.xlsx
ESCC_TMT_7_csv <- read.csv(
  file = paste(getwd(), "/ESCC-TMT/ESCC-TMT-7.csv", sep = ""),
  stringsAsFactors = FALSE,
  check.names = FALSE
)

# Filter proteins with high confidence only
ESCC_TMT_7_csv_high <- ESCC_TMT_7_csv[which(ESCC_TMT_7_csv[, "Protein FDR Confidence: Combined"] == "High"), ]
ESCC_TMT_7_ratio <- ESCC_TMT_7_csv_high[, 19:28]

colnames(ESCC_TMT_7_ratio) <- c(
  "5B0859_36N",
  "5B0859_36T",
  "5B0856_37N",
  "5B0856_37T",
  "5B0816_38N",
  "5B0816_38T",
  "5B0602_39N",
  "5B0602_39T",
  "5B0592_41N",
  "5B0592_41T"
)
rownames(ESCC_TMT_7_ratio) <- ESCC_TMT_7_csv_high[, "Accession"]

#=================== load ESCC-TMT-8.xlsx
ESCC_TMT_8_csv <- read.csv(
  file = paste(getwd(), "/ESCC-TMT/ESCC-TMT-8.csv", sep = ""),
  stringsAsFactors = FALSE,
  check.names = FALSE
)

# Filter proteins with high confidence only
ESCC_TMT_8_csv_high <- ESCC_TMT_8_csv[which(ESCC_TMT_8_csv[, "Protein FDR Confidence: Combined"] == "High"), ]
ESCC_TMT_8_ratio <- ESCC_TMT_8_csv_high[, 19:28]

colnames(ESCC_TMT_8_ratio) <- c(
  "5B0902_43N",
  "5B0902_43T",
  "5B0857_45N",
  "5B0857_45T",
  "5B0836_46N",
  "5B0836_46T",
  "5B0808_47N",
  "5B0808_47T",
  "5B0771_48N",
  "5B0771_48T"
)
rownames(ESCC_TMT_8_ratio) <- ESCC_TMT_8_csv_high[, "Accession"]

#=================== load ESCC-TMT-9.xlsx
ESCC_TMT_9_csv <- read.csv(
  file = paste(getwd(), "/ESCC-TMT/ESCC-TMT-9.csv", sep = ""),
  stringsAsFactors = FALSE,
  check.names = FALSE
)

# Filter proteins with high confidence only
ESCC_TMT_9_csv_high <- ESCC_TMT_9_csv[which(ESCC_TMT_9_csv[, "Protein FDR Confidence: Combined"] == "High"), ]
ESCC_TMT_9_ratio <- ESCC_TMT_9_csv_high[, 19:28]

colnames(ESCC_TMT_9_ratio) <- c(
  "5B0762_49N",
  "5B0762_49T",
  "5B0761_50N",
  "5B0761_50T",
  "5B0758_51N",
  "5B0758_51T",
  "5B0757_52N",
  "5B0757_52T",
  "5B0745_53N",
  "5B0745_53T"
)
rownames(ESCC_TMT_9_ratio) <- ESCC_TMT_9_csv_high[, "Accession"]

#=================== load ESCC-TMT-10.xlsx
ESCC_TMT_10_csv <- read.csv(
  file = paste(getwd(), "/ESCC-TMT/ESCC-TMT-10.csv", sep = ""),
  stringsAsFactors = FALSE,
  check.names = FALSE
)

# Filter proteins with high confidence only
ESCC_TMT_10_csv_high <- ESCC_TMT_10_csv[which(ESCC_TMT_10_csv[, "Protein FDR Confidence: Combined"] == "High"), ]
ESCC_TMT_10_ratio <- ESCC_TMT_10_csv_high[, 19:28]

colnames(ESCC_TMT_10_ratio) <- c(
  "5B0914_54N",
  "5B0914_54T",
  "5B0907_55N",
  "5B0907_55T",
  "5B0881_56N",
  "5B0881_56T",
  "5B0838_57N",
  "5B0838_57T",
  "5B0820_58N",
  "5B0820_58T"
)
rownames(ESCC_TMT_10_ratio) <- ESCC_TMT_10_csv_high[, "Accession"]

#=================== load ESCC-TMT-11.xlsx
ESCC_TMT_11_csv <- read.csv(
  file = paste(getwd(), "/ESCC-TMT/ESCC-TMT-11.csv", sep = ""),
  stringsAsFactors = FALSE,
  check.names = FALSE
)

# Filter proteins with high confidence only
ESCC_TMT_11_csv_high <- ESCC_TMT_11_csv[which(ESCC_TMT_11_csv[, "Protein FDR Confidence: Combined"] == "High"), ]
ESCC_TMT_11_ratio <- ESCC_TMT_11_csv_high[, 19:28]

colnames(ESCC_TMT_11_ratio) <- c(
  "5B0763_60N",
  "5B0763_60T",
  "5B0746_61N",
  "5B0746_61T",
  "5B0653_62N",
  "5B0653_62T",
  "5B0651_63N",
  "5B0651_63T",
  "5B0638_64N",
  "5B0638_64T"
)
rownames(ESCC_TMT_11_ratio) <- ESCC_TMT_11_csv_high[, "Accession"]

#=================== load ESCC-TMT-12.xlsx
ESCC_TMT_12_csv <- read.csv(
  file = paste(getwd(), "/ESCC-TMT/ESCC-TMT-12.csv", sep = ""),
  stringsAsFactors = FALSE,
  check.names = FALSE
)

# Filter proteins with high confidence only
ESCC_TMT_12_csv_high <- ESCC_TMT_12_csv[which(ESCC_TMT_12_csv[, "Protein FDR Confidence: Combined"] == "High"), ]
ESCC_TMT_12_ratio <- ESCC_TMT_12_csv_high[, 19:28]

colnames(ESCC_TMT_12_ratio) <- c(
  "5B0635_65N",
  "5B0635_65T",
  "5B0628_66N",
  "5B0628_66T",
  "5B0622_67N",
  "5B0622_67T",
  "5B0617_68N",
  "5B0617_68T",
  "5B0605_69N",
  "5B0605_69T"
)
rownames(ESCC_TMT_12_ratio) <- ESCC_TMT_12_csv_high[, "Accession"]

#=================== load ESCC-TMT-13.xlsx
ESCC_TMT_13_csv <- read.csv(
  file = paste(getwd(), "/ESCC-TMT/ESCC-TMT-13.csv", sep = ""),
  stringsAsFactors = FALSE,
  check.names = FALSE
)

# Filter proteins with high confidence only
ESCC_TMT_13_csv_high <- ESCC_TMT_13_csv[which(ESCC_TMT_13_csv[, "Protein FDR Confidence: Combined"] == "High"), ]
ESCC_TMT_13_ratio <- ESCC_TMT_13_csv_high[, 19:28]

colnames(ESCC_TMT_13_ratio) <- c(
  "5B0919_72N",
  "5B0919_72T",
  "5B0908_73N",
  "5B0908_73T",
  "5B0887_74N",
  "5B0887_74T",
  "5B0856_76N",
  "5B0856_76T",
  "5B0846_77N",
  "5B0846_77T"
)
rownames(ESCC_TMT_13_ratio) <- ESCC_TMT_13_csv_high[, "Accession"]

#=================== load ESCC-TMT-14.xlsx
ESCC_TMT_14_csv <- read.csv(
  file = paste(getwd(), "/ESCC-TMT/ESCC-TMT-14.csv", sep = ""),
  stringsAsFactors = FALSE,
  check.names = FALSE
)

# Filter proteins with high confidence only
ESCC_TMT_14_csv_high <- ESCC_TMT_14_csv[which(ESCC_TMT_14_csv[, "Protein FDR Confidence: Combined"] == "High"), ]
ESCC_TMT_14_ratio <- ESCC_TMT_14_csv_high[, 19:28]

colnames(ESCC_TMT_14_ratio) <- c(
  "5B0837_78N",
  "5B0837_78T",
  "5B0825_79N",
  "5B0825_79T",
  "5B0791_80N",
  "5B0791_80T",
  "5B0769_81N",
  "5B0769_81T",
  "5B0766_82N",
  "5B0766_82T"
)
rownames(ESCC_TMT_14_ratio) <- ESCC_TMT_14_csv_high[, "Accession"]

#=================== load ESCC-TMT-15.xlsx
ESCC_TMT_15_csv <- read.csv(
  file = paste(getwd(), "/ESCC-TMT/ESCC-TMT-15.csv", sep = ""),
  stringsAsFactors = FALSE,
  check.names = FALSE
)

# Filter proteins with high confidence only
ESCC_TMT_15_csv_high <- ESCC_TMT_15_csv[which(ESCC_TMT_15_csv[, "Protein FDR Confidence: Combined"] == "High"), ]
ESCC_TMT_15_ratio <- ESCC_TMT_15_csv_high[, 19:28]

colnames(ESCC_TMT_15_ratio) <- c(
  "5B0929_15N",
  "5B0929_15T",
  "5B0928_17N",
  "5B0928_17T",
  "5B0904_42N",
  "5B0904_42T",
  "5B0900_44N",
  "5B0900_44T",
  "5B0886_16N",
  "5B0886_16T"
)
rownames(ESCC_TMT_15_ratio) <- ESCC_TMT_15_csv_high[, "Accession"]

#=================== load ESCC-TMT-16.xlsx
ESCC_TMT_16_csv <- read.csv(
  file = paste(getwd(), "/ESCC-TMT/ESCC-TMT-16.csv", sep = ""),
  stringsAsFactors = FALSE,
  check.names = FALSE
)

# Filter proteins with high confidence only
ESCC_TMT_16_csv_high <- ESCC_TMT_16_csv[which(ESCC_TMT_16_csv[, "Protein FDR Confidence: Combined"] == "High"), ]
ESCC_TMT_16_ratio <- ESCC_TMT_16_csv_high[, 19:28]

colnames(ESCC_TMT_16_ratio) <- c(
  "5B0645_109N",
  "5B0645_109T",
  "5B0621_110N",
  "5B0621_110T",
  "5B0615_12N",
  "5B0615_12T",
  "5B0601_14N",
  "5B0601_14T",
  "5B0578_111N",
  "5B0578_111T"
)
rownames(ESCC_TMT_16_ratio) <- ESCC_TMT_16_csv_high[, "Accession"]


#=================== load ESCC-TMT-17.xlsx
ESCC_TMT_17_csv <- read.csv(
  file = paste(getwd(), "/ESCC-TMT/ESCC-TMT-17.csv", sep = ""),
  stringsAsFactors = FALSE,
  check.names = FALSE
)

# Filter proteins with high confidence only
ESCC_TMT_17_csv_high <- ESCC_TMT_17_csv[which(ESCC_TMT_17_csv[, "Protein FDR Confidence: Combined"] == "High"), ]
ESCC_TMT_17_ratio <- ESCC_TMT_17_csv_high[, 19:28]

colnames(ESCC_TMT_17_ratio) <- c(
  "5B0915_23N",
  "5B0915_23T",
  "5B0913_7N",
  "5B0913_7T",
  "5B0817_59N",
  "5B0817_59T",
  "5B0613_70N",
  "5B0613_70T",
  "5B0612_71N",
  "5B0612_71T"
)
rownames(ESCC_TMT_17_ratio) <- ESCC_TMT_17_csv_high[, "Accession"]

#=================== load ESCC-TMT-18.xlsx
ESCC_TMT_18_csv <- read.csv(
  file = paste(getwd(), "/ESCC-TMT/ESCC-TMT-18.csv", sep = ""),
  stringsAsFactors = FALSE,
  check.names = FALSE
)

# Filter proteins with high confidence only
ESCC_TMT_18_csv_high <- ESCC_TMT_18_csv[which(ESCC_TMT_18_csv[, "Protein FDR Confidence: Combined"] == "High"), ]
ESCC_TMT_18_ratio <- ESCC_TMT_18_csv_high[, 19:28]

colnames(ESCC_TMT_18_ratio) <- c(
  "5B0931_33N",
  "5B0931_33T",
  "5B0885_75N",
  "5B0885_75T",
  "5B0877_31N",
  "5B0877_31T",
  "5B0840_32N",
  "5B0840_32T",
  "5B0826_30N",
  "5B0826_30T"
)
rownames(ESCC_TMT_18_ratio) <- ESCC_TMT_18_csv_high[, "Accession"]

#=================== load ESCC-TMT-19.xlsx
ESCC_TMT_19_csv <- read.csv(
  file = paste(getwd(), "/ESCC-TMT/ESCC-TMT-19.csv", sep = ""),
  stringsAsFactors = FALSE,
  check.names = FALSE
)

# Filter proteins with high confidence only
ESCC_TMT_19_csv_high <- ESCC_TMT_19_csv[which(ESCC_TMT_19_csv[, "Protein FDR Confidence: Combined"] == "High"), ]
ESCC_TMT_19_ratio <- ESCC_TMT_19_csv_high[, 19:28]

colnames(ESCC_TMT_19_ratio) <- c(
  "5B0823_35N",
  "5B0823_35T",
  "5B0818_34N",
  "5B0818_34T",
  "5B0754_83N",
  "5B0754_83T",
  "5B0753_84N",
  "5B0753_84T",
  "5B0752_85N",
  "5B0752_85T"
)
rownames(ESCC_TMT_19_ratio) <- ESCC_TMT_19_csv_high[, "Accession"]

#=================== load ESCC-TMT-20.xlsx
ESCC_TMT_20_csv <- read.csv(
  file = paste(getwd(), "/ESCC-TMT/ESCC-TMT-20.csv", sep = ""),
  stringsAsFactors = FALSE,
  check.names = FALSE
)

# Filter proteins with high confidence only
ESCC_TMT_20_csv_high <- ESCC_TMT_20_csv[which(ESCC_TMT_20_csv[, "Protein FDR Confidence: Combined"] == "High"), ]
ESCC_TMT_20_ratio <- ESCC_TMT_20_csv_high[, 19:28]

colnames(ESCC_TMT_20_ratio) <- c(
  "5B0646_87N",
  "5B0646_87T",
  "5B0631_88N",
  "5B0631_88T",
  "5B0629_89N",
  "5B0629_89T",
  "5B0626_86N",
  "5B0626_86T",
  "5B0611_116N",
  "5B0611_116T"
)
rownames(ESCC_TMT_20_ratio) <- ESCC_TMT_20_csv_high[, "Accession"]

#=================== load ESCC-TMT-21.xlsx
ESCC_TMT_21_csv <- read.csv(
  file = paste(getwd(), "/ESCC-TMT/ESCC-TMT-21.csv", sep = ""),
  stringsAsFactors = FALSE,
  check.names = FALSE
)

# Filter proteins with high confidence only
ESCC_TMT_21_csv_high <- ESCC_TMT_21_csv[which(ESCC_TMT_21_csv[, "Protein FDR Confidence: Combined"] == "High"), ]
ESCC_TMT_21_ratio <- ESCC_TMT_21_csv_high[, 19:28]

colnames(ESCC_TMT_21_ratio) <- c(
  "5B0894_90N",
  "5B0894_90T",
  "5B0888_91N",
  "5B0888_91T",
  "5B0884_92N",
  "5B0884_92T",
  "5B0851_93N",
  "5B0851_93T",
  "5B0849_94N",
  "5B0849_94T"
)
rownames(ESCC_TMT_21_ratio) <- ESCC_TMT_21_csv_high[, "Accession"]

#=================== load ESCC-TMT-22.xlsx
ESCC_TMT_22_csv <- read.csv(
  file = paste(getwd(), "/ESCC-TMT/ESCC-TMT-22.csv", sep = ""),
  stringsAsFactors = FALSE,
  check.names = FALSE
)

# Filter proteins with high confidence only
ESCC_TMT_22_csv_high <- ESCC_TMT_22_csv[which(ESCC_TMT_22_csv[, "Protein FDR Confidence: Combined"] == "High"), ]
ESCC_TMT_22_ratio <- ESCC_TMT_22_csv_high[, 19:28]

colnames(ESCC_TMT_22_ratio) <- c(
  "5B0841_95N",
  "5B0841_95T",
  "5B0839_96N",
  "5B0839_96T",
  "5B0835_97N",
  "5B0835_97T",
  "5B0828_98N",
  "5B0828_98T",
  "5B0782_99N",
  "5B0782_99T"
)
rownames(ESCC_TMT_22_ratio) <- ESCC_TMT_22_csv_high[, "Accession"]

#=================== load ESCC-TMT-23.xlsx
ESCC_TMT_23_csv <- read.csv(
  file = paste(getwd(), "/ESCC-TMT/ESCC-TMT-23.csv", sep = ""),
  stringsAsFactors = FALSE,
  check.names = FALSE
)

# Filter proteins with high confidence only
ESCC_TMT_23_csv_high <- ESCC_TMT_23_csv[which(ESCC_TMT_23_csv[, "Protein FDR Confidence: Combined"] == "High"), ]
ESCC_TMT_23_ratio <- ESCC_TMT_23_csv_high[, 19:28]

colnames(ESCC_TMT_23_ratio) <- c(
  "5B0779_100N",
  "5B0779_100T",
  "5B0756_101N",
  "5B0756_101T",
  "5B0751_102N",
  "5B0751_102T",
  "5B0654_103N",
  "5B0654_103T",
  "5B0649_104N",
  "5B0649_104T"
)
rownames(ESCC_TMT_23_ratio) <- ESCC_TMT_23_csv_high[, "Accession"]

#=================== load ESCC-TMT-24.xlsx
ESCC_TMT_24_csv <- read.csv(
  file = paste(getwd(), "/ESCC-TMT/ESCC-TMT-24.csv", sep = ""),
  stringsAsFactors = FALSE,
  check.names = FALSE
)

# Filter proteins with high confidence only
ESCC_TMT_24_csv_high <- ESCC_TMT_24_csv[which(ESCC_TMT_24_csv[, "Protein FDR Confidence: Combined"] == "High"), ]
ESCC_TMT_24_ratio <- ESCC_TMT_24_csv_high[, 19:28]

colnames(ESCC_TMT_24_ratio) <- c(
  "5B0935_120N",
  "5B0935_120T",
  "5B0923_121N",
  "5B0923_121T",
  "5B0831_122N",
  "5B0831_122T",
  "5B0770_123N",
  "5B0770_123T",
  "5B0650_124N",
  "5B0650_124T"
)
rownames(ESCC_TMT_24_ratio) <- ESCC_TMT_24_csv_high[, "Accession"]

#=================== load ESCC-TMT-25.xlsx
ESCC_TMT_25_csv <- read.csv(
  file = paste(getwd(), "/ESCC-TMT/ESCC-TMT-25.csv", sep = ""),
  stringsAsFactors = FALSE,
  check.names = FALSE
)

# Filter proteins with high confidence only
ESCC_TMT_25_csv_high <- ESCC_TMT_25_csv[which(ESCC_TMT_25_csv[, "Protein FDR Confidence: Combined"] == "High"), ]
ESCC_TMT_25_ratio <- ESCC_TMT_25_csv_high[, 19:28]

colnames(ESCC_TMT_25_ratio) <- c(
  "5B0827_108N",
  "5B0827_108T",
  "5B0595_40N",
  "5B0595_40T",
  "5B0608_113N",
  "5B0608_113T",
  "5B0606_114N",
  "5B0606_114T",
  "5B0598_115N",
  "5B0598_115T"
)
rownames(ESCC_TMT_25_ratio) <- ESCC_TMT_25_csv_high[, "Accession"]

#=================== load ESCC-TMT-26.xlsx
ESCC_TMT_26_csv <- read.csv(
  file = paste(getwd(), "/ESCC-TMT/ESCC-TMT-26.csv", sep = ""),
  stringsAsFactors = FALSE,
  check.names = FALSE
)

# Filter proteins with high confidence only
ESCC_TMT_26_csv_high <- ESCC_TMT_26_csv[which(ESCC_TMT_26_csv[, "Protein FDR Confidence: Combined"] == "High"), ]
ESCC_TMT_26_ratio <- ESCC_TMT_26_csv_high[, 19:28]

colnames(ESCC_TMT_26_ratio) <- c(
  "5B0603_117N",
  "5B0603_117T",
  "5B0594_118N",
  "5B0594_118T",
  "5B0590_29N",
  "5B0590_29T",
  "5B0640_105N",
  "5B0640_105T",
  "5B0627_106N",
  "5B0627_106T"
)
rownames(ESCC_TMT_26_ratio) <- ESCC_TMT_26_csv_high[, "Accession"]

#=================== load ESCC-TMT-27.xlsx
ESCC_TMT_27_csv <- read.csv(
  file = paste(getwd(), "/ESCC-TMT/ESCC-TMT-27.csv", sep = ""),
  stringsAsFactors = FALSE,
  check.names = FALSE
)

# Filter proteins with high confidence only
ESCC_TMT_27_csv_high <- ESCC_TMT_27_csv[which(ESCC_TMT_27_csv[, "Protein FDR Confidence: Combined"] == "High"), ]
ESCC_TMT_27_ratio <- ESCC_TMT_27_csv_high[, 19:28]

colnames(ESCC_TMT_27_ratio) <- c(
  "5B0625_107N",
  "5B0625_107T",
  "5B0580_119N",
  "5B0580_119T",
  "5B0647_125N",
  "5B0647_125T",
  "5B0600_126N",
  "5B0600_126T",
  "5B0882_127N",
  "5B0882_127T"
)
rownames(ESCC_TMT_27_ratio) <- ESCC_TMT_27_csv_high[, "Accession"]

##2: Count the total number of proteins, with FDR Confidence == High, and map to Gene Symbols. -------------
NumOfAllProtein <- rep(0, length = 25)
AllProtein <- rownames(ESCC_TMT_1_ratio)                              # 10956 proteins
NumOfAllProtein[1] <- length(AllProtein)
AllProtein <- unique(union(AllProtein, rownames(ESCC_TMT_2_ratio)))   # 11651 proteins
NumOfAllProtein[2] <- length(AllProtein)
AllProtein <- unique(union(AllProtein, rownames(ESCC_TMT_3_ratio)))   # 12122 proteins
NumOfAllProtein[3] <- length(AllProtein)
AllProtein <- unique(union(AllProtein, rownames(ESCC_TMT_4_ratio)))   # 12373 proteins
NumOfAllProtein[4] <- length(AllProtein)
AllProtein <- unique(union(AllProtein, rownames(ESCC_TMT_7_ratio)))   # 12669 proteins
NumOfAllProtein[5] <- length(AllProtein)
AllProtein <- unique(union(AllProtein, rownames(ESCC_TMT_8_ratio)))   # 12863 proteins
NumOfAllProtein[6] <- length(AllProtein)
AllProtein <- unique(union(AllProtein, rownames(ESCC_TMT_9_ratio)))   # 12992 proteins
NumOfAllProtein[7] <- length(AllProtein)
AllProtein <- unique(union(AllProtein, rownames(ESCC_TMT_10_ratio)))   # 13074 proteins
NumOfAllProtein[8] <- length(AllProtein)
AllProtein <- unique(union(AllProtein, rownames(ESCC_TMT_11_ratio)))   # 13192 proteins
NumOfAllProtein[9] <- length(AllProtein)
AllProtein <- unique(union(AllProtein, rownames(ESCC_TMT_12_ratio)))   # 13320 proteins
NumOfAllProtein[10] <- length(AllProtein)
AllProtein <- unique(union(AllProtein, rownames(ESCC_TMT_13_ratio)))   # 13368 proteins
NumOfAllProtein[11] <- length(AllProtein)
AllProtein <- unique(union(AllProtein, rownames(ESCC_TMT_14_ratio)))   # 13433 proteins
NumOfAllProtein[12] <- length(AllProtein)
AllProtein <- unique(union(AllProtein, rownames(ESCC_TMT_15_ratio)))   # 13540 proteins
NumOfAllProtein[13] <- length(AllProtein)
AllProtein <- unique(union(AllProtein, rownames(ESCC_TMT_16_ratio)))   # 13736 proteins
NumOfAllProtein[14] <- length(AllProtein)
AllProtein <- unique(union(AllProtein, rownames(ESCC_TMT_17_ratio)))   # 13779 proteins
NumOfAllProtein[15] <- length(AllProtein)
AllProtein <- unique(union(AllProtein, rownames(ESCC_TMT_18_ratio)))   # 13838 proteins
NumOfAllProtein[16] <- length(AllProtein)
AllProtein <- unique(union(AllProtein, rownames(ESCC_TMT_19_ratio)))   # 13886 proteins
NumOfAllProtein[17] <- length(AllProtein)
AllProtein <- unique(union(AllProtein, rownames(ESCC_TMT_20_ratio)))   # 13946 proteins
NumOfAllProtein[18] <- length(AllProtein)
AllProtein <- unique(union(AllProtein, rownames(ESCC_TMT_21_ratio)))   # 13982 proteins
NumOfAllProtein[19] <- length(AllProtein)
AllProtein <- unique(union(AllProtein, rownames(ESCC_TMT_22_ratio)))   # 14016 proteins
NumOfAllProtein[20] <- length(AllProtein)
AllProtein <- unique(union(AllProtein, rownames(ESCC_TMT_23_ratio)))   # 14083 proteins
NumOfAllProtein[21] <- length(AllProtein)
AllProtein <- unique(union(AllProtein, rownames(ESCC_TMT_24_ratio)))   # 14136 proteins
NumOfAllProtein[22] <- length(AllProtein)
AllProtein <- unique(union(AllProtein, rownames(ESCC_TMT_25_ratio)))   # 14198 proteins
NumOfAllProtein[23] <- length(AllProtein)
AllProtein <- unique(union(AllProtein, rownames(ESCC_TMT_26_ratio)))   # 14217 proteins
NumOfAllProtein[24] <- length(AllProtein)
AllProtein <- unique(union(AllProtein, rownames(ESCC_TMT_27_ratio)))   # 14231 proteins
NumOfAllProtein[25] <- length(AllProtein)

ESCC_TMT <- matrix(NA, nrow = length(AllProtein), ncol = 250)
rownames(ESCC_TMT) <- AllProtein
colnames(ESCC_TMT) <- 1:250

ESCC_TMT[rownames(ESCC_TMT_1_ratio), 1:10] <- as.matrix(ESCC_TMT_1_ratio)
colnames(ESCC_TMT)[1:10] <- colnames(ESCC_TMT_1_ratio)

ESCC_TMT[rownames(ESCC_TMT_2_ratio), 11:20] <- as.matrix(ESCC_TMT_2_ratio)
colnames(ESCC_TMT)[11:20] <- colnames(ESCC_TMT_2_ratio)

ESCC_TMT[rownames(ESCC_TMT_3_ratio), 21:30] <- as.matrix(ESCC_TMT_3_ratio)
colnames(ESCC_TMT)[21:30] <- colnames(ESCC_TMT_3_ratio)

ESCC_TMT[rownames(ESCC_TMT_4_ratio), 31:40] <- as.matrix(ESCC_TMT_4_ratio)
colnames(ESCC_TMT)[31:40] <- colnames(ESCC_TMT_4_ratio)

ESCC_TMT[rownames(ESCC_TMT_7_ratio), 41:50] <- as.matrix(ESCC_TMT_7_ratio)
colnames(ESCC_TMT)[41:50] <- colnames(ESCC_TMT_7_ratio)

ESCC_TMT[rownames(ESCC_TMT_8_ratio), 51:60] <- as.matrix(ESCC_TMT_8_ratio)
colnames(ESCC_TMT)[51:60] <- colnames(ESCC_TMT_8_ratio)

ESCC_TMT[rownames(ESCC_TMT_9_ratio), 61:70] <- as.matrix(ESCC_TMT_9_ratio)
colnames(ESCC_TMT)[61:70] <- colnames(ESCC_TMT_9_ratio)

ESCC_TMT[rownames(ESCC_TMT_10_ratio), 71:80] <- as.matrix(ESCC_TMT_10_ratio)
colnames(ESCC_TMT)[71:80] <- colnames(ESCC_TMT_10_ratio)

ESCC_TMT[rownames(ESCC_TMT_11_ratio), 81:90] <- as.matrix(ESCC_TMT_11_ratio)
colnames(ESCC_TMT)[81:90] <- colnames(ESCC_TMT_11_ratio)

ESCC_TMT[rownames(ESCC_TMT_12_ratio), 91:100] <- as.matrix(ESCC_TMT_12_ratio)
colnames(ESCC_TMT)[91:100] <- colnames(ESCC_TMT_12_ratio)

ESCC_TMT[rownames(ESCC_TMT_13_ratio), 101:110] <- as.matrix(ESCC_TMT_13_ratio)
colnames(ESCC_TMT)[101:110] <- colnames(ESCC_TMT_13_ratio)

ESCC_TMT[rownames(ESCC_TMT_14_ratio), 111:120] <- as.matrix(ESCC_TMT_14_ratio)
colnames(ESCC_TMT)[111:120] <- colnames(ESCC_TMT_14_ratio)

ESCC_TMT[rownames(ESCC_TMT_15_ratio), 121:130] <- as.matrix(ESCC_TMT_15_ratio)
colnames(ESCC_TMT)[121:130] <- colnames(ESCC_TMT_15_ratio)

ESCC_TMT[rownames(ESCC_TMT_16_ratio), 131:140] <- as.matrix(ESCC_TMT_16_ratio)
colnames(ESCC_TMT)[131:140] <- colnames(ESCC_TMT_16_ratio)

ESCC_TMT[rownames(ESCC_TMT_17_ratio), 141:150] <- as.matrix(ESCC_TMT_17_ratio)
colnames(ESCC_TMT)[141:150] <- colnames(ESCC_TMT_17_ratio)

ESCC_TMT[rownames(ESCC_TMT_18_ratio), 151:160] <- as.matrix(ESCC_TMT_18_ratio)
colnames(ESCC_TMT)[151:160] <- colnames(ESCC_TMT_18_ratio)

ESCC_TMT[rownames(ESCC_TMT_19_ratio), 161:170] <- as.matrix(ESCC_TMT_19_ratio)
colnames(ESCC_TMT)[161:170] <- colnames(ESCC_TMT_19_ratio)

ESCC_TMT[rownames(ESCC_TMT_20_ratio), 171:180] <- as.matrix(ESCC_TMT_20_ratio)
colnames(ESCC_TMT)[171:180] <- colnames(ESCC_TMT_20_ratio)

ESCC_TMT[rownames(ESCC_TMT_21_ratio), 181:190] <- as.matrix(ESCC_TMT_21_ratio)
colnames(ESCC_TMT)[181:190] <- colnames(ESCC_TMT_21_ratio)

ESCC_TMT[rownames(ESCC_TMT_22_ratio), 191:200] <- as.matrix(ESCC_TMT_22_ratio)
colnames(ESCC_TMT)[191:200] <- colnames(ESCC_TMT_22_ratio)

ESCC_TMT[rownames(ESCC_TMT_23_ratio), 201:210] <- as.matrix(ESCC_TMT_23_ratio)
colnames(ESCC_TMT)[201:210] <- colnames(ESCC_TMT_23_ratio)

ESCC_TMT[rownames(ESCC_TMT_24_ratio), 211:220] <- as.matrix(ESCC_TMT_24_ratio)
colnames(ESCC_TMT)[211:220] <- colnames(ESCC_TMT_24_ratio)

ESCC_TMT[rownames(ESCC_TMT_25_ratio), 221:230] <- as.matrix(ESCC_TMT_25_ratio)
colnames(ESCC_TMT)[221:230] <- colnames(ESCC_TMT_25_ratio)

ESCC_TMT[rownames(ESCC_TMT_26_ratio), 231:240] <- as.matrix(ESCC_TMT_26_ratio)
colnames(ESCC_TMT)[231:240] <- colnames(ESCC_TMT_26_ratio)

ESCC_TMT[rownames(ESCC_TMT_27_ratio), 241:250] <- as.matrix(ESCC_TMT_27_ratio)
colnames(ESCC_TMT)[241:250] <- colnames(ESCC_TMT_27_ratio)

ESCC_TMT <- ESCC_TMT[, c(-43, -44)]  # 删除2个重复样本


##3: 20 Healthy proteoic data ----------
ESCC_NORMAL_TMT_1_csv <- read.csv(
  file = paste("D:/Proteomics/ESCC-TMT-Normal/ESCC-NORMAL-TMT-1.csv", sep =
                 ""),
  stringsAsFactors = FALSE,
  check.names = FALSE
)

#3.1.1 Confidence == High, Medium, Low
ESCC_NORMAL_TMT_1_ratio <- ESCC_NORMAL_TMT_1_csv[, 19:28]
colnames(ESCC_NORMAL_TMT_1_ratio) <- paste0("N", c(1:10))
rownames(ESCC_NORMAL_TMT_1_ratio) <- ESCC_NORMAL_TMT_1_csv[, "Accession"]

#3.1.2 Confidence == High
ESCC_NORMAL_TMT_1_ratio.High <- ESCC_NORMAL_TMT_1_csv[which(ESCC_NORMAL_TMT_1_csv[, "Protein FDR Confidence: Combined"] == "High"), 19:28]
colnames(ESCC_NORMAL_TMT_1_ratio.High) <- paste0("N", c(1:10))
rownames(ESCC_NORMAL_TMT_1_ratio.High) <- ESCC_NORMAL_TMT_1_csv[which(ESCC_NORMAL_TMT_1_csv[, "Protein FDR Confidence: Combined"] == "High"), "Accession"]

#3.2 load ESCC-NORMAL-TMT-2.csv
ESCC_NORMAL_TMT_2_csv <- read.csv(
  file = paste("D:/Proteomics/ESCC-TMT-Normal/ESCC-NORMAL-TMT-2.csv", sep =
                 ""),
  stringsAsFactors = FALSE,
  check.names = FALSE
)

#3.2.1 Confidence == High, Medium, Low
ESCC_NORMAL_TMT_2_ratio <- ESCC_NORMAL_TMT_2_csv[, 19:28]
colnames(ESCC_NORMAL_TMT_2_ratio) <- paste0("N", c(11:20))
rownames(ESCC_NORMAL_TMT_2_ratio) <- ESCC_NORMAL_TMT_2_csv[, "Accession"]

#3.2.2 Confidence == High
ESCC_NORMAL_TMT_2_ratio.High <- ESCC_NORMAL_TMT_2_csv[which(ESCC_NORMAL_TMT_2_csv[, "Protein FDR Confidence: Combined"] == "High"), 19:28]
colnames(ESCC_NORMAL_TMT_2_ratio.High) <- paste0("N", c(11:20))
rownames(ESCC_NORMAL_TMT_2_ratio.High) <- ESCC_NORMAL_TMT_2_csv[which(ESCC_NORMAL_TMT_2_csv[, "Protein FDR Confidence: Combined"] == "High"), "Accession"]

AllProtein <- rownames(ESCC_NORMAL_TMT_1_ratio)                              # 7687 proteins
AllProtein <- unique(union(AllProtein, rownames(ESCC_NORMAL_TMT_2_ratio)))   # 8349 proteins

ESCC_Normal <- matrix(NA, nrow = length(AllProtein), ncol = 20)
rownames(ESCC_Normal) <- AllProtein
colnames(ESCC_Normal) <- c(colnames(ESCC_NORMAL_TMT_1_ratio),
                           colnames(ESCC_NORMAL_TMT_2_ratio))

ESCC_Normal[rownames(ESCC_NORMAL_TMT_1_ratio), 1:10] <- as.matrix(ESCC_NORMAL_TMT_1_ratio)
ESCC_Normal[rownames(ESCC_NORMAL_TMT_2_ratio), 11:20] <- as.matrix(ESCC_NORMAL_TMT_2_ratio)

# Confidence == High
AllProtein <- rownames(ESCC_NORMAL_TMT_1_ratio.High)                              # 6618 proteins
AllProtein <- unique(union(AllProtein, rownames(ESCC_NORMAL_TMT_2_ratio.High)))   # 7149 proteins

# AllProtein_noLog2_noNorm
ESCC_Normal <- matrix(NA, nrow = length(AllProtein), ncol = 20)
rownames(ESCC_Normal) <- AllProtein
colnames(ESCC_Normal) <- c(colnames(ESCC_NORMAL_TMT_1_ratio.High),
                           colnames(ESCC_NORMAL_TMT_2_ratio.High))

ESCC_Normal[rownames(ESCC_NORMAL_TMT_1_ratio.High), 1:10] <- as.matrix(ESCC_NORMAL_TMT_1_ratio.High)
ESCC_Normal[rownames(ESCC_NORMAL_TMT_2_ratio.High), 11:20] <- as.matrix(ESCC_NORMAL_TMT_2_ratio.High)


##4: Load Protein–Gene mapping (from UniProt) -------
load(file = "D:/Proteomics/ESCC137/RData/Protein_Gene.RData")

## Initialize combined expression matrix
## Rows: all proteins in Protein_Gene
## Columns: Healthy (ESCC_Normal) + NAT/Tumor (ESCC_TMT)
Healthy_NAT_Tumor <- matrix(NA,
                            nrow = nrow(Protein_Gene),
                            ncol = length(colnames(ESCC_Normal)) + length(colnames(ESCC_TMT)))

rownames(Healthy_NAT_Tumor) <- rownames(Protein_Gene)
colnames(Healthy_NAT_Tumor) <- c(colnames(ESCC_Normal), colnames(ESCC_TMT))

## Fill Healthy samples (first 20 columns)
common.prots <- intersect(rownames(ESCC_Normal), rownames(Protein_Gene))
Healthy_NAT_Tumor[common.prots, 1:ncol(ESCC_Normal)] <-
  ESCC_Normal[common.prots, ]

## Fill NAT + Tumor samples
Healthy_NAT_Tumor[rownames(ESCC_TMT), (ncol(ESCC_Normal) + 1):ncol(Healthy_NAT_Tumor)] <-
  ESCC_TMT

## Log2 transform
Healthy_NAT_Tumor.Log2 <- log2(Healthy_NAT_Tumor)

## Sample-wise mean centering (no scaling)
Healthy_NAT_Tumor.Log2.center <- scale(
  Healthy_NAT_Tumor.Log2,
  center = apply(Healthy_NAT_Tumor.Log2, 2, mean, na.rm = TRUE),
  scale = FALSE
)

# Save / Load processed matrix

# save(
#   Healthy_NAT_Tumor.Log2.center,
#   file = "D:/Proteomics/Normal/NormalPrj/RData/Healthy_NAT_Tumor.noCorrected.High.Log2.center.20240616.RData"
# )

load(file = "D:/Proteomics/Normal/NormalPrj/RData/Healthy_NAT_Tumor.noCorrected.High.Log2.center.20240616.RData")



# Heatmap legend for sample classes (Healthy / NAT / Tumor) -------

library(pheatmap)
library(ggsci)

d <- matrix(0, nrow = 3, ncol = 124)
rownames(d) <- c("Healthy", "NAT", "Tumor")
d[1, 1:20] <- 1
d[2, ] <- 2
d[3, ] <- 3

mycolor <- c("grey90", pal_npg("nrc", alpha = 1)(9)[c(3, 4, 1)])

ph <- pheatmap(
  d,
  annotation_col = NA,
  annotation_row = NA,
  annotation_colors = NA,
  scale = "none",
  breaks = NA,
  border_color = "white",
  cluster_cols = FALSE,
  cluster_rows = FALSE,
  annotation_names_row = FALSE,
  annotation_names_col = FALSE,
  show_rownames = TRUE,
  color = mycolor,
  cellheight = 8,
  cellwidth = 4,
  main = NA,
  fontsize = 8,
  fontsize_row = 8,
  fontsize_col = 4
)

# Missingness-based protein filtering and overlap comparison--------

load(file = "D:/Proteomics/Normal/NormalPrj/RData/Healthy_NAT_Tumor.noCorrected.High.Log2.center.20240616.RData")
load(file = "D:/Proteomics/Normal/NormalPrj/RData/Diff.H_NAT_T.noRUV2.High.20240614.RData")

filter_by_missingness <- function(mat, max_na) {
  idx_del <- which(apply(mat, 1, function(x)
    sum(is.na(x)) > max_na))
  list(mat_omit_half = mat[-idx_del, , drop = FALSE], mat_omit_all  = na.omit(mat))
}

Healthy.exp <- Healthy_NAT_Tumor.Log2.center[, 1:20]
NAT.exp     <- Healthy_NAT_Tumor.Log2.center[, 21:144]
Tumor.exp   <- Healthy_NAT_Tumor.Log2.center[, 145:268]

Healthy.f <- filter_by_missingness(Healthy.exp, max_na = 10)
NAT.f     <- filter_by_missingness(NAT.exp, max_na = 62)
Tumor.f   <- filter_by_missingness(Tumor.exp, max_na = 62)

Healthy.exp.0.5NAomit <- Healthy.f$mat_omit_half
Healthy.exp.NAomit    <- Healthy.f$mat_omit_all

NAT.exp.0.5NAomit <- NAT.f$mat_omit_half
NAT.exp.NAomit    <- NAT.f$mat_omit_all

Tumor.exp.0.5NAomit <- Tumor.f$mat_omit_half
Tumor.exp.NAomit    <- Tumor.f$mat_omit_all

Prot.diff <- setdiff(rownames(Tumor.exp.0.5NAomit),
                     rownames(Healthy.exp.0.5NAomit))

# Venn diagram (Euler) for quantified proteins-----------

library(eulerr)

A <- rownames(Healthy.exp.0.5NAomit)
B <- rownames(Tumor.exp.0.5NAomit)
A_B <- intersect(A, B)
length(A_B)

fit1 <- euler(c(
  "A"   = length(A) - length(A_B),
  "B"   = length(B) - length(A_B),
  "A&B" = length(A_B)
))
plot(
  fit1,
  fills = list(fill = c("#00A087", "#FF7F0E"), alpha = 0.5),
  legend = list(labels = c("Healthy", "NAT/Tumor")),
  quantities = list(type = "counts")
)

A <- rownames(Healthy.exp.NAomit)
B <- rownames(Tumor.exp.NAomit)
A_B <- intersect(A, B)
length(A_B)

fit1 <- euler(c(
  "A"   = length(A) - length(A_B),
  "B"   = length(B) - length(A_B),
  "A&B" = length(A_B)
))
plot(
  fit1,
  fills = list(fill = c("#00A087", "#FF7F0E"), alpha = 0.5),
  legend = list(labels = c("Healthy", "NAT/Tumor")),
  quantities = list(type = "counts")
)

# Batch-wise expression distribution (boxplots across TMT batches)---------
commonProts <- intersect(rownames(Tumor.exp.0.5NAomit),
                         rownames(Healthy.exp.0.5NAomit))

load(file = "D:/Proteomics/RData/ESCC_TMT_nolog2_noNorm.RData")

ESCC_TMT_log2 <- log2(ESCC_TMT)
ESCC_TMT_log2_center <- scale(
  ESCC_TMT_log2,
  center = apply(ESCC_TMT_log2, 2, mean, na.rm = TRUE),
  scale = FALSE
)

combat_edata <- cbind(ESCC_TMT_log2_center[commonProts, ], Healthy.exp.0.5NAomit[commonProts, ])

expVal <- numeric(nrow(combat_edata) * ncol(combat_edata))
expVal.Batch <- numeric(nrow(combat_edata) * ncol(combat_edata))
sampleInd <- numeric(nrow(combat_edata) * ncol(combat_edata))

for (i in 1:27) {
  expVal.Batch[((i - 1) * 10 * nrow(combat_edata) + 1):(i * 10 * nrow(combat_edata))] <- i
  for (j in 1:10) {
    startInd <- ((i - 1) * 10 + j - 1) * nrow(combat_edata)
    expVal[(startInd + 1):(startInd + nrow(combat_edata))] <- combat_edata[, (i - 1) * 10 + j]
    sampleInd[(startInd + 1):(startInd + nrow(combat_edata))] <- (i - 1) * 10 + j
  }
}

da <- data.frame(
  PCVal = expVal,
  class = factor(expVal.Batch, unique(expVal.Batch)),
  sample = sampleInd
)

library(ggplot2)

p <- ggplot(da, aes(
  x = class,
  y = PCVal,
  group = class,
  colour = class
))
p +
  geom_boxplot(show.legend = FALSE) +
  labs(x = "Group", y = expression(Log[2](ratio))) +
  theme_classic()

# Protein confidence summary (High / Medium / Low)---------

NumOfHigh <- integer(2)
NumOfMedium <- integer(2)
NumOfLow <- integer(2)

ESCC_NORMAL_TMT_1_csv <- read.csv(file = "D:/Proteomics/ESCC-TMT-Normal/ESCC-NORMAL-TMT-1.csv",
                                  stringsAsFactors = FALSE,
                                  check.names = FALSE)

NumOfHigh[1] <- length(which(
  ESCC_NORMAL_TMT_1_csv$`Protein FDR Confidence: Combined` == "High"
))
NumOfMedium[1] <- length(which(
  ESCC_NORMAL_TMT_1_csv$`Protein FDR Confidence: Combined` == "Medium"
))
NumOfLow[1] <- length(which(
  ESCC_NORMAL_TMT_1_csv$`Protein FDR Confidence: Combined` == "Low"
))

Prot1.High <- ESCC_NORMAL_TMT_1_csv$Accession[which(ESCC_NORMAL_TMT_1_csv$`Protein FDR Confidence: Combined` == "High")]
Prot1.Medium <- ESCC_NORMAL_TMT_1_csv$Accession[which(ESCC_NORMAL_TMT_1_csv$`Protein FDR Confidence: Combined` == "Medium")]
Prot1.Low <- ESCC_NORMAL_TMT_1_csv$Accession[which(ESCC_NORMAL_TMT_1_csv$`Protein FDR Confidence: Combined` == "Low")]

ESCC_NORMAL_TMT_2_csv <- read.csv(file = "D:/Proteomics/ESCC-TMT-Normal/ESCC-NORMAL-TMT-2.csv",
                                  stringsAsFactors = FALSE,
                                  check.names = FALSE)

NumOfHigh[2] <- length(which(
  ESCC_NORMAL_TMT_2_csv$`Protein FDR Confidence: Combined` == "High"
))
NumOfMedium[2] <- length(which(
  ESCC_NORMAL_TMT_2_csv$`Protein FDR Confidence: Combined` == "Medium"
))
NumOfLow[2] <- length(which(
  ESCC_NORMAL_TMT_2_csv$`Protein FDR Confidence: Combined` == "Low"
))

Prot2.High <- ESCC_NORMAL_TMT_2_csv$Accession[which(ESCC_NORMAL_TMT_2_csv$`Protein FDR Confidence: Combined` == "High")]
Prot2.Medium <- ESCC_NORMAL_TMT_2_csv$Accession[which(ESCC_NORMAL_TMT_2_csv$`Protein FDR Confidence: Combined` == "Medium")]
Prot2.Low <- ESCC_NORMAL_TMT_2_csv$Accession[which(ESCC_NORMAL_TMT_2_csv$`Protein FDR Confidence: Combined` == "Low")]

Prot.High <- union(Prot1.High, Prot2.High)
Prot.Medium <- union(Prot1.Medium, Prot2.Medium)
Prot.Medium <- setdiff(Prot.Medium, Prot.High)
Prot.Low <- union(Prot1.Low, Prot2.Low)
Prot.Low <- setdiff(Prot.Low, Prot.Medium)
Prot.Low <- setdiff(Prot.Low, Prot.High)

df.High.Medium.Low <- data.frame(
  x = factor(rep(
    c("Group 1", "Group 2"), each = 3, length = 6
  )),
  NumofPro = rep(0, length = 6),
  Confidence = factor(rep(c(
    "High", "Medium", "Low"
  ), length = 6), levels = c("Low", "Medium", "High"))
)

for (i in 1:2) {
  df.High.Medium.Low[3 * (i - 1) + 1, "NumofPro"] <- NumOfHigh[i]
  df.High.Medium.Low[3 * (i - 1) + 2, "NumofPro"] <- NumOfMedium[i]
  df.High.Medium.Low[3 * (i - 1) + 3, "NumofPro"] <- NumOfLow[i]
}

p <- ggplot(df.High.Medium.Low, aes(x = x, y = NumofPro, fill = Confidence))
p +
  geom_col(
    aes(group = Confidence),
    colour = "white",
    position = "stack",
    width = 0.6
  ) +
  labs(x = "Group", y = "Number of proteins") +
  theme_classic() +
  theme(
    axis.title.x = element_text(size = 12),
    axis.title.y = element_text(size = 12),
    axis.text.x = element_text(size = 10),
    axis.text.y = element_text(size = 10),
    title = element_text(size = 10),
    legend.text = element_text(size = 8)
  ) +
  scale_fill_npg()

df.Total <- data.frame(
  x = factor(rep("Total", length = 1)),
  NumofPro = 8349,
  Confidence = factor("Total")
)

df.Total <- rbind(df.High.Medium.Low, df.Total)
df.Total$x <- factor(df.Total$x, levels = c("Total", "Group 1", "Group 2"))

p <- ggplot(df.Total, aes(x = x, y = NumofPro, fill = Confidence))
p +
  geom_col(
    aes(group = Confidence),
    colour = "white",
    position = "stack",
    width = 0.6
  ) +
  labs(x = NULL, y = "Number of proteins") +
  theme_classic() +
  theme(
    axis.title.x = element_text(size = 12),
    axis.title.y = element_text(size = 12),
    axis.text.x = element_text(size = 10),
    axis.text.y = element_text(size = 10),
    title = element_text(size = 10),
    legend.text = element_text(size = 8)
  ) +
  scale_fill_npg()

# Healthy sample-wise expression distribution (boxplots)---------
library(ggplot2)
library(ggsci)

load(file = "D:/Proteomics/Normal/NormalPrj/RData/Healthy_NAT_Tumor.noCorrected.High.Log2.center.20240616.RData")

Healthy.exp <- Healthy_NAT_Tumor.Log2.center[, 1:20]
Healthy.f <- filter_by_missingness(Healthy.exp, max_na = 10)
Healthy.exp.0.5NAomit <- Healthy.f$mat_omit_half

ESCC_Normal <- Healthy.exp.0.5NAomit

PCVal <- c()
sampleID <- c()
for (i in seq_len(ncol(ESCC_Normal))) {
  PCVal <- append(PCVal, ESCC_Normal[, i])
  sampleID <- append(sampleID, rep(colnames(ESCC_Normal)[i], nrow(ESCC_Normal)))
}

da <- data.frame(PCVal = PCVal,
                 sample = factor(sampleID, levels = colnames(ESCC_Normal)))
da <- na.omit(da)

p <- ggplot(da, aes(x = sample, y = PCVal))
p +
  geom_boxplot(
    alpha = 0.4,
    outlier.alpha = 0.4,
    colour = "#00A087FF"
  ) +
  labs(x = "Sample", y = "Normalized protein expression") +
  theme_classic()

# PCA and hierarchical clustering (Healthy / NAT / Tumor)-----------

commonProts <- intersect(rownames(Tumor.exp.NAomit), rownames(Healthy.exp.NAomit))

myData1 <- data.frame(Healthy.exp[commonProts, ], NAT.exp[commonProts, ], Tumor.exp[commonProts, ], check.names = FALSE)

pr <- prcomp(t(myData1),
             retx = TRUE,
             center = TRUE,
             scale = FALSE)

class <- rep("Healthy", ncol(myData1))
class[21:144] <- "NAT"
class[145:268] <- "Tumor"
class <- factor(class, levels = c("Healthy", "NAT", "Tumor"))

Batch <- rep("Group 1", 268)
Batch[11:20] <- "Group 2"
Batch[21:268] <- "NAT / Tumor"
Group <- factor(Batch, unique(Batch))

library(ggbiplot)
library(ggsci)

ggbiplot(
  pr,
  choices = 1:2,
  obs.scale = 1,
  groups = class,
  ellipse = TRUE,
  ellipse.prob = 0.9,
  ellipse.fill = FALSE,
  circle = FALSE,
  var.axes = FALSE,
  alpha = 0
) +
  geom_point(aes(shape = Group, colour = class)) +
  scale_color_manual(values = pal_npg("nrc", alpha = 1)(9)[c(3, 4, 1)]) +
  scale_shape_manual(values = c(0, 17, 16)) +
  guides(
    colour = guide_legend(title = "Class", order = 1),
    shape = guide_legend(title = "Group", order = 2)
  ) +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_blank(),
    axis.line = element_line(colour = "black"),
    legend.key = element_blank(),
    panel.border = element_rect(fill = NA, colour = "black")
  )

library(pheatmap)

annotation_col <- data.frame(Class = class)
rownames(annotation_col) <- colnames(myData1)

ann_colors <- list(Class = c(
  Healthy = "#00A087FF",
  NAT = "#3C5488FF",
  Tumor = "#E64B35FF"
))

library(RColorBrewer)

bk <- c(seq(min(myData1), -0.01, by = 0.01), seq(0, max(myData1), by = 0.01))
mycolor <- c(
  colorRampPalette(colors = "#4575B4")(length(which(bk < -1.5))),
  colorRampPalette(colors = c(
    "#4575B4", "#91BFDB", "#E0F3F8", "#FFFFBF"
  ))(length(which(bk >= -1.5 & bk < 0))),
  colorRampPalette(colors = c(
    "#FFFFBF", "#FEE090", "#FC8D59", "#D73027"
  ))(length(which(bk >= 0 & bk < 1.5))),
  colorRampPalette(colors = c("#D73027"))(length(which(bk >= 1.5)))
)

ph <- pheatmap(
  myData1,
  annotation_col = annotation_col,
  annotation_row = NA,
  annotation_colors = ann_colors,
  scale = "row",
  annotation_names_row = FALSE,
  annotation_names_col = FALSE,
  show_rownames = FALSE,
  color = mycolor,
  clustering_distance_cols = "euclidean",
  clustering_distance_rows = "euclidean",
  fontsize = 8,
  fontsize_row = 2,
  fontsize_col = 2
)

d.cor <- cor(myData1)
mycolor <- colorRampPalette(rev(brewer.pal(n = 11, name = "RdBu")))(100)

pheatmap(
  d.cor,
  annotation_col = annotation_col,
  annotation_row = annotation_col,
  annotation_colors = ann_colors,
  scale = "none",
  annotation_names_row = FALSE,
  annotation_names_col = FALSE,
  show_rownames = FALSE,
  show_colnames = FALSE,
  color = mycolor,
  clustering_distance_cols = "euclidean",
  clustering_distance_rows = "euclidean",
  fontsize = 8,
  fontsize_row = 2,
  fontsize_col = 2
)

# *********** Housekeeping gene-based QC (HK reference genes; PCA by batch/group) ******** -------

HK_DIR <- "D:/Proteomics/Normal/Housekeeping genes"

HK.Mucosa <- read.csv(
  file = file.path(HK_DIR, "Esophagus Mucosa reference genes.csv"),
  stringsAsFactors = FALSE,
  header = TRUE
)
rownames(HK.Mucosa) <- HK.Mucosa$Ensembl.ID

HK.Muscularis <- read.csv(
  file = file.path(HK_DIR, "Esophagus Muscularis reference genes.csv"),
  stringsAsFactors = FALSE,
  header = TRUE
)
rownames(HK.Muscularis) <- HK.Muscularis$Ensembl.ID

HK.Junction <- read.csv(
  file = file.path(HK_DIR, "Esophagus Gastroesophageal Junction.csv"),
  stringsAsFactors = FALSE,
  header = TRUE
)
rownames(HK.Junction) <- HK.Junction$Ensembl.ID

HK.common <- Reduce(
  intersect,
  list(
    HK.Mucosa$Ensembl.ID,
    HK.Muscularis$Ensembl.ID,
    HK.Junction$Ensembl.ID
  )
)
HK.commonGenes <- unique(HK.Mucosa[HK.common, "Gene.Symbol"])

load(file = "D:/Proteomics/ESCC137/RData/Protein_Gene.RData")

library(ggplot2)

load(file = "D:/Proteomics/RData/ESCC_TMT_nolog2_noNorm.RData")
ESCC_TMT <- ESCC_TMT[, c(-43, -44)]

load(file = "D:/Proteomics/Normal/Data/ESCC_Normal_High_noLog2_noNorm.RData")
# ESCC_Normal_High_noLog2_noNorm.mat

commonProts.raw <- intersect(rownames(ESCC_Normal_High_noLog2_noNorm.mat),
                             rownames(ESCC_TMT))

Healthy.raw <- ESCC_Normal_High_noLog2_noNorm.mat[commonProts.raw, , drop = FALSE]
NAT_Tumor.raw <- ESCC_TMT[commonProts.raw, , drop = FALSE]

rownames(Healthy.raw) <- Protein_Gene[commonProts.raw, "Gene"]
rownames(NAT_Tumor.raw) <- Protein_Gene[commonProts.raw, "Gene"]

Healthy.raw <- log2(Healthy.raw)
NAT_Tumor.raw <- log2(NAT_Tumor.raw)

dat_ratio <- cbind(Healthy.raw, NAT_Tumor.raw)

Batch <- rep("1", length = 250)
Batch[11:20] <- "2"
Batch[21:30] <- "3"
Batch[31:40] <- "4"
Batch[41:50] <- "5"
Batch[51:60] <- "6"
Batch[61:70] <- "7"
Batch[71:80] <- "8"
Batch[81:90] <- "9"
Batch[91:100] <- "10"
Batch[101:110] <- "11"
Batch[111:120] <- "12"
Batch[121:130] <- "13"
Batch[131:140] <- "14"
Batch[141:150] <- "15"
Batch[151:160] <- "16"
Batch[161:170] <- "17"
Batch[171:180] <- "18"
Batch[181:190] <- "19"
Batch[191:200] <- "20"
Batch[201:210] <- "21"
Batch[211:220] <- "22"
Batch[221:230] <- "23"
Batch[231:240] <- "24"
Batch[241:250] <- "25"

Batch <- Batch[c(-43, -44)]
batch_id <- paste0("B", Batch)

Healthy1 <- rep("Healthy1", 10)
Healthy2 <- rep("Healthy2", 10)
batch_id <- factor(c(Healthy1, Healthy2, batch_id))

group_id <- c(rep("Healthy", ncol(Healthy.raw)), ifelse(grepl("N$", colnames(NAT_Tumor.raw)), "NAT", "Tumor"))
group_id <- factor(group_id, levels = c("Healthy", "NAT", "Tumor"))

table(group_id)

hk <- intersect(HK.commonGenes, rownames(dat_ratio))
dat_hk_log <- dat_ratio[hk[1:40], , drop = FALSE]

row_med <- apply(dat_hk_log, 1, median, na.rm = TRUE)
for (i in seq_len(nrow(dat_hk_log))) {
  idx <- is.na(dat_hk_log[i, ])
  if (any(idx))
    dat_hk_log[i, idx] <- row_med[i]
}

x <- t(dat_hk_log)
pc <- prcomp(x, center = TRUE, scale. = FALSE)

batch_levels <- c(paste0("B", 1:25), "Healthy1", "Healthy2")

df_pca <- data.frame(
  PC1 = pc$x[, 1],
  PC2 = pc$x[, 2],
  Group = group_id,
  Batch = factor(batch_id, levels = batch_levels)
)

library(RColorBrewer)

batch_levels <- levels(df_pca$Batch)
other_batches <- setdiff(batch_levels, c("Healthy1", "Healthy2"))
other_colors <- colorRampPalette(brewer.pal(8, "Set2"))(length(other_batches))

batch_colors <- c(
  Healthy1 = "#4FFFD5FF",
  Healthy2 = "#4DBBD5FF",
  setNames(other_colors, other_batches)
)

ggplot(df_pca, aes(PC1, PC2, shape = Group, color = Batch)) +
  geom_point(size = 2, alpha = 0.85) +
  scale_color_manual(values = batch_colors) +
  theme_bw(base_size = 11) +
  labs(title = "PCA using HK.commonGenes (log2 ratio)")


# Prepare input matrices for GSEA / ssGSEA (Healthy, NAT, Tumor) ---------

fill_row_median <- function(mat) {
  keep <- apply(mat, 1, function(x)
    ! all(is.na(x)))
  mat <- mat[keep, , drop = FALSE]
  
  row_med <- apply(mat, 1, median, na.rm = TRUE)
  for (i in seq_len(nrow(mat))) {
    idx <- is.na(mat[i, ])
    if (any(idx))
      mat[i, idx] <- row_med[i]
  }
  mat
}

aggregate_to_gene <- function(prot_mat, protein_gene_map) {
  genes <- protein_gene_map[rownames(prot_mat), "Gene"]
  genes <- na.omit(unique(genes))
  
  gene_mat <- matrix(NA, nrow = length(genes), ncol = ncol(prot_mat))
  rownames(gene_mat) <- genes
  colnames(gene_mat) <- colnames(prot_mat)
  
  for (i in seq_len(nrow(gene_mat))) {
    prots <- protein_gene_map[protein_gene_map[, "Gene"] == rownames(gene_mat)[i], "Protein"]
    prots <- intersect(prots, rownames(prot_mat))
    
    if (length(prots) == 1) {
      gene_mat[i, ] <- prot_mat[prots, ]
    } else if (length(prots) > 1) {
      gene_mat[i, ] <- log2(colSums(2^prot_mat[prots, , drop = FALSE]))
    } else {
      message(i, ": No proteins mapped to gene ", rownames(gene_mat)[i])
    }
  }
  
  gene_mat
}

Healthy.exp <- Healthy_NAT_Tumor.Log2.center[, 1:20]
NAT.exp     <- Healthy_NAT_Tumor.Log2.center[, 21:144]
Tumor.exp   <- Healthy_NAT_Tumor.Log2.center[, 145:268]

Healthy.exp <- fill_row_median(Healthy.exp)
NAT.exp     <- fill_row_median(NAT.exp)
Tumor.exp   <- fill_row_median(Tumor.exp)

## Healthy vs NAT (GSEA input) ----------

commonProts.Healthy_NAT <- intersect(rownames(Healthy.exp), rownames(NAT.exp))
Healthy_NAT.GSEA.Prot <- cbind(Healthy.exp[commonProts.Healthy_NAT, , drop = FALSE], NAT.exp[commonProts.Healthy_NAT, , drop = FALSE])

Healthy_NAT.GSEA.Gene <- aggregate_to_gene(Healthy_NAT.GSEA.Prot, Protein_Gene)

Healthy_NAT.GSEA <- data.frame(
  Description = rownames(Healthy_NAT.GSEA.Gene),
  Healthy_NAT.GSEA.Gene,
  check.names = FALSE
)

# write.table(
#   Healthy_NAT.GSEA, quote = FALSE, sep = "\t",
#   file = "D:/Proteomics/Normal/GSEA/Healthy_NAT.GSEA.20231020.txt"
# )

## NAT vs Tumor (GSEA input) --------

commonProts.NAT_Tumor <- intersect(rownames(NAT.exp), rownames(Tumor.exp))
NAT_Tumor.GSEA.Prot <- cbind(NAT.exp[commonProts.NAT_Tumor, , drop = FALSE], Tumor.exp[commonProts.NAT_Tumor, , drop = FALSE])

NAT_Tumor.GSEA.Gene <- aggregate_to_gene(NAT_Tumor.GSEA.Prot, Protein_Gene)

NAT_Tumor.GSEA <- data.frame(
  Description = rownames(NAT_Tumor.GSEA.Gene),
  NAT_Tumor.GSEA.Gene,
  check.names = FALSE
)

# write.table(
#   NAT_Tumor.GSEA, quote = FALSE, sep = "\t",
#   file = "D:/Proteomics/Normal/GSEA/NAT_Tumor.GSEA.20231020.txt"
# )

## Healthy + NAT + Tumor (ssGSEA / GSVA input; protein-level matrix) --------

commonProts.Healthy_NAT_Tumor <- Reduce(intersect, list(
  rownames(Healthy.exp),
  rownames(NAT.exp),
  rownames(Tumor.exp)
))

Healthy_NAT_Tumor.GSVA.Prot <- cbind(Healthy.exp[commonProts.Healthy_NAT_Tumor, , drop = FALSE], NAT.exp[commonProts.Healthy_NAT_Tumor, , drop = FALSE], Tumor.exp[commonProts.Healthy_NAT_Tumor, , drop = FALSE])

# save(
#   Healthy_NAT_Tumor.GSVA.Prot,
#   file = "D:/Proteomics/Normal/NormalPrj/RData/Healthy_NAT_Tumor.GSVA.Prot.20231027.RData"
# )
# write.csv(
#   Healthy_NAT_Tumor.GSVA.Prot,
#   file = "D:/Proteomics/Normal/NormalPrj/Data/Healthy_NAT_Tumor.GSVA.Prot.20231027.csv"
# )


# Prepare input matrices for ProteoMixture / GSVA (missingness filtering, gene mapping) -------

load(file = "D:/Proteomics/Normal/NormalPrj/RData/Healthy_NAT_Tumor.noCorrected.High.Log2.center.20240616.RData")

filter_half_missing_and_fill <- function(mat) {
  max_na <- floor(ncol(mat) / 2)
  keep <- apply(mat, 1, function(x)
    sum(is.na(x)) <= max_na)
  mat <- mat[keep, , drop = FALSE]
  
  row_med <- apply(mat, 1, median, na.rm = TRUE)
  for (i in seq_len(nrow(mat))) {
    idx <- is.na(mat[i, ])
    if (any(idx))
      mat[i, idx] <- row_med[i]
  }
  mat
}

aggregate_to_gene_median <- function(prot_mat, protein_gene_map) {
  genes <- protein_gene_map[rownames(prot_mat), "Gene"]
  genes <- na.omit(unique(genes))
  
  gene_mat <- matrix(NA, nrow = length(genes), ncol = ncol(prot_mat))
  rownames(gene_mat) <- genes
  colnames(gene_mat) <- colnames(prot_mat)
  
  for (i in seq_len(nrow(gene_mat))) {
    prots <- protein_gene_map[protein_gene_map$Gene == rownames(gene_mat)[i], "Protein"]
    prots <- intersect(prots, rownames(prot_mat))
    
    if (length(prots) == 1) {
      gene_mat[i, ] <- prot_mat[prots, ]
    } else if (length(prots) > 1) {
      gene_mat[i, ] <- apply(prot_mat[prots, , drop = FALSE], 2, median, na.rm = TRUE)
    } else {
      message(i, ": No proteins mapped to gene ", rownames(gene_mat)[i])
    }
  }
  
  gene_mat
}

Healthy.exp <- Healthy_NAT_Tumor.Log2.center[, 1:20]
NAT.exp     <- Healthy_NAT_Tumor.Log2.center[, 21:144]
Tumor.exp   <- Healthy_NAT_Tumor.Log2.center[, 145:268]

Healthy.exp <- filter_half_missing_and_fill(Healthy.exp)
NAT.exp     <- filter_half_missing_and_fill(NAT.exp)
Tumor.exp   <- filter_half_missing_and_fill(Tumor.exp)

## Healthy vs NAT (protein-level matrix)
commonProts.Healthy_NAT <- intersect(rownames(Healthy.exp), rownames(NAT.exp))
Healthy_NAT.GSEA.Prot <- cbind(Healthy.exp[commonProts.Healthy_NAT, , drop = FALSE], NAT.exp[commonProts.Healthy_NAT, , drop = FALSE])

# NAT vs Tumor (ProteoMixture input)
commonProts.NAT_Tumor <- intersect(rownames(NAT.exp), rownames(Tumor.exp))

NAT_Tumor.ProteoMixture <- cbind(NAT.exp[commonProts.NAT_Tumor, , drop = FALSE], Tumor.exp[commonProts.NAT_Tumor, , drop = FALSE])

# write.csv(
#   NAT_Tumor.ProteoMixture,
#   file = "D:/Proteomics/Normal/NormalPrj/Data/NAT_Tumor.ProteoMixture.20231104.csv"
# )

NAT_Tumor.ProteoMixture.1_62 <- cbind(NAT.exp[commonProts.NAT_Tumor, 1:62, drop = FALSE], Tumor.exp[commonProts.NAT_Tumor, 1:62, drop = FALSE])

# write.csv(
#   NAT_Tumor.ProteoMixture.1_62,
#   file = "D:/Proteomics/Normal/NormalPrj/Data/NAT_Tumor.ProteoMixture.1_62.20231104.csv"
# )

# Healthy + NAT + Tumor (protein-level matrix for GSVA/ssGSEA)
commonProts.Healthy_NAT_Tumor <- Reduce(intersect, list(
  rownames(Healthy.exp),
  rownames(NAT.exp),
  rownames(Tumor.exp)
))

Healthy_NAT_Tumor.GSVA.Prot <- cbind(Healthy.exp[commonProts.Healthy_NAT_Tumor, , drop = FALSE], NAT.exp[commonProts.Healthy_NAT_Tumor, , drop = FALSE], Tumor.exp[commonProts.Healthy_NAT_Tumor, , drop = FALSE])

# save(
#   Healthy_NAT_Tumor.GSVA.Prot,
#   file = "D:/Proteomics/Normal/NormalPrj/RData/Healthy_NAT_Tumor.GSVA.Prot.20231027.RData"
# )
# write.csv(
#   Healthy_NAT_Tumor.GSVA.Prot,
#   file = "D:/Proteomics/Normal/NormalPrj/Data/Healthy_NAT_Tumor.GSVA.Prot.20231027.csv"
# )

# Map protein IDs to gene symbols for GSVA/ssGSEA (gene-level matrix)
Genes <- Protein_Gene[rownames(Healthy_NAT_Tumor.GSVA.Prot), "Gene"]
Genes <- unique(Genes[!is.na(Genes)])

Healthy_NAT_Tumor.GSVA.GeneSymbol <- aggregate_to_gene_median(Healthy_NAT_Tumor.GSVA.Prot, Protein_Gene)

# save(
#   Healthy_NAT_Tumor.GSVA.GeneSymbol,
#   file = "D:/Proteomics/Normal/NormalPrj/RData/Healthy_NAT_Tumor.GSVA.GeneSymbol.20231027.RData"
# )

load(file = "D:/Proteomics/Normal/NormalPrj/RData/Healthy_NAT_Tumor.GSVA.GeneSymbol.20231027.RData")


# ******* Differential expression analysis (Wilcoxon tests, BH-FDR, volcano, overlap, enrichment) ***-------

load(file = "D:/Proteomics/Normal/NormalPrj/RData/Healthy_NAT_Tumor.noCorrected.High.Log2.center.20240616.RData")

## Utilities ---------

compute_fc <- function(x_log2, y_log2) {
  mean(2^x_log2) / mean(2^y_log2)
}

abs_fc <- function(fc) {
  ifelse(fc >= 1, fc, 1 / fc)
}

bh_adjust_with_na <- function(p_vec) {
  p_notna <- p_vec[!is.na(p_vec)]
  p_adj <- p.adjust(p_notna, method = "BH", n = length(p_notna))
  
  out <- rep(NA_real_, length(p_vec))
  names(out) <- names(p_vec)
  out[names(p_adj)] <- p_adj
  out
}

wilcox_unpaired <- function(mat, idx_a, idx_b, min_a, min_b) {
  res <- matrix(NA, nrow = nrow(mat), ncol = 4)
  rownames(res) <- rownames(mat)
  colnames(res) <- c("stat", "p", "f", "fabs")
  
  for (i in seq_len(nrow(mat))) {
    a <- na.omit(mat[i, idx_a])
    b <- na.omit(mat[i, idx_b])
    
    if (length(a) >= min_a && length(b) >= min_b) {
      wt <- wilcox.test(x = a,
                        y = b,
                        paired = FALSE)
      fc <- compute_fc(a, b)
      
      res[i, "stat"] <- wt$statistic
      res[i, "p"] <- wt$p.value
      res[i, "f"] <- fc
      res[i, "fabs"] <- abs_fc(fc)
    }
  }
  
  p_adj <- bh_adjust_with_na(setNames(res[, "p"], rownames(res)))
  cbind(res, p.adj = p_adj)
}

wilcox_paired_by_id <- function(mat, idx_tumor, idx_nontumor, min_pairs) {
  res <- matrix(NA, nrow = nrow(mat), ncol = 4)
  rownames(res) <- rownames(mat)
  colnames(res) <- c("stat", "p", "f", "fabs")
  
  for (i in seq_len(nrow(mat))) {
    tumor <- na.omit(mat[i, idx_tumor])
    nt <- na.omit(mat[i, idx_nontumor])
    
    tumor_id <- sapply(names(tumor), function(x)
      strsplit(x, "_")[[1]][1])
    nt_id <- sapply(names(nt), function(x)
      strsplit(x, "_")[[1]][1])
    
    common_id <- intersect(tumor_id, nt_id)
    if (length(common_id) >= min_pairs) {
      idx_t <- sapply(common_id, function(x)
        grep(x, tumor_id))
      idx_n <- sapply(common_id, function(x)
        grep(x, nt_id))
      
      wt <- wilcox.test(x = tumor[idx_t],
                        y = nt[idx_n],
                        paired = TRUE)
      fc <- compute_fc(tumor, nt)
      
      res[i, "stat"] <- wt$statistic
      res[i, "p"] <- wt$p.value
      res[i, "f"] <- fc
      res[i, "fabs"] <- abs_fc(fc)
    }
  }
  
  p_adj <- bh_adjust_with_na(setNames(res[, "p"], rownames(res)))
  cbind(res, p.adj = p_adj)
}

volcano_class <- function(df,
                          f_col = "f",
                          padj_col = "p.adj",
                          alpha = 0.01,
                          fc_down = 2 / 3,
                          fc_up_moderate = 1.5) {
  sig <- rep("none", nrow(df))
  is_sig <- df[[padj_col]] < alpha
  
  sig[is_sig & df[[f_col]] < fc_down] <- "sig_down"
  sig[is_sig &
        df[[f_col]] >= fc_down & df[[f_col]] < 1] <- "moderate_down"
  sig[is_sig &
        df[[f_col]] >= 1 & df[[f_col]] < fc_up_moderate] <- "moderate_up"
  sig[is_sig & df[[f_col]] >= fc_up_moderate] <- "sig_up"
  
  sig
}

plot_volcano <- function(df,
                         title,
                         f_col = "f",
                         padj_col = "p.adj") {
  df <- na.omit(df)
  df$significant <- volcano_class(df, f_col = f_col, padj_col = padj_col)
  
  library(ggplot2)
  
  ggplot(df, aes(log2(.data[[f_col]]), -log10(.data[[padj_col]]))) +
    geom_point(aes(color = significant),
               size = 0.8,
               show.legend = FALSE) +
    geom_hline(yintercept = 2,
               linetype = 4,
               color = "#BDBDBD") +
    geom_vline(
      xintercept = c(log2(2 / 3), log2(1.5)),
      linetype = 4,
      color = "#BDBDBD"
    ) +
    labs(title = title,
         x = expression(log[2](FC)),
         y = expression(-log[10](FDR))) +
    scale_color_manual(values = c("#4DBBD5", "#F39B7F", "#D3D3D3", "#00A087", "#E64B35")) +
    theme_classic()
}

sig_ids <- function(res_mat,
                    fabs_cut = 1.5,
                    fdr_cut = 0.01) {
  rownames(res_mat)[which(res_mat[, "fabs"] > fabs_cut &
                            res_mat[, "p.adj"] < fdr_cut)]
}

## Differential tests --------
# Column layout (as used in your pipeline):
#   Healthy: 1:20
#   NAT:     21:144
#   Tumor:   145:268

NonTumor_Healthy <- wilcox_unpaired(
  mat = Healthy_NAT_Tumor.Log2.center,
  idx_a = 21:144,
  # NAT
  idx_b = 1:20,
  # Healthy
  min_a = 62,
  min_b = 10
)

Tumor_NAT <- wilcox_paired_by_id(
  mat = Healthy_NAT_Tumor.Log2.center,
  idx_tumor = 145:268,
  idx_nontumor = 21:144,
  min_pairs = 62
)

Tumor_Healthy <- wilcox_unpaired(
  mat = Healthy_NAT_Tumor.Log2.center,
  idx_a = 145:268,
  # Tumor
  idx_b = 1:20,
  # Healthy
  min_a = 62,
  min_b = 10
)

sig.Tumor_NAT <- sig_ids(Tumor_NAT, fabs_cut = 1.5, fdr_cut = 0.01)

# save(NonTumor_Healthy, Tumor_NAT, Tumor_Healthy,
#      file = "D:/Proteomics/Normal/NormalPrj/RData/Diff.H_NAT_T.noRUV2.High.20240614.RData")

load(file = "D:/Proteomics/Normal/NormalPrj/RData/Diff.H_NAT_T.noRUV2.High.20240614.RData")

## Volcano plots --------

plot_volcano(as.data.frame(NonTumor_Healthy), title = "NAT vs Healthy")
plot_volcano(as.data.frame(Tumor_NAT), title = "Tumor vs NAT")
plot_volcano(as.data.frame(Tumor_Healthy), title = "Tumor vs Healthy")

NAT.sig <- NonTumor_Healthy[which(NonTumor_Healthy[, "fabs"] > 1.5 &
                                    NonTumor_Healthy[, "p.adj"] < 0.01), ]
Tumor.sig <- Tumor_Healthy[which(Tumor_Healthy[, "fabs"] > 1.5 &
                                   Tumor_Healthy[, "p.adj"] < 0.01), ]

## Overlap among three comparisons (Venn / Euler) ------

library(eulerr)

sig.Tumor_Healthy <- sig_ids(Tumor_Healthy, fabs_cut = 1.5, fdr_cut = 0.01)
sig.Tumor_NAT <- sig_ids(Tumor_NAT, fabs_cut = 1.5, fdr_cut = 0.01)
sig.NAT_Healthy <- sig_ids(NonTumor_Healthy, fabs_cut = 1.5, fdr_cut = 0.01)

sig.Tumor_NAT <- setdiff(sig.Tumor_NAT, "A0A0U1RRE5")

A <- sig.Tumor_Healthy
B <- sig.NAT_Healthy
C <- sig.Tumor_NAT

A_B <- intersect(A, B)
A_C <- intersect(A, C)
B_C <- intersect(B, C)
A_B_C <- intersect(A_B, C)

fit1 <- euler(
  c(
    "A"     = length(setdiff(A, unique(union(
      A_B, A_C
    )))),
    "B"     = length(setdiff(B, unique(union(
      A_B, B_C
    )))),
    "C"     = length(setdiff(C, unique(union(
      A_C, B_C
    )))),
    "A&B"   = length(setdiff(A_B, A_B_C)),
    "A&C"   = length(setdiff(A_C, A_B_C)),
    "B&C"   = length(setdiff(B_C, A_B_C)),
    "A&B&C" = length(A_B_C)
  )
)
plot(
  fit1,
  fills = list(
    fill = c("#FF7F0E", "#00A087", "#9467BD"),
    alpha = 0.5
  ),
  legend = list(labels = c(
    "Tumor vs Healthy", "NAT vs Healthy", "Tumor vs NAT"
  )),
  quantities = list(type = "counts")
)

## Pathway enrichment visualization (Metascape results) ------

library(readxl)
library(ggplot2)

numOfInput <- 1182

Type <- "GO"  # options: "HallMark", "KEGG", "GO"
enrichRes <- read_excel(path = "D:/Proteomics/Normal/Diff analysis 3/up.intersect/metascape_result.up.intersect.xlsx", sheet = Type)
enrichRes <- as.data.frame(enrichRes)

da <- data.frame(
  Description = factor(enrichRes$Description, levels = enrichRes$Description),
  qvalue = 10^enrichRes$`Log(q-value)`,
  logqvalue = -enrichRes$`Log(q-value)`,
  count = NA_real_,
  GeneRatio = NA_real_
)

for (i in seq_len(nrow(enrichRes))) {
  str_i <- enrichRes$InTerm_InList[i]
  sp <- strsplit(str_i, "/")[[1]]
  da$count[i] <- as.numeric(sp[1])
  da$GeneRatio[i] <- da$count[i] / numOfInput
}

ggplot(da, aes(logqvalue, Description)) +
  geom_point(aes(size = count), color = "red") +
  scale_size(range = c(4, 10)) +
  labs(size = "Count",
       x = "-log10FDR",
       y = NULL,
       title = NULL) +
  theme_bw()

## Proteins consistently up/down in both NAT and Tumor (vs Healthy)

up.Tumor_Healthy <- rownames(Tumor_Healthy)[which(Tumor_Healthy[, "f"] > 1.5 &
                                                    Tumor_Healthy[, "p.adj"] < 0.01)]
up.NAT_Healthy <- rownames(NonTumor_Healthy)[which(NonTumor_Healthy[, "f"] > 1.5 &
                                                     NonTumor_Healthy[, "p.adj"] < 0.01)]
up.intersect <- intersect(up.Tumor_Healthy, up.NAT_Healthy)

down.Tumor_Healthy <- rownames(Tumor_Healthy)[which(Tumor_Healthy[, "f"] < 1 /
                                                      1.5 & Tumor_Healthy[, "p.adj"] < 0.01)]
down.NAT_Healthy <- rownames(NonTumor_Healthy)[which(NonTumor_Healthy[, "f"] < 1 /
                                                       1.5 & NonTumor_Healthy[, "p.adj"] < 0.01)]
down.intersect <- intersect(down.Tumor_Healthy, down.NAT_Healthy)

# write.csv(up.intersect, file = "D:/Proteomics/Normal/Diff analysis 3/up.intersect.csv")
# write.csv(down.intersect, file = "D:/Proteomics/Normal/Diff analysis 3/down.intersect.csv")

## Quick extraction of significant proteins for downstream analyses

idx.sig <- which(NonTumor_Healthy[, "p.adj"] < 0.01 &
                   NonTumor_Healthy[, "fabs"] > 1.5)
diffProts.NAT_H <- rownames(NonTumor_Healthy)[idx.sig]

idx.sig.T_NAT <- which(Tumor_NAT[, "p.adj"] < 0.01 &
                         Tumor_NAT[, "fabs"] > 1.5)
diffProts.T_NAT <- rownames(Tumor_NAT)[idx.sig.T_NAT]

intersect(diffProts.NAT_H, diffProts.T_NAT)

# ***** Expression-pattern (mode) analysis across Healthy → NAT → Tumor *****-----
# Notes:
# - Modes are defined by differential status in (NAT vs Healthy) and (Tumor vs NAT).
# - Plot shows per-protein trajectories (grey lines) + group boxplots.

library(clusterProfiler)
library(ggplot2)
library(ggsci)

load(file = "D:/Proteomics/Normal/NormalPrj/RData/df.coxPH.20230908.RData")
load(file = "D:/Proteomics/Normal/NormalPrj/RData/Healthy_NAT_Tumor.noCorrected.High.Log2.center.20240616.RData")
load(file = "D:/Proteomics/Normal/NormalPrj/RData/Diff.H_NAT_T.noRUV2.High.20240614.RData")

# Define protein sets by differential status (FDR < 0.01, FC threshold 1.5)
FDR_CUT <- 0.01
FC_CUT  <- 1.5

is_up <- function(res_mat)
  ! is.na(res_mat[, "p.adj"]) &
  res_mat[, "p.adj"] < FDR_CUT & res_mat[, "f"] > FC_CUT
is_dn <- function(res_mat)
  ! is.na(res_mat[, "p.adj"]) &
  res_mat[, "p.adj"] < FDR_CUT & res_mat[, "f"] < 1 / FC_CUT
is_ns <- function(res_mat)
  is.na(res_mat[, "p.adj"]) | res_mat[, "p.adj"] >= FDR_CUT |
  (res_mat[, "f"] >= 1 / FC_CUT & res_mat[, "f"] <= FC_CUT)

# NAT vs Healthy (stored in object name: NonTumor_Healthy)
NonTumor.Up.Prots   <- rownames(NonTumor_Healthy)[is_up(NonTumor_Healthy)]
NonTumor.Down.Prots <- rownames(NonTumor_Healthy)[is_dn(NonTumor_Healthy)]
NonTumor.NS.Prots   <- rownames(NonTumor_Healthy)[is_ns(NonTumor_Healthy)]

# Tumor vs NAT (stored in object name: Tumor_NAT)
NAT.Up.Prots   <- rownames(Tumor_NAT)[is_up(Tumor_NAT)]
NAT.Down.Prots <- rownames(Tumor_NAT)[is_dn(Tumor_NAT)]
NAT.NS.Prots   <- rownames(Tumor_NAT)[is_ns(Tumor_NAT)]

# Expression matrices
Normal.exp   <- Healthy_NAT_Tumor.Log2.center[, 1:20]
NonTumor.exp <- Healthy_NAT_Tumor.Log2.center[, 21:144]
Tumor.exp    <- Healthy_NAT_Tumor.Log2.center[, 145:268]

# Plot helper (trajectory + boxplot)
plot_mode <- function(cur_prots,
                      title,
                      palette = pal_npg("nrc", alpha = 1)(9)[c(3, 4, 1)]) {
  if (length(cur_prots) == 0)
    stop("No proteins in this mode.")
  
  exp_vec <- c(
    rowMeans(2^Normal.exp[cur_prots, , drop = FALSE], na.rm = TRUE),
    rowMeans(2^NonTumor.exp[cur_prots, , drop = FALSE], na.rm = TRUE),
    rowMeans(2^Tumor.exp[cur_prots, , drop = FALSE], na.rm = TRUE)
  )
  
  df <- data.frame(
    Exp = exp_vec,
    Class = rep(c("Healthy", "NAT", "Tumor"), each = length(cur_prots)),
    Prots = rep(cur_prots, times = 3)
  )
  
  ggplot(df, aes(x = Class, y = log2(Exp))) +
    geom_line(aes(group = Prots), color = "grey") +
    geom_point(aes(color = Class), size = 1.5, show.legend = FALSE) +
    geom_boxplot(
      aes(color = Class),
      fill = NA,
      width = 0.6,
      show.legend = FALSE
    ) +
    scale_color_manual(values = palette) +
    labs(title = title,
         x = NULL,
         y = expression(log[2]("Normalized expression values"))) +
    theme_classic() +
    theme(
      axis.title.x = element_text(size = 7),
      axis.title.y = element_text(size = 7),
      axis.text.x  = element_text(size = 6),
      axis.text.y  = element_text(size = 6),
      title        = element_text(size = 7),
      legend.text  = element_text(size = 7)
    )
}

cox_sig_ratio <- function(cur_prots) {
  if (!all(cur_prots %in% rownames(df.coxPH)))
    return(NA_real_)
  mean(df.coxPH[cur_prots, "cox.P"] < 0.05, na.rm = TRUE)
}

# Mode definitions (based on NAT vs Healthy AND Tumor vs NAT)

Prots.SD <- intersect(NonTumor.NS.Prots, NAT.Down.Prots)
Prots.SU <- intersect(NonTumor.NS.Prots, NAT.Up.Prots)
Prots.UU <- intersect(NonTumor.Up.Prots, NAT.Up.Prots)
Prots.DD <- intersect(NonTumor.Down.Prots, NAT.Down.Prots)
Prots.DU <- intersect(NonTumor.Down.Prots, NAT.Up.Prots)
Prots.DS <- intersect(NonTumor.Down.Prots, NAT.NS.Prots)
Prots.UD <- intersect(NonTumor.Up.Prots, NAT.Down.Prots)
Prots.US <- intersect(NonTumor.Up.Prots, NAT.NS.Prots)
Prots.SS <- intersect(NonTumor.NS.Prots, NAT.NS.Prots)

# Plots (titles include n)
plot_mode(Prots.SD, sprintf("Mode I: SD (n = %d)", length(Prots.SD)))
cox_sig_ratio(Prots.SD)

plot_mode(Prots.SU, sprintf("Mode II: SU (n = %d)", length(Prots.SU)))
cox_sig_ratio(Prots.SU)

plot_mode(Prots.UU, sprintf("Mode III: UU (n = %d)", length(Prots.UU)))
cox_sig_ratio(Prots.UU)

plot_mode(Prots.DD, sprintf("Mode IV: DD (n = %d)", length(Prots.DD)))
cox_sig_ratio(Prots.DD)

plot_mode(Prots.DU, sprintf("Mode V: DU (n = %d)", length(Prots.DU)))
cox_sig_ratio(Prots.DU)

plot_mode(Prots.DS, sprintf("Mode VI: DS (n = %d)", length(Prots.DS)))
cox_sig_ratio(Prots.DS)

plot_mode(Prots.UD, sprintf("Mode VII: UD (n = %d)", length(Prots.UD)))
cox_sig_ratio(Prots.UD)

plot_mode(Prots.US, sprintf("Mode VIII: US (n = %d)", length(Prots.US)))
cox_sig_ratio(Prots.US)

# Optional: SS (not in the original “eight modes”, but kept for completeness)
plot_mode(Prots.SS, sprintf("Mode IX: SS (n = %d)", length(Prots.SS)))
cox_sig_ratio(Prots.SS)

# save(Prots.SD, Prots.SU, Prots.UU, Prots.DD, Prots.DU, Prots.DS, Prots.UD, Prots.US,
#      file = "D:/Proteomics/Normal/NormalPrj/RData/Prots.8modes.20240822.RData")
load(file = "D:/Proteomics/Normal/NormalPrj/RData/Prots.8modes.20240822.RData")


# ***** pattern modes, enrichment (GO/KEGG/Hallmark), radar plots *****-------

## 0) Libraries ------
suppressPackageStartupMessages({
  library(ggplot2)
  library(pheatmap)
  library(ggsci)
  library(eulerr)
  library(VennDiagram)
  library(RColorBrewer)
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(dplyr)
  library(msigdbr)
  library(fmsb)
  # library(ggbiplot) # if needed
})

## 1) Global paths (edit here) --------
PATH_RDATA_EXPR <- "D:/Proteomics/Normal/NormalPrj/RData/Healthy_NAT_Tumor.noCorrected.High.Log2.center.20240616.RData"
PATH_RDATA_DIFF <- "D:/Proteomics/Normal/NormalPrj/RData/Diff.H_NAT_T.noRUV2.High.20240614.RData"
PATH_RDATA_P2G  <- "D:/Proteomics/Normal/NormalPrj/RData/Protein_Gene.20230914.RData"
PATH_RDATA_COX  <- "D:/Proteomics/Normal/NormalPrj/RData/df.coxPH.20230908.RData"
PATH_RDATA_8M   <- "D:/Proteomics/Normal/NormalPrj/RData/Prots.8modes.20240822.RData"

## 2) Helper functions ---------
# 2.1 Remove rows with too many NAs (threshold = max allowed NAs)
drop_rows_by_na_count <- function(mat, max_na) {
  na_count <- rowSums(is.na(mat))
  mat[na_count <= max_na, , drop = FALSE]
}

# 2.2 Remove rows where ALL values are NA
drop_all_na_rows <- function(mat) {
  mat[rowSums(!is.na(mat)) > 0, , drop = FALSE]
}

# 2.3 Impute NAs by row median (in-place)
impute_na_by_row_median <- function(mat) {
  med <- apply(mat, 1, median, na.rm = TRUE)
  for (i in seq_len(nrow(mat))) {
    idx <- is.na(mat[i, ])
    if (any(idx))
      mat[i, idx] <- med[i]
  }
  mat
}

# 2.4 Build gene-level matrix from protein-level matrix using Protein_Gene mapping
#     If multiple proteins map to the same gene, summarize by:
#       - "sum_in_linear" (your GSEA approach): log2(sum(2^x))
#       - "median" (your GSVA approach)
prot_to_gene_matrix <- function(prot_mat,
                                Protein_Gene,
                                method = c("sum_in_linear", "median")) {
  method <- match.arg(method)
  prots <- rownames(prot_mat)
  genes <- Protein_Gene[prots, "Gene"]
  keep <- !is.na(genes)
  prot_mat <- prot_mat[keep, , drop = FALSE]
  genes <- genes[keep]
  uniq_genes <- unique(genes)
  
  out <- matrix(NA_real_,
                nrow = length(uniq_genes),
                ncol = ncol(prot_mat))
  rownames(out) <- uniq_genes
  colnames(out) <- colnames(prot_mat)
  
  for (g in uniq_genes) {
    p <- prots[keep][genes == g]
    p <- intersect(p, rownames(prot_mat))
    if (length(p) == 1) {
      out[g, ] <- prot_mat[p, ]
    } else if (length(p) > 1) {
      if (method == "sum_in_linear") {
        out[g, ] <- log2(colSums(2^prot_mat[p, , drop = FALSE]))
      } else {
        out[g, ] <- apply(prot_mat[p, , drop = FALSE], 2, median, na.rm = TRUE)
      }
    }
  }
  out
}

# 2.5 Wilcoxon DE test wrapper
#     - paired = TRUE for Tumor vs NAT (matched pairs)
#     - unpaired for other comparisons
wilcox_de <- function(expr_mat,
                      idx_case,
                      idx_ctrl,
                      paired = FALSE,
                      min_case = 1,
                      min_ctrl = 1) {
  res <- matrix(NA_real_, nrow = nrow(expr_mat), ncol = 4)
  rownames(res) <- rownames(expr_mat)
  colnames(res) <- c("stat", "p", "f", "fabs")
  
  for (i in seq_len(nrow(expr_mat))) {
    x <- na.omit(expr_mat[i, idx_case])
    y <- na.omit(expr_mat[i, idx_ctrl])
    
    if (length(x) >= min_case && length(y) >= min_ctrl) {
      wt <- wilcox.test(x = x,
                        y = y,
                        paired = paired)
      res[i, "stat"] <- as.numeric(wt$statistic)
      res[i, "p"] <- wt$p.value
      
      f <- mean(2^x) / mean(2^y)
      res[i, "f"] <- f
      res[i, "fabs"] <- ifelse(f >= 1, f, 1 / f)
    }
  }
  
  # BH adjust only on non-NA p-values (same as your logic)
  p_not_na <- res[!is.na(res[, "p"]), "p"]
  padj <- p.adjust(p_not_na, method = "BH", n = length(p_not_na))
  padj_all <- rep(NA_real_, nrow(res))
  names(padj_all) <- rownames(res)
  padj_all[names(padj)] <- padj
  
  cbind(res, p.adj = padj_all)
}

# 2.6 Volcano plot helper (same cutoffs you used)
plot_volcano <- function(de_df,
                         title = "",
                         fdr_cut = 0.01,
                         fc_up = 1.5,
                         fc_down = 2 / 3) {
  de_df <- as.data.frame(de_df)
  de_df <- na.omit(de_df)
  
  sig <- rep("none", nrow(de_df))
  for (i in seq_len(nrow(de_df))) {
    if (de_df[i, "p.adj"] < fdr_cut) {
      if (de_df[i, "f"] < fc_down)
        sig[i] <- "sig_down"
      else if (de_df[i, "f"] < 1)
        sig[i] <- "moderate_down"
      else if (de_df[i, "f"] < fc_up)
        sig[i] <- "moderate_up"
      else
        sig[i] <- "sig_up"
    }
  }
  de_df$significant <- sig
  
  ggplot(de_df, aes(x = log2(f), y = -log10(p.adj))) +
    geom_point(aes(color = significant),
               size = 0.8,
               show.legend = FALSE) +
    geom_hline(
      yintercept = -log10(fdr_cut),
      linetype = 4,
      color = "#BDBDBD"
    ) +
    geom_vline(
      xintercept = c(log2(fc_down), log2(fc_up)),
      linetype = 4,
      color = "#BDBDBD"
    ) +
    labs(title = title,
         x = expression(log[2](FC)),
         y = expression(-log[10](FDR))) +
    scale_color_manual(values = c("#4DBBD5", "#F39B7F", "#D3D3D3", "#00A087", "#E64B35")) +
    theme_classic()
}

## 3) Load core data  -------
load(PATH_RDATA_EXPR)  # object: Healthy_NAT_Tumor.Log2.center
load(PATH_RDATA_P2G)   # object: Protein_Gene
# load(PATH_RDATA_DIFF) # if you want to load previous results

# Define sample blocks (as in your script)
IDX_HEALTHY <- 1:20
IDX_NAT     <- 21:144
IDX_TUMOR   <- 145:268

## 4) Basic QC / visualization --------

# 4.1 Heatmap demo (your small 3x124 matrix)
demo_heatmap <- function() {
  d <- matrix(0, nrow = 3, ncol = 124)
  rownames(d) <- c("Healthy", "NAT", "Tumor")
  d[1, 1:20] <- 1
  d[2, ] <- 2
  d[3, ] <- 3
  mycolor <- c("grey90", pal_npg("nrc", alpha = 1)(9)[c(3, 4, 1)])
  
  pheatmap(
    d,
    annotation_col = NA,
    annotation_row = NA,
    annotation_colors = NA,
    scale = "none",
    border_color = "white",
    cluster_cols = FALSE,
    cluster_rows = FALSE,
    annotation_names_row = FALSE,
    annotation_names_col = FALSE,
    show_rownames = TRUE,
    color = mycolor,
    cellheight = 8,
    cellwidth = 4,
    fontsize = 8,
    fontsize_row = 8,
    fontsize_col = 4
  )
}
# demo_heatmap()

# 4.2 Proteins quantified in >50% samples per group (your NA threshold logic)
Healthy.exp <- Healthy_NAT_Tumor.Log2.center[, IDX_HEALTHY, drop = FALSE]
NAT.exp     <- Healthy_NAT_Tumor.Log2.center[, IDX_NAT, drop = FALSE]
Tumor.exp   <- Healthy_NAT_Tumor.Log2.center[, IDX_TUMOR, drop = FALSE]

Healthy.exp.0.5 <- drop_rows_by_na_count(Healthy.exp, max_na = 10)   # >10 NAs removed
NAT.exp.0.5     <- drop_rows_by_na_count(NAT.exp, max_na = 62)   # >62 NAs removed
Tumor.exp.0.5   <- drop_rows_by_na_count(Tumor.exp, max_na = 62)

# Intersection size (Healthy vs NAT/Tumor)
A <- rownames(Healthy.exp.0.5)
B <- rownames(Tumor.exp.0.5)
A_B <- intersect(A, B)

fit <- euler(c(
  "A" = length(setdiff(A, A_B)),
  "B" = length(setdiff(B, A_B)),
  "A&B" = length(A_B)
))

plot(
  fit,
  fills = list(fill = c("#00A087", "#FF7F0E"), alpha = 0.5),
  legend = list(labels = c("Healthy", "NAT/Tumor")),
  quantities = list(type = "counts")
)

## 5) Build GSEA / GSVA inputs --------

# 5.1 Prepare matrices: drop ALL-NA rows + impute remaining NAs by row median
prep_for_downstream <- function(mat) {
  mat <- drop_all_na_rows(mat)
  mat <- impute_na_by_row_median(mat)
  mat
}

Healthy.clean <- prep_for_downstream(Healthy.exp)
NAT.clean     <- prep_for_downstream(NAT.exp)
Tumor.clean   <- prep_for_downstream(Tumor.exp)

# 5.2 Healthy + NAT (protein-level) → gene-level (GSEA style: sum in linear)
commonHN <- intersect(rownames(Healthy.clean), rownames(NAT.clean))
HN.prot <- cbind(Healthy.clean[commonHN, , drop = FALSE], NAT.clean[commonHN, , drop = FALSE])
HN.gene <- prot_to_gene_matrix(HN.prot, Protein_Gene, method = "sum_in_linear")

Healthy_NAT.GSEA <- data.frame(Description = rownames(HN.gene),
                               HN.gene,
                               check.names = FALSE)
# write.table(Healthy_NAT.GSEA, sep = "\t", quote = FALSE, row.names = FALSE, file = "...")

# 5.3 NAT + Tumor (protein-level) → gene-level (GSEA style)
commonNT <- intersect(rownames(NAT.clean), rownames(Tumor.clean))
NT.prot <- cbind(NAT.clean[commonNT, , drop = FALSE], Tumor.clean[commonNT, , drop = FALSE])
NT.gene <- prot_to_gene_matrix(NT.prot, Protein_Gene, method = "sum_in_linear")

NAT_Tumor.GSEA <- data.frame(Description = rownames(NT.gene),
                             NT.gene,
                             check.names = FALSE)
# write.table(NAT_Tumor.GSEA, sep = "\t", quote = FALSE, row.names = FALSE, file = "...")

# 5.4 Healthy + NAT + Tumor for ssGSEA/GSVA (gene-level, median summary)
commonHNT <- Reduce(intersect, list(
  rownames(Healthy.clean),
  rownames(NAT.clean),
  rownames(Tumor.clean)
))
HNT.prot <- cbind(Healthy.clean[commonHNT, , drop = FALSE], NAT.clean[commonHNT, , drop = FALSE], Tumor.clean[commonHNT, , drop = FALSE])

Healthy_NAT_Tumor.GSVA.GeneSymbol <- prot_to_gene_matrix(HNT.prot, Protein_Gene, method = "median")
# save(Healthy_NAT_Tumor.GSVA.GeneSymbol, file = "...")

## 6) ProteoMixture input ---------
prep_for_proteomixture <- function(mat, max_na) {
  mat <- drop_rows_by_na_count(mat, max_na = max_na)
  mat <- impute_na_by_row_median(mat)
  mat
}

Healthy.pm <- prep_for_proteomixture(Healthy.exp, max_na = 10)  # >50% of 20
NAT.pm     <- prep_for_proteomixture(NAT.exp, max_na = 62)  # >50% of 124
Tumor.pm   <- prep_for_proteomixture(Tumor.exp, max_na = 62)

commonNT.pm <- intersect(rownames(NAT.pm), rownames(Tumor.pm))
NAT_Tumor.ProteoMixture <- cbind(NAT.pm[commonNT.pm, , drop = FALSE], Tumor.pm[commonNT.pm, , drop = FALSE])
# write.csv(NAT_Tumor.ProteoMixture, file = "...")

# Option: first 62 NAT + first 62 Tumor
NAT_Tumor.ProteoMixture.1_62 <- cbind(NAT.pm[commonNT.pm, 1:62, drop = FALSE], Tumor.pm[commonNT.pm, 1:62, drop = FALSE])
# write.csv(NAT_Tumor.ProteoMixture.1_62, file = "...")

## 7) Differential analysis (Wilcoxon) -------

# 7.1 NonTumor (NAT) vs Healthy (unpaired)  [your naming in code was NonTumor_Healthy]
NonTumor_Healthy <- wilcox_de(
  Healthy_NAT_Tumor.Log2.center,
  idx_case = IDX_NAT,
  idx_ctrl = IDX_HEALTHY,
  paired = FALSE,
  min_case = 62,
  min_ctrl = 10
)

# 7.2 Tumor vs NAT (paired, matched by sample prefix)
# To reproduce your pairing exactly, we build matched indices by sample name prefix.
get_prefix <- function(x)
  sapply(strsplit(x, "_"), `[`, 1)

Tumor_block <- Healthy_NAT_Tumor.Log2.center[, IDX_TUMOR, drop = FALSE]
NAT_block   <- Healthy_NAT_Tumor.Log2.center[, IDX_NAT, drop = FALSE]

tumor_prefix <- get_prefix(colnames(Tumor_block))
nat_prefix   <- get_prefix(colnames(NAT_block))
common_smpl  <- intersect(tumor_prefix, nat_prefix)

idx_tumor <- unlist(lapply(common_smpl, function(s)
  which(tumor_prefix == s)[1]))
idx_nat   <- unlist(lapply(common_smpl, function(s)
  which(nat_prefix == s)[1]))

# Build a temporary matrix with matched columns only, then run paired DE
tmp_expr <- cbind(NAT_block[, idx_nat, drop = FALSE], Tumor_block[, idx_tumor, drop = FALSE])

Tumor_NAT <- wilcox_de(
  tmp_expr,
  idx_case = (length(idx_nat) + 1):(2 * length(idx_nat)),
  idx_ctrl = 1:length(idx_nat),
  paired = TRUE,
  min_case = 62,
  min_ctrl = 62
)

# 7.3 Tumor vs Healthy (unpaired)
Tumor_Healthy <- wilcox_de(
  Healthy_NAT_Tumor.Log2.center,
  idx_case = IDX_TUMOR,
  idx_ctrl = IDX_HEALTHY,
  paired = FALSE,
  min_case = 62,
  min_ctrl = 10
)

# Volcano plots
print(plot_volcano(NonTumor_Healthy, title = "NAT vs Healthy"))
print(plot_volcano(Tumor_NAT, title = "Tumor vs NAT"))
print(plot_volcano(Tumor_Healthy, title = "Tumor vs Healthy"))

# Significant sets (fabs > 1.5 & FDR < 0.01)
sig_NAT_Healthy <- rownames(NonTumor_Healthy)[NonTumor_Healthy[, "fabs"] > 1.5 &
                                                NonTumor_Healthy[, "p.adj"] < 0.01]
sig_Tumor_NAT   <- rownames(Tumor_NAT)[Tumor_NAT[, "fabs"] > 1.5 &
                                         Tumor_NAT[, "p.adj"] < 0.01]
sig_Tumor_Healthy <- rownames(Tumor_Healthy)[Tumor_Healthy[, "fabs"] > 1.5 &
                                               Tumor_Healthy[, "p.adj"] < 0.01]

# Euler Venn (3-way)
A <- sig_Tumor_Healthy
B <- sig_NAT_Healthy
C <- setdiff(sig_Tumor_NAT, "A0A0U1RRE5")  # keep your manual removal

A_B <- intersect(A, B)
A_C <- intersect(A, C)
B_C <- intersect(B, C)
A_B_C <- Reduce(intersect, list(A, B, C))

fit3 <- euler(
  c(
    "A"     = length(setdiff(A, unique(union(
      A_B, A_C
    )))),
    "B"     = length(setdiff(B, unique(union(
      A_B, B_C
    )))),
    "C"     = length(setdiff(C, unique(union(
      A_C, B_C
    )))),
    "A&B"   = length(setdiff(A_B, A_B_C)),
    "A&C"   = length(setdiff(A_C, A_B_C)),
    "B&C"   = length(setdiff(B_C, A_B_C)),
    "A&B&C" = length(A_B_C)
  )
)

plot(
  fit3,
  fills = list(
    fill = c("#FF7F0E", "#00A087", "#9467BD"),
    alpha = 0.5
  ),
  legend = list(labels = c(
    "Tumor vs Healthy", "NAT vs Healthy", "Tumor vs NAT"
  )),
  quantities = list(type = "counts")
)

## 8) Pattern modes (based on DE direction) -------------
load(PATH_RDATA_COX)  # df.coxPH

NonTumor.Up   <- rownames(NonTumor_Healthy)[NonTumor_Healthy[, "p.adj"] < 0.01 &
                                              NonTumor_Healthy[, "f"] > 1.5]
NonTumor.Down <- rownames(NonTumor_Healthy)[NonTumor_Healthy[, "p.adj"] < 0.01 &
                                              NonTumor_Healthy[, "f"] < 1 / 1.5]
NonTumor.NS   <- rownames(NonTumor_Healthy)[NonTumor_Healthy[, "p.adj"] > 0.01 |
                                              (NonTumor_Healthy[, "f"] >= 1 /
                                                 1.5 & NonTumor_Healthy[, "f"] <= 1.5)]

NAT.Up   <- rownames(Tumor_NAT)[Tumor_NAT[, "p.adj"] < 0.01 &
                                  Tumor_NAT[, "f"] > 1.5]
NAT.Down <- rownames(Tumor_NAT)[Tumor_NAT[, "p.adj"] < 0.01 &
                                  Tumor_NAT[, "f"] < 1 / 1.5]
NAT.NS   <- rownames(Tumor_NAT)[Tumor_NAT[, "p.adj"] > 0.01 |
                                  (Tumor_NAT[, "f"] >= 1 / 1.5 &
                                     Tumor_NAT[, "f"] <= 1.5)]

Normal.exp   <- Healthy_NAT_Tumor.Log2.center[, IDX_HEALTHY, drop = FALSE]
NonTumor.exp <- Healthy_NAT_Tumor.Log2.center[, IDX_NAT, drop = FALSE]
Tumor.exp2   <- Healthy_NAT_Tumor.Log2.center[, IDX_TUMOR, drop = FALSE]

plot_mode_lines <- function(cur_prots,
                            mode_name = "Mode",
                            n_show = NULL) {
  if (!is.null(n_show))
    cur_prots <- head(cur_prots, n_show)
  
  exp_vec <- c(
    rowMeans(2^Normal.exp[cur_prots, , drop = FALSE], na.rm = TRUE),
    rowMeans(2^NonTumor.exp[cur_prots, , drop = FALSE], na.rm = TRUE),
    rowMeans(2^Tumor.exp2[cur_prots, , drop = FALSE], na.rm = TRUE)
  )
  
  df <- data.frame(
    Exp   = exp_vec,
    Class = rep(c("Healthy", "NAT", "Tumor"), each = length(cur_prots)),
    Prots = rep(cur_prots, times = 3)
  )
  
  ggplot(df, aes(x = Class, y = log2(Exp))) +
    geom_line(aes(group = Prots), color = "grey") +
    geom_point(aes(color = Class), size = 1.2, show.legend = FALSE) +
    geom_boxplot(
      aes(color = Class),
      fill = NA,
      width = 0.6,
      show.legend = FALSE
    ) +
    scale_color_manual(values = pal_npg("nrc", alpha = 1)(9)[c(3, 4, 1)]) +
    labs(title = mode_name,
         x = NULL,
         y = expression(log[2]("Normalized expression values"))) +
    theme_classic() +
    theme(
      axis.title = element_text(size = 7),
      axis.text  = element_text(size = 6),
      plot.title = element_text(size = 7)
    )
}

Prots.SD <- intersect(NonTumor.NS, NAT.Down)
Prots.SU <- intersect(NonTumor.NS, NAT.Up)
Prots.UU <- intersect(NonTumor.Up, NAT.Up)
Prots.DD <- intersect(NonTumor.Down, NAT.Down)
Prots.DU <- intersect(NonTumor.Down, NAT.Up)
Prots.DS <- intersect(NonTumor.Down, NAT.NS)
Prots.UD <- intersect(NonTumor.Up, NAT.Down)
Prots.US <- intersect(NonTumor.Up, NAT.NS)

print(plot_mode_lines(Prots.SD, "Mode I: SD"))
print(plot_mode_lines(Prots.SU, "Mode II: SU"))
print(plot_mode_lines(Prots.UU, "Mode III: UU"))
print(plot_mode_lines(Prots.DD, "Mode IV: DD"))
print(plot_mode_lines(Prots.DU, "Mode V: DU"))
print(plot_mode_lines(Prots.DS, "Mode VI: DS"))
print(plot_mode_lines(Prots.UD, "Mode VII: UD"))
print(plot_mode_lines(Prots.US, "Mode VIII: US"))

## 9) Enrichment (GO/KEGG/Hallmark) ------

# Background universe from quantified proteins
bg <- bitr(
  geneID = rownames(Healthy_NAT_Tumor.Log2.center),
  fromType = "UNIPROT",
  toType   = c("UNIPROT", "ENTREZID", "ENSEMBL", "SYMBOL"),
  OrgDb    = "org.Hs.eg.db"
)

# MSigDB hallmark TERM2GENE
msig_t2g <- msigdbr(species = "Homo sapiens", category = "H") %>%
  dplyr::select(gs_name, gene_symbol)

run_enrichment <- function(prot_vec, bg_df, ont = "ALL") {
  hg <- bitr(
    geneID = prot_vec,
    fromType = "UNIPROT",
    toType   = c("UNIPROT", "ENTREZID", "ENSEMBL", "SYMBOL"),
    OrgDb    = "org.Hs.eg.db"
  )
  
  go <- enrichGO(
    gene         = hg$SYMBOL,
    OrgDb        = org.Hs.eg.db,
    ont          = ont,
    pAdjustMethod = "BH",
    pvalueCutoff  = 0.05,
    qvalueCutoff  = 0.2,
    keyType       = "SYMBOL",
    universe      = unique(bg_df$SYMBOL)
  )
  
  kegg <- enrichKEGG(
    gene          = hg$ENTREZID,
    organism      = "hsa",
    keyType       = "kegg",
    pvalueCutoff  = 0.05,
    pAdjustMethod = "BH",
    minGSSize     = 3,
    maxGSSize     = 500,
    qvalueCutoff  = 0.2,
    universe      = unique(bg_df$ENTREZID)
  )
  
  hallmark <- enricher(
    gene = hg$SYMBOL,
    universe = unique(bg_df$SYMBOL),
    TERM2GENE = msig_t2g
  )
  
  list(
    hg = hg,
    go = go,
    kegg = kegg,
    hallmark = hallmark
  )
}

plot_dot_bp <- function(go_obj,
                        title = "",
                        top_n = 20) {
  df <- as.data.frame(go_obj)
  df <- df[df$ONTOLOGY == "BP", , drop = FALSE]
  df <- df[seq_len(min(nrow(df), top_n)), , drop = FALSE]
  if (nrow(df) == 0)
    return(NULL)
  
  da <- data.frame(
    Description = factor(df$Description, levels = df$Description),
    qvalue      = df$qvalue,
    logqvalue   = -log10(df$qvalue),
    count       = df$Count,
    GeneRatio   = sapply(df$GeneRatio, function(x)
      eval(parse(text = x)))
  )
  
  ggplot(da, aes(GeneRatio, Description)) +
    geom_point(aes(size = count, color = logqvalue)) +
    scale_color_gradient(low = "#F1D5D0", high = "red") +
    scale_size(range = c(2, 6)) +
    labs(
      color = expression(-log[10](q_value)),
      size = "Count",
      x = "Gene ratio",
      y = NULL,
      title = title
    ) +
    theme_bw()
}

enr_US <- run_enrichment(Prots.US, bg)
enr_UD <- run_enrichment(Prots.UD, bg)
enr_UU <- run_enrichment(Prots.UU, bg)
enr_SD <- run_enrichment(Prots.SD, bg)
enr_SU <- run_enrichment(Prots.SU, bg)
enr_DD <- run_enrichment(Prots.DD, bg)
enr_DU <- run_enrichment(Prots.DU, bg)
enr_DS <- run_enrichment(Prots.DS, bg)

print(plot_dot_bp(enr_US$go, "US (GO BP)"))
print(plot_dot_bp(enr_UD$go, "UD (GO BP)"))
print(plot_dot_bp(enr_UU$go, "UU (GO BP)"))

## 10) Radar plots (KEGG selected pathways) -----------

# Example: immune + cell processes + etc. (keep your selection logic)
hsa_immune <- c("hsa04610", "hsa04613", "hsa04611", "hsa04670")
hsa_cp     <- c("hsa04510", "hsa04820", "hsa04145")
hsa_EI     <- c(
  "hsa04512",
  "hsa04151",
  "hsa03010",
  "hsa03008",
  "hsa04974",
  "hsa04614",
  "hsa04918",
  "hsa03320"
)
hsa_sel    <- c(hsa_immune, hsa_cp, hsa_EI)

make_radar_data <- function(kegg_list, hsa_ids, labels) {
  # kegg_list: named list of enrichKEGG objects, e.g. list(US=enr_US$kegg, UD=enr_UD$kegg)
  mat <- do.call(rbind, lapply(kegg_list, function(kobj)
    kobj@result[hsa_ids, "qvalue"]))
  colnames(mat) <- kegg_list[[1]]@result[hsa_ids, "Description"]
  mat[is.na(mat)] <- 1
  mat <- -log10(mat)
  # add max/min rows required by fmsb
  mat <- as.data.frame(rbind(rep(ceiling(max(
    mat
  )), ncol(mat)), rep(0, ncol(mat)), mat))
  rownames(mat) <- c("max", "min", labels)
  mat
}

radar_plot <- function(data_radar, cols, legend_labels) {
  radarchart(
    data_radar,
    axistype = 1,
    seg = 5,
    pcol = cols,
    cglcol = "grey",
    cglty = 1,
    axislabcol = "grey",
    caxislabels = seq(0, ceiling(max(data_radar[-c(1, 2), ])), length.out = 6),
    cglwd = 0.8,
    vlcex = 0.8
  )
  legend(
    x = 1.2,
    y = 1.3,
    legend = legend_labels,
    bty = "n",
    pch = 20,
    col = cols,
    text.col = "black",
    cex = 1,
    pt.cex = 2
  )
}

data_radar <- make_radar_data(
  kegg_list = list(
    US = enr_US$kegg,
    UD = enr_UD$kegg,
    UU = enr_UU$kegg
  ),
  hsa_ids   = hsa_sel,
  labels    = c("US", "UD", "UU")
)

radar_plot(
  data_radar,
  cols = pal_npg("nrc")(10)[c(1, 2, 4)],
  legend_labels = c("US", "UD", "UU")
)


# Create input data for KEGG pathway coloring (pathview) -----

# 0) Project paths
setwd("D:/Proteomics/Normal/NormalPrj")

# 1) Load required objects
# Protein-Gene mapping table: must contain at least columns "Protein" and "Gene"
load(file = "D:/Proteomics/Normal/NormalPrj/RData/Protein_Gene.20230914.RData")

# Expression matrix (log2, centered) and differential analysis results
load(file = "D:/Proteomics/Normal/NormalPrj/RData/Healthy_NAT_Tumor.noCorrected.High.Log2.center.20240616.RData")
load(file = "D:/Proteomics/Normal/NormalPrj/RData/Diff.H_NAT_T.noRUV2.High.20240614.RData")

# If you want a shorthand name for expression matrix:
Y.new <- Healthy_NAT_Tumor.Log2.center


# 2) Define gene set (SYMBOL list)
# Example: NAT vs Healthy upregulated Complement/Coagulation related genes
GeneStr.NAT_H.Up.CC <- paste0(
  "A2M,CFB,SERPING1,C1QA,C1QB,C1QC,C1R,C1S,C2,C3,C4A,C4B,C4BPA,C4BPB,",
  "C5,C5AR1,C6,C7,C8A,C8B,C8G,C9,CLU,CPB2,CD55,CFD,F2,F5,F9,F10,",
  "F13A1,FGA,FGB,FGG,SERPIND1,CFH,CFHR1,CFI,ITGAM,ITGAX,ITGB2,",
  "KLKB1,KNG1,MBL2,SERPINA5,SERPINA1,SERPINE2,PLAT,PLAU,PLG,",
  "SERPINF2,PROC,MASP1,VTN,VWF,PROCR,CFHR3,CFHR5"
)

GeneSet <- strsplit(GeneStr.NAT_H.Up.CC, ",")[[1]]
GeneSet <- unique(trimws(GeneSet))


# 3) Map Gene SYMBOL -> Protein ID (UNIPROT) using Protein_Gene
# NOTE:
# - A gene symbol may map to multiple proteins.
# - Here we keep the FIRST matched protein for each gene (simple & reproducible).
#   If you prefer "best protein" logic, you can change the selection rule.

get_first_protein_by_gene <- function(gene_symbols, Protein_Gene_df) {
  prot <- vapply(gene_symbols, function(g) {
    idx <- which(Protein_Gene_df[, "Gene"] == g)
    if (length(idx) == 0)
      return(NA_character_)
    Protein_Gene_df[idx[1], "Protein"]
  }, FUN.VALUE = character(1))
  return(prot)
}

ProtSet <- get_first_protein_by_gene(GeneSet, Protein_Gene)
names(ProtSet) <- GeneSet

# Keep only genes that were successfully mapped to proteins
ok <- !is.na(ProtSet)
GeneSet <- GeneSet[ok]
ProtSet <- ProtSet[ok]


# 4) Build a data.frame for coloring (logFC etc.)
# Example columns used in your script:
# - NonTumor_Healthy[ProtSet, ] contains fold-change "f" for NAT vs Healthy
# - Tumor_NAT[ProtSet, ] contains fold-change "f" for Tumor vs NAT
#
# Adjust this part if your object names differ.

genes.df <- data.frame(
  Gene = GeneSet,
  NonTumor_Healthy[ProtSet, , drop = FALSE],
  fc.T_N = Tumor_NAT[ProtSet, , drop = FALSE],
  stringsAsFactors = FALSE,
  check.names = FALSE
)

# Remove rows with missing essential values
genes.df <- genes.df[!is.na(genes.df$f), , drop = FALSE]


# KEGG coloring using pathview
setwd("D:/Proteomics/Normal/Diff mode analysis 3/KEGG")

library(clusterProfiler)
library(org.Hs.eg.db)
library(pathview)

# 5) Choose KEGG pathway ID
keggID <- "hsa04610"   # e.g., Complement and coagulation cascades? (check KEGG)

# 6) Define color scale
lowcol  <- "blue"
midcol  <- "white"
highcol <- "red"

# 7) Map Gene SYMBOL -> ENTREZID (robust)
# Using AnnotationDbi::mapIds is safer than mget for this task.
library(AnnotationDbi)

entrezIDs <- mapIds(
  x = org.Hs.eg.db,
  keys = genes.df$Gene,
  column = "ENTREZID",
  keytype = "SYMBOL",
  multiVals = "first"
)

rt <- data.frame(
  symbol = genes.df$Gene,
  entrezID = as.character(entrezIDs),
  logFC = log2(genes.df$f),
  # NAT vs Healthy (your "f")
  stringsAsFactors = FALSE
)

# Remove unmapped entries
rt <- rt[!is.na(rt$entrezID) & rt$entrezID != "NA", , drop = FALSE]

geneFC <- rt$logFC
names(geneFC) <- rt$entrezID

# 8) Run pathview
pv.out <- pathview(
  gene.data   = geneFC,
  pathway.id  = keggID,
  species     = "hsa",
  out.suffix  = "pathview",
  low  = list(gene = lowcol),
  mid  = list(gene = midcol),
  high = list(gene = highcol)
)

# pv.out contains returned information; output images are saved to working directory.


# ********** Visualization of pathway enrichment results **********----------
library("readxl")
library("ggplot2")

## 1: SD mode --------
numOfInput <- 416  # Number of input genes

Type <- "HallMark"
Type <- "KEGG"
Type <- "GO"

enrichRes <- read_excel(path = "D:/Proteomics/Normal/Diff mode analysis 2/SD/metascape_result.SD.xlsx", sheet = Type)

enrichRes <- as.data.frame(enrichRes)

# Prepare data for bubble plot
da <- data.frame(
  Description = factor(enrichRes$Description, levels = enrichRes$Description),
  qvalue = 10^enrichRes$`Log(q-value)`,
  logqvalue = -enrichRes$`Log(q-value)`,
  count = rep(NA, nrow(enrichRes)),
  GeneRatio = rep(NA, nrow(enrichRes))
)

# Calculate gene counts and gene ratios
for (i in 1:nrow(enrichRes)) {
  str.i <- enrichRes$InTerm_InList[i]
  str.i.split <- strsplit(str.i, "/")[[1]]
  da$count[i] <- as.numeric(str.i.split[1])
  da$GeneRatio[i] <- da$count[i] / numOfInput
}

# Bubble plot
p <- ggplot(da, aes(GeneRatio, Description)) +
  geom_point(aes(size = count, color = logqvalue)) +
  scale_color_gradient(low = "#F1D5D0", high = "red") +
  scale_size(range = c(4, 10), breaks = round(seq(
    min(da$count), max(da$count), length.out = 5
  ))) +
  labs(
    color = expression(-log[10](q_value)),
    size = "Count",
    x = "Gene ratio",
    y = NULL,
    title = Type
  ) +
  theme_bw()
p


## 2: SU mode ----------
numOfInput <- 264  # Number of input genes

Type <- "HallMark"
Type <- "KEGG"
Type <- "GO"

enrichRes <- read_excel(path = "D:/Proteomics/Normal/Diff mode analysis 2/SU/metascape_result.SU.xlsx", sheet = Type)

enrichRes <- as.data.frame(enrichRes)

da <- data.frame(
  Description = factor(enrichRes$Description, levels = enrichRes$Description),
  qvalue = 10^enrichRes$`Log(q-value)`,
  logqvalue = -enrichRes$`Log(q-value)`,
  count = rep(NA, nrow(enrichRes)),
  GeneRatio = rep(NA, nrow(enrichRes))
)

for (i in 1:nrow(enrichRes)) {
  str.i <- enrichRes$InTerm_InList[i]
  str.i.split <- strsplit(str.i, "/")[[1]]
  da$count[i] <- as.numeric(str.i.split[1])
  da$GeneRatio[i] <- da$count[i] / numOfInput
}

p <- ggplot(da, aes(GeneRatio, Description)) +
  geom_point(aes(size = count, color = logqvalue)) +
  scale_color_gradient(low = "#F1D5D0", high = "red") +
  scale_size(range = c(4, 10)) +
  labs(
    color = expression(-log[10](q_value)),
    size = "Count",
    x = "Gene ratio",
    y = NULL,
    title = Type
  ) +
  theme_bw()
p


## 3: UU mode ---------
numOfInput <- 192  # Number of input genes

Type <- "HallMark"
Type <- "KEGG"
Type <- "GO"

enrichRes <- read_excel(path = "D:/Proteomics/Normal/Diff mode analysis 2/UU/metascape_result.UU.xlsx", sheet = Type)

enrichRes <- as.data.frame(enrichRes)

da <- data.frame(
  Description = factor(enrichRes$Description, levels = enrichRes$Description),
  qvalue = 10^enrichRes$`Log(q-value)`,
  logqvalue = -enrichRes$`Log(q-value)`,
  count = rep(NA, nrow(enrichRes)),
  GeneRatio = rep(NA, nrow(enrichRes))
)

for (i in 1:nrow(enrichRes)) {
  str.i <- enrichRes$InTerm_InList[i]
  str.i.split <- strsplit(str.i, "/")[[1]]
  da$count[i] <- as.numeric(str.i.split[1])
  da$GeneRatio[i] <- da$count[i] / numOfInput
}

p <- ggplot(da, aes(GeneRatio, Description)) +
  geom_point(aes(size = count, color = logqvalue)) +
  scale_color_gradient(low = "#F1D5D0", high = "red") +
  scale_size(range = c(4, 10)) +
  labs(
    color = expression(-log[10](q_value)),
    size = "Count",
    x = "Gene ratio",
    y = NULL,
    title = Type
  ) +
  theme_bw()
p


## 4: DD mode --------
numOfInput <- 100  # Number of input genes

Type <- "HallMark"
Type <- "KEGG"
Type <- "GO"

enrichRes <- read_excel(path = "D:/Proteomics/Normal/Diff mode analysis 2/DD/metascape_result.DD.xlsx", sheet = Type)

enrichRes <- as.data.frame(enrichRes)

da <- data.frame(
  Description = factor(enrichRes$Description, levels = enrichRes$Description),
  qvalue = 10^enrichRes$`Log(q-value)`,
  logqvalue = -enrichRes$`Log(q-value)`,
  count = rep(NA, nrow(enrichRes)),
  GeneRatio = rep(NA, nrow(enrichRes))
)

for (i in 1:nrow(enrichRes)) {
  str.i <- enrichRes$InTerm_InList[i]
  str.i.split <- strsplit(str.i, "/")[[1]]
  da$count[i] <- as.numeric(str.i.split[1])
  da$GeneRatio[i] <- da$count[i] / numOfInput
}

p <- ggplot(da, aes(GeneRatio, Description)) +
  geom_point(aes(size = count, color = logqvalue)) +
  scale_color_gradient(low = "#F1D5D0", high = "red") +
  scale_size(range = c(4, 10)) +
  labs(
    color = expression(-log[10](q_value)),
    size = "Count",
    x = "Gene ratio",
    y = NULL,
    title = Type
  ) +
  theme_bw()
p

## 5: DU ----------
numOfInput <- 109  # Number of input genes

Type <- "HallMark"
Type <- "KEGG"
Type <- "GO"

enrichRes <- read_excel(path = "D:/Proteomics/Normal/Diff mode analysis 2/DU/metascape_result.DU.xlsx",
                        sheet = Type,
                        col_types = NULL)

enrichRes <- as.data.frame(enrichRes)
da <- data.frame(
  Description = factor(enrichRes$Description, levels = enrichRes$Description),
  qvalue = 10^enrichRes$`Log(q-value)`,
  logqvalue = -enrichRes$`Log(q-value)`,
  count = rep(NA, nrow(enrichRes)),
  GeneRatio = rep(NA, nrow(enrichRes))
)

for (i in 1:nrow(enrichRes)) {
  str.i <- enrichRes$InTerm_InList[i]
  str.i.split <- strsplit(x = str.i, split = "/")[[1]]
  da$count[i] <- as.numeric(str.i.split[1])
  da$GeneRatio[i] <- da$count[i] / numOfInput
}

p <- ggplot(da, aes(GeneRatio, Description)) +
  geom_point(aes(size = count, color = logqvalue)) +
  scale_color_gradient(low = "#F1D5D0", high = "red") +
  scale_size(range = c(4, 10)) +  # , breaks = c(9, 15)
  labs(
    color = expression(-log[10](q_value)),
    size = "Count",
    x = "Gene ratio",
    y = NULL,
    title = Type
  ) +
  theme_bw()
p


## 6: DS ----------
numOfInput <- 1106  # Number of input genes

Type <- "HallMark"
Type <- "KEGG"
Type <- "GO"

enrichRes <- read_excel(path = "D:/Proteomics/Normal/Diff mode analysis 2/DS/metascape_result.DS.xlsx",
                        sheet = Type,
                        col_types = NULL)

enrichRes <- as.data.frame(enrichRes)
da <- data.frame(
  Description = factor(enrichRes$Description, levels = enrichRes$Description),
  qvalue = 10^enrichRes$`Log(q-value)`,
  logqvalue = -enrichRes$`Log(q-value)`,
  count = rep(NA, nrow(enrichRes)),
  GeneRatio = rep(NA, nrow(enrichRes))
)

for (i in 1:nrow(enrichRes)) {
  str.i <- enrichRes$InTerm_InList[i]
  str.i.split <- strsplit(x = str.i, split = "/")[[1]]
  da$count[i] <- as.numeric(str.i.split[1])
  da$GeneRatio[i] <- da$count[i] / numOfInput
}

p <- ggplot(da, aes(GeneRatio, Description)) +
  geom_point(aes(size = count, color = logqvalue)) +
  scale_color_gradient(low = "#F1D5D0", high = "red") +
  scale_size(range = c(4, 10)) +
  labs(
    color = expression(-log[10](q_value)),
    size = "Count",
    x = "Gene ratio",
    y = NULL,
    title = Type
  ) +
  theme_bw()
p


## 7: UD ----------
numOfInput <- 188  # Number of input genes

Type <- "HallMark"
Type <- "KEGG"
Type <- "GO"

enrichRes <- read_excel(path = "D:/Proteomics/Normal/Diff mode analysis 2/UD/metascape_result.UD.xlsx",
                        sheet = Type,
                        col_types = NULL)

enrichRes <- as.data.frame(enrichRes)
da <- data.frame(
  Description = factor(enrichRes$Description, levels = enrichRes$Description),
  qvalue = 10^enrichRes$`Log(q-value)`,
  logqvalue = -enrichRes$`Log(q-value)`,
  count = rep(NA, nrow(enrichRes)),
  GeneRatio = rep(NA, nrow(enrichRes))
)

for (i in 1:nrow(enrichRes)) {
  str.i <- enrichRes$InTerm_InList[i]
  str.i.split <- strsplit(x = str.i, split = "/")[[1]]
  da$count[i] <- as.numeric(str.i.split[1])
  da$GeneRatio[i] <- da$count[i] / numOfInput
}

p <- ggplot(da, aes(GeneRatio, Description)) +
  geom_point(aes(size = count, color = logqvalue)) +
  scale_color_gradient(low = "#F1D5D0", high = "red") +
  scale_size(range = c(4, 10)) +
  labs(
    color = expression(-log[10](q_value)),
    size = "Count",
    x = "Gene ratio",
    y = NULL,
    title = Type
  ) +
  theme_bw()
p


## 8: US ----------
numOfInput <- 1492  # Number of input genes

Type <- "HallMark"
Type <- "KEGG"
Type <- "GO"

enrichRes <- read_excel(path = "D:/Proteomics/Normal/Diff mode analysis 2/US/metascape_result.US.xlsx",
                        sheet = Type,
                        col_types = NULL)

enrichRes <- as.data.frame(enrichRes)
da <- data.frame(
  Description = factor(enrichRes$Description, levels = enrichRes$Description),
  qvalue = 10^enrichRes$`Log(q-value)`,
  logqvalue = -enrichRes$`Log(q-value)`,
  count = rep(NA, nrow(enrichRes)),
  GeneRatio = rep(NA, nrow(enrichRes))
)

for (i in 1:nrow(enrichRes)) {
  str.i <- enrichRes$InTerm_InList[i]
  str.i.split <- strsplit(x = str.i, split = "/")[[1]]
  da$count[i] <- as.numeric(str.i.split[1])
  da$GeneRatio[i] <- da$count[i] / numOfInput
}

p <- ggplot(da, aes(GeneRatio, Description)) +
  geom_point(aes(size = count, color = logqvalue)) +
  scale_color_gradient(low = "#F1D5D0", high = "red") +
  scale_size(range = c(4, 10)) +
  labs(
    color = expression(-log[10](q_value)),
    size = "Count",
    x = "Gene ratio",
    y = NULL,
    title = Type
  ) +
  theme_bw()
p


## 9: NAT vs Healthy (Up-regulated) ----------
numOfInput <- 494  # Number of input genes

Type <- "Hallmark"
Type <- "KEGG"
Type <- "GO"

enrichRes <- read_excel(path = "D:/Proteomics/Normal/Diff analysis/NAT_H.Up/metascape_result.NAT_H.Up.xlsx",
                        sheet = Type,
                        col_types = NULL)

enrichRes <- as.data.frame(enrichRes)
da <- data.frame(
  Description = factor(enrichRes$Description, levels = enrichRes$Description),
  qvalue = 10^enrichRes$`Log(q-value)`,
  logqvalue = -enrichRes$`Log(q-value)`,
  count = rep(NA, nrow(enrichRes)),
  GeneRatio = rep(NA, nrow(enrichRes))
)

for (i in 1:nrow(enrichRes)) {
  str.i <- enrichRes$InTerm_InList[i]
  str.i.split <- strsplit(x = str.i, split = "/")[[1]]
  da$count[i] <- as.numeric(str.i.split[1])
  da$GeneRatio[i] <- da$count[i] / numOfInput
}

p <- ggplot(da, aes(GeneRatio, Description)) +
  geom_point(aes(size = count, color = logqvalue)) +
  scale_color_gradient(low = "green", high = "red") +
  scale_size(range = c(4, 10)) +
  labs(
    color = expression(-log[10](q_value)),
    size = "Count",
    x = "Gene ratio",
    y = NULL,
    title = Type
  ) +
  theme_bw()
p


## 10: NAT vs Healthy (Down-regulated) ----------
numOfInput <- 212  # Number of input genes

Type <- "Hallmark"
Type <- "KEGG"
Type <- "GO"

enrichRes <- read_excel(path = "D:/Proteomics/Normal/Diff analysis/NAT_H.Down/metascape_result.NAT_H.Down.xlsx",
                        sheet = Type,
                        col_types = NULL)

enrichRes <- as.data.frame(enrichRes)
da <- data.frame(
  Description = factor(enrichRes$Description, levels = enrichRes$Description),
  qvalue = 10^enrichRes$`Log(q-value)`,
  logqvalue = -enrichRes$`Log(q-value)`,
  count = rep(NA, nrow(enrichRes)),
  GeneRatio = rep(NA, nrow(enrichRes))
)

for (i in 1:nrow(enrichRes)) {
  str.i <- enrichRes$InTerm_InList[i]
  str.i.split <- strsplit(x = str.i, split = "/")[[1]]
  da$count[i] <- as.numeric(str.i.split[1])
  da$GeneRatio[i] <- da$count[i] / numOfInput
}

p <- ggplot(da, aes(GeneRatio, Description)) +
  geom_point(aes(size = count, color = logqvalue)) +
  scale_color_gradient(low = "green", high = "red") +
  scale_size(range = c(4, 10)) +
  labs(
    color = expression(-log[10](q_value)),
    size = "Count",
    x = "Gene ratio",
    y = NULL,
    title = Type
  ) +
  theme_bw()
p


## 11: Tumor vs NAT (Up-regulated) ----------
numOfInput <- 365  # Number of input genes

Type <- "Hallmark"
Type <- "KEGG"
Type <- "GO"

enrichRes <- read_excel(path = "D:/Proteomics/Normal/Diff analysis/T_NAT.Up/metascape_result.T_NAT.Up.xlsx",
                        sheet = Type,
                        col_types = NULL)

enrichRes <- as.data.frame(enrichRes)
da <- data.frame(
  Description = factor(enrichRes$Description, levels = enrichRes$Description),
  qvalue = 10^enrichRes$`Log(q-value)`,
  logqvalue = -enrichRes$`Log(q-value)`,
  count = rep(NA, nrow(enrichRes)),
  GeneRatio = rep(NA, nrow(enrichRes))
)

for (i in 1:nrow(enrichRes)) {
  str.i <- enrichRes$InTerm_InList[i]
  str.i.split <- strsplit(x = str.i, split = "/")[[1]]
  da$count[i] <- as.numeric(str.i.split[1])
  da$GeneRatio[i] <- da$count[i] / numOfInput
}

p <- ggplot(da, aes(GeneRatio, Description)) +
  geom_point(aes(size = count, color = logqvalue)) +
  scale_color_gradient(low = "green", high = "red") +
  scale_size(range = c(4, 10)) +
  labs(
    color = expression(-log[10](q_value)),
    size = "Count",
    x = "Gene ratio",
    y = NULL,
    title = Type
  ) +
  theme_bw()
p


## 12: Tumor vs NAT (Down-regulated) ----------
numOfInput <- 496  # Number of input genes

Type <- "Hallmark"
Type <- "KEGG"
Type <- "GO"

enrichRes <- read_excel(path = "D:/Proteomics/Normal/Diff analysis/T_NAT.Down/metascape_result.T_NAT.Down.xlsx",
                        sheet = Type,
                        col_types = NULL)

enrichRes <- as.data.frame(enrichRes)
da <- data.frame(
  Description = factor(enrichRes$Description, levels = enrichRes$Description),
  qvalue = 10^enrichRes$`Log(q-value)`,
  logqvalue = -enrichRes$`Log(q-value)`,
  count = rep(NA, nrow(enrichRes)),
  GeneRatio = rep(NA, nrow(enrichRes))
)

for (i in 1:nrow(enrichRes)) {
  str.i <- enrichRes$InTerm_InList[i]
  str.i.split <- strsplit(x = str.i, split = "/")[[1]]
  da$count[i] <- as.numeric(str.i.split[1])
  da$GeneRatio[i] <- da$count[i] / numOfInput
}

p <- ggplot(da, aes(GeneRatio, Description)) +
  geom_point(aes(size = count, color = logqvalue)) +
  scale_color_gradient(low = "green", high = "red") +
  scale_size(range = c(4, 10)) +
  labs(
    color = expression(-log[10](q_value)),
    size = "Count",
    x = "Gene ratio",
    y = NULL,
    title = Type
  ) +
  theme_bw()
p


# ************* Two-protein correlation plot ************* ---------
setwd("D:/Proteomics/Normal/NormalPrj")

library(ggplot2)
library(ggpmisc)

# Load Protein–Gene mapping table
load(file = "D:/Proteomics/Normal/NormalPrj/RData/Protein_Gene.20230914.RData")

# Load expression matrix (log2-centered; uncorrected)
load(file = "D:/Proteomics/Normal/NormalPrj/RData/Healthy_NAT_Tumor.noCorrected.Log2.center.20230914.RData")

Genes.1 <- "SP1"
Genes.2 <- "VIM"

Prots.1 <- Protein_Gene[which(Protein_Gene[, "Gene"] == Genes.1), "Protein"]
Prots.2 <- Protein_Gene[which(Protein_Gene[, "Gene"] == Genes.2), "Protein"]

# 1) Healthy + NAT + Tumor (all samples)
Prots.1.exp <- Healthy_NAT_Tumor.Log2.center[Prots.1, ]
Prots.2.exp <- Healthy_NAT_Tumor.Log2.center[Prots.2, ]

# 2) NAT + Tumor only (columns 21:268)
# Prots.1.exp <- Healthy_NAT_Tumor.Log2.center[Prots.1, 21:268]
# Prots.2.exp <- Healthy_NAT_Tumor.Log2.center[Prots.2, 21:268]

# 3) Healthy + NAT only (columns 1:144)  # NOTE: rename if you truly mean "Healthy only"
# Prots.1.exp <- Healthy_NAT_Tumor.Log2.center[Prots.1, 1:144]
# Prots.2.exp <- Healthy_NAT_Tumor.Log2.center[Prots.2, 1:144]

# Keep samples where both proteins are not NA
idx.1 <- which(!is.na(Prots.1.exp))
idx.2 <- which(!is.na(Prots.2.exp))
idx <- intersect(idx.1, idx.2)

# Pearson correlation
corRes <- cor.test(Prots.1.exp[idx], Prots.2.exp[idx], method = "pearson")

da <- data.frame(Prots1 = Prots.1.exp[idx], Prots2 = Prots.2.exp[idx])

ggplot(data = da, aes(x = Prots1, y = Prots2)) +
  geom_point() +
  stat_poly_line(formula = y ~ x,
                 color = "red",
                 fill = "pink") +
  annotate(
    "text",
    x = 0,
    y = 1.8,
    label = paste0(
      "Pearson's R = ",
      round(corRes$estimate, digits = 2),
      "\np = ",
      format(corRes$p.value, digits = 2, scientific = TRUE)
    ),
    color = "red"
  ) +
  xlab(Genes.1) +
  ylab(Genes.2) +
  theme_bw()


# ********** Esophagus-specific proteins *********** -----------

## 1. Data preparation ---------
# Load Protein-Gene mapping table
load(file = "D:/Proteomics/Normal/NormalPrj/RData/Protein_Gene.20230914.RData")

# Load expression matrix (High version)
# load(file = "D:/Proteomics/Normal/NormalPrj/RData/Healthy_NAT_Tumor.noCorrected.Log2.center.20230914.RData")
load(file = "D:/Proteomics/Normal/NormalPrj/RData/Healthy_NAT_Tumor.noCorrected.High.Log2.center.20240616.RData")

# Load differential analysis results
load(file = "D:/Proteomics/Normal/NormalPrj/RData/Diff.H_NAT_T.noRUV2.High.20240614.RData")

Normal.exp   = Healthy_NAT_Tumor.Log2.center[, 1:20]
NonTumor.exp = Healthy_NAT_Tumor.Log2.center[, 21:144]
Tumor.exp    = Healthy_NAT_Tumor.Log2.center[, 145:268]

tissue_category_rna_esophagus <- read.delim(file = "D:/Proteomics/Results/124 paired T_N 差异表达/tissue_category_rna_esophagus_Tissue.tsv", stringsAsFactors = FALSE)

a3 <- tissue_category_rna_esophagus[, c("Gene", "Uniprot")]

spec.Prots <- intersect(a3[, "Uniprot"], rownames(NonTumor_Healthy))

spec.Prots.Exp <- c(
  rowMeans(Normal.exp[spec.Prots, ], na.rm = TRUE),
  rowMeans(NonTumor.exp[spec.Prots, ], na.rm = TRUE),
  rowMeans(Tumor.exp[spec.Prots, ], na.rm = TRUE)
)
spec.Prots.Class <- rep(c("Healthy", "NAT", "Tumor"), each = length(spec.Prots))

df <- data.frame(
  Exp   = spec.Prots.Exp,
  Class = spec.Prots.Class,
  Prots = rep(spec.Prots, length = 3 * length(spec.Prots))
)

p = ggplot(df, aes(x = Class, y = Exp))
p + geom_line(aes(group = Prots), color = "grey") +
  geom_point(aes(color = Class), size = 1.5, show.legend = FALSE) +
  scale_color_manual(values = pal_npg("nrc", alpha = 1)(9)[c(3, 4, 1)]) +
  labs(x = NULL, y = expression(log[2]("Normalized expression values"))) +
  theme_classic() +
  theme(
    axis.title.x = element_text(size = 7),
    axis.title.y = element_text(size = 7),
    axis.text.x  = element_text(size = 6),
    axis.text.y  = element_text(size = 6),
    title        = element_text(size = 7),
    legend.text  = element_text(size = 7)
  )

NAT_H.spec = NonTumor_Healthy[spec.Prots, ]
NAT_H.spec = na.omit(NAT_H.spec)

NonTumor.Up.Prots <- rownames(NonTumor_Healthy)[which(NonTumor_Healthy[, "p.adj"] < 0.01 &
                                                        NonTumor_Healthy[, "f"] > 1.5)]
NonTumor.Down.Prots <- rownames(NonTumor_Healthy)[which(NonTumor_Healthy[, "p.adj"] < 0.01 &
                                                          NonTumor_Healthy[, "f"] < 1 / 1.5)]
NonTumor.NS.Prots <- rownames(NonTumor_Healthy)[which(NonTumor_Healthy[, "p.adj"] > 0.01 |
                                                        (NonTumor_Healthy[, "f"] >= 1 / 1.5 &
                                                           NonTumor_Healthy[, "f"] <= 1.5))]

NAT.Up.Prots <- rownames(Tumor_NAT)[which(Tumor_NAT[, "p.adj"] < 0.01 &
                                            Tumor_NAT[, "f"] > 1.5)]
NAT.Down.Prots <- rownames(Tumor_NAT)[which(Tumor_NAT[, "p.adj"] < 0.01 &
                                              Tumor_NAT[, "f"] < 1 / 1.5)]
NAT.NS.Prots <- rownames(Tumor_NAT)[which(Tumor_NAT[, "p.adj"] > 0.01 |
                                            (Tumor_NAT[, "f"] >= 1 / 1.5 & Tumor_NAT[, "f"] <= 1.5))]

# I: SD
length(intersect(NonTumor.NS.Prots, rownames(NAT_H.spec)))  # 141
length(intersect(NAT.Down.Prots, rownames(NAT_H.spec)))     # 166
cur.Prots <- intersect(NonTumor.NS.Prots, NAT.Down.Prots)
length(intersect(cur.Prots, rownames(NAT_H.spec)))          # 127
dim(NAT_H.spec)                                             # 195

# Fisher's exact test
fisher.test(x = matrix(c(127, 39, 14, 15), nrow = 2), alternative = "greater")  # p-value = 0.002575
141 / 195  # 0.7230769
127 / 195  # 0.6512821

## 2. Test enrichment of esophagus-specific proteins in SD proteins ----
NonTumor_Healthy.noNA = na.omit(NonTumor_Healthy)
Tumor_NAT.noNA = na.omit(Tumor_NAT)

Prots.NAT_H.T_NAT = intersect(rownames(NonTumor_Healthy.noNA), rownames(Tumor_NAT.noNA))  # 7741
spec.Prots.noNA = intersect(spec.Prots, Prots.NAT_H.T_NAT)  # 195

SD.Prots <- intersect(NonTumor.NS.Prots, NAT.Down.Prots)
SD.Prots.noNA = intersect(SD.Prots, Prots.NAT_H.T_NAT)  # 416

spec.Prots.noNA.SD = intersect(spec.Prots.noNA, SD.Prots.noNA)  # 127

# fisher.test(x = matrix(c(127,289,68,7257),nrow = 2), alternative = "greater") # p-value < 2.2e-16
fisher.test(x = matrix(c(117, 383 - 117, 188 - 117, 6419), nrow = 2), alternative = "greater") # p-value < 2.2e-16

library("eulerr")

A = SD.Prots
B = spec.Prots.noNA
A_B <- intersect(A, B)
length(A_B)

fit1 <- euler(c(
  "A"   = length(A) - length(A_B),
  "B"   = length(B) - length(A_B),
  "A&B" = length(A_B)
))

plot(
  fit1,
  fills = list(fill = c("#00A087", "#FF7F0E"), alpha = 0.5),
  legend = list(labels = c("SD", "Esophagus-specific")),
  quantities = list(type = "counts")
)

## 3. Heatmap of esophagus-specific proteins expression changes -----
d = Healthy_NAT_Tumor.Log2.center[spec.Prots.noNA.SD, ]
rownames(d) = Protein_Gene[spec.Prots.noNA.SD, "Gene"]

annotation_col = data.frame(Class = factor(c(rep("Healthy", 20), rep(
  c("NAT", "Tumor"), each = 124
))))
rownames(annotation_col) = colnames(d)

# Annotation colors
ann_colors = list(Class = c(
  "Healthy" = pal_npg("nrc", alpha = 1)(9)[3],
  "NAT"     = pal_npg("nrc", alpha = 1)(9)[4],
  "Tumor"   = pal_npg("nrc", alpha = 1)(9)[1]
))

# Heatmap color palette
mycolor <- colorRampPalette(colors = c("blue", "white", "red"))(100)

library("pheatmap")
ph <- pheatmap(
  d,
  annotation_col = annotation_col,
  annotation_row = NA,
  annotation_colors = ann_colors,
  scale = "row",
  annotation_names_row = FALSE,
  annotation_names_col = TRUE,
  show_rownames = FALSE,
  show_colnames = FALSE,
  color = mycolor,
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  gaps_col = c(20, 144),
  main = NA,
  fontsize = 8,
  fontsize_row = 4,
  fontsize_col = 2
)

## 4. Line plot of esophagus-specific proteins across samples -----
d = Healthy_NAT_Tumor.Log2.center[spec.Prots.noNA.SD, ]

df <- data.frame(
  Exp = as.vector(d),
  Sample = factor(rep(colnames(d), each = nrow(d)), levels = colnames(d)),
  Prots = rep(rownames(d), length = nrow(d) * ncol(d))
)

p = ggplot(df, aes(x = Sample, y = Exp))
p + geom_line(aes(group = Prots, color = Prots),
              alpha = 0.7,
              show.legend = FALSE) +
  scale_color_discrete() +
  geom_vline(xintercept = c("N20", "5B0882_127N"),
             linetype = 4) +
  labs(title = NULL, x = NULL, y = "Normalized expression values") +
  theme_classic() +
  theme(
    axis.title.x = element_text(size = 7),
    axis.title.y = element_text(size = 7),
    axis.text.x  = element_blank(),
    axis.text.y  = element_text(size = 6),
    axis.ticks.x = element_blank(),
    title        = element_text(size = 7),
    legend.text  = element_text(size = 7)
  )

## 5. Boxplot of a selected esophagus-specific protein ------
Gene.specific = "TAF15"
Protein.specific = Protein_Gene[which(Protein_Gene$Gene == Gene.specific), "Protein"]

df1 = data.frame(Exp = Healthy_NAT_Tumor.Log2.center[Protein.specific, ], Class = factor(c(rep("Healthy", 20), rep(
  c("NAT", "Tumor"), each = 124
))))
df1 = na.omit(df1)

df2 = data.frame(
  Exp = c(
    median(Healthy_NAT_Tumor.Log2.center[Protein.specific, 1:20], na.rm = TRUE),
    median(Healthy_NAT_Tumor.Log2.center[Protein.specific, 21:144], na.rm = TRUE),
    median(Healthy_NAT_Tumor.Log2.center[Protein.specific, 145:268], na.rm = TRUE)
  ),
  Class = factor(c("Healthy", "NAT", "Tumor")),
  Group = factor(c("Median", "Median", "Median"))
)

p = ggplot(df1, aes(x = Class, y = Exp))
p + geom_boxplot(aes(group = Class, colour = Class),
                 width = 0.3,
                 show.legend = FALSE) +
  geom_jitter(aes(colour = Class), width = 0.05, show.legend = FALSE) +
  geom_line(
    data = df2,
    aes(x = Class, y = Exp, group = Group),
    color = "grey",
    linewidth = 1
  ) +
  scale_color_manual(values = pal_npg("nrc", alpha = 1)(9)[c(3, 4, 1)]) +
  labs(title = Gene.specific, x = NULL, y = "Normalized expression values") +
  theme_classic() +
  theme(
    axis.title.x = element_text(size = 7),
    axis.title.y = element_text(size = 7),
    axis.text.x  = element_text(size = 6),
    axis.text.y  = element_text(size = 6),
    title        = element_text(size = 7),
    legend.text  = element_text(size = 7)
  )

Gene.specific = "PRDX2"
Protein.specific = Protein_Gene[which(Protein_Gene$Gene == Gene.specific), "Protein"]
NonTumor_Healthy[Protein.specific, ]
Tumor_NAT[Protein.specific, ]


# ******* Shared NAT-specific genes - TASA genes *****---------------

setwd("D:/Proteomics/Normal/NormalPrj")
library(ggplot2)
library(ggpmisc)

# Load Protein-Gene mapping table
load(file = "D:/Proteomics/Normal/NormalPrj/RData/Protein_Gene.20230914.RData")

# Load sample expression data
load(file = "D:/Proteomics/Normal/NormalPrj/RData/Healthy_NAT_Tumor.noCorrected.Log2.center.20230914.RData")

TASA = c("JUND",
         "ACE",
         "TPPP",
         "DPT",
         "CSRP1",
         "CXCL12",
         "CNN1",
         "FGL2",
         "MYADM")

TASA.Prot = rep(NA, length = length(TASA))

for (i in 1:length(TASA.Prot)) {
  idx <- which(Protein_Gene[, "Gene"] == TASA[i])
  print(idx)
  TASA.Prot[i] = Protein_Gene[idx, "Protein"]
}

# save(TASA, TASA.Prot,
#      file = "D:/Proteomics/Normal/NormalPrj/RData/TASA.Prot.20240522.RData")
load(file = "D:/Proteomics/Normal/NormalPrj/RData/TASA.Prot.20240522.RData")

# Load differential expression analysis results
load(file = "D:/Proteomics/Normal/NormalPrj/RData/Diff.H_NAT_T.noRUV2.High.20230925.RData")
NonTumor_Healthy[TASA.Prot, ]
Tumor_NAT[TASA.Prot, ]

da = data.frame(
  Prot = TASA,
  fc1 = log2(NonTumor_Healthy[TASA.Prot, "f"]),
  p1 = -log(NonTumor_Healthy[TASA.Prot, "p.adj"]),
  fc2 = log2(1 / Tumor_NAT[TASA.Prot, "f"]),
  p2 = -log(Tumor_NAT[TASA.Prot, "p.adj"])
)

p1.sig = rep("p.adj < 0.01", length = nrow(da))
p1.sig[which(da$p1 < -log(0.01))] = "NS"
p2.sig = rep("p.adj < 0.01", length = nrow(da))
p2.sig[which(da$p2 < -log(0.01))] = "NS"

da = data.frame(da,
                p1.sig = factor(p1.sig, levels = c("p.adj < 0.01", "NS")),
                p2.sig = factor(p2.sig, levels = c("p.adj < 0.01", "NS")))

p = ggplot(da, aes(fc1, fc2, label = TASA)) +
  geom_point(aes(shape = p2.sig, color = p1.sig), size = 2) +
  geom_text(vjust = 0,
            nudge_y = 0.05,
            size = 2) +
  # scale_color_gradient(low="#F1D5D0",high = "red") +
  scale_color_manual(values = c("#DC0000FF", "#0000CCFF")) +
  # scale_size_manual(values = c(2, 1))+
  scale_shape_manual(values = c(16, 13)) +
  # scale_size(range = c(1,3))+
  geom_hline(yintercept = 0,
             linetype = 4,
             color = "grey") +
  geom_vline(xintercept = 0,
             linetype = 4,
             color = "grey") +
  xlim(c(-3, 3)) +
  ylim(c(-1, 1)) +
  labs(
    color = "p1.adj (NAT vs Healthy)",
    shape = "p2.adj (Tumor vs NAT)",
    x = expression(-Log[2]("FC1(NAT/Healthy)")),
    y = expression(-Log[2]("FC2(NAT/Tumor)")),
    title = NULL
  ) +
  theme_bw()
p

p = ggplot(da, aes(fc1, fc2)) +
  geom_point(aes(size = p2.sig, color = p1.sig), shape = 16) +
  # scale_color_gradient(low="#F1D5D0",high = "red") +
  scale_color_manual(values = c("red", "#7E6148")) +
  scale_size_manual(values = c(3, 1.5)) +
  # scale_shape_manual(values = c(16,15))+
  # scale_size(range = c(1,3))+
  geom_hline(yintercept = 0,
             linetype = 4,
             color = "grey") +
  geom_vline(xintercept = 0,
             linetype = 4,
             color = "grey") +
  xlim(c(-3, 3)) +
  ylim(c(-1, 1)) +
  labs(
    color = "p1.adj",
    shape = "p2.adj",
    x = expression(-Log[2]("FC1(NAT/Healthy)")),
    y = expression(-Log[2]("FC2(NAT/Tumor)")),
    title = NULL
  ) +
  theme_bw()
p


## Boxplot of 9 shared TASA genes ---------
load(file = "D:/Proteomics/Normal/NormalPrj/RData/Healthy_NAT_Tumor.noCorrected.Log2.center.20230914.RData")

TASA = c("JUND",
         "ACE",
         "TPPP",
         "DPT",
         "CSRP1",
         "CXCL12",
         "CNN1",
         "FGL2",
         "MYADM")

Healthy_NAT_Tumor.Log2.center[TASA.Prot[1], ]

idx.TASA = 9

df <- data.frame(Exp = Healthy_NAT_Tumor.Log2.center[TASA.Prot[idx.TASA], ], Class = factor(c(
  rep("Healthy", length = 20),
  rep("NAT", length = 124),
  rep("Tumor", length = 124)
), levels = c("Healthy", "NAT", "Tumor")))

p = ggplot(df, aes(x = Class, y = Exp))
p + geom_boxplot(aes(fill = Class), show.legend = FALSE) +  #
  # geom_point(aes(color = Class),size = 1.5,show.legend = FALSE)+
  scale_fill_manual(values = c("#7BC77B", "#FDC085", "#BCACD3")) +
  labs(title = TASA[idx.TASA], x = NULL, y = "Protein expression values") +
  theme_classic()

# LiLL's cohort
load(file = "D:/Proteomics/Normal/NormalPrj/RData/ProtMat.LiLL.202403012.RData")
load(file = "D:/Proteomics/Normal/NormalPrj/RData/phase.stage.LiLL.202403012.RData")

idx.TASA = 8

df <- data.frame(Exp = ProtMat.LiLL[TASA[idx.TASA], ], Class = factor(phase.LiLL, levels = c("NT", "IEN", "A-ESCC")))

p = ggplot(df, aes(x = Class, y = Exp))
p + geom_boxplot(aes(fill = Class), show.legend = FALSE) +  #
  # geom_point(aes(color = Class),size = 1.5,show.legend = FALSE)+
  scale_fill_manual(values = c("#7BC77B", "#FDC085", "#BCACD3")) +
  # ylim(0,0.05)+
  labs(title = TASA[idx.TASA], x = NULL, y = "Protein expression values") +
  theme_classic()


## CXCR4 -------
idx <- which(Protein_Gene[, "Gene"] == "CXCR4")
print(idx)
CXCR4.Prot = Protein_Gene[idx, "Protein"]
Healthy_NAT_Tumor.Log2.center[CXCR4.Prot, ]
NonTumor_Healthy[CXCR4.Prot, ]
Tumor_NAT[CXCR4.Prot, ]

df <- data.frame(Exp = Healthy_NAT_Tumor.Log2.center[CXCR4.Prot, 21:268], Class = factor(c(
  rep("NAT", length = 124), rep("Tumor", length = 124)
), levels = c("NAT", "Tumor")))

p = ggplot(df, aes(x = Class, y = Exp))
p + geom_boxplot(aes(fill = Class), show.legend = FALSE) +  #
  # geom_point(aes(color = Class),size = 1.5,show.legend = FALSE)+
  scale_fill_manual(values = c("#FDC085", "#BCACD3")) +
  labs(title = "CXCR4", x = NULL, y = "Protein expression values") +
  theme_classic()

# *********** GSEA Hallmark *******------------

setwd("D:/Proteomics/Normal/NormalPrj")
library(ggplot2)
library(ggpmisc)
library("ggsci")

Healthy_NAT.Down = read.table(file = "D:/Proteomics/Normal/GSEA/Healthy_NAT_Signal2Noise_Hallmark.Gsea.1697769079856/gsea_report_for_Healthy_1697769079856.tsv", header = TRUE, sep = "\t")

Healthy_NAT.Up = read.table(file = "D:/Proteomics/Normal/GSEA/Healthy_NAT_Signal2Noise_Hallmark.Gsea.1697769079856/gsea_report_for_NAT_1697769079856.tsv", header = TRUE, sep = "\t")

NAT_Tumor.Down = read.table(file = "D:/Proteomics/Normal/GSEA/NAT_Tumor_Signal2Noise_Hallmark.Gsea.1697772542044/gsea_report_for_Tumor_1697772542044.tsv", header = TRUE, sep = "\t")

NAT_Tumor.Up = read.table(file = "D:/Proteomics/Normal/GSEA/NAT_Tumor_Signal2Noise_Hallmark.Gsea.1697772542044/gsea_report_for_NAT_1697772542044.tsv", header = TRUE, sep = "\t")

df = data.frame(
  Name = c(NAT_Tumor.Down$NAME, NAT_Tumor.Up$NAME),
  NES1 = rep(NA, length = 50),
  FDR1 = rep(NA, length = 50),
  NES2 = c(NAT_Tumor.Down$NES, NAT_Tumor.Up$NES),
  FDR2 = c(NAT_Tumor.Down$FDR.q.val, NAT_Tumor.Up$FDR.q.val)
)

for (i in 1:nrow(Healthy_NAT.Down)) {
  idx = which(df$Name == Healthy_NAT.Down$NAME[i])
  df$NES1[idx] = Healthy_NAT.Down$NES[i]
  df$FDR1[idx] = Healthy_NAT.Down$FDR.q.val[i]
}

for (i in 1:nrow(Healthy_NAT.Up)) {
  idx = which(df$Name == Healthy_NAT.Up$NAME[i])
  df$NES1[idx] = Healthy_NAT.Up$NES[i]
  df$FDR1[idx] = Healthy_NAT.Up$FDR.q.val[i]
}

df = na.omit(df)

df$FDR1.sig = factor(rep("FDR < 0.25", length = nrow(df)), levels = c("FDR < 0.25", "NS"))
df$FDR1.sig[which(df$FDR1 >= 0.25)] = "NS"
df$FDR2.sig = factor(rep("FDR < 0.25", length = nrow(df)), levels = c("FDR < 0.25", "NS"))
df$FDR2.sig[which(df$FDR2 >= 0.25)] = "NS"

# Remove hallmarks with both FDR1 >= 0.25 and FDR2 >= 0.25
# idx.del = c()
# for(i in 1:nrow(df)){
#   if((df$FDR1[i] >= 0.25) & (df$FDR2[i] >= 0.25)){
#     idx.del = c(idx.del, i)
#   }
# }

p = ggplot(df, aes(NES1, NES2)) +
  geom_point(aes(color = FDR1.sig, size = FDR2.sig), shape = 16) +
  # scale_color_gradient(low="#F1D5D0",high = "red") +
  scale_color_manual(values = c("red", "#7E6148")) +
  scale_size_manual(values = c(3, 1.5)) +
  # scale_shape_manual(values = c(16,15))+
  # scale_size(range = c(1,3))+
  geom_hline(yintercept = 0,
             linetype = 4,
             color = "grey") +
  geom_vline(xintercept = 0,
             linetype = 4,
             color = "grey") +
  # xlim(c(-2,2))+
  # ylim(c(-2,2))+
  labs(
    color = "FDR1",
    size = "FDR2",
    x = "NES1",
    y = "NES2",
    title = NULL
  ) +
  theme_bw()
p

# Plot without annotating whether FDR is significant
p = ggplot(df, aes(NES1, NES2)) +
  geom_point(
    color = "#3C5488",
    shape = 16,
    size = 2,
    alpha = 1
  ) +
  geom_hline(yintercept = 0,
             linetype = 4,
             color = "grey") +
  geom_vline(xintercept = 0,
             linetype = 4,
             color = "grey") +
  # xlim(c(-2,2))+
  # ylim(c(-2,2))+
  labs(x = "NES1", y = "NES2", title = NULL) +
  theme_bw()
p

# write.csv(df, file = "D:/Proteomics/Normal/GSEA/GSEA.Hallmark.20231025.csv")


# *********** GSEA Hallmark 2 *******------------

setwd("D:/Proteomics/Normal/NormalPrj")
library(ggplot2)
library(ggpmisc)
library("ggsci")

Healthy_NAT.Down = read.table(file = "D:/Proteomics/Normal/GSEA/NAT_Healthy_Signal2Noise_Hallmark_2.Gsea.1698201721744/gsea_report_for_Healthy_1698201721744.tsv", header = TRUE, sep = "\t")

Healthy_NAT.Up = read.table(file = "D:/Proteomics/Normal/GSEA/NAT_Healthy_Signal2Noise_Hallmark_2.Gsea.1698201721744/gsea_report_for_NAT_1698201721744.tsv", header = TRUE, sep = "\t")

NAT_Tumor.Down = read.table(file = "D:/Proteomics/Normal/GSEA/Tumor_NAT_Signal2Noise_Hallmark_2.Gsea.1698201475358/gsea_report_for_NAT_1698201475358.tsv", header = TRUE, sep = "\t")

NAT_Tumor.Up = read.table(file = "D:/Proteomics/Normal/GSEA/Tumor_NAT_Signal2Noise_Hallmark_2.Gsea.1698201475358/gsea_report_for_Tumor_1698201475358.tsv", header = TRUE, sep = "\t")

df = data.frame(
  Name = c(NAT_Tumor.Down$NAME, NAT_Tumor.Up$NAME),
  NES1 = rep(NA, length = 50),
  FDR1 = rep(NA, length = 50),
  NES2 = c(NAT_Tumor.Down$NES, NAT_Tumor.Up$NES),
  FDR2 = c(NAT_Tumor.Down$FDR.q.val, NAT_Tumor.Up$FDR.q.val)
)

for (i in 1:nrow(Healthy_NAT.Down)) {
  idx = which(df$Name == Healthy_NAT.Down$NAME[i])
  df$NES1[idx] = Healthy_NAT.Down$NES[i]
  df$FDR1[idx] = Healthy_NAT.Down$FDR.q.val[i]
}

for (i in 1:nrow(Healthy_NAT.Up)) {
  idx = which(df$Name == Healthy_NAT.Up$NAME[i])
  df$NES1[idx] = Healthy_NAT.Up$NES[i]
  df$FDR1[idx] = Healthy_NAT.Up$FDR.q.val[i]
}

# df = na.omit(df)

df$FDR1.sig = factor(rep("FDR < 0.25", length = nrow(df)), levels = c("FDR < 0.25", "NS"))
df$FDR1.sig[which(df$FDR1 >= 0.25)] = "NS"
df$FDR2.sig = factor(rep("FDR < 0.25", length = nrow(df)), levels = c("FDR < 0.25", "NS"))
df$FDR2.sig[which(df$FDR2 >= 0.25)] = "NS"

# Remove hallmarks with both FDR1 >= 0.25 and FDR2 >= 0.25
# idx.del = c()
# for(i in 1:nrow(df)){
#   if((df$FDR1[i] >= 0.25) & (df$FDR2[i] >= 0.25)){
#     idx.del = c(idx.del, i)
#   }
# }

p = ggplot(df, aes(NES1, NES2)) +
  geom_point(aes(color = FDR1.sig, size = FDR2.sig), shape = 16) +
  # scale_color_gradient(low="#F1D5D0",high = "red") +
  scale_color_manual(values = c("red", "#7E6148")) +
  scale_size_manual(values = c(3, 1.5)) +
  # scale_shape_manual(values = c(16,15))+
  # scale_size(range = c(1,3))+
  geom_hline(yintercept = 0,
             linetype = 4,
             color = "grey") +
  geom_vline(xintercept = 0,
             linetype = 4,
             color = "grey") +
  # xlim(c(-2,2))+
  # ylim(c(-2,2))+
  labs(
    color = "FDR1",
    size = "FDR2",
    x = "NES1 (NAT/Healthy)",
    y = "NES2 (Tumor/NAT)",
    title = NULL
  ) +
  theme_bw()
p

# Plot without annotating whether FDR is significant
p = ggplot(df, aes(NES1, NES2)) +
  geom_point(
    color = "#3C5488",
    shape = 16,
    size = 2,
    alpha = 1
  ) +
  geom_hline(yintercept = 0,
             linetype = 4,
             color = "grey") +
  geom_vline(xintercept = 0,
             linetype = 4,
             color = "grey") +
  # xlim(c(-2,2))+
  # ylim(c(-2,2))+
  labs(x = "NES1", y = "NES2", title = NULL) +
  theme_bw()
p

# write.csv(df, file = "D:/Proteomics/Normal/GSEA/GSEA.Hallmark.2.20231025.csv")

# ************* ssGSEA / GSVA *********** ---------

if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
BiocManager::install("GSVA")
library(GSVA)

# Load Protein-Gene mapping table
load(file = "D:/Proteomics/Normal/NormalPrj/RData/Protein_Gene.20230914.RData")

# Load expression matrix for GSVA (protein-level)
load(file = "D:/Proteomics/Normal/NormalPrj/RData/Healthy_NAT_Tumor.GSVA.Prot.20231027.RData")

## 1: CC -----
CC.U = "A2M,CFB,SERPING1,C1QA,C1QB,C1QC,C1R,C1S,C2,C3,C4A,C4B,C4BPA,C4BPB,C5,C5AR1,C6,C7,C8A,C8B,C8G,C9,CLU,CPB2,CD55,CFD,F2,F5,F9,F10,F13A1,FGA,FGB,FGG,SERPIND1,CFH,CFHR1,CFI,ITGAM,ITGAX,ITGB2,KLKB1,KNG1,MBL2,SERPINA5,SERPINA1,SERPINE2,PLAT,PLAU,PLG,SERPINF2,PROC,MASP1,VTN,VWF,PROCR,CFHR3,CFHR5"
CC.US = "CFB,SERPING1,C1QA,C1QB,C1QC,C1R,C1S,C2,C4A,C4B,C4BPA,C4BPB,C5,C6,C8A,C8B,C8G,C9,CPB2,CD55,CFD,F2,F5,F9,F10,F13A1,FGA,FGB,FGG,CFH,CFHR1,MBL2,SERPINA5,SERPINE2,PLAT,PLG,SERPINF2,PROC,MASP1,VTN,PROCR,CFHR3" #42
CC.UD = "A2M,C3,C7,CLU,SERPIND1,CFI,KLKB1,KNG1,SERPINA1,VWF,CFHR5"  #11
# CC.UU =

GeneSet = strsplit(CC.U, ",")[[1]]
ProtSet.CC.U = rep(NA, length = length(GeneSet))
for (i in 1:length(ProtSet.CC.U)) {
  idx <- which(Protein_Gene[, "Gene"] == GeneSet[i])
  print(idx)
  ProtSet.CC.U[i] = Protein_Gene[idx, "Protein"]
}

GeneSet = strsplit(CC.US, ",")[[1]]
ProtSet.CC.US = rep(NA, length = length(GeneSet))
for (i in 1:length(ProtSet.CC.US)) {
  idx <- which(Protein_Gene[, "Gene"] == GeneSet[i])
  print(idx)
  ProtSet.CC.US[i] = Protein_Gene[idx, "Protein"]
}

GeneSet = strsplit(CC.UD, ",")[[1]]
ProtSet.CC.UD = rep(NA, length = length(GeneSet))
for (i in 1:length(ProtSet.CC.UD)) {
  idx <- which(Protein_Gene[, "Gene"] == GeneSet[i])
  print(idx)
  ProtSet.CC.UD[i] = Protein_Gene[idx, "Protein"]
}

gs.CC = list(CC.U = ProtSet.CC.U,
             CC.US = ProtSet.CC.US,
             CC.UD = ProtSet.CC.UD)

## 2: EMT -------
EMT.U = "ANPEP,BGN,DST,CALD1,SERPINH1,CDH11,COL1A1,COL1A2,COL3A1,COL4A1,COL4A2,COL5A1,COL6A2,COL6A3,COL7A1,COL12A1,COL16A1,COMP,VCAN,DAB2,DCN,DPYSL3,ELN,EMP3,ENO2,FAP,FBLN1,FBLN2,FBN1,FBN2,FLNA,FMOD,FN1,FUCA1,TNC,IGFBP3,ITGA5,ITGB1,LAMC1,LGALS1,LRP1,LUM,MATN2,MMP2,MYLK,NNMT,NOTCH2,NT5E,PCOLCE,PDGFRB,PFN2,SERPINE2,PLOD1,PPIB,HTRA1,CXCL12,SFRP4,SGCB,SGCD,SNTB1,TAGLN,TGFB1,TGFBI,TGFBR3,TGM2,THBS1,THY1,TIMP1,TIMP3,VCAM1,VIM,MFAP5,PDLIM4,PLOD3,MYL9,CAP2,FBLN5,POSTN,FERMT2,FSTL1,NID2,MXRA5,ABI3BP,GREM1,EFEMP2,COL5A3,P3H1,COLGALT1,CTHRC1,LAMA1"
EMT.US = "BGN,DST,CALD1,COL4A1,COL4A2,COL16A1,COMP,DAB2,DCN,DPYSL3,EMP3,ENO2,FBLN1,FBLN2,FBN1,FLNA,FUCA1,IGFBP3,ITGB1,LAMC1,LGALS1,LRP1,LUM,MATN2,MYLK,NOTCH2,NT5E,PDGFRB,SERPINE2,PPIB,SGCB,SNTB1,TAGLN,TGFBI,TGM2,THY1,TIMP3,VCAM1,VIM,PDLIM4,MYL9,FBLN5,FERMT2,NID2,ABI3BP,GREM1,EFEMP2" #47
EMT.UU = "ANPEP,SERPINH1,CDH11,COL1A1,COL1A2,COL3A1,COL5A1,COL12A1,VCAN,FAP,FBN2,FMOD,FN1,TNC,MMP2,NNMT,PCOLCE,PFN2,PLOD1,HTRA1,SFRP4,TGFB1,THBS1,TIMP1,PLOD3,POSTN,FSTL1,MXRA5,COL5A3,P3H1,COLGALT1,CTHRC1,LAMA1"  #33
EMT.SU = "COL5A2,COL11A1,GPX7,ITGAV,ITGB5,LAMC2,MCM7,MMP1,MMP14,PLOD2,SPARC,THBS2,BASP1"
# EMT.SS / EMT.DD etc. (if any) can be added similarly

GeneSet = strsplit(EMT.U, ",")[[1]]
ProtSet.EMT.U = rep(NA, length = length(GeneSet))
for (i in 1:length(ProtSet.EMT.U)) {
  idx <- which(Protein_Gene[, "Gene"] == GeneSet[i])
  print(idx)
  ProtSet.EMT.U[i] = Protein_Gene[idx, "Protein"]
}

GeneSet = strsplit(EMT.US, ",")[[1]]
ProtSet.EMT.US = rep(NA, length = length(GeneSet))
for (i in 1:length(ProtSet.EMT.US)) {
  idx <- which(Protein_Gene[, "Gene"] == GeneSet[i])
  print(idx)
  ProtSet.EMT.US[i] = Protein_Gene[idx, "Protein"]
}

GeneSet = strsplit(EMT.UU, ",")[[1]]
ProtSet.EMT.UU = rep(NA, length = length(GeneSet))
for (i in 1:length(ProtSet.EMT.UU)) {
  idx <- which(Protein_Gene[, "Gene"] == GeneSet[i])
  print(idx)
  ProtSet.EMT.UU[i] = Protein_Gene[idx, "Protein"]
}

GeneSet = strsplit(EMT.SU, ",")[[1]]
ProtSet.EMT.SU = rep(NA, length = length(GeneSet))
for (i in 1:length(ProtSet.EMT.SU)) {
  idx <- which(Protein_Gene[, "Gene"] == GeneSet[i])
  print(idx)
  ProtSet.EMT.SU[i] = Protein_Gene[idx, "Protein"]
}

gs.EMT = list(
  EMT.U = ProtSet.EMT.U,
  EMT.US = ProtSet.EMT.US,
  EMT.UU = ProtSet.EMT.UU,
  EMT.SU = ProtSet.EMT.SU
)


## 3: OXPHOS ----------
OXPHOS.US = "ACADSB,ACADVL,ACAT1,ACO2,SLC25A4,SLC25A5,SLC25A6,ATP5F1C,ATP5PB,ATP6V0C,ATP5PO,SLC25A20,COX4I1,COX15,CPT1A,CS,DECR1,CYB5R3,DLAT,ETFDH,GLUD1,GOT2,GPI,GPX4,HADHA,HADHB,IDH2,IDH3B,LDHA,LDHB,MDH1,ALDH6A1,NDUFA6,NDUFA9,NDUFB3,NDUFB6,NDUFC2,NDUFV1,OGDH,SLC25A3,MRPS12,SDHA,SDHC,SDHD,SUPV3L1,UQCRC2,VDAC3,SLC25A11,SLC25A12,SUCLA2,AIFM1,COX7A2L,MFN2,COX17,ATP5MG,MTX2,MRPS30,PHB2,NNT,MRPL35,MPC1,RETSAT,BDH2,NDUFS7"

GeneSet = strsplit(OXPHOS.US, ",")[[1]]
ProtSet.OXPHOS.US = rep(NA, length = length(GeneSet))
for (i in 1:length(ProtSet.OXPHOS.US)) {
  idx <- which(Protein_Gene[, "Gene"] == GeneSet[i])
  print(idx)
  ProtSet.OXPHOS.US[i] = Protein_Gene[idx, "Protein"]
}

gs.OXPHOS = list(OXPHOS.US = ProtSet.OXPHOS.US)

gs = c(gs.CC, gs.EMT, gs.OXPHOS)

## 4: GSVA / ssGSEA -------
gsvaPar <- gsvaParam(exprData = Healthy_NAT_Tumor.GSVA.Prot, geneSets = gs)

gsva.es <- gsva(gsvaPar, verbose = FALSE)
save(gsva.es, file = "D:/Proteomics/Normal/NormalPrj/RData/gsva.es.20231027.RData")

## 5: Differential analysis --------
# 5.1: NonTumor vs Healthy
N_H.es <- matrix(NA, nrow = nrow(gsva.es), ncol = 4)
rownames(N_H.es) <- rownames(gsva.es)
colnames(N_H.es) <- c("stat", "p", "f", "fabs")

for (i in 1:nrow(gsva.es)) {
  Tumor.i <- na.omit(gsva.es[i, 21:144])
  NonTumor.i <- na.omit(gsva.es[i, 1:20])
  
  res <- wilcox.test(x = Tumor.i, y = NonTumor.i, paired = FALSE)
  N_H.es[i, "stat"] <- res$statistic
  N_H.es[i, "p"] <- res$p.value
  
  f <- mean(2^Tumor.i) / mean(2^NonTumor.i)
  N_H.es[i, "f"] <- f
  if (f >= 1) {
    N_H.es[i, "fabs"] <- f
  } else{
    N_H.es[i, "fabs"] <- 1 / f
  }
}

p.adj <- p.adjust(N_H.es[, "p"], method = "BH", n = nrow(N_H.es))
N_H.es <- cbind(N_H.es, p.adj)


# 5.2: Tumor vs Healthy
T_N.es <- matrix(NA, nrow = nrow(gsva.es), ncol = 4)
rownames(T_N.es) <- rownames(gsva.es)
colnames(T_N.es) <- c("stat", "p", "f", "fabs")

for (i in 1:nrow(gsva.es)) {
  Tumor.i <- na.omit(gsva.es[i, 145:268])
  NonTumor.i <- na.omit(gsva.es[i, 1:20])
  
  res <- wilcox.test(x = Tumor.i, y = NonTumor.i, paired = FALSE)
  T_N.es[i, "stat"] <- res$statistic
  T_N.es[i, "p"] <- res$p.value
  
  f <- mean(2^Tumor.i) / mean(2^NonTumor.i)
  T_N.es[i, "f"] <- f
  if (f >= 1) {
    T_N.es[i, "fabs"] <- f
  } else{
    T_N.es[i, "fabs"] <- 1 / f
  }
}

p.adj <- p.adjust(T_N.es[, "p"], method = "BH", n = nrow(T_N.es))
T_N.es <- cbind(T_N.es, p.adj)

H_N_T.es = cbind(N_H.es, T_N.es)

## 6: CC survival analysis ---------
library("readxl")
library("survival")

load(file = "D:/Proteomics/Normal/NormalPrj/RData/gsva.es.20231027.RData")

# Load survival data
survData <- read_excel(path = "D:/Proteomics/Results/20191212汇总/Figure 汇总/Supplementary table 1.xlsx",
                       sheet = 2,
                       col_types = NULL)

survData = as.data.frame(survData)
rownames(survData) = survData$`Patient ID`

# Convert `Death at follow-up` to 0/1
survData$`Death at follow-up`[which(survData$`Death at follow-up` == "Yes")] = 1
survData$`Death at follow-up`[which(survData$`Death at follow-up` == "No")] = 0
survData$`Death at follow-up` = as.numeric(survData$`Death at follow-up`)

survData$`Disease free status`[which(survData$`Disease free status` == "Yes")] = 1
survData$`Disease free status`[which(survData$`Disease free status` == "No")] = 0
survData$`Disease free status` = as.numeric(survData$`Disease free status`)


# Extract sample IDs from Y.new (NAT) and map column names
smplIDs_NO = colnames(gsva.es)[21:144]
smplIDs = sapply(smplIDs_NO, function(x)
  strsplit(x, split = "_")[[1]][1])
expMat = gsva.es[, 21:144]
colnames(expMat) = smplIDs

# Extract sample IDs from Y.new (Tumor) and map column names
smplIDs_NO = colnames(gsva.es)[145:268]
smplIDs = sapply(smplIDs_NO, function(x)
  strsplit(x, split = "_")[[1]][1])
expMat = gsva.es[, 145:268]
colnames(expMat) = smplIDs

# OS
proteinCoxZP <- matrix(0, nrow = nrow(expMat), ncol = 5)
rownames(proteinCoxZP) <- rownames(expMat)
colnames(proteinCoxZP) <- c("cox.z", "cox.P", "HR", "lower", "upper")

for (i in 1:nrow(expMat)) {
  # Construct data frame
  data.i <- data.frame(
    proteinExp = expMat[i, ],
    status = survData$`Death at follow-up`,
    time = survData$`Overall survival (days)`
  )
  
  res.coxph <- coxph(Surv(time, status) ~ proteinExp, data = data.i)
  proteinCoxZP[i, c("HR", "cox.z", "cox.P")] <- summary(res.coxph)$coefficients[c(2, 4, 5)]
  proteinCoxZP[i, c("lower", "upper")] <- exp(confint(res.coxph))
}

# Multiple testing correction for p-values
cox.P.adj <- p.adjust(proteinCoxZP[, "cox.P"], method = "BH", n = nrow(proteinCoxZP))
proteinCoxZP <- cbind(proteinCoxZP, cox.P.adj)

# None of the results are significant


## 7: Correlation analysis -----------
# Load expression matrix
load(file = "D:/Proteomics/Normal/NormalPrj/RData/Healthy_NAT_Tumor.GSVA.Prot.20231027.RData")
load(file = "D:/Proteomics/Normal/NormalPrj/RData/gsva.es.20231027.RData")

idx = 8
gs.cur = names(gs)[idx]
cor.gs = data.frame(
  cor = rep(NA, length = nrow(Healthy_NAT_Tumor.GSVA.Prot)),
  p = rep(NA, length = nrow(Healthy_NAT_Tumor.GSVA.Prot)),
  row.names = rownames(Healthy_NAT_Tumor.GSVA.Prot)
)

for (i in 1:nrow(Healthy_NAT_Tumor.GSVA.Prot)) {
  cor.i = cor.test(x = gsva.es[gs.cur, ], y = Healthy_NAT_Tumor.GSVA.Prot[i, ])
  cor.gs$cor[i] = cor.i$estimate
  cor.gs$p[i] = cor.i$p.value
}

ProtSet.cur = setdiff(rownames(cor.gs), gs[[idx]])
write.csv(
  data.frame(GeneSymbol = Protein_Gene[ProtSet.cur, "Gene"], cor.gs[ProtSet.cur, ]),
  file = paste0("D:/Proteomics/Normal/GSVA/cor.", gs.cur, ".20231027.csv")
)

# Write NAT1 / NAT2 information to file --------
library("readxl")

Prots.tb <- read_excel(path = "D:/Proteomics/Results/20191212汇总/Figure 汇总/Manuscript20201018/submitted5/Supplementary table 1.xlsx", sheet = 2)
sampleID <- Prots.tb$`Patient ID`

sample.df = data.frame(sampleID = sampleID, NO = 1:124)
rownames(sample.df) = sampleID

# NAT.PS
load(file = "D:/Proteomics/RData/consensus.Results.NAT_20240321.RData")
NAT.PS <- results.NAT[[2]]$consensusClass
names(NAT.PS) <- sapply(
  X = names(NAT.PS),
  FUN = function(x)
    strsplit(x, "_")[[1]][1]
)

NAT1 = names(NAT.PS)[which(NAT.PS == 1)]
NAT2 = names(NAT.PS)[which(NAT.PS == 2)]

Subtype = rep("NAT1", length = 124)
names(Subtype) = sampleID
Subtype[NAT2] = "NAT2"

sample.df = cbind(sample.df, Subtype)
write.csv(sample.df, file = "D:/Proteomics/Normal/NAT1_NAT2差异表达/NAT Subtype.csv")


# **************** NAT subtype + pTNM ************** ------------
library("survcomp")
library("survival")
library("survminer")
library("timeROC")

# Load survival data
load(file = "D:/Proteomics/Normal/NormalPrj/RData/survData.20240327.RData")

# NAT.PS
load(file = "D:/Proteomics/RData/consensus.Results.NAT_20240321.RData")
NAT.PS <- results.NAT[[2]]$consensusClass
names(NAT.PS) <- sapply(
  X = names(NAT.PS),
  FUN = function(x)
    strsplit(x, "_")[[1]][1]
)

# Tumor.PS
load(file = "D:/Proteomics/RData/consensus.Results.Tumor_20240321.RData")
Tumor.PS <- results.Tumor[[2]]$consensusClass
names(Tumor.PS) <- sapply(
  X = names(Tumor.PS),
  FUN = function(x)
    strsplit(x, "_")[[1]][1]
)


conClass = NAT.PS
survData.124 = survData[names(conClass), ]

## OS ---------
myData <- data.frame(
  NPS = conClass,
  pTNM = survData.124$TNM分期,
  status = survData.124$生存状态,
  time = survData.124$`生存时间（日）`
)

subtype.fit <- coxph(Surv(time, status) ~ NPS + pTNM, data = myData)
lp.subtype <- predict(subtype.fit)

perf.lp.subtype <- tdrocc(
  x = lp.subtype,
  surv.time = survData.124$`生存时间（日）`,
  surv.event = survData.124$生存状态,
  time = 5 * 365,
  # max(survData[names(conClass),"生存时间（日）"]),
  cutpts = NA,
  na.rm = TRUE
)
# lines(x = 1 - perf.lp.subtype.train$spec, y = perf.lp.subtype.train$sens, type = "l", col = "#FF7F0E")
perf.lp.subtype$AUC
cindex.subtype <- concordance.index(lp.subtype, survData.124$`生存时间（日）`, survData.124$生存状态)$c.index

tAUC.subtype <- timeROC(
  T = survData.124$`生存时间（日）`,
  # time
  delta = survData.124$生存状态,
  # status
  marker = lp.subtype,
  # predictor
  cause = 1,
  # event of interest (not censored)
  weighting = "marginal",
  # uses KM estimator of censoring distribution
  times = c(1 * 365, 3 * 365, 5 * 365),
  ROC = TRUE,
  iid = TRUE
)                           # compute CI and p-values
tAUC.subtype.CI = confint(object = tAUC.subtype, level = 0.95)

# 1.3: conClass + TNM, cl
cl.subtype <- kmeans(lp.subtype, 3, iter.max = 100, nstart = 5)
centers.subtype <- sort(cl.subtype$centers)
th1_2.subtype <- (centers.subtype[1] + centers.subtype[2]) / 2
th2_3.subtype <- (centers.subtype[2] + centers.subtype[3]) / 2
risk.3cl.subtype <- rep(0, length = length(lp.subtype))
risk.3cl.subtype[which(lp.subtype < th1_2.subtype)] <- 1
risk.3cl.subtype[which(lp.subtype > th1_2.subtype &
                         lp.subtype < th2_3.subtype)] <- 2
risk.3cl.subtype[which(lp.subtype > th2_3.subtype)] <- 3

perf.subtype.3c <- tdrocc(
  x = risk.3cl.subtype,
  surv.time = survData.124$`生存时间（日）`,
  surv.event = survData.124$生存状态,
  time = 5 * 365,
  # max(survData[names(conClass),"生存时间（日）"]),
  cutpts = NA,
  na.rm = TRUE
)
# lines(x = 1 - perf.subtype.3c.train$spec, y = perf.subtype.3c.train$sens, type = "l", col = "#2CA02C")
perf.subtype.3c$AUC

# TNM
perf.TNM <- tdrocc(
  x = survData.124$TNM分期,
  surv.time = survData.124$`生存时间（日）`,
  surv.event = survData.124$生存状态,
  time = 5 * 365,
  # max(myData$time)*1.05,
  cutpts = NA,
  na.rm = TRUE
)
perf.TNM$AUC
cindex.TNM <- concordance.index(survData.124$TNM分期,
                                survData.124$`生存时间（日）`,
                                survData.124$生存状态)$c.index

plot(
  x = 1 - perf.TNM$spec,
  y = perf.TNM$sens,
  type = "l",
  col = "#00A087",
  xlab = "1 - specificity",
  ylab = "sensitivity",
  xlim = c(0, 1),
  ylim = c(0, 1),
  main = "5-year ROC curve, OS"
)
lines(
  x = c(0, 1),
  y = c(0, 1),
  lty = 3,
  col = "black"
)
lines(
  x = 1 - perf.lp.subtype$spec,
  y = perf.lp.subtype$sens,
  type = "l",
  col = "#FF7F0E"
)
lines(
  x = 1 - perf.subtype.3c$spec,
  y = perf.subtype.3c$sens,
  type = "l",
  col = "#3C5488FF"
)
legend(
  "bottomright",
  c(
    paste0("pTNM (AUC=", round(perf.TNM$AUC, 3), ")"),
    paste0("NAT subtype + pTNM (AUC=", round(perf.lp.subtype$AUC, 3), ")"),
    paste0("NAT subtype + pTNM 3c (AUC=", round(perf.subtype.3c$AUC, 3), ")")
  ),
  bty = "n",
  lwd = 1,
  col = c("#00A087", "#FF7F0E", "#3C5488FF")
)


## time-dependent ROC curve
timeSeq <- unique(sort(survData.124$`生存时间（日）`[survData.124$生存状态 == 1]))
aucSeq.pTNM <- rep(0, length = length(timeSeq))
aucSeq.NPS <- rep(0, length = length(timeSeq))
aucSeq.NPS3c <- rep(0, length = length(timeSeq))
for (i in 1:length(timeSeq)) {
  print(i)
  perf.pTNM <- tdrocc(
    x = survData.124$TNM分期,
    surv.time = survData.124$`生存时间（日）`,
    surv.event = survData.124$生存状态,
    time = timeSeq[i],
    cutpts = NA,
    na.rm = TRUE
  )
  aucSeq.pTNM[i] <- perf.pTNM$AUC
  
  perf.NPS <- tdrocc(
    x = lp.subtype,
    surv.time = survData.124$`生存时间（日）`,
    surv.event = survData.124$生存状态,
    time = timeSeq[i],
    cutpts = NA,
    na.rm = TRUE
  )
  aucSeq.NPS[i] <- perf.NPS$AUC
  
  perf.NPS3c <- tdrocc(
    x = risk.3cl.subtype,
    surv.time = survData.124$`生存时间（日）`,
    surv.event = survData.124$生存状态,
    time = timeSeq[i],
    cutpts = NA,
    na.rm = TRUE
  )
  aucSeq.NPS3c[i] <- perf.NPS3c$AUC
}

plot(
  x = timeSeq,
  y = aucSeq.pTNM,
  type = "l",
  xlab = "Survival time in months",
  ylab = "time-dependent AUC",
  ylim = c(0, 1),
  lwd = 1.5,
  col = "#00A087",
  main = "Time-dependent ROC curve, OS"
)
lines(
  x = timeSeq,
  y = aucSeq.NPS,
  type = "l",
  lty = 1,
  lwd = 1.5,
  col = "#FF7F0E"
)
lines(
  x = timeSeq,
  y = aucSeq.NPS3c,
  type = "l",
  lty = 1,
  lwd = 1.5,
  col = "#3C5488FF"
)
legend(
  "bottomright",
  c("pTNM", "NAT subtype + pTNM", "NAT subtype + pTNM 3c"),
  bty = "n",
  lwd = 1,
  col = c("#00A087", "#FF7F0E", "#3C5488FF")
)


## DFS ---------
myData <- data.frame(
  NPS = conClass,
  pTNM = survData.124$TNM分期,
  status = survData.124$无瘤生存状态,
  time = survData.124$`无瘤生存时间（日）`
)

subtype.fit <- coxph(Surv(time, status) ~ NPS + pTNM, data = myData)
lp.subtype <- predict(subtype.fit)

perf.lp.subtype <- tdrocc(
  x = lp.subtype,
  surv.time = survData.124$`无瘤生存时间（日）`,
  surv.event = survData.124$无瘤生存状态,
  time = 5 * 365,
  # max(survData[names(conClass),"生存时间（日）"]),
  cutpts = NA,
  na.rm = TRUE
)
# lines(x = 1 - perf.lp.subtype.train$spec, y = perf.lp.subtype.train$sens, type = "l", col = "#FF7F0E")
perf.lp.subtype$AUC
cindex.subtype <- concordance.index(lp.subtype, survData.124$`无瘤生存时间（日）`, survData.124$无瘤生存状态)$c.index

tAUC.subtype <- timeROC(
  T = survData.124$`无瘤生存时间（日）`,
  # time
  delta = survData.124$无瘤生存状态,
  # status
  marker = lp.subtype,
  # predictor
  cause = 1,
  # event of interest (not censored)
  weighting = "marginal",
  times = c(1 * 365, 3 * 365, 5 * 365),
  ROC = TRUE,
  iid = TRUE
)                               # compute CI and p-values
tAUC.subtype.CI = confint(object = tAUC.subtype, level = 0.95)

# 1.3: conClass + TNM, cl
cl.subtype <- kmeans(lp.subtype, 3, iter.max = 100, nstart = 5)
centers.subtype <- sort(cl.subtype$centers)
th1_2.subtype <- (centers.subtype[1] + centers.subtype[2]) / 2
th2_3.subtype <- (centers.subtype[2] + centers.subtype[3]) / 2
risk.3cl.subtype <- rep(0, length = length(lp.subtype))
risk.3cl.subtype[which(lp.subtype < th1_2.subtype)] <- 1
risk.3cl.subtype[which(lp.subtype > th1_2.subtype &
                         lp.subtype < th2_3.subtype)] <- 2
risk.3cl.subtype[which(lp.subtype > th2_3.subtype)] <- 3

perf.subtype.3c <- tdrocc(
  x = risk.3cl.subtype,
  surv.time = survData.124$`无瘤生存时间（日）`,
  surv.event = survData.124$无瘤生存状态,
  time = 5 * 365,
  # max(survData[names(conClass),"生存时间（日）"]),
  cutpts = NA,
  na.rm = TRUE
)
# lines(x = 1 - perf.subtype.3c.train$spec, y = perf.subtype.3c.train$sens, type = "l", col = "#2CA02C")
perf.subtype.3c$AUC

# TNM
perf.TNM <- tdrocc(
  x = survData.124$TNM分期,
  surv.time = survData.124$`无瘤生存时间（日）`,
  surv.event = survData.124$无瘤生存状态,
  time = 5 * 365,
  # max(myData$time)*1.05,
  cutpts = NA,
  na.rm = TRUE
)
perf.TNM$AUC
cindex.TNM <- concordance.index(survData.124$TNM分期,
                                survData.124$`无瘤生存时间（日）`,
                                survData.124$无瘤生存状态)$c.index

plot(
  x = 1 - perf.TNM$spec,
  y = perf.TNM$sens,
  type = "l",
  col = "#00A087",
  xlab = "1 - specificity",
  ylab = "sensitivity",
  xlim = c(0, 1),
  ylim = c(0, 1),
  main = "5-year ROC curve, DFS"
)
lines(
  x = c(0, 1),
  y = c(0, 1),
  lty = 3,
  col = "black"
)
lines(
  x = 1 - perf.lp.subtype$spec,
  y = perf.lp.subtype$sens,
  type = "l",
  col = "#FF7F0E"
)
lines(
  x = 1 - perf.subtype.3c$spec,
  y = perf.subtype.3c$sens,
  type = "l",
  col = "#3C5488FF"
)
legend(
  "bottomright",
  c(
    paste0("pTNM (AUC=", round(perf.TNM$AUC, 3), ")"),
    paste0("NAT subtype + pTNM (AUC=", round(perf.lp.subtype$AUC, 3), ")"),
    paste0("NAT subtype + pTNM 3c (AUC=", round(perf.subtype.3c$AUC, 3), ")")
  ),
  bty = "n",
  lwd = 1,
  col = c("#00A087", "#FF7F0E", "#3C5488FF")
)


## time-dependent ROC curve
timeSeq <- unique(sort(survData.124$`无瘤生存时间（日）`[survData.124$无瘤生存状态 == 1]))
aucSeq.pTNM <- rep(0, length = length(timeSeq))
aucSeq.NPS <- rep(0, length = length(timeSeq))
aucSeq.NPS3c <- rep(0, length = length(timeSeq))
for (i in 1:length(timeSeq)) {
  print(i)
  perf.pTNM <- tdrocc(
    x = survData.124$TNM分期,
    surv.time = survData.124$`无瘤生存时间（日）`,
    surv.event = survData.124$无瘤生存状态,
    time = timeSeq[i],
    cutpts = NA,
    na.rm = TRUE
  )
  aucSeq.pTNM[i] <- perf.pTNM$AUC
  
  perf.NPS <- tdrocc(
    x = lp.subtype,
    surv.time = survData.124$`无瘤生存时间（日）`,
    surv.event = survData.124$无瘤生存状态,
    time = timeSeq[i],
    cutpts = NA,
    na.rm = TRUE
  )
  aucSeq.NPS[i] <- perf.NPS$AUC
  
  perf.NPS3c <- tdrocc(
    x = risk.3cl.subtype,
    surv.time = survData.124$`无瘤生存时间（日）`,
    surv.event = survData.124$无瘤生存状态,
    time = timeSeq[i],
    cutpts = NA,
    na.rm = TRUE
  )
  aucSeq.NPS3c[i] <- perf.NPS3c$AUC
}

plot(
  x = timeSeq,
  y = aucSeq.pTNM,
  type = "l",
  xlab = "Survival time in months",
  ylab = "time-dependent AUC",
  ylim = c(0, 1),
  lwd = 1.5,
  col = "#00A087",
  main = "Time-dependent ROC curve, DFS"
)
lines(
  x = timeSeq,
  y = aucSeq.NPS,
  type = "l",
  lty = 1,
  lwd = 1.5,
  col = "#FF7F0E"
)
lines(
  x = timeSeq,
  y = aucSeq.NPS3c,
  type = "l",
  lty = 1,
  lwd = 1.5,
  col = "#3C5488FF"
)
legend(
  "bottomright",
  c("pTNM", "NAT subtype + pTNM", "NAT subtype + pTNM 3c"),
  bty = "n",
  lwd = 1,
  col = c("#00A087", "#FF7F0E", "#3C5488FF")
)


# **************** NAT subtype + Tumor subtype + pTNM ************** ------------
library("survcomp")
library("survival")
library("survminer")
library("timeROC")

# Load survival data
load(file = "D:/Proteomics/Normal/NormalPrj/RData/survData.20240327.RData")

# NAT.PS
load(file = "D:/Proteomics/RData/consensus.Results.NAT_20240321.RData")
NAT.PS <- results.NAT[[2]]$consensusClass
names(NAT.PS) <- sapply(
  X = names(NAT.PS),
  FUN = function(x)
    strsplit(x, "_")[[1]][1]
)

# Tumor.PS
load(file = "D:/Proteomics/RData/consensus.Results.Tumor_20240321.RData")
Tumor.PS <- results.Tumor[[2]]$consensusClass
names(Tumor.PS) <- sapply(
  X = names(Tumor.PS),
  FUN = function(x)
    strsplit(x, "_")[[1]][1]
)

conClass = NAT.PS
survData.124 = survData[names(conClass), ]

## OS ---------
myData <- data.frame(
  NPS = NAT.PS,
  TPS = Tumor.PS,
  pTNM = survData.124$TNM分期,
  status = survData.124$生存状态,
  time = survData.124$`生存时间（日）`
)

# NAT subtype
NPS.fit <- coxph(Surv(time, status) ~ NPS + pTNM, data = myData)
lp.NPS <- predict(NPS.fit)

perf.lp.NPS <- tdrocc(
  x = lp.NPS,
  surv.time = survData.124$`生存时间（日）`,
  surv.event = survData.124$生存状态,
  time = 5 * 365,
  # max(survData[names(conClass),"生存时间（日）"]),
  cutpts = NA,
  na.rm = TRUE
)
# lines(x = 1 - perf.lp.subtype.train$spec, y = perf.lp.subtype.train$sens, type = "l", col = "#FF7F0E")
perf.lp.NPS$AUC
cindex.NPS <- concordance.index(lp.NPS, survData.124$`生存时间（日）`, survData.124$生存状态)$c.index

tAUC.NPS <- timeROC(
  T = survData.124$`生存时间（日）`,
  # time
  delta = survData.124$生存状态,
  # status
  marker = lp.NPS,
  # predictor
  cause = 1,
  # event of interest (not censored)
  weighting = "marginal",
  # uses KM estimator of censoring distribution
  times = c(1 * 365, 3 * 365, 5 * 365),
  ROC = TRUE,
  iid = TRUE
)                           # compute CI and p-values
tAUC.NPS.CI = confint(object = tAUC.NPS, level = 0.95)

# 1.3: conClass + TNM, cl
cl.NPS <- kmeans(lp.NPS, 3, iter.max = 100, nstart = 5)
centers.NPS <- sort(cl.NPS$centers)
th1_2.NPS <- (centers.NPS[1] + centers.NPS[2]) / 2
th2_3.NPS <- (centers.NPS[2] + centers.NPS[3]) / 2
risk.3cl.NPS <- rep(0, length = length(lp.NPS))
risk.3cl.NPS[which(lp.NPS < th1_2.NPS)] <- 1
risk.3cl.NPS[which(lp.NPS > th1_2.NPS & lp.NPS < th2_3.NPS)] <- 2
risk.3cl.NPS[which(lp.NPS > th2_3.NPS)] <- 3

perf.NPS.3c <- tdrocc(
  x = risk.3cl.NPS,
  surv.time = survData.124$`生存时间（日）`,
  surv.event = survData.124$生存状态,
  time = 5 * 365,
  # max(survData[names(conClass),"生存时间（日）"]),
  cutpts = NA,
  na.rm = TRUE
)
# lines(x = 1 - perf.NPS.3c.train$spec, y = perf.NPS.3c.train$sens, type = "l", col = "#2CA02C")
perf.NPS.3c$AUC


# Tumor subtype
TPS.fit <- coxph(Surv(time, status) ~ TPS + pTNM, data = myData)
lp.TPS <- predict(TPS.fit)

perf.lp.TPS <- tdrocc(
  x = lp.TPS,
  surv.time = survData.124$`生存时间（日）`,
  surv.event = survData.124$生存状态,
  time = 5 * 365,
  # max(survData[names(conClass),"生存时间（日）"]),
  cutpts = NA,
  na.rm = TRUE
)
# lines(x = 1 - perf.lp.subtype.train$spec, y = perf.lp.subtype.train$sens, type = "l", col = "#FF7F0E")
perf.lp.TPS$AUC
cindex.TPS <- concordance.index(lp.TPS, survData.124$`生存时间（日）`, survData.124$生存状态)$c.index

tAUC.TPS <- timeROC(
  T = survData.124$`生存时间（日）`,
  # time
  delta = survData.124$生存状态,
  # status
  marker = lp.TPS,
  # predictor
  cause = 1,
  # event of interest (not censored)
  weighting = "marginal",
  # uses KM estimator of censoring distribution
  times = c(1 * 365, 3 * 365, 5 * 365),
  ROC = TRUE,
  iid = TRUE
)                           # compute CI and p-values
tAUC.TPS.CI = confint(object = tAUC.TPS, level = 0.95)

# 1.3: conClass + TNM, cl
cl.TPS <- kmeans(lp.TPS, 3, iter.max = 100, nstart = 5)
centers.TPS <- sort(cl.TPS$centers)
th1_2.TPS <- (centers.TPS[1] + centers.TPS[2]) / 2
th2_3.TPS <- (centers.TPS[2] + centers.TPS[3]) / 2
risk.3cl.TPS <- rep(0, length = length(lp.TPS))
risk.3cl.TPS[which(lp.TPS < th1_2.TPS)] <- 1
risk.3cl.TPS[which(lp.TPS > th1_2.TPS & lp.TPS < th2_3.TPS)] <- 2
risk.3cl.TPS[which(lp.TPS > th2_3.TPS)] <- 3

perf.TPS.3c <- tdrocc(
  x = risk.3cl.TPS,
  surv.time = survData.124$`生存时间（日）`,
  surv.event = survData.124$生存状态,
  time = 5 * 365,
  # max(survData[names(conClass),"生存时间（日）"]),
  cutpts = NA,
  na.rm = TRUE
)
# lines(x = 1 - perf.TPS.3c.train$spec, y = perf.TPS.3c.train$sens, type = "l", col = "#2CA02C")
perf.TPS.3c$AUC

# TNM
perf.TNM <- tdrocc(
  x = survData.124$TNM分期,
  surv.time = survData.124$`生存时间（日）`,
  surv.event = survData.124$生存状态,
  time = 5 * 365,
  # max(myData$time)*1.05,
  cutpts = NA,
  na.rm = TRUE
)
perf.TNM$AUC
cindex.TNM <- concordance.index(survData.124$TNM分期,
                                survData.124$`生存时间（日）`,
                                survData.124$生存状态)$c.index

plot(
  x = 1 - perf.TNM$spec,
  y = perf.TNM$sens,
  type = "l",
  col = "#00A087",
  xlab = "1 - specificity",
  ylab = "sensitivity",
  xlim = c(0, 1),
  ylim = c(0, 1),
  bty = "l",
  main = "5-year ROC curve, OS"
)
lines(
  x = c(0, 1),
  y = c(0, 1),
  lty = 3,
  col = "red"
)
lines(
  x = 1 - perf.lp.NPS$spec,
  y = perf.lp.NPS$sens,
  type = "l",
  col = "#FF7F0E"
)
lines(
  x = 1 - perf.NPS.3c$spec,
  y = perf.NPS.3c$sens,
  type = "l",
  col = "#3C5488FF"
)
# lines(x = 1 - perf.lp.TPS$spec, y = perf.lp.TPS$sens, type = "l", col = "#FF7F0E")
lines(
  x = 1 - perf.TPS.3c$spec,
  y = perf.TPS.3c$sens,
  type = "l",
  col = "#2CA02C"
)
legend(
  "bottomright",
  c(
    paste0("pTNM (AUC=", round(perf.TNM$AUC, 3), ")"),
    paste0("NAT subtype + pTNM (AUC=", round(perf.lp.NPS$AUC, 3), ")"),
    paste0("NAT subtype + pTNM 3c (AUC=", round(perf.NPS.3c$AUC, 3), ")"),
    paste0("Tumor subtype + pTNM 3c (AUC=", round(perf.TPS.3c$AUC, 3), ")")
  ),
  bty = "n",
  lwd = 1,
  col = c("#00A087", "#FF7F0E", "#3C5488FF", "#2CA02C")
)


## time-dependent ROC curve
timeSeq <- unique(sort(survData.124$`生存时间（日）`[survData.124$生存状态 == 1]))
aucSeq.pTNM <- rep(0, length = length(timeSeq))
aucSeq.NPS <- rep(0, length = length(timeSeq))
aucSeq.NPS3c <- rep(0, length = length(timeSeq))
aucSeq.TPS3c <- rep(0, length = length(timeSeq))
for (i in 1:length(timeSeq)) {
  print(i)
  perf.pTNM <- tdrocc(
    x = survData.124$TNM分期,
    surv.time = survData.124$`生存时间（日）`,
    surv.event = survData.124$生存状态,
    time = timeSeq[i],
    cutpts = NA,
    na.rm = TRUE
  )
  aucSeq.pTNM[i] <- perf.pTNM$AUC
  
  perf.NPS <- tdrocc(
    x = lp.NPS,
    surv.time = survData.124$`生存时间（日）`,
    surv.event = survData.124$生存状态,
    time = timeSeq[i],
    cutpts = NA,
    na.rm = TRUE
  )
  aucSeq.NPS[i] <- perf.NPS$AUC
  
  perf.NPS3c <- tdrocc(
    x = risk.3cl.NPS,
    surv.time = survData.124$`生存时间（日）`,
    surv.event = survData.124$生存状态,
    time = timeSeq[i],
    cutpts = NA,
    na.rm = TRUE
  )
  aucSeq.NPS3c[i] <- perf.NPS3c$AUC
  
  perf.TPS3c <- tdrocc(
    x = risk.3cl.TPS,
    surv.time = survData.124$`生存时间（日）`,
    surv.event = survData.124$生存状态,
    time = timeSeq[i],
    cutpts = NA,
    na.rm = TRUE
  )
  aucSeq.TPS3c[i] <- perf.TPS3c$AUC
}

plot(
  x = timeSeq,
  y = aucSeq.pTNM,
  type = "l",
  xlab = "Survival time in months",
  ylab = "time-dependent AUC",
  ylim = c(0, 1),
  lwd = 1.5,
  bty = "l",
  col = "#00A087",
  main = "Time-dependent ROC curve, OS"
)
lines(
  x = timeSeq,
  y = aucSeq.NPS,
  type = "l",
  lty = 1,
  lwd = 1.5,
  col = "#FF7F0E"
)
lines(
  x = timeSeq,
  y = aucSeq.NPS3c,
  type = "l",
  lty = 1,
  lwd = 1.5,
  col = "#3C5488FF"
)
lines(
  x = timeSeq,
  y = aucSeq.TPS3c,
  type = "l",
  lty = 1,
  lwd = 1.5,
  col = "#2CA02C"
)
legend(
  "bottomright",
  c(
    "pTNM",
    "NAT subtype + pTNM",
    "NAT subtype + pTNM 3c",
    "Tumor subtype + pTNM 3c"
  ),
  bty = "n",
  lwd = 1,
  col = c("#00A087", "#FF7F0E", "#3C5488FF", "#2CA02C")
)

# markers + TNM survival analysis -- 3cl
subTypeData <- data.frame(risk = risk.3cl.NPS,
                          time = survData.124$`生存时间（日）`,
                          status = survData.124$生存状态)
print(survdiff(Surv(subTypeData[, "time"], subTypeData[, "status"]) ~ risk, data = subTypeData))
sdf <- survdiff(Surv(subTypeData[, "time"], subTypeData[, "status"]) ~ risk, data = subTypeData)
p <- 1 - pchisq(sdf$chisq, length(sdf$n) - 1)

# Plot survival curve
ggsurv <- ggsurvplot(
  fit = survfit(Surv(time, status) ~ risk, data = subTypeData),
  data = subTypeData,
  size = 1,
  # change line size
  palette = c("#00A087", "#F39B7F", "#DC0000"),
  # custom color palettes
  conf.int = FALSE,
  # Add confidence interval
  pval = FALSE,
  # Add p-value
  risk.table = TRUE,
  # Add risk table
  risk.table.col = "strata",
  # Risk table color by groups
  title = "OS, NAT subtype + pTNM 3c",
  xlab = "Survival time in days",
  # customize X axis label
  legend.labs = c("Low risk", "Medium risk", "High risk"),
  # legend labels
  risk.table.height = 0.25,
  # useful to change when multiple groups
  ggtheme = theme_classic()  # Change ggplot2 theme
)
ggsurv$plot <- ggsurv$plot + annotate(
  "text",
  x = 300,
  y = 0.1,
  label = paste0("p = ", format(
    p, scientific = TRUE, digit = 4
  )),
  size = 5
)
ggsurv


## DFS ---------
myData <- data.frame(
  NPS = NAT.PS,
  TPS = Tumor.PS,
  pTNM = survData.124$TNM分期,
  status = survData.124$无瘤生存状态,
  time = survData.124$`无瘤生存时间（日）`
)

# NAT subtype
NPS.fit <- coxph(Surv(time, status) ~ NPS + pTNM, data = myData)
lp.NPS <- predict(NPS.fit)

perf.lp.NPS <- tdrocc(
  x = lp.NPS,
  surv.time = survData.124$`无瘤生存时间（日）`,
  surv.event = survData.124$无瘤生存状态,
  time = 5 * 365,
  # max(survData[names(conClass),"生存时间（日）"]),
  cutpts = NA,
  na.rm = TRUE
)
# lines(x = 1 - perf.lp.subtype.train$spec, y = perf.lp.subtype.train$sens, type = "l", col = "#FF7F0E")
perf.lp.NPS$AUC
cindex.NPS <- concordance.index(lp.NPS, survData.124$`无瘤生存时间（日）`, survData.124$无瘤生存状态)$c.index

tAUC.NPS <- timeROC(
  T = survData.124$`无瘤生存时间（日）`,
  # time
  delta = survData.124$无瘤生存状态,
  # status
  marker = lp.NPS,
  # predictor
  cause = 1,
  # event of interest (not censored)
  weighting = "marginal",
  times = c(1 * 365, 3 * 365, 5 * 365),
  ROC = TRUE,
  iid = TRUE
)                              # compute CI and p-values
tAUC.NPS.CI = confint(object = tAUC.NPS, level = 0.95)

# 1.3: conClass + TNM, cl
cl.NPS <- kmeans(lp.NPS, 3, iter.max = 100, nstart = 5)
centers.NPS <- sort(cl.NPS$centers)
th1_2.NPS <- (centers.NPS[1] + centers.NPS[2]) / 2
th2_3.NPS <- (centers.NPS[2] + centers.NPS[3]) / 2
risk.3cl.NPS <- rep(0, length = length(lp.NPS))
risk.3cl.NPS[which(lp.NPS < th1_2.NPS)] <- 1
risk.3cl.NPS[which(lp.NPS > th1_2.NPS & lp.NPS < th2_3.NPS)] <- 2
risk.3cl.NPS[which(lp.NPS > th2_3.NPS)] <- 3

perf.NPS.3c <- tdrocc(
  x = risk.3cl.NPS,
  surv.time = survData.124$`无瘤生存时间（日）`,
  surv.event = survData.124$无瘤生存状态,
  time = 5 * 365,
  # max(survData[names(conClass),"生存时间（日）"]),
  cutpts = NA,
  na.rm = TRUE
)
# lines(x = 1 - perf.NPS.3c.train$spec, y = perf.NPS.3c.train$sens, type = "l", col = "#2CA02C")
perf.NPS.3c$AUC


# Tumor subtype
TPS.fit <- coxph(Surv(time, status) ~ TPS + pTNM, data = myData)
lp.TPS <- predict(TPS.fit)

perf.lp.TPS <- tdrocc(
  x = lp.TPS,
  surv.time = survData.124$`无瘤生存时间（日）`,
  surv.event = survData.124$无瘤生存状态,
  time = 5 * 365,
  # max(survData[names(conClass),"生存时间（日）"]),
  cutpts = NA,
  na.rm = TRUE
)
# lines(x = 1 - perf.lp.subtype.train$spec, y = perf.lp.subtype.train$sens, type = "l", col = "#FF7F0E")
perf.lp.TPS$AUC
cindex.TPS <- concordance.index(lp.TPS, survData.124$`无瘤生存时间（日）`, survData.124$无瘤生存状态)$c.index

tAUC.TPS <- timeROC(
  T = survData.124$`无瘤生存时间（日）`,
  # time
  delta = survData.124$无瘤生存状态,
  # status
  marker = lp.TPS,
  # predictor
  cause = 1,
  # event of interest (not censored)
  weighting = "marginal",
  times = c(1 * 365, 3 * 365, 5 * 365),
  ROC = TRUE,
  iid = TRUE
)                              # compute CI and p-values
tAUC.TPS.CI = confint(object = tAUC.TPS, level = 0.95)

# 1.3: conClass + TNM, cl
cl.TPS <- kmeans(lp.TPS, 3, iter.max = 100, nstart = 5)
centers.TPS <- sort(cl.TPS$centers)
th1_2.TPS <- (centers.TPS[1] + centers.TPS[2]) / 2
th2_3.TPS <- (centers.TPS[2] + centers.TPS[3]) / 2
risk.3cl.TPS <- rep(0, length = length(lp.TPS))
risk.3cl.TPS[which(lp.TPS < th1_2.TPS)] <- 1
risk.3cl.TPS[which(lp.TPS > th1_2.TPS & lp.TPS < th2_3.TPS)] <- 2
risk.3cl.TPS[which(lp.TPS > th2_3.TPS)] <- 3

perf.TPS.3c <- tdrocc(
  x = risk.3cl.TPS,
  surv.time = survData.124$`无瘤生存时间（日）`,
  surv.event = survData.124$无瘤生存状态,
  time = 5 * 365,
  # max(survData[names(conClass),"生存时间（日）"]),
  cutpts = NA,
  na.rm = TRUE
)
# lines(x = 1 - perf.TPS.3c.train$spec, y = perf.TPS.3c.train$sens, type = "l", col = "#2CA02C")
perf.TPS.3c$AUC

# TNM
perf.TNM <- tdrocc(
  x = survData.124$TNM分期,
  surv.time = survData.124$`无瘤生存时间（日）`,
  surv.event = survData.124$无瘤生存状态,
  time = 5 * 365,
  # max(myData$time)*1.05,
  cutpts = NA,
  na.rm = TRUE
)
perf.TNM$AUC
cindex.TNM <- concordance.index(survData.124$TNM分期,
                                survData.124$`无瘤生存时间（日）`,
                                survData.124$无瘤生存状态)$c.index

plot(
  x = 1 - perf.TNM$spec,
  y = perf.TNM$sens,
  type = "l",
  col = "#00A087",
  xlab = "1 - specificity",
  ylab = "sensitivity",
  xlim = c(0, 1),
  ylim = c(0, 1),
  bty = "l",
  main = "5-year ROC curve, DFS"
)
lines(
  x = c(0, 1),
  y = c(0, 1),
  lty = 3,
  col = "red"
)
lines(
  x = 1 - perf.lp.NPS$spec,
  y = perf.lp.NPS$sens,
  type = "l",
  col = "#FF7F0E"
)
lines(
  x = 1 - perf.NPS.3c$spec,
  y = perf.NPS.3c$sens,
  type = "l",
  col = "#3C5488FF"
)
# lines(x = 1 - perf.lp.TPS$spec, y = perf.lp.TPS$sens, type = "l", col = "#FF7F0E")
lines(
  x = 1 - perf.TPS.3c$spec,
  y = perf.TPS.3c$sens,
  type = "l",
  col = "#2CA02C"
)
legend(
  "bottomright",
  c(
    paste0("pTNM (AUC=", round(perf.TNM$AUC, 3), ")"),
    paste0("NAT subtype + pTNM (AUC=", round(perf.lp.NPS$AUC, 3), ")"),
    paste0("NAT subtype + pTNM 3c (AUC=", round(perf.NPS.3c$AUC, 3), ")"),
    paste0("Tumor subtype + pTNM 3c (AUC=", round(perf.TPS.3c$AUC, 3), ")")
  ),
  bty = "n",
  lwd = 1,
  col = c("#00A087", "#FF7F0E", "#3C5488FF", "#2CA02C")
)


## time-dependent ROC curve
timeSeq <- unique(sort(survData.124$`无瘤生存时间（日）`[survData.124$无瘤生存状态 == 1]))
aucSeq.pTNM <- rep(0, length = length(timeSeq))
aucSeq.NPS <- rep(0, length = length(timeSeq))
aucSeq.NPS3c <- rep(0, length = length(timeSeq))
aucSeq.TPS3c <- rep(0, length = length(timeSeq))
for (i in 1:length(timeSeq)) {
  print(i)
  perf.pTNM <- tdrocc(
    x = survData.124$TNM分期,
    surv.time = survData.124$`无瘤生存时间（日）`,
    surv.event = survData.124$无瘤生存状态,
    time = timeSeq[i],
    cutpts = NA,
    na.rm = TRUE
  )
  aucSeq.pTNM[i] <- perf.pTNM$AUC
  
  perf.NPS <- tdrocc(
    x = lp.NPS,
    surv.time = survData.124$`无瘤生存时间（日）`,
    surv.event = survData.124$无瘤生存状态,
    time = timeSeq[i],
    cutpts = NA,
    na.rm = TRUE
  )
  aucSeq.NPS[i] <- perf.NPS$AUC
  
  perf.NPS3c <- tdrocc(
    x = risk.3cl.NPS,
    surv.time = survData.124$`无瘤生存时间（日）`,
    surv.event = survData.124$无瘤生存状态,
    time = timeSeq[i],
    cutpts = NA,
    na.rm = TRUE
  )
  aucSeq.NPS3c[i] <- perf.NPS3c$AUC
  
  perf.TPS3c <- tdrocc(
    x = risk.3cl.TPS,
    surv.time = survData.124$`无瘤生存时间（日）`,
    surv.event = survData.124$无瘤生存状态,
    time = timeSeq[i],
    cutpts = NA,
    na.rm = TRUE
  )
  aucSeq.TPS3c[i] <- perf.TPS3c$AUC
}

plot(
  x = timeSeq,
  y = aucSeq.pTNM,
  type = "l",
  xlab = "Survival time in months",
  ylab = "time-dependent AUC",
  ylim = c(0, 1),
  lwd = 1.5,
  bty = "l",
  col = "#00A087",
  main = "Time-dependent ROC curve, DFS"
)
lines(
  x = timeSeq,
  y = aucSeq.NPS,
  type = "l",
  lty = 1,
  lwd = 1.5,
  col = "#FF7F0E"
)
lines(
  x = timeSeq,
  y = aucSeq.NPS3c,
  type = "l",
  lty = 1,
  lwd = 1.5,
  col = "#3C5488FF"
)
lines(
  x = timeSeq,
  y = aucSeq.TPS3c,
  type = "l",
  lty = 1,
  lwd = 1.5,
  col = "#2CA02C"
)
legend(
  "bottomright",
  c(
    "pTNM",
    "NAT subtype + pTNM",
    "NAT subtype + pTNM 3c",
    "Tumor subtype + pTNM 3c"
  ),
  bty = "n",
  lwd = 1,
  col = c("#00A087", "#FF7F0E", "#3C5488FF", "#2CA02C")
)

# markers + TNM survival analysis -- 3cl
subTypeData <- data.frame(risk = risk.3cl.NPS,
                          time = survData.124$`无瘤生存时间（日）`,
                          status = survData.124$无瘤生存状态)
print(survdiff(Surv(subTypeData[, "time"], subTypeData[, "status"]) ~ risk, data = subTypeData))
sdf <- survdiff(Surv(subTypeData[, "time"], subTypeData[, "status"]) ~ risk, data = subTypeData)
p <- 1 - pchisq(sdf$chisq, length(sdf$n) - 1)

# Plot survival curve
ggsurv <- ggsurvplot(
  fit = survfit(Surv(time, status) ~ risk, data = subTypeData),
  data = subTypeData,
  size = 1,
  # change line size
  palette = c("#00A087", "#F39B7F", "#DC0000"),
  # custom color palettes
  conf.int = FALSE,
  # Add confidence interval
  pval = FALSE,
  # Add p-value
  risk.table = TRUE,
  # Add risk table
  risk.table.col = "strata",
  # Risk table color by groups
  title = "DFS, NAT subtype + pTNM 3c",
  xlab = "Survival time in days",
  # customize X axis label
  legend.labs = c("Low risk", "Medium risk", "High risk"),
  # legend labels
  risk.table.height = 0.25,
  # useful to change when multiple groups
  ggtheme = theme_classic()   # Change ggplot2 theme
)
ggsurv$plot <- ggsurv$plot + annotate(
  "text",
  x = 300,
  y = 0.1,
  label = paste0("p = ", format(
    p, scientific = TRUE, digit = 4
  )),
  size = 5
)
ggsurv


# ***** Immune analysis: xCell (30 cell types) *****------

## 1. xCell analysis---------
library(xCell)

# Load Protein-to-Gene mapping table
load(file = "D:/Proteomics/Normal/NormalPrj/RData/Protein_Gene.20230914.RData")

# Load protein expression profiles (Healthy + NAT + Tumor), without RUV2 correction
# Object expected: Healthy_NAT_Tumor.Log2.center
load(file = "D:/Proteomics/Normal/NormalPrj/RData/Healthy_NAT_Tumor.noCorrected.Log2.center.20230914.RData")

Healthy_NAT_Tumor.Log2.center

# Convert Protein IDs to gene symbols
Genes <- Protein_Gene[rownames(Healthy_NAT_Tumor.Log2.center), "Gene"]

# Keep rows with valid gene symbols and replace rownames with gene symbols
Healthy_NAT_Tumor.exp <- Healthy_NAT_Tumor.Log2.center[which(!is.na(Genes)), ]
rownames(Healthy_NAT_Tumor.exp) <- Genes[which(!is.na(Genes))]

# (Optional) Export expression matrix for xCell
# write.csv(Healthy_NAT_Tumor.exp,
#           file = "D:/Proteomics/Normal/NormalPrj/ResData/Healthy_NAT_Tumor.exp.forxCell.20240301.csv")

# Load the list of 30 cell types to be used in xCell
celltypes.30 <- read.csv(file = "D:/Proteomics/Normal/xCell Results/30 cell types.csv", header = TRUE)

# Compute xCell enrichment scores for specified cell types
Healthy_NAT_Tumor.scores.30 <- xCellAnalysis(
  expr = Healthy_NAT_Tumor.exp,
  rnaseq = FALSE,
  cell.types.use = celltypes.30$Cell.Types
)

# Add microenvironment scores (ImmuneScore, StromaScore, MicroenvironmentScore)
Healthy_NAT_Tumor.scores.30 <- microenvironmentScores(Healthy_NAT_Tumor.scores.30)

# Compute FDR-adjusted p-values for the chance that a cell type is NOT present in the mixture
Healthy_NAT_Tumor.p.30 <- xCellSignifcanceBetaDist(scores = Healthy_NAT_Tumor.scores.30, rnaseq = FALSE)

# Count the number of samples with p > 0.2 for each cell type
numOfnonSig.30 <- rep(0, nrow(Healthy_NAT_Tumor.p.30))
names(numOfnonSig.30) <- rownames(Healthy_NAT_Tumor.p.30)

for (i in 1:nrow(Healthy_NAT_Tumor.p.30)) {
  numOfnonSig.30[i] <- length(which(Healthy_NAT_Tumor.p.30[i, ] > 0.2))
}

# (Optional) Save xCell results
# save(Healthy_NAT_Tumor.scores.30, Healthy_NAT_Tumor.p.30,
#      file = "D:/Proteomics/Normal/NormalPrj/RData/Healthy_NAT_Tumor.xCell.30.20240301.RData")

# Load saved xCell results (if already computed)
load(file = "D:/Proteomics/Normal/NormalPrj/RData/Healthy_NAT_Tumor.xCell.30.20240301.RData")

### 1.1 Export xCell scores with renamed samples ---------
library(readxl)

# Read sample information table and create sample ID -> numeric index mapping
Prots.tb <- read_excel(path = "D:/Proteomics/Results/20191212汇总/Figure 汇总/Manuscript20201018/submitted5/Supplementary table 1.xlsx", sheet = 2)
sampleID <- Prots.tb$`Patient ID`

sample.df <- data.frame(sampleID = sampleID, NO = 1:124)
rownames(sample.df) <- sampleID

sampleName <- colnames(Healthy_NAT_Tumor.scores.30)

# Rename NAT samples: columns 21:144
for (i in 21:144) {
  name.cur <- sampleName[i]
  ID.cur <- strsplit(name.cur, "_")[[1]][1]
  sampleName[i] <- paste0(sample.df[ID.cur, "NO"], "_N")
}

# Rename Tumor samples: columns 145:268
for (i in 145:268) {
  name.cur <- sampleName[i]
  ID.cur <- strsplit(name.cur, "_")[[1]][1]
  sampleName[i] <- paste0(sample.df[ID.cur, "NO"], "_T")
}

Healthy_NAT_Tumor.scores.30.newname <- Healthy_NAT_Tumor.scores.30
colnames(Healthy_NAT_Tumor.scores.30.newname) <- sampleName

# (Optional) Export renamed xCell score matrix
# write.csv(Healthy_NAT_Tumor.scores.30.newname,
#           file = "D:/Proteomics/Normal/xCell Results/Healthy_NAT_Tumor.scores.30.20240712.csv")

### 1.2 xCell results heatmap --------
library(pheatmap)

load(file = "D:/Proteomics/Normal/NormalPrj/RData/Healthy_NAT_Tumor.xCell.30.20240301.RData")

# Use the first 30 rows (cell types) for heatmap
d <- Healthy_NAT_Tumor.scores.30[1:30, ]
d <- t(scale(t(d)))  # row-wise scaling

bk <- c(seq(min(d), -0.01, by = 0.01), seq(0, max(d), by = 0.01))
mycolor <- c(
  colorRampPalette(colors = "blue")(length(which(bk < -2))),
  colorRampPalette(colors = c("blue", "white"))(length(which(bk >= -2 &
                                                               bk < 0))),
  colorRampPalette(colors = c("white", "red"))(length(which(bk >= 0 &
                                                              bk < 2))),
  colorRampPalette(colors = c("red"))(length(which(bk >= 2)))
)

annotation_col <- data.frame(Type = factor(c(
  rep("Healthy", length = 20),
  rep("NAT", length = 124),
  rep("Tumor", length = 124)
), levels = c("Healthy", "NAT", "Tumor")))
rownames(annotation_col) <- colnames(d)

ann_colors <- list(Type = c(
  Healthy = "#00A087FF",
  NAT = "#3C5488FF",
  Tumor = "#E64B35FF"
))

ph <- pheatmap(
  d,
  annotation_col = annotation_col,
  annotation_row = NA,
  annotation_colors = ann_colors,
  scale = "none",
  show_rownames = TRUE,
  show_colnames = FALSE,
  color = mycolor,
  cluster_rows = TRUE,
  cluster_cols = FALSE,
  main = NA,
  fontsize = 8,
  fontsize_row = 6,
  fontsize_col = 2
)

## 2. Consensus clustering ------
library(ConsensusClusterPlus)
library(cluster)
library(ggsci)
library(ggplot2)

load(file = "D:/Proteomics/Normal/NormalPrj/RData/Healthy_NAT_Tumor.xCell.30.20240301.RData")

NAT.scores <- Healthy_NAT_Tumor.scores.30[, 21:144]
Tumor.scores <- Healthy_NAT_Tumor.scores.30[, 145:268]

### 2.1 NAT: xCell 30 cell types, k-means, Euclidean distance -----
title <- "D:/Proteomics/Normal/NormalPrj/ConsensusClusterPlus/Healthy-NAT-xCell-30-km-euclidean"

CC.NAT.xCell.km.eu <- ConsensusClusterPlus(
  d = NAT.scores[1:30, ],
  maxK = 6,
  reps = 1000,
  pItem = 0.8,
  pFeature = 1,
  title = title,
  clusterAlg = "km",
  distance = "euclidean",
  plot = "pdf"
)

# Save consensus clustering results
# save(CC.NAT.xCell.km.eu,
#      file = "D:/Proteomics/Normal/NormalPrj/RData/CC.Healthy.NAT.xCell.30.km.eu.20240301.RData")

# Load saved results (if already computed)
load(file = "D:/Proteomics/Normal/NormalPrj/RData/CC.Healthy.NAT.xCell.30.km.eu.20240301.RData")

# Compute silhouette widths for k = 2..6
si.NAT.xCell.km.eu <- rep(0, length = 5)

# k = 2
si <- silhouette(
  x = CC.NAT.xCell.km.eu[[2]]$consensusClass,
  dmatrix = 1 - CC.NAT.xCell.km.eu[[2]]$consensusMatrix
)
si.NAT.xCell.km.eu[1] <- mean(si[, 3])
plot(si, col = c("#1F77B4", "#FF7F0E"))

# k = 3
si <- silhouette(
  x = CC.NAT.xCell.km.eu[[3]]$consensusClass,
  dmatrix = 1 - CC.NAT.xCell.km.eu[[3]]$consensusMatrix
)
si.NAT.xCell.km.eu[2] <- mean(si[, 3])
plot(si,
     col = c("#1F77B4", "#FF7F0E", "#E377C2"),
     main = "CC.NAT.xCell.km.eu k=3")

# k = 4
si <- silhouette(
  x = CC.NAT.xCell.km.eu[[4]]$consensusClass,
  dmatrix = 1 - CC.NAT.xCell.km.eu[[4]]$consensusMatrix
)
si.NAT.xCell.km.eu[3] <- mean(si[, 3])
plot(si, col = c("#1F77B4", "#FF7F0E", "#E377C2", "#BCBD22"))

# k = 5
si <- silhouette(
  x = CC.NAT.xCell.km.eu[[5]]$consensusClass,
  dmatrix = 1 - CC.NAT.xCell.km.eu[[5]]$consensusMatrix
)
si.NAT.xCell.km.eu[4] <- mean(si[, 3])
plot(si, col = c("#1F77B4", "#FF7F0E", "#E377C2", "#BCBD22", "#17BECF"))

# k = 6
si <- silhouette(
  x = CC.NAT.xCell.km.eu[[6]]$consensusClass,
  dmatrix = 1 - CC.NAT.xCell.km.eu[[6]]$consensusMatrix
)
si.NAT.xCell.km.eu[5] <- mean(si[, 3])
plot(si,
     col = c(
       "#1F77B4",
       "#FF7F0E",
       "#E377C2",
       "#BCBD22",
       "#17BECF",
       "#8C564B"
     ))

si.NAT.xCell.km.eu

# Plot silhouette width vs k
da <- data.frame(si = si.NAT.xCell.km.eu, k = 2:6)

p <- ggplot(da, aes(x = k, y = si))
p + geom_point() +
  geom_line() +
  ylim(0.3, 1) +
  labs(x = "k", y = "Silhouette width") +
  ggtitle("si.NAT.xCell.km.eu") +
  theme_classic() +
  theme(
    axis.title.x = element_text(size = 7),
    axis.title.y = element_text(size = 7),
    axis.text.x = element_text(size = 6),
    axis.text.y = element_text(size = 6),
    title = element_text(size = 7),
    legend.text = element_text(size = 7)
  )

# Cell types: survival analysis (Cox regression)
library(survival)

load(file = "D:/Proteomics/Normal/NormalPrj/RData/CC.Healthy.NAT.xCell.30.km.eu.20240301.RData")

NAT.scores <- Healthy_NAT_Tumor.scores.30[, 21:144]
Tumor.scores <- Healthy_NAT_Tumor.scores.30[, 145:268]

# Keep only patient IDs (remove suffix after "_")
colnames(NAT.scores) <- sapply(colnames(NAT.scores), function(x)
  strsplit(x, "_")[[1]][1])
colnames(Tumor.scores) <- sapply(colnames(Tumor.scores), function(x)
  strsplit(x, "_")[[1]][1])

# Load survival data
load(file = "D:/Proteomics/Normal/NormalPrj/RData/survData.20240327.RData")

# 3.1 NAT: univariate Cox regression for each cell type
proteinCoxZP <- matrix(0, nrow = nrow(NAT.scores), ncol = 5)
rownames(proteinCoxZP) <- rownames(NAT.scores)
colnames(proteinCoxZP) <- c("cox.z", "cox.P", "HR", "lower", "upper")

for (i in 1:nrow(NAT.scores)) {
  # Build data frame for Cox model
  data.i <- data.frame(proteinExp = NAT.scores[i, ],
                       status = survData[colnames(NAT.scores), "生存状态"],
                       time = survData[colnames(NAT.scores), "生存时间（日）"])
  
  res.coxph <- coxph(Surv(time, status) ~ proteinExp, data = data.i)
  proteinCoxZP[i, c("HR", "cox.z", "cox.P")] <- summary(res.coxph)$coefficients[c(2, 4, 5)]
  proteinCoxZP[i, c("lower", "upper")] <- exp(confint(res.coxph))
}

NAT.CoxZP <- proteinCoxZP
write.csv(NAT.CoxZP, file = "D:/Proteomics/Normal/xCell Results/NAT.CoxZP.20240423.csv")

# 3.2 Tumor: univariate Cox regression for each cell type
proteinCoxZP <- matrix(0, nrow = nrow(Tumor.scores), ncol = 5)
rownames(proteinCoxZP) <- rownames(Tumor.scores)
colnames(proteinCoxZP) <- c("cox.z", "cox.P", "HR", "lower", "upper")

for (i in 1:nrow(Tumor.scores)) {
  # Build data frame for Cox model
  data.i <- data.frame(proteinExp = Tumor.scores[i, ],
                       status = survData[colnames(Tumor.scores), "生存状态"],
                       time = survData[colnames(Tumor.scores), "生存时间（日）"])
  
  res.coxph <- coxph(Surv(time, status) ~ proteinExp, data = data.i)
  proteinCoxZP[i, c("HR", "cox.z", "cox.P")] <- summary(res.coxph)$coefficients[c(2, 4, 5)]
  proteinCoxZP[i, c("lower", "upper")] <- exp(confint(res.coxph))
}

Tumor.CoxZP <- proteinCoxZP

# (Optional) Export tumor Cox results
# write.csv(Tumor.CoxZP, file = "D:/Proteomics/Normal/xCell Results/Tumor.CoxZP.20240423.csv")

### 2.2 Tumor: xCell 30 cell types, k-means, Euclidean distance ------
# Note: Spearman distance usually requires centering, while Pearson/Euclidean do not (as commented in original code).

title <- "D:/Proteomics/Normal/NormalPrj/ConsensusClusterPlus/Healthy-Tumor-xCell-30-km-euclidean"
CC.Tumor.xCell.km.eu <- ConsensusClusterPlus(
  d = Tumor.scores[1:30, ],
  maxK = 6,
  reps = 1000,
  pItem = 0.8,
  pFeature = 1,
  title = title,
  clusterAlg = "km",
  distance = "euclidean",
  # seed = 1262118388.71279,
  plot = "pdf"
)

# (Optional) Save results
# save(CC.Tumor.xCell.km.eu,
#      file = "D:/Proteomics/Normal/NormalPrj/RData/CC.Healthy.Tumor.xCell.30.km.eu.20240301.RData")

# Silhouette analysis for k = 2..6
si.Tumor.xCell.km.eu <- rep(0, length = 5)

# k = 2
si <- silhouette(
  x = CC.Tumor.xCell.km.eu[[2]]$consensusClass,
  dmatrix = 1 - CC.Tumor.xCell.km.eu[[2]]$consensusMatrix
)
si.Tumor.xCell.km.eu[1] <- mean(si[, 3])
plot(si, col = c("#1F77B4", "#FF7F0E"))  # with cluster-wise coloring

# k = 3
si <- silhouette(
  x = CC.Tumor.xCell.km.eu[[3]]$consensusClass,
  dmatrix = 1 - CC.Tumor.xCell.km.eu[[3]]$consensusMatrix
)
si.Tumor.xCell.km.eu[2] <- mean(si[, 3])
plot(si,
     col = c("#1F77B4", "#FF7F0E", "#E377C2"),
     main = "CC.Tumor.xCell.km.eu k=3")

# k = 4
si <- silhouette(
  x = CC.Tumor.xCell.km.eu[[4]]$consensusClass,
  dmatrix = 1 - CC.Tumor.xCell.km.eu[[4]]$consensusMatrix
)
si.Tumor.xCell.km.eu[3] <- mean(si[, 3])
plot(si, col = c("#1F77B4", "#FF7F0E", "#E377C2", "#BCBD22"))

# k = 5
si <- silhouette(
  x = CC.Tumor.xCell.km.eu[[5]]$consensusClass,
  dmatrix = 1 - CC.Tumor.xCell.km.eu[[5]]$consensusMatrix
)
si.Tumor.xCell.km.eu[4] <- mean(si[, 3])
plot(si, col = c("#1F77B4", "#FF7F0E", "#E377C2", "#BCBD22", "#17BECF"))

# k = 6
si <- silhouette(
  x = CC.Tumor.xCell.km.eu[[6]]$consensusClass,
  dmatrix = 1 - CC.Tumor.xCell.km.eu[[6]]$consensusMatrix
)
si.Tumor.xCell.km.eu[5] <- mean(si[, 3])
plot(si,
     col = c(
       "#1F77B4",
       "#FF7F0E",
       "#E377C2",
       "#BCBD22",
       "#17BECF",
       "#8C564B"
     ))

si.Tumor.xCell.km.eu

# Plot silhouette width vs k
da <- data.frame(si = si.Tumor.xCell.km.eu, k = 2:6)

p <- ggplot(da, aes(x = k, y = si))
p + geom_point() +
  geom_line() +
  ylim(0.3, 1) +
  labs(x = "k", y = "Silhouette width") +
  ggtitle("si.Tumor.xCell.km.eu") +
  theme_classic() +
  theme(
    axis.title.x = element_text(size = 7),
    axis.title.y = element_text(size = 7),
    axis.text.x = element_text(size = 6),
    axis.text.y = element_text(size = 6),
    title = element_text(size = 7),
    legend.text = element_text(size = 7)
  )


### 2.3 Combined (Healthy + NAT + Tumor): xCell 30 cell types, k-means, Euclidean distance -------
library(ConsensusClusterPlus)
library(cluster)
library(ggsci)
library(ggplot2)

load(file = "D:/Proteomics/Normal/NormalPrj/RData/Healthy_NAT_Tumor.xCell.30.20240301.RData")

title <- "D:/Proteomics/Normal/NormalPrj/ConsensusClusterPlus/Healthy-NAT—Tumor-xCell-30-km-euclidean"
CC.xCell.km.eu <- ConsensusClusterPlus(
  d = Healthy_NAT_Tumor.scores.30[1:30, ],
  maxK = 6,
  reps = 1000,
  pItem = 0.8,
  pFeature = 1,
  title = title,
  clusterAlg = "km",
  distance = "euclidean",
  # seed = 1262118388.71279,
  plot = "pdf"
)

# (Optional) Save and/or load results
# save(CC.xCell.km.eu,
#      file = "D:/Proteomics/Normal/NormalPrj/RData/CC.Healthy.NAT.Tumor.xCell.30.km.eu.20260128.RData")
load(file = "D:/Proteomics/Normal/NormalPrj/RData/CC.Healthy.NAT.Tumor.xCell.30.km.eu.20260128.RData")

# Silhouette analysis for k = 2..6
si.xCell.km.eu <- rep(0, length = 5)

# k = 2
si <- silhouette(
  x = CC.xCell.km.eu[[2]]$consensusClass,
  dmatrix = 1 - CC.xCell.km.eu[[2]]$consensusMatrix
)
si.xCell.km.eu[1] <- mean(si[, 3])
plot(si, col = c("#1F77B4", "#FF7F0E"))

# k = 3
si <- silhouette(
  x = CC.xCell.km.eu[[3]]$consensusClass,
  dmatrix = 1 - CC.xCell.km.eu[[3]]$consensusMatrix
)
si.xCell.km.eu[2] <- mean(si[, 3])
plot(si,
     col = c("#1F77B4", "#FF7F0E", "#E377C2"),
     main = "CC.xCell.km.eu k=3")

# k = 4
si <- silhouette(
  x = CC.xCell.km.eu[[4]]$consensusClass,
  dmatrix = 1 - CC.xCell.km.eu[[4]]$consensusMatrix
)
si.xCell.km.eu[3] <- mean(si[, 3])
plot(si, col = c("#1F77B4", "#FF7F0E", "#E377C2", "#BCBD22"))

# k = 5
si <- silhouette(
  x = CC.xCell.km.eu[[5]]$consensusClass,
  dmatrix = 1 - CC.xCell.km.eu[[5]]$consensusMatrix
)
si.xCell.km.eu[4] <- mean(si[, 3])
plot(si, col = c("#1F77B4", "#FF7F0E", "#E377C2", "#BCBD22", "#17BECF"))

# k = 6
si <- silhouette(
  x = CC.xCell.km.eu[[6]]$consensusClass,
  dmatrix = 1 - CC.xCell.km.eu[[6]]$consensusMatrix
)
si.xCell.km.eu[5] <- mean(si[, 3])
plot(si,
     col = c(
       "#1F77B4",
       "#FF7F0E",
       "#E377C2",
       "#BCBD22",
       "#17BECF",
       "#8C564B"
     ))

si.xCell.km.eu

# Plot silhouette width vs k
da <- data.frame(si = si.xCell.km.eu, k = 2:6)

p <- ggplot(da, aes(x = k, y = si))
p + geom_point() +
  geom_line() +
  ylim(0.3, 1) +
  labs(x = "k", y = "Silhouette width") +
  ggtitle("si.xCell.km.eu") +
  theme_classic() +
  theme(
    axis.title.x = element_text(size = 7),
    axis.title.y = element_text(size = 7),
    axis.text.x = element_text(size = 6),
    axis.text.y = element_text(size = 6),
    title = element_text(size = 7),
    legend.text = element_text(size = 7)
  )


### 2.4 Define NAT/Tumor subgroups from proteomics-based consensus clustering (k = 2) ------
# NAT proteomics subtypes
load(file = "D:/Proteomics/RData/consensus.Results.NAT_20240321.RData")
NAT.PS <- results.NAT[[2]]$consensusClass

NAT1 <- names(NAT.PS)[which(NAT.PS == 1)]
NAT2 <- names(NAT.PS)[which(NAT.PS == 2)]

# Tumor proteomics subtypes
load(file = "D:/Proteomics/RData/consensus.Results.Tumor_20240321.RData")
Tumor.PS <- results.Tumor[[2]]$consensusClass

Tumor1 <- names(Tumor.PS)[which(Tumor.PS == 1)]
Tumor2 <- names(Tumor.PS)[which(Tumor.PS == 2)]

# Healthy sample names
# NOTE: In your original code: Healthy.names = colnames(Healthy.scores)
# Please ensure Healthy.scores exists earlier in the pipeline.
Healthy.names <- colnames(Healthy.scores)


### 2.5 Visualize consensus matrix (k = 2) with group annotations: ComplexHeatmap---------
library(ComplexHeatmap)
library(circlize)

cc2 <- CC.xCell.km.eu[[2]]
cons_mat <- cc2$consensusMatrix

# Ensure dimnames are present (use sample IDs from consensusClass)
sample_ids <- names(cc2$consensusClass)
rownames(cons_mat) <- sample_ids
colnames(cons_mat) <- sample_ids

# Assign sample group labels: Healthy / NAT1 / NAT2 / Tumor1 / Tumor2
group <- rep(NA, length(sample_ids))
names(group) <- sample_ids

group[sample_ids %in% Healthy.names] <- "Healthy"
group[sample_ids %in% NAT1]          <- "NAT1"
group[sample_ids %in% NAT2]          <- "NAT2"
group[sample_ids %in% Tumor1]        <- "Tumor1"
group[sample_ids %in% Tumor2]        <- "Tumor2"

# Hierarchical clustering on 1 - consensus index
hc <- hclust(as.dist(1 - cons_mat), method = "average")
ord <- hc$order

cons_mat_ord <- cons_mat[ord, ord]
sample_group_ord <- group[colnames(cons_mat_ord)]

# Color settings
col_fun <- colorRamp2(c(0, 0.5, 1), c("white", "#BFD3E6", "#08306B"))

group_colors <- c(
  Healthy = "#00A087FF",
  NAT1    = "#3C5488FF",
  NAT2    = "#91D1C2FF",
  Tumor1  = "#F39B7FFF",
  Tumor2  = "#E64B35FF"
)

cluster_assign_ord <- factor(cc2$consensusClass[colnames(cons_mat_ord)])

ha_top <- HeatmapAnnotation(
  Cluster = cluster_assign_ord,
  Group   = sample_group_ord,
  col = list(
    Cluster = c("1" = "#9ECAE1", "2" = "#3182BD"),
    Group   = group_colors
  ),
  annotation_height = unit(c(3, 4), "mm"),
  show_annotation_name = FALSE
)

ht <- Heatmap(
  cons_mat_ord,
  name = "Consensus\nindex",
  col = col_fun,
  top_annotation = ha_top,
  cluster_rows = FALSE,
  cluster_columns = as.dendrogram(hc),
  show_row_names = FALSE,
  show_column_names = FALSE,
  row_dend_side = "left",
  column_dend_side = "top",
  use_raster = TRUE,
  raster_quality = 3,
  border = FALSE
)

pdf("ConsensusMatrix_k2_with_groups.pdf",
    width = 8,
    height = 8)
draw(ht)
dev.off()


### 2.6 Alternative visualization: pheatmap consensus matrix (ordered by cluster assignment) ------
library(pheatmap)

annotation_col <- data.frame(Group = factor(group, levels = c(
  "Healthy", "NAT1", "NAT2", "Tumor1", "Tumor2"
)))
rownames(annotation_col) <- sample_ids

# Check group assignment
table(annotation_col$Group, useNA = "ifany")

# Order by clustering assignment (k = 2)
ord2 <- order(cc2$consensusClass)
cons_mat_ord2 <- cons_mat[ord2, ord2]
annotation_col_ord2 <- annotation_col[ord2, , drop = FALSE]

# NOTE: ann_colors in your original snippet had multiple versions.
# Here we define a consistent version for Group.
ann_colors <- list(
  Group = c(
    Healthy = "#00A087FF",
    NAT1    = "#3C5488FF",
    NAT2    = "#4DBBD5FF",
    Tumor1  = "#E64B35FF",
    Tumor2  = "#B24745FF"
  )
)

pheatmap(
  cons_mat_ord2,
  color = colorRampPalette(c("white", "blue"))(100),
  annotation_col = annotation_col_ord2,
  annotation_row = annotation_col_ord2,
  annotation_colors = ann_colors,
  show_rownames = FALSE,
  show_colnames = FALSE,
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  border_color = NA,
  main = "Consensus matrix (k = 2, xCell-based clustering)"
)

# Cross-tabulate xCell clusters vs. predefined groups
table(Cluster = cc2$consensusClass, Group = annotation_col$Group)

# Add visual gaps between clusters
tab <- table(cc2$consensusClass[ord2])
gaps <- cumsum(tab)

bk <- seq(0, 1, length.out = 101)

pheatmap(
  cons_mat_ord2,
  color = colorRampPalette(c("white", "blue"))(100),
  breaks = bk,
  annotation_col = annotation_col_ord2,
  annotation_colors = ann_colors,
  show_rownames = FALSE,
  show_colnames = FALSE,
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  gaps_row = gaps,
  gaps_col = gaps,
  border_color = NA
)


### 2.7 Another group construction approach --------
# Build group labels in a fixed order: Healthy -> NAT1 -> NAT2 -> Tumor1 -> Tumor2
sample_group <- c(
  rep("Healthy", length(Healthy.names)),
  rep("NAT1", length(NAT1)),
  rep("NAT2", length(NAT2)),
  rep("Tumor1", length(Tumor1)),
  rep("Tumor2", length(Tumor2))
)

sample_names <- c(Healthy.names, NAT1, NAT2, Tumor1, Tumor2)

annotation_col2 <- data.frame(Group = factor(
  sample_group,
  levels = c("Healthy", "NAT1", "NAT2", "Tumor1", "Tumor2")
))
rownames(annotation_col2) <- sample_names

# Reorder annotation to match consensus matrix column order
annotation_col2 <- annotation_col2[colnames(cons_mat), , drop = FALSE]

# Sanity check
stopifnot(all(colnames(cons_mat) == rownames(annotation_col2)))

ann_colors2 <- list(
  Group = c(
    Healthy = "#00A087FF",
    NAT1    = "#3C5488FF",
    NAT2    = "#4DBBD5FF",
    Tumor1  = "#E64B35FF",
    Tumor2  = "#B24745FF"
  )
)

pheatmap(
  cons_mat,
  color = colorRampPalette(c("white", "red"))(100),
  annotation_col = annotation_col2,
  annotation_row = annotation_col2,
  annotation_colors = ann_colors2,
  show_rownames = FALSE,
  show_colnames = FALSE,
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  border_color = NA,
  main = "Consensus matrix (k = 2, xCell-based clustering)"
)

# 3. NAT xCell-based immune subtypes --------
library(survival)
library(survminer)

# Load consensus clustering results (NAT only)
load(file = "D:/Proteomics/Normal/NormalPrj/RData/CC.Healthy.NAT.xCell.30.km.eu.20240301.RData")

# NAT immune subtypes (k = 3)
ImmuneTypes.NAT <- CC.NAT.xCell.km.eu[[3]]$consensusClass
names(ImmuneTypes.NAT) <- sapply(
  X = names(ImmuneTypes.NAT),
  FUN = function(x)
    strsplit(x, "_")[[1]][1]
)

# Load survival data
load(file = "D:/Proteomics/Normal/NormalPrj/RData/survData.20240327.RData")

# Build survival data frame (OS)
subTypeData <- data.frame(risk   = ImmuneTypes.NAT,
                          status = survData[names(ImmuneTypes.NAT), "生存状态"],
                          time   = survData[names(ImmuneTypes.NAT), "生存时间（日）"])

# Log-rank test p-value (manual calculation)
sdf <- survdiff(Surv(subTypeData[, "time"], subTypeData[, "status"]) ~ risk, data = subTypeData)
1 - pchisq(sdf$chisq, length(sdf$n) - 1)

# Plot Kaplan-Meier curves
ggsurv <- ggsurvplot(
  fit = survfit(Surv(time, status) ~ risk, data = subTypeData),
  data = subTypeData,
  size = 1,
  # line size
  palette = c("#43CD80", "#FFA500", "#FF0000"),
  # custom colors
  conf.int = FALSE,
  # confidence interval
  pval = TRUE,
  # add p-value
  risk.table = TRUE,
  # risk table
  risk.table.col = "strata",
  # color by strata
  title = "Subtype",
  xlab = "Survival time in days",
  legend.labs = c("Subtype 1", "Subtype 2", "Subtype 3"),
  risk.table.height = 0.25,
  ggtheme = theme_bw()
)
ggsurv

# Median survival time (days) for each subtype (OS)
median(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 1)], "生存时间（日）"])
median(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 2)], "生存时间（日）"])
median(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 3)], "生存时间（日）"])


## 3.1 ImmuneScore / StromaScore / MicroenvironmentScore vs NAT immune subtypes (k = 3) ----
# Ensure NAT.scores exists (needed below)
load(file = "D:/Proteomics/Normal/NormalPrj/RData/Healthy_NAT_Tumor.xCell.30.20240301.RData")
NAT.scores <- Healthy_NAT_Tumor.scores.30[, 21:144]

# ImmuneScore
IS.1 <- NAT.scores["ImmuneScore", which(ImmuneTypes.NAT == 1)]
IS.2 <- NAT.scores["ImmuneScore", which(ImmuneTypes.NAT == 2)]
IS.3 <- NAT.scores["ImmuneScore", which(ImmuneTypes.NAT == 3)]
mean(IS.1)
mean(IS.2)
mean(IS.3)
kruskal.test(list(IS.1, IS.2, IS.3))

# StromaScore
Stroma.1 <- NAT.scores["StromaScore", which(ImmuneTypes.NAT == 1)]
Stroma.2 <- NAT.scores["StromaScore", which(ImmuneTypes.NAT == 2)]
Stroma.3 <- NAT.scores["StromaScore", which(ImmuneTypes.NAT == 3)]
mean(Stroma.1)
mean(Stroma.2)
mean(Stroma.3)
kruskal.test(list(Stroma.1, Stroma.2, Stroma.3))

# MicroenvironmentScore
ME.1 <- NAT.scores["MicroenvironmentScore", which(ImmuneTypes.NAT == 1)]
ME.2 <- NAT.scores["MicroenvironmentScore", which(ImmuneTypes.NAT == 2)]
ME.3 <- NAT.scores["MicroenvironmentScore", which(ImmuneTypes.NAT == 3)]
mean(ME.1)
mean(ME.2)
mean(ME.3)
kruskal.test(list(ME.1, ME.2, ME.3))

# 3: Sex
sex <- survData[names(ImmuneTypes.NAT), "性别"]
sex.1 <- sex[which(ImmuneTypes.NAT == 1)]
sex.2 <- sex[which(ImmuneTypes.NAT == 2)]
sex.3 <- sex[which(ImmuneTypes.NAT == 3)]
kruskal.test(list(sex.1, sex.2, sex.3))

# 4: Smoking
smoke <- survData[names(ImmuneTypes.NAT), "吸烟"]
smoke.1 <- smoke[which(ImmuneTypes.NAT == 1)]
smoke.2 <- smoke[which(ImmuneTypes.NAT == 2)]
smoke.3 <- smoke[which(ImmuneTypes.NAT == 3)]
kruskal.test(list(smoke.1, smoke.2, smoke.3))

# 5: Alcohol drinking
alcohol <- survData[names(ImmuneTypes.NAT), "饮酒"]
alcohol.1 <- alcohol[which(ImmuneTypes.NAT == 1)]
alcohol.2 <- alcohol[which(ImmuneTypes.NAT == 2)]
alcohol.3 <- alcohol[which(ImmuneTypes.NAT == 3)]
kruskal.test(list(alcohol.1, alcohol.2, alcohol.3))

# 6: TNM stage
tnm <- survData[names(ImmuneTypes.NAT), "TNM分期"]
tnm.1 <- tnm[which(ImmuneTypes.NAT == 1)]
tnm.2 <- tnm[which(ImmuneTypes.NAT == 2)]
tnm.3 <- tnm[which(ImmuneTypes.NAT == 3)]
kruskal.test(list(tnm.1, tnm.2, tnm.3))

# 7: Tumor size
size <- survData[names(ImmuneTypes.NAT), "肿物大小"]
size.1 <- size[which(ImmuneTypes.NAT == 1)]
size.2 <- size[which(ImmuneTypes.NAT == 2)]
size.3 <- size[which(ImmuneTypes.NAT == 3)]
kruskal.test(list(size.1, size.2, size.3))

# 8: Histological grade (differentiation)
G <- survData[names(ImmuneTypes.NAT), "分化程度"]
G <- as.numeric(G)
G.1 <- G[which(ImmuneTypes.NAT == 1)]
G.2 <- G[which(ImmuneTypes.NAT == 2)]
G.3 <- G[which(ImmuneTypes.NAT == 3)]
kruskal.test(list(G.1, G.2, G.3))

# 9: Gross appearance type
wgfx <- survData[names(ImmuneTypes.NAT), "外观分型"]
wgfx.1 <- wgfx[which(ImmuneTypes.NAT == 1)]
wgfx.2 <- wgfx[which(ImmuneTypes.NAT == 2)]
wgfx.3 <- wgfx[which(ImmuneTypes.NAT == 3)]
kruskal.test(list(wgfx.1, wgfx.2, wgfx.3))

# 10: Depth of invasion (T stage / invasion depth)
T <- survData[names(ImmuneTypes.NAT), "浸润深度"]
T.1 <- T[which(ImmuneTypes.NAT == 1)]
T.2 <- T[which(ImmuneTypes.NAT == 2)]
T.3 <- T[which(ImmuneTypes.NAT == 3)]
kruskal.test(list(T.1, T.2, T.3))

# 11: Tumor location
L <- survData[names(ImmuneTypes.NAT), "肿瘤位置"]
L.1 <- L[which(ImmuneTypes.NAT == 1)]
L.2 <- L[which(ImmuneTypes.NAT == 2)]
L.3 <- L[which(ImmuneTypes.NAT == 3)]
kruskal.test(list(L.1, L.2, L.3))

# 12: Age (dichotomized by 58 years)
Age <- survData[names(ImmuneTypes.NAT), "年龄"]
Age[which(Age < 58)] <- 0
Age[which(Age >= 58)] <- 1
Age.1 <- Age[which(ImmuneTypes.NAT == 1)]
Age.2 <- Age[which(ImmuneTypes.NAT == 2)]
Age.3 <- Age[which(ImmuneTypes.NAT == 3)]
kruskal.test(list(Age.1, Age.2, Age.3))

# 13: Preoperative radiotherapy status
pre.radio <- survData[names(ImmuneTypes.NAT), "术前放疗情况"]

# 14: Preoperative chemotherapy status
pre.chemo <- survData[names(ImmuneTypes.NAT), "术前化疗情况"]
pre.chemo.1 <- pre.chemo[which(ImmuneTypes.NAT == 1)]
pre.chemo.2 <- pre.chemo[which(ImmuneTypes.NAT == 2)]
pre.chemo.3 <- pre.chemo[which(ImmuneTypes.NAT == 3)]
kruskal.test(list(pre.chemo.1, pre.chemo.2, pre.chemo.3))

# 15: Lymph node stage (N stage)
N <- survData[names(ImmuneTypes.NAT), "淋巴结分期"]
N.1 <- N[which(ImmuneTypes.NAT == 1)]
N.2 <- N[which(ImmuneTypes.NAT == 2)]
N.3 <- N[which(ImmuneTypes.NAT == 3)]
kruskal.test(list(N.1, N.2, N.3))

# 16: Postoperative radiotherapy status (NA -> 0)
post.radio <- survData[names(ImmuneTypes.NAT), "术后放疗情况"]
post.radio[which(is.na(post.radio))] <- 0
post.radio.1 <- post.radio[which(ImmuneTypes.NAT == 1)]
post.radio.2 <- post.radio[which(ImmuneTypes.NAT == 2)]
post.radio.3 <- post.radio[which(ImmuneTypes.NAT == 3)]
kruskal.test(list(post.radio.1, post.radio.2, post.radio.3))

# 17: Postoperative chemotherapy status (NA -> 0)
post.chemo <- survData[names(ImmuneTypes.NAT), "术后化疗情况"]
post.chemo[which(is.na(post.chemo))] <- 0
post.chemo.1 <- post.chemo[which(ImmuneTypes.NAT == 1)]
post.chemo.2 <- post.chemo[which(ImmuneTypes.NAT == 2)]
post.chemo.3 <- post.chemo[which(ImmuneTypes.NAT == 3)]
kruskal.test(list(post.chemo.1, post.chemo.2, post.chemo.3))


## 3.2 NAT immune subtypes (k = 4): survival analysis (OS/DFS) and subtype regrouping ---------
load(file = "D:/Proteomics/Normal/NormalPrj/RData/Healthy_NAT_Tumor.xCell.30.20240301.RData")
NAT.scores <- Healthy_NAT_Tumor.scores.30[, 21:144]
Tumor.scores <- Healthy_NAT_Tumor.scores.30[, 145:268]

# Load CC results (NAT only)
load(file = "D:/Proteomics/Normal/NormalPrj/RData/CC.Healthy.NAT.xCell.30.km.eu.20240301.RData")

# NAT immune subtypes (k = 4)
ImmuneTypes.NAT <- CC.NAT.xCell.km.eu[[4]]$consensusClass
names(ImmuneTypes.NAT) <- sapply(
  X = names(ImmuneTypes.NAT),
  FUN = function(x)
    strsplit(x, "_")[[1]][1]
)

# Load survival data
load(file = "D:/Proteomics/Normal/NormalPrj/RData/survData.20240327.RData")

# KM plot: OS (first)
subTypeData <- data.frame(risk   = ImmuneTypes.NAT,
                          status = survData[names(ImmuneTypes.NAT), "生存状态"],
                          time   = survData[names(ImmuneTypes.NAT), "生存时间（日）"])

# KM plot: DFS
subTypeData <- data.frame(risk   = ImmuneTypes.NAT,
                          status = survData[names(ImmuneTypes.NAT), "无瘤生存状态"],
                          time   = survData[names(ImmuneTypes.NAT), "无瘤生存时间（日）"])

sdf <- survdiff(Surv(subTypeData[, "time"], subTypeData[, "status"]) ~ risk, data = subTypeData)
1 - pchisq(sdf$chisq, length(sdf$n) - 1)

ggsurv <- ggsurvplot(
  fit = survfit(Surv(time, status) ~ risk, data = subTypeData),
  data = subTypeData,
  size = 1,
  palette = c("#00A087", "#FF7F00", "#0000CC", "#7F0000"),
  conf.int = FALSE,
  pval = TRUE,
  risk.table = FALSE,
  risk.table.col = "strata",
  title = "DFS",
  xlab = "Survival time in days",
  legend.labs = c("Subtype 1", "Subtype 2", "Subtype 3", "Subtype 4"),
  risk.table.height = 0.25,
  ggtheme = theme_classic()
)
ggsurv

# Median OS by subtype (as in original code)
median(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 1)], "生存时间（日）"])
median(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 2)], "生存时间（日）"])
median(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 3)], "生存时间（日）"])
median(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 4)], "生存时间（日）"])


# 3.2.1 Regroup: NAT1/2/3 vs NAT4
risk.123.4 <- rep(1, length = length(ImmuneTypes.NAT))
risk.123.4[which(ImmuneTypes.NAT == 4)] <- 2

# OS (first)
subTypeData <- data.frame(risk   = risk.123.4,
                          status = survData[names(ImmuneTypes.NAT), "生存状态"],
                          time   = survData[names(ImmuneTypes.NAT), "生存时间（日）"])

# DFS (overwrites subTypeData in original code)
subTypeData <- data.frame(risk   = risk.123.4,
                          status = survData[names(ImmuneTypes.NAT), "无瘤生存状态"],
                          time   = survData[names(ImmuneTypes.NAT), "无瘤生存时间（日）"])

sdf <- survdiff(Surv(subTypeData[, "time"], subTypeData[, "status"]) ~ risk, data = subTypeData)
1 - pchisq(sdf$chisq, length(sdf$n) - 1)

ggsurv <- ggsurvplot(
  fit = survfit(Surv(time, status) ~ risk, data = subTypeData),
  data = subTypeData,
  size = 1,
  palette = c("#1F77B4", "#7F0000"),
  conf.int = FALSE,
  pval = TRUE,
  risk.table = FALSE,
  risk.table.col = "strata",
  title = "OS",
  xlab = "Survival time in days",
  legend.labs = c("Subtype 1&2&3", "Subtype 4"),
  risk.table.height = 0.25,
  ggtheme = theme_classic(),
  tables.theme = theme_classic()
)
ggsurv


# 3.2.2 Regroup: NAT1/2 vs NAT3 vs NAT4
risk.12.3.4 <- rep(1, length = length(ImmuneTypes.NAT))
risk.12.3.4[which(ImmuneTypes.NAT == 3)] <- 2
risk.12.3.4[which(ImmuneTypes.NAT == 4)] <- 3

# OS (first)
subTypeData <- data.frame(risk   = risk.12.3.4,
                          status = survData[names(ImmuneTypes.NAT), "生存状态"],
                          time   = survData[names(ImmuneTypes.NAT), "生存时间（日）"])

# DFS (overwrites subTypeData in original code)
subTypeData <- data.frame(risk   = risk.12.3.4,
                          status = survData[names(ImmuneTypes.NAT), "无瘤生存状态"],
                          time   = survData[names(ImmuneTypes.NAT), "无瘤生存时间（日）"])

sdf <- survdiff(Surv(subTypeData[, "time"], subTypeData[, "status"]) ~ risk, data = subTypeData)
1 - pchisq(sdf$chisq, length(sdf$n) - 1)

ggsurv <- ggsurvplot(
  fit = survfit(Surv(time, status) ~ risk, data = subTypeData),
  data = subTypeData,
  size = 1,
  palette = c("#43CD80", "#FF0000", "#8B2500"),
  conf.int = FALSE,
  pval = TRUE,
  risk.table = TRUE,
  risk.table.col = "strata",
  title = "DFS",
  xlab = "Survival time in days",
  legend.labs = c("Subtype 1&2", "Subtype 3", "Subtype 4"),
  risk.table.height = 0.25,
  ggtheme = theme_classic(),
  tables.theme = theme_classic()
)
ggsurv


# 3.2.3 Effect of postoperative chemotherapy/radiotherapy within subtype 4
idx <- which(ImmuneTypes.NAT == 4)  # cluster 4

# In original code, the variable name is isRadio but it actually loads "postoperative chemotherapy status"
isRadio <- survData[names(ImmuneTypes.NAT)[idx], "术后化疗情况"]
isRadio[which(is.na(isRadio))] <- 0

# OS (first)
subTypeData <- data.frame(risk   = isRadio,
                          status = survData[names(ImmuneTypes.NAT)[idx], "生存状态"],
                          time   = survData[names(ImmuneTypes.NAT)[idx], "生存时间（日）"])

# DFS (overwrites subTypeData in original code)
subTypeData <- data.frame(risk   = isRadio,
                          status = survData[names(ImmuneTypes.NAT)[idx], "无瘤生存状态"],
                          time   = survData[names(ImmuneTypes.NAT)[idx], "无瘤生存时间（日）"])

sdf <- survdiff(Surv(subTypeData[, "time"], subTypeData[, "status"]) ~ risk, data = subTypeData)
1 - pchisq(sdf$chisq, length(sdf$n) - 1)

### 3.2.1 Cell-type features for NAT immune subtypes (k = 4) ------

# NAT immune subtype indices (k = 4)
IS1.NAT.idx <- which(ImmuneTypes.NAT == 1)
IS2.NAT.idx <- which(ImmuneTypes.NAT == 2)
IS3.NAT.idx <- which(ImmuneTypes.NAT == 3)
IS4.NAT.idx <- which(ImmuneTypes.NAT == 4)

# 3.3.1 Differential analysis across 4 subtypes (Kruskal-Wallis)
sig.matrix <- matrix(NA, nrow = nrow(NAT.scores), ncol = 5)
rownames(sig.matrix) <- rownames(NAT.scores)
colnames(sig.matrix) <- c("mean.1", "mean.2", "mean.3", "mean.4", "kruskal.p")

for (i in 1:nrow(sig.matrix)) {
  IS1.i <- NAT.scores[i, IS1.NAT.idx]
  IS2.i <- NAT.scores[i, IS2.NAT.idx]
  IS3.i <- NAT.scores[i, IS3.NAT.idx]
  IS4.i <- NAT.scores[i, IS4.NAT.idx]
  
  kruskal.IS <- kruskal.test(list(IS1.i, IS2.i, IS3.i, IS4.i))
  
  sig.matrix[i, ] <- c(mean(IS1.i),
                       mean(IS2.i),
                       mean(IS3.i),
                       mean(IS4.i),
                       kruskal.IS$p.value)
}

sig.matrix.NAT <- sig.matrix
sig.matrix.NAT.celltypes <- sig.matrix.NAT[which(sig.matrix.NAT[, "kruskal.p"] < 0.01), ]


# 3.3.2 One-vs-all comparison (Wilcoxon test) + fold change
sig.matrix <- matrix(NA, nrow = nrow(NAT.scores), ncol = 12)
rownames(sig.matrix) <- rownames(NAT.scores)
colnames(sig.matrix) <- c(
  "fc1",
  "fc1.abs",
  "wilcox1.p",
  "fc2",
  "fc2.abs",
  "wilcox2.p",
  "fc3",
  "fc3.abs",
  "wilcox3.p",
  "fc4",
  "fc4.abs",
  "wilcox4.p"
)

for (i in 1:nrow(sig.matrix)) {
  # 1 vs (2,3,4)
  IS1.i <- NAT.scores[i, IS1.NAT.idx]
  IS2.i <- NAT.scores[i, c(IS2.NAT.idx, IS3.NAT.idx, IS4.NAT.idx)]
  wilcox.IS <- wilcox.test(x = IS1.i, y = IS2.i)
  fc.IS <- mean(IS1.i) / mean(IS2.i)
  if (fc.IS > 1) {
    fc.abs.IS <- fc.IS
  } else {
    fc.abs.IS <- 1 / fc.IS
  }
  sig.matrix[i, 1:3] <- c(fc.IS, fc.abs.IS, wilcox.IS$p.value)
  
  # 2 vs (1,3,4)
  IS1.i <- NAT.scores[i, IS2.NAT.idx]
  IS2.i <- NAT.scores[i, c(IS1.NAT.idx, IS3.NAT.idx, IS4.NAT.idx)]
  wilcox.IS <- wilcox.test(x = IS1.i, y = IS2.i)
  fc.IS <- mean(IS1.i) / mean(IS2.i)
  if (fc.IS > 1) {
    fc.abs.IS <- fc.IS
  } else {
    fc.abs.IS <- 1 / fc.IS
  }
  sig.matrix[i, 4:6] <- c(fc.IS, fc.abs.IS, wilcox.IS$p.value)
  
  # 3 vs (1,2,4)
  IS1.i <- NAT.scores[i, IS3.NAT.idx]
  IS2.i <- NAT.scores[i, c(IS1.NAT.idx, IS2.NAT.idx, IS4.NAT.idx)]
  wilcox.IS <- wilcox.test(x = IS1.i, y = IS2.i)
  fc.IS <- mean(IS1.i) / mean(IS2.i)
  if (fc.IS > 1) {
    fc.abs.IS <- fc.IS
  } else {
    fc.abs.IS <- 1 / fc.IS
  }
  sig.matrix[i, 7:9] <- c(fc.IS, fc.abs.IS, wilcox.IS$p.value)
  
  # 4 vs (1,2,3)
  IS1.i <- NAT.scores[i, IS4.NAT.idx]
  IS2.i <- NAT.scores[i, c(IS1.NAT.idx, IS2.NAT.idx, IS3.NAT.idx)]
  wilcox.IS <- wilcox.test(x = IS1.i, y = IS2.i)
  fc.IS <- mean(IS1.i) / mean(IS2.i)
  if (fc.IS > 1) {
    fc.abs.IS <- fc.IS
  } else {
    fc.abs.IS <- 1 / fc.IS
  }
  sig.matrix[i, 10:12] <- c(fc.IS, fc.abs.IS, wilcox.IS$p.value)
}

sig.matrix.NAT.onevsall <- sig.matrix

# Feature selection based on fold change and p-value
cells.feats1 <- rownames(sig.matrix.NAT.onevsall)[which(sig.matrix.NAT.onevsall[, "fc1"] > 1.5 &
                                                          sig.matrix.NAT.onevsall[, "wilcox1.p"] < 0.05)]
cells.feats1 <- c("Endothelial cells", "mv Endothelial cells", cells.feats1)

cells.feats2 <- rownames(sig.matrix.NAT.onevsall)[which(sig.matrix.NAT.onevsall[, "fc2"] > 1.5 &
                                                          sig.matrix.NAT.onevsall[, "wilcox2.p"] < 0.05)]
cells.feats2 <- c(cells.feats2, "CD8+ T-cells", "CD8+ Tem", "DC")

cells.feats3 <- rownames(sig.matrix.NAT.onevsall)[which(sig.matrix.NAT.onevsall[, "fc3"] > 1.5 &
                                                          sig.matrix.NAT.onevsall[, "wilcox3.p"] < 0.05)]

cells.feats4 <- rownames(sig.matrix.NAT.onevsall)[which(sig.matrix.NAT.onevsall[, "fc4"] > 1.5 &
                                                          sig.matrix.NAT.onevsall[, "wilcox4.p"] < 0.05)]
# NOTE: In the original code, cells.feats4 is overwritten by a manual list below.
cells.feats4 <- c("MSC", "Eosinophils", "Pericytes")

sig.matrix.NAT.onevsall[cells.feats1, ]


# Predefined marker-like cell sets for each subtype (manually curated)
cells.IS1 <- c("Endothelial cells", "mv Endothelial cells")
cells.IS2 <- c(
  "Plasma cells",
  "CD8+ T-cells",
  "CD8+ Tem",
  "Neutrophils",
  "naive B-cells",
  "B-cells",
  "Memory B-cells",
  "DC"
)
cells.IS3 <- c("Basophils")
cells.IS4 <- c("MSC", "Eosinophils", "Pericytes")


# 3.3.3 Heatmap of selected cell types and scores
# NOTE: Ensure survData is loaded before using it here.
# load(file = "D:/Proteomics/Normal/NormalPrj/RData/survData.20240327.RData")

# Row-wise scaling (z-score for each feature across samples)
d <- t(scale(t(NAT.scores)))

# Convert sample names to patient IDs (kept from original code).
# Column order still uses numeric indices (IS1.NAT.idx, etc.), so this does not break indexing.
colnames(d) <- sapply(
  X = colnames(d),
  FUN = function(x)
    strsplit(x, "_")[[1]][1]
)

annotation_col <- data.frame(
  Subtype = factor(
    ImmuneTypes.NAT,
    levels = 1:4,
    labels = c("NAT.IS1", "NAT.IS2", "NAT.IS3", "NAT.IS4")
  ),
  "TNM stage" = factor(survData[names(ImmuneTypes.NAT), "TNM分期"]),
  N = factor(survData[names(ImmuneTypes.NAT), "淋巴结分期"]),
  check.names = FALSE
)
rownames(annotation_col) <- names(ImmuneTypes.NAT)

# Annotation colors
ann_colors <- list(
  Subtype = c(
    NAT.IS1 = "#43CD80",
    NAT.IS2 = "#FFA500",
    NAT.IS3 = "#FF0000",
    NAT.IS4 = "#8B2500"
  ),
  "TNM stage" = c(
    "1" = "#AB82FF",
    "2" = "#FFD700",
    "3" = "#00994e"
  ),
  N = c(
    "0" = "#AB82FF",
    "1" = "#FFD700",
    "2" = "#00994e",
    "3" = "#00C5CD"
  )
)

# Heatmap color scale (custom breaks + palette)
bk <- c(seq(min(d), -0.01, by = 0.01), seq(0, max(d), by = 0.01))
mycolor <- c(
  colorRampPalette(colors = "blue")(length(which(bk < -2))),
  colorRampPalette(colors = c("blue", "white"))(length(which(bk >= -2 &
                                                               bk < 0))),
  colorRampPalette(colors = c("white", "red"))(length(which(bk >= 0 &
                                                              bk < 2))),
  colorRampPalette(colors = c("red"))(length(which(bk >= 2)))
)

library(pheatmap)

# Heatmap using predefined subtype-specific marker sets
ph <- pheatmap(
  d[c(
    "ImmuneScore",
    "StromaScore",
    "MicroenvironmentScore",
    cells.IS1,
    cells.IS2,
    cells.IS3,
    cells.IS4
  ), c(IS1.NAT.idx, IS2.NAT.idx, IS3.NAT.idx, IS4.NAT.idx)],
  annotation_col = annotation_col,
  annotation_row = NA,
  annotation_colors = ann_colors,
  scale = "none",
  cluster_cols = FALSE,
  cluster_rows = FALSE,
  annotation_names_row = FALSE,
  annotation_names_col = TRUE,
  show_rownames = TRUE,
  show_colnames = FALSE,
  gaps_row = 3,
  color = mycolor,
  breaks = bk,
  clustering_distance_rows = "euclidean",
  main = "NAT 4 Immune subtype",
  fontsize = 8,
  fontsize_row = 6,
  fontsize_col = 6
)

# Heatmap using one-vs-all selected features
ph <- pheatmap(
  d[c(
    "ImmuneScore",
    "StromaScore",
    "MicroenvironmentScore",
    cells.feats1,
    cells.feats2,
    cells.feats3,
    cells.feats4
  ), c(IS1.NAT.idx, IS2.NAT.idx, IS3.NAT.idx, IS4.NAT.idx)],
  annotation_col = annotation_col,
  annotation_row = NA,
  annotation_colors = ann_colors,
  scale = "none",
  cluster_cols = FALSE,
  cluster_rows = FALSE,
  annotation_names_row = FALSE,
  annotation_names_col = TRUE,
  show_rownames = TRUE,
  show_colnames = FALSE,
  gaps_row = 3,
  gaps_col = c(30, 58, 101),
  color = mycolor,
  breaks = bk,
  clustering_distance_rows = "euclidean",
  main = "NAT 4 Immune subtype",
  fontsize = 8,
  fontsize_row = 8,
  fontsize_col = 8
)


### 3.2.2 Clinical factors associated with NAT immune subtypes (k = 4)-------
library(ggplot2)

# Load survival/clinical data
load(file = "D:/Proteomics/Normal/NormalPrj/RData/survData.20240327.RData")

# 3.4.1 xCell microenvironment scores vs subtypes

# ImmuneScore
IS.1 <- NAT.scores["ImmuneScore", which(ImmuneTypes.NAT == 1)]
IS.2 <- NAT.scores["ImmuneScore", which(ImmuneTypes.NAT == 2)]
IS.3 <- NAT.scores["ImmuneScore", which(ImmuneTypes.NAT == 3)]
IS.4 <- NAT.scores["ImmuneScore", which(ImmuneTypes.NAT == 4)]
mean(IS.1)
mean(IS.2)
mean(IS.3)
mean(IS.4)
kruskal.test(list(IS.1, IS.2, IS.3, IS.4))

# Boxplot: ImmuneScore by subtype
df <- data.frame(ImmuneScore = NAT.scores["ImmuneScore", ],
                 Cluster = factor(ImmuneTypes.NAT, labels = c("Endothelial", "Hot", "Cold", "MSC")))

p <- ggplot(df, aes(x = Cluster, y = ImmuneScore))
p + geom_boxplot(aes(fill = Cluster), show.legend = FALSE) +
  scale_fill_manual(values = c("#00A087", "#FF7F00", "#0000CC", "#7F0000")) +
  labs(title = NULL, x = NULL, y = "ImmuneScore") +
  theme_classic()

wilcox.test(x = IS.3, y = IS.1)  # e.g., p = 0.01409 (as noted in original)


# StromaScore
Stroma.1 <- NAT.scores["StromaScore", which(ImmuneTypes.NAT == 1)]
Stroma.2 <- NAT.scores["StromaScore", which(ImmuneTypes.NAT == 2)]
Stroma.3 <- NAT.scores["StromaScore", which(ImmuneTypes.NAT == 3)]
Stroma.4 <- NAT.scores["StromaScore", which(ImmuneTypes.NAT == 4)]
mean(Stroma.1)
mean(Stroma.2)
mean(Stroma.3)
mean(Stroma.4)
kruskal.test(list(Stroma.1, Stroma.2, Stroma.3, Stroma.4))

# Boxplot: StromaScore by subtype
df <- data.frame(StromaScore = NAT.scores["StromaScore", ],
                 Cluster = factor(ImmuneTypes.NAT, labels = c("Endothelial", "Hot", "Cold", "MSC")))

p <- ggplot(df, aes(x = Cluster, y = StromaScore))
p + geom_boxplot(aes(fill = Cluster), show.legend = FALSE) +
  scale_fill_manual(values = c("#00A087", "#FF7F00", "#0000CC", "#7F0000")) +
  labs(title = NULL, x = NULL, y = "StromaScore") +
  theme_classic()

wilcox.test(x = Stroma.3, y = Stroma.4)


# MicroenvironmentScore
ME.1 <- NAT.scores["MicroenvironmentScore", which(ImmuneTypes.NAT == 1)]
ME.2 <- NAT.scores["MicroenvironmentScore", which(ImmuneTypes.NAT == 2)]
ME.3 <- NAT.scores["MicroenvironmentScore", which(ImmuneTypes.NAT == 3)]
ME.4 <- NAT.scores["MicroenvironmentScore", which(ImmuneTypes.NAT == 4)]
mean(ME.1)
mean(ME.2)
mean(ME.3)
mean(ME.4)
kruskal.test(list(ME.1, ME.2, ME.3, ME.4))

# Boxplot: MicroenvironmentScore by subtype
df <- data.frame(
  MicroenvironmentScore = NAT.scores["MicroenvironmentScore", ],
  Cluster = factor(ImmuneTypes.NAT, labels = c("Endothelial", "Hot", "Cold", "MSC"))
)

p <- ggplot(df, aes(x = Cluster, y = MicroenvironmentScore))
p + geom_boxplot(aes(fill = Cluster), show.legend = FALSE) +
  scale_fill_manual(values = c("#00A087", "#FF7F00", "#0000CC", "#7F0000")) +
  labs(title = NULL, x = NULL, y = "MicroenvironmentScore") +
  theme_classic()

wilcox.test(x = ME.4, y = ME.3)  # e.g., p = 0.01409 (as noted in original)


# 3.4.2 IPS (Immunophenoscore) vs subtypes
load(file = "D:/Proteomics/Normal/NormalPrj/RData/IPS.NAT.20240422.RData")

IPS.1 <- IPS[which(ImmuneTypes.NAT == 1)]
IPS.2 <- IPS[which(ImmuneTypes.NAT == 2)]
IPS.3 <- IPS[which(ImmuneTypes.NAT == 3)]
IPS.4 <- IPS[which(ImmuneTypes.NAT == 4)]
mean(IPS.1)
mean(IPS.2)
mean(IPS.3)
mean(IPS.4)
kruskal.test(list(IPS.1, IPS.2, IPS.3, IPS.4))

# Boxplot: IPS by subtype
df <- data.frame(IPS = IPS, Cluster = factor(ImmuneTypes.NAT))

p <- ggplot(df, aes(x = Cluster, y = IPS))
p + geom_boxplot(aes(fill = Cluster), show.legend = FALSE) +
  scale_fill_manual(values = c("#00A087", "#FF7F00", "#0000CC", "#7F0000")) +
  theme_classic()

wilcox.test(x = IPS.3, y = IPS.4)


# 3.4.3 TIDE score vs subtypes
TIDE.NAT.df <- read.csv(file = "D:/Proteomics/Normal/Reference/TME/TIDE/TIDE.NAT.csv")
TIDE.NAT <- TIDE.NAT.df$TIDE
names(TIDE.NAT) <- TIDE.NAT.df$Patient

# Reorder to match ImmuneTypes.NAT
TIDE.NAT <- TIDE.NAT[names(ImmuneTypes.NAT)]

TIDE.NAT.1 <- TIDE.NAT[which(ImmuneTypes.NAT == 1)]
TIDE.NAT.2 <- TIDE.NAT[which(ImmuneTypes.NAT == 2)]
TIDE.NAT.3 <- TIDE.NAT[which(ImmuneTypes.NAT == 3)]
TIDE.NAT.4 <- TIDE.NAT[which(ImmuneTypes.NAT == 4)]
mean(TIDE.NAT.1)
mean(TIDE.NAT.2)
mean(TIDE.NAT.3)
mean(TIDE.NAT.4)
kruskal.test(list(TIDE.NAT.1, TIDE.NAT.2, TIDE.NAT.3, TIDE.NAT.4))

# Boxplot: TIDE by subtype
df <- data.frame(TIDE = TIDE.NAT, Cluster = factor(ImmuneTypes.NAT))

p <- ggplot(df, aes(x = Cluster, y = TIDE))
p + geom_boxplot(aes(fill = Cluster), show.legend = FALSE) +
  scale_fill_manual(values = c("#00A087", "#FF7F00", "#0000CC", "#7F0000")) +
  theme_classic()


# 3.4.4 Clinical covariates vs subtypes

# 3: Sex
sex <- survData[names(ImmuneTypes.NAT), "性别"]
sex.1 <- sex[which(ImmuneTypes.NAT == 1)]
sex.2 <- sex[which(ImmuneTypes.NAT == 2)]
sex.3 <- sex[which(ImmuneTypes.NAT == 3)]
sex.4 <- sex[which(ImmuneTypes.NAT == 4)]
kruskal.test(list(sex.1, sex.2, sex.3, sex.4))

# 4: Smoking
smoke <- survData[names(ImmuneTypes.NAT), "吸烟"]
smoke.1 <- smoke[which(ImmuneTypes.NAT == 1)]
smoke.2 <- smoke[which(ImmuneTypes.NAT == 2)]
smoke.3 <- smoke[which(ImmuneTypes.NAT == 3)]
smoke.4 <- smoke[which(ImmuneTypes.NAT == 4)]
kruskal.test(list(smoke.1, smoke.2, smoke.3, smoke.4))

# 5: Alcohol drinking
alcohol <- survData[names(ImmuneTypes.NAT), "饮酒"]
alcohol.1 <- alcohol[which(ImmuneTypes.NAT == 1)]
alcohol.2 <- alcohol[which(ImmuneTypes.NAT == 2)]
alcohol.3 <- alcohol[which(ImmuneTypes.NAT == 3)]
alcohol.4 <- alcohol[which(ImmuneTypes.NAT == 4)]
kruskal.test(list(alcohol.1, alcohol.2, alcohol.3, alcohol.4))

# 6: TNM stage
tnm <- survData[names(ImmuneTypes.NAT), "TNM分期"]
tnm.1 <- tnm[which(ImmuneTypes.NAT == 1)]
tnm.2 <- tnm[which(ImmuneTypes.NAT == 2)]
tnm.3 <- tnm[which(ImmuneTypes.NAT == 3)]
tnm.4 <- tnm[which(ImmuneTypes.NAT == 4)]
kruskal.test(list(tnm.1, tnm.2, tnm.3, tnm.4))

# Bar plot: TNM distribution by subtype (stacked proportion)
df <- data.frame(TNM = factor(survData[names(ImmuneTypes.NAT), "TNM分期"]),
                 Cluster = factor(ImmuneTypes.NAT, labels = c("Endothelial", "Hot", "Cold", "MSC")))

ggplot(df, aes(x = Cluster, fill = TNM)) +
  geom_bar(position = "fill", width = 0.8) +
  labs(x = NULL, y = "Percentage") +
  theme_classic()

fisher.test(table(df))
chisq.test(table(df))

# 7: Tumor size
size <- survData[names(ImmuneTypes.NAT), "肿物大小"]
size.1 <- size[which(ImmuneTypes.NAT == 1)]
size.2 <- size[which(ImmuneTypes.NAT == 2)]
size.3 <- size[which(ImmuneTypes.NAT == 3)]
size.4 <- size[which(ImmuneTypes.NAT == 4)]
kruskal.test(list(size.1, size.2, size.3, size.4))

# 8: Histological grade (differentiation)
G <- survData[names(ImmuneTypes.NAT), "分化程度"]
G <- as.numeric(G)
G.1 <- G[which(ImmuneTypes.NAT == 1)]
G.2 <- G[which(ImmuneTypes.NAT == 2)]
G.3 <- G[which(ImmuneTypes.NAT == 3)]
G.4 <- G[which(ImmuneTypes.NAT == 4)]
kruskal.test(list(G.1, G.2, G.3, G.4))

# 9: Gross appearance type
wgfx <- survData[names(ImmuneTypes.NAT), "外观分型"]
wgfx.1 <- wgfx[which(ImmuneTypes.NAT == 1)]
wgfx.2 <- wgfx[which(ImmuneTypes.NAT == 2)]
wgfx.3 <- wgfx[which(ImmuneTypes.NAT == 3)]
wgfx.4 <- wgfx[which(ImmuneTypes.NAT == 4)]
kruskal.test(list(wgfx.1, wgfx.2, wgfx.3, wgfx.4))

# 10: Depth of invasion
T <- survData[names(ImmuneTypes.NAT), "浸润深度"]
T.1 <- T[which(ImmuneTypes.NAT == 1)]
T.2 <- T[which(ImmuneTypes.NAT == 2)]
T.3 <- T[which(ImmuneTypes.NAT == 3)]
T.4 <- T[which(ImmuneTypes.NAT == 4)]
kruskal.test(list(T.1, T.2, T.3, T.4))

# 11: Tumor location
L <- survData[names(ImmuneTypes.NAT), "肿瘤位置"]
L.1 <- L[which(ImmuneTypes.NAT == 1)]
L.2 <- L[which(ImmuneTypes.NAT == 2)]
L.3 <- L[which(ImmuneTypes.NAT == 3)]
L.4 <- L[which(ImmuneTypes.NAT == 4)]
kruskal.test(list(L.1, L.2, L.3, L.4))

# 12: Age (dichotomized by 58 years)
Age <- survData[names(ImmuneTypes.NAT), "年龄"]
Age[which(Age < 58)] <- 0
Age[which(Age >= 58)] <- 1
Age.1 <- Age[which(ImmuneTypes.NAT == 1)]
Age.2 <- Age[which(ImmuneTypes.NAT == 2)]
Age.3 <- Age[which(ImmuneTypes.NAT == 3)]
Age.4 <- Age[which(ImmuneTypes.NAT == 4)]
kruskal.test(list(Age.1, Age.2, Age.3, Age.4))

# 13: Preoperative radiotherapy status
pre.radio <- survData[names(ImmuneTypes.NAT), "术前放疗情况"]

# 14: Preoperative chemotherapy status
pre.chemo <- survData[names(ImmuneTypes.NAT), "术前化疗情况"]
pre.chemo.1 <- pre.chemo[which(ImmuneTypes.NAT == 1)]
pre.chemo.2 <- pre.chemo[which(ImmuneTypes.NAT == 2)]
pre.chemo.3 <- pre.chemo[which(ImmuneTypes.NAT == 3)]
pre.chemo.4 <- pre.chemo[which(ImmuneTypes.NAT == 4)]
kruskal.test(list(pre.chemo.1, pre.chemo.2, pre.chemo.3, pre.chemo.4))

# 15: Lymph node stage (N stage)
N <- survData[names(ImmuneTypes.NAT), "淋巴结分期"]
N.1 <- N[which(ImmuneTypes.NAT == 1)]
N.2 <- N[which(ImmuneTypes.NAT == 2)]
N.3 <- N[which(ImmuneTypes.NAT == 3)]
N.4 <- N[which(ImmuneTypes.NAT == 4)]
kruskal.test(list(N.1, N.2, N.3, N.4))

# Bar plot: N stage distribution by subtype (stacked proportion)
df <- data.frame(N = factor(survData[names(ImmuneTypes.NAT), "淋巴结分期"]),
                 Cluster = factor(ImmuneTypes.NAT, labels = c("Endothelial", "Hot", "Cold", "MSC")))

ggplot(df, aes(x = Cluster, fill = N)) +
  geom_bar(position = "fill", width = 0.8) +
  labs(x = NULL, y = "Percentage") +
  theme_classic()

fisher.test(table(df))
chisq.test(table(df))  # e.g., p-value = 0.0001365 (as noted in original)

# 16: Postoperative radiotherapy status (NA -> 0)
post.radio <- survData[names(ImmuneTypes.NAT), "术后放疗情况"]
post.radio[which(is.na(post.radio))] <- 0
post.radio.1 <- post.radio[which(ImmuneTypes.NAT == 1)]
post.radio.2 <- post.radio[which(ImmuneTypes.NAT == 2)]
post.radio.3 <- post.radio[which(ImmuneTypes.NAT == 3)]
post.radio.4 <- post.radio[which(ImmuneTypes.NAT == 4)]
kruskal.test(list(post.radio.1, post.radio.2, post.radio.3, post.radio.4))

# 17: Postoperative chemotherapy status (NA -> 0)
post.chemo <- survData[names(ImmuneTypes.NAT), "术后化疗情况"]
post.chemo[which(is.na(post.chemo))] <- 0
post.chemo.1 <- post.chemo[which(ImmuneTypes.NAT == 1)]
post.chemo.2 <- post.chemo[which(ImmuneTypes.NAT == 2)]
post.chemo.3 <- post.chemo[which(ImmuneTypes.NAT == 3)]
post.chemo.4 <- post.chemo[which(ImmuneTypes.NAT == 4)]
kruskal.test(list(post.chemo.1, post.chemo.2, post.chemo.3, post.chemo.4))

### 3.2.3 MHC molecules (HLA) analysis -----

# Load protein expression matrix with gene symbols (high-confidence, log2 centered)
load(file = "D:/Proteomics/Normal/NormalPrj/RData/Healthy_NAT_Tumor.noCorrected.High.Log2.center.GeneSymbol.20240319.RData")

NAT.exp <- Healthy_NAT_Tumor.Log2.center.GeneSymbol[, 21:144]
Tumor.exp <- Healthy_NAT_Tumor.Log2.center.GeneSymbol[, 145:268]

# Identify MHC genes (HLA genes)
MHCsets <- rownames(Healthy_NAT_Tumor.Log2.center.GeneSymbol)[grep("HLA", rownames(Healthy_NAT_Tumor.Log2.center.GeneSymbol))]

HLAI <- c("HLA-A", "HLA-B", "HLA-C", "HLA-E", "HLA-F", "HLA-G", "HLA-H")
HLAII <- setdiff(MHCsets, HLAI)

MHC.list <- list(HLAI = HLAI, HLAII = HLAII)

# Load precomputed MHC enrichment scores (e.g., HLAI/HLAII signatures)
load(file = "D:/Proteomics/Normal/NormalPrj/RData/MHC.es.20240318.RData")

# Standardize sample names in ImmuneTypes.NAT (patient IDs)
names(ImmuneTypes.NAT) <- sapply(
  X = names(ImmuneTypes.NAT),
  FUN = function(x)
    strsplit(x, "_")[[1]][1]
)

# NAT MHC enrichment score matrix (subset columns 21:144)
MHC.es.NAT <- MHC.es[, 21:144]
colnames(MHC.es.NAT) <- sapply(
  X = colnames(MHC.es.NAT),
  FUN = function(x)
    strsplit(x, "_")[[1]][1]
)

# 3.5.1 HLAI / HLAII enrichment scores across NAT immune subtypes (k = 4)

# HLAI
HLAI.1 <- MHC.es.NAT["HLAI", which(ImmuneTypes.NAT == 1)]
HLAI.2 <- MHC.es.NAT["HLAI", which(ImmuneTypes.NAT == 2)]
HLAI.3 <- MHC.es.NAT["HLAI", which(ImmuneTypes.NAT == 3)]
HLAI.4 <- MHC.es.NAT["HLAI", which(ImmuneTypes.NAT == 4)]
kruskal.test(list(HLAI.1, HLAI.2, HLAI.3, HLAI.4))

# HLAII
HLAII.1 <- MHC.es.NAT["HLAII", which(ImmuneTypes.NAT == 1)]
HLAII.2 <- MHC.es.NAT["HLAII", which(ImmuneTypes.NAT == 2)]
HLAII.3 <- MHC.es.NAT["HLAII", which(ImmuneTypes.NAT == 3)]
HLAII.4 <- MHC.es.NAT["HLAII", which(ImmuneTypes.NAT == 4)]
kruskal.test(list(HLAII.1, HLAII.2, HLAII.3, HLAII.4))


# 3.5.2 Differential analysis for individual HLA genes across subtypes (Kruskal-Wallis)
sig.matrix <- matrix(NA, nrow = length(MHCsets), ncol = 5)
rownames(sig.matrix) <- MHCsets
colnames(sig.matrix) <- c("mean.1", "mean.2", "mean.3", "mean.4", "kruskal.p")

for (i in 1:nrow(sig.matrix)) {
  IS1.i <- NAT.exp[MHCsets[i], IS1.NAT.idx]
  IS2.i <- NAT.exp[MHCsets[i], IS2.NAT.idx]
  IS3.i <- NAT.exp[MHCsets[i], IS3.NAT.idx]
  IS4.i <- NAT.exp[MHCsets[i], IS4.NAT.idx]
  
  kruskal.IS <- kruskal.test(list(IS1.i, IS2.i, IS3.i, IS4.i))
  
  sig.matrix[i, ] <- c(
    mean(IS1.i, na.rm = TRUE),
    mean(IS2.i, na.rm = TRUE),
    mean(IS3.i, na.rm = TRUE),
    mean(IS4.i, na.rm = TRUE),
    kruskal.IS$p.value
  )
}

sig.matrix.MHC.NAT <- sig.matrix
sig.matrix.NAT.MHC <- sig.matrix.MHC.NAT[which(sig.matrix.MHC.NAT[, "kruskal.p"] < 0.01), ]


# 3.5.3 One-vs-all comparison for each subtype (Wilcoxon test) + fold change on linear scale
sig.matrix <- matrix(NA, nrow = length(MHCsets), ncol = 12)
rownames(sig.matrix) <- MHCsets
colnames(sig.matrix) <- c(
  "fc1",
  "fc1.abs",
  "wilcox1.p",
  "fc2",
  "fc2.abs",
  "wilcox2.p",
  "fc3",
  "fc3.abs",
  "wilcox3.p",
  "fc4",
  "fc4.abs",
  "wilcox4.p"
)

for (i in 1:nrow(sig.matrix)) {
  # 1 vs (2,3,4)
  IS1.i <- na.omit(NAT.exp[MHCsets[i], IS1.NAT.idx])
  IS2.i <- na.omit(NAT.exp[MHCsets[i], c(IS2.NAT.idx, IS3.NAT.idx, IS4.NAT.idx)])
  wilcox.IS <- wilcox.test(x = IS1.i, y = IS2.i)
  fc.IS <- mean(2^IS1.i) / mean(2^IS2.i)  # convert log2 back to linear scale
  if (fc.IS > 1) {
    fc.abs.IS <- fc.IS
  } else {
    fc.abs.IS <- 1 / fc.IS
  }
  sig.matrix[i, 1:3] <- c(fc.IS, fc.abs.IS, wilcox.IS$p.value)
  
  # 2 vs (1,3,4)
  IS1.i <- na.omit(NAT.exp[MHCsets[i], IS2.NAT.idx])
  IS2.i <- na.omit(NAT.exp[MHCsets[i], c(IS1.NAT.idx, IS3.NAT.idx, IS4.NAT.idx)])
  wilcox.IS <- wilcox.test(x = IS1.i, y = IS2.i)
  fc.IS <- mean(2^IS1.i) / mean(2^IS2.i)
  if (fc.IS > 1) {
    fc.abs.IS <- fc.IS
  } else {
    fc.abs.IS <- 1 / fc.IS
  }
  sig.matrix[i, 4:6] <- c(fc.IS, fc.abs.IS, wilcox.IS$p.value)
  
  # 3 vs (1,2,4)
  IS1.i <- na.omit(NAT.exp[MHCsets[i], IS3.NAT.idx])
  IS2.i <- na.omit(NAT.exp[MHCsets[i], c(IS1.NAT.idx, IS2.NAT.idx, IS4.NAT.idx)])
  wilcox.IS <- wilcox.test(x = IS1.i, y = IS2.i)
  fc.IS <- mean(2^IS1.i) / mean(2^IS2.i)
  if (fc.IS > 1) {
    fc.abs.IS <- fc.IS
  } else {
    fc.abs.IS <- 1 / fc.IS
  }
  sig.matrix[i, 7:9] <- c(fc.IS, fc.abs.IS, wilcox.IS$p.value)
  
  # 4 vs (1,2,3)
  IS1.i <- na.omit(NAT.exp[MHCsets[i], IS4.NAT.idx])
  IS2.i <- na.omit(NAT.exp[MHCsets[i], c(IS1.NAT.idx, IS2.NAT.idx, IS3.NAT.idx)])
  wilcox.IS <- wilcox.test(x = IS1.i, y = IS2.i)
  fc.IS <- mean(2^IS1.i) / mean(2^IS2.i)
  if (fc.IS > 1) {
    fc.abs.IS <- fc.IS
  } else {
    fc.abs.IS <- 1 / fc.IS
  }
  sig.matrix[i, 10:12] <- c(fc.IS, fc.abs.IS, wilcox.IS$p.value)
}

sig.matrix.MHC.NAT.onevsall <- sig.matrix

# Feature selection (fc > 1.2 and p < 0.05)
MHC.feats1 <- rownames(sig.matrix.MHC.NAT.onevsall)[which(sig.matrix.MHC.NAT.onevsall[, "fc1"] > 1.2 &
                                                            sig.matrix.MHC.NAT.onevsall[, "wilcox1.p"] < 0.05)]
MHC.feats2 <- rownames(sig.matrix.MHC.NAT.onevsall)[which(sig.matrix.MHC.NAT.onevsall[, "fc2"] > 1.2 &
                                                            sig.matrix.MHC.NAT.onevsall[, "wilcox2.p"] < 0.05)]
MHC.feats3 <- rownames(sig.matrix.MHC.NAT.onevsall)[which(sig.matrix.MHC.NAT.onevsall[, "fc3"] > 1.2 &
                                                            sig.matrix.MHC.NAT.onevsall[, "wilcox3.p"] < 0.05)]
MHC.feats4 <- rownames(sig.matrix.MHC.NAT.onevsall)[which(sig.matrix.MHC.NAT.onevsall[, "fc4"] > 1.2 &
                                                            sig.matrix.MHC.NAT.onevsall[, "wilcox4.p"] < 0.05)]

# Manually selected HLA genes for visualization
MHC.feats.sel <- c("HLA-DRB3", "HLA-DRB4")


# 3.5.4 Heatmap of selected HLA genes across NAT immune subtypes

# NOTE: In the original code, d is reassigned multiple times.
# Only the LAST assignment takes effect, i.e., d uses MHC.feats.sel here.
d <- NAT.exp[rownames(sig.matrix.NAT.MHC), ]
d <- NAT.exp[unique(c(MHC.feats1, MHC.feats2, MHC.feats3, MHC.feats4)), ]
d <- NAT.exp[MHC.feats.sel, ]

sig.matrix.MHC.NAT.onevsall[rownames(d), ]

annotation_col <- data.frame(
  Subtype = factor(
    ImmuneTypes.NAT,
    levels = 1:4,
    labels = c("NAT.IS1", "NAT.IS2", "NAT.IS3", "NAT.IS4")
  ),
  check.names = FALSE
)

# IMPORTANT: This assumes colnames(d) matches names(ImmuneTypes.NAT) (same IDs and order).
rownames(annotation_col) <- colnames(d)

# Annotation colors
ann_colors <- list(
  Subtype = c(
    NAT.IS1 = "#43CD80",
    NAT.IS2 = "#FFA500",
    NAT.IS3 = "#FF0000",
    NAT.IS4 = "#8B2500"
  )
)

# Heatmap color scale (custom breaks + palette)
bk <- c(seq(min(d, na.rm = TRUE), -0.01, by = 0.01), seq(0, max(d, na.rm = TRUE), by = 0.01))

mycolor <- c(
  colorRampPalette(colors = "blue")(length(which(bk < -2))),
  colorRampPalette(colors = c("blue", "white"))(length(which(bk >= -2 &
                                                               bk < 0))),
  colorRampPalette(colors = c("white", "red"))(length(which(bk >= 0 &
                                                              bk < 2))),
  colorRampPalette(colors = c("red"))(length(which(bk >= 2)))
)

library(pheatmap)

ph <- pheatmap(
  d[, c(IS1.NAT.idx, IS2.NAT.idx, IS3.NAT.idx, IS4.NAT.idx)],
  annotation_col = annotation_col,
  annotation_row = NA,
  annotation_colors = ann_colors,
  scale = "none",
  cluster_cols = FALSE,
  cluster_rows = FALSE,
  annotation_names_row = FALSE,
  annotation_names_col = TRUE,
  show_rownames = TRUE,
  show_colnames = FALSE,
  color = mycolor,
  breaks = bk,
  clustering_distance_rows = "euclidean",
  main = "NAT 4 Immune subtype",
  fontsize = 8,
  fontsize_row = 6,
  fontsize_col = 6
)

### 3.2.4 CD Molecules (CD markers) analysis --------

# Load CD molecules reference data (Excel sheet containing NCBI names and Gene names)
library(readxl)
CDs <- read_excel(path = "D:/Proteomics/Normal/Reference/CD molecules/CD molecules 20240320.xlsx",
                  sheet = 1,
                  col_types = NULL)

# Extract common CD genes between the CD dataset and the expression matrix
CDsets <- intersect(CDs$NCBI_NAME,
                    rownames(Healthy_NAT_Tumor.Log2.center.GeneSymbol))
CDsets.df <- data.frame(GeneSymbol = CDsets, Name = rep(NA, length = length(CDsets)))

# Map Gene Symbols to their respective Gene Names
for (i in 1:nrow(CDsets.df)) {
  idx <- which(CDs$NCBI_NAME == CDsets[i])
  CDsets.df$Name[i] <- CDs$GENE_NAME[idx]
}

# 1 NAT Immunity subtype analysis for CD markers (Kruskal-Wallis test)

sig.matrix <- matrix(NA, nrow = length(CDsets), ncol = 5)
rownames(sig.matrix) <- CDsets
colnames(sig.matrix) <- c("mean.1", "mean.2", "mean.3", "mean.4", "kruskal.p")

for (i in 1:nrow(sig.matrix)) {
  # Extract expression data for each immune subtype
  IS1.i <- na.omit(NAT.exp[CDsets[i], IS1.NAT.idx])
  IS2.i <- na.omit(NAT.exp[CDsets[i], IS2.NAT.idx])
  IS3.i <- na.omit(NAT.exp[CDsets[i], IS3.NAT.idx])
  IS4.i <- na.omit(NAT.exp[CDsets[i], IS4.NAT.idx])
  
  # Ensure each immune subtype has at least 50% samples with non-missing data
  if (length(IS1.i) >= (0.5 * length(IS1.NAT.idx)) &
      length(IS2.i) >= (0.5 * length(IS2.NAT.idx)) &
      length(IS3.i) >= (0.5 * length(IS3.NAT.idx)) &
      length(IS4.i) >= (0.5 * length(IS4.NAT.idx))) {
    # Perform Kruskal-Wallis test to check differences between subtypes
    kruskal.IS <- kruskal.test(list(IS1.i, IS2.i, IS3.i, IS4.i))
    
    # Save mean expression values and p-value
    sig.matrix[i, ] <- c(
      mean(IS1.i, na.rm = TRUE),
      mean(IS2.i, na.rm = TRUE),
      mean(IS3.i, na.rm = TRUE),
      mean(IS4.i, na.rm = TRUE),
      kruskal.IS$p.value
    )
  } else {
    print(
      paste0(
        CDsets[i],
        ": length(IS1): ",
        length(IS1.i),
        ": length(IS2): ",
        length(IS2.i),
        ": length(IS3): ",
        length(IS3.i),
        ": length(IS4): ",
        length(IS4.i)
      )
    )
  }
}

# Remove genes with missing Kruskal-Wallis p-values
sig.matrix.CD.NAT <- na.omit(sig.matrix)
sig.matrix.NAT.CD <- sig.matrix.CD.NAT[which(sig.matrix.CD.NAT[, "kruskal.p"] < 0.01), ]

# 2 One-vs-All comparison for CD markers (Wilcoxon test + fold change)

sig.matrix <- matrix(NA, nrow = length(CDsets), ncol = 12)
rownames(sig.matrix) <- CDsets
colnames(sig.matrix) <- c(
  "fc1",
  "fc1.abs",
  "wilcox1.p",
  "fc2",
  "fc2.abs",
  "wilcox2.p",
  "fc3",
  "fc3.abs",
  "wilcox3.p",
  "fc4",
  "fc4.abs",
  "wilcox4.p"
)

# Perform one-vs-all comparisons
for (i in 1:nrow(sig.matrix)) {
  # 1 vs (2,3,4)
  IS1.i <- na.omit(NAT.exp[CDsets[i], IS1.NAT.idx])
  IS2.i <- na.omit(NAT.exp[CDsets[i], c(IS2.NAT.idx, IS3.NAT.idx, IS4.NAT.idx)])
  wilcox.IS <- wilcox.test(x = IS1.i, y = IS2.i)
  fc.IS <- mean(2^IS1.i) / mean(2^IS2.i)  # Convert log2 scale to linear scale
  fc.abs.IS <- ifelse(fc.IS > 1, fc.IS, 1 / fc.IS)
  sig.matrix[i, 1:3] <- c(fc.IS, fc.abs.IS, wilcox.IS$p.value)
  
  # 2 vs (1,3,4)
  IS1.i <- na.omit(NAT.exp[CDsets[i], IS2.NAT.idx])
  IS2.i <- na.omit(NAT.exp[CDsets[i], c(IS1.NAT.idx, IS3.NAT.idx, IS4.NAT.idx)])
  wilcox.IS <- wilcox.test(x = IS1.i, y = IS2.i)
  fc.IS <- mean(2^IS1.i) / mean(2^IS2.i)
  fc.abs.IS <- ifelse(fc.IS > 1, fc.IS, 1 / fc.IS)
  sig.matrix[i, 4:6] <- c(fc.IS, fc.abs.IS, wilcox.IS$p.value)
  
  # 3 vs (1,2,4)
  IS1.i <- na.omit(NAT.exp[CDsets[i], IS3.NAT.idx])
  IS2.i <- na.omit(NAT.exp[CDsets[i], c(IS1.NAT.idx, IS2.NAT.idx, IS4.NAT.idx)])
  wilcox.IS <- wilcox.test(x = IS1.i, y = IS2.i)
  fc.IS <- mean(2^IS1.i) / mean(2^IS2.i)
  fc.abs.IS <- ifelse(fc.IS > 1, fc.IS, 1 / fc.IS)
  sig.matrix[i, 7:9] <- c(fc.IS, fc.abs.IS, wilcox.IS$p.value)
  
  # 4 vs (1,2,3)
  IS1.i <- na.omit(NAT.exp[CDsets[i], IS4.NAT.idx])
  IS2.i <- na.omit(NAT.exp[CDsets[i], c(IS1.NAT.idx, IS2.NAT.idx, IS3.NAT.idx)])
  wilcox.IS <- wilcox.test(x = IS1.i, y = IS2.i)
  fc.IS <- mean(2^IS1.i) / mean(2^IS2.i)
  fc.abs.IS <- ifelse(fc.IS > 1, fc.IS, 1 / fc.IS)
  sig.matrix[i, 10:12] <- c(fc.IS, fc.abs.IS, wilcox.IS$p.value)
}

sig.matrix.CD.NAT.onevsall <- sig.matrix

# 3 Feature selection (fc > 1.2 and p < 0.01)

# Select features based on fold change and p-value threshold
CD.feats1 <- rownames(sig.matrix.CD.NAT.onevsall)[which(sig.matrix.CD.NAT.onevsall[, "fc1"] > 1.2 &
                                                          sig.matrix.CD.NAT.onevsall[, "wilcox1.p"] < 0.01)]
CD.feats2 <- rownames(sig.matrix.CD.NAT.onevsall)[which(sig.matrix.CD.NAT.onevsall[, "fc2"] > 1.2 &
                                                          sig.matrix.CD.NAT.onevsall[, "wilcox2.p"] < 0.01)]
CD.feats3 <- rownames(sig.matrix.CD.NAT.onevsall)[which(sig.matrix.CD.NAT.onevsall[, "fc3"] > 1.2 &
                                                          sig.matrix.CD.NAT.onevsall[, "wilcox3.p"] < 0.01)]
CD.feats4 <- rownames(sig.matrix.CD.NAT.onevsall)[which(sig.matrix.CD.NAT.onevsall[, "fc4"] > 1.2 &
                                                          sig.matrix.CD.NAT.onevsall[, "wilcox4.p"] < 0.01)]

# 4 Heatmap of CD markers for NAT immune subtypes

# Prepare data for heatmap visualization
d <- t(scale(t(NAT.exp[rownames(sig.matrix.NAT.CD), ])))
d <- t(scale(t(NAT.exp[unique(c(CD.feats1, CD.feats2, CD.feats3, CD.feats4)), ])))

# Prepare annotation for columns (subtypes)
annotation_col <- data.frame(
  Subtype = factor(
    ImmuneTypes.NAT,
    levels = 1:4,
    labels = c("NAT.IS1", "NAT.IS2", "NAT.IS3", "NAT.IS4")
  ),
  check.names = FALSE
)

rownames(annotation_col) <- colnames(d)

# Define annotation colors
ann_colors <- list(
  Subtype = c(
    NAT.IS1 = "#43CD80",
    NAT.IS2 = "#FFA500",
    NAT.IS3 = "#FF0000",
    NAT.IS4 = "#8B2500"
  )
)

# Set heatmap colors
mycolor <- colorRampPalette(colors = c("green", "white", "red"))(100)

# Create breaks for the heatmap
bk <- c(seq(min(d, na.rm = TRUE), -0.01, by = 0.01), seq(0, max(d, na.rm = TRUE), by = 0.01))

# Generate the heatmap
ph <- pheatmap(
  d[, c(IS1.NAT.idx, IS2.NAT.idx, IS3.NAT.idx, IS4.NAT.idx)],
  annotation_col = annotation_col,
  annotation_row = NA,
  annotation_colors = ann_colors,
  scale = "none",
  cluster_cols = FALSE,
  cluster_rows = FALSE,
  annotation_names_row = FALSE,
  annotation_names_col = TRUE,
  show_rownames = TRUE,
  show_colnames = FALSE,
  color = mycolor,
  gaps_col = c(30, 58, 101),
  breaks = bk,
  clustering_distance_rows = "euclidean",
  main = "NAT 4 Immune subtype",
  fontsize = 8,
  fontsize_row = 8,
  fontsize_col = 6
)


### 3.2.5 KEGG Pathways Analysis -----------

# Load KEGG gene set (c2.kegg from MSigDB)
library("GSEABase")
KEGG.sets <- getGmt("D:/Proteomics/ssGSEA/c2.cp.kegg_legacy.v2023.2.Hs.symbols.gmt")

# Inspect the names of the KEGG sets
names(KEGG.sets)
KEGG.list <- geneIds(KEGG.sets)

# Load GSVA results for NAT and Tumor
load(file = "D:/Proteomics/Normal/NormalPrj/RData/Healthy_NAT_Tumor.GSVA.GeneSymbol.20231027.RData")

# Perform GSVA (Gene Set Variation Analysis)
gsvaPar <- gsvaParam(exprData = Healthy_NAT_Tumor.GSVA.GeneSymbol, geneSets = KEGG.list)

# Calculate the GSVA scores for KEGG pathways
KEGG.es <- gsva(gsvaPar, verbose = FALSE)
# Optionally save the result
# save(KEGG.es, file = "D:/Proteomics/Normal/NormalPrj/RData/KEGG.es.20240318.RData")
load(file = "D:/Proteomics/Normal/NormalPrj/RData/KEGG.es.20240318.RData")

# Separate the GSVA scores for NAT and Tumor
KEGG.es.NAT <- KEGG.es[, 21:144]
KEGG.es.Tumor <- KEGG.es[, 145:268]

# 1 KEGG Pathways Analysis for NAT Immune Subtypes (Kruskal-Wallis Test)

# Initialize a matrix to store results
sig.matrix <- matrix(NA, nrow = nrow(KEGG.es), ncol = 5)
rownames(sig.matrix) <- rownames(KEGG.es)
colnames(sig.matrix) <- c("mean.1", "mean.2", "mean.3", "mean.4", "kruskal.p")

# Perform Kruskal-Wallis test for each KEGG pathway
for (i in 1:nrow(sig.matrix)) {
  IS1.i <- na.omit(KEGG.es.NAT[i, IS1.NAT.idx])
  IS2.i <- na.omit(KEGG.es.NAT[i, IS2.NAT.idx])
  IS3.i <- na.omit(KEGG.es.NAT[i, IS3.NAT.idx])
  IS4.i <- na.omit(KEGG.es.NAT[i, IS4.NAT.idx])
  
  # Ensure each immune subtype has enough data (at least 50% of samples)
  if (length(IS1.i) >= (0.5 * length(IS1.NAT.idx)) &
      length(IS2.i) >= (0.5 * length(IS2.NAT.idx)) &
      length(IS3.i) >= (0.5 * length(IS3.NAT.idx)) &
      length(IS4.i) >= (0.5 * length(IS4.NAT.idx))) {
    # Perform Kruskal-Wallis test and save results
    kruskal.IS <- kruskal.test(list(IS1.i, IS2.i, IS3.i, IS4.i))
    
    sig.matrix[i, ] <- c(
      mean(IS1.i, na.rm = TRUE),
      mean(IS2.i, na.rm = TRUE),
      mean(IS3.i, na.rm = TRUE),
      mean(IS4.i, na.rm = TRUE),
      kruskal.IS$p.value
    )
  } else {
    print(
      paste0(
        KEGG.sets[i],
        ": length(IS1): ",
        length(IS1.i),
        ": length(IS2): ",
        length(IS2.i),
        ": length(IS3): ",
        length(IS3.i),
        ": length(IS4): ",
        length(IS4.i)
      )
    )
  }
}

# Filter significant KEGG pathways (p < 0.01)
sig.matrix.KEGG.NAT <- sig.matrix
sig.matrix.NAT.KEGG <- sig.matrix.KEGG.NAT[which(sig.matrix.KEGG.NAT[, "kruskal.p"] < 0.01), ]

# 2 One-vs-All Comparison for KEGG Pathways (Wilcoxon Test + Fold Change)

# Initialize matrix for one-vs-all comparisons
sig.matrix <- matrix(NA, nrow = nrow(KEGG.es), ncol = 12)
rownames(sig.matrix) <- rownames(KEGG.es)
colnames(sig.matrix) <- c(
  "fc1",
  "fc1.abs",
  "wilcox1.p",
  "fc2",
  "fc2.abs",
  "wilcox2.p",
  "fc3",
  "fc3.abs",
  "wilcox3.p",
  "fc4",
  "fc4.abs",
  "wilcox4.p"
)

# Perform one-vs-all comparisons for each KEGG pathway
for (i in 1:nrow(sig.matrix)) {
  # 1 vs (2,3,4)
  IS1.i <- na.omit(KEGG.es.NAT[i, IS1.NAT.idx])
  IS2.i <- na.omit(KEGG.es.NAT[i, c(IS2.NAT.idx, IS3.NAT.idx, IS4.NAT.idx)])
  wilcox.IS <- wilcox.test(x = IS1.i, y = IS2.i)
  fc.IS <- mean(2^IS1.i) / mean(2^IS2.i)  # Convert log2 scale to linear scale
  fc.abs.IS <- ifelse(fc.IS > 1, fc.IS, 1 / fc.IS)
  sig.matrix[i, 1:3] <- c(fc.IS, fc.abs.IS, wilcox.IS$p.value)
  
  # 2 vs (1,3,4)
  IS1.i <- na.omit(KEGG.es.NAT[i, IS2.NAT.idx])
  IS2.i <- na.omit(KEGG.es.NAT[i, c(IS1.NAT.idx, IS3.NAT.idx, IS4.NAT.idx)])
  wilcox.IS <- wilcox.test(x = IS1.i, y = IS2.i)
  fc.IS <- mean(2^IS1.i) / mean(2^IS2.i)
  fc.abs.IS <- ifelse(fc.IS > 1, fc.IS, 1 / fc.IS)
  sig.matrix[i, 4:6] <- c(fc.IS, fc.abs.IS, wilcox.IS$p.value)
  
  # 3 vs (1,2,4)
  IS1.i <- na.omit(KEGG.es.NAT[i, IS3.NAT.idx])
  IS2.i <- na.omit(KEGG.es.NAT[i, c(IS1.NAT.idx, IS2.NAT.idx, IS4.NAT.idx)])
  wilcox.IS <- wilcox.test(x = IS1.i, y = IS2.i)
  fc.IS <- mean(2^IS1.i) / mean(2^IS2.i)
  fc.abs.IS <- ifelse(fc.IS > 1, fc.IS, 1 / fc.IS)
  sig.matrix[i, 7:9] <- c(fc.IS, fc.abs.IS, wilcox.IS$p.value)
  
  # 4 vs (1,2,3)
  IS1.i <- na.omit(KEGG.es.NAT[i, IS4.NAT.idx])
  IS2.i <- na.omit(KEGG.es.NAT[i, c(IS1.NAT.idx, IS2.NAT.idx, IS3.NAT.idx)])
  wilcox.IS <- wilcox.test(x = IS1.i, y = IS2.i)
  fc.IS <- mean(2^IS1.i) / mean(2^IS2.i)
  fc.abs.IS <- ifelse(fc.IS > 1, fc.IS, 1 / fc.IS)
  sig.matrix[i, 10:12] <- c(fc.IS, fc.abs.IS, wilcox.IS$p.value)
}

sig.matrix.KEGG.NAT.onevsall <- sig.matrix

# 3 Feature Selection (fc > 1.2 and p < 0.01)

# Select significant KEGG pathways based on fold change and p-value
KEGG.feats1 <- rownames(sig.matrix.KEGG.NAT.onevsall)[which(sig.matrix.KEGG.NAT.onevsall[, "fc1"] > 1.2 &
                                                              sig.matrix.KEGG.NAT.onevsall[, "wilcox1.p"] < 0.01)]
KEGG.feats2 <- rownames(sig.matrix.KEGG.NAT.onevsall)[which(sig.matrix.KEGG.NAT.onevsall[, "fc2"] > 1.2 &
                                                              sig.matrix.KEGG.NAT.onevsall[, "wilcox2.p"] < 0.01)]
KEGG.feats3 <- rownames(sig.matrix.KEGG.NAT.onevsall)[which(sig.matrix.KEGG.NAT.onevsall[, "fc3"] > 1.2 &
                                                              sig.matrix.KEGG.NAT.onevsall[, "wilcox3.p"] < 0.01)]
KEGG.feats4 <- rownames(sig.matrix.KEGG.NAT.onevsall)[which(sig.matrix.KEGG.NAT.onevsall[, "fc4"] > 1.2 &
                                                              sig.matrix.KEGG.NAT.onevsall[, "wilcox4.p"] < 0.01)]

# 4 Heatmap for KEGG Pathways (NAT Immune Subtypes)

# Prepare data for heatmap visualization
d <- t(scale(t(KEGG.es.NAT[rownames(sig.matrix.NAT.KEGG), ])))

# Prepare annotation for columns (immune subtypes)
annotation_col <- data.frame(
  Subtype = factor(
    ImmuneTypes.NAT,
    levels = 1:4,
    labels = c("NAT.IS1", "NAT.IS2", "NAT.IS3", "NAT.IS4")
  ),
  check.names = FALSE
)

rownames(annotation_col) <- colnames(d)

# Define annotation colors
ann_colors <- list(
  Subtype = c(
    NAT.IS1 = "#43CD80",
    NAT.IS2 = "#FFA500",
    NAT.IS3 = "#FF0000",
    NAT.IS4 = "#8B2500"
  )
)

# Set heatmap colors
mycolor <- colorRampPalette(colors = c("green", "white", "red"))(100)

# Create breaks for the heatmap
bk <- c(seq(min(d, na.rm = TRUE), -0.01, by = 0.01), seq(0, max(d, na.rm = TRUE), by = 0.01))

# Generate the heatmap
ph <- pheatmap(
  d[, c(IS1.NAT.idx, IS2.NAT.idx, IS3.NAT.idx, IS4.NAT.idx)],
  annotation_col = annotation_col,
  annotation_row = NA,
  annotation_colors = ann_colors,
  scale = "none",
  cluster_cols = FALSE,
  cluster_rows = FALSE,
  annotation_names_row = FALSE,
  annotation_names_col = TRUE,
  show_rownames = TRUE,
  show_colnames = FALSE,
  color = mycolor,
  gaps_col = c(30, 58, 101),
  breaks = bk,
  clustering_distance_rows = "euclidean",
  main = "NAT 4 Immune subtype",
  fontsize = 8,
  fontsize_row = 6,
  fontsize_col = 6
)

### 3.2.6 Hallmark --------
# Read Hallmark's GMT file
library("GSEABase")
Hallmark.sets = getGmt("D:/Proteomics/ssGSEA/h.all.v2023.2.Hs.symbols.gmt")

names(Hallmark.sets)
Hallmark.list = geneIds(Hallmark.sets)

load(file = "D:/Proteomics/Normal/NormalPrj/RData/Healthy_NAT_Tumor.GSVA.GeneSymbol.20231027.RData")

# GSVA
library("GSVA")
gsvaPar <- gsvaParam(exprData = Healthy_NAT_Tumor.GSVA.GeneSymbol, geneSets = Hallmark.list)

Hallmark.es <- gsva(gsvaPar, verbose = FALSE)
# save(Hallmark.es, file = "D:/Proteomics/Normal/NormalPrj/RData/Hallmark.es.20240318.RData")
load(file = "D:/Proteomics/Normal/NormalPrj/RData/Hallmark.es.20240318.RData")

Hallmark.es.NAT = Hallmark.es[, 21:144]
Hallmark.es.Tumor = Hallmark.es[, 145:268]

# NAT
sig.matrix = matrix(NA, nrow = nrow(Hallmark.es), ncol = 5)
rownames(sig.matrix) = rownames(Hallmark.es)
colnames(sig.matrix) = c("mean.1", "mean.2", "mean.3", "mean.4", "kruskal.p")

for (i in 1:nrow(sig.matrix)) {
  IS1.i = na.omit(Hallmark.es.NAT[i, IS1.NAT.idx])
  IS2.i = na.omit(Hallmark.es.NAT[i, IS2.NAT.idx])
  IS3.i = na.omit(Hallmark.es.NAT[i, IS3.NAT.idx])
  IS4.i = na.omit(Hallmark.es.NAT[i, IS4.NAT.idx])
  
  if (length(IS1.i) >= (0.5 * length(IS1.NAT.idx)) &
      length(IS2.i) >= (0.5 * length(IS2.NAT.idx)) &
      length(IS3.i) >= (0.5 * length(IS3.NAT.idx)) &
      length(IS4.i) >= (0.5 * length(IS4.NAT.idx))) {
    kruskal.IS = kruskal.test(list(IS1.i, IS2.i, IS3.i, IS4.i))
    
    sig.matrix[i, ] = c(
      mean(IS1.i, na.rm = TRUE),
      mean(IS2.i, na.rm = TRUE),
      mean(IS3.i, na.rm = TRUE),
      mean(IS4.i, na.rm = TRUE),
      kruskal.IS$p.value
    )
  } else{
    print(
      paste0(
        CDsets[i],
        ": length(IS1): ",
        length(IS1.i),
        ": length(IS2): ",
        length(IS2.i),
        ": length(IS3): ",
        length(IS3.i),
        ": length(IS4): ",
        length(IS4.i)
      )
    )
  }
}
sig.matrix.Hallmark.NAT = sig.matrix
sig.matrix.NAT.Hallmark = sig.matrix.Hallmark.NAT[which(sig.matrix.Hallmark.NAT[, "kruskal.p"] < 0.01), ]


# one vs all
sig.matrix = matrix(NA, nrow = nrow(Hallmark.es), ncol = 12)
rownames(sig.matrix) = rownames(Hallmark.es)
colnames(sig.matrix) = c(
  "fc1",
  "fc1.abs",
  "wilcox1.p",
  "fc2",
  "fc2.abs",
  "wilcox2.p",
  "fc3",
  "fc3.abs",
  "wilcox3.p",
  "fc4",
  "fc4.abs",
  "wilcox4.p"
)

for (i in 1:nrow(sig.matrix)) {
  # 1 vs 2,3,4
  IS1.i = na.omit(Hallmark.es.NAT[i, IS1.NAT.idx])
  IS2.i = na.omit(Hallmark.es.NAT[i, c(IS2.NAT.idx, IS3.NAT.idx, IS4.NAT.idx)])
  wilcox.IS = wilcox.test(x = IS1.i, y = IS2.i)
  fc.IS = mean(2^IS1.i) / mean(2^IS2.i)
  if (fc.IS > 1) {
    fc.abs.IS = fc.IS
  } else{
    fc.abs.IS = 1 / fc.IS
  }
  sig.matrix[i, 1:3] = c(fc.IS, fc.abs.IS, wilcox.IS$p.value)
  
  # 2 vs 1,3,4
  IS1.i = na.omit(Hallmark.es.NAT[i, IS2.NAT.idx])
  IS2.i = na.omit(Hallmark.es.NAT[i, c(IS1.NAT.idx, IS3.NAT.idx, IS4.NAT.idx)])
  wilcox.IS = wilcox.test(x = IS1.i, y = IS2.i)
  fc.IS = mean(2^IS1.i) / mean(2^IS2.i)
  if (fc.IS > 1) {
    fc.abs.IS = fc.IS
  } else{
    fc.abs.IS = 1 / fc.IS
  }
  sig.matrix[i, 4:6] = c(fc.IS, fc.abs.IS, wilcox.IS$p.value)
  
  # 3 vs 1,2,4
  IS1.i = na.omit(Hallmark.es.NAT[i, IS3.NAT.idx])
  IS2.i = na.omit(Hallmark.es.NAT[i, c(IS1.NAT.idx, IS2.NAT.idx, IS4.NAT.idx)])
  wilcox.IS = wilcox.test(x = IS1.i, y = IS2.i)
  fc.IS = mean(2^IS1.i) / mean(2^IS2.i)
  if (fc.IS > 1) {
    fc.abs.IS = fc.IS
  } else{
    fc.abs.IS = 1 / fc.IS
  }
  sig.matrix[i, 7:9] = c(fc.IS, fc.abs.IS, wilcox.IS$p.value)
  
  # 4 vs 1,2,3
  IS1.i = na.omit(Hallmark.es.NAT[i, IS4.NAT.idx])
  IS2.i = na.omit(Hallmark.es.NAT[i, c(IS1.NAT.idx, IS2.NAT.idx, IS3.NAT.idx)])
  wilcox.IS = wilcox.test(x = IS1.i, y = IS2.i)
  fc.IS = mean(2^IS1.i) / mean(2^IS2.i)
  if (fc.IS > 1) {
    fc.abs.IS = fc.IS
  } else{
    fc.abs.IS = 1 / fc.IS
  }
  sig.matrix[i, 10:12] = c(fc.IS, fc.abs.IS, wilcox.IS$p.value)
}
sig.matrix.Hallmark.NAT.onevsall = sig.matrix

Hallmark.feats1 = rownames(sig.matrix.Hallmark.NAT.onevsall)[which(sig.matrix.Hallmark.NAT.onevsall[, "fc1"] > 1.2 &
                                                                     sig.matrix.Hallmark.NAT.onevsall[, "wilcox1.p"] < 0.01)]
Hallmark.feats2 = rownames(sig.matrix.Hallmark.NAT.onevsall)[which(sig.matrix.Hallmark.NAT.onevsall[, "fc2"] > 1.2 &
                                                                     sig.matrix.Hallmark.NAT.onevsall[, "wilcox2.p"] < 0.01)]
Hallmark.feats3 = rownames(sig.matrix.Hallmark.NAT.onevsall)[which(sig.matrix.Hallmark.NAT.onevsall[, "fc3"] > 1.2 &
                                                                     sig.matrix.Hallmark.NAT.onevsall[, "wilcox3.p"] < 0.01)]
Hallmark.feats4 = rownames(sig.matrix.Hallmark.NAT.onevsall)[which(sig.matrix.Hallmark.NAT.onevsall[, "fc4"] > 1.2 &
                                                                     sig.matrix.Hallmark.NAT.onevsall[, "wilcox4.p"] < 0.01)]


# heatmap
d = t(scale(t(Hallmark.es.NAT[rownames(sig.matrix.NAT.Hallmark), ])))
d = Hallmark.es.NAT[rownames(sig.matrix.NAT.Hallmark), ]

sig.matrix.Hallmark.NAT.onevsall[Hallmark.feats2, ]

annotation_col = data.frame(
  Subtype = factor(
    ImmuneTypes.NAT,
    levels = 1:4,
    labels = c("NAT.IS1", "NAT.IS2", "NAT.IS3", "NAT.IS4")
  ),
  check.names = FALSE
)

rownames(annotation_col) = colnames(d)

# Set colors
ann_colors = list(
  Subtype = c(
    NAT.IS1 = "#43CD80",
    NAT.IS2 = "#FFA500",
    NAT.IS3 = "#FF0000",
    NAT.IS4 = "#8B2500"
  )
)

# Heatmap colors
mycolor <- colorRampPalette(colors = c("green", "white", "red"))(100)
# mycolor <- colorRampPalette(colors = c("blue","white","red"))(100)
library("gplots")
# mycolor <- greenred(75)


bk <- c(seq(min(d, na.rm = TRUE), -0.01, by = 0.01), seq(0, max(d, na.rm = TRUE), by =
                                                           0.01))
mycolor <- c(
  colorRampPalette(colors = "blue")(length(which(bk < -2))),
  colorRampPalette(colors = c("blue", "white"))(length(which(bk >=
                                                               -2 & bk < 0))),
  colorRampPalette(colors = c("white", "red"))(length(which(bk >=
                                                              0 & bk < 2))),
  colorRampPalette(colors = c("red"))(length(which(bk >= 2)))
)

# Heatmap d[,col.order]
ph <- pheatmap(
  d[, c(IS1.NAT.idx, IS2.NAT.idx, IS3.NAT.idx, IS4.NAT.idx)],
  annotation_col = annotation_col,
  annotation_row = NA,
  annotation_colors = ann_colors,
  scale = "none",
  cluster_cols = FALSE,
  cluster_rows = FALSE,
  annotation_names_row = FALSE,
  annotation_names_col = TRUE,
  show_rownames = TRUE,
  show_colnames = FALSE,
  color = mycolor,
  breaks = bk,
  # clustering_distance_cols = "euclidean",
  clustering_distance_rows = "euclidean",
  # euclidean correlation
  # clustering_distance_cols = as.dist((1-cor(d, method = "spearman"))),
  # clustering_distance_rows = as.dist((1-cor(t(d), method = "spearman"))),
  main = "NAT 4 Immune subtype",
  fontsize = 8,
  fontsize_row = 6,
  fontsize_col = 6
)

### 3.2.7 GO --------
# Read GO's GMT file
library("GSEABase")
GO.sets = getGmt("D:/Proteomics/ssGSEA/c5.go.v2023.2.Hs.symbols.gmt")

names(GO.sets)
GO.list = geneIds(GO.sets)

load(file = "D:/Proteomics/Normal/NormalPrj/RData/Healthy_NAT_Tumor.GSVA.GeneSymbol.20231027.RData")

# GSVA
library("GSVA")
gsvaPar <- gsvaParam(exprData = Healthy_NAT_Tumor.GSVA.GeneSymbol, geneSets = GO.list)

GO.es <- gsva(gsvaPar, verbose = FALSE)
# save(GO.es, file = "D:/Proteomics/Normal/NormalPrj/RData/GO.es.20240318.RData")
load(file = "D:/Proteomics/Normal/NormalPrj/RData/GO.es.20240318.RData")

GO.es.NAT = GO.es[, 21:144]
GO.es.Tumor = GO.es[, 145:268]

# NAT
sig.matrix = matrix(NA, nrow = nrow(GO.es), ncol = 5)
rownames(sig.matrix) = rownames(GO.es)
colnames(sig.matrix) = c("mean.1", "mean.2", "mean.3", "mean.4", "kruskal.p")

for (i in 1:nrow(sig.matrix)) {
  IS1.i = na.omit(GO.es.NAT[i, IS1.NAT.idx])
  IS2.i = na.omit(GO.es.NAT[i, IS2.NAT.idx])
  IS3.i = na.omit(GO.es.NAT[i, IS3.NAT.idx])
  IS4.i = na.omit(GO.es.NAT[i, IS4.NAT.idx])
  
  if (length(IS1.i) >= (0.5 * length(IS1.NAT.idx)) &
      length(IS2.i) >= (0.5 * length(IS2.NAT.idx)) &
      length(IS3.i) >= (0.5 * length(IS3.NAT.idx)) &
      length(IS4.i) >= (0.5 * length(IS4.NAT.idx))) {
    kruskal.IS = kruskal.test(list(IS1.i, IS2.i, IS3.i, IS4.i))
    
    sig.matrix[i, ] = c(
      mean(IS1.i, na.rm = TRUE),
      mean(IS2.i, na.rm = TRUE),
      mean(IS3.i, na.rm = TRUE),
      mean(IS4.i, na.rm = TRUE),
      kruskal.IS$p.value
    )
  } else{
    print(
      paste0(
        CDsets[i],
        ": length(IS1): ",
        length(IS1.i),
        ": length(IS2): ",
        length(IS2.i),
        ": length(IS3): ",
        length(IS3.i),
        ": length(IS4): ",
        length(IS4.i)
      )
    )
  }
}
sig.matrix.GO.NAT = sig.matrix
sig.matrix.NAT.GO = sig.matrix.GO.NAT[which(sig.matrix.GO.NAT[, "kruskal.p"] < 0.01), ]


# one vs all
sig.matrix = matrix(NA, nrow = nrow(GO.es), ncol = 12)
rownames(sig.matrix) = rownames(GO.es)
colnames(sig.matrix) = c(
  "fc1",
  "fc1.abs",
  "wilcox1.p",
  "fc2",
  "fc2.abs",
  "wilcox2.p",
  "fc3",
  "fc3.abs",
  "wilcox3.p",
  "fc4",
  "fc4.abs",
  "wilcox4.p"
)

for (i in 1:nrow(sig.matrix)) {
  # 1 vs 2,3,4
  IS1.i = na.omit(GO.es.NAT[i, IS1.NAT.idx])
  IS2.i = na.omit(GO.es.NAT[i, c(IS2.NAT.idx, IS3.NAT.idx, IS4.NAT.idx)])
  wilcox.IS = wilcox.test(x = IS1.i, y = IS2.i)
  fc.IS = mean(2^IS1.i) / mean(2^IS2.i)
  if (fc.IS > 1) {
    fc.abs.IS = fc.IS
  } else{
    fc.abs.IS = 1 / fc.IS
  }
  sig.matrix[i, 1:3] = c(fc.IS, fc.abs.IS, wilcox.IS$p.value)
  
  # 2 vs 1,3,4
  IS1.i = na.omit(GO.es.NAT[i, IS2.NAT.idx])
  IS2.i = na.omit(GO.es.NAT[i, c(IS1.NAT.idx, IS3.NAT.idx, IS4.NAT.idx)])
  wilcox.IS = wilcox.test(x = IS1.i, y = IS2.i)
  fc.IS = mean(2^IS1.i) / mean(2^IS2.i)
  if (fc.IS > 1) {
    fc.abs.IS = fc.IS
  } else{
    fc.abs.IS = 1 / fc.IS
  }
  sig.matrix[i, 4:6] = c(fc.IS, fc.abs.IS, wilcox.IS$p.value)
  
  # 3 vs 1,2,4
  IS1.i = na.omit(GO.es.NAT[i, IS3.NAT.idx])
  IS2.i = na.omit(GO.es.NAT[i, c(IS1.NAT.idx, IS2.NAT.idx, IS4.NAT.idx)])
  wilcox.IS = wilcox.test(x = IS1.i, y = IS2.i)
  fc.IS = mean(2^IS1.i) / mean(2^IS2.i)
  if (fc.IS > 1) {
    fc.abs.IS = fc.IS
  } else{
    fc.abs.IS = 1 / fc.IS
  }
  sig.matrix[i, 7:9] = c(fc.IS, fc.abs.IS, wilcox.IS$p.value)
  
  # 4 vs 1,2,3
  IS1.i = na.omit(GO.es.NAT[i, IS4.NAT.idx])
  IS2.i = na.omit(GO.es.NAT[i, c(IS1.NAT.idx, IS2.NAT.idx, IS3.NAT.idx)])
  wilcox.IS = wilcox.test(x = IS1.i, y = IS2.i)
  fc.IS = mean(2^IS1.i) / mean(2^IS2.i)
  if (fc.IS > 1) {
    fc.abs.IS = fc.IS
  } else{
    fc.abs.IS = 1 / fc.IS
  }
  sig.matrix[i, 10:12] = c(fc.IS, fc.abs.IS, wilcox.IS$p.value)
}
sig.matrix.GO.NAT.onevsall = sig.matrix

GO.feats1 = rownames(sig.matrix.GO.NAT.onevsall)[which(sig.matrix.GO.NAT.onevsall[, "fc1"] > 1.2 &
                                                         sig.matrix.GO.NAT.onevsall[, "wilcox1.p"] < 0.01)]
GO.feats2 = rownames(sig.matrix.GO.NAT.onevsall)[which(sig.matrix.GO.NAT.onevsall[, "fc2"] > 1.2 &
                                                         sig.matrix.GO.NAT.onevsall[, "wilcox2.p"] < 0.01)]
GO.feats3 = rownames(sig.matrix.GO.NAT.onevsall)[which(sig.matrix.GO.NAT.onevsall[, "fc3"] > 1.2 &
                                                         sig.matrix.GO.NAT.onevsall[, "wilcox3.p"] < 0.01)]
GO.feats4 = rownames(sig.matrix.GO.NAT.onevsall)[which(sig.matrix.GO.NAT.onevsall[, "fc4"] > 1.2 &
                                                         sig.matrix.GO.NAT.onevsall[, "wilcox4.p"] < 0.01)]

write.csv(sig.matrix.GO.NAT.onevsall[c(GO.feats1, GO.feats2, GO.feats3, GO.feats4), ], file = "D:/Proteomics/Normal/xCell Results/GO-immune subtype diff Analysis.20240803.csv")
topN = 5

GO.feats1 = names(sort(sig.matrix.GO.NAT.onevsall[GO.feats1, "fc1"], decreasing = T))[1:topN]
GO.feats2 = names(sort(sig.matrix.GO.NAT.onevsall[GO.feats2, "fc2"], decreasing = T))[1:topN]
GO.feats3 = names(sort(sig.matrix.GO.NAT.onevsall[GO.feats3, "fc3"], decreasing = T))[1:topN]
GO.feats4 = names(sort(sig.matrix.GO.NAT.onevsall[GO.feats4, "fc4"], decreasing = T))[1:topN]

GO.feats.sel = c(
  "GOBP_DNA_REPLICATION_SYNTHESIS_OF_RNA_PRIMER",
  "GOBP_NEGATIVE_REGULATION_OF_GLUCONEOGENESIS",
  "GOBP_MEIOTIC_CELL_CYCLE_PHASE_TRANSITION",
  "GOMF_NFAT_PROTEIN_BINDING",
  "GOBP_POSITIVE_REGULATION_OF_T_CELL_TOLERANCE_INDUCTION",
  "GOBP_NEGATIVE_REGULATION_OF_RESPONSE_TO_OXIDATIVE_STRESS",
  "GOBP_ANTIGEN_PROCESSING_AND_PRESENTATION_OF_LIPID_ANTIGEN_VIA_MHC_CLASS_IB",
  "GOBP_POLYAMINE_METABOLIC_PROCESS",
  "GOBP_PROPIONATE_METABOLIC_PROCESS",
  "GOBP_VITAMIN_D3_METABOLIC_PROCESS",
  "GOBP_GASTRIC_ACID_SECRETION",
  "GOBP_SPERMIDINE_METABOLIC_PROCESS",
  "GOBP_CHITIN_METABOLIC_PROCESS",
  "GOBP_REGULATION_OF_MATRIX_METALLOPEPTIDASE_SECRETION",
  "GOBP_HEPARIN_METABOLIC_PROCESS",
  "GOBP_INTERLEUKIN_18_MEDIATED_SIGNALING_PATHWAY",
  "GOBP_NEGATIVE_REGULATION_OF_AMINE_METABOLIC_PROCESS",
  "GOBP_RESPONSE_TO_TYPE_III_INTERFERON",
  "GOBP_POSITIVE_REGULATION_OF_BLOOD_VESSEL_ENDOTHELIAL_CELL_PROLIFERATION_INVOLVED_IN_SPROUTING_ANGIOGENESIS",
  "GOBP_POSITIVE_REGULATION_OF_DENDRITIC_CELL_ANTIGEN_PROCESSING_AND_PRESENTATION",
  "GOBP_POSITIVE_REGULATION_OF_CALCIUM_ION_IMPORT",
  "GOBP_PROTEIN_DESUMOYLATION",
  "GOBP_RESPONSE_TO_MUSCLE_INACTIVITY",
  "GOBP_REGULATION_OF_APPETITE",
  # "GOBP_REGULATION_OF_RESPONSE_TO_FOOD",
  "GOBP_REGULATION_OF_CD40_SIGNALING_PATHWAY",
  "GOBP_POSITIVE_REGULATION_OF_NATURAL_KILLER_CELL_DIFFERENTIATION"
)

d = GO.es.NAT[GO.feats.sel, ]

rownames(d) = sapply(
  X = GO.feats.sel,
  FUN = function(x)
    tolower(gsub("_", " ", x))
)


# heatmap
d = t(scale(t(GO.es.NAT[rownames(sig.matrix.NAT.GO), ])))
d = GO.es.NAT[rownames(sig.matrix.NAT.GO), ]
d = GO.es.NAT[unique(c(GO.feats1, GO.feats2, GO.feats3, GO.feats4)), ]

sig.matrix.GO.NAT.onevsall[GO.feats.sel[1:5], "wilcox1.p"]

annotation_col = data.frame(
  Subtype = factor(
    ImmuneTypes.NAT,
    levels = 1:4,
    labels = c("NAT.IS1", "NAT.IS2", "NAT.IS3", "NAT.IS4")
  ),
  check.names = FALSE
)

rownames(annotation_col) = colnames(d)

# Set colors
ann_colors = list(
  Subtype = c(
    NAT.IS1 = "#43CD80",
    NAT.IS2 = "#FFA500",
    NAT.IS3 = "#FF0000",
    NAT.IS4 = "#8B2500"
  )
)

# Heatmap colors
mycolor <- colorRampPalette(colors = c("green", "white", "red"))(100)
# mycolor <- colorRampPalette(colors = c("blue","white","red"))(100)
library("gplots")
# mycolor <- greenred(75)


bk <- c(seq(min(d, na.rm = TRUE), -0.01, by = 0.01), seq(0, max(d, na.rm = TRUE), by =
                                                           0.01))
mycolor <- c(
  colorRampPalette(colors = "blue")(length(which(bk < -2))),
  colorRampPalette(colors = c("blue", "white"))(length(which(bk >=
                                                               -2 & bk < 0))),
  colorRampPalette(colors = c("white", "red"))(length(which(bk >=
                                                              0 & bk < 2))),
  colorRampPalette(colors = c("red"))(length(which(bk >= 2)))
)

# Heatmap d[,col.order]
library("pheatmap")
ph <- pheatmap(
  d[, c(IS1.NAT.idx, IS2.NAT.idx, IS3.NAT.idx, IS4.NAT.idx)],
  annotation_col = annotation_col,
  annotation_row = NA,
  annotation_colors = ann_colors,
  scale = "none",
  cluster_cols = FALSE,
  cluster_rows = FALSE,
  annotation_names_row = FALSE,
  annotation_names_col = TRUE,
  show_rownames = TRUE,
  show_colnames = FALSE,
  color = mycolor,
  gaps_col = c(30, 58, 101),
  breaks = bk,
  # clustering_distance_cols = "euclidean",
  clustering_distance_rows = "euclidean",
  # euclidean correlation
  # clustering_distance_cols = as.dist((1-cor(d, method = "spearman"))),
  # clustering_distance_rows = as.dist((1-cor(t(d), method = "spearman"))),
  main = "NAT 4 Immune subtype",
  fontsize = 8,
  fontsize_row = 8,
  fontsize_col = 6
)


# load CC results -Tumor
load(file = "D:/Proteomics/Normal/NormalPrj/RData/CC.Healthy.Tumor.xCell.km.eu.20240301.RData")

ImmuneTypes.Tumor <- CC.Tumor.xCell.km.eu[[2]]$consensusClass
names(ImmuneTypes.Tumor) <- sapply(
  X = names(ImmuneTypes.Tumor),
  FUN = function(x)
    strsplit(x, "_")[[1]][1]
)

# Tumor Immune subtype idx
IS1.Tumor.idx = which(ImmuneTypes.Tumor == 1)
IS2.Tumor.idx = which(ImmuneTypes.Tumor == 2)

# differential analysis, NAT
sig.matrix = matrix(NA, nrow = nrow(Tumor.scores), ncol = 4)
rownames(sig.matrix) = rownames(Tumor.scores)
colnames(sig.matrix) = c("fc", "fc.abs", "t.p", "wilcox.p")

for (i in 1:nrow(sig.matrix)) {
  IS1.i = Tumor.scores[i, IS1.Tumor.idx]
  IS2.i = Tumor.scores[i, IS2.Tumor.idx]
  wilcox.IS = wilcox.test(x = IS1.i, y = IS2.i)
  ttest.IS = t.test(x = IS1.i, y = IS2.i)
  fc.IS = mean(IS1.i) / mean(IS2.i)
  if (fc.IS > 1) {
    fc.abs.IS = fc.IS
  } else{
    fc.abs.IS = 1 / fc.IS
  }
  sig.matrix[i, ] = c(fc.IS, fc.abs.IS, wilcox.IS$p.value, ttest.IS$p.value)
}
sig.matrix.Tumor = sig.matrix
sig.matrix.Tumor[which(sig.matrix.Tumor[, "wilcox.p"] < 0.05 &
                         sig.matrix.Tumor[, "fc.abs"] > 1.2), ]

### 3.2.8 density contours ----------
library("ggsci")
library(ggplot2)


load(file = "D:/Proteomics/Normal/NormalPrj/RData/Healthy_NAT_Tumor.xCell.30.20240301.RData")
NAT.scores = Healthy_NAT_Tumor.scores.30[, 21:144]
Tumor.scores = Healthy_NAT_Tumor.scores.30[, 145:268]

# load CC results
load(file = "D:/Proteomics/Normal/NormalPrj/RData/CC.Healthy.NAT.xCell.30.km.eu.20240301.RData")
ImmuneTypes.NAT <- CC.NAT.xCell.km.eu[[4]]$consensusClass
names(ImmuneTypes.NAT) <- sapply(
  X = names(ImmuneTypes.NAT),
  FUN = function(x)
    strsplit(x, "_")[[1]][1]
)

# ImmuneScore vs MicroenvironmentScore
df = data.frame(
  ImmuneScore = NAT.scores["ImmuneScore", ],
  MicroenvironmentScore = NAT.scores["MicroenvironmentScore", ],
  Cluster = factor(ImmuneTypes.NAT)
)

m <- ggplot(df,
            aes(x = ImmuneScore, y = MicroenvironmentScore, group = Cluster))
m + geom_density_2d_filled(aes(fill = Cluster, alpha = ..level..)) +
  geom_density_2d(
    linewidth = 0.25,
    linetype = 2,
    colour = "grey",
    alpha = 0.2
  ) +
  scale_fill_manual(values = c("#00A087", "#FF7F00", "#0000CC", "#7F0000")) +
  theme_classic()
m + geom_density_2d_filled(aes(fill = Cluster, alpha = ..level..), bins = 10) +
  scale_fill_manual(values = c("#00A087", "#DC0000", "#0000CC", "#FF7F00")) +
  theme_classic()


# ImmnuneScore vs StromaScore
df = data.frame(
  ImmuneScore = NAT.scores["ImmuneScore", ],
  StromaScore = NAT.scores["StromaScore", ],
  Cluster = factor(ImmuneTypes.NAT)
)

m <- ggplot(df, aes(x = ImmuneScore, y = StromaScore, group = Cluster))
m + geom_density_2d_filled(aes(fill = Cluster, alpha = after_stat(level)), bins = 7) +
  geom_density_2d(
    linewidth = 0.25,
    linetype = 2,
    colour = "grey",
    alpha = 0.2,
    bins = 7
  ) +
  scale_fill_manual(values = c("#00A087", "#FF7F00", "#0000CC", "#7F0000")) +
  theme_classic()



## 3.3 Immunescore vs ImmunTypes 2 clusters --------
ImmuneTypes.NAT <- CC.NAT.xCell.km.eu[[2]]$consensusClass
names(ImmuneTypes.NAT) <- sapply(
  X = names(ImmuneTypes.NAT),
  FUN = function(x)
    strsplit(x, "_")[[1]][1]
)

# Load survival data
library("readxl")

# Read 1-level and 2-level data
survData <- read_excel(path = "D:/Proteomics/ESCC-TMT/Survival Data 20190712.xlsx",
                       sheet = 1,
                       col_types = NULL)
survData = as.data.frame(survData)
rownames(survData) <- survData[, "序号"]

# Construct survival data
subTypeData <- data.frame(risk = ImmuneTypes.NAT,
                          status = survData[names(ImmuneTypes.NAT), "生存状态"],
                          time = survData[names(ImmuneTypes.NAT), "生存时间（日）"])
# print(survdiff(Surv(subTypeData[,"time"],subTypeData[,"status"])~risk, data=subTypeData))
sdf <- survdiff(Surv(subTypeData[, "time"], subTypeData[, "status"]) ~ risk, data =
                  subTypeData)
1 - pchisq(sdf$chisq, length(sdf$n) - 1)

# Plot survival curves
ggsurv <- ggsurvplot(
  fit = survfit(Surv(time, status) ~ risk, data = subTypeData),
  data = subTypeData,
  size = 1,
  # change line size
  palette =
    c("#1F77B4", "#FF7F0E"),
  # custom color palettes
  conf.int = FALSE,
  # Add confidence interval
  pval = TRUE,
  # Add p-value
  risk.table = TRUE,
  # Add risk table
  risk.table.col = "strata",
  # Risk table color by groups
  title = "OS",
  xlab = "Survival time in days",
  # customize X axis label.
  legend.labs =
    c("C1", "C2"),
  # Change legend labels
  risk.table.height = 0.25,
  # Useful to change when you have multiple groups
  ggtheme = theme_classic(),
  # Change ggplot2 theme
  tables.theme = theme_classic()
)
ggsurv

# Median survival for each subtype
median(survData[names(ImmuneTypes.Tumor)[which(ImmuneTypes.Tumor == 1)], "生存时间（日）"])
median(survData[names(ImmuneTypes.Tumor)[which(ImmuneTypes.Tumor == 2)], "生存时间（日）"])

# ImmuneScore
IS.1 = NAT.scores["ImmuneScore", which(ImmuneTypes.NAT == 1)]
IS.2 = NAT.scores["ImmuneScore", which(ImmuneTypes.NAT == 2)]
mean(IS.1)
mean(IS.2)
wilcox.test(x = IS.1, y = IS.2)

# StromaScore
Stroma.1 = NAT.scores["StromaScore", which(ImmuneTypes.NAT == 1)]
Stroma.2 = NAT.scores["StromaScore", which(ImmuneTypes.NAT == 2)]
mean(Stroma.1)
mean(Stroma.2)
wilcox.test(x = Stroma.1, y = Stroma.2)

# MicroenvironmentScore
ME.1 = NAT.scores["MicroenvironmentScore", which(ImmuneTypes.NAT == 1)]
ME.2 = NAT.scores["MicroenvironmentScore", which(ImmuneTypes.NAT == 2)]
mean(ME.1)
mean(ME.2)
wilcox.test(x = ME.1, y = ME.2)

# 3: Gender
sex <- survData[names(ImmuneTypes.NAT), "性别"]
sex.1 = sex[which(ImmuneTypes.NAT == 1)]
sex.2 = sex[which(ImmuneTypes.NAT == 2)]
wilcox.test(x = sex.1, y = sex.2)

# 4: Smoking
smoke <- survData[names(ImmuneTypes.NAT), "吸烟"]
smoke.1 = smoke[which(ImmuneTypes.NAT == 1)]
smoke.2 = smoke[which(ImmuneTypes.NAT == 2)]
wilcox.test(x = smoke.1, y = smoke.2)

# 5: Alcohol consumption
alcohol <- survData[names(ImmuneTypes.NAT), "饮酒"]
alcohol.1 = alcohol[which(ImmuneTypes.NAT == 1)]
alcohol.2 = alcohol[which(ImmuneTypes.NAT == 2)]
wilcox.test(x = alcohol.1, y = alcohol.2)

# 6: TNM stage
tnm <- survData[names(ImmuneTypes.NAT), "TNM分期"]
tnm.1 = tnm[which(ImmuneTypes.NAT == 1)]
tnm.2 = tnm[which(ImmuneTypes.NAT == 2)]
wilcox.test(x = tnm.1, y = tnm.2)

# 7: Tumor size
size <- survData[names(ImmuneTypes.NAT), "肿物大小"]
size.1 = size[which(ImmuneTypes.NAT == 1)]
size.2 = size[which(ImmuneTypes.NAT == 2)]
wilcox.test(x = size.1, y = size.2)

# 8: Differentiation grade
G <- survData[names(ImmuneTypes.NAT), "分化程度"]
G = as.numeric(G)
# G[which(G == "x")] <- NA
G.1 = G[which(ImmuneTypes.NAT == 1)]
G.2 = G[which(ImmuneTypes.NAT == 2)]
wilcox.test(x = G.1, y = G.2)


# 9: Appearance type
wgfx <- survData[names(ImmuneTypes.NAT), "外观分型"]
wgfx.1 = wgfx[which(ImmuneTypes.NAT == 1)]
wgfx.2 = wgfx[which(ImmuneTypes.NAT == 2)]
wilcox.test(x = wgfx.1, y = wgfx.2)

# 10: Infiltration depth
T <- survData[names(ImmuneTypes.NAT), "浸润深度"]
T.1 = T[which(ImmuneTypes.NAT == 1)]
T.2 = T[which(ImmuneTypes.NAT == 2)]
wilcox.test(x = T.1, y = T.2)


# 11: Tumor location
L <- survData[names(ImmuneTypes.NAT), "肿瘤位置"]
L.1 = L[which(ImmuneTypes.NAT == 1)]
L.2 = L[which(ImmuneTypes.NAT == 2)]
wilcox.test(x = L.1, y = L.2)

# 12: Age
Age <- survData[names(ImmuneTypes.NAT), "年龄"]
Age[which(Age < 58)] <- 0
Age[which(Age >= 58)] <- 1
Age.1 = Age[which(ImmuneTypes.NAT == 1)]
Age.2 = Age[which(ImmuneTypes.NAT == 2)]
wilcox.test(x = Age.1, y = Age.2)


# 13: Pre-surgery radiotherapy
pre.radio <- survData[names(ImmuneTypes.NAT), "术前放疗情况"]

# 14: Pre-surgery chemotherapy
pre.chemo <- survData[names(ImmuneTypes.NAT), "术前化疗情况"]
pre.chemo.1 = pre.chemo[which(ImmuneTypes.NAT == 1)]
pre.chemo.2 = pre.chemo[which(ImmuneTypes.NAT == 2)]
wilcox.test(x = pre.chemo.1, y = pre.chemo.2)

# 15: Lymph node stage
N <- survData[names(ImmuneTypes.NAT), "淋巴结分期"]
N.1 = N[which(ImmuneTypes.NAT == 1)]
N.2 = N[which(ImmuneTypes.NAT == 2)]
wilcox.test(x = N.1, y = N.2)


# 16: Post-surgery radiotherapy
post.radio <- survData[names(ImmuneTypes.NAT), "术后放疗情况"]
post.radio[which(is.na(post.radio))] <- 0
post.radio.1 = post.radio[which(ImmuneTypes.NAT == 1)]
post.radio.2 = post.radio[which(ImmuneTypes.NAT == 2)]
wilcox.test(x = post.radio.1, y = post.radio.2)

# 17: Post-surgery chemotherapy
post.chemo <- survData[names(ImmuneTypes.NAT), "术后化疗情况"]
post.chemo[which(is.na(post.chemo))] <- 0
post.chemo.1 = post.chemo[which(ImmuneTypes.NAT == 1)]
post.chemo.2 = post.chemo[which(ImmuneTypes.NAT == 2)]
wilcox.test(x = post.chemo.1, y = post.chemo.2)

## 3.4 Immunesubtype differential analysis ----------
# load CC results - NAT
load(file = "D:/Proteomics/Normal/NormalPrj/RData/CC.Healthy.NAT.xCell.30.km.eu.20240301.RData")

ImmuneTypes.NAT <- CC.NAT.xCell.km.eu[[2]]$consensusClass
# names(ImmuneTypes.NAT) <- sapply(X = names(ImmuneTypes.NAT), FUN = function(x) strsplit(x, "_")[[1]][1])

load(file = "D:/Proteomics/Normal/NormalPrj/RData/Healthy_NAT_Tumor.xCell.30.20240301.RData")
NAT.scores = Healthy_NAT_Tumor.scores.30[, 21:144]
Tumor.scores = Healthy_NAT_Tumor.scores.30[, 145:268]

# NAT Immune subtype idx
IS1.NAT.idx = which(ImmuneTypes.NAT == 1)
IS2.NAT.idx = which(ImmuneTypes.NAT == 2)

### cell types -------
# Differential analysis, NAT
sig.matrix = matrix(NA, nrow = nrow(NAT.scores), ncol = 4)
rownames(sig.matrix) = rownames(NAT.scores)
colnames(sig.matrix) = c("fc", "fc.abs", "t.p", "wilcox.p")

for (i in 1:nrow(sig.matrix)) {
  IS1.i = NAT.scores[i, IS1.NAT.idx]
  IS2.i = NAT.scores[i, IS2.NAT.idx]
  wilcox.IS = wilcox.test(x = IS1.i, y = IS2.i)
  ttest.IS = t.test(x = IS1.i, y = IS2.i)
  fc.IS = mean(IS1.i) / mean(IS2.i)
  if (fc.IS > 1) {
    fc.abs.IS = fc.IS
  } else{
    fc.abs.IS = 1 / fc.IS
  }
  sig.matrix[i, ] = c(fc.IS, fc.abs.IS, wilcox.IS$p.value, ttest.IS$p.value)
}
sig.matrix.NAT = sig.matrix
sig.matrix.NAT.celltypes = sig.matrix.NAT[which(sig.matrix.NAT[, "wilcox.p"] < 0.05 &
                                                  sig.matrix.NAT[, "fc.abs"] > 1.5), ]

# Heatmap
d = t(scale(t(NAT.scores[rownames(sig.matrix.NAT.celltypes), ])))

annotation_col = data.frame(
  Subtype = factor(
    ImmuneTypes.NAT,
    levels = c(1, 2),
    labels = c("NAT.IS1", "NAT.IS2")
  ),
  Age = factor(Age),
  Sex = factor(sex),
  Smoke = factor(smoke),
  Alcohol = factor(alcohol),
  Post.radio = factor(post.radio),
  Post.chemo = factor(post.chemo),
  Pathomorphological = factor(wgfx),
  "TNM stage" = factor(tnm),
  Size = factor(size),
  G = factor(G),
  T = factor(T),
  L = factor(L),
  N = factor(N),
  check.names = FALSE
)

rownames(annotation_col) = names(ImmuneTypes.NAT)

# Set colors
ann_colors = list(
  Subtype = c(NAT.IS1 = "#1F77B4", NAT.IS2 = "#FF7F0E"),
  Age = c("0" = "#D3D3D3", "1" = "#000000"),
  Sex = c("0" = "#D3D3D3", "1" = "#000000"),
  Smoke = c("0" = "#D3D3D3", "1" = "#000000"),
  Alcohol = c("0" = "#D3D3D3", "1" = "#000000"),
  Post.radio = c("0" = "#D3D3D3", "1" = "#000000"),
  # Pre.chemo = c("0" = "#D3D3D3", "1" = "#000000"),
  Post.chemo = c("0" = "#D3D3D3", "1" = "#000000"),
  Pathomorphological = c(
    "1" = "#AB82FF",
    "2" = "#FFD700",
    "3" = "#00994e",
    "4" = "#00C5CD"
  ),
  "TNM stage" = c(
    "1" = "#AB82FF",
    "2" = "#FFD700",
    "3" = "#00994e"
  ),
  Size = c(
    "1" = "#AB82FF",
    "2" = "#FFD700",
    "3" = "#00994e"
  ),
  G = c(
    "1" = "#AB82FF",
    "2" = "#FFD700",
    "3" = "#00994e"
  ),
  T = c(
    "1" = "#AB82FF",
    "2" = "#FFD700",
    "3" = "#00994e"
  ),
  L = c(
    "1" = "#AB82FF",
    "2" = "#FFD700",
    "3" = "#00994e",
    "4" = "#00C5CD"
  ),
  N = c(
    "0" = "#AB82FF",
    "1" = "#FFD700",
    "2" = "#00994e",
    "3" = "#00C5CD"
  )
)

# Heatmap colors
mycolor <- colorRampPalette(colors = c("green", "white", "red"))(100)
# mycolor <- colorRampPalette(colors = c("blue","white","red"))(100)
library("gplots")
# mycolor <- greenred(75)


bk <- c(seq(min(d), -0.01, by = 0.01), seq(0, max(d), by = 0.01))
mycolor <- c(
  colorRampPalette(colors = "blue")(length(which(bk < -2))),
  colorRampPalette(colors = c("blue", "white"))(length(which(bk >=
                                                               -2 & bk < 0))),
  colorRampPalette(colors = c("white", "red"))(length(which(bk >=
                                                              0 & bk < 2))),
  colorRampPalette(colors = c("red"))(length(which(bk >= 2)))
)

# Heatmap d[,col.order]
ph <- pheatmap(
  d[order(sig.matrix.NAT.celltypes[, "fc"], decreasing = TRUE), c(IS1.NAT.idx, IS2.NAT.idx)],
  annotation_col = annotation_col,
  annotation_row = NA,
  annotation_colors = ann_colors,
  scale = "none",
  cluster_cols = FALSE,
  cluster_rows = FALSE,
  annotation_names_row = FALSE,
  annotation_names_col = TRUE,
  show_rownames = TRUE,
  show_colnames = FALSE,
  color = mycolor,
  breaks = bk,
  # clustering_distance_cols = "euclidean",
  clustering_distance_rows = "euclidean",
  # euclidean correlation
  # clustering_distance_cols = as.dist((1-cor(d, method = "spearman"))),
  # clustering_distance_rows = as.dist((1-cor(t(d), method = "spearman"))),
  main = "NAT Immune subtype",
  fontsize = 8,
  fontsize_row = 6,
  fontsize_col = 6
)#,


# load CC results - Tumor
load(file = "D:/Proteomics/Normal/NormalPrj/RData/CC.Healthy.Tumor.xCell.km.eu.20240301.RData")

ImmuneTypes.Tumor <- CC.Tumor.xCell.km.eu[[2]]$consensusClass
names(ImmuneTypes.Tumor) <- sapply(
  X = names(ImmuneTypes.Tumor),
  FUN = function(x)
    strsplit(x, "_")[[1]][1]
)

# Tumor Immune subtype idx
IS1.Tumor.idx = which(ImmuneTypes.Tumor == 1)
IS2.Tumor.idx = which(ImmuneTypes.Tumor == 2)

# Differential analysis, NAT
sig.matrix = matrix(NA, nrow = nrow(Tumor.scores), ncol = 4)
rownames(sig.matrix) = rownames(Tumor.scores)
colnames(sig.matrix) = c("fc", "fc.abs", "t.p", "wilcox.p")

for (i in 1:nrow(sig.matrix)) {
  IS1.i = Tumor.scores[i, IS1.Tumor.idx]
  IS2.i = Tumor.scores[i, IS2.Tumor.idx]
  wilcox.IS = wilcox.test(x = IS1.i, y = IS2.i)
  ttest.IS = t.test(x = IS1.i, y = IS2.i)
  fc.IS = mean(IS1.i) / mean(IS2.i)
  if (fc.IS > 1) {
    fc.abs.IS = fc.IS
  } else{
    fc.abs.IS = 1 / fc.IS
  }
  sig.matrix[i, ] = c(fc.IS, fc.abs.IS, wilcox.IS$p.value, ttest.IS$p.value)
}
sig.matrix.Tumor = sig.matrix
sig.matrix.Tumor[which(sig.matrix.Tumor[, "wilcox.p"] < 0.05 &
                         sig.matrix.Tumor[, "fc.abs"] > 1.2), ]

### clinical factors ------------------
# Load survival data
load(file = "D:/Proteomics/Normal/NormalPrj/RData/survData.20240327.RData")

# Age (cont.)
wilcox.test(x = survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 1)], "年龄"], y =
              survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 2)], "年龄"])$p.value
median(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 1)], "年龄"])
median(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 2)], "年龄"])

# Age (>=58 vs <58)
A <- length(which(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 1)], "年龄"] < 58))
B <- length(which(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 2)], "年龄"] < 58))
C <- length(which(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 1)], "年龄"] >= 58))
D <- length(which(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 2)], "年龄"] >= 58))
chisq.test(matrix(c(A, B, C, D), ncol = 2))$p.value

# sex (0 vs 1)
A <- length(which(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 1)], "性别"] == 0))
B <- length(which(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 2)], "性别"] == 0))
C <- length(which(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 1)], "性别"] == 1))
D <- length(which(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 2)], "性别"] == 1))
chisq.test(matrix(c(A, B, C, D), ncol = 2))$p.value

# smoke (0 vs 1)
A <- length(which(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 1)], "吸烟"] == 0))
B <- length(which(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 2)], "吸烟"] == 0))
C <- length(which(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 1)], "吸烟"] == 1))
D <- length(which(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 2)], "吸烟"] == 1))
chisq.test(matrix(c(A, B, C, D), ncol = 2))$p.value

# alcohol (0 vs 1)
A <- length(which(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 1)], "饮酒"] == 0))
B <- length(which(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 2)], "饮酒"] == 0))
C <- length(which(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 1)], "饮酒"] == 1))
D <- length(which(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 2)], "饮酒"] == 1))
chisq.test(matrix(c(A, B, C, D), ncol = 2))$p.value

# wgfx (appearance type)
A1 <- length(which(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 1)], "外观分型"] == 1))
B1 <- length(which(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 2)], "外观分型"] == 1))
A2 <- length(which(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 1)], "外观分型"] == 2))
B2 <- length(which(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 2)], "外观分型"] == 2))
A3 <- length(which(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 1)], "外观分型"] == 3))
B3 <- length(which(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 2)], "外观分型"] == 3))
A4 <- length(which(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 1)], "外观分型"] == 4))
B4 <- length(which(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 2)], "外观分型"] == 4))
chisq.test(matrix(c(A1, B1, A2, B2, A3, B3, A4, B4), ncol = 4))$p.value

length(which(is.na(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 1)], "外观分型"])))
length(which(is.na(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 2)], "外观分型"])))

# Tumor size 1,2,3
A <- length(which(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 1)], "肿物大小"] == 1))
B <- length(which(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 2)], "肿物大小"] == 1))
C <- length(which(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 1)], "肿物大小"] == 2))
D <- length(which(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 2)], "肿物大小"] == 2))
E <- length(which(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 1)], "肿物大小"] == 3))
F <- length(which(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 2)], "肿物大小"] == 3))
chisq.test(matrix(c(A, B, C, D, E, F), ncol = 3))$p.value

length(which(is.na(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 1)], "肿物大小"])))
length(which(is.na(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 2)], "肿物大小"])))

# Pre-surgery chemotherapy (0 vs 1)
# A <- length(which(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 1)], "术前化疗情况"] == 0))
# B <- length(which(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 2)], "术前化疗情况"] == 0))
# C <- length(which(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 1)], "术前化疗情况"] == 1))
# D <- length(which(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 2)], "术前化疗情况"] == 1))
# chisq.test(matrix(c(A,B,C,D),ncol = 2))$p.value

# Post-surgery chemotherapy (0 vs 1)
A <- length(which(is.na(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 1)], "术后化疗情况"])))
B <- length(which(is.na(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 2)], "术后化疗情况"])))
C <- length(which(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 1)], "术后化疗情况"] == 1))
D <- length(which(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 2)], "术后化疗情况"] == 1))
chisq.test(matrix(c(A, B, C, D), ncol = 2))$p.value

# Post-surgery radiotherapy (0 vs 1)
A <- length(which(is.na(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 1)], "术后放疗情况"])))
B <- length(which(is.na(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 2)], "术后放疗情况"])))
C <- length(which(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 1)], "术后放疗情况"] == 1))
D <- length(which(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 2)], "术后放疗情况"] == 1))
chisq.test(matrix(c(A, B, C, D), ncol = 2))$p.value

# Stage TNM clinical staging
A <- length(which(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 1)], "TNM分期"] == 1))
B <- length(which(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 2)], "TNM分期"] == 1))
C <- length(which(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 1)], "TNM分期"] == 2))
D <- length(which(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 2)], "TNM分期"] == 2))
E <- length(which(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 1)], "TNM分期"] == 3))
F <- length(which(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 2)], "TNM分期"] == 3))
chisq.test(matrix(c(A, B, C, D, E, F), ncol = 3))$p.value


# G Differentiation degree 1,2,3
A <- length(which(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 1)], "分化程度"] == 1))
B <- length(which(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 2)], "分化程度"] == 1))
C <- length(which(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 1)], "分化程度"] == 2))
D <- length(which(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 2)], "分化程度"] == 2))
E <- length(which(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 1)], "分化程度"] == 3))
F <- length(which(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 2)], "分化程度"] == 3))
chisq.test(matrix(c(A, B, C, D, E, F), ncol = 3))$p.value

length(which(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 1)], "分化程度"] == "x"))
length(which(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 2)], "分化程度"] == "x"))

# T Infiltration depth 1,2,3
A <- length(which(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 1)], "浸润深度"] == 1))
B <- length(which(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 2)], "浸润深度"] == 1))
C <- length(which(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 1)], "浸润深度"] == 2))
D <- length(which(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 2)], "浸润深度"] == 2))
E <- length(which(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 1)], "浸润深度"] == 3))
F <- length(which(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 2)], "浸润深度"] == 3))
chisq.test(matrix(c(A, B, C, D, E, F), ncol = 3))$p.value

# L: Tumor location 1,2,3,4,NA
A1 <- length(which(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 1)], "肿瘤位置"] == 1))
B1 <- length(which(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 2)], "肿瘤位置"] == 1))
A2 <- length(which(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 1)], "肿瘤位置"] == 2))
B2 <- length(which(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 2)], "肿瘤位置"] == 2))
A3 <- length(which(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 1)], "肿瘤位置"] == 3))
B3 <- length(which(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 2)], "肿瘤位置"] == 3))
A4 <- length(which(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 1)], "肿瘤位置"] == 4))
B4 <- length(which(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 2)], "肿瘤位置"] == 4))
chisq.test(matrix(c(A1, B1, A2, B2, A3, B3, A4, B4), ncol = 4))$p.value

length(which(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 1)], "肿瘤位置"] == "x"))
length(which(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 2)], "肿瘤位置"] == "x"))

# N: Lymph node stage 0, 1,2,3,NA
A1 <- length(which(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 1)], "淋巴结分期"] == 0))
B1 <- length(which(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 2)], "淋巴结分期"] == 0))
A2 <- length(which(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 1)], "淋巴结分期"] == 1))
B2 <- length(which(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 2)], "淋巴结分期"] == 1))
A3 <- length(which(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 1)], "淋巴结分期"] == 2))
B3 <- length(which(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 2)], "淋巴结分期"] == 2))
A4 <- length(which(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 1)], "淋巴结分期"] == 3))
B4 <- length(which(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 2)], "淋巴结分期"] == 3))
chisq.test(matrix(c(A1, B1, A2, B2, A3, B3, A4, B4), ncol = 4))$p.value

length(which(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 1)], "淋巴结分期"] == "x"))
length(which(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 2)], "淋巴结分期"] == "x"))

# Death at follow-up (0 vs 1)
A <- length(which(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 1)], "生存状态"] == 0))
B <- length(which(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 2)], "生存状态"] == 0))
C <- length(which(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 1)], "生存状态"] == 1))
D <- length(which(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 2)], "生存状态"] == 1))
chisq.test

# OS (cont.)
wilcox.test(x = survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 1)], "生存时间（日）"], y =
              survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 2)], "生存时间（日）"])$p.value
median(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 1)], "生存时间（日）"])
median(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 2)], "生存时间（日）"])

# DFS (0 vs 1)
A <- length(which(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 1)], "无瘤生存状态"] == 0))
B <- length(which(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 2)], "无瘤生存状态"] == 0))
C <- length(which(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 1)], "无瘤生存状态"] == 1))
D <- length(which(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 2)], "无瘤生存状态"] == 1))
chisq.test(matrix(c(A, B, C, D), ncol = 2))$p.value

# DFS (cont.)
wilcox.test(x = survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 1)], "无瘤生存时间（日）"], y =
              survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 2)], "无瘤生存时间（日）"])$p.value
median(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 1)], "无瘤生存时间（日）"])
median(survData[names(ImmuneTypes.NAT)[which(ImmuneTypes.NAT == 2)], "无瘤生存时间（日）"])


### MHC molecules -------
load(file = "D:/Proteomics/Normal/NormalPrj/RData/Healthy_NAT_Tumor.noCorrected.High.Log2.center.GeneSymbol.20240319.RData")
NAT.exp = Healthy_NAT_Tumor.Log2.center.GeneSymbol[, 21:144]
Tumor.exp = Healthy_NAT_Tumor.Log2.center.GeneSymbol[, 145:268]

MHCsets = rownames(Healthy_NAT_Tumor.Log2.center.GeneSymbol)[grep("HLA", rownames(Healthy_NAT_Tumor.Log2.center.GeneSymbol))]
HLAI = c("HLA-A", "HLA-B", "HLA-C", "HLA-E", "HLA-F", "HLA-G", "HLA-H")
HLAII = setdiff(MHCsets, HLAI)

MHC.list = list(HLAI = HLAI, HLAII = HLAII)

load(file = "D:/Proteomics/Normal/NormalPrj/RData/Healthy_NAT_Tumor.GSVA.GeneSymbol.20231027.RData")

# GSVA
gsvaPar <- gsvaParam(exprData = Healthy_NAT_Tumor.GSVA.GeneSymbol, geneSets = MHC.list)

MHC.es <- gsva(gsvaPar, verbose = FALSE)
# save(MHC.es, file = "D:/Proteomics/Normal/NormalPrj/RData/MHC.es.20240318.RData")
load(file = "D:/Proteomics/Normal/NormalPrj/RData/MHC.es.20240318.RData")

names(ImmuneTypes.NAT) <- sapply(
  X = names(ImmuneTypes.NAT),
  FUN = function(x)
    strsplit(x, "_")[[1]][1]
)

MHC.es.NAT = MHC.es[, 21:144]
colnames(MHC.es.NAT) = sapply(
  X = colnames(MHC.es.NAT),
  FUN = function(x)
    strsplit(x, "_")[[1]][1]
)

wilcox.test(x = MHC.es.NAT["HLAI", IS1.NAT.idx], y = MHC.es.NAT["HLAI", IS2.NAT.idx]) # 0.2961
wilcox.test(x = MHC.es.NAT["HLAII", IS1.NAT.idx], y = MHC.es.NAT["HLAII", IS2.NAT.idx]) # 0.686

# NAT
sig.matrix = matrix(NA, nrow = length(MHCsets), ncol = 4)
rownames(sig.matrix) = MHCsets
colnames(sig.matrix) = c("fc", "fc.abs", "t.p", "wilcox.p")

for (i in 1:nrow(sig.matrix)) {
  IS1.i = na.omit(NAT.exp[MHCsets[i], IS1.NAT.idx])
  IS2.i = na.omit(NAT.exp[MHCsets[i], IS2.NAT.idx])
  
  if (length(IS1.i) >= (0.5 * length(IS1.NAT.idx)) &
      length(IS2.i) >= (0.5 * length(IS2.NAT.idx))) {
    wilcox.IS = wilcox.test(x = IS1.i, y = IS2.i)
    ttest.IS = t.test(x = IS1.i, y = IS2.i)
    fc.IS = mean(2^IS1.i) / mean(2^IS2.i)
    if (fc.IS > 1) {
      fc.abs.IS = fc.IS
    } else{
      fc.abs.IS = 1 / fc.IS
    }
    sig.matrix[i, ] = c(fc.IS, fc.abs.IS, wilcox.IS$p.value, ttest.IS$p.value)
  } else{
    print(paste0(
      MHCsets[i],
      ": length(IS1): ",
      length(IS1.i),
      ": length(IS2): ",
      length(IS2.i)
    ))
  }
}
sig.matrix.MHC.NAT = sig.matrix
sig.matrix.NAT.MHC = sig.matrix.MHC.NAT[which(sig.matrix.MHC.NAT[, "wilcox.p"] < 0.05 &
                                                sig.matrix.MHC.NAT[, "fc.abs"] > 1.2), ]

# Heatmap
d = NAT.exp[rownames(sig.matrix.NAT.MHC), ]

annotation_col = data.frame(Subtype = factor(
  ImmuneTypes.NAT,
  levels = c(1, 2),
  labels = c("NAT.IS1", "NAT.IS2")
),
check.names = FALSE)

rownames(annotation_col) = names(ImmuneTypes.NAT)

# Set colors
ann_colors = list(Subtype = c(NAT.IS1 = "#1F77B4", NAT.IS2 = "#FF7F0E"))

# Heatmap colors
mycolor <- colorRampPalette(colors = c("green", "white", "red"))(100)
# mycolor <- colorRampPalette(colors = c("blue","white","red"))(100)
library("gplots")
# mycolor <- greenred(75)

bk <- c(seq(min(d, na.rm = TRUE), -0.01, by = 0.01), seq(0, max(d, na.rm = TRUE), by =
                                                           0.01))
mycolor <- c(
  colorRampPalette(colors = "blue")(length(which(bk < -2))),
  colorRampPalette(colors = c("blue", "white"))(length(which(bk >=
                                                               -2 & bk < 0))),
  colorRampPalette(colors = c("white", "red"))(length(which(bk >=
                                                              0 & bk < 2))),
  colorRampPalette(colors = c("red"))(length(which(bk >= 2)))
)

# Heatmap d[,col.order]
ph <- pheatmap(
  d[order(sig.matrix.NAT.MHC[, "fc"], decreasing = TRUE), c(IS1.NAT.idx, IS2.NAT.idx)],
  annotation_col = annotation_col,
  annotation_row = NA,
  annotation_colors = ann_colors,
  scale = "none",
  cluster_cols = FALSE,
  cluster_rows = FALSE,
  annotation_names_row = FALSE,
  annotation_names_col = TRUE,
  show_rownames = TRUE,
  show_colnames = FALSE,
  color = mycolor,
  breaks = bk,
  # clustering_distance_cols = "euclidean",
  clustering_distance_rows = "euclidean",
  # euclidean correlation
  # clustering_distance_cols = as.dist((1-cor(d, method = "spearman"))),
  # clustering_distance_rows = as.dist((1-cor(t(d), method = "spearman"))),
  main = "NAT Immune subtype",
  fontsize = 8,
  fontsize_row = 6,
  fontsize_col = 6
)#,


# Tumor
sig.matrix = matrix(NA, nrow = length(MHCsets), ncol = 4)
rownames(sig.matrix) = MHCsets
colnames(sig.matrix) = c("fc", "fc.abs", "t.p", "wilcox.p")

for (i in 1:nrow(sig.matrix)) {
  IS1.i = na.omit(Tumor.exp[MHCsets[i], IS1.Tumor.idx])
  IS2.i = na.omit(Tumor.exp[MHCsets[i], IS2.Tumor.idx])
  wilcox.IS = wilcox.test(x = IS1.i, y = IS2.i)
  ttest.IS = t.test(x = IS1.i, y = IS2.i)
  fc.IS = mean(2^IS1.i) / mean(2^IS2.i)
  if (fc.IS > 1) {
    fc.abs.IS = fc.IS
  } else{
    fc.abs.IS = 1 / fc.IS
  }
  sig.matrix[i, ] = c(fc.IS, fc.abs.IS, wilcox.IS$p.value, ttest.IS$p.value)
}
sig.matrix.MHC.Tumor = sig.matrix

sig.matrix.MHC.Tumor[which(sig.matrix.MHC.Tumor[, "wilcox.p"] < 0.05), ]

### CD molecules -------
# CDsets = rownames(Healthy_NAT_Tumor.Log2.center.GeneSymbol)[grep("^CD\\d+",rownames(Healthy_NAT_Tumor.Log2.center.GeneSymbol))]

library(readxl)
CDs = read_excel(path = "D:/Proteomics/Normal/Reference/CD molecules/CD molecules 20240320.xlsx",
                 sheet = 1,
                 col_types = NULL)
CDsets = intersect(CDs$NCBI_NAME,
                   rownames(Healthy_NAT_Tumor.Log2.center.GeneSymbol))

CDsets.df = data.frame(GeneSymbol = CDsets, Name = rep(NA, length = length(CDsets)))

for (i in 1:nrow(CDsets.df)) {
  idx = which(CDs$NCBI_NAME == CDsets[i])
  print(idx)
  CDsets.df$Name[i] = CDs$GENE_NAME[idx]
}

# NAT
sig.matrix = matrix(NA, nrow = length(CDsets), ncol = 4)
rownames(sig.matrix) = CDsets
colnames(sig.matrix) = c("fc", "fc.abs", "t.p", "wilcox.p")

for (i in 1:nrow(sig.matrix)) {
  IS1.i = na.omit(NAT.exp[CDsets[i], IS1.NAT.idx])
  IS2.i = na.omit(NAT.exp[CDsets[i], IS2.NAT.idx])
  if (length(IS1.i) >= (0.5 * length(IS1.NAT.idx)) &
      length(IS2.i) >= (0.5 * length(IS2.NAT.idx))) {
    wilcox.IS = wilcox.test(x = IS1.i, y = IS2.i)
    ttest.IS = t.test(x = IS1.i, y = IS2.i)
    fc.IS = mean(2^IS1.i) / mean(2^IS2.i)
    if (fc.IS > 1) {
      fc.abs.IS = fc.IS
    } else{
      fc.abs.IS = 1 / fc.IS
    }
    sig.matrix[i, ] = c(fc.IS, fc.abs.IS, wilcox.IS$p.value, ttest.IS$p.value)
  } else{
    print(paste0(
      CDsets[i],
      ": length(IS1): ",
      length(IS1.i),
      ": length(IS2): ",
      length(IS2.i)
    ))
  }
}
sig.matrix.CD.NAT = sig.matrix
sig.matrix.NAT.CD = sig.matrix.CD.NAT[which(sig.matrix.CD.NAT[, "wilcox.p"] < 0.05 &
                                              sig.matrix.CD.NAT[, "fc.abs"] > 1.2), ]

# Heatmap
d = NAT.exp[rownames(sig.matrix.NAT.CD), ]

annotation_col = data.frame(Subtype = factor(
  ImmuneTypes.NAT,
  levels = c(1, 2),
  labels = c("NAT.IS1", "NAT.IS2")
),
check.names = FALSE)

rownames(annotation_col) = names(ImmuneTypes.NAT)

# Set colors
ann_colors = list(Subtype = c(NAT.IS1 = "#1F77B4", NAT.IS2 = "#FF7F0E"))

# Heatmap colors
mycolor <- colorRampPalette(colors = c("green", "white", "red"))(100)
# mycolor <- colorRampPalette(colors = c("blue","white","red"))(100)
library("gplots")
# mycolor <- greenred(75)

bk <- c(seq(min(d, na.rm = TRUE), -0.01, by = 0.01), seq(0, max(d, na.rm = TRUE), by =
                                                           0.01))
mycolor <- c(
  colorRampPalette(colors = "blue")(length(which(bk < -2))),
  colorRampPalette(colors = c("blue", "white"))(length(which(bk >=
                                                               -2 & bk < 0))),
  colorRampPalette(colors = c("white", "red"))(length(which(bk >=
                                                              0 & bk < 2))),
  colorRampPalette(colors = c("red"))(length(which(bk >= 2)))
)

# Heatmap d[,col.order]
ph <- pheatmap(
  d[, c(IS1.NAT.idx, IS2.NAT.idx)],
  annotation_col = annotation_col,
  annotation_row = NA,
  annotation_colors = ann_colors,
  scale = "none",
  cluster_cols = FALSE,
  cluster_rows = FALSE,
  annotation_names_row = FALSE,
  annotation_names_col = TRUE,
  show_rownames = TRUE,
  show_colnames = FALSE,
  color = mycolor,
  breaks = bk,
  # clustering_distance_cols = "euclidean",
  clustering_distance_rows = "euclidean",
  # Euclidean correlation
  # clustering_distance_cols = as.dist((1-cor(d, method = "spearman"))),
  # clustering_distance_rows = as.dist((1-cor(t(d), method = "spearman"))),
  # main = "NAT Immune subtype",
  fontsize = 8,
  fontsize_row = 6,
  fontsize_col = 6
)#,

# Tumor
sig.matrix = matrix(NA, nrow = length(CDsets), ncol = 4)
rownames(sig.matrix) = CDsets
colnames(sig.matrix) = c("fc", "fc.abs", "t.p", "wilcox.p")

for (i in 1:nrow(sig.matrix)) {
  IS1.i = na.omit(Tumor.exp[CDsets[i], IS1.Tumor.idx])
  IS2.i = na.omit(Tumor.exp[CDsets[i], IS2.Tumor.idx])
  if (length(IS1.i) > 5 & length(IS2.i) > 5) {
    wilcox.IS = wilcox.test(x = IS1.i, y = IS2.i)
    ttest.IS = t.test(x = IS1.i, y = IS2.i)
    fc.IS = mean(2^IS1.i) / mean(2^IS2.i)
    if (fc.IS > 1) {
      fc.abs.IS = fc.IS
    } else{
      fc.abs.IS = 1 / fc.IS
    }
    sig.matrix[i, ] = c(fc.IS, fc.abs.IS, wilcox.IS$p.value, ttest.IS$p.value)
  } else{
    print(paste0(
      CDsets[i],
      ": length(IS1): ",
      length(IS1.i),
      ": length(IS2): ",
      length(IS2.i)
    ))
  }
}
sig.matrix.CD.Tumor = sig.matrix
sig.matrix.CD.Tumor[which(sig.matrix.CD.Tumor[, "wilcox.p"] < 0.01 &
                            sig.matrix.CD.Tumor[, "fc.abs"] > 1.5), ]


### KEGG pathways --------
# Read the KEGG gmt file
library("GSEABase")
KEGG.sets = getGmt("D:/Proteomics/ssGSEA/c2.cp.kegg_legacy.v2023.2.Hs.symbols.gmt")

names(KEGG.sets)
KEGG.list = geneIds(KEGG.sets)

load(file = "D:/Proteomics/Normal/NormalPrj/RData/Healthy_NAT_Tumor.GSVA.GeneSymbol.20231027.RData")

# GSVA
gsvaPar <- gsvaParam(exprData = Healthy_NAT_Tumor.GSVA.GeneSymbol, geneSets = KEGG.list)

KEGG.es <- gsva(gsvaPar, verbose = FALSE)
# save(KEGG.es, file = "D:/Proteomics/Normal/NormalPrj/RData/KEGG.es.20240318.RData")
load(file = "D:/Proteomics/Normal/NormalPrj/RData/KEGG.es.20240318.RData")

KEGG.es.NAT = KEGG.es[, 21:144]
KEGG.es.Tumor = KEGG.es[, 145:268]

# NAT
sig.matrix = matrix(NA, nrow = nrow(KEGG.es), ncol = 4)
rownames(sig.matrix) = rownames(KEGG.es)
colnames(sig.matrix) = c("fc", "fc.abs", "t.p", "wilcox.p")

for (i in 1:nrow(sig.matrix)) {
  IS1.i = na.omit(KEGG.es.NAT[i, IS1.NAT.idx])
  IS2.i = na.omit(KEGG.es.NAT[i, IS2.NAT.idx])
  if (length(IS1.i) > 5 & length(IS2.i) > 5) {
    wilcox.IS = wilcox.test(x = IS1.i, y = IS2.i)
    ttest.IS = t.test(x = IS1.i, y = IS2.i)
    fc.IS = mean(IS1.i) / mean(IS2.i)
    if (fc.IS > 1) {
      fc.abs.IS = fc.IS
    } else{
      fc.abs.IS = 1 / fc.IS
    }
    sig.matrix[i, ] = c(fc.IS, fc.abs.IS, wilcox.IS$p.value, ttest.IS$p.value)
  } else{
    print(paste0(
      CDsets[i],
      ": length(IS1): ",
      length(IS1.i),
      ": length(IS2): ",
      length(IS2.i)
    ))
  }
}
sig.matrix.KEGG.NAT = sig.matrix
sig.matrix.NAT.KEGG = sig.matrix.KEGG.NAT[which(sig.matrix.KEGG.NAT[, "wilcox.p"] < 0.05 &
                                                  sig.matrix.KEGG.NAT[, "fc.abs"] > 1.5), ]

# Heatmap
d = KEGG.es.NAT[rownames(sig.matrix.NAT.KEGG), ]

annotation_col = data.frame(Subtype = factor(
  ImmuneTypes.NAT,
  levels = c(1, 2),
  labels = c("NAT.IS1", "NAT.IS2")
),
check.names = FALSE)

rownames(annotation_col) = names(ImmuneTypes.NAT)

# Set colors
ann_colors = list(Subtype = c(NAT.IS1 = "#1F77B4", NAT.IS2 = "#FF7F0E"))

# Heatmap colors
mycolor <- colorRampPalette(colors = c("green", "white", "red"))(100)
# mycolor <- colorRampPalette(colors = c("blue","white","red"))(100)
library("gplots")
# mycolor <- greenred(75)

bk <- c(seq(min(d, na.rm = TRUE), -0.01, by = 0.01), seq(0, max(d, na.rm = TRUE), by =
                                                           0.01))
mycolor <- c(
  colorRampPalette(colors = "blue")(length(which(bk < -2))),
  colorRampPalette(colors = c("blue", "white"))(length(which(bk >=
                                                               -2 & bk < 0))),
  colorRampPalette(colors = c("white", "red"))(length(which(bk >=
                                                              0 & bk < 2))),
  colorRampPalette(colors = c("red"))(length(which(bk >= 2)))
)

# Heatmap d[,col.order]
ph <- pheatmap(
  d[, c(IS1.NAT.idx, IS2.NAT.idx)],
  annotation_col = annotation_col,
  annotation_row = NA,
  annotation_colors = ann_colors,
  scale = "none",
  cluster_cols = FALSE,
  cluster_rows = TRUE,
  annotation_names_row = FALSE,
  annotation_names_col = TRUE,
  show_rownames = TRUE,
  show_colnames = FALSE,
  color = mycolor,
  breaks = bk,
  # clustering_distance_cols = "euclidean",
  clustering_distance_rows = "euclidean",
  # Euclidean correlation
  # clustering_distance_cols = as.dist((1-cor(d, method = "spearman"))),
  # clustering_distance_rows = as.dist((1-cor(t(d), method = "spearman"))),
  # main = "NAT Immune subtype",
  fontsize = 8,
  fontsize_row = 6,
  fontsize_col = 6
)#,

# Tumor
sig.matrix = matrix(NA, nrow = nrow(KEGG.es), ncol = 4)
rownames(sig.matrix) = rownames(KEGG.es)
colnames(sig.matrix) = c("fc", "fc.abs", "t.p", "wilcox.p")

for (i in 1:nrow(sig.matrix)) {
  IS1.i = na.omit(KEGG.es.Tumor[i, IS1.Tumor.idx])
  IS2.i = na.omit(KEGG.es.Tumor[i, IS2.Tumor.idx])
  if (length(IS1.i) > 5 & length(IS2.i) > 5) {
    wilcox.IS = wilcox.test(x = IS1.i, y = IS2.i)
    ttest.IS = t.test(x = IS1.i, y = IS2.i)
    fc.IS = mean(IS1.i) / mean(IS2.i)
    if (fc.IS > 1) {
      fc.abs.IS = fc.IS
    } else{
      fc.abs.IS = 1 / fc.IS
    }
    sig.matrix[i, ] = c(fc.IS, fc.abs.IS, wilcox.IS$p.value, ttest.IS$p.value)
  } else{
    print(paste0(
      CDsets[i],
      ": length(IS1): ",
      length(IS1.i),
      ": length(IS2): ",
      length(IS2.i)
    ))
  }
}
sig.matrix.KEGG.Tumor = sig.matrix
sig.matrix.KEGG.Tumor[which(sig.matrix.KEGG.Tumor[, "wilcox.p"] < 0.01 &
                              sig.matrix.KEGG.Tumor[, "fc.abs"] > 1.5), ]


## 3.5 Sankey plot, immune subtype vs proteomic subtype ------------
library(ggsankey)
library(ggplot2)
# install.packages("dplyr")
library(dplyr) # Also needed

# NAT.PS
load(file = "D:/Proteomics/RData/consensus.Results.NAT_20240321.RData")
NAT.PS <- results.NAT[[2]]$consensusClass
names(NAT.PS) <- sapply(
  X = names(NAT.PS),
  FUN = function(x)
    strsplit(x, "_")[[1]][1]
)

load(file = paste0(
  getwd(),
  "/RData/consensus.Results.NAT.decrease_20240321.RData"
))
NAT.PS.decrease <- results.NAT.decrease[[2]]$consensusClass
names(NAT.PS.decrease) <- sapply(
  X = names(NAT.PS.decrease),
  FUN = function(x)
    strsplit(x, "_")[[1]][1]
)

# Tumor.PS
load(file = "D:/Proteomics/RData/consensus.Results.Tumor_20240321.RData")
Tumor.PS <- results.Tumor[[2]]$consensusClass
names(Tumor.PS) <- sapply(
  X = names(Tumor.PS),
  FUN = function(x)
    strsplit(x, "_")[[1]][1]
)

# NAT.IS
load(file = "D:/Proteomics/Normal/NormalPrj/RData/CC.Healthy.NAT.xCell.30.km.eu.20240301.RData")
NAT.IS <- CC.NAT.xCell.km.eu[[2]]$consensusClass
names(NAT.IS) <- sapply(
  X = names(NAT.IS),
  FUN = function(x)
    strsplit(x, "_")[[1]][1]
)

NAT.IS <- CC.NAT.xCell.km.eu[[4]]$consensusClass
names(NAT.IS) <- sapply(
  X = names(NAT.IS),
  FUN = function(x)
    strsplit(x, "_")[[1]][1]
)

# Tumor.IS
load(file = "D:/Proteomics/Normal/NormalPrj/RData/CC.Healthy.Tumor.xCell.km.eu.20240301.RData")
Tumor.IS <- CC.Tumor.xCell.km.eu[[2]]$consensusClass
names(Tumor.IS) <- sapply(
  X = names(Tumor.IS),
  FUN = function(x)
    strsplit(x, "_")[[1]][1]
)

### Tumor.PS-NAT.PS-Tumor.IS-NAT.IS -------
subtype.df = data.frame(
  Tumor.PS = Tumor.PS,
  NAT.PS = NAT.PS[names(Tumor.PS)],
  Tumor.IS = Tumor.IS[names(Tumor.PS)],
  NAT.IS = NAT.IS[names(Tumor.PS)]
)

# NAT.PS - NAT.IS
df.NAT = subtype.df %>%
  make_long(NAT.PS, NAT.IS)
ggplot(
  df.NAT,
  aes(
    x = x,
    next_x = next_x,
    node = node,
    next_node = next_node,
    type = "sankey",
    fill = factor(node)
  )
) +
  geom_alluvial(flow.alpha = 0.75, node.color = 1) +
  # scale_fill_viridis_d(option = "A", alpha = 0.95) +
  scale_fill_manual(values = c("#00A087", "#FF7F00", "#0000CC", "#7F0000")) +
  # scale_fill_manual(values = pal_npg("nrc", alpha = 1)(9)[c(3,1)])+
  labs(title = "NAT.PS-NAT.IS", x = NULL) +
  theme_sankey(base_size = 16)

# Barplot
df = data.frame(PS = factor(NAT.PS), Cluster = factor(NAT.IS))

ggplot(df, aes(x = Cluster, fill = PS)) +
  geom_bar(position = "fill") +
  # scale_fill_manual(values = c("#00A087", "#FF7F00","#0000CC"))+
  labs(y = "Proportion (%)") +
  theme_classic()

fisher.test(table(df))
chisq.test(table(df))

# Tumor.PS - Tumor.IS
df.Tumor = subtype.df %>%
  make_long(Tumor.PS, Tumor.IS)
ggplot(
  df.Tumor,
  aes(
    x = x,
    next_x = next_x,
    node = node,
    next_node = next_node,
    type = "sankey",
    fill = factor(node)
  )
) +
  geom_alluvial(flow.alpha = 0.75, node.color = 1) +
  # scale_fill_viridis_d(option = "A", alpha = 0.95) +
  scale_fill_manual(values = pal_npg("nrc", alpha = 1)(9)[c(3, 1)]) +
  labs(title = "Tumor.PS-Tumor.IS", x = NULL) +
  theme_sankey(base_size = 16)

# Tumor.IS - NAT.IS
df.IS = subtype.df %>%
  make_long(Tumor.IS, NAT.IS)
ggplot(
  df.IS,
  aes(
    x = x,
    next_x = next_x,
    node = node,
    next_node = next_node,
    type = "sankey",
    fill = factor(node)
  )
) +
  geom_alluvial(flow.alpha = 0.75, node.color = 1) +
  # scale_fill_viridis_d(option = "A", alpha = 0.95) +
  scale_fill_manual(values = pal_npg("nrc", alpha = 1)(9)[c(3, 1)]) +
  labs(title = "Tumor.IS-NAT.IS", x = NULL) +
  theme_sankey(base_size = 16)

# Tumor.PS - NAT.PS
df.PS = subtype.df %>%
  make_long(Tumor.PS, NAT.PS)
ggplot(
  df.PS,
  aes(
    x = x,
    next_x = next_x,
    node = node,
    next_node = next_node,
    type = "sankey",
    fill = factor(node)
  )
) +
  geom_alluvial(flow.alpha = 0.75, node.color = 1) +
  # scale_fill_viridis_d(option = "A", alpha = 0.95) +
  scale_fill_manual(values = c("#1F77B4", "#FF7F0E")) +
  labs(title = "Tumor.PS-NAT.PS", x = NULL) +
  theme_sankey(base_size = 16)

length(intersect(names(Tumor.PS)[which(Tumor.PS == 1)], names(NAT.PS)[which(NAT.PS ==
                                                                              1)]))
length(intersect(names(Tumor.PS)[which(Tumor.PS == 2)], names(NAT.PS)[which(NAT.PS ==
                                                                              2)]))

intersect(names(Tumor.PS)[which(Tumor.PS == 2)], names(NAT.PS)[which(NAT.PS ==
                                                                       1)])

df = subtype.df %>%
  make_long(Tumor.PS, NAT.PS, Tumor.IS, NAT.IS)

ggplot(
  df,
  aes(
    x = x,
    next_x = next_x,
    node = node,
    next_node = next_node,
    type = "sankey",
    fill = factor(node)
  )
) +
  geom_alluvial(flow.alpha = 0.75,
                node.color = 1,
                curve_type = "cubic") +
  # scale_fill_viridis_d(option = "A", alpha = 0.95) +
  scale_fill_manual(values = pal_npg("nrc", alpha = 1)(9)[c(3, 1)]) +
  labs(title = "Tumor.PS-Tumor.IS-NAT.PS-NAT.IS", x = NULL) +
  theme_sankey(base_size = 16)

ggplot(
  df,
  aes(
    x = x,
    next_x = next_x,
    node = node,
    next_node = next_node,
    fill = factor(node),
    label = node
  )
) +
  geom_sankey() +
  geom_sankey_label() +
  theme_sankey(base_size = 16)

# NAT.PS.decrease - NAT.IS
subtype.df.decrease = data.frame(NAT.PS = NAT.PS.decrease, NAT.IS = NAT.IS[names(NAT.PS.decrease)])

# NAT.PS - NAT.IS
df.NAT.decrease = subtype.df.decrease %>%
  make_long(NAT.PS, NAT.IS)
ggplot(
  df.NAT.decrease,
  aes(
    x = x,
    next_x = next_x,
    node = node,
    next_node = next_node,
    type = "sankey",
    fill = factor(node)
  )
) +
  geom_alluvial(flow.alpha = 0.75, node.color = 1) +
  # scale_fill_viridis_d(option = "A", alpha = 0.95) +
  scale_fill_manual(values = pal_npg("nrc", alpha = 1)(9)[c(3, 1)]) +
  labs(title = "NAT.PS.dec-NAT.IS", x = NULL) +
  theme_sankey(base_size = 16)

## Multivariate analysis
library("survival")
# Load survival data
load(file = "D:/Proteomics/Normal/NormalPrj/RData/survData.20240327.RData")

Age = survData[names(NAT.PS), "年龄"]
AgeN = rep(0, length = 124)
AgeN[which(Age >= 58)] = 1

Data.OS <- data.frame(
  NPS = NAT.PS,
  # TPS = Tumor.PS,
  # Age = survData[names(conClass), "年龄"],
  Age = AgeN,
  Gender = survData[names(NAT.PS), "性别"],
  Smoking = survData[names(NAT.PS), "吸烟"],
  Alcohol = survData[names(NAT.PS), "饮酒"],
  # Nstage = survData[names(conClass), "淋巴结分期"],
  pTNM = survData[names(NAT.PS), "TNM分期"],
  status = survData[names(NAT.PS), "生存状态"],
  time = survData[names(NAT.PS), "生存时间（日）"]
)
Data.DFS <- data.frame(
  NPS = NAT.PS,
  # TPS = Tumor.PS,
  # Age = survData[names(NAT.PS), "年龄"],
  Age = AgeN,
  Gender = survData[names(NAT.PS), "性别"],
  Smoking = survData[names(NAT.PS), "吸烟"],
  Alcohol = survData[names(NAT.PS), "饮酒"],
  Nstage = survData[names(NAT.PS), "淋巴结分期"],
  pTNM = survData[names(NAT.PS), "TNM分期"],
  status = survData[names(NAT.PS), "无瘤生存状态"],
  time = survData[names(NAT.PS), "无瘤生存时间（日）"]
)
coxph(Surv(time, status) ~ NPS, data = Data.OS)
coxph(Surv(time, status) ~ TPS, data = Data.OS)
coxph(Surv(time, status) ~ NPS + TPS, data = Data.OS)
coxph(Surv(time, status) ~ NPS + TPS + pTNM, data = Data.OS)
coxph(Surv(time, status) ~ NPS + pTNM, data = Data.OS)
summary(coxph(Surv(time, status) ~ Alcohol, data = Data.OS))
summary(coxph(
  Surv(time, status) ~ Age + Gender + Smoking + Alcohol + pTNM + NPS,
  data = Data.OS
))

length(intersect(names(NAT.PS)[which(NAT.PS == 1)], names(Tumor.PS)[which(Tumor.PS == 1)]))
length(intersect(names(NAT.PS)[which(NAT.PS == 2)], names(Tumor.PS)[which(Tumor.PS == 2)]))

### Forest plot ----------
library("survminer")

# OS
mul_cox = coxph(Surv(time, status) ~ Age + Gender + Smoking + Alcohol +
                  pTNM + NPS,
                data = Data.OS)

ggforest(
  model = mul_cox,
  data = Data.OS,
  cpositions = c(0.01, 0.1, 0.3),
  refLabel = "Ref",
  fontsize = 0.7,
  noDigits = 3,
  main = "Hazard Ratio"
)

# DFS
mul_cox.DFS = coxph(Surv(time, status) ~ Age + Gender + Smoking + Alcohol +
                      pTNM + NPS,
                    data = Data.DFS)

ggforest(
  model = mul_cox.DFS,
  data = Data.DFS,
  cpositions = c(0.01, 0.1, 0.3),
  refLabel = "Ref",
  fontsize = 0.7,
  noDigits = 3,
  main = "Hazard Ratio"
)

### Sankey plot study ---------
library(ggsankey)
library(ggplot2)
# install.packages("dplyr")
library(dplyr) # Also needed

df <- mtcars %>%
  make_long(cyl, vs, am, gear, carb)

table(mtcars$carb)

ggplot(
  df,
  aes(
    x = x,
    next_x = next_x,
    node = node,
    next_node = next_node,
    fill = factor(node),
    label = node
  )
) +
  geom_sankey() +
  geom_sankey_label() +
  theme_sankey(base_size = 16)

ggplot(
  df,
  aes(
    x = x,
    next_x = next_x,
    node = node,
    next_node = next_node,
    type = "sankey",
    fill = factor(node)
  )
) +
  geom_alluvial(flow.alpha = 0.75, node.color = 1) +
  scale_fill_viridis_d(option = "A", alpha = 0.95) +
  theme_sankey(base_size = 16)

### ImmuneTypes 4 clusters ------------
library("survival")
library("survminer")

# Load CC results
# load(file = "D:/Proteomics/Normal/NormalPrj/RData/CC.Healthy.Tumor.xCell.km.eu.20240301.RData")
load(file = "D:/Proteomics/Normal/NormalPrj/RData/CC.Healthy.Tumor.xCell.30.km.eu.20240301.RData")

ImmuneTypes.Tumor <- CC.Tumor.xCell.km.eu[[4]]$consensusClass
names(ImmuneTypes.Tumor) <- sapply(
  X = names(ImmuneTypes.Tumor),
  FUN = function(x)
    strsplit(x, "_")[[1]][1]
)

# Load survival data
load(file = "D:/Proteomics/Normal/NormalPrj/RData/survData.20240327.RData")

# Construct survival data
subTypeData <- data.frame(risk = ImmuneTypes.Tumor,
                          status = survData[names(ImmuneTypes.Tumor), "生存状态"],
                          time = survData[names(ImmuneTypes.Tumor), "生存时间（日）"])
subTypeData <- data.frame(risk = ImmuneTypes.Tumor,
                          status = survData[names(ImmuneTypes.Tumor), "无瘤生存状态"],
                          time = survData[names(ImmuneTypes.Tumor), "无瘤生存时间（日）"])
sdf <- survdiff(Surv(subTypeData[, "time"], subTypeData[, "status"]) ~ risk, data =
                  subTypeData)
1 - pchisq(sdf$chisq, length(sdf$n) - 1)

# Plot survival curve
ggsurv <- ggsurvplot(
  fit = survfit(Surv(time, status) ~ risk, data = subTypeData),
  data = subTypeData,
  size = 1,
  # change line size
  palette =
    c("#43CD80", "#FFA500", "#FF0000", "#8B2500"),
  # custom color palettes
  conf.int = FALSE,
  # Add confidence interval
  pval = TRUE,
  # Add p-value
  risk.table = TRUE,
  # Add risk table
  risk.table.col = "strata",
  # Risk table color by groups
  title = "OS",
  xlab = "Survival time in days",
  # customize X axis label.
  legend.labs =
    c("Subtype 1", "Subtype 2", "Subtype 3", "Subtype 4"),
  # Change legend labels
  risk.table.height = 0.25,
  # Useful to change when you have multiple groups
  ggtheme = theme_bw()      # Change ggplot2 theme
)
ggsurv

# Median survival times for each subtype
median(survData[names(ImmuneTypes.Tumor)[which(ImmuneTypes.Tumor == 1)], "生存时间（日）"])
median(survData[names(ImmuneTypes.Tumor)[which(ImmuneTypes.Tumor == 2)], "生存时间（日）"])
median(survData[names(ImmuneTypes.Tumor)[which(ImmuneTypes.Tumor == 3)], "生存时间（日）"])
median(survData[names(ImmuneTypes.Tumor)[which(ImmuneTypes.Tumor == 4)], "生存时间（日）"])

### Cell types -------
# Tumor Immune subtype idx
IS1.Tumor.idx = which(ImmuneTypes.Tumor == 1)
IS2.Tumor.idx = which(ImmuneTypes.Tumor == 2)
IS3.Tumor.idx = which(ImmuneTypes.Tumor == 3)
IS4.Tumor.idx = which(ImmuneTypes.Tumor == 4)

# Differential analysis, Tumor
sig.matrix = matrix(NA, nrow = nrow(Tumor.scores), ncol = 5)
rownames(sig.matrix) = rownames(Tumor.scores)
colnames(sig.matrix) = c("mean.1", "mean.2", "mean.3", "mean.4", "kruskal.p")

for (i in 1:nrow(sig.matrix)) {
  IS1.i = Tumor.scores[i, IS1.Tumor.idx]
  IS2.i = Tumor.scores[i, IS2.Tumor.idx]
  IS3.i = Tumor.scores[i, IS3.Tumor.idx]
  IS4.i = Tumor.scores[i, IS4.Tumor.idx]
  kruskal.IS = kruskal.test(list(IS1.i, IS2.i, IS3.i, IS4.i))
  
  sig.matrix[i, ] = c(mean(IS1.i),
                      mean(IS2.i),
                      mean(IS3.i),
                      mean(IS4.i),
                      kruskal.IS$p.value)
}
sig.matrix.Tumor = sig.matrix
sig.matrix.Tumor.celltypes = sig.matrix.Tumor[which(sig.matrix.Tumor[, "kruskal.p"] < 0.01), ]

# One vs all
sig.matrix = matrix(NA, nrow = nrow(Tumor.scores), ncol = 12)
rownames(sig.matrix) = rownames(Tumor.scores)
colnames(sig.matrix) = c(
  "fc1",
  "fc1.abs",
  "wilcox1.p",
  "fc2",
  "fc2.abs",
  "wilcox2.p",
  "fc3",
  "fc3.abs",
  "wilcox3.p",
  "fc4",
  "fc4.abs",
  "wilcox4.p"
)

for (i in 1:nrow(sig.matrix)) {
  # 1 vs 2,3,4
  IS1.i = Tumor.scores[i, IS1.Tumor.idx]
  IS2.i = Tumor.scores[i, c(IS2.Tumor.idx, IS3.Tumor.idx, IS4.Tumor.idx)]
  wilcox.IS = wilcox.test(x = IS1.i, y = IS2.i)
  fc.IS = mean(IS1.i) / mean(IS2.i)
  if (fc.IS > 1) {
    fc.abs.IS = fc.IS
  } else{
    fc.abs.IS = 1 / fc.IS
  }
  sig.matrix[i, 1:3] = c(fc.IS, fc.abs.IS, wilcox.IS$p.value)
  
  # 2 vs 1,3,4
  IS1.i = Tumor.scores[i, IS2.Tumor.idx]
  IS2.i = Tumor.scores[i, c(IS1.Tumor.idx, IS3.Tumor.idx, IS4.Tumor.idx)]
  wilcox.IS = wilcox.test(x = IS1.i, y = IS2.i)
  fc.IS = mean(IS1.i) / mean(IS2.i)
  if (fc.IS > 1) {
    fc.abs.IS = fc.IS
  } else{
    fc.abs.IS = 1 / fc.IS
  }
  sig.matrix[i, 4:6] = c(fc.IS, fc.abs.IS, wilcox.IS$p.value)
  
  # 3 vs 1,2,4
  IS1.i = Tumor.scores[i, IS3.Tumor.idx]
  IS2.i = Tumor.scores[i, c(IS1.Tumor.idx, IS2.Tumor.idx, IS4.Tumor.idx)]
  wilcox.IS = wilcox.test(x = IS1.i, y = IS2.i)
  fc.IS = mean(IS1.i) / mean(IS2.i)
  if (fc.IS > 1) {
    fc.abs.IS = fc.IS
  } else{
    fc.abs.IS = 1 / fc.IS
  }
  sig.matrix[i, 7:9] = c(fc.IS, fc.abs.IS, wilcox.IS$p.value)
  
  # 4 vs 1,2,3
  IS1.i = Tumor.scores[i, IS4.Tumor.idx]
  IS2.i = Tumor.scores[i, c(IS1.Tumor.idx, IS2.Tumor.idx, IS3.Tumor.idx)]
  wilcox.IS = wilcox.test(x = IS1.i, y = IS2.i)
  fc.IS = mean(IS1.i) / mean(IS2.i)
  if (fc.IS > 1) {
    fc.abs.IS = fc.IS
  } else{
    fc.abs.IS = 1 / fc.IS
  }
  sig.matrix[i, 10:12] = c(fc.IS, fc.abs.IS, wilcox.IS$p.value)
}
sig.matrix.Tumor.onevsall = sig.matrix

cells.feats1 = rownames(sig.matrix.Tumor.onevsall)[which(sig.matrix.Tumor.onevsall[, "fc1"] > 1.5 &
                                                           sig.matrix.Tumor.onevsall[, "wilcox1.p"] < 0.05)]
cells.feats1 = c("Endothelial cells", "mv Endothelial cells", cells.feats1)
cells.feats2 = rownames(sig.matrix.Tumor.onevsall)[which(sig.matrix.Tumor.onevsall[, "fc2"] > 1.5 &
                                                           sig.matrix.Tumor.onevsall[, "wilcox2.p"] < 0.05)]
cells.feats2 = c(cells.feats2, "CD8+ T-cells", "CD8+ Tem", "DC")
cells.feats3 = rownames(sig.matrix.Tumor.onevsall)[which(sig.matrix.Tumor.onevsall[, "fc3"] > 1.5 &
                                                           sig.matrix.Tumor.onevsall[, "wilcox3.p"] < 0.05)]
cells.feats4 = rownames(sig.matrix.Tumor.onevsall)[which(sig.matrix.Tumor.onevsall[, "fc4"] > 1.5 &
                                                           sig.matrix.Tumor.onevsall[, "wilcox4.p"] < 0.05)]
cells.feats4 = c("MSC", "Eosinophils", "Pericytes")
sig.matrix.Tumor.onevsall[cells.feats4, ]

cells.IS1 = c("Endothelial cells", "mv Endothelial cells")
cells.IS2 = c(
  "Plasma cells",
  "CD8+ T-cells",
  "CD8+ Tem",
  "Neutrophils",
  "naive B-cells",
  "B-cells",
  "Memory B-cells",
  "DC"
)  # Neutrophils
cells.IS3 = c("Basophils")
cells.IS4 = c("MSC", "Eosinophils", "Pericytes")


# heatmap
d = t(scale(t(Tumor.scores)))
colnames(d) = sapply(
  X = colnames(d),
  FUN = function(x)
    strsplit(x, "_")[[1]][1]
)

annotation_col = data.frame(
  Subtype = factor(
    ImmuneTypes.Tumor,
    levels = 1:4,
    labels = c("Tumor.IS1", "Tumor.IS2", "Tumor.IS3", "Tumor.IS4")
  ),
  Age = factor(Age),
  Sex = factor(sex),
  Smoke = factor(smoke),
  Alcohol = factor(alcohol),
  Post.radio = factor(post.radio),
  Post.chemo = factor(post.chemo),
  Pathomorphological = factor(wgfx),
  "TNM stage" = factor(tnm),
  Size = factor(size),
  G = factor(G),
  T = factor(T),
  L = factor(L),
  N = factor(N),
  check.names = FALSE
)

rownames(annotation_col) = names(ImmuneTypes.Tumor)

# Set colors
ann_colors = list(
  Subtype = c(
    Tumor.IS1 = "#43CD80",
    Tumor.IS2 = "#FFA500",
    Tumor.IS3 = "#FF0000",
    Tumor.IS4 = "#8B2500"
  ),
  Age = c("0" = "#D3D3D3", "1" = "#000000"),
  Sex = c("0" = "#D3D3D3", "1" = "#000000"),
  Smoke = c("0" = "#D3D3D3", "1" = "#000000"),
  Alcohol = c("0" = "#D3D3D3", "1" = "#000000"),
  Post.radio = c("0" = "#D3D3D3", "1" = "#000000"),
  # Pre.chemo = c("0" = "#D3D3D3", "1" = "#000000"),
  Post.chemo = c("0" = "#D3D3D3", "1" = "#000000"),
  Pathomorphological = c(
    "1" = "#AB82FF",
    "2" = "#FFD700",
    "3" = "#00994e",
    "4" = "#00C5CD"
  ),
  "TNM stage" = c(
    "1" = "#AB82FF",
    "2" = "#FFD700",
    "3" = "#00994e"
  ),
  Size = c(
    "1" = "#AB82FF",
    "2" = "#FFD700",
    "3" = "#00994e"
  ),
  G = c(
    "1" = "#AB82FF",
    "2" = "#FFD700",
    "3" = "#00994e"
  ),
  T = c(
    "1" = "#AB82FF",
    "2" = "#FFD700",
    "3" = "#00994e"
  ),
  L = c(
    "1" = "#AB82FF",
    "2" = "#FFD700",
    "3" = "#00994e",
    "4" = "#00C5CD"
  ),
  N = c(
    "0" = "#AB82FF",
    "1" = "#FFD700",
    "2" = "#00994e",
    "3" = "#00C5CD"
  )
)

# Heatmap colors
mycolor <- colorRampPalette(colors = c("green", "white", "red"))(100)
# mycolor <- colorRampPalette(colors = c("blue","white","red"))(100)
library("gplots")
# mycolor <- greenred(75)

bk <- c(seq(min(d), -0.01, by = 0.01), seq(0, max(d), by = 0.01))
mycolor <- c(
  colorRampPalette(colors = "blue")(length(which(bk < -2))),
  colorRampPalette(colors = c("blue", "white"))(length(which(bk >=
                                                               -2 & bk < 0))),
  colorRampPalette(colors = c("white", "red"))(length(which(bk >=
                                                              0 & bk < 2))),
  colorRampPalette(colors = c("red"))(length(which(bk >= 2)))
)

library("pheatmap")
# Heatmap d[,col.order]
ph <- pheatmap(
  d[c(
    "ImmuneScore",
    "StromaScore",
    "MicroenvironmentScore",
    cells.IS1,
    cells.IS2,
    cells.IS3,
    cells.IS4
  ), c(IS1.Tumor.idx, IS2.Tumor.idx, IS3.Tumor.idx, IS4.Tumor.idx)],
  annotation_col = annotation_col,
  annotation_row = NA,
  annotation_colors = ann_colors,
  scale = "none",
  cluster_cols = FALSE,
  cluster_rows = FALSE,
  annotation_names_row = FALSE,
  annotation_names_col = TRUE,
  show_rownames = TRUE,
  show_colnames = FALSE,
  gaps_row = 3,
  color = mycolor,
  breaks = bk,
  # clustering_distance_cols = "euclidean",
  clustering_distance_rows = "euclidean",
  # euclidean correlation
  # clustering_distance_cols = as.dist((1-cor(d, method = "spearman"))),
  # clustering_distance_rows = as.dist((1-cor(t(d), method = "spearman"))),
  main = "Tumor 4 Immune subtype",
  fontsize = 8,
  fontsize_row = 6,
  fontsize_col = 6
)#,

### Clinical factors ------------------
# Load survival data
load(file = "D:/Proteomics/Normal/NormalPrj/RData/survData.20240327.RData")

# ImmuneScore
IS.1 = Tumor.scores["ImmuneScore", which(ImmuneTypes.Tumor == 1)]
IS.2 = Tumor.scores["ImmuneScore", which(ImmuneTypes.Tumor == 2)]
IS.3 = Tumor.scores["ImmuneScore", which(ImmuneTypes.Tumor == 3)]
IS.4 = Tumor.scores["ImmuneScore", which(ImmuneTypes.Tumor == 4)]
mean(IS.1)
mean(IS.2)
mean(IS.3)
mean(IS.4)
kruskal.test(list(IS.1, IS.2, IS.3, IS.4))

# StromaScore
Stroma.1 = Tumor.scores["StromaScore", which(ImmuneTypes.Tumor == 1)]
Stroma.2 = Tumor.scores["StromaScore", which(ImmuneTypes.Tumor == 2)]
Stroma.3 = Tumor.scores["StromaScore", which(ImmuneTypes.Tumor == 3)]
Stroma.4 = Tumor.scores["StromaScore", which(ImmuneTypes.Tumor == 4)]
mean(Stroma.1)
mean(Stroma.2)
mean(Stroma.3)
mean(Stroma.4)
kruskal.test(list(Stroma.1, Stroma.2, Stroma.3, Stroma.4))

# MicroenvironmentScore
ME.1 = Tumor.scores["MicroenvironmentScore", which(ImmuneTypes.Tumor ==
                                                     1)]
ME.2 = Tumor.scores["MicroenvironmentScore", which(ImmuneTypes.Tumor ==
                                                     2)]
ME.3 = Tumor.scores["MicroenvironmentScore", which(ImmuneTypes.Tumor ==
                                                     3)]
ME.4 = Tumor.scores["MicroenvironmentScore", which(ImmuneTypes.Tumor ==
                                                     4)]
mean(ME.1)
mean(ME.2)
mean(ME.3)
mean(ME.4)
kruskal.test(list(ME.1, ME.2, ME.3, ME.4))

# 3: Gender
sex <- survData[names(ImmuneTypes.Tumor), "性别"]
sex.1 = sex[which(ImmuneTypes.Tumor == 1)]
sex.2 = sex[which(ImmuneTypes.Tumor == 2)]
sex.3 = sex[which(ImmuneTypes.Tumor == 3)]
sex.4 = sex[which(ImmuneTypes.Tumor == 4)]
kruskal.test(list(sex.1, sex.2, sex.3, sex.4))

# 4: Smoking
smoke <- survData[names(ImmuneTypes.Tumor), "吸烟"]
smoke.1 = smoke[which(ImmuneTypes.Tumor == 1)]
smoke.2 = smoke[which(ImmuneTypes.Tumor == 2)]
smoke.3 = smoke[which(ImmuneTypes.Tumor == 3)]
smoke.4 = smoke[which(ImmuneTypes.Tumor == 4)]
kruskal.test(list(smoke.1, smoke.2, smoke.3, smoke.4))

# 5: Alcohol
alcohol <- survData[names(ImmuneTypes.Tumor), "饮酒"]
alcohol.1 = alcohol[which(ImmuneTypes.Tumor == 1)]
alcohol.2 = alcohol[which(ImmuneTypes.Tumor == 2)]
alcohol.3 = alcohol[which(ImmuneTypes.Tumor == 3)]
alcohol.4 = alcohol[which(ImmuneTypes.Tumor == 4)]
kruskal.test(list(alcohol.1, alcohol.2, alcohol.3, alcohol.4))

# 6: TNM stage
tnm <- survData[names(ImmuneTypes.Tumor), "TNM分期"]
tnm.1 = tnm[which(ImmuneTypes.Tumor == 1)]
tnm.2 = tnm[which(ImmuneTypes.Tumor == 2)]
tnm.3 = tnm[which(ImmuneTypes.Tumor == 3)]
tnm.4 = tnm[which(ImmuneTypes.Tumor == 4)]
kruskal.test(list(tnm.1, tnm.2, tnm.3, tnm.4))

# 7: Tumor size
size <- survData[names(ImmuneTypes.Tumor), "肿物大小"]
size.1 = size[which(ImmuneTypes.Tumor == 1)]
size.2 = size[which(ImmuneTypes.Tumor == 2)]
size.3 = size[which(ImmuneTypes.Tumor == 3)]
size.4 = size[which(ImmuneTypes.Tumor == 4)]
kruskal.test(list(size.1, size.2, size.3, size.4))

# 8: Degree of differentiation
G <- survData[names(ImmuneTypes.Tumor), "分化程度"]
G = as.numeric(G)
# G[which(G == "x")] <- NA
G.1 = G[which(ImmuneTypes.Tumor == 1)]
G.2 = G[which(ImmuneTypes.Tumor == 2)]
G.3 = G[which(ImmuneTypes.Tumor == 3)]
G.4 = G[which(ImmuneTypes.Tumor == 4)]
kruskal.test(list(G.1, G.2, G.3, G.4))

# 9: Appearance type
wgfx <- survData[names(ImmuneTypes.Tumor), "外观分型"]
wgfx.1 = wgfx[which(ImmuneTypes.Tumor == 1)]
wgfx.2 = wgfx[which(ImmuneTypes.Tumor == 2)]
wgfx.3 = wgfx[which(ImmuneTypes.Tumor == 3)]
wgfx.4 = wgfx[which(ImmuneTypes.Tumor == 4)]
kruskal.test(list(wgfx.1, wgfx.2, wgfx.3, wgfx.4))

# 10: Infiltration depth
T <- survData[names(ImmuneTypes.Tumor), "浸润深度"]
T.1 = T[which(ImmuneTypes.Tumor == 1)]
T.2 = T[which(ImmuneTypes.Tumor == 2)]
T.3 = T[which(ImmuneTypes.Tumor == 3)]
T.4 = T[which(ImmuneTypes.Tumor == 4)]
kruskal.test(list(T.1, T.2, T.3, T.4))

# 11: Tumor location
L <- survData[names(ImmuneTypes.Tumor), "肿瘤位置"]
L.1 = L[which(ImmuneTypes.Tumor == 1)]
L.2 = L[which(ImmuneTypes.Tumor == 2)]
L.3 = L[which(ImmuneTypes.Tumor == 3)]
L.4 = L[which(ImmuneTypes.Tumor == 4)]
kruskal.test(list(L.1, L.2, L.3, L.4))

# 12: Age
Age <- survData[names(ImmuneTypes.Tumor), "年龄"]
Age[which(Age < 58)] <- 0
Age[which(Age >= 58)] <- 1
Age.1 = Age[which(ImmuneTypes.Tumor == 1)]
Age.2 = Age[which(ImmuneTypes.Tumor == 2)]
Age.3 = Age[which(ImmuneTypes.Tumor == 3)]
Age.4 = Age[which(ImmuneTypes.Tumor == 4)]
kruskal.test(list(Age.1, Age.2, Age.3, Age.4))

# 13: Preoperative radiotherapy
pre.radio <- survData[names(ImmuneTypes.Tumor), "术前放疗情况"]

# 14: Preoperative chemotherapy
pre.chemo <- survData[names(ImmuneTypes.Tumor), "术前化疗情况"]
pre.chemo.1 = pre.chemo[which(ImmuneTypes.Tumor == 1)]
pre.chemo.2 = pre.chemo[which(ImmuneTypes.Tumor == 2)]
pre.chemo.3 = pre.chemo[which(ImmuneTypes.Tumor == 3)]
pre.chemo.4 = pre.chemo[which(ImmuneTypes.Tumor == 4)]
kruskal.test(list(pre.chemo.1, pre.chemo.2, pre.chemo.3, pre.chemo.4))

# 15: Lymph node stage
N <- survData[names(ImmuneTypes.Tumor), "淋巴结分期"]
N.1 = N[which(ImmuneTypes.Tumor == 1)]
N.2 = N[which(ImmuneTypes.Tumor == 2)]
N.3 = N[which(ImmuneTypes.Tumor == 3)]
N.4 = N[which(ImmuneTypes.Tumor == 4)]
kruskal.test(list(N.1, N.2, N.3, N.4))

# 16: Postoperative radiotherapy
post.radio <- survData[names(ImmuneTypes.Tumor), "术后放疗情况"]
post.radio[which(is.na(post.radio))] <- 0
post.radio.1 = post.radio[which(ImmuneTypes.Tumor == 1)]
post.radio.2 = post.radio[which(ImmuneTypes.Tumor == 2)]
post.radio.3 = post.radio[which(ImmuneTypes.Tumor == 3)]
post.radio.4 = post.radio[which(ImmuneTypes.Tumor == 4)]
kruskal.test(list(post.radio.1, post.radio.2, post.radio.3, post.radio.4))

# 17: Postoperative chemotherapy
post.chemo <- survData[names(ImmuneTypes.Tumor), "术后化疗情况"]
post.chemo[which(is.na(post.chemo))] <- 0
post.chemo.1 = post.chemo[which(ImmuneTypes.Tumor == 1)]
post.chemo.2 = post.chemo[which(ImmuneTypes.Tumor == 2)]
post.chemo.3 = post.chemo[which(ImmuneTypes.Tumor == 3)]
post.chemo.4 = post.chemo[which(ImmuneTypes.Tumor == 4)]
kruskal.test(list(post.chemo.1, post.chemo.2, post.chemo.3, post.chemo.4))

### Differences in the abundance of cell types -------
library("ggplot2")

load(file = "D:/Proteomics/Normal/NormalPrj/RData/Healthy_NAT_Tumor.xCell.30.20240301.RData")
Healthy.scores = Healthy_NAT_Tumor.scores.30[1:30, 1:20]
NAT.scores = Healthy_NAT_Tumor.scores.30[1:30, 21:144]
Tumor.scores = Healthy_NAT_Tumor.scores.30[1:30, 145:268]

# Calculate average protein expression levels
cur.Prots.Exp <- c(
  rowMeans(Normal.exp[cur.Prots, ], na.rm = TRUE),
  rowMeans(NonTumor.exp[cur.Prots, ], na.rm = TRUE),
  rowMeans(Tumor.exp[cur.Prots, ], na.rm = TRUE)
)
cur.Prots.Class <- rep(c("Healthy", "NAT", "Tumor"), each = length(cur.Prots))

idx.CT = 33
df <- data.frame(Exp = Healthy_NAT_Tumor.scores.30[idx.CT, ], Class = factor(c(
  rep("Healthy", length = 20),
  rep("NAT", length = 124),
  rep("Tumor", length = 124)
), levels = c("Healthy", "NAT", "Tumor")))

# Create a boxplot for the xCell scores of different classes (Healthy, NAT, Tumor)
p = ggplot(df, aes(x = Class, y = Exp))
p + geom_boxplot(aes(fill = Class), show.legend = FALSE) +
  scale_fill_manual(values = pal_npg("nrc", alpha = 1)(9)[c(3, 4, 1)]) +
  labs(
    title = rownames(Healthy_NAT_Tumor.scores.30)[idx.CT],
    x = NULL,
    y = "xCell score"
  ) +
  theme_classic()

# Perform Wilcoxon tests for the different conditions (NAT vs Healthy, Tumor vs NAT, Tumor vs Healthy)
wilcox.test(x = Healthy_NAT_Tumor.scores.30[idx.CT, 21:144], y = Healthy_NAT_Tumor.scores.30[idx.CT, 145:268], paired = TRUE)
wilcox.test(x = Healthy_NAT_Tumor.scores.30[idx.CT, 21:144], y = Healthy_NAT_Tumor.scores.30[idx.CT, 1:20], paired = FALSE)
wilcox.test(x = Healthy_NAT_Tumor.scores.30[idx.CT, 145:268], y = Healthy_NAT_Tumor.scores.30[idx.CT, 1:20], paired = FALSE)

###  xCell score significance test -------
sig.matrix = matrix(NA, nrow = 33, ncol = 7)
rownames(sig.matrix) = rownames(Healthy_NAT_Tumor.scores.30)
colnames(sig.matrix) = c(
  "NAT_Healthy.fc",
  "NAT_Healthy.p",
  "Tumor_NAT.fc",
  "Tumor_NAT.p",
  "Tumor_Healthy.fc",
  "Tumor_Healthy.p",
  "Kruskal.p"
)

for (i in 1:nrow(sig.matrix)) {
  Healthy.score.i = Healthy_NAT_Tumor.scores.30[i, 1:20]
  NAT.score.i = Healthy_NAT_Tumor.scores.30[i, 21:144]
  Tumor.score.i = Healthy_NAT_Tumor.scores.30[i, 145:268]
  
  wilcox.NAT_Healthy = wilcox.test(x = NAT.score.i, y = Healthy.score.i)
  wilcox.Tumor_NAT = wilcox.test(x = Tumor.score.i, y = NAT.score.i, paired = TRUE)
  wilcox.Tumor_Healthy = wilcox.test(x = Tumor.score.i, y = Healthy.score.i)
  Kruskal.res = kruskal.test(x = list(Healthy.score.i, NAT.score.i, Tumor.score.i))
  
  sig.matrix[i, ] = c(
    mean(NAT.score.i) / mean(Healthy.score.i),
    wilcox.NAT_Healthy$p.value,
    mean(Tumor.score.i) / mean(NAT.score.i),
    wilcox.Tumor_NAT$p.value,
    mean(Tumor.score.i) / mean(Healthy.score.i),
    wilcox.Tumor_Healthy$p.value,
    Kruskal.res$p.value
  )
}

# Store significance results in a data frame and adjust p-values using the BH method
sig.df = data.frame(
  Healthy_NAT.fc = sig.matrix[, "NAT_Healthy.fc"],
  Healthy_NAT.p = sig.matrix[, "NAT_Healthy.p"],
  Healthy_NAT.fdr = p.adjust(sig.matrix[, "NAT_Healthy.p"], method = "BH"),
  Tumor_NAT.fc = sig.matrix[, "Tumor_NAT.fc"],
  Tumor_NAT.p = sig.matrix[, "Tumor_NAT.p"],
  Tumor_NAT.fdr = p.adjust(sig.matrix[, "Tumor_NAT.p"], method = "BH"),
  Tumor_Healthy.fc = sig.matrix[, "Tumor_Healthy.fc"],
  Tumor_Healthy.p = sig.matrix[, "Tumor_Healthy.p"],
  Tumor_Healthy.fdr = p.adjust(sig.matrix[, "Tumor_Healthy.p"], method = "BH"),
  Kruskal.p = sig.matrix[, "Kruskal.p"],
  Kruskal.fdr = p.adjust(sig.matrix[, "Kruskal.p"], method = "BH")
)

# Optionally, write the significance results to a CSV file
# write.csv(sig.df, file = "D:/Proteomics/Normal/NormalPrj/ResData/sig.df.xCell.20240717.csv")

### clinical factors ------------------

# Load data
load(file = "D:/Proteomics/Normal/NormalPrj/RData/Healthy_NAT_Tumor.xCell.30.20240301.RData")
Healthy.scores = Healthy_NAT_Tumor.scores.30[, 1:20]
NAT.scores = Healthy_NAT_Tumor.scores.30[, 21:144]
Tumor.scores = Healthy_NAT_Tumor.scores.30[, 145:268]

# Load survival data
load(file = "D:/Proteomics/Normal/NormalPrj/RData/survData.20240327.RData")
sampleNames = sapply(
  colnames(Healthy_NAT_Tumor.scores.30)[21:144],
  FUN = function(x)
    strsplit(x, "_")[[1]][1]
)
survData = survData[sampleNames, ]
colnames(NAT.scores) = sampleNames
colnames(Tumor.scores) = sampleNames

# ********* NAT ***********
idx = 31

# Age (>=58 vs <58)
wilcox.test(x = NAT.scores[idx, rownames(survData)[which(survData$年龄 < 58)]], y = NAT.scores[idx, rownames(survData)[which(survData$年龄 >= 58)]])
wilcox.test(x = Tumor.scores[idx, rownames(survData)[which(survData$年龄 < 58)]], y = Tumor.scores[idx, rownames(survData)[which(survData$年龄 >= 58)]])

# Sex (0 vs 1)
wilcox.test(x = NAT.scores[idx, rownames(survData)[which(survData$性别 == 0)]], y = NAT.scores[idx, rownames(survData)[which(survData$性别 == 1)]])
wilcox.test(x = Tumor.scores[idx, rownames(survData)[which(survData$性别 == 0)]], y = Tumor.scores[idx, rownames(survData)[which(survData$性别 == 1)]])

# NAT
df <- data.frame(
  Score = c(NAT.scores[31, ], NAT.scores[32, ]),
  Type = factor(rep(c(
    "ImmuneScore", "StromaScore"
  ), each = 124)),
  Sex = factor(rep(survData[colnames(NAT.scores), "性别"], length = 124 *
                     2))
)
p = ggplot(df, aes(x = Type, y = Score))
p + geom_boxplot(aes(fill = Sex), show.legend = TRUE) +
  labs(title = "NAT", x = NULL, y = "Score") +
  theme_classic()

# Tumor, NAT Immune score, Female vs Male
df <- data.frame(
  Score = c(NAT.scores[31, ], Tumor.scores[31, ]),
  Type = factor(rep(c("NAT", "Tumor"), each = 124)),
  Sex = factor(rep(survData[colnames(NAT.scores), "性别"], length = 124 *
                     2))
)
p = ggplot(df, aes(x = Type, y = Score))
p + geom_boxplot(aes(fill = Sex), show.legend = TRUE) +
  labs(title = NULL, x = NULL, y = "ImmuneScore") +
  theme_classic()

# Tumor
df <- data.frame(
  Score = c(Tumor.scores[31, ], Tumor.scores[32, ]),
  Type = factor(rep(c(
    "ImmuneScore", "StromaScore"
  ), each = 124)),
  Sex = factor(rep(survData[colnames(NAT.scores), "性别"], length = 124 *
                     2))
)

p = ggplot(df, aes(x = Type, y = Score))
p + geom_boxplot(aes(fill = Sex), show.legend = TRUE) +
  labs(title = "Tumor", x = NULL, y = "Score") +
  theme_classic()

# Smoking (0 vs 1)
wilcox.test(x = NAT.scores[idx, rownames(survData)[which(survData$吸烟 == 0)]], y = NAT.scores[idx, rownames(survData)[which(survData$吸烟 == 1)]])
wilcox.test(x = Tumor.scores[idx, rownames(survData)[which(survData$吸烟 == 0)]], y = Tumor.scores[idx, rownames(survData)[which(survData$吸烟 == 1)]])

# Alcohol consumption (0 vs 1)
wilcox.test(x = NAT.scores[idx, rownames(survData)[which(survData$饮酒 == 0)]], y = NAT.scores[idx, rownames(survData)[which(survData$饮酒 == 1)]])
wilcox.test(x = Tumor.scores[idx, rownames(survData)[which(survData$饮酒 == 0)]], y = Tumor.scores[idx, rownames(survData)[which(survData$饮酒 == 1)]])

# wgfx (Appearance type)
IS.1 = NAT.scores[idx, rownames(survData)[which(survData$外观分型 == 1)]]
IS.2 = NAT.scores[idx, rownames(survData)[which(survData$外观分型 == 2)]]
IS.3 = NAT.scores[idx, rownames(survData)[which(survData$外观分型 == 3)]]
IS.4 = NAT.scores[idx, rownames(survData)[which(survData$外观分型 == 4)]]
kruskal.test(list(IS.1, IS.2, IS.3, IS.4))

IS.1 = Tumor.scores[idx, rownames(survData)[which(survData$外观分型 == 1)]]
IS.2 = Tumor.scores[idx, rownames(survData)[which(survData$外观分型 == 2)]]
IS.3 = Tumor.scores[idx, rownames(survData)[which(survData$外观分型 == 3)]]
IS.4 = Tumor.scores[idx, rownames(survData)[which(survData$外观分型 == 4)]]
kruskal.test(list(IS.1, IS.2, IS.3, IS.4))

# Tumor size 1, 2, 3
IS.1 = NAT.scores[idx, rownames(survData)[which(survData$肿物大小 == 1)]]
IS.2 = NAT.scores[idx, rownames(survData)[which(survData$肿物大小 == 2)]]
IS.3 = NAT.scores[idx, rownames(survData)[which(survData$肿物大小 == 3)]]
kruskal.test(list(IS.1, IS.2, IS.3))

IS.1 = Tumor.scores[idx, rownames(survData)[which(survData$肿物大小 == 1)]]
IS.2 = Tumor.scores[idx, rownames(survData)[which(survData$肿物大小 == 2)]]
IS.3 = Tumor.scores[idx, rownames(survData)[which(survData$肿物大小 == 3)]]
kruskal.test(list(IS.1, IS.2, IS.3))

# Stage TNM clinical stage
IS.1 = NAT.scores[idx, rownames(survData)[which(survData$TNM分期 == 1)]]
IS.2 = NAT.scores[idx, rownames(survData)[which(survData$TNM分期 == 2)]]
IS.3 = NAT.scores[idx, rownames(survData)[which(survData$TNM分期 == 3)]]
kruskal.test(list(IS.1, IS.2, IS.3))

IS.1 = Tumor.scores[idx, rownames(survData)[which(survData$TNM分期 == 1)]]
IS.2 = Tumor.scores[idx, rownames(survData)[which(survData$TNM分期 == 2)]]
IS.3 = Tumor.scores[idx, rownames(survData)[which(survData$TNM分期 == 3)]]
kruskal.test(list(IS.1, IS.2, IS.3))

# NAT
df <- data.frame(
  Score = c(NAT.scores[31, ], NAT.scores[32, ]),
  Type = factor(rep(c(
    "ImmuneScore", "StromaScore"
  ), each = 124)),
  TNM = factor(rep(survData[colnames(NAT.scores), "TNM分期"], length = 124 *
                     2))
)
p = ggplot(df, aes(x = Type, y = Score))
p + geom_boxplot(aes(fill = TNM), show.legend = TRUE) +
  labs(title = "NAT", x = NULL, y = "Score") +
  theme_classic()

# Tumor
df <- data.frame(
  Score = c(Tumor.scores[31, ], Tumor.scores[32, ]),
  Type = factor(rep(c(
    "ImmuneScore", "StromaScore"
  ), each = 124)),
  TNM = factor(rep(survData[colnames(NAT.scores), "TNM分期"], length = 124 *
                     2))
)
p = ggplot(df, aes(x = Type, y = Score))
p + geom_boxplot(aes(fill = TNM), show.legend = TRUE) +
  labs(title = "Tumor", x = NULL, y = "Score") +
  theme_classic()

# G Differentiation degree 1,2,3
IS.1 = NAT.scores[idx, rownames(survData)[which(survData$分化程度 == 1)]]
IS.2 = NAT.scores[idx, rownames(survData)[which(survData$分化程度 == 2)]]
IS.3 = NAT.scores[idx, rownames(survData)[which(survData$分化程度 == 3)]]
kruskal.test(list(IS.1, IS.2, IS.3))

IS.1 = Tumor.scores[idx, rownames(survData)[which(survData$分化程度 == 1)]]
IS.2 = Tumor.scores[idx, rownames(survData)[which(survData$分化程度 == 2)]]
IS.3 = Tumor.scores[idx, rownames(survData)[which(survData$分化程度 == 3)]]
kruskal.test(list(IS.1, IS.2, IS.3))

# T Infiltration depth 1,2,3
IS.1 = NAT.scores[idx, rownames(survData)[which(survData$浸润深度 == 1)]]
IS.2 = NAT.scores[idx, rownames(survData)[which(survData$浸润深度 == 2)]]
IS.3 = NAT.scores[idx, rownames(survData)[which(survData$浸润深度 == 3)]]
kruskal.test(list(IS.1, IS.2, IS.3))

IS.1 = Tumor.scores[idx, rownames(survData)[which(survData$浸润深度 == 1)]]
IS.2 = Tumor.scores[idx, rownames(survData)[which(survData$浸润深度 == 2)]]
IS.3 = Tumor.scores[idx, rownames(survData)[which(survData$浸润深度 == 3)]]
kruskal.test(list(IS.1, IS.2, IS.3))

# NAT
df <- data.frame(
  Score = c(NAT.scores[31, ], NAT.scores[32, ]),
  Type = factor(rep(c(
    "ImmuneScore", "StromaScore"
  ), each = 124)),
  TStage = factor(rep(survData[colnames(NAT.scores), "浸润深度"], length = 124 *
                        2))
)
p = ggplot(df, aes(x = Type, y = Score))
p + geom_boxplot(aes(fill = TStage), show.legend = TRUE) +
  labs(title = "NAT", x = NULL, y = "Score") +
  theme_classic()

# Tumor
df <- data.frame(
  Score = c(Tumor.scores[31, ], Tumor.scores[32, ]),
  Type = factor(rep(c(
    "ImmuneScore", "StromaScore"
  ), each = 124)),
  TStage = factor(rep(survData[colnames(NAT.scores), "浸润深度"], length = 124 *
                        2))
)

p = ggplot(df, aes(x = Type, y = Score))
p + geom_boxplot(aes(fill = TStage), show.legend = TRUE) +
  labs(title = "Tumor", x = NULL, y = "Score") +
  theme_classic()

# L: 1,2,3,4,NA
IS.1 = NAT.scores[idx, rownames(survData)[which(survData$肿瘤位置 == 1)]]
IS.2 = NAT.scores[idx, rownames(survData)[which(survData$肿瘤位置 == 2)]]
IS.3 = NAT.scores[idx, rownames(survData)[which(survData$肿瘤位置 == 3)]]
IS.4 = NAT.scores[idx, rownames(survData)[which(survData$肿瘤位置 == 4)]]
kruskal.test(list(IS.1, IS.2, IS.3, IS.4))

IS.1 = Tumor.scores[idx, rownames(survData)[which(survData$肿瘤位置 == 1)]]
IS.2 = Tumor.scores[idx, rownames(survData)[which(survData$肿瘤位置 == 2)]]
IS.3 = Tumor.scores[idx, rownames(survData)[which(survData$肿瘤位置 == 3)]]
IS.4 = Tumor.scores[idx, rownames(survData)[which(survData$肿瘤位置 == 4)]]
kruskal.test(list(IS.1, IS.2, IS.3, IS.4))

# N: Lymph node stage 0, 1,2,3,NA
table(survData$淋巴结分期)
IS.1 = NAT.scores[idx, rownames(survData)[which(survData$淋巴结分期 == 0)]]
IS.2 = NAT.scores[idx, rownames(survData)[which(survData$淋巴结分期 == 1)]]
IS.3 = NAT.scores[idx, rownames(survData)[which(survData$淋巴结分期 == 2)]]
IS.4 = NAT.scores[idx, rownames(survData)[which(survData$淋巴结分期 == 3)]]
kruskal.test(list(IS.1, IS.2, IS.3, IS.4))
wilcox.test(x = IS.4, y = IS.1)

IS.1 = Tumor.scores[idx, rownames(survData)[which(survData$淋巴结分期 == 0)]]
IS.2 = Tumor.scores[idx, rownames(survData)[which(survData$淋巴结分期 == 1)]]
IS.3 = Tumor.scores[idx, rownames(survData)[which(survData$淋巴结分期 == 2)]]
IS.4 = Tumor.scores[idx, rownames(survData)[which(survData$淋巴结分期 == 3)]]
kruskal.test(list(IS.1, IS.2, IS.3, IS.4))
wilcox.test(x = IS.4, y = IS.3)

# NAT
df <- data.frame(
  Score = c(NAT.scores[31, ], NAT.scores[32, ]),
  Type = factor(rep(c(
    "ImmuneScore", "StromaScore"
  ), each = 124)),
  NStage = factor(rep(survData[colnames(NAT.scores), "淋巴结分期"], length = 124 *
                        2))
)
p = ggplot(df, aes(x = Type, y = Score))
p + geom_boxplot(aes(fill = NStage), show.legend = TRUE) +
  labs(title = "NAT", x = NULL, y = "Score") +
  theme_classic()

# Tumor
df <- data.frame(
  Score = c(Tumor.scores[31, ], Tumor.scores[32, ]),
  Type = factor(rep(c(
    "ImmuneScore", "StromaScore"
  ), each = 124)),
  NStage = factor(rep(survData[colnames(NAT.scores), "淋巴结分期"], length = 124 *
                        2))
)

p = ggplot(df, aes(x = Type, y = Score))
p + geom_boxplot(aes(fill = NStage), show.legend = TRUE) +
  labs(title = "Tumor", x = NULL, y = "Score") +
  theme_classic()

# Tumor, StromaScore, NStage
df <- data.frame(Score = Tumor.scores[32, ], NStage = factor(survData[colnames(NAT.scores), "淋巴结分期"]))

p = ggplot(df, aes(x = NStage, y = Score))
p + geom_boxplot(aes(fill = NStage), show.legend = TRUE) +
  labs(title = NULL, x = NULL, y = "StromaScore") +
  theme_classic()

# 0 vs 1+2+3
IS.1 = NAT.scores[idx, rownames(survData)[which(survData$淋巴结分期 == 0)]]
IS.2 = NAT.scores[idx, rownames(survData)[which(survData$淋巴结分期 == 1 |
                                                  survData$淋巴结分期 == 2 |
                                                  survData$淋巴结分期 == 3)]]
wilcox.test(x = IS.1, y = IS.2)

IS.1 = Tumor.scores[idx, rownames(survData)[which(survData$淋巴结分期 == 0)]]
IS.2 = Tumor.scores[idx, rownames(survData)[which(survData$淋巴结分期 == 1 |
                                                    survData$淋巴结分期 == 2 |
                                                    survData$淋巴结分期 == 3)]]
wilcox.test(x = IS.1, y = IS.2)

IS.1 = Tumor.scores[idx, rownames(survData)[which(survData$淋巴结分期 == 0)]]
IS.2 = Tumor.scores[idx, rownames(survData)[which(survData$淋巴结分期 == 1)]]
IS.3 = Tumor.scores[idx, rownames(survData)[which(survData$淋巴结分期 == 2)]]
IS.4 = Tumor.scores[idx, rownames(survData)[which(survData$淋巴结分期 == 3)]]
kruskal.test(list(IS.1, IS.2, IS.3, IS.4))

# Plot MSC scores
plot(NAT.scores["MSC", ], Tumor.scores["MSC", ])

# Load ggplot2 library
library(ggplot2)

r.res = data.frame(
  c = rep(0, length = 33),
  r2 = rep(0, length = 33),
  r2.adj = rep(0, length = 33)
)
rownames(r.res) = rownames(NAT.scores)
for (idx in 1:33) {
  df <- data.frame(
    x = NAT.scores[idx, ],
    # Generate data
    y = Tumor.scores[idx, ]
  )
  
  # Perform linear fitting
  model <- lm(y ~ x, df)
  
  # Get the regression model summary
  model.sum = summary(model)
  r.res$c[idx] = model$coefficients[2]
  r.res$r2[idx] = model.sum$r.squared
  r.res$r2.adj[idx] = model.sum$adj.r.squared
}

# Create example data for idx=26
df <- data.frame(x = NAT.scores["MSC", ], y = Tumor.scores["MSC", ])

# Create scatter plot and add linear fitting line
ggplot(df, aes(x = x, y = y)) +
  geom_point() +
  geom_smooth(method = "lm", se = TRUE) +
  labs(x = "MSC score in NATs", y = "MSC score in Tumors") +
  theme_classic()

# Perform linear fitting
model <- lm(y ~ x, df)

# Get the regression model summary
summary(model)

# GREM1 and MSC expression
load(file = "D:/Proteomics/Normal/NormalPrj/RData/Healthy_NAT_Tumor.noCorrected.High.Log2.center.20240616.RData")
Healthy_NAT_Tumor.Log2.center
Tumor.exp = Healthy_NAT_Tumor.Log2.center[, 144:268]
GREM1.exp = Tumor.exp["O60565", ]
names(GREM1.exp) = sapply(
  names(GREM1.exp),
  FUN = function(x)
    strsplit(x, "_")[[1]][1]
)
df <- data.frame(x = GREM1.exp[colnames(Tumor.scores)], y = Tumor.scores["MSC", ])

# Create scatter plot and add linear fitting line
ggplot(df, aes(x = x, y = y)) +
  geom_point() +
  geom_smooth(method = "lm", se = FALSE) +
  theme_classic()

# Perform linear fitting
model <- lm(y ~ x, df)

# Get the regression model summary
summary(model)

# Load necessary libraries for survival analysis
library("survcomp")
library("survminer")

# 31: ImmuneScore 32: StromaScore, KM plot, NAT
df = data.frame(Score = NAT.scores["MSC", ],
                status = survData[colnames(NAT.scores), "生存状态"],
                time = survData[colnames(NAT.scores), "生存时间（日）"])

df = data.frame(Score = NAT.scores["MSC", ],
                status = survData[colnames(NAT.scores), "无瘤生存状态"],
                time = survData[colnames(NAT.scores), "无瘤生存时间（日）"])

# Tumor
df = data.frame(Score = Tumor.scores["Pericytes", ],
                status = survData[colnames(NAT.scores), "生存状态"],
                time = survData[colnames(NAT.scores), "生存时间（日）"])

df = data.frame(Score = Tumor.scores["MSC", ],
                status = survData[colnames(NAT.scores), "无瘤生存状态"],
                time = survData[colnames(NAT.scores), "无瘤生存时间（日）"])

coxph(Surv(time, status) ~ Score, data = df)
sdf <- survdiff(Surv(time, status) ~ Score, data = df)
1 - pchisq(sdf$chisq, length(sdf$n) - 1)

# Cut-point: median
Score = NAT.scores["MSC", ]
risk = rep(0, length = ncol(NAT.scores))
risk[which(Score > median(Score))] = 1
df.median = data.frame(Score = risk,
                       status = survData[colnames(NAT.scores), "生存状态"],
                       time = survData[colnames(NAT.scores), "生存时间（日）"])
sdf <- survdiff(Surv(time, status) ~ Score, data = df.median)
1 - pchisq(sdf$chisq, length(sdf$n) - 1)

# Determine the optimal cutpoint of variables
res.cut <- surv_cutpoint(
  df,
  time = "time",
  event = "status",
  variables = c("Score"),
  minprop = 0.05
)
# Plot cutpoint
plot(res.cut, "Score", palette = "npg")

# Categorize variables
res.cat <- surv_categorize(res.cut)
sdf <- survdiff(Surv(time, status) ~ Score, data = res.cat)
1 - pchisq(sdf$chisq, length(sdf$n) - 1)

# Plot survival curve
ggsurv <- ggsurvplot(
  fit = survfit(Surv(time, status) ~ Score, data = res.cat),
  data = res.cat,
  size = 1,
  conf.int = FALSE,
  pval = TRUE,
  risk.table = TRUE,
  risk.table.col = "strata",
  title = "DFS, Tumor, MSC",
  xlab = "Survival time in days",
  legend.labs = c("High", "Low"),
  risk.table.height = 0.25,
  ggtheme = theme_bw()
)
ggsurv

#  ***** TASA - Cell types correlation *****-------
library(GSVA)

# Load expression profile
load(file = "D:/Proteomics/Normal/NormalPrj/RData/Healthy_NAT_Tumor.GSVA.Prot.20231027.RData")

# TASA gene set
TASA = c("JUND",
         "ACE",
         "TPPP",
         "DPT",
         "CSRP1",
         "CXCL12",
         "CNN1",
         "FGL2",
         "MYADM")

TASA.Prot = rep(NA, length = length(TASA))

# Loop through TASA genes and map them to proteins
for (i in 1:length(TASA.Prot)) {
  idx <- which(Protein_Gene[, "Gene"] == TASA[i])
  print(idx)
  TASA.Prot[i] = Protein_Gene[idx, "Protein"]
}

# Load differential analysis results
load(file = "D:/Proteomics/Normal/NormalPrj/RData/Diff.H_NAT_T.noRUV2.High.20230925.RData")

# Identify differentially expressed proteins for NonTumor vs Healthy comparison
NonTumor.Up.Prots <- rownames(NonTumor_Healthy)[which(NonTumor_Healthy[, "p.adj"] < 0.01 &
                                                        NonTumor_Healthy[, "f"] > 1.5)]
NonTumor.Down.Prots <- rownames(NonTumor_Healthy)[which(NonTumor_Healthy[, "p.adj"] < 0.01 &
                                                          NonTumor_Healthy[, "f"] < 1 /
                                                          1.5)]
NonTumor.NS.Prots <- rownames(NonTumor_Healthy)[which(NonTumor_Healthy[, "p.adj"] > 0.01 |
                                                        (NonTumor_Healthy[, "f"] >= 1 /
                                                           1.5 &
                                                           NonTumor_Healthy[, "f"] <= 1.5))]

# Identify differentially expressed proteins for NAT vs Tumor comparison
NAT.Up.Prots <- rownames(Tumor_NAT)[which(Tumor_NAT[, "p.adj"] < 0.01 &
                                            Tumor_NAT[, "f"] > 1.5)]
NAT.Down.Prots <- rownames(Tumor_NAT)[which(Tumor_NAT[, "p.adj"] < 0.01 &
                                              Tumor_NAT[, "f"] < 1 / 1.5)]
NAT.NS.Prots <- rownames(Tumor_NAT)[which(Tumor_NAT[, "p.adj"] > 0.01 |
                                            (Tumor_NAT[, "f"] >= 1 / 1.5 &
                                               Tumor_NAT[, "f"] <= 1.5))]

# I: SD
SD.Prots <- intersect(NonTumor.NS.Prots, NAT.Down.Prots)
SD.Symbol = Protein_Gene[SD.Prots, "Gene"]

# II: SU
SU.Prots <- intersect(NonTumor.NS.Prots, NAT.Up.Prots)
SU.Symbol = Protein_Gene[SU.Prots, "Gene"]

# III: UU
UU.Prots <- intersect(NonTumor.Up.Prots, NAT.Up.Prots)
UU.Symbol = Protein_Gene[UU.Prots, "Gene"]

# IV: DD
DD.Prots <- intersect(NonTumor.Down.Prots, NAT.Down.Prots)
DD.Symbol = Protein_Gene[DD.Prots, "Gene"]

# V: DU
DU.Prots <- intersect(NonTumor.Down.Prots, NAT.Up.Prots)
DU.Symbol = Protein_Gene[DU.Prots, "Gene"]

# VI: DS
DS.Prots <- intersect(NonTumor.Down.Prots, NAT.NS.Prots)
DS.Symbol = Protein_Gene[DS.Prots, "Gene"]

# VII: UD (Upregulated in NonTumor, Downregulated in NAT)
UD.Prots <- intersect(NonTumor.Up.Prots, NAT.Down.Prots)
UD.Symbol = Protein_Gene[UD.Prots, "Gene"]

# VIII: US
US.Prots <- intersect(NonTumor.Up.Prots, NAT.NS.Prots)
US.Symbol = Protein_Gene[US.Prots, "Gene"]

##  TASA - Cell types correlation -------
library(GSVA)

# Load expression profile
load(file = "D:/Proteomics/Normal/NormalPrj/RData/Healthy_NAT_Tumor.GSVA.Prot.20231027.RData")

# TASA gene set
TASA = c("JUND",
         "ACE",
         "TPPP",
         "DPT",
         "CSRP1",
         "CXCL12",
         "CNN1",
         "FGL2",
         "MYADM")

TASA.Prot = rep(NA, length = length(TASA))

# Loop through TASA genes and map them to proteins
for (i in 1:length(TASA.Prot)) {
  idx <- which(Protein_Gene[, "Gene"] == TASA[i])
  print(idx)
  TASA.Prot[i] = Protein_Gene[idx, "Protein"]
}

# Load differential analysis results
load(file = "D:/Proteomics/Normal/NormalPrj/RData/Diff.H_NAT_T.noRUV2.High.20230925.RData")

# Identify differentially expressed proteins for NonTumor vs Healthy comparison
NonTumor.Up.Prots <- rownames(NonTumor_Healthy)[which(NonTumor_Healthy[, "p.adj"] < 0.01 &
                                                        NonTumor_Healthy[, "f"] > 1.5)]
NonTumor.Down.Prots <- rownames(NonTumor_Healthy)[which(NonTumor_Healthy[, "p.adj"] < 0.01 &
                                                          NonTumor_Healthy[, "f"] < 1 /
                                                          1.5)]
NonTumor.NS.Prots <- rownames(NonTumor_Healthy)[which(NonTumor_Healthy[, "p.adj"] > 0.01 |
                                                        (NonTumor_Healthy[, "f"] >= 1 /
                                                           1.5 &
                                                           NonTumor_Healthy[, "f"] <= 1.5))]

# Identify differentially expressed proteins for NAT vs Tumor comparison
NAT.Up.Prots <- rownames(Tumor_NAT)[which(Tumor_NAT[, "p.adj"] < 0.01 &
                                            Tumor_NAT[, "f"] > 1.5)]
NAT.Down.Prots <- rownames(Tumor_NAT)[which(Tumor_NAT[, "p.adj"] < 0.01 &
                                              Tumor_NAT[, "f"] < 1 / 1.5)]
NAT.NS.Prots <- rownames(Tumor_NAT)[which(Tumor_NAT[, "p.adj"] > 0.01 |
                                            (Tumor_NAT[, "f"] >= 1 / 1.5 &
                                               Tumor_NAT[, "f"] <= 1.5))]

# I: SD (Shared Downregulated proteins)
SD.Prots <- intersect(NonTumor.NS.Prots, NAT.Down.Prots)
SD.Symbol = Protein_Gene[SD.Prots, "Gene"]

# II: SU (Shared Upregulated proteins)
SU.Prots <- intersect(NonTumor.NS.Prots, NAT.Up.Prots)
SU.Symbol = Protein_Gene[SU.Prots, "Gene"]

# III: UU (Unique Upregulated proteins)
UU.Prots <- intersect(NonTumor.Up.Prots, NAT.Up.Prots)
UU.Symbol = Protein_Gene[UU.Prots, "Gene"]

# IV: DD (Downregulated proteins in both)
DD.Prots <- intersect(NonTumor.Down.Prots, NAT.Down.Prots)
DD.Symbol = Protein_Gene[DD.Prots, "Gene"]

# V: DU (Downregulated in NonTumor, Upregulated in NAT)
DU.Prots <- intersect(NonTumor.Down.Prots, NAT.Up.Prots)
DU.Symbol = Protein_Gene[DU.Prots, "Gene"]

# VI: DS (Downregulated in NonTumor, NS in NAT)
DS.Prots <- intersect(NonTumor.Down.Prots, NAT.NS.Prots)
DS.Symbol = Protein_Gene[DS.Prots, "Gene"]

# VII: UD (Upregulated in NonTumor, Downregulated in NAT)
UD.Prots <- intersect(NonTumor.Up.Prots, NAT.Down.Prots)
UD.Symbol = Protein_Gene[UD.Prots, "Gene"]

# VIII: US (Upregulated in NonTumor, NS in NAT)
US.Prots <- intersect(NonTumor.Up.Prots, NAT.NS.Prots)
US.Symbol = Protein_Gene[US.Prots, "Gene"]

# Create a list of gene sets for GSVA analysis
gs = list(
  TASA = TASA.Prot,
  SD = SD.Prots,
  SU = SU.Prots,
  UU = UU.Prots,
  DD = DD.Prots,
  DU = DU.Prots,
  DS = DS.Prots,
  UD = UD.Prots,
  US = US.Prots
)

gs.Symbol = list(
  TASA = TASA,
  SD = SD.Symbol,
  SU = SU.Symbol,
  UU = UU.Symbol,
  DD = DD.Symbol,
  DU = DU.Symbol,
  DS = DS.Symbol,
  UD = UD.Symbol,
  US = US.Symbol
)

# Load previously saved gene sets
load(file = "D:/Proteomics/Normal/NormalPrj/RData/gs.TASA.8mode.20240308.RData")
load(file = "D:/Proteomics/Normal/NormalPrj/RData/Healthy_NAT_Tumor.xCell.30.20240301.RData")

# Perform GSVA
gsvaPar <- gsvaParam(exprData = Healthy_NAT_Tumor.GSVA.Prot, geneSets = gs)

gsva.es <- gsva(gsvaPar, verbose = FALSE)

# Load previously computed GSVA results
load(file = "D:/Proteomics/Normal/NormalPrj/RData/gsva.es.TASA.8mode.20240308.RData")
gsva.es = gsva.es[c("TASA", "SU", "SD", "UU", "US", "UD", "DU", "DS", "DD"), ]

# Boxplot - ssGSEA scores
library("ggsci")
i = 9
df <- data.frame(Exp = gsva.es[i, ], Class = factor(c(
  rep("Healthy", length = 20),
  rep("NAT", length = 124),
  rep("Tumor", length = 124)
), levels = c("Healthy", "NAT", "Tumor")))

p = ggplot(df, aes(x = Class, y = Exp))
p + geom_boxplot(aes(fill = Class), show.legend = FALSE) +
  scale_fill_manual(values = pal_npg("nrc", alpha = 1)(9)[c(3, 4, 1)]) +
  labs(title = rownames(gsva.es)[i],
       x = NULL,
       y = "Score") +
  theme_classic()

# Facet grid plot
df <- data.frame()
for (i in 1:9) {
  df.i <- data.frame(
    Exp = gsva.es[i, ],
    Class = factor(c(
      rep("Healthy", length = 20),
      rep("NAT", length = 124),
      rep("Tumor", length = 124)
    ), levels = c("Tumor", "NAT", "Healthy")),
    Mode = factor(rep(rownames(gsva.es)[i], length = ncol(gsva.es)))
  )
  df = rbind(df, df.i)
}

df$Mode = factor(df$Mode,
                 levels = c("TASA", "SU", "SD", "UU", "US", "UD", "DU", "DS", "DD"))

p = ggplot(df, aes(x = Class, y = Exp)) +
  geom_boxplot(aes(fill = Class), show.legend = TRUE) +
  coord_flip() +
  scale_fill_manual(values = pal_npg("nrc", alpha = 1)(9)[c(1, 4, 3)]) +
  labs(x = NULL, y = "Score") +
  theme_bw() +
  theme(panel.grid.major.y = element_blank(), legend.position = "top")
p + facet_grid(rows = vars(Mode))

# Correlation analysis using corrplot
library("corrplot")
library("RColorBrewer")
display.brewer.all()  # Display all color palettes
display.brewer.pal(11, "Set3")  # Check 11 colors from the Set3 palette
brewer.pal(11, "Set3")  # View hex codes of these colors

col1 = colorRampPalette(colors = c("red", "white", "darkgreen"),
                        space = "Lab")
col2 = colorRampPalette(
  c(
    '#7F0000',
    'red',
    '#FF7F00',
    'yellow',
    'white',
    'cyan',
    '#007FFF',
    'blue',
    '#00007F'
  )
)

# Correlation matrix for Healthy, NAT, and Tumor samples
M = cor(
  x = t(Healthy_NAT_Tumor.scores.30[1:30, ]),
  y = t(gsva.es),
  method = "spearman"
)

M.sort = M[order(M[, "TASA"], decreasing = FALSE), ]
corrplot(t(M.sort), col = rev(COL2('RdBu', 200)))

# Healthy samples correlation
M.Healthy = cor(
  x = t(Healthy_NAT_Tumor.scores.30[1:30, 1:20]),
  y = t(gsva.es[, 1:20]),
  method = "spearman"
)
M.Healthy.sort = M.Healthy[order(M.Healthy[, "TASA"], decreasing = TRUE), ]
corrplot(t(M.Healthy.sort), col = rev(COL2('RdBu', 200)))

# NAT samples correlation
M.NAT = cor(
  x = t(Healthy_NAT_Tumor.scores.30[1:30, 21:144]),
  y = t(gsva.es[, 21:144]),
  method = "spearman"
)
M.NAT.sort = M.NAT[order(M.NAT[, "TASA"], decreasing = TRUE), ]
corrplot(M.NAT.sort, col = rev(COL2('RdBu', 200)))

# Tumor samples correlation
M.Tumor = cor(
  x = t(Healthy_NAT_Tumor.scores.30[1:30, 145:268]),
  y = t(gsva.es[, 145:268]),
  method = "spearman"
)
M.Tumor.sort = M.Tumor[order(M.Tumor[, "TASA"], decreasing = TRUE), ]
corrplot(M.Tumor.sort, col = rev(COL2('RdBu', 200)))

## Each GS vs cell type ---------
gs.cur = "DS"  # TASA SD SU UU DD DU DS UD US

# Correlation matrix for selected gene set (gs.cur) across Healthy, NAT, and Tumor
M.gs = cbind(M.Healthy[, gs.cur], M.NAT[, gs.cur])
M.gs = cbind(M.gs, M.Tumor[, gs.cur])
colnames(M.gs) = c("Healthy", "NAT", "Tumor")

# Sorting the correlation matrix
M.gs.sort = M.gs[order(M.gs[, "NAT"], decreasing = FALSE), ]
# M.Tumor.sort = M.Tumor.sort[order(M.Tumor.sort[,"Adipocytes"], decreasing = TRUE),]

# Correlation plot for the selected gene set
corrplot(t(M.gs.sort), col = rev(COL2('RdBu', 200)), title = gs.cur)

##  TASA vs Hallmark gene sets ---------
if (!require("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

BiocManager::install("msigdb")

library("msigdb")

# Load human hallmark gene sets
h.human <- msigdbr(species = "Homo sapiens", category = "H")

# Get unique gene set names
h.names <- unique(h.human$gs_name)

# Prepare gene sets
h.sets <- vector("list", length = length(h.names))
names(h.sets) <- h.names

# Create list of genes for each gene set
for (i in names(h.sets)) {
  h.sets[[i]] <- pull(h.human[h.human$gs_name == i, "gene_symbol"])
}

# Load Hallmark GMT file
library("GSEABase")
h.sets = getGmt("D:/Proteomics/ssGSEA/h.all.v2023.2.Hs.symbols.gmt")

# Get gene IDs for the gene sets
names(h.sets)
h.list = geneIds(h.sets)

# Load previously saved expression data
load(file = "D:/Proteomics/Normal/NormalPrj/RData/Healthy_NAT_Tumor.GSVA.GeneSymbol.20231027.RData")

# Perform GSVA on Hallmark gene sets
gsvaPar <- gsvaParam(exprData = Healthy_NAT_Tumor.GSVA.GeneSymbol, geneSets = h.list)

h.es <- gsva(gsvaPar, verbose = FALSE)

# Load previously computed GSVA results
load(file = "D:/Proteomics/Normal/NormalPrj/RData/h.es.20240318.RData")

library("WGCNA")

# Calculate correlation between GSVA results and TASA gene sets
MP = corAndPvalue(x = t(h.es),
                  y = t(gsva.es),
                  method = "spearman")
M = MP$cor
P = MP$p

# Sort correlation matrix by TASA values
M.sort = M[order(M[, "TASA"], decreasing = FALSE), ]
P.sort = P[rownames(M.sort), ]

# Rename rows for easier interpretation
rownames(M.sort) = sapply(rownames(M.sort), function(x)
  strsplit(x, split = "HALLMARK_")[[1]][2])
rownames(M.sort) = sapply(
  X = rownames(M.sort),
  FUN = function(x)
    tolower(gsub("_", " ", x))
)
rownames(P.sort) = rownames(M.sort)

# Correlation plot for sorted matrix
corrplot(t(M.sort), col = rev(COL2('RdBu', 200)))

# Identify rows with the highest correlation values
rowMax = rep(0, length = nrow(M.sort))
names(rowMax) = rownames(M.sort)
for (i in 1:nrow(M.sort)) {
  rowMax[i] = max(abs(M.sort[i, ]))
}

# Select rows with high correlation values (greater than 0.5)
rowMax.sel = rowMax[which(rowMax > 0.5)]

# Correlation plot for highly correlated rows
corrplot(t(M.sort[names(rowMax.sel), ]), col = rev(COL2('RdBu', 200)))

# Correlation plot with significance indicators
corrplot(
  M.sort,
  col = rev(COL2('RdBu', 200)),
  method = "pie",
  tl.cex = 0.8,
  tl.col = "black",
  p.mat = P.sort,
  sig.level = 0.01,
  pch = "x",
  pch.col = "darkgrey",
  pch.cex = 0.8
)

# Healthy sample correlation
M.Healthy = cor(x = t(h.es[, 1:20]),
                y = t(gsva.es[, 1:20]),
                method = "spearman")

M.Healthy.sort = M.Healthy[order(M.Healthy[, "TASA"], decreasing = TRUE), ]

# Correlation plot for Healthy samples
corrplot(M.Healthy.sort, col = rev(COL2('RdBu', 200)))

# NAT sample correlation
M.NAT = cor(x = t(h.es[, 21:144]),
            y = t(gsva.es[, 21:144]),
            method = "spearman")

M.NAT.sort = M.NAT[order(M.NAT[, "TASA"], decreasing = TRUE), ]

# Correlation plot for NAT samples
corrplot(M.NAT.sort, col = rev(COL2('RdBu', 200)))

# Tumor sample correlation
M.Tumor = cor(x = t(h.es[, 145:268]),
              y = t(gsva.es[, 145:268]),
              method = "spearman")

M.Tumor.sort = M.Tumor[order(M.Tumor[, "TASA"], decreasing = TRUE), ]

# Correlation plot for Tumor samples
corrplot(M.Tumor.sort, col = rev(COL2('RdBu', 200)))

## Each GS vs cell type ---------
gs.cur = "US"  # TASA SD SU UU DD DU DS UD US

# Correlation matrix for the selected gene set (gs.cur) across Healthy, NAT, and Tumor
M.gs = cbind(M.Healthy[, gs.cur], M.NAT[, gs.cur])
M.gs = cbind(M.gs, M.Tumor[, gs.cur])
colnames(M.gs) = c("Healthy", "NAT", "Tumor")

# Sorting the correlation matrix by NAT values in descending order
M.gs.sort = M.gs[order(M.gs[, "NAT"], decreasing = TRUE), ]
# M.Tumor.sort = M.Tumor.sort[order(M.Tumor.sort[,"Adipocytes"], decreasing = TRUE),]

# Correlation plot for the selected gene set
corrplot(M.gs.sort, col = rev(COL2('RdBu', 200)), title = gs.cur)

# Alternative correlation plot using a pie chart
corrplot(
  t(M.gs.sort),
  method = "pie",
  col = rev(COL2('RdBu', 200)),
  tl.pos = "n",
  # No text labels
  title = gs.cur
)

# ***** Cellular composition analysis in NAT subtypes *****--------------
load(file = paste0("D:/Proteomics", "/RData/ESCC_TMT_nolog2_noNorm.RData"))
ESCC_TMT = ESCC_TMT[, c(-43, -44)]  # Remove unwanted columns

load(file = "D:/Proteomics/Normal/Data/ESCC_Normal_High_noLog2_noNorm.RData")
ESCC_Normal_High_noLog2_noNorm.mat
commonProts.raw <- intersect(rownames(ESCC_Normal_High_noLog2_noNorm.mat),
                             rownames(ESCC_TMT))

# Extract common proteins
Healthy.raw = ESCC_Normal_High_noLog2_noNorm.mat[commonProts.raw, ]
NAT_Tumor.raw = ESCC_TMT[commonProts.raw, ]

# Log-transform the data
Healthy.raw = log2(Healthy.raw)
NAT_Tumor.raw = log2(NAT_Tumor.raw)

# Create batch variable
Batch <- rep("1", length = 250)
Batch[11:20] <- "2"
Batch[21:30] <- "3"
Batch[31:40] <- "4"
Batch[41:50] <- "5"
Batch[51:60] <- "6"
Batch[61:70] <- "7"
Batch[71:80] <- "8"
Batch[81:90] <- "9"
Batch[91:100] <- "10"
Batch[101:110] <- "11"
Batch[111:120] <- "12"
Batch[121:130] <- "13"
Batch[131:140] <- "14"
Batch[141:150] <- "15"
Batch[151:160] <- "16"
Batch[161:170] <- "17"
Batch[171:180] <- "18"
Batch[181:190] <- "19"
Batch[191:200] <- "20"
Batch[201:210] <- "21"
Batch[211:220] <- "22"
Batch[221:230] <- "23"
Batch[231:240] <- "24"
Batch[241:250] <- "25"

# Remove unwanted columns and create batch IDs
Batch <- Batch[c(-43, -44)]
batch_id <- paste0("B", Batch)

# Add healthy group identifiers to batch_id
Healthy1 = rep("Healthy1", length = 10)
Healthy2 = rep("Healthy2", length = 10)
batch_id <- c(Healthy1, Healthy2, batch_id)

# Ensure that batch_id is a factor and the order matches the columns of dat_ratio
batch_id <- factor(batch_id)
names(batch_id) = c(colnames(Healthy.raw), colnames(NAT_Tumor.raw))

# Load data
load(file = "D:/Proteomics/Normal/NormalPrj/RData/Healthy_NAT_Tumor.xCell.30.20240301.RData")
Healthy.scores = Healthy_NAT_Tumor.scores.30[, 1:20]
NAT.scores = Healthy_NAT_Tumor.scores.30[, 21:144]
Tumor.scores = Healthy_NAT_Tumor.scores.30[, 145:268]

# Load consensus results for NAT
load(file = "D:/Proteomics/RData/consensus.Results.NAT_20240321.RData")
NAT.PS <- results.NAT[[2]]$consensusClass
# names(NAT.PS) <- sapply(X = names(NAT.PS), FUN = function(x) strsplit(x, "_")[[1]][1])

# Assign NAT1 and NAT2 subgroups
NAT1 = names(NAT.PS)[which(NAT.PS == 1)]
NAT2 = names(NAT.PS)[which(NAT.PS == 2)]

# Load consensus results for Tumor
load(file = "D:/Proteomics/RData/consensus.Results.Tumor_20240321.RData")
Tumor.PS <- results.Tumor[[2]]$consensusClass
# names(Tumor.PS) <- sapply(X = names(Tumor.PS), FUN = function(x) strsplit(x, "_")[[1]][1])

# Assign Tumor1 and Tumor2 subgroups
Tumor1 = names(Tumor.PS)[which(Tumor.PS == 1)]
Tumor2 = names(Tumor.PS)[which(Tumor.PS == 2)]

Healthy.names = colnames(Healthy.scores)

library("pheatmap")

# Prepare data for heatmap
d = Healthy_NAT_Tumor.scores.30[1:30, ]
d = t(scale(t(d)))

# Create color breaks for the heatmap
bk <- c(seq(min(d), -0.01, by = 0.01), seq(0, max(d), by = 0.01))
mycolor <- c(
  colorRampPalette(colors = "blue")(length(which(bk < -2))),
  colorRampPalette(colors = c("blue", "white"))(length(which(bk >= -2 &
                                                               bk < 0))),
  colorRampPalette(colors = c("white", "red"))(length(which(bk >= 0 &
                                                              bk < 2))),
  colorRampPalette(colors = c("red"))(length(which(bk >= 2)))
)

# Create column annotations for heatmap
annotation_col = data.frame(Type = factor(c(
  rep("Healthy", length = 20),
  rep("NAT", length = 124),
  rep("Tumor", length = 124)
), levels = c("Healthy", "NAT", "Tumor")))

rownames(annotation_col) = colnames(d)

ann_colors = list(Type = c(
  Healthy = "#00A087FF",
  NAT = "#3C5488FF",
  Tumor = "#E64B35FF"
))

# Generate heatmap
ph <- pheatmap(
  d,
  annotation_col = annotation_col,
  annotation_row = NA,
  annotation_colors = ann_colors,
  scale = 'none',
  show_rownames = TRUE,
  show_colnames = FALSE,
  color = mycolor,
  cluster_rows = TRUE,
  cluster_cols = FALSE,
  main = NA,
  fontsize = 8,
  fontsize_row = 6,
  fontsize_col = 2
)

# Display in 5 categories
annotation_col <- data.frame(Type = factor(
  c(
    rep("Healthy", length(Healthy.names)),
    rep("NAT1", length(NAT1)),
    rep("NAT2", length(NAT2)),
    rep("Tumor1", length(Tumor1)),
    rep("Tumor2", length(Tumor2))
  ),
  levels = c("Healthy", "NAT1", "NAT2", "Tumor1", "Tumor2")
))

rownames(annotation_col) <- c(Healthy.names, NAT1, NAT2, Tumor1, Tumor2)

annotation_col <- annotation_col[colnames(d), , drop = FALSE]

all(colnames(d) == rownames(annotation_col))

# Define annotation colors
ann_colors <- list(
  Type = c(
    Healthy = "#00A087FF",
    NAT1    = "#3C5488FF",
    NAT2    = "#8491B4FF",
    Tumor1  = "#F39B7FFF",
    Tumor2  = "#E64B35FF"
  )
)

# Generate heatmap with subgroups
ph <- pheatmap(
  d,
  annotation_col = annotation_col,
  annotation_row = NA,
  annotation_colors = ann_colors,
  scale = "none",
  show_rownames = TRUE,
  show_colnames = FALSE,
  color = mycolor,
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  main = NA,
  fontsize = 8,
  fontsize_row = 6,
  fontsize_col = 2
)

## 1 NAT1 vs NAT2 Immune cell differential analysis --------
d_nat1 <- d[, NAT1, drop = FALSE]
d_nat2 <- d[, NAT2, drop = FALSE]

# Perform differential analysis between NAT1 and NAT2
res_nat1_vs_nat2 <- data.frame(
  CellType = rownames(d),
  Mean_NAT1 = apply(d_nat1, 1, mean, na.rm = TRUE),
  Mean_NAT2 = apply(d_nat2, 1, mean, na.rm = TRUE),
  Diff_NAT1_minus_NAT2 =
    apply(d_nat1, 1, mean, na.rm = TRUE) -
    apply(d_nat2, 1, mean, na.rm = TRUE),
  p.value = apply(d, 1, function(x) {
    wilcox.test(x[NAT1], x[NAT2], exact = FALSE)$p.value
  })
)

# Adjust p-values for multiple comparisons using FDR
res_nat1_vs_nat2$FDR <- p.adjust(res_nat1_vs_nat2$p.value, method = "BH")

# Sort the results by FDR and p-value
res_nat1_vs_nat2 <- res_nat1_vs_nat2[order(res_nat1_vs_nat2$FDR, res_nat1_vs_nat2$p.value), ]

# View the top 10 results
head(res_nat1_vs_nat2, 10)

# Volcano plot
df_volcano <- res_nat1_vs_nat2
df_volcano$negLog10FDR <- -log10(df_volcano$FDR)

library(ggplot2)

# Create the volcano plot
p_volcano <- ggplot(df_volcano, aes(x = -Diff_NAT1_minus_NAT2, y = negLog10FDR)) +
  geom_point(aes(color = FDR < 0.1), size = 2) +
  scale_color_manual(values = c("TRUE" = "#E64B35FF", "FALSE" = "grey70")) +
  geom_hline(
    yintercept = -log10(0.1),
    linetype = "dashed",
    linewidth = 0.4
  ) +
  geom_vline(xintercept = 0,
             linetype = "dashed",
             linewidth = 0.4) +
  labs(x = "Mean difference (NAT2 − NAT1)", y = expression(-log[10] ~ "(FDR)")) +
  theme_classic(base_size = 12) +
  theme(legend.position = "none")

p_volcano

# Alternative volcano plot with additional thresholds
ggplot(df_volcano, aes(Diff_NAT1_minus_NAT2, negLog10FDR)) +
  geom_point(aes(color = FDR < 0.1), size = 2) +
  scale_color_manual(values = c("TRUE" = "#E64B35FF", "FALSE" = "grey70")) +
  geom_hline(
    yintercept = -log10(0.05),
    linetype = "dashed",
    linewidth = 0.4
  ) +
  geom_hline(
    yintercept = -log10(0.1),
    linetype = "dotted",
    linewidth = 0.4
  ) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  labs(x = "Mean difference (NAT1 − NAT2)", y = expression(-log[10] ~ "(FDR)")) +
  theme_classic()

# Identify significant cell types based on p-value threshold
sig_celltypes <- res_nat1_vs_nat2$CellType[res_nat1_vs_nat2$p.value < 0.05]
length(sig_celltypes)
sig_celltypes

# Create a heatmap for the top 3 significant cell types
ph <- pheatmap(
  d[sig_celltypes[1:3], ],
  annotation_col = annotation_col,
  annotation_row = NA,
  annotation_colors = ann_colors,
  scale = "none",
  show_rownames = TRUE,
  show_colnames = FALSE,
  color = mycolor,
  cluster_rows = FALSE,
  cluster_cols = TRUE,
  clustering_distance_cols = as.dist(1 - cor(d, method = "spearman")),
  main = NA,
  fontsize = 8,
  fontsize_row = 6,
  fontsize_col = 2
)

## 2 Adipocytes boxplot ----------
library(ggplot2)

# Define the cell type for the boxplot
cell_type = "Adipocytes" #"CD4+ T-cells"  #

# Prepare data for Adipocytes boxplot
df_adipo <- data.frame(Sample = colnames(d),
                       Score = as.numeric(d[cell_type, ]),
                       Group = NA)

# Assign group labels based on sample names
df_adipo$Group[df_adipo$Sample %in% Healthy.names] <- "Healthy"
df_adipo$Group[df_adipo$Sample %in% NAT1] <- "NAT1"
df_adipo$Group[df_adipo$Sample %in% NAT2] <- "NAT2"
df_adipo$Group[df_adipo$Sample %in% Tumor1] <- "Tumor1"
df_adipo$Group[df_adipo$Sample %in% Tumor2] <- "Tumor2"

# Convert the Group column to a factor
df_adipo$Group <- factor(df_adipo$Group,
                         levels = c("Healthy", "NAT1", "NAT2", "Tumor1", "Tumor2"))

# Create the boxplot for Adipocytes
p <- ggplot(df_adipo, aes(x = Group, y = Score, fill = Group)) +
  geom_boxplot(outlier.shape = NA,
               width = 0.6,
               linewidth = 0.4) +
  geom_jitter(width = 0.15,
              size = 1,
              alpha = 0.6) +
  scale_fill_manual(
    values = c(
      Healthy = "#00A087FF",
      NAT1    = "#3C5488FF",
      NAT2    = "#8491B4FF",
      Tumor1  = "#F39B7FFF",
      Tumor2  = "#E64B35FF"
    )
  ) +
  labs(x = NULL, y = "xCell enrichment score", title = cell_type) +
  theme_classic(base_size = 12) +
  theme(legend.position = "none",
        axis.text.x = element_text(angle = 30, hjust = 1))

p

## 3 Calculate significance -----
library(dplyr)

# Function to calculate pairwise comparisons for cell types
calc_pairwise <- function(celltype, d, groups, alt = "none") {
  df <- data.frame(Sample = colnames(d),
                   Score = as.numeric(d[celltype, ]),
                   Group = NA)
  
  for (g in names(groups)) {
    df$Group[df$Sample %in% groups[[g]]] <- g
  }
  
  df$Group <- factor(df$Group, levels = names(groups))
  
  comparisons <- list(c("Healthy", "NAT1"),
                      c("NAT1", "NAT2"),
                      c("NAT2", "Tumor1"),
                      c("Tumor1", "Tumor2"))
  
  res <- lapply(comparisons, function(comp) {
    g1 <- comp[1]
    g2 <- comp[2]
    
    x <- df$Score[df$Group == g1]
    y <- df$Score[df$Group == g2]
    
    data.frame(
      CellType = celltype,
      Comparison = paste(g1, "vs", g2),
      Mean_g1 = mean(x, na.rm = TRUE),
      Mean_g2 = mean(y, na.rm = TRUE),
      Diff_g1_minus_g2 = mean(x, na.rm = TRUE) - mean(y, na.rm = TRUE),
      p.value = wilcox.test(x, y, exact = FALSE, alternative = alt)$p.value
    )
  }) |> bind_rows()
  
  res
}

# Define cell type groups
groups <- list(
  Healthy = Healthy.names,
  NAT1 = NAT1,
  NAT2 = NAT2,
  Tumor1 = Tumor1,
  Tumor2 = Tumor2
)

# Calculate pairwise comparisons for Adipocytes and CD4+ T-cells
res_adipo <- calc_pairwise("Adipocytes", d, groups, alt = "greater")
res_cd4   <- calc_pairwise("CD4+ T-cells", d, groups, alt = "less")

# Combine the results for both cell types
res_pairwise <- bind_rows(res_adipo, res_cd4)
res_pairwise$FDR <- p.adjust(res_pairwise$p.value, method = "BH")

# ************ UD/US f1 vs f2 Scatter plot *************** --------
library("ggplot2")

# Load differential expression analysis results
load(file = "D:/Proteomics/Normal/NormalPrj/RData/Diff.H_NAT_T.noRUV2.High.20230925.RData")
load(file = "D:/Proteomics/Normal/NormalPrj/RData/gs.TASA.8mode.20240308.RData")
NonTumor_Healthy[TASA.Prot, ]
Tumor_NAT[TASA.Prot, ]

# Load additional data
load(file = "D:/Proteomics/RData/diffAnalysis_all_High0713.RData")

# Load TASA protein data
load(file = "D:/Proteomics/Normal/NormalPrj/RData/TASA.Prot.20240522.RData")

# UD (Downregulated in NonTumor, Upregulated in NAT)
cur.Prots = gs$UD

# Prepare the data for plotting
da = data.frame(
  Prot = Protein_Gene[cur.Prots, "Gene"],
  fc1 = log2(NonTumor_Healthy[cur.Prots, "f"]),
  p1 = -log(NonTumor_Healthy[cur.Prots, "p.adj"]),
  fc2 = log2(1 / Tumor_NAT[cur.Prots, "f"]),
  p2 = -log(Tumor_NAT[cur.Prots, "p.adj"])
)

# Assign significance based on p-value
p1.sig = rep("p.adj < 0.01", length = nrow(da))
p1.sig[which(da$p1 < -log(0.01))] = "NS"
p2.sig = rep("p.adj < 0.01", length = nrow(da))
p2.sig[which(da$p2 < -log(0.01))] = "NS"

# Add significance and TASA column to the data
da = data.frame(
  da,
  p1.sig = factor(p1.sig, levels = c("p.adj < 0.01", "NS")),
  p2.sig = factor(p2.sig, levels = c("p.adj < 0.01", "NS")),
  isTASA = rep("No", length = nrow(da))
)

# Mark TASA proteins
da[intersect(TASA.Prot, rownames(da)), "isTASA"] = "Yes"

# Scatter plot for UD comparison
p = ggplot(da, aes(fc1, fc2)) +
  geom_point(aes(size = isTASA, colour = isTASA), shape = 16) +
  scale_color_manual(values = c("red", "#FF7F00")) +
  scale_size_manual(values = c(1.5, 3)) +
  geom_hline(yintercept = 1,
             linetype = 4,
             color = "grey") +
  geom_vline(xintercept = 1,
             linetype = 4,
             color = "grey") +
  xlim(c(0, 4)) +
  ylim(c(0, 3)) +
  labs(x = expression(-Log[2]("FC1(NAT/Healthy)")),
       y = expression(-Log[2]("FC2(NAT/Tumor)")),
       title = NULL) +
  theme_bw()

p

# Sort and save UD data
da.UD = da[order(da$fc1, decreasing = TRUE), ]
# write.csv(da.UD, file = "D:/Proteomics/Normal/NormalPrj/ResData/da.UD.20240318.csv")

# US (Upregulated in NonTumor, NS in NAT)
cur.Prots = gs$US

# Prepare the data for plotting
da = data.frame(
  Prot = Protein_Gene[cur.Prots, "Gene"],
  fc1 = log2(NonTumor_Healthy[cur.Prots, "f"]),
  p1 = -log(NonTumor_Healthy[cur.Prots, "p.adj"]),
  fc2 = log2(1 / Tumor_NAT[cur.Prots, "f"]),
  p2 = -log(Tumor_NAT[cur.Prots, "p.adj"])
)

# Assign significance based on p-value
p1.sig = rep("p.adj < 0.01", length = nrow(da))
p1.sig[which(da$p1 < -log(0.01))] = "NS"
p2.sig = rep("p.adj < 0.01", length = nrow(da))
p2.sig[which(da$p2 < -log(0.01))] = "NS"

# Add significance to the data
da = data.frame(da,
                p1.sig = factor(p1.sig, levels = c("p.adj < 0.01", "NS")),
                p2.sig = factor(p2.sig, levels = c("p.adj < 0.01", "NS")))

# Scatter plot for US comparison
p = ggplot(da, aes(fc1, fc2)) +
  geom_point(aes(color = p1), shape = 16) +
  scale_color_gradient(low = "#F1D5D0", high = "red") +
  geom_hline(yintercept = 0,
             linetype = 4,
             color = "grey") +
  geom_vline(xintercept = 1,
             linetype = 4,
             color = "grey") +
  labs(
    color = expression(-Log[10]("p1")),
    x = expression(-Log[2]("FC1(NAT/Healthy)")),
    y = expression(-Log[2]("FC2(NAT/Tumor)")),
    title = "US"
  ) +
  theme_bw()

p

# Sort and save US data
da.US = da[order(da$fc1, decreasing = TRUE), ]

##  UD+sd+T_N ------
# Load the uncorrected Healthy sample expression data, Y.new
# load(file = "D:/Proteomics/Normal/NormalPrj/RData/Healthy_NAT_Tumor.noCorrected.Log2.center.20230914.RData")
load(file = "D:/Proteomics/Normal/NormalPrj/RData/Healthy_NAT_Tumor.noCorrected.High.Log2.center.GeneSymbol.20240319.RData")
Y.new = Healthy_NAT_Tumor.Log2.center

# Calculate standard deviations for Healthy, NAT, and Tumor samples
sd.Healthy = apply(Healthy_NAT_Tumor.Log2.center[, 1:20], 1, sd, na.rm = TRUE)
sd.NAT = apply(Healthy_NAT_Tumor.Log2.center[, 21:144], 1, sd, na.rm = TRUE)
sd.Tumor = apply(Healthy_NAT_Tumor.Log2.center[, 145:268], 1, sd, na.rm = TRUE)

# Select the UD proteins
cur.Prots = gs$UD

# Prepare the data frame for plotting
da = data.frame(
  Prot = Protein_Gene[cur.Prots, "Gene"],
  fc1 = log2(NonTumor_Healthy[cur.Prots, "f"]),
  p1 = -log(NonTumor_Healthy[cur.Prots, "p.adj"]),
  fc2 = log2(1 / Tumor_NAT[cur.Prots, "f"]),
  p2 = -log(Tumor_NAT[cur.Prots, "p.adj"]),
  sd1 = sd.Healthy[cur.Prots],
  sd2 = sd.NAT[cur.Prots]
)

# Assign significance based on p-value
p1.sig = rep("p.adj < 0.01", length = nrow(da))
p1.sig[which(da$p1 < -log(0.01))] = "NS"
p2.sig = rep("p.adj < 0.01", length = nrow(da))
p2.sig[which(da$p2 < -log(0.01))] = "NS"

# Add significance and TASA column to the data
da = data.frame(
  da,
  p1.sig = factor(p1.sig, levels = c("p.adj < 0.01", "NS")),
  p2.sig = factor(p2.sig, levels = c("p.adj < 0.01", "NS")),
  isTASA = rep("No", length = nrow(da))
)

# Mark TASA proteins
da[intersect(TASA.Prot, rownames(da)), "isTASA"] = "Yes"

# Scatter plot for UD comparison
p = ggplot(da, aes(fc1, fc2)) +
  geom_point(aes(size = sd1, colour = sd2), shape = 16) +
  scale_color_gradient(low = "red", high = "#F1D5D0") +
  scale_size_area() +
  geom_hline(yintercept = 1,
             linetype = 4,
             color = "grey") +
  geom_vline(xintercept = 1,
             linetype = 4,
             color = "grey") +
  xlim(c(0, 4)) +
  ylim(c(0, 3)) +
  labs(x = expression(-Log[2]("FC1(NAT/Healthy)")),
       y = expression(-Log[2]("FC2(NAT/Tumor)")),
       title = NULL) +
  theme_bw()

p

# Sort and save UD data
da.UD = da[order(da$fc1, decreasing = TRUE), ]
da.UD = data.frame(da.UD, T_N[rownames(da.UD), ])
write.csv(da.UD, file = "D:/Proteomics/Normal/NormalPrj/ResData/da.UD.T_N.20240329.csv")

# Filter data based on survival significance
da.UD.survSig = da.UD[which(
  da.UD$cox.P < 0.05 & da.UD$cox.P.N < 0.05 &
    da.UD$cox.P.DFS < 0.05 &
    da.UD$cox.P.DFS.N < 0.05
), ]
write.csv(da.UD.survSig, file = "D:/Proteomics/Normal/NormalPrj/ResData/da.UD.survSig.20240329.csv")

# Separate data for Tumor and NAT survival analysis
da.UD.Tumor.OS = da.UD[which(da.UD$cox.P < 0.05), ]
da.UD.NAT.OS = da.UD[which(da.UD$cox.P.N < 0.05), ]
da.UD.Tumor.DFS = da.UD[which(da.UD$cox.P.DFS < 0.05), ]
da.UD.NAT.DFS = da.UD[which(da.UD$cox.P.DFS.N < 0.05), ]

# Save survival analysis results
# save(da.UD.Tumor.OS, da.UD.NAT.OS, da.UD.Tumor.DFS, da.UD.NAT.DFS,
#      file = "D:/Proteomics/Normal/NormalPrj/RData/UD.survival.20240523.RData")

### f1+coxp.N+sd1+sd2 ----------
# Plot for all data
p = ggplot(da.UD, aes(fc1, -log10(cox.P.N))) +
  geom_point(aes(size = sd1, colour = sd2), shape = 16) +
  scale_color_gradient(low = "#053061", high = "#92C5DE") +
  scale_size_area() +
  geom_hline(
    yintercept = -log10(0.05),
    linetype = 4,
    color = "grey"
  ) +
  geom_vline(xintercept = log2(1.5),
             linetype = 4,
             color = "grey") +
  labs(x = expression(-Log[2]("FC1(NAT/Healthy)")),
       y = expression(-Log[10]("cox.p.N")),
       title = "UD") +
  theme_bw()

p

# Plot for fc1 and fc2
p = ggplot(da.UD, aes(fc1, fc2)) +
  geom_point(aes(size = sd1, colour = sd2), shape = 16) +
  scale_color_gradient(low = "#053061", high = "#92C5DE") +
  scale_size_area() +
  geom_hline(yintercept = log2(1.5),
             linetype = 4,
             color = "grey") +
  geom_vline(xintercept = log2(1.5),
             linetype = 4,
             color = "grey") +
  labs(x = expression(Log[2]("FC1(NAT/Healthy)")),
       y = expression(Log[2]("FC2(NAT/Tumor)")),
       title = "UD: fc1-fc2") +
  theme_bw()

p

# Plot for coxp.OS and coxp.DFS
p = ggplot(da.UD[which((da.UD$fc1 > log2(1.5)) &
                         (da.UD$fc2 > log2(1.5))), ], aes(-log10(cox.P), -log10(cox.P.DFS))) +
  geom_point(aes(size = sd1, colour = sd2), shape = 16) +
  scale_color_gradient(low = "#053061", high = "#92C5DE") +
  scale_size_area() +
  geom_hline(
    yintercept = -log10(0.05),
    linetype = 4,
    color = "grey"
  ) +
  geom_vline(
    xintercept = -log10(0.05),
    linetype = 4,
    color = "grey"
  ) +
  labs(x = expression(-Log[10]("CoxP-OS")),
       y = expression(-Log[10]("CoxP-DFS")),
       title = "UD: coxP.OS-coxP.DFS") +
  theme_bw()

p

# Plot for coxp.N.OS and coxp.N.DFS
p = ggplot(da.UD[which((da.UD$fc1 > log2(1.5)) &
                         (da.UD$fc2 > log2(1.5))) &
                   (da.UD$cox.P < 0.05) &
                   (da.UD$cox.P.DFS < 0.05), ], aes(-log10(cox.P.N), -log10(cox.P.DFS.N))) +
  geom_point(aes(size = sd1, colour = sd2), shape = 16) +
  scale_color_gradient(low = "#053061", high = "#92C5DE") +
  scale_size_area() +
  geom_hline(
    yintercept = -log10(0.05),
    linetype = 4,
    color = "grey"
  ) +
  geom_vline(
    xintercept = -log10(0.05),
    linetype = 4,
    color = "grey"
  ) +
  labs(x = expression(-Log[10]("CoxP.N-OS")),
       y = expression(-Log[10]("CoxP.N-DFS")),
       title = "UD: coxP.N.OS-coxP.N.DFS") +
  theme_bw()

p

# Extract features with significant survival and differential expression
feats.UD = da.UD$Prot[which((da.UD$fc1 > log2(1.5)) &
                              (da.UD$fc2 > log2(1.5)) &
                              (da.UD$cox.P < 0.05) &
                              (da.UD$cox.P.DFS < 0.05) &
                              (da.UD$cox.P.N < 0.05) &
                              (da.UD$cox.P.DFS.N < 0.05)
)]
feats.UD.Prot = rownames(da.UD)[which((da.UD$fc1 > log2(1.5)) &
                                        (da.UD$fc2 > log2(1.5)) &
                                        (da.UD$cox.P < 0.05) &
                                        (da.UD$cox.P.DFS < 0.05) &
                                        (da.UD$cox.P.N < 0.05) &
                                        (da.UD$cox.P.DFS.N < 0.05)
)]

## US+sd+T_N ------
# Select the US proteins
cur.Prots = gs$US

# Prepare the data frame for plotting
da = data.frame(
  Prot = Protein_Gene[cur.Prots, "Gene"],
  fc1 = log2(NonTumor_Healthy[cur.Prots, "f"]),
  p1 = -log(NonTumor_Healthy[cur.Prots, "p.adj"]),
  fc2 = log2(1 / Tumor_NAT[cur.Prots, "f"]),
  p2 = -log(Tumor_NAT[cur.Prots, "p.adj"]),
  sd1 = sd.Healthy[cur.Prots],
  sd2 = sd.NAT[cur.Prots]
)

# Assign significance based on p-value
p1.sig = rep("p.adj < 0.01", length = nrow(da))
p1.sig[which(da$p1 < -log(0.01))] = "NS"
p2.sig = rep("p.adj < 0.01", length = nrow(da))
p2.sig[which(da$p2 < -log(0.01))] = "NS"

# Add significance to the data
da = data.frame(da,
                p1.sig = factor(p1.sig, levels = c("p.adj < 0.01", "NS")),
                p2.sig = factor(p2.sig, levels = c("p.adj < 0.01", "NS")))

# Scatter plot for US comparison
p = ggplot(da, aes(fc1, fc2)) +
  geom_point(aes(size = sd1, colour = sd2), shape = 16) +
  scale_color_gradient(low = "red", high = "#F1D5D0") +
  scale_size_area() +
  geom_hline(yintercept = 0,
             linetype = 4,
             color = "grey") +
  geom_vline(xintercept = 1,
             linetype = 4,
             color = "grey") +
  labs(x = expression(-Log[2]("FC1(NAT/Healthy)")),
       y = expression(-Log[2]("FC2(NAT/Tumor)")),
       title = "US") +
  theme_bw()

p

# Sort and save US data
da.US = da[order(da$fc1, decreasing = TRUE), ]
da.US = data.frame(da.US, T_N[rownames(da.US), ])
# write.csv(da.US, file = "D:/Proteomics/Normal/NormalPrj/ResData/da.US.T_N.20240329.csv")
# save(da.US, file = "D:/Proteomics/Normal/NormalPrj/RData/da.US.20251007.RData")

# Filter data based on survival significance
da.US.survSig = da.US[which(
  da.US$cox.P < 0.01 & da.US$cox.P.N < 0.01 &
    da.US$cox.P.DFS < 0.01 &
    da.US$cox.P.DFS.N < 0.01
), ]
da.US.survSig = da.US[which(
  da.US$cox.P < 0.05 & da.US$cox.P.N < 0.05 &
    # da.US$HR > 1 &
    # da.US$HR.N > 1&
    da.US$cox.P.DFS < 0.05 &
    da.US$cox.P.DFS.N < 0.05
), ]
# write.csv(da.US.survSig, file = "D:/Proteomics/Normal/NormalPrj/ResData/da.US.survSig.coxp0.01.20240329.csv")
# save(da.US.survSig, file = "D:/Proteomics/Normal/NormalPrj/RData/da.US.survSig.coxp0.01.20251007.RData")

# Separate data for Tumor and NAT survival analysis
da.US.Tumor.OS = da.US[which(da.US$cox.P < 0.05), ]
da.US.NAT.OS = da.US[which(da.US$cox.P.N < 0.05), ]
da.US.Tumor.DFS = da.US[which(da.US$cox.P.DFS < 0.05), ]
da.US.NAT.DFS = da.US[which(da.US$cox.P.DFS.N < 0.05), ]

# Clean up data by removing NA values
da.US.Tumor.OS = da.US.Tumor.OS[which(!is.na(da.US.Tumor.OS$GeneSymbol)), ]
da.US.Tumor.DFS = da.US.Tumor.DFS[which(!is.na(da.US.Tumor.DFS$GeneSymbol)), ]

# Save the survival analysis results
# save(da.US.Tumor.OS, da.US.NAT.OS, da.US.Tumor.DFS, da.US.NAT.DFS,
#      file = "D:/Proteomics/Normal/NormalPrj/RData/US.survival.20240523.RData")

### f1+coxp.N+sd1+sd2 ----------
# Load necessary data
load(file = "D:/Proteomics/Normal/NormalPrj/RData/da.US.20251007.RData")
load(file = "D:/Proteomics/Normal/NormalPrj/RData/US.survival.20240523.RData")

# Plot for all data
p = ggplot(da.US, aes(fc1, -log10(cox.P.N))) +
  geom_point(aes(size = sd1, colour = sd2), shape = 16) +
  scale_color_gradient(low = "#053061", high = "#92C5DE") +
  scale_size_area() +
  geom_hline(
    yintercept = -log10(0.01),
    linetype = 4,
    color = "grey"
  ) +
  geom_vline(xintercept = log2(1.5),
             linetype = 4,
             color = "grey") +
  labs(x = expression(-Log[2]("FC1(NAT/Healthy)")),
       y = expression(-Log[10]("cox.p.N")),
       title = "US") +
  theme_bw()

p

# Plot for significant data only
da.US.survSig = da.US[which(
  da.US$cox.P < 0.01 & da.US$cox.P.N < 0.01 &
    da.US$cox.P.DFS < 0.01 &
    da.US$cox.P.DFS.N < 0.01
), ]

p = ggplot(da.US.survSig, aes(fc1, -log10(cox.P.N))) +
  geom_point(aes(size = sd1, colour = sd2), shape = 16) +
  scale_color_gradient(low = "#053061", high = "#92C5DE") +
  scale_size_area() +
  xlim(c(0.4, 2.3)) +
  ylim(c(1.5, 5)) +
  labs(x = expression(-Log[2]("FC1(NAT/Healthy)")),
       y = expression(-Log[10]("cox.p.N")),
       title = "US") +
  theme_bw()

p

# Plot for fc1 and fc2
p = ggplot(da.US, aes(fc1, fc2)) +
  geom_point(aes(size = sd1, colour = sd2), shape = 16) +
  scale_color_gradient(low = "#053061", high = "#92C5DE") +
  scale_size_area() +
  geom_hline(yintercept = log2(1.5),
             linetype = 4,
             color = "grey") +
  geom_vline(xintercept = log2(1.5),
             linetype = 4,
             color = "grey") +
  labs(x = expression(Log[2]("FC1(NAT/Healthy)")),
       y = expression(Log[2]("FC2(Tumor/NAT)")),
       title = "US: fc1-fc2") +
  theme_bw()

p

# Plot for coxp.OS and coxp.DFS
p = ggplot(da.US[which((da.US$fc1 > log2(1.5)) &
                         (da.US$fc2 < log2(1.5))), ], aes(-log10(cox.P), -log10(cox.P.DFS))) +
  geom_point(shape = 16, color = "#053061") +
  geom_hline(
    yintercept = -log10(0.01),
    linetype = 4,
    color = "red"
  ) +
  geom_vline(
    xintercept = -log10(0.01),
    linetype = 4,
    color = "red"
  ) +
  labs(x = expression(-Log[10]("CoxP-OS")),
       y = expression(-Log[10]("CoxP-DFS")),
       title = NULL) +
  theme_bw()

p

# Plot for coxp.N.OS and coxp.N.DFS
p = ggplot(da.US[which((da.US$fc1 > log2(1.5)) &
                         (da.US$fc2 < log2(1.5)) &
                         (da.US$cox.P < 0.01) &
                         (da.US$cox.P.DFS < 0.01)), ], aes(-log10(cox.P.N), -log10(cox.P.DFS.N))) +
  geom_point(shape = 16, color = "#053061") +
  geom_hline(
    yintercept = -log10(0.01),
    linetype = 4,
    color = "red"
  ) +
  geom_vline(
    xintercept = -log10(0.01),
    linetype = 4,
    color = "red"
  ) +
  labs(x = expression(-Log[10]("CoxP.N-OS")),
       y = expression(-Log[10]("CoxP.N-DFS")),
       title = NULL) +
  theme_bw()

p

# Extract features with significant survival and differential expression
feats.US = da.US$Prot[which((da.US$fc1 > log2(1.5)) &
                              (da.US$fc2 < log2(1.5)) &
                              (da.US$cox.P < 0.01) &
                              (da.US$cox.P.DFS < 0.01) &
                              (da.US$cox.P.N < 0.01) &
                              (da.US$cox.P.DFS.N < 0.01)
)]
feats.US.Prot = rownames(da.US)[which((da.US$fc1 > log2(1.5)) &
                                        (da.US$fc2 < log2(1.5)) &
                                        (da.US$cox.P < 0.01) &
                                        (da.US$cox.P.DFS < 0.01) &
                                        (da.US$cox.P.N < 0.01) &
                                        (da.US$cox.P.DFS.N < 0.01)
)]

### Plotting the HR Forest Plot for 19 Proteins 20251010---------
da.US.OS.DFS.N.T = da.US[which((da.US$fc1 > log2(1.5)) &
                                 (da.US$fc2 < log2(1.5)) &
                                 (da.US$cox.P < 0.01) &
                                 (da.US$cox.P.DFS < 0.01) &
                                 (da.US$cox.P.N < 0.01) &
                                 (da.US$cox.P.DFS.N < 0.01)
), ]


# Load necessary packages
library(ggplot2)
library(dplyr)

# Set the Nature journal color scheme
nature_colors <- c("#1F77B4", "#FF7F0E", "#2CA02C", "#D62728")

# Manually create a data frame to avoid issues with name splitting
forest_data <- data.frame(
  GeneSymbol = da.US.OS.DFS.N.T$GeneSymbol,
  
  # First group: Tumor OS
  HR = da.US.OS.DFS.N.T$HR,
  lower = da.US.OS.DFS.N.T$lower,
  upper = da.US.OS.DFS.N.T$upper,
  AnalysisType = "OS",
  SampleType = "Tumor",
  
  stringsAsFactors = FALSE
)

# Add second group: NAT OS
forest_data <- rbind(
  forest_data,
  data.frame(
    GeneSymbol = da.US.OS.DFS.N.T$GeneSymbol,
    HR = da.US.OS.DFS.N.T$HR.N,
    lower = da.US.OS.DFS.N.T$lower.N,
    upper = da.US.OS.DFS.N.T$upper.N,
    AnalysisType = "OS",
    SampleType = "NAT"
  )
)

# Add third group: Tumor DFS
forest_data <- rbind(
  forest_data,
  data.frame(
    GeneSymbol = da.US.OS.DFS.N.T$GeneSymbol,
    HR = da.US.OS.DFS.N.T$HR.DFS,
    lower = da.US.OS.DFS.N.T$lower.DFS,
    upper = da.US.OS.DFS.N.T$upper.DFS,
    AnalysisType = "DFS",
    SampleType = "Tumor"
  )
)

# Add fourth group: NAT DFS
forest_data <- rbind(
  forest_data,
  data.frame(
    GeneSymbol = da.US.OS.DFS.N.T$GeneSymbol,
    HR = da.US.OS.DFS.N.T$HR.DFS.N,
    lower = da.US.OS.DFS.N.T$lower.DFS.N,
    upper = da.US.OS.DFS.N.T$upper.DFS.N,
    AnalysisType = "DFS",
    SampleType = "NAT"
  )
)

# Set factor levels
forest_data$AnalysisType <- factor(forest_data$AnalysisType, levels = c("OS", "DFS"))
forest_data$SampleType <- factor(forest_data$SampleType, levels = c("Tumor", "NAT"))

# Create a combined label column for color grouping
forest_data$Group <- interaction(forest_data$AnalysisType, forest_data$SampleType, sep = " - ")

# Facet version 1: Facet by gene
forest_plot_facet1 <- ggplot(forest_data, aes(x = HR, y = Group, color = Group)) +
  geom_vline(
    xintercept = 1,
    linetype = "dashed",
    color = "gray50",
    alpha = 0.7
  ) +
  geom_errorbarh(
    aes(xmin = lower, xmax = upper),
    height = 0.15,
    size = 0.8,
    alpha = 0.7
  ) +
  geom_point(size = 2.5) +
  scale_color_manual(values = nature_colors) +
  scale_x_log10(breaks = c(0.5, 1, 2, 4, 8),
                labels = c("0.5", "1", "2", "4", "8")) +
  facet_wrap( ~ GeneSymbol, ncol = 4, scales = "free_y") +
  labs(
    x = "Hazard Ratio (log scale)",
    y = "",
    title = "Forest Plot of Hazard Ratios by Gene",
    subtitle = "Comparison of OS and DFS in Tumor and NAT Samples"
  ) +
  theme_minimal() +
  theme(
    panel.grid.major.x = element_line(color = "gray90"),
    panel.grid.minor.x = element_blank(),
    axis.line.x = element_line(color = "black"),
    legend.position = "none",
    plot.title = element_text(hjust = 0.5, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5),
    strip.background = element_rect(fill = "gray95", color = NA),
    strip.text = element_text(face = "bold"),
    axis.text.y = element_text(size = 9)
  )

print(forest_plot_facet1)

# Facet version 2: Facet by analysis type and sample type
forest_plot_facet2 <- ggplot(forest_data, aes(x = HR, y = GeneSymbol, color = Group)) +
  geom_vline(
    xintercept = 1,
    linetype = "dashed",
    color = "gray50",
    alpha = 0.7
  ) +
  geom_errorbarh(
    aes(xmin = lower, xmax = upper),
    height = 0.2,
    alpha = 0.7,
    size = 0.8
  ) +
  geom_point(size = 2) +
  scale_color_manual(values = nature_colors, name = "Analysis Group") +
  scale_x_log10(breaks = c(0.5, 1, 2, 4, 8),
                labels = c("0.5", "1", "2", "4", "8")) +
  facet_grid(AnalysisType ~ SampleType, scales = "free", space = "free_y") +
  labs(
    x = "Hazard Ratio (log scale)",
    y = "Gene Symbol",
    title = NULL,
    # "Stratified Forest Plot of Hazard Ratios","Comparing OS and DFS in Tumor and NAT Samples"
    subtitle = NULL
  ) +
  theme_minimal() +
  theme(
    panel.grid.major.y = element_line(color = "gray90"),
    panel.grid.minor.y = element_blank(),
    panel.grid.major.x = element_line(color = "gray90"),
    panel.grid.minor.x = element_blank(),
    axis.line.x = element_line(color = "black"),
    legend.position = "top",
    plot.title = element_text(hjust = 0.5, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5),
    strip.background = element_rect(fill = "gray95", color = NA),
    strip.text = element_text(face = "bold")
  )

print(forest_plot_facet2)

# Facet version 3: Horizontal facet, easier for comparison
forest_plot_facet3 <- ggplot(forest_data, aes(x = HR, y = GeneSymbol)) +
  geom_vline(
    xintercept = 1,
    linetype = "dashed",
    color = "gray50",
    alpha = 0.7
  ) +
  geom_errorbarh(
    aes(xmin = lower, xmax = upper, color = Group),
    height = 0.2,
    alpha = 0.7,
    size = 0.8
  ) +
  geom_point(aes(color = Group), size = 2) +
  scale_color_manual(values = nature_colors, name = "Analysis Group") +
  scale_x_log10(breaks = c(0.5, 1, 2, 4, 8),
                labels = c("0.5", "1", "2", "4", "8")) +
  facet_grid(. ~ Group, scales = "free_x") +
  labs(x = "Hazard Ratio (log scale)", y = "Gene Symbol", title = "Comparative Forest Plot by Analysis Group") +
  theme_minimal() +
  theme(
    panel.grid.major.y = element_line(color = "gray90"),
    panel.grid.minor.y = element_blank(),
    panel.grid.major.x = element_line(color = "gray90"),
    panel.grid.minor.x = element_blank(),
    axis.line.x = element_line(color = "black"),
    legend.position = "none",
    plot.title = element_text(hjust = 0.5, face = "bold"),
    strip.background = element_rect(fill = "gray95", color = NA),
    strip.text = element_text(face = "bold", size = 9),
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

print(forest_plot_facet3)

## UU+sd+T_N ------
cur.Prots = gs$UU

da = data.frame(
  Prot = Protein_Gene[cur.Prots, "Gene"],
  fc1 = log2(NonTumor_Healthy[cur.Prots, "f"]),
  p1 = -log(NonTumor_Healthy[cur.Prots, "p.adj"]),
  fc2 = log2(1 / Tumor_NAT[cur.Prots, "f"]),
  p2 = -log(Tumor_NAT[cur.Prots, "p.adj"]),
  sd1 = sd.Healthy[cur.Prots],
  sd2 = sd.NAT[cur.Prots]
)

da.UU = da[order(da$fc1, decreasing = TRUE), ]
da.UU = data.frame(da.UU, T_N[rownames(da.UU), ])
# write.csv(da.UU, file = "D:/Proteomics/Normal/NormalPrj/ResData/da.UU.T_N.20240329.csv")

da.UU.Tumor.OS = da.UU[which(da.UU$cox.P < 0.05), ]
da.UU.NAT.OS = da.UU[which(da.UU$cox.P.N < 0.05), ]
da.UU.Tumor.DFS = da.UU[which(da.UU$cox.P.DFS < 0.05), ]
da.UU.NAT.DFS = da.UU[which(da.UU$cox.P.DFS.N < 0.05), ]

# save(da.UU.Tumor.OS, da.UU.NAT.OS, da.UU.Tumor.DFS, da.UU.NAT.DFS,
#      file = "D:/Proteomics/Normal/NormalPrj/RData/UU.survival.20240523.RData")

## DU+sd+T_N ------
cur.Prots = gs$DU

da = data.frame(
  Prot = Protein_Gene[cur.Prots, "Gene"],
  fc1 = log2(NonTumor_Healthy[cur.Prots, "f"]),
  p1 = -log(NonTumor_Healthy[cur.Prots, "p.adj"]),
  fc2 = log2(1 / Tumor_NAT[cur.Prots, "f"]),
  p2 = -log(Tumor_NAT[cur.Prots, "p.adj"]),
  sd1 = sd.Healthy[cur.Prots],
  sd2 = sd.NAT[cur.Prots]
)

da.DU = da[order(da$fc1, decreasing = TRUE), ]
da.DU = data.frame(da.DU, T_N[rownames(da.DU), ])

da.DU.Tumor.OS = da.DU[which(da.DU$cox.P < 0.05), ]
da.DU.NAT.OS = da.DU[which(da.DU$cox.P.N < 0.05), ]
da.DU.Tumor.DFS = da.DU[which(da.DU$cox.P.DFS < 0.05), ]
da.DU.NAT.DFS = da.DU[which(da.DU$cox.P.DFS.N < 0.05), ]

# save(da.DU.Tumor.OS, da.DU.NAT.OS, da.DU.Tumor.DFS, da.DU.NAT.DFS,
#      file = "D:/Proteomics/Normal/NormalPrj/RData/DU.survival.20240523.RData")

## DS+sd+T_N ------
cur.Prots = gs$DS

da = data.frame(
  Prot = Protein_Gene[cur.Prots, "Gene"],
  fc1 = log2(NonTumor_Healthy[cur.Prots, "f"]),
  p1 = -log(NonTumor_Healthy[cur.Prots, "p.adj"]),
  fc2 = log2(1 / Tumor_NAT[cur.Prots, "f"]),
  p2 = -log(Tumor_NAT[cur.Prots, "p.adj"]),
  sd1 = sd.Healthy[cur.Prots],
  sd2 = sd.NAT[cur.Prots]
)

da.DS = da[order(da$fc1, decreasing = TRUE), ]
da.DS = data.frame(da.DS, T_N[rownames(da.DS), ])

da.DS.Tumor.OS = da.DS[which(da.DS$cox.P < 0.05), ]
da.DS.NAT.OS = da.DS[which(da.DS$cox.P.N < 0.05), ]
da.DS.Tumor.DFS = da.DS[which(da.DS$cox.P.DFS < 0.05), ]
da.DS.NAT.DFS = da.DS[which(da.DS$cox.P.DFS.N < 0.05), ]

# save(da.DS.Tumor.OS, da.DS.NAT.OS, da.DS.Tumor.DFS, da.DS.NAT.DFS,
#      file = "D:/Proteomics/Normal/NormalPrj/RData/DS.survival.20240523.RData")

## DD+sd+T_N ------
cur.Prots = gs$DD

da = data.frame(
  Prot = Protein_Gene[cur.Prots, "Gene"],
  fc1 = log2(NonTumor_Healthy[cur.Prots, "f"]),
  p1 = -log(NonTumor_Healthy[cur.Prots, "p.adj"]),
  fc2 = log2(1 / Tumor_NAT[cur.Prots, "f"]),
  p2 = -log(Tumor_NAT[cur.Prots, "p.adj"]),
  sd1 = sd.Healthy[cur.Prots],
  sd2 = sd.NAT[cur.Prots]
)

da.DD = da[order(da$fc1, decreasing = TRUE), ]
da.DD = data.frame(da.DD, T_N[rownames(da.DD), ])

da.DD.Tumor.OS = da.DD[which(da.DD$cox.P < 0.05), ]
da.DD.NAT.OS = da.DD[which(da.DD$cox.P.N < 0.05), ]
da.DD.Tumor.DFS = da.DD[which(da.DD$cox.P.DFS < 0.05), ]
da.DD.NAT.DFS = da.DD[which(da.DD$cox.P.DFS.N < 0.05), ]

# save(da.DD.Tumor.OS, da.DD.NAT.OS, da.DD.Tumor.DFS, da.DD.NAT.DFS,
#      file = "D:/Proteomics/Normal/NormalPrj/RData/DD.survival.20240523.RData")

## SU+sd+T_N ------
cur.Prots = gs$SU

da = data.frame(
  Prot = Protein_Gene[cur.Prots, "Gene"],
  fc1 = log2(NonTumor_Healthy[cur.Prots, "f"]),
  p1 = -log(NonTumor_Healthy[cur.Prots, "p.adj"]),
  fc2 = log2(1 / Tumor_NAT[cur.Prots, "f"]),
  p2 = -log(Tumor_NAT[cur.Prots, "p.adj"]),
  sd1 = sd.Healthy[cur.Prots],
  sd2 = sd.NAT[cur.Prots]
)

da.SU = da[order(da$fc1, decreasing = TRUE), ]
da.SU = data.frame(da.SU, T_N[rownames(da.SU), ])

da.SU.Tumor.OS = da.SU[which(da.SU$cox.P < 0.05), ]
da.SU.NAT.OS = da.SU[which(da.SU$cox.P.N < 0.05), ]
da.SU.Tumor.DFS = da.SU[which(da.SU$cox.P.DFS < 0.05), ]
da.SU.NAT.DFS = da.SU[which(da.SU$cox.P.DFS.N < 0.05), ]

# save(da.SU.Tumor.OS, da.SU.NAT.OS, da.SU.Tumor.DFS, da.SU.NAT.DFS,
#      file = "D:/Proteomics/Normal/NormalPrj/RData/SU.survival.20240523.RData")

## SD+sd+T_N ------
cur.Prots = gs$SD

da = data.frame(
  Prot = Protein_Gene[cur.Prots, "Gene"],
  fc1 = log2(NonTumor_Healthy[cur.Prots, "f"]),
  p1 = -log(NonTumor_Healthy[cur.Prots, "p.adj"]),
  fc2 = log2(1 / Tumor_NAT[cur.Prots, "f"]),
  p2 = -log(Tumor_NAT[cur.Prots, "p.adj"]),
  sd1 = sd.Healthy[cur.Prots],
  sd2 = sd.NAT[cur.Prots]
)

da.SD = da[order(da$fc1, decreasing = TRUE), ]
da.SD = data.frame(da.SD, T_N[rownames(da.SD), ])

da.SD.Tumor.OS = da.SD[which(da.SD$cox.P < 0.05), ]
da.SD.NAT.OS = da.SD[which(da.SD$cox.P.N < 0.05), ]
da.SD.Tumor.DFS = da.SD[which(da.SD$cox.P.DFS < 0.05), ]
da.SD.NAT.DFS = da.SD[which(da.SD$cox.P.DFS.N < 0.05), ]

# save(da.SD.Tumor.OS, da.SD.NAT.OS, da.SD.Tumor.DFS, da.SD.NAT.DFS,
#      file = "D:/Proteomics/Normal/NormalPrj/RData/SD.survival.20240523.RData")

# ***** Prognostic model *****-----------
library("glmnet")
library("survival")
library("ROCR")
library("survminer")
library("survcomp")
library("timeROC")

# Load Protein-Gene mapping table
load(file = "D:/Proteomics/Normal/NormalPrj/RData/Protein_Gene.20230914.RData")

# Load uncorrected Healthy sample expression data, Healthy_NAT_Tumor.Log2.center
load(file = "D:/Proteomics/Normal/NormalPrj/RData/Healthy_NAT_Tumor.noCorrected.Log2.center.20230914.RData")

# Load survival data
load(file = "D:/Proteomics/Normal/NormalPrj/RData/survData.20240327.RData")

# Load random partition
load(file = "D:/Proteomics/Normal/NormalPrj/RData/rslist.ESCC.124.20240424.RData")

# Load features
load(file = "D:/Proteomics/Normal/NormalPrj/RData/DD.survival.20240523.RData")

## Tumor.OS -------
da.Tumor.OS = da.DD.Tumor.OS
da.Tumor.OS = da.DU.Tumor.OS
da.Tumor.OS = da.DS.Tumor.OS
da.Tumor.OS = da.UU.Tumor.OS
da.Tumor.OS = da.UD.Tumor.OS
da.Tumor.OS = da.US.Tumor.OS
da.Tumor.OS = da.SU.Tumor.OS
da.Tumor.OS = da.SD.Tumor.OS

# DD,DU,DS
da.Tumor.OS = rbind(da.DD.Tumor.OS, da.DU.Tumor.OS)
da.Tumor.OS = rbind(da.Tumor.OS, da.DS.Tumor.OS)

# UD,UU,US
da.Tumor.OS = rbind(da.UD.Tumor.OS[, c(-8, -9, -10)], da.UU.Tumor.OS)
da.Tumor.OS = rbind(da.Tumor.OS, da.US.Tumor.OS[, c(-8, -9)])

# SD,SU
da.Tumor.OS = rbind(da.SD.Tumor.OS, da.SU.Tumor.OS)

# All(UD,UU,US,DD,DU,DS)
da.Tumor.OS = rbind(da.UD.Tumor.OS[, c(-8, -9, -10)], da.UU.Tumor.OS)
da.Tumor.OS = rbind(da.Tumor.OS, da.US.Tumor.OS[, c(-8, -9)])
da.Tumor.OS = rbind(da.Tumor.OS, da.DD.Tumor.OS)
da.Tumor.OS = rbind(da.Tumor.OS, da.DU.Tumor.OS)
da.Tumor.OS = rbind(da.Tumor.OS, da.DS.Tumor.OS)

# All(UD,UU,US,DD,DU,DS)
da.Tumor.OS = rbind(da.UD.Tumor.OS[, c(-8, -9, -10)], da.UU.Tumor.OS)
da.Tumor.OS = rbind(da.Tumor.OS, da.US.Tumor.OS[, c(-8, -9)])
da.Tumor.OS = rbind(da.Tumor.OS, da.DD.Tumor.OS)
da.Tumor.OS = rbind(da.Tumor.OS, da.DU.Tumor.OS)
da.Tumor.OS = rbind(da.Tumor.OS, da.DS.Tumor.OS)
da.Tumor.OS = rbind(da.Tumor.OS, da.SU.Tumor.OS)
da.Tumor.OS = rbind(da.Tumor.OS, da.SD.Tumor.OS)

feats.Prot = rownames(da.Tumor.OS)

# Tumor.exp
Tumor.feats.exp = Healthy_NAT_Tumor.Log2.center[feats.Prot, 145:268]
colnames(Tumor.feats.exp) = sapply(
  X = colnames(Tumor.feats.exp),
  FUN = function(x)
    strsplit(x, "_")[[1]][1]
)
rownames(Tumor.feats.exp) = da.Tumor.OS$GeneSymbol
Tumor.feats.exp = Tumor.feats.exp[which(!is.na(rownames(Tumor.feats.exp))), ]

# Fill NAs with the median expression for each protein
Tumor.feats.exp.noNA = Tumor.feats.exp
for (i in 1:nrow(Tumor.feats.exp.noNA)) {
  idx.NA = which(is.na(Tumor.feats.exp.noNA[i, ]))
  if (length(idx.NA) > 0) {
    Tumor.feats.exp.noNA[i, idx.NA] = median(Tumor.feats.exp.noNA[i, ], na.rm = TRUE)
  }
}

# Split training set / test set
survData.124 = survData[colnames(Tumor.feats.exp.noNA), ]

idx.sel = 2
idx.train = rslist[[idx.sel]]$idx.train
Prot.train.Tumor = t(Tumor.feats.exp.noNA[, idx.train])
clinic.train = survData.124[idx.train, ]

idx.test = rslist[[idx.sel]]$idx.test
Prot.test.Tumor = t(Tumor.feats.exp.noNA[, idx.test])
clinic.test = survData.124[idx.test, ]

mod.i.Tumor <- cv.glmnet(
  x = Prot.train.Tumor,
  y = Surv(time = clinic.train$`生存时间（月）`, event = clinic.train$生存状态),
  family = "cox",
  nfolds = 5,
  # dfmax = 10,  # the maximum number of variables in the model
  # pmax = 5,
  alpha = 1  # lasso
  # penalty.factor = TPWeight
)
cf.Tumor <- coef(mod.i.Tumor, s = c("lambda.min"))
feats.Tumor = rownames(cf.Tumor)[which(cf.Tumor[, 1] != 0)]

opt.lambda.Tumor <- mod.i.Tumor$lambda.min

# 7: RadScore-training set
lp.RS.train.Tumor <- predict(mod.i.Tumor, newx = Prot.train.Tumor, s = opt.lambda.Tumor)
lp.RS.train.Tumor <- as.vector(lp.RS.train.Tumor)
perf.RS.train.Tumor <- tdrocc(
  x = lp.RS.train.Tumor,
  surv.time = clinic.train$`生存时间（月）`,
  surv.event = clinic.train$生存状态,
  time = 5 * 12,
  #max(myData$time)*1.05,
  cutpts = NA,
  na.rm = TRUE
)
RS.AUC.train.Tumor <- perf.RS.train.Tumor$AUC
RS.cindex.train.Tumor <- concordance.index(lp.RS.train.Tumor, clinic.train$`生存时间（月）`, clinic.train$生存状态)$c.index

tAUC.RS.train.Tumor <- timeROC(
  T = clinic.train$`生存时间（月）`,
  # time
  delta = clinic.train$生存状态,
  # status
  marker = lp.RS.train.Tumor,
  # predicted value
  cause = 1,
  # uncensored
  weighting = "marginal",
  # uses the Kaplan-Meier estimator of the censoring distribution
  times = c(1 * 12, 3 * 12, 5 * 12),
  ROC = TRUE,
  iid = TRUE
) # Compute confidence intervals and compare p-values
# plot(tAUC.RS.train.Tumor, time = 5*12)
# plotAUCcurve(tAUC.RS.train.Tumor)
tAUC.RS.train.Tumor.CI = confint(object = tAUC.RS.train.Tumor, level = 0.95)

# RS.2cl
risk.train.Tumor <- rep(0, length = length(lp.RS.train.Tumor))
risk.train.Tumor[which(lp.RS.train.Tumor > median(lp.RS.train.Tumor))] <- 1

# Construct survival data
subTypeData <- data.frame(risk = risk.train.Tumor,
                          status = clinic.train$生存状态,
                          time = clinic.train$`生存时间（月）`)
sdf <- survdiff(Surv(subTypeData[, "time"], subTypeData[, "status"]) ~ risk, data =
                  subTypeData)
RS.lgtest.train.Tumor <- 1 - pchisq(sdf$chisq, length(sdf$n) - 1)

# 7: RadScore-test set
lp.RS.test.Tumor <- predict(mod.i.Tumor, newx = Prot.test.Tumor, s = opt.lambda.Tumor)
lp.RS.test.Tumor <- as.vector(lp.RS.test.Tumor)
perf.RS.test.Tumor <- tdrocc(
  x = lp.RS.test.Tumor,
  surv.time = clinic.test$`生存时间（月）`,
  surv.event = clinic.test$生存状态,
  time = 5 * 12,
  #max(myData$time)*1.05,
  cutpts = NA,
  na.rm = TRUE
)
RS.AUC.test.Tumor <- perf.RS.test.Tumor$AUC
RS.cindex.test.Tumor <- concordance.index(lp.RS.test.Tumor, clinic.test$`生存时间（月）`, clinic.test$生存状态)$c.index

tAUC.RS.test.Tumor <- timeROC(
  T = clinic.test$`生存时间（月）`,
  # time
  delta = clinic.test$生存状态,
  # status
  marker = lp.RS.test.Tumor,
  # predicted value
  cause = 1,
  # uncensored
  weighting = "marginal",
  # uses the Kaplan-Meier estimator of the censoring distribution
  times = c(1 * 12, 3 * 12, 5 * 12),
  ROC = TRUE,
  iid = TRUE
) # Compute confidence intervals and compare p-values
# plot(tAUC.RS.test.Tumor, time = 5*12)
# plotAUCcurve(tAUC.RS.test.Tumor)
tAUC.RS.test.Tumor.CI = confint(object = tAUC.RS.test.Tumor, level = 0.95)

# RS.2cl
risk.test.Tumor <- rep(0, length = length(lp.RS.test.Tumor))
risk.test.Tumor[which(lp.RS.test.Tumor > median(lp.RS.train.Tumor))] <- 1

# Construct survival data
subTypeData <- data.frame(risk = risk.test.Tumor,
                          status = clinic.test$生存状态,
                          time = clinic.test$`生存时间（月）`)
sdf <- survdiff(Surv(subTypeData[, "time"], subTypeData[, "status"]) ~ risk, data =
                  subTypeData)
RS.lgtest.test.Tumor <- 1 - pchisq(sdf$chisq, length(sdf$n) - 1)

# result
res.train.Tumor = c(
  RS.AUC.train.Tumor,
  RS.cindex.train.Tumor,
  RS.lgtest.train.Tumor,
  tAUC.RS.train.Tumor.CI$CI_AUC[1, ],
  tAUC.RS.train.Tumor.CI$CI_AUC[2, ],
  tAUC.RS.train.Tumor.CI$CI_AUC[3, ]
)
res.test.Tumor = c(
  RS.AUC.test.Tumor,
  RS.cindex.test.Tumor,
  RS.lgtest.test.Tumor,
  tAUC.RS.test.Tumor.CI$CI_AUC[1, ],
  tAUC.RS.test.Tumor.CI$CI_AUC[2, ],
  tAUC.RS.test.Tumor.CI$CI_AUC[3, ]
)

mod.DD.Tumor.OS = mod.i.Tumor
mod.DU.Tumor.OS = mod.i.Tumor
mod.DS.Tumor.OS = mod.i.Tumor
mod.UU.Tumor.OS = mod.i.Tumor
mod.UD.Tumor.OS = mod.i.Tumor
mod.US.Tumor.OS = mod.i.Tumor
mod.DD.DU.DS.Tumor.OS = mod.i.Tumor
mod.UD.UU.US.Tumor.OS = mod.i.Tumor
mod.All.Tumor.OS = mod.i.Tumor
mod.SU.Tumor.OS = mod.i.Tumor
mod.SD.Tumor.OS = mod.i.Tumor
mod.SD.SU.Tumor.OS = mod.i.Tumor
mod.All.8.Tumor.OS = mod.i.Tumor

# save(mod.DD.Tumor.OS, mod.DU.Tumor.OS, mod.DS.Tumor.OS, mod.UU.Tumor.OS,
#      mod.UD.Tumor.OS, mod.US.Tumor.OS, mod.SU.Tumor.OS, mod.SD.Tumor.OS,
#      mod.SD.SU.Tumor.OS, mod.DD.DU.DS.Tumor.OS, mod.UD.UU.US.Tumor.OS,
#      mod.All.Tumor.OS, mod.All.8.Tumor.OS,
#      file = "D:/Proteomics/Normal/NormalPrj/RData/mod.Tumor.OS.20240527.RData")
load(file = "D:/Proteomics/Normal/NormalPrj/RData/mod.Tumor.OS.20240527.RData")


## NAT.OS -------
da.NAT.OS = da.DD.NAT.OS
da.NAT.OS = da.DU.NAT.OS
da.NAT.OS = da.DS.NAT.OS
da.NAT.OS = da.UU.NAT.OS
da.NAT.OS = da.UD.NAT.OS
da.NAT.OS = da.US.NAT.OS
da.NAT.OS = da.SU.NAT.OS
da.NAT.OS = da.SD.NAT.OS

# D-
da.NAT.OS = rbind(da.DD.NAT.OS, da.DU.NAT.OS)
da.NAT.OS = rbind(da.NAT.OS, da.DS.NAT.OS)

# U-
da.NAT.OS = rbind(da.UD.NAT.OS[, c(-8, -9, -10)], da.UU.NAT.OS)
da.NAT.OS = rbind(da.NAT.OS, da.US.NAT.OS[, c(-8, -9)])

# SD, SU
da.NAT.OS = rbind(da.SD.NAT.OS, da.SU.NAT.OS)

# All(UD,UU,US,DD,DU,DS)
da.NAT.OS = rbind(da.UD.NAT.OS[, c(-8, -9, -10)], da.UU.NAT.OS)
da.NAT.OS = rbind(da.NAT.OS, da.US.NAT.OS[, c(-8, -9)])
da.NAT.OS = rbind(da.NAT.OS, da.DD.NAT.OS)
da.NAT.OS = rbind(da.NAT.OS, da.DU.NAT.OS)
da.NAT.OS = rbind(da.NAT.OS, da.DS.NAT.OS)

# All
da.NAT.OS = rbind(da.UD.NAT.OS[, c(-8, -9, -10)], da.UU.NAT.OS)
da.NAT.OS = rbind(da.NAT.OS, da.US.NAT.OS[, c(-8, -9)])
da.NAT.OS = rbind(da.NAT.OS, da.DD.NAT.OS)
da.NAT.OS = rbind(da.NAT.OS, da.DU.NAT.OS)
da.NAT.OS = rbind(da.NAT.OS, da.DS.NAT.OS)
da.NAT.OS = rbind(da.NAT.OS, da.SU.NAT.OS)
da.NAT.OS = rbind(da.NAT.OS, da.SD.NAT.OS)

feats.Prot = rownames(da.NAT.OS)

# NAT.exp
NAT.feats.exp = Healthy_NAT_Tumor.Log2.center[feats.Prot, 21:144]
colnames(NAT.feats.exp) = sapply(
  X = colnames(NAT.feats.exp),
  FUN = function(x)
    strsplit(x, "_")[[1]][1]
)
rownames(NAT.feats.exp) = da.NAT.OS$GeneSymbol
NAT.feats.exp = NAT.feats.exp[which(!is.na(rownames(NAT.feats.exp))), ]

# method 2: Fill NAs with the median expression for each protein
NAT.feats.exp.noNA = NAT.feats.exp
for (i in 1:nrow(NAT.feats.exp.noNA)) {
  idx.NA = which(is.na(NAT.feats.exp.noNA[i, ]))
  if (length(idx.NA) > 0) {
    NAT.feats.exp.noNA[i, idx.NA] = median(NAT.feats.exp.noNA[i, ], na.rm = TRUE)
  }
}


# RS.2cl
risk.train.NAT <- rep(0, length = length(lp.RS.train.NAT))
risk.train.NAT[which(lp.RS.train.NAT > median(lp.RS.train.NAT))] <- 1

# Construct survival data
subTypeData <- data.frame(risk = risk.train.NAT,
                          status = clinic.train$生存状态,
                          time = clinic.train$`生存时间（月）`)
sdf <- survdiff(Surv(subTypeData[, "time"], subTypeData[, "status"]) ~ risk, data =
                  subTypeData)
RS.lgtest.train.NAT <- 1 - pchisq(sdf$chisq, length(sdf$n) - 1)

# 7: RadScore-test set
lp.RS.test.NAT <- predict(mod.i.NAT, newx = Prot.test.NAT, s = opt.lambda.NAT)
lp.RS.test.NAT <- as.vector(lp.RS.test.NAT)
perf.RS.test.NAT <- tdrocc(
  x = lp.RS.test.NAT,
  surv.time = clinic.test$`生存时间（月）`,
  surv.event = clinic.test$生存状态,
  time = 5 * 12,
  #max(myData$time)*1.05,
  cutpts = NA,
  na.rm = TRUE
)
RS.AUC.test.NAT <- perf.RS.test.NAT$AUC
RS.cindex.test.NAT <- concordance.index(lp.RS.test.NAT, clinic.test$`生存时间（月）`, clinic.test$生存状态)$c.index

tAUC.RS.test.NAT <- timeROC(
  T = clinic.test$`生存时间（月）`,
  # time
  delta = clinic.test$生存状态,
  # status
  marker = lp.RS.test.NAT,
  # predicted value
  cause = 1,
  # uncensored
  weighting = "marginal",
  # uses the Kaplan-Meier estimator of the censoring distribution
  times = c(1 * 12, 3 * 12, 5 * 12),
  ROC = TRUE,
  iid = TRUE
) # Compute confidence intervals and compare p-values
# plot(tAUC.RS.test.NAT, time = 5*12)
# plotAUCcurve(tAUC.RS.test.NAT)
tAUC.RS.test.NAT.CI = confint(object = tAUC.RS.test.NAT, level = 0.95)

# RS.2cl
risk.test.NAT <- rep(0, length = length(lp.RS.test.NAT))
risk.test.NAT[which(lp.RS.test.NAT > median(lp.RS.train.NAT))] <- 1

# Construct survival data
subTypeData <- data.frame(risk = risk.test.NAT,
                          status = clinic.test$生存状态,
                          time = clinic.test$`生存时间（月）`)
sdf <- survdiff(Surv(subTypeData[, "time"], subTypeData[, "status"]) ~ risk, data =
                  subTypeData)
RS.lgtest.test.NAT <- 1 - pchisq(sdf$chisq, length(sdf$n) - 1)

# result
res.train.NAT = c(
  RS.AUC.train.NAT,
  RS.cindex.train.NAT,
  RS.lgtest.train.NAT,
  tAUC.RS.train.NAT.CI$CI_AUC[1, ],
  tAUC.RS.train.NAT.CI$CI_AUC[2, ],
  tAUC.RS.train.NAT.CI$CI_AUC[3, ]
)
res.test.NAT = c(
  RS.AUC.test.NAT,
  RS.cindex.test.NAT,
  RS.lgtest.test.NAT,
  tAUC.RS.test.NAT.CI$CI_AUC[1, ],
  tAUC.RS.test.NAT.CI$CI_AUC[2, ],
  tAUC.RS.test.NAT.CI$CI_AUC[3, ]
)

mod.DD.NAT.OS = mod.i.NAT
mod.DU.NAT.OS = mod.i.NAT
mod.DS.NAT.OS = mod.i.NAT
mod.UU.NAT.OS = mod.i.NAT
mod.UD.NAT.OS = mod.i.NAT
mod.US.NAT.OS = mod.i.NAT
mod.DD.DU.DS.NAT.OS = mod.i.NAT
mod.UD.UU.US.NAT.OS = mod.i.NAT
mod.All.NAT.OS = mod.i.NAT
mod.SU.NAT.OS = mod.i.NAT
mod.SD.NAT.OS = mod.i.NAT
mod.SD.SU.NAT.OS = mod.i.NAT
mod.All.8.NAT.OS = mod.i.NAT

# save(mod.DD.NAT.OS, mod.DU.NAT.OS, mod.DS.NAT.OS, mod.UU.NAT.OS,
#      mod.UD.NAT.OS, mod.US.NAT.OS, mod.SU.NAT.OS, mod.SD.NAT.OS,
#      mod.SD.SU.NAT.OS, mod.DD.DU.DS.NAT.OS, mod.UD.UU.US.NAT.OS,
#      mod.All.NAT.OS, mod.All.8.NAT.OS,
#      file = "D:/Proteomics/Normal/NormalPrj/RData/mod.NAT.OS.20240527.RData")

res.LassoMod = t(data.frame(res.train.Tumor, res.test.Tumor, res.train.NAT, res.test.NAT))

## Tumor.comb -----
# All(UD,UU,US,DD,DU,DS)
da.Tumor.OS = rbind(da.UD.Tumor.OS[, c(-8, -9, -10)], da.UU.Tumor.OS)
da.Tumor.OS = rbind(da.Tumor.OS, da.US.Tumor.OS[, c(-8, -9)])
da.Tumor.OS = rbind(da.Tumor.OS, da.DD.Tumor.OS)
da.Tumor.OS = rbind(da.Tumor.OS, da.DU.Tumor.OS)
da.Tumor.OS = rbind(da.Tumor.OS, da.DS.Tumor.OS)
da.Tumor.OS = rbind(da.Tumor.OS, da.SU.Tumor.OS)
da.Tumor.OS = rbind(da.Tumor.OS, da.SD.Tumor.OS)

feats.Prot = rownames(da.Tumor.OS)

# Tumor.exp
Tumor.feats.exp = Healthy_NAT_Tumor.Log2.center[feats.Prot, 145:268]
colnames(Tumor.feats.exp) = sapply(
  X = colnames(Tumor.feats.exp),
  FUN = function(x)
    strsplit(x, "_")[[1]][1]
)
rownames(Tumor.feats.exp) = da.Tumor.OS$GeneSymbol
Tumor.feats.exp = Tumor.feats.exp[which(!is.na(rownames(Tumor.feats.exp))), ]

# Fill NAs with the median expression for each protein
Tumor.feats.exp.noNA = Tumor.feats.exp
for (i in 1:nrow(Tumor.feats.exp.noNA)) {
  idx.NA = which(is.na(Tumor.feats.exp.noNA[i, ]))
  if (length(idx.NA) > 0) {
    Tumor.feats.exp.noNA[i, idx.NA] = median(Tumor.feats.exp.noNA[i, ], na.rm = TRUE)
  }
}

# Split training set / test set
survData.124 = survData[colnames(Tumor.feats.exp.noNA), ]

idx.sel = 2
idx.train = rslist[[idx.sel]]$idx.train
Prot.train.Tumor = t(Tumor.feats.exp.noNA[, idx.train])
clinic.train = survData.124[idx.train, ]

idx.test = rslist[[idx.sel]]$idx.test
Prot.test.Tumor = t(Tumor.feats.exp.noNA[, idx.test])
clinic.test = survData.124[idx.test, ]

comb.train.Tumor = data.frame(
  DD = as.vector(
    predict(mod.DD.Tumor.OS, newx = Prot.train.Tumor[, rownames(mod.DD.Tumor.OS$glmnet.fit$beta)], s = mod.DD.Tumor.OS$lambda.min)
  ),
  DU = as.vector(
    predict(mod.DU.Tumor.OS, newx = Prot.train.Tumor[, rownames(mod.DU.Tumor.OS$glmnet.fit$beta)], s = mod.DU.Tumor.OS$lambda.min)
  ),
  DS = as.vector(
    predict(mod.DS.Tumor.OS, newx = Prot.train.Tumor[, rownames(mod.DS.Tumor.OS$glmnet.fit$beta)], s = mod.DS.Tumor.OS$lambda.min)
  ),
  UD = as.vector(
    predict(mod.UD.Tumor.OS, newx = Prot.train.Tumor[, rownames(mod.UD.Tumor.OS$glmnet.fit$beta)], s = mod.UD.Tumor.OS$lambda.min)
  ),
  UU = as.vector(
    predict(mod.UU.Tumor.OS, newx = Prot.train.Tumor[, rownames(mod.UU.Tumor.OS$glmnet.fit$beta)], s = mod.UU.Tumor.OS$lambda.min)
  ),
  US = as.vector(
    predict(mod.US.Tumor.OS, newx = Prot.train.Tumor[, rownames(mod.US.Tumor.OS$glmnet.fit$beta)], s = mod.US.Tumor.OS$lambda.min)
  ),
  SU = as.vector(
    predict(mod.SU.Tumor.OS, newx = Prot.train.Tumor[, rownames(mod.SU.Tumor.OS$glmnet.fit$beta)], s = mod.SU.Tumor.OS$lambda.min)
  ),
  SD = as.vector(
    predict(mod.SD.Tumor.OS, newx = Prot.train.Tumor[, rownames(mod.SD.Tumor.OS$glmnet.fit$beta)], s = mod.SD.Tumor.OS$lambda.min)
  ),
  time = clinic.train$`生存时间（月）`,
  status = clinic.train$生存状态
)
rownames(comb.train.Tumor) = rownames(Prot.train.Tumor)
# comb.train.Tumor = as.matrix(comb.train.Tumor)
comb.test.Tumor = data.frame(
  DD = as.vector(
    predict(mod.DD.Tumor.OS, newx = Prot.test.Tumor[, rownames(mod.DD.Tumor.OS$glmnet.fit$beta)], s = mod.DD.Tumor.OS$lambda.min)
  ),
  DU = as.vector(
    predict(mod.DU.Tumor.OS, newx = Prot.test.Tumor[, rownames(mod.DU.Tumor.OS$glmnet.fit$beta)], s = mod.DU.Tumor.OS$lambda.min)
  ),
  DS = as.vector(
    predict(mod.DS.Tumor.OS, newx = Prot.test.Tumor[, rownames(mod.DS.Tumor.OS$glmnet.fit$beta)], s = mod.DS.Tumor.OS$lambda.min)
  ),
  UD = as.vector(
    predict(mod.UD.Tumor.OS, newx = Prot.test.Tumor[, rownames(mod.UD.Tumor.OS$glmnet.fit$beta)], s = mod.UD.Tumor.OS$lambda.min)
  ),
  UU = as.vector(
    predict(mod.UU.Tumor.OS, newx = Prot.test.Tumor[, rownames(mod.UU.Tumor.OS$glmnet.fit$beta)], s = mod.UU.Tumor.OS$lambda.min)
  ),
  US = as.vector(
    predict(mod.US.Tumor.OS, newx = Prot.test.Tumor[, rownames(mod.US.Tumor.OS$glmnet.fit$beta)], s = mod.US.Tumor.OS$lambda.min)
  ),
  SU = as.vector(
    predict(mod.SU.Tumor.OS, newx = Prot.test.Tumor[, rownames(mod.SU.Tumor.OS$glmnet.fit$beta)], s = mod.SU.Tumor.OS$lambda.min)
  ),
  SD = as.vector(
    predict(mod.SD.Tumor.OS, newx = Prot.test.Tumor[, rownames(mod.SD.Tumor.OS$glmnet.fit$beta)], s = mod.SD.Tumor.OS$lambda.min)
  ),
  time = clinic.test$`生存时间（月）`,
  status = clinic.test$生存状态
)
rownames(comb.test.Tumor) = rownames(Prot.test.Tumor)

# comb.test.Tumor = as.matrix(comb.test.Tumor)

# fmla.UD <- as.formula(paste0("Surv(time, status) ~ ", paste0(feats.UD,collapse = "+")))
Tumor.fit <- coxph(Surv(time, status) ~ ., data = comb.train.Tumor)

lp.comb.train.Tumor <- predict(Tumor.fit)
perf.comb.train.Tumor <- tdrocc(
  x = lp.comb.train.Tumor,
  surv.time = clinic.train$`生存时间（月）`,
  surv.event = clinic.train$生存状态,
  time = 5 * 12,
  #max(myData$time)*1.05,
  cutpts = NA,
  na.rm = TRUE
)
AUC.comb.train.Tumor <- perf.comb.train.Tumor$AUC
cindex.comb.train.Tumor <- concordance.index(lp.comb.train.Tumor,
                                             clinic.train$`生存时间（月）`,
                                             clinic.train$生存状态)$c.index

tAUC.comb.train.Tumor <- timeROC(
  T = clinic.train$`生存时间（月）`,
  # time
  delta = clinic.train$生存状态,
  # status
  marker = lp.comb.train.Tumor,
  # predicted value
  cause = 1,
  # uncensored
  weighting = "marginal",
  # uses the Kaplan-Meier estimator of the censoring distribution
  times = c(1 * 12, 3 * 12, 5 * 12),
  ROC = TRUE,
  iid = TRUE
) # Compute confidence intervals and compare p-values
# plot(tAUC.RS.train.Tumor, time = 5*12)
# plotAUCcurve(tAUC.RS.train.Tumor)
tAUC.comb.train.Tumor.CI = confint(object = tAUC.comb.train.Tumor, level = 0.95)


lp.comb.test.Tumor <- predict(Tumor.fit, newdata = comb.test.Tumor)
perf.comb.test.Tumor <- tdrocc(
  x = lp.comb.test.Tumor,
  surv.time = clinic.test$`生存时间（月）`,
  surv.event = clinic.test$生存状态,
  time = 5 * 12,
  #max(myData$time)*1.05,
  cutpts = NA,
  na.rm = TRUE
)
AUC.comb.test.Tumor <- perf.comb.test.Tumor$AUC
cindex.comb.test.Tumor <- concordance.index(lp.comb.test.Tumor, clinic.test$`生存时间（月）`, clinic.test$生存状态)$c.index

tAUC.comb.test.Tumor <- timeROC(
  T = clinic.test$`生存时间（月）`,
  # time
  delta = clinic.test$生存状态,
  # status
  marker = lp.comb.test.Tumor,
  # predicted value
  cause = 1,
  # uncensored
  weighting = "marginal",
  # uses the Kaplan-Meier estimator of the censoring distribution
  times = c(1 * 12, 3 * 12, 5 * 12),
  ROC = TRUE,
  iid = TRUE
) # Compute confidence intervals and compare p-values
# plot(tAUC.RS.test.Tumor, time = 5*12)
# plotAUCcurve(tAUC.RS.test.Tumor)
tAUC.comb.test.Tumor.CI = confint(object = tAUC.comb.test.Tumor, level = 0.95)

# RS.2cl train
risk.comb.train.Tumor <- rep(0, length = length(lp.comb.train.Tumor))
risk.comb.train.Tumor[which(lp.comb.train.Tumor > median(lp.comb.train.Tumor))] <- 1

# Construct survival data
subTypeData <- data.frame(risk = risk.comb.train.Tumor,
                          status = clinic.train$生存状态,
                          time = clinic.train$`生存时间（月）`)
sdf <- survdiff(Surv(subTypeData[, "time"], subTypeData[, "status"]) ~ risk, data =
                  subTypeData)
RS.lgtest.comb.train.Tumor <- 1 - pchisq(sdf$chisq, length(sdf$n) - 1)

# RS.2cl test
risk.comb.test.Tumor <- rep(0, length = length(lp.comb.test.Tumor))
risk.comb.test.Tumor[which(lp.comb.test.Tumor > median(lp.comb.train.Tumor))] <- 1

# Construct survival data
subTypeData <- data.frame(risk = risk.comb.test.Tumor,
                          status = clinic.test$生存状态,
                          time = clinic.test$`生存时间（月）`)
sdf <- survdiff(Surv(subTypeData[, "time"], subTypeData[, "status"]) ~ risk, data =
                  subTypeData)
RS.lgtest.comb.test.Tumor <- 1 - pchisq(sdf$chisq, length(sdf$n) - 1)

# result
res.train.Tumor = c(
  AUC.comb.train.Tumor,
  cindex.comb.train.Tumor,
  RS.lgtest.comb.train.Tumor,
  tAUC.comb.train.Tumor.CI$CI_AUC[1, ],
  tAUC.comb.train.Tumor.CI$CI_AUC[2, ],
  tAUC.comb.train.Tumor.CI$CI_AUC[3, ]
)
res.test.Tumor = c(
  AUC.comb.test.Tumor,
  cindex.comb.test.Tumor,
  RS.lgtest.comb.test.Tumor,
  tAUC.comb.test.Tumor.CI$CI_AUC[1, ],
  tAUC.comb.test.Tumor.CI$CI_AUC[2, ],
  tAUC.comb.test.Tumor.CI$CI_AUC[3, ]
)


# Single protein expression comparison in Tumor and NAT ------------
library("ggsci")
cur.feats = "SIGMAR1"

# NAT
cur.feats.NAT.exp = na.omit(NAT.feats.exp.noNA[cur.feats, ])

# Tumor
cur.feats.Tumor.exp = na.omit(Tumor.feats.exp.noNA[cur.feats, ])

df <- data.frame(
  Exp = c(cur.feats.NAT.exp, cur.feats.Tumor.exp),
  Sample = c(names(cur.feats.NAT.exp), names(cur.feats.Tumor.exp)),
  Class = c(rep("NAT", length = length(cur.feats.NAT.exp)), rep("Tumor", length = length(cur.feats.NAT.exp)))
)

p = ggplot(df, aes(x = Class, y = Exp))
p + geom_violin(aes(color = Class), show.legend = FALSE) +
  geom_boxplot(aes(color = Class), show.legend = FALSE, width = 0.5) +
  geom_line(aes(group = Sample), color = "grey", alpha = 0.5) +
  geom_point(aes(color = Class), size = 1.5, show.legend = FALSE) +
  scale_color_manual(values = pal_npg("nrc", alpha = 1)(9)[c(4, 1)]) +
  labs(title = cur.feats,
       x = NULL,
       y = expression(log[2]("Normalized expression values"))) +
  theme_classic() +
  theme(
    axis.title.x = element_text(size = 7),
    axis.title.y = element_text(size = 7),
    # x-axis label font size
    axis.text.x = element_text(size = 7),
    axis.text.y = element_text(size = 6),
    # x-axis tick font size
    # axis.line.y = element_blank(),    # Do not show y-axis
    # axis.ticks.y = element_blank(),   # Do not show y-axis ticks
    title = element_text(size = 8),
    legend.text = element_text(size = 7)
  )


# Plot single protein expression Healthy, NAT, Tumor, boxplot  ------
Gene.specific = "SIGMAR1"
Protein.specific = Protein_Gene[which(Protein_Gene$Gene == Gene.specific), "Protein"]

df1 = data.frame(Exp = Healthy_NAT_Tumor.Log2.center[Protein.specific, ], Class = factor(c(
  rep("Healthy", length = 20), rep(c("NAT", "Tumor"), each = 124)
)))
df1 = na.omit(df1)
df2 = data.frame(
  Exp = c(
    median(Healthy_NAT_Tumor.Log2.center[Protein.specific, 1:20], na.rm = TRUE),
    median(Healthy_NAT_Tumor.Log2.center[Protein.specific, 21:144], na.rm = TRUE),
    median(Healthy_NAT_Tumor.Log2.center[Protein.specific, 145:268], na.rm = TRUE)
  ),
  Class = factor(c("Healthy", "NAT", "Tumor")),
  Group = factor(c("Median", "Median", "Median"))
)

p = ggplot(df1, aes(x = Class, y = Exp))
p + geom_boxplot(aes(group = Class, colour = Class),
                 width = 0.3,
                 show.legend = FALSE) +
  # geom_point(aes(color = Class),size = 1.5,show.legend = FALSE)+
  geom_jitter(aes(colour = Class), width = 0.05, show.legend = FALSE) +
  geom_line(
    data = df2,
    aes(x = Class, y = Exp, group = Group),
    color = "grey",
    linewidth = 1
  ) +
  scale_color_manual(values = pal_npg("nrc", alpha = 1)(9)[c(3, 4, 1)]) +
  labs(title = Gene.specific,
       x = NULL,
       y = expression(log[2]("Normalized expression values"))) +
  theme_classic() +
  theme(
    axis.title.x = element_text(size = 7),
    axis.title.y = element_text(size = 7),
    # x-axis label font size
    axis.text.x = element_text(size = 7),
    axis.text.y = element_text(size = 6),
    # x-axis tick font size
    # axis.line.y = element_blank(),    # Do not show y-axis
    # axis.ticks.y = element_blank(),   # Do not show y-axis ticks
    title = element_text(size = 8),
    legend.text = element_text(size = 7)
  )



# ****** Plot the consensus clustering heatmap for NAT.PS ******* --------
setwd("D:/Proteomics")

library(pheatmap)

source("D:/HJZ/function/hjz function.r")

## 1) Load NAT expression matrix
load(file = "D:/Proteomics/Normal/NormalPrj/RData/Healthy_NAT_Tumor.noCorrected.High.Log2.center.20240616.RData")

## NAT samples: NAT.PS (subset columns 21:144)
NAT.exp <- Healthy_NAT_Tumor.Log2.center[, 21:144]

## Remove proteins with too many missing values
## (original rule: delete rows with NA count > 62)
idx.del <- c()
for (i in 1:nrow(NAT.exp)) {
  if (length(which(is.na(NAT.exp[i, ]))) > 62) {
    idx.del <- c(idx.del, i)
  }
}
NAT.exp <- NAT.exp[-idx.del, ]

## Simplify sample IDs by taking the prefix before "_"
colnames(NAT.exp) <- sapply(
  X = colnames(NAT.exp),
  FUN = function(x)
    strsplit(x, "_")[[1]][1]
)

## 2) Load consensus clustering results (NAT.PS)
load(file = "D:/Proteomics/RData/consensus.Results.NAT_20240321.RData")

NAT.PS <- results.NAT[[2]]$consensusClass
names(NAT.PS) <- sapply(
  X = names(NAT.PS),
  FUN = function(x)
    strsplit(x, "_")[[1]][1]
)

NAT1 <- names(NAT.PS)[which(NAT.PS == 1)]
NAT2 <- names(NAT.PS)[which(NAT.PS == 2)]

## 3) Differential analysis: NAT2 vs NAT1 using NAT.exp
##    - Wilcoxon rank-sum test (unpaired)
##    - Fold-change computed on linear scale (2^log2)
NAT2_NAT1 <- matrix(NA, nrow = nrow(NAT.exp), ncol = 4)
rownames(NAT2_NAT1) <- rownames(NAT.exp)
colnames(NAT2_NAT1) <- c("stat", "p", "f", "fabs")

for (i in 1:nrow(NAT.exp)) {
  Tumor.i <- na.omit(NAT.exp[i, NAT2])
  NonTumor.i <- na.omit(NAT.exp[i, NAT1])
  
  ## Keep the original sample-size constraints
  if (length(Tumor.i) >= 40 & length(NonTumor.i) >= 23) {
    res <- wilcox.test(x = Tumor.i, y = NonTumor.i, paired = FALSE)
    NAT2_NAT1[i, "stat"] <- res$statistic
    NAT2_NAT1[i, "p"] <- res$p.value
    
    ## Fold-change on original (non-log) scale
    f <- mean(2^Tumor.i) / mean(2^NonTumor.i)
    NAT2_NAT1[i, "f"] <- f
    
    ## Absolute fold-change
    if (f >= 1) {
      NAT2_NAT1[i, "fabs"] <- f
    } else {
      NAT2_NAT1[i, "fabs"] <- 1 / f
    }
  } else {
    print(length(Tumor.i))
    print(length(NonTumor.i))
  }
}

## 4) BH correction for p-values (handling NA explicitly)
p.notNA <- NAT2_NAT1[which(!is.na(NAT2_NAT1[, "p"])), "p"]
p.adj <- p.adjust(p.notNA, method = "BH", n = length(p.notNA))

p.adj.all <- rep(NA, length = nrow(NAT2_NAT1))
names(p.adj.all) <- rownames(NAT2_NAT1)
p.adj.all[names(p.adj)] <- p.adj

NAT2_NAT1 <- cbind(NAT2_NAT1, p.adj = p.adj.all)

## Quick counts (original thresholds)
length(which(NAT2_NAT1[, "p.adj"] < 0.01 &
               NAT2_NAT1[, "f"] > 1.5))      # 93 increased
length(which(NAT2_NAT1[, "p.adj"] < 0.01 &
               NAT2_NAT1[, "f"] < 1 / 1.5))    # 137 decreased

## 5) Load protein-gene mapping and differential analysis tables
## Load protein-Gene symbol mapping table
load(file = paste0(getwd(), "/RData/Protein_Gene.RData"))

## Load T_N (differential analysis results)
load(file = paste0(getwd(), "/RData/diffAnalysis_all_High0713.RData"))

diffProtein_NAT2_NAT1 <- data.frame(GeneSymbol = T_N[rownames(NAT2_NAT1), "GeneSymbol"], NAT2_NAT1, T_N[rownames(NAT2_NAT1), -1])

# write.csv(diffProtein_NAT2_NAT1,
#           file = paste0(getwd(), "/Normal/NAT2_NAT1差异表达/diffProtein_NAT2_NAT1-20240705.csv"))
# save(diffProtein_NAT2_NAT1, file = "D:/Proteomics/Normal/NormalPrj/RData/diffProtein_NAT2_NAT1.20240705.RData")

## Load saved differential result object
## (Differential expression status)
load(file = "D:/Proteomics/Normal/NormalPrj/RData/diffProtein_NAT2_NAT1.20240705.RData")

Prots.up <- rownames(diffProtein_NAT2_NAT1)[which(diffProtein_NAT2_NAT1[, "p.adj"] < 0.01 &
                                                    diffProtein_NAT2_NAT1[, "f"] > 1.2)]

Prots.down <- rownames(diffProtein_NAT2_NAT1)[which(diffProtein_NAT2_NAT1[, "p.adj"] < 0.01 &
                                                      diffProtein_NAT2_NAT1[, "f"] < 1 / 1.2)]

# write.csv(Prots.up,
#           file = paste0(getwd(), "/Normal/NAT2_NAT1差异表达/NAT2_NAT1.Prots.up.csv"))
# write.csv(Prots.down,
#           file = paste0(getwd(), "/Normal/NAT2_NAT1差异表达/NAT2_NAT1.Prots.down.csv"))

## 6) Load TMT ratio matrix and preprocess
## Use this to compute (original comment: "use this to compute 20200306")
load(file = paste0(getwd(), "/RData/ESCC_TMT_ratio_tmp0530.RData"))
# load(file = paste0(getwd(), "/RData/ESCC_TMT_ratio_tmp0922.RData"))

## Log2 transform and sample-wise mean centering
combat_edata <- log2(ESCC_TMT_ratio_tmp)

## Remove "5B0856_37T" because it is from the same sample as "5B0856_76T"
combat_edata <- combat_edata[, c(-43, -44)]

combat_edata <- scale(combat_edata, center = TRUE, scale = FALSE)

## Keep tumor (T) channels only: select every 2 columns
## (original comment: batch correction, T)
combat_edata <- combat_edata[, seq(from = 1,
                                   to = ncol(combat_edata),
                                   by = 2)]

## 7) NAT subtype comparison on the processed matrix (combat_edata)
## Load NAT.PS again (kept as in the original script)
load(file = "D:/Proteomics/RData/consensus.Results.NAT_20240321.RData")

NAT.PS <- results.NAT[[2]]$consensusClass
names(NAT.PS) <- sapply(
  X = names(NAT.PS),
  FUN = function(x)
    strsplit(x, "_")[[1]][1]
)

## Load T_N again (kept as in the original script)
load(file = paste0(getwd(), "/RData/diffAnalysis_all_High0713.RData"))

mRNA_matrix <- combat_edata
colnames(mRNA_matrix) <- sapply(
  X = colnames(mRNA_matrix),
  FUN = function(x)
    strsplit(x, "_")[[1]][1]
)

NAT1 <- names(NAT.PS)[which(NAT.PS == 1)]
NAT2 <- names(NAT.PS)[which(NAT.PS == 2)]

## Custom function from hjz function.r
NAT1_NAT2 <- wilcoxcompareP(as.matrix(mRNA_matrix), NAT2, NAT1, paired = FALSE)

## BH correction
p.adj <- p.adjust(NAT1_NAT2[, "p"], method = "BH", n = nrow(NAT1_NAT2))

NAT1_NAT2 <- cbind(NAT1_NAT2, p.adj)
NAT1_NAT2 <- NAT1_NAT2[, c("stat", "p", "p.adj", "f", "fabs")]
colnames(NAT1_NAT2) <- c(
  "NAT1_NAT2.stat",
  "NAT1_NAT2.p",
  "NAT1_NAT2.p.adj",
  "NAT1_NAT2.f",
  "NAT1_NAT2.fabs"
)

## Summary counts (original thresholds)
length(which(NAT1_NAT2[, "NAT1_NAT2.p.adj"] < 0.01 &
               NAT1_NAT2[, "NAT1_NAT2.f"] > 2))        # 6 increased proteins >2-fold
length(which(NAT1_NAT2[, "NAT1_NAT2.p.adj"] < 0.01 &
               NAT1_NAT2[, "NAT1_NAT2.f"] < 1 / 2))      # 7 decreased proteins >2-fold
length(which(NAT1_NAT2[, "NAT1_NAT2.p.adj"] < 0.01 &
               NAT1_NAT2[, "NAT1_NAT2.f"] > 1))        # 1012 increased
length(which(NAT1_NAT2[, "NAT1_NAT2.p.adj"] < 0.01 &
               NAT1_NAT2[, "NAT1_NAT2.f"] < 1))        # 984 decreased
length(which(NAT1_NAT2[, "NAT1_NAT2.p.adj"] < 0.01 &
               NAT1_NAT2[, "NAT1_NAT2.f"] > 1.2))      # 93 increased
length(which(NAT1_NAT2[, "NAT1_NAT2.p.adj"] < 0.01 &
               NAT1_NAT2[, "NAT1_NAT2.f"] < 1 / 1.2))    # 137 decreased


# Load protein-to-gene name mapping table
load(file = paste0(getwd(), "/RData/Protein_Gene.RData"))

# Create differential protein data frame for NAT1 vs NAT2 comparison
diffProtein_NAT1_NAT2 <- data.frame(GeneSymbol = T_N[rownames(NAT1_NAT2), "GeneSymbol"], NAT1_NAT2, T_N[rownames(NAT1_NAT2), -1])

# Save/load differential expression results
# write.csv(diffProtein_NAT1_NAT2,
#           file = paste0(getwd(), "/Normal/NAT1_NAT2差异表达/diffProtein_NAT1_NAT2-20240327.csv"))
# save(diffProtein_NAT1_NAT2, file = "D:/Proteomics/Normal/NormalPrj/RData/diffProtein_NAT1_NAT2.20240327.RData")

load(file = "D:/Proteomics/Normal/NormalPrj/RData/diffProtein_NAT1_NAT2.20240327.RData")  # Differential expression results

# Identify significantly upregulated proteins (adj p < 0.01, fold change > 1.2)
Prots.up <- rownames(diffProtein_NAT1_NAT2)[which(diffProtein_NAT1_NAT2[, "NAT1_NAT2.p.adj"] < 0.01 &
                                                    diffProtein_NAT1_NAT2[, "NAT1_NAT2.f"] > 1.2)]

# Identify significantly downregulated proteins (adj p < 0.01, fold change < 1/1.2)
Prots.down <- rownames(diffProtein_NAT1_NAT2)[which(diffProtein_NAT1_NAT2[, "NAT1_NAT2.p.adj"] < 0.01 &
                                                      diffProtein_NAT1_NAT2[, "NAT1_NAT2.f"] < 1 /
                                                      1.2)]

# Analyze overlap between NAT1/NAT2 differential proteins and 8 expression modes
load(file = "D:/Proteomics/Normal/NormalPrj/RData/Prots.8modes.20240327.RData")

# Calculate overlap proportions for upregulated proteins
cur.Prots = Prots.up
length(intersect(cur.Prots, Prots.DD)) / length(Prots.DD)
length(intersect(cur.Prots, Prots.DS)) / length(Prots.DS)
length(intersect(cur.Prots, Prots.DU)) / length(Prots.DU)
length(intersect(cur.Prots, Prots.SD)) / length(Prots.SD)
length(intersect(cur.Prots, Prots.SU)) / length(Prots.SU)
length(intersect(cur.Prots, Prots.UD)) / length(Prots.UD)
length(intersect(cur.Prots, Prots.US)) / length(Prots.US)
length(intersect(cur.Prots, Prots.UU)) / length(Prots.UU)

# Calculate overlap proportions for downregulated proteins
cur.Prots = Prots.down
length(intersect(cur.Prots, Prots.DD)) / length(Prots.DD)
length(intersect(cur.Prots, Prots.DS)) / length(Prots.DS)
length(intersect(cur.Prots, Prots.DU)) / length(Prots.DU)
length(intersect(cur.Prots, Prots.SD)) / length(Prots.SD)
length(intersect(cur.Prots, Prots.SU)) / length(Prots.SU)
length(intersect(cur.Prots, Prots.UD)) / length(Prots.UD)
length(intersect(cur.Prots, Prots.US)) / length(Prots.US)
length(intersect(cur.Prots, Prots.UU)) / length(Prots.UU)

## Hypergeometric tests ---------
N = nrow(ESCC_TMT_ratio_tmp)  # Total number of proteins
m = length(cur.Prots)
n = length(Prots.DD)
k = length(intersect(cur.Prots, Prots.DD))

# Hypergeometric tests for enrichment analysis
1 - phyper(
  q = length(intersect(cur.Prots, Prots.DD)),
  m = length(Prots.DD),
  n = N - length(Prots.DD),
  k = length(cur.Prots)
)  # 1.2fold up, 1.2fold down, 1.5fold up, 1.5 fold down
1 - phyper(
  q = length(intersect(cur.Prots, Prots.DD)),
  m = length(cur.Prots),
  n = N - length(cur.Prots),
  k = length(Prots.DD)
)  # 1.195476e-07  0.9933685 5.338183e-06 0.06043713
1 - phyper(
  q = length(intersect(cur.Prots, Prots.DS)),
  m = length(cur.Prots),
  n = N - length(cur.Prots),
  k = length(Prots.DS)
)  # 0.09256792  1 0.1939377 0.5277803
1 - phyper(
  q = length(intersect(cur.Prots, Prots.DU)),
  m = length(cur.Prots),
  n = N - length(cur.Prots),
  k = length(Prots.DU)
)  # 0.4524531  0.6161785 0.02237088 0.06573873
1 - phyper(
  q = length(intersect(cur.Prots, Prots.SD)),
  m = length(cur.Prots),
  n = N - length(cur.Prots),
  k = length(Prots.SD)
)  # 4.895195e-12 0.9999694 0.0001715146 0.2335428
1 - phyper(
  q = length(intersect(cur.Prots, Prots.SU)),
  m = length(cur.Prots),
  n = N - length(cur.Prots),
  k = length(Prots.SU)
)  # 0.9997746  0.05425227 0.7429003 0.009429583
1 - phyper(
  q = length(intersect(cur.Prots, Prots.UD)),
  m = length(cur.Prots),
  n = N - length(cur.Prots),
  k = length(Prots.UD)
)  # 0.7286654  0.815263 0.1147725 0.00485153
1 - phyper(
  q = length(intersect(cur.Prots, Prots.US)),
  m = length(cur.Prots),
  n = N - length(cur.Prots),
  k = length(Prots.US)
)  # 1  0.01072951 0.9892569 0.6497964
1 - phyper(
  q = length(intersect(cur.Prots, Prots.UU)),
  m = length(cur.Prots),
  n = N - length(cur.Prots),
  k = length(Prots.UU)
)  # 0.9912837  0.002335279 0.5713014 0.005056493

# Conclusion: 1.2fold up-regulated proteins are mainly enriched in DD and SD modes,
# while 1.2 fold down-regulated proteins are mainly enriched in UU mode.

# NAT.PS - Load consensus clustering results
load(file = "D:/Proteomics/RData/consensus.Results.NAT_20240321.RData")
NAT.PS <- results.NAT[[2]]$consensusClass
names(NAT.PS) <- sapply(
  X = names(NAT.PS),
  FUN = function(x)
    strsplit(x, "_")[[1]][1]
)

# Identify samples in two subtypes
Samples.S1 <- names(NAT.PS)[which(NAT.PS == 1)]
Samples.S2 <- names(NAT.PS)[which(NAT.PS == 2)]

# Create corresponding normal sample names (commented out)
# Samples.S1.N <- sapply(Samples.S1, FUN = function(x) paste0(unlist(strsplit(x, "T")), "N"))
# Samples.S2.N <- sapply(Samples.S2, FUN = function(x) paste0(unlist(strsplit(x, "T")), "N"))

# Load protein expression profiles
load(file = paste0(getwd(), "/RData/ESCC_TMT_ratio_tmp0530.RData"))  # Used for 20200306 analysis
# load(file = paste0(getwd(), "/RData/ESCC_TMT_ratio_tmp0922.RData"))

# Log2 transformation and sample-wise mean centering
combat_edata <- log2(ESCC_TMT_ratio_tmp)
combat_edata <- combat_edata[, c(-43, -44)] # Remove "5B0856_37T" as it comes from same sample as "5B0856_76T"

combat_edata <- scale(combat_edata, center = TRUE, scale = FALSE)
# Alternative scaling options (commented out):
# combat_edata <- scale(combat_edata, center = apply(combat_edata, 2, median, na.rm = TRUE),
#                               scale = TRUE)

# Keep only tumor samples (T) after batch correction
combat_edata <- combat_edata[, seq(from = 1,
                                   to = ncol(combat_edata),
                                   by = 2)]
colnames(combat_edata) = sapply(
  X = colnames(combat_edata),
  FUN = function(x)
    strsplit(x, "_")[[1]][1]
)

# Subset data for differential proteins and subtype samples
# d <- combat_edata[c(sample(Prots.up), sample(Prots.down)),
#                   c(sample(Samples.S1), sample(Samples.S2))]
d <- combat_edata[intersect(c(Prots.up, Prots.down), rownames(combat_edata)), c(Samples.S1, Samples.S2)]

# 1: Subtype assignment
# Original ordering from consensus clustering results (commented out):
# col.order <- results[[2]]$consensusTree$order
# d <- combat_edata[c(Prots.up, Prots.down), col.order]
# conClass <- results[[2]]$consensusClass
# names(conClass) <- sapply(X = names(conClass), FUN = function(x) strsplit(x, "_")[[1]][1])

# Use previously defined NAT subtypes
conClass = NAT.PS

library("survival")

# Load survival data
load(file = "D:/Proteomics/Normal/NormalPrj/RData/survData.20240327.RData")

# 3: Gender (sex) - 0: Female, 1: Male
sex <- survData[names(conClass), "性别"]

# 4: Smoking status
smoke <- survData[names(conClass), "吸烟"]

# 5: Alcohol consumption
alcohol <- survData[names(conClass), "饮酒"]

# 6: TNM stage
tnm <- survData[names(conClass), "TNM分期"]

# 7: Tumor size
size <- survData[names(conClass), "肿物大小"]

# 8: Differentiation grade (G)
G <- as.numeric(survData[names(conClass), "分化程度"])
# G[which(G == "x")] <- NA  # Handle missing values (commented out)

# 9: Gross type (pathomorphological classification)
wgfx <- survData[names(conClass), "外观分型"]

# 10: Depth of invasion (T stage)
T <- survData[names(conClass), "浸润深度"]
# T[which(T == "1a")] <- "1"  # Simplify classification (commented out)

# 11: Tumor location
L <- survData[names(conClass), "肿瘤位置"]
# L[which(L == "x")] <- NA  # Handle missing values (commented out)

# 12: Age - dichotomized at 58 years
Age <- survData[names(conClass), "年龄"]
Age[which(Age < 58)] <- 0  # <58 years
Age[which(Age >= 58)] <- 1  # ≥58 years

# 13: Preoperative radiotherapy
pre.radio <- survData[names(conClass), "术前放疗情况"]

# 14: Preoperative chemotherapy
pre.chemo <- survData[names(conClass), "术前化疗情况"]

# 15: Lymph node stage (N)
N <- survData[names(conClass), "淋巴结分期"]

# 16: Postoperative radiotherapy
post.radio <- survData[names(conClass), "术后放疗情况"]
post.radio[which(is.na(post.radio))] <- 0  # Convert NA to 0

# 17: Postoperative chemotherapy
post.chemo <- survData[names(conClass), "术后化疗情况"]
post.chemo[which(is.na(post.chemo))] <- 0  # Convert NA to 0

# Create annotation data frame for heatmap
annotation_col = data.frame(
  Subtype = factor(
    conClass,
    levels = c(1, 2),
    labels = c("NAT1", "NAT2")
  ),
  Age = factor(Age),
  Gender = factor(sex),
  Smoke = factor(smoke),
  Alcohol = factor(alcohol),
  # Post.radio = factor(post.radio),  # Commented out variables
  # Pre.chemo = factor(pre.chemo),
  # Post.chemo = factor(post.chemo),
  Pathomorphological = factor(wgfx),
  "pTNM stage" = factor(tnm),
  # Size = factor(size),  # Commented out
  G = factor(G),
  T = factor(T),
  L = factor(L),
  N = factor(N),
  check.names = FALSE
)

# Set row names to sample IDs
rownames(annotation_col) = names(conClass)

# Define color schemes for annotation variables
ann_colors = list(
  Subtype = c(NAT1 = "#1F77B4", NAT2 = "#FF7F0E"),
  Age = c("0" = "#B5B5B6", "1" = "#000000"),
  Gender = c("0" = "#B5B5B6", "1" = "#000000"),
  Smoke = c("0" = "#B5B5B6", "1" = "#000000"),
  Alcohol = c("0" = "#B5B5B6", "1" = "#000000"),
  # Post.radio = c("0" = "#B5B5B6", "1" = "#000000"),
  # Pre.chemo = c("0" = "#D3D3D3", "1" = "#000000"),
  # Post.chemo = c("0" = "#B5B5B6", "1" = "#000000"),
  Pathomorphological = c(
    "1" = "#AB82FF",
    "2" = "#FFD700",
    "3" = "#00994D",
    "4" = "#00C5CD"
  ),
  "pTNM stage" = c(
    "1" = "#AB82FF",
    "2" = "#FFD700",
    "3" = "#00994D"
  ),
  # Size = c("1" = "#AB82FF", "2" = "#FFD700","3"= "#00994D"),
  G = c(
    "1" = "#AB82FF",
    "2" = "#FFD700",
    "3" = "#00994D"
  ),
  T = c(
    "1" = "#AB82FF",
    "2" = "#FFD700",
    "3" = "#00994D"
  ),
  L = c(
    "1" = "#AB82FF",
    "2" = "#FFD700",
    "3" = "#00994D",
    "4" = "#00C5CD"
  ),
  N = c(
    "0" = "#AB82FF",
    "1" = "#FFD700",
    "2" = "#00994D",
    "3" = "#00C5CD"
  )
  # Alternative color scheme (commented out):
  # Pathomorphological = c("1" = "#fcd300", "2" = "#00994e","3"= "#db00c2", "4" = "#00a8e1"),
  # "TNM stage" = c("1" = "#fcd300", "2" = "#00994e","3"= "#db00c2"),
  # Size = c("1" = "#fcd300", "2" = "#00994e","3"= "#db00c2"),
  # G = c("1" = "#fcd300", "2" = "#00994e","3"= "#db00c2"),
  # T = c("1" = "#fcd300", "2" = "#00994e","3"= "#db00c2"),
  # L = c("1" = "#fcd300", "2" = "#00994e","3"= "#db00c2", "4" = "#00a8e1"),
  # N = c("0" = "#fcd300", "1" = "#00994e","2"= "#db00c2", "3" = "#00a8e1")
)

# Define heatmap color palette
# Simple green-white-red palette (commented out):
# mycolor <- colorRampPalette(colors = c("green","white","red"))(100)
# mycolor <- colorRampPalette(colors = c("blue","white","red"))(100)

library("gplots")
# Alternative: greenred palette from gplots (commented out):
# mycolor <- greenred(75)

# Define breakpoints and color gradients for enhanced visualization
bk <- c(seq(min(d), -0.01, by = 0.01), seq(0, max(d), by = 0.01))
mycolor <- c(
  colorRampPalette(colors = "blue")(length(which(bk < -2))),
  colorRampPalette(colors = c("blue", "white"))(length(which(bk >=
                                                               -2 & bk < 0))),
  colorRampPalette(colors = c("white", "red"))(length(which(bk >=
                                                              0 & bk < 2))),
  colorRampPalette(colors = c("red"))(length(which(bk >= 2)))
)

# Alternative breakpoints with custom color scheme
bk <- c(
  seq(min(d), -1.1, length = 5),
  seq(-1, -0.51, length = 7),
  seq(-0.5, -0.01, length = 10),
  seq(0, 1.3, length = 10),
  # seq(0.51,1,length = 7),
  seq(1.4, max(d), length = 5)
)
mycolor <- c(
  colorRampPalette(colors = "#4575B4")(5),
  colorRampPalette(colors = c("#4575B4", "#91BFDB"))(7),
  colorRampPalette(colors = c("#91BFDB", "#E0F3F8", "#FFFFBF"))(10),
  colorRampPalette(colors = c("#FFFFBF", "#FEE090", "#FC8D59"))(10),
  # colorRampPalette(colors = c("#FC8D59", "#D73027"))(7),
  colorRampPalette(colors = c("#FC8D59", "#D73027"))(5)
)

# Final color scheme using blue-white-red gradient
mycolor <- c(
  colorRampPalette(colors = "#4575B4")(length(which(bk < -1.5))),
  colorRampPalette(colors = c("#4575B4", "white"))(length(which(bk >=
                                                                  -1.5 & bk < 0))),
  colorRampPalette(colors = c("white", "#D73027"))(length(which(bk >=
                                                                  0 & bk < 1.5))),
  colorRampPalette(colors = c("#D73027"))(length(which(bk >= 1.5)))
)

# Generate heatmap using pheatmap
# Note: Ensure 'd' contains expression data for selected proteins and samples
ph <- pheatmap(
  d,
  annotation_col = annotation_col,
  annotation_row = NA,
  annotation_colors = ann_colors,
  scale = "none",
  cluster_cols = FALSE,
  # Use predefined column order
  cluster_rows = FALSE,
  # Use predefined row order
  annotation_names_row = FALSE,
  annotation_names_col = TRUE,
  show_rownames = FALSE,
  # Hide protein names
  show_colnames = FALSE,
  # Hide sample names
  color = mycolor,
  breaks = bk,
  # Alternative clustering methods (commented out):
  # clustering_distance_cols = "euclidean",
  # clustering_distance_rows = "correlation",   # euclidean correlation
  # clustering_distance_cols = as.dist((1-cor(d, method = "spearman"))),
  # clustering_distance_rows = as.dist((1-cor(t(d), method = "spearman"))),
  # main = "Clustering-2 subtypes",
  fontsize = 8,
  fontsize_row = 4,
  fontsize_col = 4
)#, heatmap legend and other parameters

## Comparison of clinical characteristics between NAT1 and NAT2------

## Age (continuous variable)
wilcox.test(x = survData[names(conClass)[which(conClass == 1)], "年龄"], y = survData[names(conClass)[which(conClass == 2)], "年龄"])$p.value

median(survData[names(conClass)[which(conClass == 1)], "年龄"])
median(survData[names(conClass)[which(conClass == 2)], "年龄"])


## Age (categorical: <58 vs ≥58)
A <- length(which(survData[names(conClass)[which(conClass == 1)], "年龄"] < 58))
B <- length(which(survData[names(conClass)[which(conClass == 2)], "年龄"] < 58))
C <- length(which(survData[names(conClass)[which(conClass == 1)], "年龄"] >= 58))
D <- length(which(survData[names(conClass)[which(conClass == 2)], "年龄"] >= 58))

chisq.test(matrix(c(A, B, C, D), ncol = 2))$p.value


## Sex (0 vs 1)
A <- length(which(survData[names(conClass)[which(conClass == 1)], "性别"] == 0))
B <- length(which(survData[names(conClass)[which(conClass == 2)], "性别"] == 0))
C <- length(which(survData[names(conClass)[which(conClass == 1)], "性别"] == 1))
D <- length(which(survData[names(conClass)[which(conClass == 2)], "性别"] == 1))

chisq.test(matrix(c(A, B, C, D), ncol = 2))$p.value


## Smoking status (0 vs 1)
A <- length(which(survData[names(conClass)[which(conClass == 1)], "吸烟"] == 0))
B <- length(which(survData[names(conClass)[which(conClass == 2)], "吸烟"] == 0))
C <- length(which(survData[names(conClass)[which(conClass == 1)], "吸烟"] == 1))
D <- length(which(survData[names(conClass)[which(conClass == 2)], "吸烟"] == 1))

chisq.test(matrix(c(A, B, C, D), ncol = 2))$p.value



## Alcohol consumption (0 vs 1)

A <- length(which(survData[names(conClass)[which(conClass == 1)], "饮酒"] == 0))
B <- length(which(survData[names(conClass)[which(conClass == 2)], "饮酒"] == 0))
C <- length(which(survData[names(conClass)[which(conClass == 1)], "饮酒"] == 1))
D <- length(which(survData[names(conClass)[which(conClass == 2)], "饮酒"] == 1))

chisq.test(matrix(c(A, B, C, D), ncol = 2))$p.value



## Gross tumor type (categories 1–4)

A1 <- length(which(survData[names(conClass)[which(conClass == 1)], "外观分型"] == 1))
B1 <- length(which(survData[names(conClass)[which(conClass == 2)], "外观分型"] == 1))
A2 <- length(which(survData[names(conClass)[which(conClass == 1)], "外观分型"] == 2))
B2 <- length(which(survData[names(conClass)[which(conClass == 2)], "外观分型"] == 2))
A3 <- length(which(survData[names(conClass)[which(conClass == 1)], "外观分型"] == 3))
B3 <- length(which(survData[names(conClass)[which(conClass == 2)], "外观分型"] == 3))
A4 <- length(which(survData[names(conClass)[which(conClass == 1)], "外观分型"] == 4))
B4 <- length(which(survData[names(conClass)[which(conClass == 2)], "外观分型"] == 4))

chisq.test(matrix(c(A1, B1, A2, B2, A3, B3, A4, B4), ncol = 4))$p.value

## Missing values
length(which(is.na(survData[names(conClass)[which(conClass == 1)], "外观分型"])))
length(which(is.na(survData[names(conClass)[which(conClass == 2)], "外观分型"])))



## Tumor size category (1, 2, 3)

A <- length(which(survData[names(conClass)[which(conClass == 1)], "肿物大小"] == 1))
B <- length(which(survData[names(conClass)[which(conClass == 2)], "肿物大小"] == 1))
C <- length(which(survData[names(conClass)[which(conClass == 1)], "肿物大小"] == 2))
D <- length(which(survData[names(conClass)[which(conClass == 2)], "肿物大小"] == 2))
E <- length(which(survData[names(conClass)[which(conClass == 1)], "肿物大小"] == 3))
F <- length(which(survData[names(conClass)[which(conClass == 2)], "肿物大小"] == 3))

chisq.test(matrix(c(A, B, C, D, E, F), ncol = 3))$p.value

## Missing values
length(which(is.na(survData[names(conClass)[which(conClass == 1)], "肿物大小"])))
length(which(is.na(survData[names(conClass)[which(conClass == 2)], "肿物大小"])))



## Postoperative chemotherapy (0 vs 1)

A <- length(which(is.na(survData[names(conClass)[which(conClass == 1)], "术后化疗情况"])))
B <- length(which(is.na(survData[names(conClass)[which(conClass == 2)], "术后化疗情况"])))
C <- length(which(survData[names(conClass)[which(conClass == 1)], "术后化疗情况"] == 1))
D <- length(which(survData[names(conClass)[which(conClass == 2)], "术后化疗情况"] == 1))

chisq.test(matrix(c(A, B, C, D), ncol = 2))$p.value



## Postoperative radiotherapy (0 vs 1)

A <- length(which(is.na(survData[names(conClass)[which(conClass == 1)], "术后放疗情况"])))
B <- length(which(is.na(survData[names(conClass)[which(conClass == 2)], "术后放疗情况"])))
C <- length(which(survData[names(conClass)[which(conClass == 1)], "术后放疗情况"] == 1))
D <- length(which(survData[names(conClass)[which(conClass == 2)], "术后放疗情况"] == 1))

chisq.test(matrix(c(A, B, C, D), ncol = 2))$p.value



## TNM clinical stage (I–III)

A <- length(which(survData[names(conClass)[which(conClass == 1)], "TNM分期"] == 1))
B <- length(which(survData[names(conClass)[which(conClass == 2)], "TNM分期"] == 1))
C <- length(which(survData[names(conClass)[which(conClass == 1)], "TNM分期"] == 2))
D <- length(which(survData[names(conClass)[which(conClass == 2)], "TNM分期"] == 2))
E <- length(which(survData[names(conClass)[which(conClass == 1)], "TNM分期"] == 3))
F <- length(which(survData[names(conClass)[which(conClass == 2)], "TNM分期"] == 3))

chisq.test(matrix(c(A, B, C, D, E, F), ncol = 3))$p.value



## Histological differentiation grade (G1–G3)

A <- length(which(survData[names(conClass)[which(conClass == 1)], "分化程度"] == 1))
B <- length(which(survData[names(conClass)[which(conClass == 2)], "分化程度"] == 1))
C <- length(which(survData[names(conClass)[which(conClass == 1)], "分化程度"] == 2))
D <- length(which(survData[names(conClass)[which(conClass == 2)], "分化程度"] == 2))
E <- length(which(survData[names(conClass)[which(conClass == 1)], "分化程度"] == 3))
F <- length(which(survData[names(conClass)[which(conClass == 2)], "分化程度"] == 3))

chisq.test(matrix(c(A, B, C, D, E, F), ncol = 3))$p.value

## Invalid values
length(which(survData[names(conClass)[which(conClass == 1)], "分化程度"] == "x"))
length(which(survData[names(conClass)[which(conClass == 2)], "分化程度"] == "x"))



## Depth of invasion (T1–T3)

A <- length(which(survData[names(conClass)[which(conClass == 1)], "浸润深度"] == 1))
B <- length(which(survData[names(conClass)[which(conClass == 2)], "浸润深度"] == 1))
C <- length(which(survData[names(conClass)[which(conClass == 1)], "浸润深度"] == 2))
D <- length(which(survData[names(conClass)[which(conClass == 2)], "浸润深度"] == 2))
E <- length(which(survData[names(conClass)[which(conClass == 1)], "浸润深度"] == 3))
F <- length(which(survData[names(conClass)[which(conClass == 2)], "浸润深度"] == 3))

chisq.test(matrix(c(A, B, C, D, E, F), ncol = 3))$p.value



## Tumor location (categories 1–4)

A1 <- length(which(survData[names(conClass)[which(conClass == 1)], "肿瘤位置"] == 1))
B1 <- length(which(survData[names(conClass)[which(conClass == 2)], "肿瘤位置"] == 1))
A2 <- length(which(survData[names(conClass)[which(conClass == 1)], "肿瘤位置"] == 2))
B2 <- length(which(survData[names(conClass)[which(conClass == 2)], "肿瘤位置"] == 2))
A3 <- length(which(survData[names(conClass)[which(conClass == 1)], "肿瘤位置"] == 3))
B3 <- length(which(survData[names(conClass)[which(conClass == 2)], "肿瘤位置"] == 3))
A4 <- length(which(survData[names(conClass)[which(conClass == 1)], "肿瘤位置"] == 4))
B4 <- length(which(survData[names(conClass)[which(conClass == 2)], "肿瘤位置"] == 4))

chisq.test(matrix(c(A1, B1, A2, B2, A3, B3, A4, B4), ncol = 4))$p.value

length(which(survData[names(conClass)[which(conClass == 1)], "肿瘤位置"] == "x"))
length(which(survData[names(conClass)[which(conClass == 2)], "肿瘤位置"] == "x"))



## Lymph node stage (N0–N3)

A1 <- length(which(survData[names(conClass)[which(conClass == 1)], "淋巴结分期"] == 0))
B1 <- length(which(survData[names(conClass)[which(conClass == 2)], "淋巴结分期"] == 0))
A2 <- length(which(survData[names(conClass)[which(conClass == 1)], "淋巴结分期"] == 1))
B2 <- length(which(survData[names(conClass)[which(conClass == 2)], "淋巴结分期"] == 1))
A3 <- length(which(survData[names(conClass)[which(conClass == 1)], "淋巴结分期"] == 2))
B3 <- length(which(survData[names(conClass)[which(conClass == 2)], "淋巴结分期"] == 2))
A4 <- length(which(survData[names(conClass)[which(conClass == 1)], "淋巴结分期"] == 3))
B4 <- length(which(survData[names(conClass)[which(conClass == 2)], "淋巴结分期"] == 3))

chisq.test(matrix(c(A1, B1, A2, B2, A3, B3, A4, B4), ncol = 4))$p.value

length(which(survData[names(conClass)[which(conClass == 1)], "淋巴结分期"] == "x"))
length(which(survData[names(conClass)[which(conClass == 2)], "淋巴结分期"] == "x"))



## Death status at follow-up (0 vs 1)

A <- length(which(survData[names(conClass)[which(conClass == 1)], "生存状态"] == 0))
B <- length(which(survData[names(conClass)[which(conClass == 2)], "生存状态"] == 0))
C <- length(which(survData[names(conClass)[which(conClass == 1)], "生存状态"] == 1))
D <- length(which(survData[names(conClass)[which(conClass == 2)], "生存状态"] == 1))

chisq.test(matrix(c(A, B, C, D), ncol = 2))$p.value



## Overall survival (continuous)

wilcox.test(x = survData[names(conClass)[which(conClass == 1)], "生存时间（日）"], y = survData[names(conClass)[which(conClass == 2)], "生存时间（日）"])$p.value

median(survData[names(conClass)[which(conClass == 1)], "生存时间（日）"])
median(survData[names(conClass)[which(conClass == 2)], "生存时间（日）"])



## Disease-free survival status (0 vs 1)

A <- length(which(survData[names(conClass)[which(conClass == 1)], "无瘤生存状态"] == 0))
B <- length(which(survData[names(conClass)[which(conClass == 2)], "无瘤生存状态"] == 0))
C <- length(which(survData[names(conClass)[which(conClass == 1)], "无瘤生存状态"] == 1))
D <- length(which(survData[names(conClass)[which(conClass == 2)], "无瘤生存状态"] == 1))

chisq.test(matrix(c(A, B, C, D), ncol = 2))$p.value



## Disease-free survival time (continuous)

wilcox.test(x = survData[names(conClass)[which(conClass == 1)], "无瘤生存时间（日）"], y = survData[names(conClass)[which(conClass == 2)], "无瘤生存时间（日）"])$p.value

median(survData[names(conClass)[which(conClass == 1)], "无瘤生存时间（日）"])
median(survData[names(conClass)[which(conClass == 2)], "无瘤生存时间（日）"])

## Kaplan–Meier survival analysis and plotting (NAT.PS)------
library("survival")
library("survminer")


## NAT.PS subtype assignment

load(file = "D:/Proteomics/RData/consensus.Results.NAT_20240321.RData")
NAT.PS <- results.NAT[[2]]$consensusClass
names(NAT.PS) <- sapply(
  X = names(NAT.PS),
  FUN = function(x)
    strsplit(x, "_")[[1]][1]
)

conClass <- NAT.PS


## Load survival data

load(file = "D:/Proteomics/Normal/NormalPrj/RData/survData.20240327.RData")


### Overall survival (OS) -----
## Construct survival dataset for OS
subTypeData <- data.frame(risk = conClass,
                          status = survData[names(conClass), "生存状态"],
                          time = survData[names(conClass), "生存时间（日）"])

## Log-rank test (manual p-value from chi-square distribution)
# print(survdiff(Surv(subTypeData[,"time"],subTypeData[,"status"])~risk, data=subTypeData))
sdf <- survdiff(Surv(subTypeData[, "time"], subTypeData[, "status"]) ~ risk, data = subTypeData)
1 - pchisq(sdf$chisq, length(sdf$n) - 1)

## Plot Kaplan–Meier curves
ggsurv <- ggsurvplot(
  fit = survfit(Surv(time, status) ~ risk, data = subTypeData),
  data = subTypeData,
  size = 1,
  # change line size
  palette = c("#1F77B4", "#FF7F0E"),
  # custom color palettes
  conf.int = FALSE,
  # Add confidence interval
  pval = TRUE,
  # Add p-value
  risk.table = TRUE,
  # Add risk table
  risk.table.col = "strata",
  # Risk table color by groups
  title = "OS",
  xlab = "Survival time in days",
  # customize X axis label
  legend.labs = c("NAT1", "NAT2"),
  # Change legend labels
  risk.table.height = 0.25,
  # Useful to change when you have multiple groups
  ggtheme = theme_classic(),
  # Change ggplot2 theme
  tables.theme = theme_classic()
)
ggsurv

## Median survival time by subtype (OS)
median(survData[names(conClass)[which(conClass == 1)], "生存时间（日）"])
median(survData[names(conClass)[which(conClass == 2)], "生存时间（日）"])


### Disease-free survival (DFS) -----

## Construct survival dataset for DFS
subTypeData <- data.frame(risk = conClass,
                          status = survData[names(conClass), "无瘤生存状态"],
                          time = survData[names(conClass), "无瘤生存时间（日）"])

## Log-rank test (manual p-value from chi-square distribution)
# print(survdiff(Surv(subTypeData[,"time"],subTypeData[,"status"])~risk, data=subTypeData))
sdf <- survdiff(Surv(subTypeData[, "time"], subTypeData[, "status"]) ~ risk, data = subTypeData)
1 - pchisq(sdf$chisq, length(sdf$n) - 1)

## Plot Kaplan–Meier curves
ggsurv <- ggsurvplot(
  fit = survfit(Surv(time, status) ~ risk, data = subTypeData),
  data = subTypeData,
  size = 1,
  # change line size
  palette = c("#1F77B4", "#FF7F0E"),
  # custom color palettes
  conf.int = FALSE,
  # Add confidence interval
  pval = TRUE,
  # Add p-value
  risk.table = TRUE,
  # Add risk table
  risk.table.col = "strata",
  # Risk table color by groups
  title = "DFS",
  xlab = "Survival time in days",
  # customize X axis label
  legend.labs = c("NAT1", "NAT2"),
  # Change legend labels
  risk.table.height = 0.25,
  # Useful to change when you have multiple groups
  ggtheme = theme_classic()    # Change ggplot2 theme
)
ggsurv

## Median survival time by subtype (DFS)
median(survData[names(conClass)[which(conClass == 1)], "无瘤生存时间（日）"])
median(survData[names(conClass)[which(conClass == 2)], "无瘤生存时间（日）"])

## NAT2 vs NAT1 Differential Protein Analysis – Volcano Plot -----
## Date: 2024-04-01

library(ggplot2)

# Load differential protein results between NAT1 and NAT2
load(file = "D:/Proteomics/Normal/NormalPrj/RData/diffProtein_NAT1_NAT2.20240327.RData")

N2_N1 <- diffProtein_NAT1_NAT2[, 1:6]

# Classification of proteins based on fold change and adjusted p-value
significant <- rep("none", length = nrow(N2_N1))
for (i in 1:nrow(N2_N1)) {
  if (N2_N1[i, "NAT1_NAT2.p.adj"] < 0.01) {
    if (N2_N1[i, "NAT1_NAT2.f"] < 1 / 1.2) {
      significant[i] <- "sig_down"
    } else if (N2_N1[i, "NAT1_NAT2.f"] < 1) {
      significant[i] <- "moderate_down"
    } else if (N2_N1[i, "NAT1_NAT2.f"] < 1.2) {
      significant[i] <- "moderate_up"
    } else {
      significant[i] <- "sig_up"
    }
  }
}

N2_N1 <- cbind(N2_N1, significant)

# Volcano plot
p <- ggplot(N2_N1, aes(log2(N2_N1[, "NAT1_NAT2.f"]), -log10(N2_N1[, "NAT1_NAT2.p.adj"])))

p +
  geom_point(aes(color = significant, shape = "."), show.legend = FALSE) +
  geom_hline(yintercept = 2,
             linetype = 4,
             color = "#BDBDBD") +
  geom_vline(
    xintercept = c(log2(1 / 1.2), log2(1.2)),
    linetype = 4,
    color = "#BDBDBD"
  ) +
  labs(x = expression(Log[2](FC)), y = expression(-Log[10]("BH adjusted p-value"))) +
  xlim(c(-1.5, 1.5)) +
  scale_color_manual(values = c("#4DBBD5", "#F39B7F", "#D3D3D3", "#00A087", "#E64B35")) +
  theme_classic()

## NAT2 vs NAT1 Differential Protein Pathway Enrichment -------

# Load protein-to-gene symbol mapping table
load(file = paste0(getwd(), "/RData/Protein_Gene.RData"))

# Load differential protein results
load(file = "D:/Proteomics/Normal/NormalPrj/RData/diffProtein_NAT1_NAT2.20240327.RData")

# Significantly upregulated proteins
Prots.up <- rownames(diffProtein_NAT1_NAT2)[diffProtein_NAT1_NAT2[, "NAT1_NAT2.p.adj"] < 0.01 &
                                              diffProtein_NAT1_NAT2[, "NAT1_NAT2.f"] > 1.2]

# Significantly downregulated proteins
Prots.down <- rownames(diffProtein_NAT1_NAT2)[diffProtein_NAT1_NAT2[, "NAT1_NAT2.p.adj"] < 0.01 &
                                                diffProtein_NAT1_NAT2[, "NAT1_NAT2.f"] < 1 / 1.2]

# Upregulated protein table
diffProtein_NAT1_NAT2.f1.2.fdr0.01 <- data.frame(GeneSymbol = T_N[Prots.up, "GeneSymbol"], NAT1_NAT2[Prots.up, ], T_N[Prots.up, -1])

# Downregulated protein table
diffProtein_NAT1_NAT2.f0.83.fdr0.01 <- data.frame(GeneSymbol = T_N[Prots.down, "GeneSymbol"], NAT1_NAT2[Prots.down, ], T_N[Prots.down, -1])

write.csv(diffProtein_NAT1_NAT2.f0.83.fdr0.01, file = "D:/Proteomics/Normal/NAT1_NAT2差异表达/diffProtein_NAT1_NAT2.f0.83.fdr0.01.20240707.csv")


## NAT2 vs NAT1 Differential Phosphorylation Analysis ------

setwd("D:/Proteomics")

# Load phosphorylation sites identified in >50% of samples
load(file = paste0(
  getwd(),
  "/RData/PhosSite.median.df.50.noScore.20191219.RData"
))

# Rename sample columns
colnames(PhosSite.median.df.50)[10:102] <- c(
  "5B0840_C1_1N",
  "5B0840_C1_1T",
  "5B0823_C1_3N",
  "5B0823_C1_3T",
  "5B0641_C1_4N",
  "5B0641_C1_4T",
  "5B0818_C1_5N",
  "5B0818_C1_5T",
  "5B0590_C1_6N",
  "5B0590_C1_6T",
  "5B0931_C1_7N",
  "5B0931_C1_7T",
  "5B0581_C1_9N",
  "5B0581_C1_9T",
  "5B0892_C1_10N",
  "5B0892_C1_10T",
  "5B0936_C1_11N",
  "5B0936_C1_11T",
  "5B0630_C1_12N",
  "5B0630_C1_12T",
  "5B0768_C1_14N",
  "5B0768_C1_14T",
  "5B0890_C1_15N",
  "5B0890_C1_15T",
  "5B0826_C1_16N",
  "5B0826_C1_16T",
  "5B0918_C1_17N",
  "5B0918_C1_17T",
  "5B0780_C1_18N",
  "5B0780_C1_18T",
  "5B0817_C2_1N",
  "5B0817_C2_1T",
  "5B0617_C2_2N",
  "5B0617_C2_2T",
  "5B0613_C2_5N",
  "5B0613_C2_5T",
  "5B0606_C2_6N",
  "5B0606_C2_6T",
  "5B0894_C2_8N",
  "5B0894_C2_8T",
  "5B0651_C2_9N",
  "5B0651_C2_9T",
  "5B0763_C2_10N",
  "5B0763_C2_10T",
  "5B0746_C2_11N",
  "5B0746_C2_11T",
  "5B0628_C2_12N",
  "5B0628_C2_12T",
  "5B0888_C2_13N",
  "5B0888_C2_13T",
  "5B0608_C2_14N",
  "5B0608_C2_14T",
  "5B0935_C2_17N",
  "5B0935_C2_17T",
  "5B0808_C2_18N",
  "5B0808_C2_18T",
  "5B0770_C2_19N",
  "5B0770_C2_19T",
  "5B0779_C2_20N",
  "5B0779_C2_20T",
  "5B0598_C2_21N",
  "5B0598_C2_21T",
  "5B0840_C1_1",
  "5B0823_C1_3",
  "5B0641_C1_4",
  # ratio name
  "5B0818_C1_5",
  "5B0590_C1_6",
  "5B0931_C1_7",
  "5B0581_C1_9",
  "5B0892_C1_10",
  "5B0936_C1_11",
  "5B0630_C1_12",
  "5B0768_C1_14",
  "5B0890_C1_15",
  "5B0826_C1_16",
  "5B0918_C1_17",
  "5B0780_C1_18",
  "5B0817_C2_1",
  "5B0617_C2_2",
  "5B0613_C2_5",
  "5B0606_C2_6",
  "5B0894_C2_8",
  "5B0651_C2_9",
  "5B0763_C2_10",
  "5B0746_C2_11",
  "5B0628_C2_12",
  "5B0888_C2_13",
  "5B0608_C2_14",
  "5B0935_C2_17",
  "5B0808_C2_18",
  "5B0770_C2_19",
  "5B0779_C2_20",
  "5B0598_C2_21"
)

# Extract phosphorylation ratios (non-log2)
PhosRatio <- as.matrix(PhosSite.median.df.50[, seq(from = 10, to = 71, by = 2)])

# Replace missing or extremely small values
PhosRatio[is.na(PhosRatio)] <- 0.01
PhosRatio[PhosRatio < 0.01] <- 0.01

# Simplify column names
colnames(PhosRatio) <- sapply(colnames(PhosRatio), function(x)
  strsplit(x, "_")[[1]][1])

# Load NAT subtype classification
load(file = "D:/Proteomics/RData/consensus.Results.NAT_20240321.RData")
NAT.PS <- results.NAT[[2]]$consensusClass
names(NAT.PS) <- sapply(names(NAT.PS), function(x)
  strsplit(x, "_")[[1]][1])

Phos.PS <- NAT.PS[colnames(PhosRatio)]
C1.idx <- which(Phos.PS == 1)
C2.idx <- which(Phos.PS == 2)

# Initialize result matrix
C2_C1 <- matrix(NA, nrow = nrow(PhosRatio), ncol = 4)
rownames(C2_C1) <- rownames(PhosRatio)
colnames(C2_C1) <- c("stat", "p", "f", "fabs")

# Wilcoxon rank-sum test and fold change calculation
for (i in 1:nrow(PhosRatio)) {
  C1.Ratio <- PhosRatio[i, C1.idx]
  C2.Ratio <- PhosRatio[i, C2.idx]
  
  res <- wilcox.test(C2.Ratio, C1.Ratio, paired = FALSE)
  C2_C1[i, "stat"] <- res$statistic
  C2_C1[i, "p"] <- res$p.value
  
  f <- mean(C2.Ratio, na.rm = TRUE) / mean(C1.Ratio, na.rm = TRUE)
  C2_C1[i, "f"] <- f
  C2_C1[i, "fabs"] <- ifelse(f >= 1, f, 1 / f)
}

# Multiple testing correction
C2_C1 <- cbind(C2_C1, p.adj = p.adjust(C2_C1[, "p"], method = "BH"))

# Load protein–gene mapping
load(file = paste0(getwd(), "/RData/PhosProtein_Gene20191207.RData"))

# Assemble final differential phosphorylation table
NAT2_NAT1.DiffPhos <- data.frame(
  Accession = PhosSite.median.df.50[, "Accession"],
  GeneSymbol = PhosProtein_Gene[PhosSite.median.df.50[, "Accession"], "Gene"],
  PhosSite = PhosSite.median.df.50[, "Modifications"],
  C2_C1,
  PhosRatio,
  check.names = FALSE,
  stringsAsFactors = FALSE
)


# ***** Proteomaps Analysis *****-------

# Load differential protein analysis results
# load(file = "D:/Proteomics/Normal/NormalPrj/RData/Healthy_NAT_Tumor.noCorrected.Log2.center.20230914.RData")
load(file = "D:/Proteomics/Normal/NormalPrj/RData/Diff.H_NAT_T.noRUV2.High.20240614.RData")


## Non-tumor (NAT vs Healthy) proteomap input
# Select significantly upregulated proteins (FC > 1.5, adjusted p < 0.01)
sigProts.NAT <- which(NonTumor_Healthy[, "f"] > 1.5 &
                        NonTumor_Healthy[, "p.adj"] < 0.01)

# Export fold-change values for Proteomaps visualization
write.table(
  NonTumor_Healthy[sigProts.NAT, "f"],
  quote = FALSE,
  sep = "\t",
  file = "D:/Proteomics/Normal/Proteomaps/NAT.f.20240617.tsv",
  col.names = FALSE
)

# Select significantly downregulated proteins (FC < 1/1.5, adjusted p < 0.01)
sigProts.NAT.down <- which(NonTumor_Healthy[, "f"] < 1 / 1.5 &
                             NonTumor_Healthy[, "p.adj"] < 0.01)

# Export downregulated proteins for Proteomaps
write.table(
  NonTumor_Healthy[sigProts.NAT.down, "f"],
  quote = FALSE,
  sep = "\t",
  file = "D:/Proteomics/Normal/Proteomaps/NAT.f.down.20240617.tsv",
  col.names = FALSE
)


## Tumor vs Healthy proteomap input
# Select significantly upregulated proteins
sigProts.Tumor <- which(Tumor_Healthy[, "f"] > 1.5 &
                          Tumor_Healthy[, "p.adj"] < 0.01)

write.table(
  Tumor_Healthy[sigProts.Tumor, "f"],
  quote = FALSE,
  sep = "\t",
  file = "D:/Proteomics/Normal/Proteomaps/Tumor.f.20240617.tsv",
  col.names = FALSE
)

# Select significantly downregulated proteins
sigProts.Tumor.down <- which(Tumor_Healthy[, "f"] < 1 / 1.5 &
                               Tumor_Healthy[, "p.adj"] < 0.01)

write.table(
  Tumor_Healthy[sigProts.Tumor.down, "f"],
  quote = FALSE,
  sep = "\t",
  file = "D:/Proteomics/Normal/Proteomaps/Tumor.f.down.20240617.tsv",
  col.names = FALSE
)


## Tumor vs NAT proteomap input
# Select significantly upregulated proteins
sigProts.Tumor_NAT <- which(Tumor_NAT[, "f"] > 1.5 &
                              Tumor_NAT[, "p.adj"] < 0.01)

write.table(
  Tumor_NAT[sigProts.Tumor_NAT, "f"],
  quote = FALSE,
  sep = "\t",
  file = "D:/Proteomics/Normal/Proteomaps/Tumor_NAT.f.20240617.tsv",
  col.names = FALSE
)

# Select significantly downregulated proteins
sigProts.Tumor_NAT.down <- rownames(Tumor_NAT)[Tumor_NAT[, "f"] < 1 / 1.5 &
                                                 Tumor_NAT[, "p.adj"] < 0.01]

# Remove one low-confidence protein manually before Proteomaps input
sigProts.Tumor_NAT.down <- setdiff(sigProts.Tumor_NAT.down, "A0A0U1RRE5")

write.table(
  Tumor_NAT[sigProts.Tumor_NAT.down, "f"],
  quote = FALSE,
  sep = "\t",
  file = "D:/Proteomics/Normal/Proteomaps/Tumor_NAT.f.down.20240617.tsv",
  col.names = FALSE
)


# ************* Perseus ********** --------
# Analysis for expression distribution and 2D annotation
# Construction of Tumor/Healthy and NAT/Healthy comparisons

# Load normalized log2-centered protein expression matrix
load(file = "D:/Proteomics/Normal/NormalPrj/RData/Healthy_NAT_Tumor.noCorrected.High.Log2.center.20240616.RData")
# Object: Healthy_NAT_Tumor.Log2.center

# Load differential expression results
load(file = "D:/Proteomics/Normal/NormalPrj/RData/Diff.H_NAT_T.noRUV2.High.20240614.RData")

# Fold-change data for Perseus 2D annotation
fcData = data.frame(Tumor_Healthy.fc = Tumor_Healthy[which(!is.na(Tumor_Healthy[, "f"])), "f"], NAT_Healthy.fc   = NonTumor_Healthy[which(!is.na(NonTumor_Healthy[, "f"])), "f"])

# write.table(fcData, quote = FALSE, sep = "\t",
#             file = "D:/Proteomics/Normal/Perseus/fcData.20240625.txt",
#             col.names = TRUE)

# Identification of esophagus-specific proteins
tissue_category_rna_esophagus <- read.delim(file = "D:/Proteomics/Results/124 paired T_N 差异表达/tissue_category_rna_esophagus_Tissue.tsv", stringsAsFactors = FALSE)

esophagus.spec <- tissue_category_rna_esophagus[, c("Gene", "Uniprot")]

# Reload expression matrix
load(file = "D:/Proteomics/Normal/NormalPrj/RData/Healthy_NAT_Tumor.noCorrected.High.Log2.center.20240616.RData")
# Object: Healthy_NAT_Tumor.Log2.center

# Intersect esophagus-specific UniProt IDs with quantified proteins
spec.Prots <- intersect(esophagus.spec[, "Uniprot"], rownames(Healthy_NAT_Tumor.Log2.center))

## Healthy samples ------
Healthy.exp = Healthy_NAT_Tumor.Log2.center[, 1:20]

# Remove proteins quantified in fewer than 50% of samples
idx.del = c()
for (i in 1:nrow(Healthy.exp)) {
  if (length(which(is.na(Healthy.exp[i, ]))) > 10) {
    idx.del = c(idx.del, i)
  }
}
Healthy.exp.0.5NAomit = Healthy.exp[-idx.del, ]

# Annotate esophagus-specific proteins
is.spec.Prots = rep("No", length = nrow(Healthy.exp.0.5NAomit))
names(is.spec.Prots) = rownames(Healthy.exp.0.5NAomit)
is.spec.Prots[intersect(names(is.spec.Prots), spec.Prots)] = "Yes"

# write.table(data.frame(Healthy.exp.0.5NAomit, is.spec.Prots),
#             quote = FALSE, sep = "\t",
#             file = "D:/Proteomics/Normal/Perseus/Healthy.exp.0.5NAomit.20240625.txt",
#             col.names = TRUE)

# Convert matrix to long format for distribution analysis
Healthy.df = data.frame(
  Exp = as.vector(Healthy.exp.0.5NAomit),
  is.spec.Prots = rep(
    is.spec.Prots,
    length = nrow(Healthy.exp.0.5NAomit) *
      ncol(Healthy.exp.0.5NAomit)
  )
)

# write.table(Healthy.df, quote = FALSE, sep = "\t",
#             file = "D:/Proteomics/Normal/Perseus/Healthy.df.20240625.txt",
#             col.names = TRUE)

# Median expression levels
spec.median   = median(Healthy.df$Exp[Healthy.df$is.spec.Prots == "Yes"], na.rm = TRUE)
Nospec.median = median(Healthy.df$Exp[Healthy.df$is.spec.Prots == "No"], na.rm = TRUE)

# Statistical comparison
wilcox.test(x = Healthy.df$Exp[Healthy.df$is.spec.Prots == "Yes"],
            y = Healthy.df$Exp[Healthy.df$is.spec.Prots == "No"],
            alternative = "greater")

# Visualization
library(ggplot2)
library(scales)

# Square-root transformation for y-axis to improve visualization
mysqrt_trans <- function() {
  trans_new(
    "mysqrt",
    transform = base::sqrt,
    inverse   = function(x)
      ifelse(x < 0, 0, x^2),
    domain    = c(0, Inf)
  )
}

ggplot(Healthy.df[Healthy.df$is.spec.Prots == "No", ], aes(x = Exp)) +
  geom_histogram(colour = "white", fill = "grey80") +
  geom_vline(
    xintercept = c(spec.median, Nospec.median),
    linetype = 2,
    color = c("#00A087", "black")
  ) +
  geom_histogram(
    data = Healthy.df[Healthy.df$is.spec.Prots == "Yes", ],
    aes(x = Exp),
    colour = "white",
    fill = "#00A087"
  ) +
  coord_trans(y = "mysqrt") +
  ylab("Counts") +
  xlab("Normalized protein expression") +
  ggtitle("Healthy") +
  theme_classic() +
  theme(
    axis.title.x = element_text(size = 8),
    axis.title.y = element_text(size = 8),
    axis.text.x  = element_text(size = 7),
    axis.text.y  = element_text(size = 7),
    title        = element_text(size = 7),
    legend.text  = element_text(size = 8)
  )

## NAT samples --------

NAT.exp = Healthy_NAT_Tumor.Log2.center[, 21:144]

idx.del = c()
for (i in 1:nrow(NAT.exp)) {
  if (length(which(is.na(NAT.exp[i, ]))) > 62) {
    idx.del = c(idx.del, i)
  }
}
NAT.exp.0.5NAomit = NAT.exp[-idx.del, ]

is.spec.Prots = rep("No", length = nrow(NAT.exp.0.5NAomit))
names(is.spec.Prots) = rownames(NAT.exp.0.5NAomit)
is.spec.Prots[intersect(names(is.spec.Prots), spec.Prots)] = "Yes"

NAT.df = data.frame(
  Exp = as.vector(NAT.exp.0.5NAomit),
  is.spec.Prots = rep(
    is.spec.Prots,
    length = nrow(NAT.exp.0.5NAomit) *
      ncol(NAT.exp.0.5NAomit)
  )
)

# Median expression levels
spec.median   = median(NAT.df$Exp[NAT.df$is.spec.Prots == "Yes"], na.rm = TRUE)
Nospec.median = median(NAT.df$Exp[NAT.df$is.spec.Prots == "No"], na.rm = TRUE)

wilcox.test(x = NAT.df$Exp[NAT.df$is.spec.Prots == "Yes"],
            y = NAT.df$Exp[NAT.df$is.spec.Prots == "No"],
            alternative = "greater")

ggplot(NAT.df[NAT.df$is.spec.Prots == "No", ], aes(x = Exp)) +
  geom_histogram(colour = "white", fill = "grey80") +
  geom_vline(
    xintercept = c(spec.median, Nospec.median),
    linetype = 2,
    color = c("#3C5488FF", "black")
  ) +
  geom_histogram(
    data = NAT.df[NAT.df$is.spec.Prots == "Yes", ],
    aes(x = Exp),
    colour = "white",
    fill = "#3C5488FF"
  ) +
  coord_trans(y = "mysqrt") +
  ylab("Counts") +
  xlab("Normalized protein expression") +
  ggtitle("NAT") +
  theme_classic() +
  theme(
    axis.title.x = element_text(size = 8),
    axis.title.y = element_text(size = 8),
    axis.text.x  = element_text(size = 7),
    axis.text.y  = element_text(size = 7),
    title        = element_text(size = 7),
    legend.text  = element_text(size = 8)
  )

## Tumor samples -------

Tumor.exp = Healthy_NAT_Tumor.Log2.center[, 145:268]

idx.del = c()
for (i in 1:nrow(Tumor.exp)) {
  if (length(which(is.na(Tumor.exp[i, ]))) > 62) {
    idx.del = c(idx.del, i)
  }
}
Tumor.exp.0.5NAomit = Tumor.exp[-idx.del, ]

is.spec.Prots = rep("No", length = nrow(Tumor.exp.0.5NAomit))
names(is.spec.Prots) = rownames(Tumor.exp.0.5NAomit)
is.spec.Prots[intersect(names(is.spec.Prots), spec.Prots)] = "Yes"

Tumor.df = data.frame(
  Exp = as.vector(Tumor.exp.0.5NAomit),
  is.spec.Prots = rep(
    is.spec.Prots,
    length = nrow(Tumor.exp.0.5NAomit) *
      ncol(Tumor.exp.0.5NAomit)
  )
)

spec.median   = median(Tumor.df$Exp[Tumor.df$is.spec.Prots == "Yes"], na.rm = TRUE)
Nospec.median = median(Tumor.df$Exp[Tumor.df$is.spec.Prots == "No"], na.rm = TRUE)

wilcox.test(x = Tumor.df$Exp[Tumor.df$is.spec.Prots == "Yes"],
            y = Tumor.df$Exp[Tumor.df$is.spec.Prots == "No"],
            alternative = "less")

ggplot(Tumor.df[Tumor.df$is.spec.Prots == "No", ], aes(x = Exp)) +
  geom_histogram(colour = "white", fill = "grey80") +
  geom_vline(
    xintercept = c(spec.median, Nospec.median),
    linetype = 2,
    color = c("#E64B35FF", "black")
  ) +
  geom_histogram(
    data = Tumor.df[Tumor.df$is.spec.Prots == "Yes", ],
    aes(x = Exp),
    colour = "white",
    fill = "#E64B35FF"
  ) +
  coord_trans(y = "mysqrt") +
  ylab("Counts") +
  xlab("Normalized protein expression") +
  ggtitle("Tumor") +
  theme_classic() +
  theme(
    axis.title.x = element_text(size = 8),
    axis.title.y = element_text(size = 8),
    axis.text.x  = element_text(size = 7),
    axis.text.y  = element_text(size = 7),
    title        = element_text(size = 7),
    legend.text  = element_text(size = 8)
  )


## Expression distribution of esophagus-specific proteins -------

# Arrange previously generated plots (p1, p2, p3, p4, p5)
# NOTE: p1–p5 should be generated in earlier analysis steps
install.packages("gridExtra")
library(gridExtra)

grid.arrange(p1, p3, p2, p4, p5, ncol = 2, nrow = 2)

library(ggpubr)

# Generate expression histograms for each individual Healthy sample
hist.ls = vector(mode = "list", length = 20)

for (i in 1:20) {
  # Expression data for one Healthy sample
  Healthy.df.i = data.frame(Exp = Healthy.exp.0.5NAomit[, i],
                            is.spec.Prots = rep(is.spec.Prots, length = nrow(Healthy.exp.0.5NAomit)))
  
  # Histogram comparing esophagus-specific and non-specific proteins
  hist.ls[[i]] =
    ggplot(Healthy.df.i[Healthy.df.i$is.spec.Prots == "No", ], aes(x = Exp)) +
    geom_histogram(colour = "white", fill = "grey80") +
    geom_vline(
      xintercept = c(
        median(Healthy.df.i$Exp[Healthy.df.i$is.spec.Prots == "Yes"], na.rm = TRUE),
        median(Healthy.df.i$Exp[Healthy.df.i$is.spec.Prots == "No"], na.rm = TRUE)
      ),
      linetype = 2,
      color = c("#00A087", "black")
    ) +
    geom_histogram(
      data = Healthy.df.i[Healthy.df.i$is.spec.Prots == "Yes", ],
      aes(x = Exp),
      colour = "white",
      fill = "#00A087"
    ) +
    coord_trans(y = "mysqrt") +
    ylab("Counts") +
    xlab("Normalized protein expression") +
    ggtitle(paste0("N", i)) +
    theme_classic() +
    theme(
      axis.title.x = element_text(size = 8),
      axis.title.y = element_text(size = 8),
      axis.text.x  = element_text(size = 7),
      axis.text.y  = element_text(size = 7),
      title        = element_text(size = 7),
      legend.text  = element_text(size = 8)
    )
}

# Combine histograms from all Healthy samples
ggarrange(plotlist = hist.ls,
          ncol = 3,
          nrow = 7)

# Radar plot (exploratory / example visualization) --------
# NOTE:
# The following code is exploratory and demonstrates the use of
# radar charts for multivariate visualization. It is not directly
# used in the main analyses reported in the manuscript.

install.packages("fmsb")
library(fmsb)

# Example data for radar chart visualization
data <- as.data.frame(matrix(sample(2:20, 10, replace = TRUE), ncol = 10))
colnames(data) <- c(
  "math",
  "english",
  "biology",
  "music",
  "R-coding",
  "data-viz",
  "french",
  "physic",
  "statistic",
  "sport"
)

# Add maximum and minimum reference rows (required by fmsb)
data <- rbind(rep(20, 10), rep(0, 10), data)

# Radar chart visualization
radarchart(
  data,
  axistype = 1,
  seg = 4,
  pcol = rgb(0.2, 0.5, 0.5, 0.9),
  pfcol = rgb(0.2, 0.5, 0.5, 0.5),
  plwd = 4,
  cglcol = "grey",
  cglty = 1,
  axislabcol = "grey",
  caxislabels = seq(0, 20, 5),
  cglwd = 0.8,
  vlcex = 0.8
)

# Another example radar chart
set.seed(99)
data <- as.data.frame(matrix(sample(0:20, 15, replace = FALSE), ncol = 5))
colnames(data) <- c("math", "english", "biology", "music", "R-coding")
rownames(data) <- paste("mister", letters[1:3], sep = "-")

data <- rbind(rep(20, 5), rep(0, 5), data)
radarchart(data)

# Expression of MYC / macrophage M2-related marker proteins ------

# Load expression matrix
load(file = "D:/Proteomics/Normal/NormalPrj/RData/Healthy_NAT_Tumor.noCorrected.High.Log2.center.20240616.RData")
# Object: Healthy_NAT_Tumor.Log2.center

# Load protein-to-gene mapping table
load(file = "D:/Proteomics/ESCC137/RData/Protein_Gene.RData")

# Load differential expression results
load(file = "D:/Proteomics/Normal/NormalPrj/RData/Diff.H_NAT_T.noRUV2.High.20240614.RData")

# Select target proteins based on gene symbols
target = Protein_Gene[Protein_Gene[, "Gene"] == "SCARB1", "Protein"]
target = Protein_Gene[Protein_Gene[, "Gene"] == "ALOX15", "Protein"]
target = Protein_Gene[Protein_Gene[, "Gene"] == "MRC1", "Protein"]
target = Protein_Gene[Protein_Gene[, "Gene"] == "TGFB1", "Protein"]

# Inspect expression levels and differential statistics
Healthy_NAT_Tumor.Log2.center[target, ]
Tumor_NAT[target, ]
NonTumor_Healthy[target, ]


#***** Pooled reference (TMT 131C) quality control and PCA analysis ***** -----
setwd("D:/Proteomics")

library(ggplot2)
library(ggsci)
library(dplyr)
library(tidyr)

## 1. Read TMT batch files and extract pooled reference (131C) -----

## Example: ESCC-TMT-1
ESCC_TMT_1_csv <- read.csv(
  file = paste0(getwd(), "/ESCC-TMT/ESCC-TMT-1.csv"),
  stringsAsFactors = FALSE,
  check.names = FALSE
)
ESCC_TMT_1_131C <- ESCC_TMT_1_csv[, "Abundances (Grouped): 131C"]
names(ESCC_TMT_1_131C) <- ESCC_TMT_1_csv[, "Accession"]

## ESCC-TMT-2
ESCC_TMT_2_csv <- read.csv(
  file = paste0(getwd(), "/ESCC-TMT/ESCC-TMT-2.csv"),
  stringsAsFactors = FALSE,
  check.names = FALSE
)
ESCC_TMT_2_131C <- ESCC_TMT_2_csv[, "Abundances (Grouped): 131C"]
names(ESCC_TMT_2_131C) <- ESCC_TMT_2_csv[, "Accession"]

## ESCC-TMT-3
ESCC_TMT_3_csv <- read.csv(
  file = paste0(getwd(), "/ESCC-TMT/ESCC-TMT-3.csv"),
  stringsAsFactors = FALSE,
  check.names = FALSE
)
ESCC_TMT_3_131C <- ESCC_TMT_3_csv[, "Abundances (Grouped): 131C"]
names(ESCC_TMT_3_131C) <- ESCC_TMT_3_csv[, "Accession"]

## ESCC-TMT-4
ESCC_TMT_4_csv <- read.csv(
  file = paste0(getwd(), "/ESCC-TMT/ESCC-TMT-4.csv"),
  stringsAsFactors = FALSE,
  check.names = FALSE
)
ESCC_TMT_4_131C <- ESCC_TMT_4_csv[, "Abundances (Grouped): 131C"]
names(ESCC_TMT_4_131C) <- ESCC_TMT_4_csv[, "Accession"]

## NOTE:
## TMT batches 5 and 6 were not included; numbering follows experimental design

#=================== load ESCC-TMT-7.xlsx
ESCC_TMT_7_csv <- read.csv(
  file = paste(getwd(), "/ESCC-TMT/ESCC-TMT-7.csv", sep = ""),
  stringsAsFactors = FALSE,
  check.names = FALSE
)
ESCC_TMT_7_131C <- ESCC_TMT_7_csv[, "Abundances (Grouped): 131C"]
names(ESCC_TMT_7_131C) = ESCC_TMT_7_csv[, "Accession"]


#=================== load ESCC-TMT-8.xlsx
ESCC_TMT_8_csv <- read.csv(
  file = paste(getwd(), "/ESCC-TMT/ESCC-TMT-8.csv", sep = ""),
  stringsAsFactors = FALSE,
  check.names = FALSE
)
ESCC_TMT_8_131C <- ESCC_TMT_8_csv[, "Abundances (Grouped): 131C"]
names(ESCC_TMT_8_131C) = ESCC_TMT_8_csv[, "Accession"]

#=================== load ESCC-TMT-9.xlsx
ESCC_TMT_9_csv <- read.csv(
  file = paste(getwd(), "/ESCC-TMT/ESCC-TMT-9.csv", sep = ""),
  stringsAsFactors = FALSE,
  check.names = FALSE
)
ESCC_TMT_9_131C <- ESCC_TMT_9_csv[, "Abundances (Grouped): 131C"]
names(ESCC_TMT_9_131C) = ESCC_TMT_9_csv[, "Accession"]


#=================== load ESCC-TMT-10.xlsx
ESCC_TMT_10_csv <- read.csv(
  file = paste(getwd(), "/ESCC-TMT/ESCC-TMT-10.csv", sep = ""),
  stringsAsFactors = FALSE,
  check.names = FALSE
)
ESCC_TMT_10_131C <- ESCC_TMT_10_csv[, "Abundances (Grouped): 131C"]
names(ESCC_TMT_10_131C) = ESCC_TMT_10_csv[, "Accession"]


#=================== load ESCC-TMT-11.xlsx
ESCC_TMT_11_csv <- read.csv(
  file = paste(getwd(), "/ESCC-TMT/ESCC-TMT-11.csv", sep = ""),
  stringsAsFactors = FALSE,
  check.names = FALSE
)
ESCC_TMT_11_131C <- ESCC_TMT_11_csv[, "Abundances (Grouped): 131C"]
names(ESCC_TMT_11_131C) = ESCC_TMT_11_csv[, "Accession"]


#=================== load ESCC-TMT-12.xlsx
ESCC_TMT_12_csv <- read.csv(
  file = paste(getwd(), "/ESCC-TMT/ESCC-TMT-12.csv", sep = ""),
  stringsAsFactors = FALSE,
  check.names = FALSE
)
ESCC_TMT_12_131C <- ESCC_TMT_12_csv[, "Abundances (Grouped): 131C"]
names(ESCC_TMT_12_131C) = ESCC_TMT_12_csv[, "Accession"]


#=================== load ESCC-TMT-13.xlsx
ESCC_TMT_13_csv <- read.csv(
  file = paste(getwd(), "/ESCC-TMT/ESCC-TMT-13.csv", sep = ""),
  stringsAsFactors = FALSE,
  check.names = FALSE
)
ESCC_TMT_13_131C <- ESCC_TMT_13_csv[, "Abundances (Grouped): 131C"]
names(ESCC_TMT_13_131C) = ESCC_TMT_13_csv[, "Accession"]


#=================== load ESCC-TMT-14.xlsx
ESCC_TMT_14_csv <- read.csv(
  file = paste(getwd(), "/ESCC-TMT/ESCC-TMT-14.csv", sep = ""),
  stringsAsFactors = FALSE,
  check.names = FALSE
)
ESCC_TMT_14_131C <- ESCC_TMT_14_csv[, "Abundances (Grouped): 131C"]
names(ESCC_TMT_14_131C) = ESCC_TMT_14_csv[, "Accession"]


#=================== load ESCC-TMT-15.xlsx
ESCC_TMT_15_csv <- read.csv(
  file = paste(getwd(), "/ESCC-TMT/ESCC-TMT-15.csv", sep = ""),
  stringsAsFactors = FALSE,
  check.names = FALSE
)
ESCC_TMT_15_131C <- ESCC_TMT_15_csv[, "Abundances (Grouped): 131C"]
names(ESCC_TMT_15_131C) = ESCC_TMT_15_csv[, "Accession"]


#=================== load ESCC-TMT-16.xlsx
ESCC_TMT_16_csv <- read.csv(
  file = paste(getwd(), "/ESCC-TMT/ESCC-TMT-16.csv", sep = ""),
  stringsAsFactors = FALSE,
  check.names = FALSE
)
ESCC_TMT_16_131C <- ESCC_TMT_16_csv[, "Abundances (Grouped): 131C"]
names(ESCC_TMT_16_131C) = ESCC_TMT_16_csv[, "Accession"]


#=================== load ESCC-TMT-17.xlsx
ESCC_TMT_17_csv <- read.csv(
  file = paste(getwd(), "/ESCC-TMT/ESCC-TMT-17.csv", sep = ""),
  stringsAsFactors = FALSE,
  check.names = FALSE
)
ESCC_TMT_17_131C <- ESCC_TMT_17_csv[, "Abundances (Grouped): 131C"]
names(ESCC_TMT_17_131C) = ESCC_TMT_17_csv[, "Accession"]


#=================== load ESCC-TMT-18.xlsx
ESCC_TMT_18_csv <- read.csv(
  file = paste(getwd(), "/ESCC-TMT/ESCC-TMT-18.csv", sep = ""),
  stringsAsFactors = FALSE,
  check.names = FALSE
)
ESCC_TMT_18_131C <- ESCC_TMT_18_csv[, "Abundances (Grouped): 131C"]
names(ESCC_TMT_18_131C) = ESCC_TMT_18_csv[, "Accession"]


#=================== load ESCC-TMT-19.xlsx
ESCC_TMT_19_csv <- read.csv(
  file = paste(getwd(), "/ESCC-TMT/ESCC-TMT-19.csv", sep = ""),
  stringsAsFactors = FALSE,
  check.names = FALSE
)
ESCC_TMT_19_131C <- ESCC_TMT_19_csv[, "Abundances (Grouped): 131C"]
names(ESCC_TMT_19_131C) = ESCC_TMT_19_csv[, "Accession"]


#=================== load ESCC-TMT-20.xlsx
ESCC_TMT_20_csv <- read.csv(
  file = paste(getwd(), "/ESCC-TMT/ESCC-TMT-20.csv", sep = ""),
  stringsAsFactors = FALSE,
  check.names = FALSE
)
ESCC_TMT_20_131C <- ESCC_TMT_20_csv[, "Abundances (Grouped): 131C"]
names(ESCC_TMT_20_131C) = ESCC_TMT_20_csv[, "Accession"]


#=================== load ESCC-TMT-21.xlsx
ESCC_TMT_21_csv <- read.csv(
  file = paste(getwd(), "/ESCC-TMT/ESCC-TMT-21.csv", sep = ""),
  stringsAsFactors = FALSE,
  check.names = FALSE
)
ESCC_TMT_21_131C <- ESCC_TMT_21_csv[, "Abundances (Grouped): 131C"]
names(ESCC_TMT_21_131C) = ESCC_TMT_21_csv[, "Accession"]


#=================== load ESCC-TMT-22.xlsx
ESCC_TMT_22_csv <- read.csv(
  file = paste(getwd(), "/ESCC-TMT/ESCC-TMT-22.csv", sep = ""),
  stringsAsFactors = FALSE,
  check.names = FALSE
)
ESCC_TMT_22_131C <- ESCC_TMT_22_csv[, "Abundances (Grouped): 131C"]
names(ESCC_TMT_22_131C) = ESCC_TMT_22_csv[, "Accession"]


#=================== load ESCC-TMT-23.xlsx
ESCC_TMT_23_csv <- read.csv(
  file = paste(getwd(), "/ESCC-TMT/ESCC-TMT-23.csv", sep = ""),
  stringsAsFactors = FALSE,
  check.names = FALSE
)
ESCC_TMT_23_131C <- ESCC_TMT_23_csv[, "Abundances (Grouped): 131C"]
names(ESCC_TMT_23_131C) = ESCC_TMT_23_csv[, "Accession"]


#=================== load ESCC-TMT-24.xlsx
ESCC_TMT_24_csv <- read.csv(
  file = paste(getwd(), "/ESCC-TMT/ESCC-TMT-24.csv", sep = ""),
  stringsAsFactors = FALSE,
  check.names = FALSE
)
ESCC_TMT_24_131C <- ESCC_TMT_24_csv[, "Abundances (Grouped): 131C"]
names(ESCC_TMT_24_131C) = ESCC_TMT_24_csv[, "Accession"]


#=================== load ESCC-TMT-25.xlsx
ESCC_TMT_25_csv <- read.csv(
  file = paste(getwd(), "/ESCC-TMT/ESCC-TMT-25.csv", sep = ""),
  stringsAsFactors = FALSE,
  check.names = FALSE
)
ESCC_TMT_25_131C <- ESCC_TMT_25_csv[, "Abundances (Grouped): 131C"]
names(ESCC_TMT_25_131C) = ESCC_TMT_25_csv[, "Accession"]


#=================== load ESCC-TMT-26.xlsx
ESCC_TMT_26_csv <- read.csv(
  file = paste(getwd(), "/ESCC-TMT/ESCC-TMT-26.csv", sep = ""),
  stringsAsFactors = FALSE,
  check.names = FALSE
)
ESCC_TMT_26_131C <- ESCC_TMT_26_csv[, "Abundances (Grouped): 131C"]
names(ESCC_TMT_26_131C) = ESCC_TMT_26_csv[, "Accession"]


#=================== load ESCC-TMT-27.xlsx
ESCC_TMT_27_csv <- read.csv(
  file = paste(getwd(), "/ESCC-TMT/ESCC-TMT-27.csv", sep = ""),
  stringsAsFactors = FALSE,
  check.names = FALSE
)
ESCC_TMT_27_131C <- ESCC_TMT_27_csv[, "Abundances (Grouped): 131C"]
names(ESCC_TMT_27_131C) = ESCC_TMT_27_csv[, "Accession"]


# Read Healthy pooled reference batches
ESCC_NORMAL_TMT_1_csv <- read.csv(
  file = paste0(getwd(), "/ESCC-TMT-Normal/ESCC-NORMAL-TMT-1.csv"),
  stringsAsFactors = FALSE,
  check.names = FALSE
)
ESCC_NORMAL_TMT_1_131C <- ESCC_NORMAL_TMT_1_csv[, "Abundances (Grouped): 131C"]
names(ESCC_NORMAL_TMT_1_131C) <- ESCC_NORMAL_TMT_1_csv[, "Accession"]

ESCC_NORMAL_TMT_2_csv <- read.csv(
  file = paste0(getwd(), "/ESCC-TMT-Normal/ESCC-NORMAL-TMT-2.csv"),
  stringsAsFactors = FALSE,
  check.names = FALSE
)
ESCC_NORMAL_TMT_2_131C <- ESCC_NORMAL_TMT_2_csv[, "Abundances (Grouped): 131C"]
names(ESCC_NORMAL_TMT_2_131C) <- ESCC_NORMAL_TMT_2_csv[, "Accession"]

##2. Assemble reference lists and reference matrix -----

## Case TMT batches (B1–B25)
ref_list_case <- list(
  B1  = ESCC_TMT_1_131C,
  B2  = ESCC_TMT_2_131C,
  B3  = ESCC_TMT_3_131C,
  B4  = ESCC_TMT_4_131C,
  B5  = ESCC_TMT_7_131C,
  B6  = ESCC_TMT_8_131C,
  B7  = ESCC_TMT_9_131C,
  B8  = ESCC_TMT_10_131C,
  B9  = ESCC_TMT_11_131C,
  B10 = ESCC_TMT_12_131C,
  B11 = ESCC_TMT_13_131C,
  B12 = ESCC_TMT_14_131C,
  B13 = ESCC_TMT_15_131C,
  B14 = ESCC_TMT_16_131C,
  B15 = ESCC_TMT_17_131C,
  B16 = ESCC_TMT_18_131C,
  B17 = ESCC_TMT_19_131C,
  B18 = ESCC_TMT_20_131C,
  B19 = ESCC_TMT_21_131C,
  B20 = ESCC_TMT_22_131C,
  B21 = ESCC_TMT_23_131C,
  B22 = ESCC_TMT_24_131C,
  B23 = ESCC_TMT_25_131C,
  B24 = ESCC_TMT_26_131C,
  B25 = ESCC_TMT_27_131C
)

## Healthy batches (kept as independent sources)
ref_list_normal <- list(Healthy1 = ESCC_NORMAL_TMT_1_131C, Healthy2 = ESCC_NORMAL_TMT_2_131C)

## Merge all reference batches
ref_list_all <- c(ref_list_case, ref_list_normal)

## Union of all quantified proteins
all_proteins <- Reduce(union, lapply(ref_list_all, names))

## Construct reference matrix: rows = proteins, columns = batches
ref_mat <- sapply(ref_list_all, function(v) {
  x <- rep(NA_real_, length(all_proteins))
  names(x) <- all_proteins
  x[names(v)] <- as.numeric(v)
  x
})

ref_mat <- as.matrix(ref_mat)
rownames(ref_mat) <- all_proteins

## 3.  Distribution of pooled reference across batches -----

df_ref <- as.data.frame(ref_mat) |>
  tibble::rownames_to_column("Accession") |>
  pivot_longer(-Accession, names_to = "Batch", values_to = "Intensity") |>
  filter(!is.na(Intensity)) |>
  mutate(log2_int = log2(Intensity + 1))

ggplot(df_ref, aes(x = Batch, y = log2_int)) +
  geom_boxplot(outlier.size = 0.3) +
  theme_bw(base_size = 11) +
  theme(axis.text.x = element_text(angle = 60, hjust = 1)) +
  labs(title = "Distribution of pooled reference (131C) across TMT batches", x = NULL, y = "log2(reference intensity + 1)")

ref_mat_27 <- ref_mat[, c(paste0("B", 1:25), "Healthy1", "Healthy2")]

## Keep proteins quantified in all 27 batches
keep_all27 <- rowSums(!is.na(ref_mat_27)) == ncol(ref_mat_27)

table(keep_all27)

df_ref_all27 <- as.data.frame(ref_mat_27[keep_all27, ]) |>
  tibble::rownames_to_column("Accession") |>
  pivot_longer(-Accession, names_to = "Batch", values_to = "Intensity") |>
  mutate(log2_int = log2(Intensity + 1))

ggplot(df_ref_all27, aes(x = Batch, y = log2_int)) +
  geom_boxplot(outlier.size = 0.3) +
  theme_bw(base_size = 11) +
  theme(axis.text.x = element_text(angle = 60, hjust = 1)) +
  labs(title = "Reference (131C) distribution using proteins quantified in all 27 batches", x = NULL, y = "log2(reference intensity + 1)")

## 4. Batch-wise median shift of pooled reference ------
batch_median_all27 <- apply(log2(ref_mat_27[keep_all27, ] + 1), 2, median, na.rm = TRUE)

round(batch_median_all27 - median(batch_median_all27), 3)
range(batch_median_all27 - median(batch_median_all27))
## Expected range: approximately [-0.10, +0.08]

df_med <- data.frame(
  Batch = names(batch_median_all27),
  MedianShift = batch_median_all27 - median(batch_median_all27)
)

ggplot(df_med, aes(x = Batch, y = MedianShift)) +
  geom_hline(yintercept = 0,
             linetype = "dashed",
             color = "grey50") +
  geom_point(size = 2) +
  theme_bw(base_size = 11) +
  theme(axis.text.x = element_text(angle = 60, hjust = 1)) +
  labs(title = "Batch-wise median deviation of reference channel", x = NULL, y = "Median shift (log2 scale)")
