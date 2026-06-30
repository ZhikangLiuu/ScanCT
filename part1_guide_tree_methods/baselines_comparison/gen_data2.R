library(dplyr)
library(caret)

selected_features<- list()
selected_features[["Mononuclear"]] <- c("ASDC","DC1", "DC2", "DC3", "DC_prolif",   "pDC", 
"C1_CD16_mono", "CD14_mono", "CD16_mono", "CD83_CD14_mono", "Mono_prolif",
"Platelets", 
"HSC_CD38neg", "HSC_CD38pos",  "HSC_erythroid", "HSC_MK",  "HSC_myeloid", "HSC_prolif",
"NK_16hi", "NK_56hi", "NK_prolif")

selected_features[["T"]] <- c("CD4.CM", "CD4.EM", "CD4.IL22", "CD4.Naive", "CD4.Prolif", "CD4.Tfh", "CD4.Th1", "CD4.Th17", "CD4.Th2",
"CD8.EM", "CD8.Naive", "CD8.Prolif", "CD8.TE", 
"NKT", "Treg", "gdT", "MAIT", 
"ILC1_3", "ILC2")

selected_features[["B"]] <- c("B_exhausted", "B_immature", "B_malignant", "B_naive", "B_non-switched_memory", "B_switched_memory", 
"Plasma_cell_IgA", "Plasma_cell_IgG", "Plasma_cell_IgM", "Plasmablast")

selected_features[["CD4T"]] <- c("CD4.CM", "CD4.EM", "CD4.IL22", "CD4.Naive", "CD4.Prolif", "CD4.Tfh", "CD4.Th1", "CD4.Th17", "CD4.Th2")

selected_features[["CD8T"]] <- c("CD8.EM", "CD8.Naive", "CD8.Prolif", "CD8.TE")


remove_features <- list()
remove_features[["CD4T"]] <- c( "MTRNR2L8", "MTRNR2L12","MT-ND6", "MT-CO3", "MT-CYB","CD3_adt","CD4_adt")
remove_features[["CD8T"]] <- c("MTRNR2L8", "MTRNR2L12","MT-ND6", "MT-CO3", "MT-CYB","CD3_adt","CD8_adt")
remove_features[["Mononuclear"]] <- c("MTRNR2L8", "MTRNR2L12","MT-ND6", "MT-CO3", "MT-CYB","CD14_adt")
remove_features[["T"]] <- c("MTRNR2L8", "MTRNR2L12","MT-ND6", "MT-CO3", "MT-CYB")
remove_features[["B"]] <-c("MTRNR2L8", "MTRNR2L12","MT-ND6", "MT-CO3", "MT-CYB","CD20_adt","CD19_adt")


# Create output directory if it doesn't exist
output_dir <- "87sub5000"
if (!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE)
}

# Load data
data <- readRDS("res_norm_binary_VarGene2500Bipeak87SubSample5000_ADTnorm_sample_manualtuning_COVID19.rds")
yn <- factor(data$CZI_Status_on_day_collection_summary, 
             levels = c("Healthy", "Asymptomatic", "Mild", "Moderate", "Severe", "Critical"), 
             labels = 0:5)
features <- c("Sex","Age_interval","full_clustering")
c_idx <- which(colnames(data) %in% features)
c_factors <- data[c_idx]
idx = which(colnames(data) %in% "sample_id")
data <- data[, -(idx:ncol(data))]
data <- bind_cols(yn, data)
data <- bind_cols(data, c_factors)
colnames(data)[1] <- "Y"

# Function to write DSC file
write_dsc <- function(data, savefile, dscfile) {
  role <- ifelse(sapply(data, class) == 'numeric', 's', 'c')
  # 'n' means numeric, 'c' means categorical
  role['Y'] <- 'd'
  write(paste0('"', basename(savefile), '"\nNA\n2'), file = dscfile)
  role_table <- data.frame(1:length(role), names(role), role)
  write.table(role_table, file = dscfile, row.names = FALSE, col.names = FALSE, append = TRUE)
}

# Process each cell subtype
for (subtype_name in c("B")) {#names(selected_features)
  cat("Processing subtype:", subtype_name, "\n")
  
  # Filter data for this subtype
  current_features <- selected_features[[subtype_name]]
  subtype_data <- subset(data, full_clustering %in% current_features)
  
  if (nrow(subtype_data) == 0) {
    cat("No data for subtype:", subtype_name, ", skipping...\n")
    next
  }
  
  cat("Number of cells in", subtype_name, ":", nrow(subtype_data), "\n")
  
  # Remove the features specified in remove_features for this subtype
  if (subtype_name %in% names(remove_features)) {
    features_to_remove <- remove_features[[subtype_name]]
    # Find which of the features to remove are actually in the dataset
    cols_to_remove <- which(names(subtype_data) %in% features_to_remove)
    
    if (length(cols_to_remove) > 0) {
      cat("Removing", length(cols_to_remove), "features for", subtype_name, ":\n")
      cat(paste(names(subtype_data)[cols_to_remove], collapse=", "), "\n")
      subtype_data <- subtype_data[, -cols_to_remove]
    } else {
      cat("No features to remove found in the dataset for", subtype_name, "\n")
    }
  }
  
  # Create subtype directory
  subtype_dir <- file.path(output_dir, subtype_name)
  if (!dir.exists(subtype_dir)) {
    dir.create(subtype_dir, recursive = TRUE)
  }
  
  # G1: Healthy (0) vs Non-healthy (1)
  subset_data <- subtype_data
  subset_data$Y[subset_data$Y != 0] <- 1
  subset_data$Y <- as.numeric(as.character(subset_data$Y))
  print(table(subset_data$Y))
  # Consistent encoding: 0 for male, 1 for female
  subset_data$Sex <- as.numeric(factor(subset_data$Sex, levels = c("Male", "Female"))) - 1
  subset_data$Age_interval <- ifelse(subset_data$Age_interval %in% c("(20, 29]", "(30, 39]", "(40, 49]", 
                                                                "(50, 59]", "(60, 69]"), 0, 1)
  
  subset_data$Age_interval <- as.numeric(subset_data$Age_interval)
  
  cat("\\n--- Distribution for G1, subtype:", subtype_name, "---\\n")
  cat("Sex distribution (0=Male, 1=Female):\\n")
  print(table(subset_data$Sex, useNA = "ifany"))
  cat("Age_interval distribution (numeric mapping of categories):\\n")
  print(table(subset_data$Age_interval, useNA = "ifany"))
  cat("------------------------------------------\\n")

  # Create G1 directory
  g1_dir <- file.path(subtype_dir, "G1")
  if (!dir.exists(g1_dir)) {
    dir.create(g1_dir, recursive = TRUE)
  }
  
  savefile <- file.path(g1_dir, "G1heal0_nonheal1.csv")
  dscfile <- file.path(g1_dir, "G1.dsc")
  write_dsc(subset_data, savefile = savefile, dscfile = dscfile)
  write.csv(subset_data, savefile, row.names = FALSE)
  cat("G1 saved for", subtype_name, "\n")

  # G2: Healthy (0) vs Asymptomatic+Mild (1)
  subset_data <- subset(subtype_data, Y == 0 | Y == 1 | Y == 2)
  subset_data$Y[subset_data$Y != 0] <- 1
  subset_data$Y <- as.numeric(as.character(subset_data$Y))
  # Consistent encoding: 0 for male, 1 for female
  subset_data$Sex <- as.numeric(factor(subset_data$Sex, levels = c("Male", "Female"))) - 1
  subset_data$Age_interval <- ifelse(subset_data$Age_interval %in% c("(20, 29]", "(30, 39]", "(40, 49]", 
                                                                "(50, 59]", "(60, 69]"), 0, 1)
  subset_data$Age_interval <- as.numeric(subset_data$Age_interval)
  
  cat("\\n--- Distribution for G2, subtype:", subtype_name, "---\\n")
  cat("Sex distribution (0=Male, 1=Female):\\n")
  print(table(subset_data$Sex, useNA = "ifany"))
  cat("Age_interval distribution (numeric mapping of categories):\\n")
  print(table(subset_data$Age_interval, useNA = "ifany"))
  cat("------------------------------------------\\n")

  # Create G2 directory
  g2_dir <- file.path(subtype_dir, "G2")
  if (!dir.exists(g2_dir)) {
    dir.create(g2_dir, recursive = TRUE)
  }
  
  savefile <- file.path(g2_dir, "G2heal0_asy+mil1.csv")
  dscfile <- file.path(g2_dir, "G2.dsc")
  write_dsc(subset_data, savefile = savefile, dscfile = dscfile)
  write.csv(subset_data, savefile, row.names = FALSE)
  cat("G2 saved for", subtype_name, "\n")
  
  # G3: Healthy (0) vs Critical+Severe (1)
  subset_data <- subset(subtype_data, Y == 0 | Y == 4 | Y == 5)
  subset_data$Y[subset_data$Y != 0] <- 1
  subset_data$Y <- as.numeric(as.character(subset_data$Y))
  print(table(subset_data$Y))
  # Consistent encoding: 0 for male, 1 for female
  subset_data$Sex <- as.numeric(factor(subset_data$Sex, levels = c("Male", "Female"))) - 1
  subset_data$Age_interval <- ifelse(subset_data$Age_interval %in% c("(20, 29]", "(30, 39]", "(40, 49]", 
                                                                "(50, 59]", "(60, 69]"), 0, 1)
  subset_data$Age_interval <- as.numeric(subset_data$Age_interval)
  
  cat("\\n--- Distribution for G3, subtype:", subtype_name, "---\\n")
  cat("Sex distribution (0=Male, 1=Female):\\n")
  print(table(subset_data$Sex, useNA = "ifany"))
  cat("Age_interval distribution (numeric mapping of categories):\\n")
  print(table(subset_data$Age_interval, useNA = "ifany"))
  cat("------------------------------------------\\n")

  # Create G3 directory
  g3_dir <- file.path(subtype_dir, "G3")
  if (!dir.exists(g3_dir)) {
    dir.create(g3_dir, recursive = TRUE)
  }
  
  savefile <- file.path(g3_dir, "G3heal0_cri+sev1.csv")
  dscfile <- file.path(g3_dir, "G3.dsc")
  write_dsc(subset_data, savefile = savefile, dscfile = dscfile)
  write.csv(subset_data, savefile, row.names = FALSE)
  cat("G3 saved for", subtype_name, "\n")
  
  # G4: Healthy (0) vs Asymptomatic+Mild (1) vs Critical+Severe (2)
  subset_data <- subset(subtype_data, Y == 0 | Y == 1 | Y == 2 | Y == 4 | Y == 5)
  subset_data$Y[subset_data$Y == 1 | subset_data$Y == 2] <- 1
  subset_data$Y[subset_data$Y == 4 | subset_data$Y == 5] <- 2
  subset_data$Y <- as.numeric(as.character(subset_data$Y))
  # Consistent encoding: 0 for male, 1 for female
  subset_data$Sex <- as.numeric(factor(subset_data$Sex, levels = c("Male", "Female"))) - 1
  subset_data$Age_interval <- ifelse(subset_data$Age_interval %in% c("(20, 29]", "(30, 39]", "(40, 49]", 
                                                                "(50, 59]", "(60, 69]"), 0, 1)
  subset_data$Age_interval <- as.numeric(subset_data$Age_interval)
  
  cat("\\n--- Distribution for G4, subtype:", subtype_name, "---\\n")
  cat("Sex distribution (0=Male, 1=Female):\\n")
  print(table(subset_data$Sex, useNA = "ifany"))
  cat("Age_interval distribution (numeric mapping of categories):\\n")
  print(table(subset_data$Age_interval, useNA = "ifany"))
  cat("------------------------------------------\\n")

  # Create G4 directory
  g4_dir <- file.path(subtype_dir, "G4")
  if (!dir.exists(g4_dir)) {
    dir.create(g4_dir, recursive = TRUE)
  }
  
  savefile <- file.path(g4_dir, "G4heal0_asy+mil1_cri+sev2.csv")
  dscfile <- file.path(g4_dir, "G4.dsc")
  write_dsc(subset_data, savefile = savefile, dscfile = dscfile)
  write.csv(subset_data, savefile, row.names = FALSE)
  cat("G4 saved for", subtype_name, "\n")
}

cat("All subtypes processed successfully!\n")
