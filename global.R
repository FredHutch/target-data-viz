######### Loading packages
library(tidyverse)
library(shiny)
library(shinyalert)
library(shinydashboard)
library(shinythemes)
library(shinyWidgets)
library(shinyjs)
library(shinyBS)
library(data.table)
library(DT)
library(viridis)
library(viridisLite)
library(ggplot2)
library(plotly)
library(fst)
library(ComplexHeatmap)
library(survival)
library(survminer)
library(ggsurvfit)
library(biomaRt)
library(GenomicRanges)
#library(webshot2)

#library(RSelenium)
#library(netstat)

# https://rstudio.github.io/bslib/articles/bslib.html#bootswatch New themes package to check out

######### Cohort registry (add new datasets there)
source("cohorts.R")

######### Loading modules
source("waterfallPlot_module.R")
source("time_module.R")
source("kaplanMeierPlot_module.R")
#source("degTable_module.R")
source("methylation_module.R")
source("geneExpressors_module.R")
#source("heatmap_module.R")
source("HPA_module.R")
source("oncoprint_module.R")
#source("classification_module.R")
source("cancerModule.R")

######### Loading external data
# PLEASE NOTE: Large expression datasets required for this app to function are *not* stored in the Github repo,
# as the filesizes are >1 GB. To access the expression data & run this app on your local machine, 
# the appropriate "data" directory will need to be copied down from our AWS S3 bucket to replace the "data" folder in the local repo.
# When pushing/pulling back to Github, the "data" folder in this repo will be ignored! 
# To modify the data used by this app, the Shiny app "data" object in S3 must be modified. Changes to the
# local "data" folder accessed by the Shiny scripts will NOT affect the web version of the app.

readData <- function(x) {
  
  # Expression matrices + clinical data for every cohort (see cohorts.R)
  load_cohorts()

  # Extra matrix not tied to a cohort in the app
  target_expData37 <<- readRDS("data/mRNA/TARGET_RBD_Dx_AML_ExpressionData_TPM_filt4dupGenes_with_cellLines_CD34posNBM_DSAML_MPN_GRCh37_10.16.2020_FinalforShiny.RDS")
  #leuce_expData <<- readRDS("data/mRNA/Leucegene_expression_data_TPM_v3.RDS")
  
  # miRNA expression matrices (for TARGET dataset only)
  load("data/miRNA/TARGET_AML_AAML1031_expn_matrix_mimat_norm_miRNA_RPM_01.07.2019_FinalforShiny.RData", .GlobalEnv)
  miRmapping <<- read.csv("data/miRNA/hsa_gff3_IDMap.csv")

  # Misc accessory files
  load("data/ADC_and_CARTcell_Targets_Database_ADCReview_clinicaltrialsGov_FinalforShiny.RData", .GlobalEnv)
  load("data/DEGs/TARGET_AML_vs_NBM_and_Others_Ribodepleted_DEGs_per_Group_GRCh37_12.18.2020_FinalforShiny.RData", .GlobalEnv)
  deColKey <<- read.csv("data/Limma_Column_Descriptions.csv")
  colMapping <<- read.csv("data/Dataset_Column_Mapping_File.csv", check.names = F, na.strings = "")
  aml_restricted_genelist <<- read.csv("data/aml_restricted_genelist.csv")
  transmembrane_genelist <<- read.csv("data/transmembraneprot.csv")
  
  immdata <<- read.fst("data/hpa/rna_immune_cell_sample.fst") #the HPA data
  all_genes <<- readRDS("data/hpa/all_genes.RDS") #a list of genes from both of the datasets for autocorrection
  subloc <<- read.fst("data/hpa/subcellular_location.fst") 
  protein <<- read.fst("data/hpa/tissue_data.fst")
  
  # for the classification module
  # classification <<- read.csv("data/classification.csv")
  # km_cde <<- read.csv("data/km_updated_1_29_24.csv")

  # tcga_cancer <<- readRDS("data/concat_gtex_tcga_data.RDS")
  # tcga_csv <<- read.csv("data/listforcancers_bothlocat_10in90_final.csv")
  # gtex_tcga_combined <<- readRDS("data/concatenated_for_comparison_tcga_gtex.RDS")
  #tcga_newcsv <<- readRDS("data/tcga_expression_matrix.rds")
  tcga_newcsv <<- readRDS("data/gtex_tcga/tcga_concatenated_full.rds")
  tcga_manifest <<- read.csv("data/gtex_tcga/tcga_manifest.csv")
  
  gtex_csv <<- readRDS("data/gtex_tcga/gtex_concatenated_full.rds")
  gtex_manifest <<- read.csv("data/gtex_tcga/gtex_manifest.csv")
  gtex_manifest$Tissue <- gsub("(^|[[:space:]])([[:alpha:]])", "\\1\\U\\2", gtex_manifest$Tissue, perl=TRUE)
  
  ## For the methylation module
  bvals <<- readRDS("data/bvals.RDS")
  epic_anno <<- readRDS("data/epic_anno.RDS")
}

testing <- FALSE

if (identical(testing, TRUE)) {
  print("Testing mode - Data already in environment")
} else if (exists("target_expData38")) {
  print("Data already exists in the environment")
} else {
  readData()
}
check_cohorts(colMapping)

####### Misc global functions & files
`%then%` <- function(a, b) {
  if (is.null(a)) b else a
}

bs <- 16 # Base font size for figures
# Built from the registry; kept in case other code refers to it
dataset_choices <- setNames(lapply(DISEASES, cohort_choices), DISEASES)
dataset_choices <- setNames(dataset_choices, replace(tolower(DISEASES), DISEASES == "BALL", "all"))
