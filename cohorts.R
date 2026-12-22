# ============================================================================
# COHORT REGISTRY: the one place that describes each dataset in the app.
#
# TO ADD A COHORT:
#   1. Put its files in data/
#   2. Add one add_cohort() block below
#   3. Add a column to data/Dataset_Column_Mapping_File.csv named exactly like `id`
# check_cohorts() runs at startup and tells you if something is missing.
#
# The order here is the order shown in the app. The first cohort listed for a
# disease is the one selected by default.
# ============================================================================

COHORTS <- list()

# One data object: `name` is the variable it is loaded into, `file` is its path.
# (.csv and .rds create `name`; an .RData file must already contain `name`.)
src <- function(name, file) list(name = name, file = file)

add_cohort <- function(id, disease, expr, clin, label = id, levels = list()) {
  COHORTS[[id]] <<- list(label = label, disease = disease,
                         expr = expr, clin = clin, levels = levels)
}

# Shared category orders
AGE_PEDS  <- c("Less than 3 years", "Between 3 and 5 years", "Between 5 and 10 years",
               "Between 10 and 18 years", "Greater than 18 years", "Unknown")
AGE_ADULT <- c("Between 18 and 40 years", "Between 40 and 60 years", "Greater than 60 years")
AGE_MLL   <- c("Less than 40", "40-65", "Greater than 65", "Unknown")

# ---- AML -------------------------------------------------------------------
# TARGET has several matrices (aligner / timepoint), so expr and clin are
# lists here. See get_expr() and get_clin() in global.R.
add_cohort("TARGET", "AML",
  expr = list(
    diagnostic = src("target_expData38_STAR_Dx",  "data/mRNA/target_tpm_star_grch38_Dx_032425.RDS"),
    remission  = src("target_expData38_STAR_Rem", "data/mRNA/target_tpm_star_grch38_Rem_032425.RDS"),
    relapse    = src("target_expData38_STAR_Rel", "data/mRNA/target_tpm_star_grch38_Rel_032425.RDS"),
    kallisto   = src("target_expData38", "data/mRNA/TARGET_RBD_Dx_AML_ExpressionData_TPM_filt4dupGenes_with_cellLines_CD34posNBM_DSAML_MPN_GRCh38_12.17.2020_FinalforShiny.RDS")
  ),
  clin = list(
    star     = src("target_mani", "data/Clinical/complete_manifest_070125_exp5.csv"),
    kallisto = src("target_cde",  "data/Clinical/TARGET_AML_merged_CDEs_Shareable_FinalforShiny_Updated_12_17_24.RData")
  ),
  levels = list(Age.Category = AGE_PEDS, Risk = c("High", "Standard", "Low")))

add_cohort("BeatAML", "AML", label = "BEAT",
  expr = src("beatAML_expData", "data/mRNA/BeatAML_Supplementary_Tables_TPM_Linear_Scale_v2.RDS"),
  clin = src("beatAML_cde", "data/Clinical/beatAML_cde_v3.csv"),
  levels = list(
    Age.Category = c("Less than 10 years", "Between 10 and 18 years", AGE_ADULT),
    Risk = c("Adverse", "Intermediate Or Adverse", "Intermediate", "Favorable Or Intermediate", "Favorable")))

add_cohort("SWOG", "AML",
  expr = src("swog_expData", "data/mRNA/SWOG_AML_ExpressionData_TPM_GRCh38_FinalforShiny_v2.RDS"),
  clin = src("swog_cde", "data/Clinical/swog_cde_v3.csv"),
  levels = list(Age.Category = c(AGE_ADULT, "Unknown"),
                Cytogenetic.Category = c("FAV", "UNF", "UNK")))

add_cohort("TCGA", "AML",
  expr = src("laml_expData", "data/mRNA/TCGA_LAML_ExpressionData_TPM_FinalforShiny_v2.RDS"),
  clin = src("laml_cde", "data/Clinical/laml_cde_v3.csv"),
  levels = list(Age.Category = AGE_ADULT, Risk = c("Poor", "Intermediate", "Good", "N.D.")))

add_cohort("PCGP AML", "AML",
  expr = src("pcgp_aml_expData", "data/mRNA/stjude_aml_pcgp_v3.rds"),
  clin = src("pcgp_mani", "data/Clinical/stjude_aml_pcgp_manifest_v3.csv"),
  levels = list(Age.Category = AGE_PEDS))

add_cohort("MLL AML", "AML",
  expr = src("mll_aml_expData", "data/mRNA/mll_aml_TPM.RDS"),
  clin = src("mll_aml_mani", "data/Clinical/mll_aml_mani.csv"),
  levels = list(Age.Category = AGE_MLL,
                Subtype = c("CBFB-MYH11", "RUNX1-RUNX1T1", "KMT2A", "DEK-NUP214", "MECOM",
                            "NUP98", "CEBPA", "NPM1", "MR", "Other")))

# ---- Other diseases ---------------------------------------------------------
add_cohort("StJude", "BALL", label = "St. Jude",
  expr = src("stjude_expData", "data/mRNA/St_Jude_Expression_Data_TPM_filt4dupGenes_FinalforShiny_1.RDS"),
  clin = src("stjude_cde", "data/Clinical/StJude_ALL_ClinicalData_FinalforShiny.RData"))

add_cohort("GMKF", "TALL",
  expr = src("gmkf_expData", "data/mRNA/GMKF_TALL_TPM_Expression_v2.RDS"),
  clin = src("gmkf_cde", "data/Clinical/GMKF_TALL_Clinical_v2.RData"),
  levels = list(Age.Category = AGE_PEDS))

add_cohort("CCLE", "CCLE",
  expr = src("ccle_expData", "data/mRNA/CCLE_TPM_Expression.RDS"),
  clin = src("ccle_cde", "data/Clinical/CCLE_Clinical_Data.RData"))

add_cohort("PCGP", "PCGP",
  expr = src("pcgp_expData", "data/mRNA/pcgp_total_data_v2.RDS"),
  clin = src("pcgp_total_mani", "data/Clinical/pcgp_total_mani_v3.csv"))

add_cohort("CLL", "CLL",
  expr = src("cll_expData", "data/mRNA/cll_TPM.RDS"),
  clin = src("cll_mani", "data/Clinical/cll_mani.csv"))

add_cohort("MM", "MM",
  expr = src("mm_expData", "data/mRNA/mm_TPM.RDS"),
  clin = src("mm_mani", "data/Clinical/mm_mani.csv"))

add_cohort("MLL MDS", "MDS",
  expr = src("mll_mds_expData", "data/mRNA/mll_mds_TPM.RDS"),
  clin = src("mll_mds_mani", "data/Clinical/mll_mds_mani.csv"),
  levels = list(Age.Category = AGE_MLL,
                Subtype = c("5q", "IB1", "IB2", "LB", "SF3B1", "TP53")))


# ============================================================================
# Helpers built on the registry (no need to edit these to add a cohort)
# ============================================================================

# All data sources for one field, whether it is a single src() or a list of them
sources_of <- function(x) if (is.null(x$file)) x else list(x)

load_source <- function(s) {
  if (!file.exists(s$file)) stop("Missing data file: ", s$file, call. = FALSE)
  switch(tolower(tools::file_ext(s$file)),
    rds   = assign(s$name, readRDS(s$file), envir = .GlobalEnv),
    csv   = assign(s$name, read.csv(s$file), envir = .GlobalEnv),
    rdata = load(s$file, envir = .GlobalEnv),
    stop("Unsupported file type: ", s$file, call. = FALSE))
  if (!exists(s$name, envir = .GlobalEnv))
    stop(s$file, " did not create an object called '", s$name, "'", call. = FALSE)
}

load_cohorts <- function() {
  for (co in COHORTS) {
    for (s in c(sources_of(co$expr), sources_of(co$clin))) load_source(s)
  }
}

check_cohorts <- function(colMapping) {
  problems <- character()
  for (id in names(COHORTS)) {
    if (!id %in% colnames(colMapping))
      problems <- c(problems, paste0(id, ": no column in Dataset_Column_Mapping_File.csv"))
    for (s in sources_of(COHORTS[[id]]$clin)) {
      if (!"PatientID" %in% colnames(get(s$name, envir = .GlobalEnv)))
        problems <- c(problems, paste0(id, ": ", s$name, " has no PatientID column"))
    }
  }
  # warn rather than stop, so one half-added cohort can't take the whole app down
  if (length(problems))
    warning("Cohort setup problems:\n  ", paste(problems, collapse = "\n  "), call. = FALSE)
}

DISEASES <- unique(vapply(COHORTS, `[[`, "", "disease"))

# Named vector of cohorts for a disease, for radioButtons()
cohort_choices <- function(disease) {
  ids <- names(Filter(function(co) co$disease == disease, COHORTS))
  setNames(ids, vapply(COHORTS[ids], `[[`, "", "label"))
}

# Put categories in their registry order, with normal samples always last
apply_level_order <- function(df, cohort, normals) {
  levels_for <- COHORTS[[cohort]]$levels
  for (col in intersect(names(levels_for), colnames(df))) {
    values <- as.character(df[[col]])
    if (startsWith(cohort, "MLL") && col == "Age.Category") values[is.na(values)] <- "Unknown"
    order <- c(levels_for[[col]], normals)
    present <- unique(values[!is.na(values)])
    df[[col]] <- factor(values, levels = c(intersect(order, present),
                                           sort(setdiff(present, order))))
  }
  df
}

# Look up the expression matrix / clinical table for the current selection
get_expr <- function(cohort, aligner = "star", timepoint = "diagnostic") {
  e <- COHORTS[[cohort]]$expr
  if (cohort == "TARGET") {
    e <- if (aligner == "kallisto") e$kallisto else e[[timepoint]]
  }
  m <- get(e$name, envir = .GlobalEnv)
  # The STAR tables carry gene id + name as their first two columns
  if (cohort == "TARGET" && aligner == "star") {
    genes <- m$name
    m <- m[, -(1:2)]
    rownames(m) <- genes
  }
  m
}

get_clin <- function(cohort, aligner = "star") {
  cl <- COHORTS[[cohort]]$clin
  if (cohort == "TARGET") cl <- cl[[aligner]]
  get(cl$name, envir = .GlobalEnv)
}
