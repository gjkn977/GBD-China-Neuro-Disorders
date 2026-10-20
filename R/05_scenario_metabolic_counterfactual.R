# Complete current-manuscript prospective decomposition and PAF scenario chain.
root <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
input_dir <- Sys.getenv("GBD_INPUT_DIR", file.path(root, "data", "derived"))
output_dir <- Sys.getenv("GBD_OUTPUT_DIR", file.path(root, "results"))
reference <- file.path(output_dir, "projection", "projection_results_method3.csv")
if (!file.exists(reference)) stop("Run R/04_proportional_change_projection.R first")
Sys.setenv(GBD_SECTION5_ROOT = root,
           GBD_SECTION5_BAPC_INPUT = file.path(input_dir, "model_inputs_bapc_method3.csv"),
           GBD_SECTION5_RISK_INPUT = file.path(input_dir, "model_inputs_scenario_ADOD_metabolic.csv"),
           GBD_SECTION5_PROJECTION_REFERENCE = reference,
           GBD_SECTION5_WORK_DIR = file.path(output_dir, "modules_5_1_5_2"),
           GBD_SECTION5_M52_DIR = file.path(output_dir, "modules_5_1_5_2"),
           GBD_SECTION5_WORK_DIR_53_54 = file.path(output_dir, "modules_5_3_5_4"),
           GBD_SECTION5_FIGURE_DIR = file.path(output_dir, "diagnostic_figures"))
source(file.path(root, "R", "core", "modules_5_1_5_2.R"), encoding = "UTF-8")
source(file.path(root, "R", "core", "modules_5_3_5_4.R"), encoding = "UTF-8")
source(file.path(root, "R", "core", "validate_modules_5_3_5_4.R"), encoding = "UTF-8")
