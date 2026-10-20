# Authoritative current-manuscript main projection; run from repository root.
root <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
input_dir <- Sys.getenv("GBD_INPUT_DIR", file.path(root, "data", "derived"))
output_dir <- Sys.getenv("GBD_OUTPUT_DIR", file.path(root, "results"))
Sys.setenv(GBD_METHOD3_PROJECT_ROOT = root,
           GBD_METHOD3_BAPC_INPUT = file.path(input_dir, "model_inputs_bapc_method3.csv"),
           GBD_METHOD3_STD_INPUT = file.path(input_dir, "age_stand.csv"),
           GBD_METHOD3_OUTPUT_DIR = file.path(output_dir, "projection"))
source(file.path(root, "R", "core", "projection_method3.R"), encoding = "UTF-8")
