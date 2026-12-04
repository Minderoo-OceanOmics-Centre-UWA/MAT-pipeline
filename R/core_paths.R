### R/core_paths.R
#
# Where this pipeline's own files (reference/ term lists) live, relative to
# the working directory. Run from the pipeline folder itself, that's "."
# (the default). A program that keeps the pipeline in a sub-folder sets
# options(mat.core_dir = "<that folder>") before using these functions.

mat_core_file <- function(...) file.path(getOption("mat.core_dir", "."), ...)
