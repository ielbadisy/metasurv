args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
script_path <- normalizePath(sub("^--file=", "", file_arg[1]))
project_root <- normalizePath(file.path(dirname(script_path), ".."))

rmarkdown::render(
  input = file.path(project_root, "demo", "smoke-metasurv-demo.Rmd"),
  output_file = file.path(project_root, "demo", "smoke-metasurv-demo.html"),
  envir = new.env(parent = globalenv()),
  quiet = TRUE
)
