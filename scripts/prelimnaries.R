setwd("/Users/rohan/Documents/Rohan/coursework/Fall 26/CSE 5830/project")

folders <- c(
  "data",
  "data/raw",
  "data/processed",
  "R",
  "scripts",
  "results",
  "results/simulation",
  "results/empirical",
  "figures"
)

for (folder in folders) {
  dir.create(
    folder,
    recursive = TRUE,
    showWarnings = FALSE
  )
}

set.seed(123)


packages <- c(
  "data.table",
  "lubridate",
  "highfrequency",
  "MASS",
  "sparseGAM",
  "grpreg",
  "glmnet",
  "igraph",
  "ggraph",
  "ggplot2",
  "patchwork",
  "future.apply",
  "scoringRules"
)

new_packages <- setdiff(
  packages,
  rownames(installed.packages())
)

if (length(new_packages) > 0) {
  install.packages(new_packages)
}


library(data.table)

files <- list.files(
  "data/raw",
  recursive = TRUE,
  full.names = TRUE
)

print(files)

csv_files <- files[grepl("\\.csv$", files, ignore.case = TRUE)]

if (length(csv_files) > 0) {
  df <- fread(csv_files[1], nrows = 10)
  
  print(df)
  str(df)
  print(names(df))
}
packages <- c(
  "arrow",
  "grpnet",
  "sparsegl",
  "renv"
)

new_packages <- setdiff(
  packages,
  rownames(installed.packages())
)

if (length(new_packages) > 0) {
  install.packages(new_packages)
}
