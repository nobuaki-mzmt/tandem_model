source("source.R")
source("model_fit.R")
source("interaction_analysis.R")
args <- commandArgs(TRUE)
repo <- args[1]
dest <- args[2]
stopifnot(dir.create(dest,recursive=TRUE))
files <- study_files(repo)
df_fit <- fit_models(args[3],files,1000)
analyze(files,df_fit)
writeLines(capture.output(sessionInfo()),file.path(dest,"session.txt"))
