## Run_STEP7_only_Combined_Control_TAA_and_AAA.R
## Runs ONLY STEP 7 of Combined_Control_TAA_and_AAA_Script6 (gene set enrichment + Excel files), on the DE results already saved.
## DESeq2 is not run again, and the combined object, the clustering and the cell typing are not needed.
## Put this file in the same folder as the Script6, then in R:   source("Run_STEP7_only_Combined_Control_TAA_and_AAA.R", echo = TRUE)
script6 <- "Combined_Control_TAA_and_AAA_Script6_DE_smiDE_applied_and_without_smiDE_200counts.R"
if (!file.exists(script6)) stop("not found: ", script6, " - setwd() to the folder that holds it, or put this file next to it")
src   <- readLines(script6, warn = FALSE)
start <- grep("^## ---- de-enrichment", src)
if (length(start) != 1) stop(script6, " has no STEP 7 (the line '## ---- de-enrichment'): use the updated Script6")
eval(parse(text = src[start:length(src)]), envir = globalenv())
