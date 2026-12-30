## Run_STEP8_replot_only_Combined_Control_TAA_and_AAA.R
## Runs ONLY STEP 8 of Combined_Control_TAA_and_AAA_Script6: the volcano plots and the dot plots drawn again from the saved DE results
## (volcano_side_by_side_v2.tiff and <version>/dotplot_v2.tiff). DESeq2 is not run again, and the combined object, the
## clustering and the cell typing are not needed. Put this file in the same folder as the Script6, then in R:
##   source("Run_STEP8_replot_only_Combined_Control_TAA_and_AAA.R", echo = TRUE)     or in the Terminal:   Rscript Run_STEP8_replot_only_Combined_Control_TAA_and_AAA.R
script6_file <- "Combined_Control_TAA_and_AAA_Script6_DE_smiDE_applied_and_without_smiDE_200counts.R"
if (!file.exists(script6_file)) stop("not found: ", script6_file, " - setwd() to the folder that holds it, or put this file next to it")
src_  <- readLines(script6_file, warn = FALSE)
start <- grep("^## ---- de-replot", src_)
if (length(start) != 1) stop(script6_file, " has no STEP 8 (the line '## ---- de-replot')")
eval(parse(text = src_[start:length(src_)]), envir = globalenv())
