# Code to be run with
#   R -d "valgrind --tool=memcheck --leak-check=full --error-exitcode=1" --vanilla -f memcheck/thisfile.R
# Runs the vignettes' code in this R process. Rendering them instead would run
# it in a Quarto child process, which valgrind does not trace.
library("knitr")
setwd("vignettes")
vignettes <- list.files(pattern = "\\.qmd$")
stopifnot(length(vignettes) > 0L)

for (vignette in vignettes) {
  cat("\n>>> Vignette:", vignette, "in process", Sys.getpid(), "\n")
  code <- purl(vignette, output = tempfile(fileext = ".R"), quiet = TRUE)
  source(code, local = new.env(), echo = TRUE, max.deparse.length = Inf)
}
cat("\nRan the code of", length(vignettes), "vignettes.\n")
