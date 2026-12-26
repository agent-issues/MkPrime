# Code to be run with
#   R -d "valgrind --tool=memcheck --leak-check=full --error-exitcode=1" --vanilla < memcheck/thisfile.R
library("MkPrime")

example_db <- tools::Rd_db("MkPrime")

cat("Running examples for", length(example_db), "topics\n")

failures <- character(0)
nRun <- 0L

for (topic in names(example_db)) {
  cat("\n>>> Example:", topic, "\n")
  exFile <- tempfile(fileext = ".R")
  tools::Rd2ex(example_db[[topic]], exFile)

  # Rd2ex() writes no file for a topic without examples, and only comments
  # for one whose examples are all \dontrun
  if (!file.exists(exFile) || !length(parse(exFile))) {
    cat("No example found for topic:", topic, "\n")
    next
  }
  nRun <- nRun + 1L

  # Try running example code in globalenv, catching errors
  tryCatch(
    {
      sys.source(exFile, envir = globalenv())
      cat("\U2713 Success:", topic, "\n")
    },
    error = function(e) {
      cat("\U2718 Error in topic:", topic, "\n", conditionMessage(e), "\n")
      failures <<- c(failures, topic)
    }
  )
}
cat("\nRan examples for", nRun, "topics.\n")
if (nRun == 0L) {
  stop("No examples were run")
}

if (length(failures)) {
  cat("\U274c Failures in", length(failures), "topics:\n")
  print(failures)
  quit(status = 1)
} else {
  cat("\U2705 All examples ran successfully.\n")
}
