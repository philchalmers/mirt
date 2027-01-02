# Runs the examples on every help page, including \donttest{} blocks (but not \dontrun{}), in
# parallel. R CMD check can only run them one after another, which took over half of its time.
#
# Each page gets its own R process, as if it were run alone. An error on any page fails the job
# after all pages have run. As in R CMD check, warnings do not fail the job.
#
# Usage, with the current version of mirt installed: Rscript .github/scripts/run-examples.R [cores]

args <- commandArgs(TRUE)
cores <- if (length(args)) as.integer(args[1L]) else parallel::detectCores()

# The slowest pages start first so that none of them is left running alone at the end.
# This only affects the run time: pages that are not listed here are still run.
slow <- c("mixedmirt", "mirt", "bfactor", "randef", "multipleGroup", "DRF", "mdirt", "DTF",
          "DIF", "pirt", "Attitude", "empirical_plot", "RCI", "itemfit")

pages <- tools::Rd_db("mirt")
names(pages) <- tools::file_path_sans_ext(basename(names(pages)))
pages <- pages[order(match(names(pages), slow))]
outdir <- tempfile("examples")
dir.create(outdir)

# Each page runs in its own folder, as the examples may write plots or files
run_page <- function(page) {
    dir <- file.path(outdir, page)
    dir.create(dir)
    code <- file.path(dir, "examples.R")
    tools::Rd2ex(pages[[page]], code, commentDontrun = TRUE, commentDonttest = FALSE)
    if (!file.exists(code)) return(NULL)   # the page has no examples
    writeLines(c("options(warn = 1)", "library(mirt)", "set.seed(1)", readLines(code)), code)
    setwd(dir)   # only affects this forked process
    time <- system.time(
        status <- system2(file.path(R.home("bin"), "R"), c("--vanilla", "-f", "examples.R"),
                          stdout = "output.txt", stderr = "output.txt"))
    data.frame(page = page, seconds = round(time[["elapsed"]], 1), ok = status == 0L)
}

time <- system.time(
    results <- parallel::mclapply(names(pages), run_page, mc.cores = cores, mc.preschedule = FALSE))
crashed <- vapply(results, inherits, logical(1L), what = "try-error")
if (any(crashed)) stop("Could not run: ", toString(names(pages)[crashed]), "\n", results[crashed][[1L]])
results <- do.call(rbind, results)
print(results[order(-results$seconds), ], row.names = FALSE)
cat(sprintf("\n%d help pages with examples, %.0f seconds on %d cores (%.0f seconds in total)\n",
            nrow(results), time[["elapsed"]], cores, sum(results$seconds)))

failed <- results$page[!results$ok]
for (page in failed) {
    cat("\n==== Examples failed on help page:", page, "(last 60 lines of output) ====\n")
    cat(tail(readLines(file.path(outdir, page, "output.txt"), warn = FALSE), 60L), sep = "\n")
}
if (length(failed)) stop("Examples failed on: ", toString(failed))
