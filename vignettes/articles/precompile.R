# Precompile the tutorial articles.
#
# Each tutorial's source is tutorial-XX-*.Rmd.orig. This script knits it into
# tutorial-XX-*.Rmd, with all code output and figures (in figures/) already
# included, so that pkgdown only has to convert the committed markdown and the
# site build stays fast no matter how long the analyses take. Edit the .Rmd.orig
# files, never the generated .Rmd files.
#
# Rerun before each major release (or after editing a tutorial) from the package
# root with `make precompile`, or for selected tutorials with, e.g.,
#   Rscript vignettes/articles/precompile.R 03 07
# then commit the regenerated .Rmd files and figures/.

library(knitr)
args <- commandArgs(trailingOnly = TRUE)
if (basename(getwd()) != "articles") setwd(file.path("vignettes", "articles"))

origs <- sort(list.files(pattern = "^tutorial-.*\\.Rmd\\.orig$"))
if (length(args)) origs <- origs[substr(origs, 10, 11) %in% args]

for (orig in origs) {
    out <- sub("\\.orig$", "", orig)
    stem <- sub("\\.Rmd$", "", out)
    unlink(Sys.glob(file.path("figures", paste0(stem, "-*"))))
    message("Knitting ", orig, " ...")
    start <- Sys.time()
    opts_chunk$set(fig.path = file.path("figures", paste0(stem, "-")),
                   dpi = 150, out.width = "85%")
    knit(orig, output = out, quiet = TRUE, envir = new.env())
    # drop knitr's default "plot of chunk ..." alt text and captions
    md <- readLines(out)
    md <- gsub(' alt="plot of chunk [^"]*"', ' alt=""', md)
    md <- md[!grepl('^<p class="caption">plot of chunk [^<]*</p>$', md)]
    writeLines(md, out)
    message("  done in ", format(round(Sys.time() - start)))
}
