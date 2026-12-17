## ============================================================================
## precompile.R -- build the pre-knitted vignettes
##
## These vignettes run real analyses that take minutes and need data living
## outside the package, so they are not built at package-build time.  The
## pattern (DESCRIPTION has VignetteBuilder: R.rsp) is:
##
##   name.Rmd.orig   the source, with live code
##   name.html       the knitted result, committed
##   name.html.asis  a stub telling R.rsp to ship that HTML as the vignette
##
## This script does the knit.  Run it from this vignettes/ directory after
## changing a .Rmd.orig; commit the regenerated .html.
##
##   Rscript precompile.R                  # all of them
##   Rscript precompile.R curlew-OU-RSF    # just one
##
## Note on rmarkdown::render(): pointing it straight at a .Rmd.orig does NOT
## execute the code -- the extension is not .Rmd, so it is handed to pandoc
## as plain markdown and every chunk is emitted unevaluated.  The knit step
## below is what runs the analysis, and the result is an intermediate .Rmd
## that is rendered and then deleted.
## ============================================================================

stopifnot(requireNamespace("knitr", quietly = TRUE),
          requireNamespace("rmarkdown", quietly = TRUE))

args <- commandArgs(trailingOnly = TRUE)
orig <- if (length(args)) paste0(args, ".Rmd.orig") else
            list.files(".", pattern = "\\.Rmd\\.orig$")
stopifnot(all(file.exists(orig)))

for (f in orig) {
    base <- sub("\\.Rmd\\.orig$", "", f)
    cat("\n==== ", base, " ====\n", sep = "")
    ..t0.. <- Sys.time()

    ## Figures go to a temporary directory and are referenced by absolute
    ## path in the intermediate .Rmd.  That is fine and deliberate: the
    ## rendered HTML embeds them (--embed-resources), so the shipped file is
    ## self-contained and the paths do not survive into it.  Writing them
    ## under the vignette's own root.dir instead would scatter PNGs through
    ## the analysis directory.
    fig <- file.path(tempdir(), paste0(base, "-fig/"))
    dir.create(fig, showWarnings = FALSE, recursive = TRUE)

    ## knit() evaluates in its own session state; reset the chunk options
    ## each time so one vignette cannot leak settings into the next.
    knitr::opts_chunk$restore()
    knitr::opts_knit$restore()
    knitr::opts_chunk$set(fig.path = fig)

    rmd <- paste0(base, ".Rmd")
    ## Knit in a FRESH environment, not the global one.  knit() evaluates
    ## chunks in parent.frame() by default, which here is this script's own
    ## environment: a vignette that assigns a common name (t0, i, fit) then
    ## silently overwrites this script's variable of the same name.  That is
    ## not hypothetical -- a vignette timing its own loop with `t0` made the
    ## build time reported below wrong, because it reset the start clock.
    ## A new environment per vignette also stops one leaking into the next.
    knitr::knit(f, output = rmd, quiet = FALSE, envir = new.env())
    on.exit(unlink(rmd), add = TRUE)

    rmarkdown::render(rmd, output_format = "rmarkdown::html_vignette",
                      output_file = paste0(base, ".html"), quiet = TRUE)
    unlink(rmd)

    ## The .asis stub, if it is not there already.
    asis <- paste0(base, ".html.asis")
    if (!file.exists(asis)) {
        ## One regex that captures the content: sub() replaces only the
        ## first match, so an alternation stripping the opening quote leaves
        ## the closing one behind.
        title <- trimws(grep("^title:", readLines(f), value = TRUE)[1])
        title <- sub('^title: *', "", title)
        title <- gsub('^"|"$', "", title)
        writeLines(c(sprintf("%%\\VignetteIndexEntry{%s}", title),
                     "%\\VignetteEngine{R.rsp::asis}",
                     "%\\VignetteEncoding{UTF-8}"), asis)
        cat("wrote ", asis, "\n", sep = "")
    }
    cat(sprintf("built %s.html in %.1f min\n", base,
                as.numeric(difftime(Sys.time(), ..t0.., units = "mins"))))
}
