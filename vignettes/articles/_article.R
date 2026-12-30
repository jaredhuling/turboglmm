# Setup shared by the studies of the gallery. A chunk with the option `fold` shows its code in a dropdown with this title.
local({
    show_source <- knitr::knit_hooks$get("source")
    knitr::knit_hooks$set(source = function(x, options) {
        out <- show_source(x, options); if (is.null(options$fold)) return(out)
        paste0("\n\n<details>\n<summary>", options$fold, "</summary>\n\n", out, "\n\n</details>\n\n")
    })
})
knitr::opts_chunk$set(collapse = TRUE, comment = "#>", fig.cap = "", fig.width = 6.8, fig.height = 4, dpi = 200, out.width = "100%", dev = "ragg_png")
options(width = 90)
f1 <- function(x) formatC(x, digits = 1, format = "f"); f2 <- function(x) formatC(x, digits = 2, format = "f"); pct <- function(x) round(100 * x)
