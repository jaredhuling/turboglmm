# Shared style of the figures in the precompiled vignettes: one color per package in every figure.
library(ggplot2)
shades <- c(turboglmm = "#d1491b", glmmTMB = "#3f7fc4", lme4 = "#a08312"); widths <- c(turboglmm = 1.2, glmmTMB = 0.6, lme4 = 0.6)
paper <- theme_minimal(base_size = 11) + theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(color = "gray90", linewidth = 0.3), legend.position = "top", legend.justification = "left", legend.title = element_blank(), axis.title = element_text(color = "gray25"), strip.text = element_text(hjust = 0, face = "bold", color = "gray20"), plot.margin = margin(4, 10, 4, 4))
by_package <- function(d) { d$package <- factor(d$package, names(shades)); d[order(d$package, decreasing = TRUE), ] }
package_scales <- list(scale_color_manual(values = shades), scale_linewidth_manual(values = widths), scale_shape_manual(values = c(turboglmm = 16, glmmTMB = 17, lme4 = 15)))
seconds <- scale_y_log10("CPU seconds", breaks = 10^(-3:3), labels = c("0.001", "0.01", "0.1", "1", "10", "100", "1000"))
count <- function(x) format(x, big.mark = ",", scientific = FALSE, trim = TRUE)
num <- function(x, d = 2) { x <- signif(x, d); format(x, big.mark = ",", scientific = FALSE, trim = TRUE, drop0trailing = TRUE) }
span <- function(x, d = 2) if (num(min(x), d) == num(max(x), d)) num(min(x), d) else paste(num(min(x), d), "to", num(max(x), d))
