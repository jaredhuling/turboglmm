# Predictions for 17 tournaments, each from the matches in the 1,270 days before it (about the time between two World Cups).
# Used in the article "Strength of national soccer teams". Run from bench/gallery/soccer: Rscript tournaments.R
library(turboglmm); turboglmm_threads(1)
source_lines <- readLines("data.R"); eval(parse(text = grep("^commit", source_lines, value = TRUE))) # the same version of the data
all <- read.csv(paste0("https://raw.githubusercontent.com/martj42/international_results/", commit, "/results.csv")); all <- all[!is.na(all$home_score), ]; all$date <- as.Date(all$date)
all <- transform(all, difference = home_score - away_score, at_home = as.numeric(!as.logical(neutral)), plus = 1, minus = -1)
predict_tournament <- function(name, year) {
    games <- all[all$tournament == name & format(all$date, "%Y") == year, ]; start <- min(games$date); before <- all[all$date < start & all$date >= start - 1270, ]
    fit <- suppressMessages(turboglmm(difference ~ 0 + at_home + (1 | mm(home_team, away_team, weights = cbind(plus, minus))), before)); stopifnot(fit$fit$converged)
    known <- c(before$home_team, before$away_team); games <- games[games$home_team %in% known & games$away_team %in% known, ]
    p <- predict(fit, games, se.fit = TRUE); s <- sqrt(sigma(fit)^2 + p$se.fit^2); m <- abs(p$fit); r <- games$difference * sign(p$fit)
    data.frame(tournament = name, year = year, matches = nrow(games), expected_wins = sum(1 - pnorm(0.5, m, s)), wins = sum(r > 0), expected_draws = sum(pnorm(0.5, m, s) - pnorm(-0.5, m, s)), draws = sum(r == 0),
               expected_defeats = sum(pnorm(-0.5, m, s)), defeats = sum(r < 0), inside = sum(abs(r - m) < 1.96 * s))
}
years <- list("FIFA World Cup" = c(2006, 2010, 2014, 2018, 2022, 2026), "UEFA Euro" = c(2012, 2016, 2021, 2024), "Copa América" = c(2015, 2019, 2021, 2024), "African Cup of Nations" = c(2019, 2022, 2024))
results <- do.call(rbind, lapply(names(years), function(t) do.call(rbind, lapply(years[[t]], predict_tournament, name = t)))); print(results, digits = 3); print(colSums(results[-(1:2)]))
write.csv(results, "tournaments.csv", row.names = FALSE)
