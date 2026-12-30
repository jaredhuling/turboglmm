# Data for the article "Strength of national soccer teams". Run from bench/gallery/soccer: Rscript data.R
# Source: https://github.com/martj42/international_results, license CC0-1.0, version of the commit below.
commit <- "ca84241bb3eed854a1956a2fab442fe4daad40dd"
all <- read.csv(paste0("https://raw.githubusercontent.com/martj42/international_results/", commit, "/results.csv"))
# from the day after the final of the 2022 World Cup to the final of the 2026 World Cup
matches <- all[all$date > "2022-12-18" & all$date <= "2026-07-19", c("date", "home_team", "away_team", "home_score", "away_score", "tournament", "neutral")]
matches <- matches[!is.na(matches$home_score), ]
write.csv(matches, "../../../vignettes/articles/data/soccer.csv", row.names = FALSE, fileEncoding = "UTF-8")
