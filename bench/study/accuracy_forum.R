# Models from questions about convergence on Stack Overflow (SO) and Cross Validated (CV), fitted as they were posted.
# The data are not part of this repository. They are obtained with forum/get.sh, extract.py, and load.R, in this order.
#   Rscript bench/study/accuracy_forum.R <folder of the data> <processes> <output file>
# "limit" is the largest number of seconds for one fit. The value "comparable" is FALSE if the log likelihood of a fit
# cannot be compared with that of the others: lme4 uses another version of the Laplace approximation for links that are not
# canonical and for the negative binomial distribution, and for binomial counts that are not whole numbers the packages use
# different constants. The restricted likelihood depends on the scale of the covariates, which autoscale changes. The sum of
# the logarithms of their standard deviations is therefore subtracted, which gives the value for the original covariates.
suppressWarnings(suppressMessages({library(lme4); library(glmmTMB); library(turboglmm)})); turboglmm_threads(1)
a <- commandArgs(TRUE); dir <- a[1]; np <- as.integer(a[2]); limit <- 3600
q <- function(i, k = 1) readRDS(sprintf("%s/q/%s_%d.rds", dir, i, k)); csv <- function(i, ...) read.csv(sprintf("%s/csv/%s.csv", dir, i), stringsAsFactors = TRUE, ...)
with_factors <- function(d, v) { d[v] <- lapply(d[v], factor); d }; z <- function(x) as.numeric(scale(x)); B <- "binomial"; P <- "poisson"; G <- "gaussian"; N <- "nbinom2"
M <- list(
  # the warning concerns the check of convergence
  SO21344555 = list(2014, "Memory experiment, binary answers", "check", function() q("SO21344555"), resp ~ months.c * similarity * percSem + (similarity | subj), B),
  SO38997371 = list(2016, "Predators on tree trunks, counts", "check", function() q("SO38997371"), predators_trunk ~ scale(ant_mean_abundance) + scale(bird_activity) + scale(pH_H2O) + (1 | Site / Treatment), N),
  SO43033897 = list(2017, "Remission of cancer patients (simulated)", "check", function() with_factors(csv("SO43033897"), "DID"), remission ~ CancerStage * LengthofStay + Experience + (1 | DID), B),
  CV311556 = list(2017, "Vacant housing units in census tracts", "check", function() with_factors(csv("CV311556"), "TRTID10"), R_VAC ~ decade + P_NONWHT * a_hinc + offset(HU_ln) + (1 | decade / TRTID10), P),
  SO63332943 = list(2020, "Eye tracking, binary, excerpt", "check", function() q("SO63332943"), AOI_look ~ factor(Sex) * factor(Intervention) + (1 | Image) + (1 | Subject), B),
  SO64114841 = list(2020, "Mathematics scores of students in schools", "check", function() csv("SO64114841"), math ~ ses * sector + (ses | sch.id), G),
  SO69947123 = list(2021, "Insects at ant nests, counts", "check", function() csv("SO69947123", fileEncoding = "latin1"), ladenant ~ Bioma + poly(temp, 2) + UR + (1 | formigueiro), P),
  CV616155 = list(2023, "Strength in three exercise programs", "check", function() { d <- read.table(file.path(dir, "csv/CV616155.csv"), header = TRUE); d$Program <- factor(d$Program); d$Subj <- factor(paste(d$Program, d$Subj)); d$Timef <- factor(d$Time); d }, Strength ~ Program * Timef + (0 + Timef | Subj), G),
  # some coefficients have no finite estimate
  SO23478792 = list(2014, "Detection of acoustic tags, excerpt", "check", function() { d <- with_factors(q("SO23478792"), c("SUR.ID", "replicate", "Day")); d$Unit <- factor(seq_len(nrow(d))); d }, cbind(ValidDetections, FalseDetections) ~ tm:Area + tm:c.distance + c.distance:Area + c.tm.depth:Area + c.receiver.depth:Area + c.temp:Area + c.wind:Area + c.tm.depth + c.receiver.depth + c.temp + c.wind + tm + c.distance + Area + replicate + (1 | SUR.ID) + (1 | Day) + (1 | Unit), B),
  CV169549 = list(2015, "Virus in bumblebee colonies", "information", function() { d <- with_factors(q("CV169549"), c("box.nested", "hive.nested")); d$ABPV.detected <- as.numeric(d$ABPV.detected); d }, ABPV.detected ~ treatment + (1 | pair / field / box.nested / hive.nested), B),
  CV236518 = list(2016, "Survival of transplanted larvae", "information", function() { d <- with_factors(q("CV236518"), "Replicate"); d$alive <- d$Survival[, 1]; d$dead <- d$Survival[, 2]; d }, cbind(alive, dead) ~ Location + Substrate + Location:Substrate + (1 | Replicate), B),
  SO41521963 = list(2017, "Habitat use of animals", "information", function() csv("SO41521963"), occ ~ Habitat * NDVI_centre + Dist_Paths + Dist_Power_Lines + Dist_relocation + (1 | Individual), B),
  CV306909 = list(2017, "Health of households and deforestation, excerpt", "information", function() { d <- q("CV306909"); for (v in c("deforestation", "var3", "var4", "var7")) d[[v]] <- z(d[[v]]); d }, response ~ var1 + var2 + deforestation * var3 + var4 + var5 + var6 + var7 + var8 + var9 + var10 + offset(log(response_offset)) + (1 | Region) + (1 | community_ID), P),
  CV452807 = list(2020, "Counts at 56 sites", "information", function() q("CV452807"), y ~ x + z.fac + SIDI + (1 | SITE), N),
  SO70773139 = list(2022, "Counts of birds by species, year, and week", "information", function() q("SO70773139"), count ~ species * year + species * week + (1 | site), N, ~ species),
  SO77354019 = list(2023, "Presence of species (simulated), excerpt", "information", function() q("SO77354019"), pres ~ offset(log(tot_ab)) + (1 | sp), binomial("cloglog")),
  # links that restrict the linear predictor
  CV159451 = list(2015, "Meta-analysis of a risk ratio", "link", function() q("CV159451"), Outcome ~ Exposure + (1 | Study), binomial("log")),
  SO38357083 = list(2016, "Visits to nests, example with zeros", "link", function() q("SO38357083", 2), y ~ x + (1 | tag), gaussian("log")),
  SO40965685 = list(2016, "Change in population of US states", "link", function() q("SO40965685"), I(Ndifference + 74337) ~ netm1011 + d1011 + b0001 + (1 | region), Gamma("identity")),
  # the specification does not suit the data
  CV88960 = list(2014, "Recaptured animals, sampling effort as offset", "specification", function() q("CV88960"), cbind(marked, unmarked) ~ area + (1 | site) + offset(sampl_effort), B),
  SO55594548 = list(2019, "Behavior of animals, counts that are not whole numbers", "specification", function() q("SO55594548"), cbind(Feeding_Foraging, Standing) ~ poly(hour, 2) * Area + (1 | ID), B),
  # correlation over time or space
  CV521174 = list(2021, "Herd sizes over a year (simulated)", "correlation", function() { d <- csv("CV521174"); d$food.quantity <- z(d$food.quantity); d$day <- glmmTMB::numFactor(d$survey_day_n); d }, Herd_size_n ~ food.quantity + (1 + food.quantity | Locality) + (1 + food.quantity | Year_Month) + ou(day + 0 | Locality), P, NULL, Herd_size_n ~ food.quantity + (1 + food.quantity | Locality) + (1 + food.quantity | Year_Month) + exp(survey_day_n | Locality)),
  SO70687031 = list(2022, "Counts at 15 sites with coordinates", "correlation", function() { d <- q("SO70687031"); d$pos <- glmmTMB::numFactor(d$long, d$lat); d }, y ~ intensity + YEAR + gau(pos + 0 | SITES), N, NULL, y ~ intensity + YEAR + gau(long + lat | SITES)))
affected <- c(CV169549 = "sd pair", CV236518 = "LocationD:SubstrateD", CV306909 = "var2C", CV452807 = "z.fac4", SO77354019 = "(Intercept)")
# Coefficients of the mean, their standard errors, and the standard deviations of the random effects.
parameters <- function(v) if (!is.null(v)) { b <- fixef(v); se <- tryCatch(sqrt(diag(as.matrix(if (inherits(v, "glmmTMB")) vcov(v)$cond else vcov(v)))), error = function(e) rep(NA, 99)); if (inherits(v, "glmmTMB")) b <- b$cond
    list(b = b, se = suppressWarnings(as.numeric(se[seq_along(b)])), sd = tryCatch(unlist(lapply(if (inherits(v, "glmmTMB")) VarCorr(v)$cond else VarCorr(v), function(x) sqrt(diag(as.matrix(x))))), error = function(e) NA)) }
run <- function(e, X = NULL) { # in a separate process, which is ended at the limit
    job <- parallel::mcparallel({ s <- w <- character(); t <- system.time(v <- tryCatch(withCallingHandlers(e(), warning = function(x) { w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") }, message = function(x) { s <<- c(s, conditionMessage(x)); invokeRestart("muffleMessage") }), error = function(x) { w <<- c(w, paste("ERROR", conditionMessage(x))); NULL }))
        clean <- function(x) paste(unique(gsub("\\s+", " ", x)), collapse = " | "); list(ll = if (is.null(v)) NA_real_ else if (inherits(v, "glmmTMB")) -v$fit$objective else as.numeric(logLik(v)) - (if (is.null(X)) 0 else sum(log(apply(X[, -1, drop = FALSE], 2, sd)))), warn = clean(w), note = clean(s), cpu = sum(t[1:2]), par = parameters(v)) })
    r <- parallel::mccollect(job, wait = FALSE, timeout = limit); if (is.null(r) || is.null(r[[1]])) { tools::pskill(job$pid, tools::SIGKILL); parallel::mccollect(job); return(list(ll = NA_real_, warn = "ERROR no result within the limit of time", note = "", cpu = NA_real_, par = NULL)) }
    r[[1]] }
lmer_control <- function(...) lmerControl(..., check.nobs.vs.nRE = "ignore") # as in question CV 616155; it has no effect for the others
one <- function(k) {
    m <- M[[k]]; d <- m[[4]](); f <- m[[5]]; own <- if (length(m) > 7) m[[8]] else f; fam <- m[[6]]; nb <- identical(fam, N); g <- identical(fam, G); zi <- if (length(m) > 6) m[[7]]; canonical <- is.character(fam) && !nb; fam <- if (nb) NULL else if (is.character(fam)) get(fam)() else fam
    r <- list("turboglmm" = run(function() turboglmm(own, d, if (nb) turboglmm::nbinom2() else fam, ziformula = zi)), "turboglmm, Laplace" = run(function() turboglmm(own, d, if (nb) turboglmm::nbinom2() else fam, ziformula = zi, nAGQ = 1, control = turboglmm_control(separation = "warn"))),
              "glmmTMB" = run(function() glmmTMB(f, d, if (nb) glmmTMB::nbinom2() else fam, ziformula = if (is.null(zi)) ~ 0 else zi, REML = g)))
    if (is.null(zi) && length(m) < 8) r <- c(r, list("lme4, default" = run(function() if (g) lmer(f, d, control = lmer_control()) else if (nb) glmer.nb(f, d) else glmer(f, d, fam)),
        "lme4, bobyqa, autoscale" = run(function() if (g) lmer(f, d, control = lmer_control("bobyqa", autoscale = TRUE)) else if (nb) glmer.nb(f, d, control = glmerControl("bobyqa", autoscale = TRUE)) else glmer(f, d, fam, control = glmerControl("bobyqa", autoscale = TRUE)), X = if (g) model.matrix(suppressWarnings(lme4::nobars(f)), d))))
    # The largest difference of a coefficient from the solution with the highest log likelihood, in standard errors of that
    # solution. Only fits with comparable log likelihoods are compared. The default of turboglmm can use quadrature or a
    # penalty, so that only its fit with the Laplace approximation is included.
    par <- lapply(r, `[[`, "par"); r <- lapply(r, function(x) x[names(x) != "par"]); ll <- vapply(r, `[[`, 0, "ll"); same <- if (canonical) rep("a", length(r)) else grepl("lme4", names(r)); same[names(r) == "turboglmm"] <- NA
    shift <- se.ratio <- rep(NA_real_, length(r)); for (g in unique(same[!is.na(same)])) { i <- which(same == g & !is.na(ll)); if (!length(i)) next; best <- par[[i[which.max(ll[i])]]]; k1 <- which(is.finite(best$b) & is.finite(best$se) & best$se > 0)
        if (length(k1)) for (h in i) { shift[h] <- max(abs(par[[h]]$b[k1] - best$b[k1]) / best$se[k1]); se.ratio[h] <- max(abs(par[[h]]$se[k1] / best$se[k1] - 1)) } }
    # The parameter without a finite estimate, a coefficient or ("sd") the standard deviation of a random intercept.
    w <- affected[k]; value <- lapply(par, function(x) if (is.null(x) || is.na(w)) c(NA, NA) else if (startsWith(w, "sd ")) c(x$sd[grepl(paste0("^", sub("sd ", "", w), "\\."), names(x$sd))], NA) else c(x$b[w], x$se[match(w, names(x$b))])); value <- matrix(as.numeric(unlist(value)), ncol = 2, byrow = TRUE)
    data.frame(id = k, year = m[[1]], data = m[[2]], type = m[[3]], rows = nrow(d), package = names(r), comparable = (canonical | !grepl("lme4", names(r))) & k != "SO55594548", shift = shift, se.ratio = se.ratio, estimate = value[, 1], std.error = value[, 2], do.call(rbind, lapply(r, as.data.frame)), row.names = NULL)
}
if (length(a) > 3) M <- M[a[-(1:3)]]
r <- parallel::mclapply(names(M), one, mc.cores = np, mc.preschedule = FALSE); if (any(e <- vapply(r, inherits, TRUE, "try-error"))) print(r[e]); r <- do.call(rbind, r[!e]); saveRDS(r, a[3])
options(width = 220); r$warn <- substr(r$warn, 1, 110); r$note <- substr(r$note, 1, 60); print(r[c("id", "rows", "package", "ll", "shift", "estimate", "std.error", "cpu", "warn", "note")], row.names = FALSE, digits = 8)
