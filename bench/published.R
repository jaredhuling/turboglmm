# Models from the help pages, vignettes, and books that accompany public data sets, fitted with
# turboglmm, glmmTMB, and lme4. All maximize the same Laplace approximation (nAGQ = 1) or, for
# Gaussian models, the restricted likelihood. Reports every difference in the log likelihood above 0.001 and in
# estimates above 0.02 standard errors, and what turboglmm says about each fit with its default settings.
#   Rscript bench/published.R [name of one model]
suppressWarnings(suppressMessages({library(turboglmm); library(glmmTMB); library(lme4)})); turboglmm_threads(1)
get_data <- function(name, package) { e <- new.env(); suppressWarnings(utils::data(list = name, package = package, envir = e)); if (exists(name, e)) as.data.frame(get(name, e)) else as.data.frame(getExportedValue(package, name)) }
B <- "binomial"; P <- "poisson"; G <- "gaussian"; N <- "nbinom2"
models <- list(
  # Gaussian
  sleepstudy = list("lme4", "sleepstudy", Reaction ~ Days + (Days | Subject), G), dyestuff = list("lme4", "Dyestuff", Yield ~ 1 + (1 | Batch), G), dyestuff2 = list("lme4", "Dyestuff2", Yield ~ 1 + (1 | Batch), G),
  penicillin = list("lme4", "Penicillin", diameter ~ 1 + (1 | plate) + (1 | sample), G), pastes = list("lme4", "Pastes", strength ~ 1 + (1 | batch / cask), G), cake = list("lme4", "cake", angle ~ recipe * temperature + (1 | recipe:replicate), G),
  instEval = list("lme4", "InstEval", y ~ service * dept + (1 | s) + (1 | d), G), exam = list("mlmRev", "Exam", normexam ~ standLRT + sex + schgend + (standLRT | school), G), hsb82 = list("mlmRev", "Hsb82", mAch ~ meanses * cses + sector * cses + (cses | school), G),
  chem97 = list("mlmRev", "Chem97", score ~ gcsecnt + (1 | lea / school), G), scotsSec = list("mlmRev", "ScotsSec", attain ~ sex + (1 | primary) + (1 | second), G), oxboys = list("nlme", "Oxboys", height ~ age + I(age^2) + (age | Subject), G),
  orthodont = list("nlme", "Orthodont", distance ~ age * Sex + (age | Subject), G), oats = list("nlme", "Oats", yield ~ nitro + Variety + (1 | Block / Variety), G), machines = list("nlme", "Machines", score ~ Machine + (0 + Machine | Worker), G), bodyWeight = list("nlme", "BodyWeight", weight ~ Time * Diet + (Time | Rat), G),
  rail = list("nlme", "Rail", travel ~ 1 + (1 | Rail), G), chickWeight = list("datasets", "ChickWeight", weight ~ Time * Diet + (Time | Chick), G), alfalfa = list("nlme", "Alfalfa", Yield ~ Date * Variety + (1 | Block / Variety), G), btheb = list("HSAUR3", "BtheB", bdi.2m ~ bdi.pre + treatment + drug + length + (1 | drug:length), G),
  # binary and binomial
  cbpp = list("lme4", "cbpp", cbind(incidence, size - incidence) ~ period + (1 | herd), B), verbAgg = list("lme4", "VerbAgg", r2 ~ Anger + Gender + btype + situ + (1 | id) + (1 | item), B), contraception = list("mlmRev", "Contraception", use ~ age + I(age^2) + urban + livch + (urban | district), B),
  guImmun = list("mlmRev", "guImmun", immun ~ kid2p + mom25p + ord + ethn + momEd + husEd + momWork + rural + pcInd81 + (1 | mom) + (1 | comm), B), guPrenat = list("mlmRev", "guPrenat", prenat ~ childAge + motherAge + birthOrd + indig + momEd + husEd + husEmpl + toilet + TV + pcInd81 + ssDist + (1 | mom) + (1 | cluster), B),
  toenail = list("HSAUR3", "toenail", outcome ~ treatment * time + (1 | patientID), B), respiratory = list("HSAUR3", "respiratory", status ~ treatment + month + gender + age + centre + (1 | subject), B), bacteria = list("MASS", "bacteria", y ~ trt + I(week > 2) + (1 | ID), B), ohio = list("geepack", "ohio", resp ~ age * smoke + (1 | id), B),
  schizophrenia = list("HSAUR3", "schizophrenia2", disorder ~ onset * month + (1 | subject), B), ctsib = list("faraway", "ctsib", I(CTSIB == 1) ~ Sex + Age + Height + Weight + Surface + Vision + (1 | Subject), B), orob2 = list("aods3", "orob2", cbind(m, n - m) ~ seed * root + (1 | obs), B, row = "obs"),
  rats = list("aods3", "rats", cbind(m, n - m) ~ group + (1 | obs), B, row = "obs"), wineBinary = list("ordinal", "wine", I(rating %in% c("4", "5")) ~ temp + contact + (1 | judge), B), crowder = list("agridat", "crowder.seeds", cbind(germ, n - germ) ~ gen * extract + (1 | plate), B),
  # counts
  grouseticks = list("lme4", "grouseticks", TICKS ~ YEAR + scale(HEIGHT) + (1 | BROOD) + (1 | LOCATION) + (1 | INDEX), P), epil = list("MASS", "epil", y ~ log(base / 4) * trt + log(age) + V4 + (1 | subject), P), epilObs = list("MASS", "epil", y ~ log(base / 4) * trt + log(age) + V4 + (1 | subject) + (1 | obs), P, row = "obs"),
  arabidopsis = list("lme4", "Arabidopsis", total.fruits ~ nutrient * amd + rack + status + (1 | popu) + (amd * nutrient | gen), P), arabidopsisNB = list("lme4", "Arabidopsis", total.fruits ~ nutrient * amd + rack + status + (1 | popu) + (1 | gen), N), mmmec = list("mlmRev", "Mmmec", deaths ~ uvb + offset(log(expected)) + (1 | nation / region), P),
  owls = list("glmmTMB", "Owls", SiblingNegotiation ~ FoodTreatment * SexParent + offset(log(BroodSize)) + (1 | Nest), P, zi = ~ 1), owlsNB = list("glmmTMB", "Owls", SiblingNegotiation ~ FoodTreatment * SexParent + offset(log(BroodSize)) + (1 | Nest), N, zi = ~ 1), salamanders = list("glmmTMB", "Salamanders", count ~ spp * mined + (1 | site), N),
  salamandersZI = list("glmmTMB", "Salamanders", count ~ spp + mined + (1 | site), P, zi = ~ spp + mined), epil2 = list("glmmTMB", "epil2", y ~ Base * trt + Age + Visit + (Visit | subject), N), beall = list("agridat", "beall.webworms", y ~ spray * lead + (1 | block), N), ship = list("MASS", "ships", incidents ~ year + period + offset(log(service)) + (1 | type), P, keep = quote(service > 0)))
fit_one <- function(k) {
    m <- models[[k]]; d <- get_data(m[[2]], m[[1]]); if (!is.null(m$row)) d[[m$row]] <- factor(seq_len(nrow(d))); if (!is.null(m$keep)) d <- d[eval(m$keep, d), ]
    f <- m[[3]]; if (all.vars(f)[1] %in% names(d) && m[[4]] == B && !is.factor(d[[all.vars(f)[1]]]) && is.character(d[[all.vars(f)[1]]])) d[[all.vars(f)[1]]] <- factor(d[[all.vars(f)[1]]])
    zi <- m$zi; reml <- m[[4]] == G; run <- function(e) { w <- character(); t <- system.time(v <- tryCatch(withCallingHandlers(e(), warning = function(x) { w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") }, message = function(x) { w <<- c(w, conditionMessage(x)); invokeRestart("muffleMessage") }), error = function(e) { w <<- c(w, paste("ERROR", conditionMessage(e))); NULL })); list(v = v, w = unique(gsub("\\s+", " ", w)), t = sum(t[1:2])) }
    fam <- switch(m[[4]], binomial = binomial(), poisson = poisson(), gaussian = gaussian(), nbinom2 = turboglmm::nbinom2())
    a <- run(function() turboglmm(f, d, fam, ziformula = zi, nAGQ = 1, REML = reml)); a2 <- run(function() turboglmm(f, d, fam, ziformula = zi))
    b <- run(function() glmmTMB(f, data = d, family = if (m[[4]] == N) glmmTMB::nbinom2() else fam, ziformula = if (is.null(zi)) ~ 0 else zi, REML = reml))
    l <- if (is.null(zi) && m[[4]] != N) run(function() if (reml) lmer(f, d) else glmer(f, d, fam))
    ll <- function(x) if (is.null(x$v)) NA else as.numeric(logLik(x$v)); ea <- if (!is.null(a$v)) turboglmm::fixef(a$v); sa <- if (!is.null(a$v)) sqrt(diag(vcov(a$v)))
    dif <- function(e, s) if (is.null(e) || is.null(ea)) c(NA, NA) else { n <- intersect(names(ea)[!is.na(ea)], names(e)[!is.na(e)]); c(max(abs(ea[n] - e[n]) / sa[n]), max(abs(s[n] / sa[n] - 1))) }
    vb <- if (!is.null(b$v)) tryCatch(dif(glmmTMB::fixef(b$v)$cond, sqrt(diag(vcov(b$v)$cond))), error = function(e) c(NA, NA)) else c(NA, NA); vl <- if (!is.null(l$v)) dif(lme4::fixef(l$v), sqrt(diag(as.matrix(vcov(l$v))))) else c(NA, NA)
    list(row = data.frame(model = k, n = nrow(d), ll = ll(a), "TMB-ll" = ll(b) - ll(a), "lme4-ll" = if (is.null(l)) NA else ll(l) - ll(a), est.TMB = vb[1], se.TMB = vb[2], est.lme4 = vl[1], se.lme4 = vl[2], t = a$t, t.TMB = b$t, t.lme4 = if (is.null(l)) NA else l$t, conv = !is.null(a$v) && a$v$fit$converged, check.names = FALSE),
         notes = c(if (length(a$w)) paste("turboglmm:", a$w), if (length(setdiff(a2$w, a$w))) paste("turboglmm default:", setdiff(a2$w, a$w)), if (length(b$w)) paste("glmmTMB:", substr(b$w, 1, 150)), if (length(l$w)) paste("lme4:", substr(l$w, 1, 150))), nagq = if (!is.null(a2$v)) a2$v$nAGQ)
}
if (!interactive()) {
    a <- commandArgs(TRUE); k <- if (length(a)) a else names(models); r <- lapply(k, function(i) tryCatch(fit_one(i), error = function(e) list(row = NULL, notes = paste("SETUP ERROR", conditionMessage(e))))); names(r) <- k
    tab <- do.call(rbind, lapply(r, `[[`, "row")); num <- vapply(tab, is.numeric, TRUE); tab[num] <- lapply(tab[num], signif, 3); options(width = 200); print(tab, row.names = FALSE); cat("\n"); for (i in k) if (length(r[[i]]$notes)) cat(i, "\n", paste0("   ", r[[i]]$notes, "\n"), sep = "")
}
