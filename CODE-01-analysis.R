#!/usr/bin/env Rscript
# CODE-01-analysis.R
# Reproduces the estimates in the research letter from DATA-01 to DATA-03.
# Base R only.
# Writes RESULTS-01 to RESULTS-04, then checks the published values and stops if any differs.

trials <- read.csv("DATA-01-trials.csv", stringsAsFactors = FALSE)
counts <- read.csv("DATA-02-group-counts.csv", stringsAsFactors = FALSE)
bench  <- read.csv("DATA-03-benchmarks.csv", stringsAsFactors = FALSE)
is_true <- function(x) tolower(as.character(x)) == "true"
for (v in c("has_results", "puerto_rico_site", "race_usable_registry", "sex_usable_registry"))
  trials[[v]] <- is_true(trials[[v]])

GROUPS <- c("Asian", "Black", "Hispanic/Latinx", "Female", "AI/AN")
NHANES <- c("Asian", "Black", "Hispanic/Latinx", "Female")
BM  <- setNames(bench$percent, bench$group)[GROUPS]   # population share, %
BSE <- setNames(bench$se_pct,  bench$group)[GROUPS]   # standard error of that share, %

d <- merge(counts, trials, by = "nct")
d$us_only <- d$geography_analysis == "US-only"
d$domain4 <- ifelse(d$ckm_domain %in% c("HF", "CKD", "ASCVD"), "cardio-renal",
             ifelse(d$ckm_domain %in% c("obesity/weight", "type 2 diabetes", "MASLD"), "metabolic",
             ifelse(d$ckm_domain == "pregnancy", "pregnancy", "other")))
LEAD <- c("Non-US-led multinational", "US-led multinational", "US-only")
d$lead    <- factor(d$lead_country, levels = LEAD)
d$lead_ne <- factor(d$lead_country_named_entity, levels = LEAD)

# ---- Estimator ---------------------------------------------------------------
# Logit of each trial's proportion (0.5 added to both cells only when a cell is 0),
# then random-effects meta-regression: Paule-Mandel between-trial variance,
# Knapp-Hartung t intervals and P values.
rema <- function(dat, rhs = ~ 1) {
  x <- dat$count; n <- dat$denominator
  a <- ifelse(x == 0 | x == n, 0.5, 0)
  y <- log((x + a) / (n - x + a)); v <- 1 / (x + a) + 1 / (n - x + a)
  X <- model.matrix(rhs, data = dat)
  qx <- qr(X)
  if (qx$rank < ncol(X)) X <- X[, sort(qx$pivot[seq_len(qx$rank)]), drop = FALSE]
  k <- nrow(X); p <- ncol(X)
  wls <- function(t2) {
    w <- 1 / (v + t2); A <- crossprod(X, w * X); b <- drop(solve(A, crossprod(X, w * y)))
    list(b = b, Ainv = solve(A), Q = sum(w * (y - drop(X %*% b))^2), w = w)
  }
  g <- function(t2) wls(t2)$Q - (k - p)
  tau2 <- if (g(0) <= 0) 0 else uniroot(g, c(0, 100), tol = 1e-12)$root
  f <- wls(tau2)
  se <- sqrt(diag(f$Ainv) * f$Q / (k - p)); tq <- qt(0.975, k - p)
  list(b = f$b, lo = f$b - tq * se, hi = f$b + tq * se,
       p = 2 * pt(-abs(f$b / se), k - p), k = k, tau2 = tau2, w = f$w)
}
or_row <- function(family, group, model, f, term) {
  i <- match(term, names(f$b))
  data.frame(family = family, group = group, model = model, trials = f$k,
             or = exp(f$b[i]), lo = exp(f$lo[i]), hi = exp(f$hi[i]), p = f$p[i])
}

# ---- RESULTS-02: participation-to-prevalence ratios --------------------------
rows <- list()
for (g in GROUPS) {
  dg <- d[d$group == g, ]
  for (st in c("US-only", "Multinational", "All trials")) {
    s <- switch(st, "US-only" = dg[dg$us_only, ], "Multinational" = dg[!dg$us_only, ], dg)
    f <- rema(s)
    r <- plogis(c(f$b, f$lo, f$hi)) * 100 / BM[[g]]
    row <- data.frame(group = g, stratum = st, trials = f$k, participants = sum(s$denominator),
                      ppr = r[1], lo = r[2], hi = r[3], lo_with_benchmark_se = NA,
                      hi_with_benchmark_se = NA, multinational_weight_pct = NA)
    if (g %in% NHANES) {   # interval widened for NHANES sampling error (eMethods 5)
      hw <- sqrt((0.5 * log(r[3] / r[2]))^2 + (qt(0.975, f$k - 1) * BSE[[g]] / BM[[g]])^2)
      row$lo_with_benchmark_se <- r[1] * exp(-hw); row$hi_with_benchmark_se <- r[1] * exp(hw)
    }
    if (st == "All trials") row$multinational_weight_pct <- 100 * sum(f$w[!s$us_only]) / sum(f$w)
    rows[[length(rows) + 1]] <- row
  }
}
PPR <- do.call(rbind, rows)

# ---- RESULTS-03: odds ratios, the 33-test Holm family ------------------------
rows <- list()
for (g in GROUPS) {
  dg <- d[d$group == g, ]
  add <- function(r) rows[[length(rows) + 1]] <<- r
  add(or_row("Geography", g, "US-only vs multinational", rema(dg, ~ us_only), "us_onlyTRUE"))
  add(or_row("Geography", g, "Adjusted for guideline domain", rema(dg, ~ us_only + domain4), "us_onlyTRUE"))
  add(or_row("Geography", g, "Cardio-renal trials only",
             rema(dg[dg$domain4 == "cardio-renal", ], ~ us_only), "us_onlyTRUE"))
  if (g != "AI/AN") {
    add(or_row("Geography", g, "At least 3 registry location records",
               rema(dg[dg$n_sites >= 3, ], ~ us_only), "us_onlyTRUE"))
    add(or_row("Geography", g, "Excluding >500 participants on 1 location record",
               rema(dg[!(dg$n_sites == 1 & dg$denominator > 500), ], ~ us_only), "us_onlyTRUE"))
  }
  add(or_row("Age-adjusted", g, "US-only vs multinational, adjusted for baseline age",
             rema(dg[!is.na(dg$baseline_age_years), ], ~ us_only + baseline_age_years), "us_onlyTRUE"))
  add(or_row("Leadership", g, "US-led vs non-US-led multinational",
             rema(dg, ~ lead), "leadUS-led multinational"))
}
OR <- do.call(rbind, rows)
stopifnot(nrow(OR) == 33)
OR$p_holm <- p.adjust(OR$p, method = "holm")

# ---- RESULTS-01: Table (registry classification) -----------------------------
num <- function(x) formatC(x, format = "d", big.mark = ",")
mq  <- function(x, f = num) { q <- round(quantile(x, c(0.5, 0.25, 0.75))); sprintf("%s (%s-%s)", f(q[1]), f(q[2]), f(q[3])) }
np  <- function(x) sprintf("%d (%.1f%%)", sum(x), 100 * mean(x))
sexc <- merge(counts[counts$group == "Female", ], trials[, c("nct", "geography_registry")], by = "nct")
cols <- list(All = TRUE, "US-only" = "US-only", Multinational = "Multinational")
TAB <- data.frame(characteristic = c("Trials, N", "Participants enrolled, N", "Enrollment, median (IQR)",
  "Start year, median (IQR)", "US sites, median (IQR)", "NIH sponsorship, n (%)", "CKD guideline domain, n (%)",
  "Usable race data in registry, n (%)", "Usable sex data in registry, n (%)",
  "Participants with reported sex, N", "Female, n (%)", "Male, n (%)"))
for (cn in names(cols)) {
  sel <- if (isTRUE(cols[[cn]])) rep(TRUE, nrow(trials)) else trials$geography_registry == cols[[cn]]
  t <- trials[sel, ]
  s <- if (isTRUE(cols[[cn]])) sexc else sexc[sexc$geography_registry == cols[[cn]], ]
  N <- sum(s$denominator); Fm <- sum(s$count)
  TAB[[cn]] <- c(num(nrow(t)), num(sum(t$enrollment)), mq(t$enrollment), mq(t$start_year, as.character), mq(t$n_us_sites),
                 np(t$sponsor_class == "NIH"), np(t$ckm_domain == "CKD"), np(t$race_usable_registry),
                 np(t$sex_usable_registry), num(N),
                 sprintf("%s (%.1f%%)", num(Fm), 100 * Fm / N), sprintf("%s (%.1f%%)", num(N - Fm), 100 * (N - Fm) / N))
}

# ---- RESULTS-04: other reported values ---------------------------------------
ci  <- function(x, lo, hi) sprintf("%.2f (%.2f-%.2f)", x, lo, hi)
wmed <- function(x, w) { o <- order(x); x[o][which(cumsum(w[o]) >= sum(w) / 2)[1]] }
mn  <- trials$geography_analysis == "Multinational"
age <- trials[!is.na(trials$baseline_age_years), ]
la  <- d[d$group == "Asian" & d$us_only & d$nct != "NCT00017953", ]
fla <- rema(la); rla <- plogis(c(fla$b, fla$lo, fla$hi)) * 100 / BM[["Asian"]]
ne  <- sapply(GROUPS, function(g) { f <- rema(d[d$group == g, ], ~ lead_ne)
  i <- match("lead_neUS-led multinational", names(f$b)); ci(exp(f$b[i]), exp(f$lo[i]), exp(f$hi[i])) })
pri <- OR[OR$model == "US-only vs multinational" & OR$group != "AI/AN", ]
sec <- OR[OR$family == "Geography" & OR$model != "US-only vs multinational" & OR$group != "AI/AN", ]
same <- sum(sign(log(sec$or)) == sign(log(pri$or[match(sec$group, pri$group)])))
OTHER <- data.frame(item = c(
  "Trials posting registry results",
  "Enrollment-weighted median start year",
  "Analysis classification: US-only trials (participants)",
  "Analysis classification: multinational trials (participants)",
  "Multinational share of trials, % (of participants, %)",
  "Multinational trials: US-led, non-US-led",
  "Trials whose lead country differs by named legal entity",
  "Puerto Rico site: US-led, non-US-led multinational trials",
  "Trials with baseline age (means, medians)",
  "Mean baseline age, years: US-only, US-led, non-US-led",
  "US-only Asian PPR excluding Look AHEAD (NCT00017953)",
  paste("US-led vs non-US-led OR by named legal entity:", GROUPS),
  "Secondary geography models in the primary direction (excl. AI/AN)"),
  value = c(
  sum(trials$has_results),
  wmed(trials$start_year, trials$enrollment),
  sprintf("%d (%s)", sum(!mn), num(sum(trials$enrollment[!mn]))),
  sprintf("%d (%s)", sum(mn), num(sum(trials$enrollment[mn]))),
  sprintf("%.1f (%.1f)", 100 * mean(mn), 100 * sum(trials$enrollment[mn]) / sum(trials$enrollment)),
  sprintf("%d, %d", sum(trials$lead_country == LEAD[2]), sum(trials$lead_country == LEAD[1])),
  sum(trials$lead_country != trials$lead_country_named_entity),
  sprintf("%d of %d, %d of %d", sum(trials$puerto_rico_site[trials$lead_country == LEAD[2]]), sum(trials$lead_country == LEAD[2]),
          sum(trials$puerto_rico_site[trials$lead_country == LEAD[1]]), sum(trials$lead_country == LEAD[1])),
  sprintf("%d (%d, %d)", nrow(age), sum(age$baseline_age_statistic == "mean"), sum(age$baseline_age_statistic == "median")),
  paste(sprintf("%.1f", tapply(age$baseline_age_years, age$lead_country, mean)[LEAD[c(3, 2, 1)]]), collapse = ", "),
  ci(rla[1], rla[2], rla[3]),
  ne,
  sprintf("%d of %d", same, nrow(sec))))

write.csv(TAB,   "RESULTS-01-table.csv",           row.names = FALSE)
write.csv(PPR,   "RESULTS-02-ppr.csv",             row.names = FALSE)
write.csv(OR,    "RESULTS-03-odds-ratios.csv",     row.names = FALSE)
write.csv(OTHER, "RESULTS-04-other-values.csv",    row.names = FALSE)

# ---- Check against the published values --------------------------------------
got <- c(
  setNames(ci(PPR$ppr, PPR$lo, PPR$hi), paste("PPR", PPR$group, PPR$stratum)),
  setNames(ci(OR$or, OR$lo, OR$hi), paste(OR$family, OR$group, OR$model)),
  setNames(sprintf("%.1f", PPR$multinational_weight_pct[PPR$stratum == "All trials"]),
           paste("Weight", PPR$group[PPR$stratum == "All trials"])),
  setNames(OTHER$value, OTHER$item),
  setNames(unlist(TAB[, -1]), paste("Table", TAB$characteristic, rep(names(TAB)[-1], each = nrow(TAB)))))
pub <- c(
  "PPR Asian US-only" = "0.49 (0.31-0.77)", "PPR Asian Multinational" = "1.42 (0.96-2.06)", "PPR Asian All trials" = "0.96 (0.70-1.31)",
  "PPR Black US-only" = "1.91 (1.49-2.40)", "PPR Black Multinational" = "0.35 (0.29-0.42)", "PPR Black All trials" = "0.75 (0.58-0.96)",
  "PPR Hispanic/Latinx US-only" = "0.54 (0.32-0.91)", "PPR Hispanic/Latinx Multinational" = "1.27 (1.00-1.59)",
  "PPR Hispanic/Latinx All trials" = "0.97 (0.75-1.23)",
  "PPR Female US-only" = "1.45 (1.12-1.69)", "PPR Female Multinational" = "0.86 (0.79-0.94)", "PPR Female All trials" = "1.03 (0.92-1.15)",
  "PPR AI/AN US-only" = "1.62 (1.02-2.55)", "PPR AI/AN Multinational" = "1.33 (0.83-2.13)", "PPR AI/AN All trials" = "1.38 (0.98-1.95)",
  "Geography Asian US-only vs multinational" = "0.31 (0.16-0.60)", "Geography Black US-only vs multinational" = "7.58 (5.30-10.84)",
  "Geography Hispanic/Latinx US-only vs multinational" = "0.40 (0.23-0.69)",
  "Geography Female US-only vs multinational" = "2.93 (1.89-4.54)", "Geography AI/AN US-only vs multinational" = "1.02 (0.47-2.23)",
  "Age-adjusted Asian US-only vs multinational, adjusted for baseline age" = "0.24 (0.11-0.53)",
  "Age-adjusted Black US-only vs multinational, adjusted for baseline age" = "6.48 (4.27-9.86)",
  "Age-adjusted Hispanic/Latinx US-only vs multinational, adjusted for baseline age" = "0.28 (0.15-0.52)",
  "Age-adjusted Female US-only vs multinational, adjusted for baseline age" = "2.02 (1.30-3.16)",
  "Age-adjusted AI/AN US-only vs multinational, adjusted for baseline age" = "1.07 (0.45-2.56)",
  "Leadership Asian US-led vs non-US-led multinational" = "0.42 (0.19-0.91)",
  "Leadership Black US-led vs non-US-led multinational" = "1.03 (0.63-1.69)",
  "Leadership Hispanic/Latinx US-led vs non-US-led multinational" = "2.44 (1.29-4.60)",
  "Leadership Female US-led vs non-US-led multinational" = "1.08 (0.62-1.86)",
  "Weight Asian" = "63.5", "Weight Black" = "56.7", "Weight Hispanic/Latinx" = "66.1", "Weight Female" = "69.4",
  "Trials posting registry results" = "108", "Enrollment-weighted median start year" = "2014",
  "Analysis classification: US-only trials (participants)" = "60 (51,524)",
  "Analysis classification: multinational trials (participants)" = "79 (297,244)",
  "Multinational share of trials, % (of participants, %)" = "56.8 (85.2)",
  "Multinational trials: US-led, non-US-led" = "24, 55",
  "Puerto Rico site: US-led, non-US-led multinational trials" = "13 of 24, 10 of 55",
  "Trials with baseline age (means, medians)" = "101 (98, 3)",
  "Mean baseline age, years: US-only, US-led, non-US-led" = "49.4, 59.7, 60.9",
  "US-only Asian PPR excluding Look AHEAD (NCT00017953)" = "0.51 (0.32-0.81)",
  "Secondary geography models in the primary direction (excl. AI/AN)" = "16 of 16",
  "Table Trials, N All" = "139", "Table Trials, N US-only" = "61", "Table Trials, N Multinational" = "78",
  "Table Participants enrolled, N All" = "348,768", "Table Participants enrolled, N US-only" = "52,301",
  "Table Participants enrolled, N Multinational" = "296,467",
  "Table Start year, median (IQR) All" = "2015 (2010-2019)",
  "Table Usable race data in registry, n (%) US-only" = "24 (39.3%)",
  "Table Usable sex data in registry, n (%) US-only" = "36 (59.0%)",
  "Table Participants with reported sex, N All" = "317,001",
  "Table Female, n (%) US-only" = "21,309 (60.6%)", "Table Female, n (%) Multinational" = "102,212 (36.3%)")
holm_ok <- all(OR$p_holm[OR$model %in% c("US-only vs multinational", "US-only vs multinational, adjusted for baseline age") &
                         OR$group != "AI/AN"] < 0.05) &&
           all(OR$p_holm[OR$family == "Leadership"] >= 0.05)
bad <- names(pub)[got[names(pub)] != pub]
cat(sprintf("Checked %d published values plus the Holm conclusions: %d differ.\n", length(pub), length(bad)))
if (length(bad) || !holm_ok) {
  print(data.frame(published = pub[bad], reproduced = got[bad]))
  stop("Reproduction check failed.")
}
cat("All published values reproduced. Wrote RESULTS-01 to RESULTS-04.\n")
