# Step 3: main analysis. Callaway-Sant'Anna staggered difference-in-differences + HonestDiD.
#
# Estimand   ATT(g,t) = E[Y_t(1) - Y_t(0) | G = g], aggregated by years since adoption (e = t - g)
# Treatment  first year a state lets people get naloxone without their own prescription:
#            pharmacist dispensing (any method) OR third-party prescribing, in effect >= half the year
# Outcome    age-adjusted opioid overdose deaths per 100,000 (CDC WONDER via KFF)
# Sample     49 states + DC (North Dakota dropped: most counts suppressed), 2005-2016.
#            2016 is the last year with not-yet-treated comparison states.
# Estimator  did::att_gt, not-yet-treated controls, universal base period (g - 1),
#            999 state-cluster bootstrap draws
# Sensitivity HonestDiD (Rambachan & Roth 2023): relative magnitudes (Mbar) and smoothness (M = 0
#            means the pre-adoption differential trend continues linearly)
#
# Usage (from the project root):
#   Rscript scripts/03_main_analysis.R                       # main spec: unweighted, either law
#   Rscript scripts/03_main_analysis.R weighted              # population-weighted (backup slide)
#   Rscript scripts/03_main_analysis.R pharm_only            # treatment = pharmacist dispensing only
#   Rscript scripts/03_main_analysis.R weighted pharm_only
suppressPackageStartupMessages({library(did); library(HonestDiD); library(dplyr)})
set.seed(42)

args <- commandArgs(trailingOnly = TRUE)
WEIGHTED   <- "weighted"   %in% args
PHARM_ONLY <- "pharm_only" %in% args
tag <- paste0(if (PHARM_ONLY) "_pharmonly" else "", if (WEIGHTED) "_popw" else "")

y   <- read.csv("data/clean/state_year_opioid_rates_1999_2024.csv")
law <- read.csv("data/clean/naloxone_law_state_year.csv") %>%
  mutate(treat = if (PHARM_ONLY) pharm_any else as.integer(pharm_any == 1 | third_party == 1)) %>%
  select(state, year, treat)
d <- merge(y, law, by = c("state", "year"))
G <- d %>% filter(treat == 1) %>% group_by(state) %>% summarise(G = min(year))
d <- d %>% left_join(G, by = "state") %>%
  mutate(G = ifelse(is.na(G), 0, G)) %>%                # 0 = never treated (did convention)
  filter(year >= 2005, year <= 2016, state != "North Dakota") %>%
  mutate(id = as.integer(factor(state)))

# population weight: each state's average 2005-2016 population (did needs one weight per unit)
pop <- read.csv("data/clean/state_year_drug_deaths_1999_2016.csv") %>%
  filter(year >= 2005, year <= 2016) %>% group_by(state) %>% summarise(pop = mean(population))
d <- left_join(d, pop, by = "state")
stopifnot(!any(is.na(d$pop)))

cs <- att_gt(yname = "opioid_rate", tname = "year", idname = "id", gname = "G", data = d,
             control_group = "notyettreated", base_period = "universal",
             weightsname = if (WEIGHTED) "pop" else NULL,
             allow_unbalanced_panel = TRUE, bstrap = TRUE, biters = 999, clustervars = "id")
es <- aggte(cs, type = "dynamic", min_e = -8, max_e = 3, na.rm = TRUE)
ov <- aggte(cs, type = "dynamic", min_e = 0,  max_e = 3, na.rm = TRUE)

cat(sprintf("Spec: %s, %s\n", if (WEIGHTED) "population-weighted" else "unweighted",
            if (PHARM_ONLY) "pharmacist dispensing only" else "pharmacist dispensing or third-party prescribing"))
cat("Cohorts (adoption year: states):\n"); print(table(d$G[!duplicated(d$id)]))
cat("\nEvent study:\n"); print(data.frame(e = es$egt, att = round(es$att.egt, 2), se = round(es$se.egt, 2)))
cat(sprintf("\nAverage effect, e = 0-3: %.2f (SE %.2f, 95%% CI %.2f to %.2f)\n", ov$overall.att, ov$overall.se,
            ov$overall.att - 1.96 * ov$overall.se, ov$overall.att + 1.96 * ov$overall.se))

write.csv(data.frame(e = es$egt, att = es$att.egt, se = es$se.egt),
          paste0("output/event_study", tag, ".csv"), row.names = FALSE)
write.csv(data.frame(g = cs$group, t = cs$t, att = cs$att, se = cs$se),
          paste0("output/att_gt", tag, ".csv"), row.names = FALSE)
write.csv(data.frame(avg_effect = ov$overall.att, se = ov$overall.se,
                     lo = ov$overall.att - 1.96 * ov$overall.se, hi = ov$overall.att + 1.96 * ov$overall.se),
          paste0("output/average_effect", tag, ".csv"), row.names = FALSE)

# ---- HonestDiD ------------------------------------------------------------------------------
# event-study coefficients and covariance from the influence function, dropping the base year e = -1
keep  <- es$egt != -1
beta  <- es$att.egt[keep]
inf   <- es$inf.function$dynamic.inf.func.e[, keep]
sigma <- t(inf) %*% inf / nrow(inf)^2
npre  <- sum(es$egt[keep] < 0); npost <- sum(es$egt[keep] >= 0)
lvec  <- rep(1 / npost, npost)                       # target: average of e = 0..3

orig <- constructOriginalCS(beta, sigma, npre, npost, l_vec = lvec)
rm   <- createSensitivityResults_relativeMagnitudes(beta, sigma, npre, npost, l_vec = lvec,
                                                    Mbarvec = seq(0, 1.5, by = 0.25))
sd   <- createSensitivityResults(beta, sigma, npre, npost, l_vec = lvec,
                                 Mvec = c(0, 0.25, 0.5, 1), method = "C-LF")
cat("\nHonestDiD, original CI:\n"); print(orig)
cat("\nRelative magnitudes (Mbar):\n"); print(rm)
cat("\nSmoothness (M = 0: pre-adoption differential trend continues linearly):\n"); print(sd)

out <- bind_rows(
  data.frame(restriction = "original", param = NA, lb = orig$lb, ub = orig$ub),
  data.frame(restriction = "relative_magnitudes", param = rm$Mbar, lb = rm$lb, ub = rm$ub),
  data.frame(restriction = "smoothness", param = sd$M, lb = sd$lb, ub = sd$ub))
write.csv(out, paste0("output/honestdid", tag, ".csv"), row.names = FALSE)
