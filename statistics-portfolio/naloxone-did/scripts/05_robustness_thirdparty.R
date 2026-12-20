# Step 5: robustness to the treatment definition.
#   pharm_only : treatment = first year with pharmacist dispensing (any method)
#   either     : treatment = first year with pharmacist dispensing OR third-party prescribing (main spec)
#   drop_early : pharmacist-only treatment, dropping the 12 states whose third-party law came earlier
# Same design as 03_main_analysis.R (2005-2016, North Dakota dropped, not-yet-treated controls,
# universal base period, 999 state-cluster bootstrap draws). Each run unweighted and population-weighted.
# Usage (from the project root): Rscript scripts/05_robustness_thirdparty.R
suppressPackageStartupMessages({library(did); library(dplyr)})
set.seed(42)

y   <- read.csv("data/clean/state_year_opioid_rates_1999_2024.csv")
law <- read.csv("data/clean/naloxone_law_state_year.csv")
pop <- read.csv("data/clean/state_year_drug_deaths_1999_2016.csv") %>%
  filter(year >= 2005, year <= 2016) %>% group_by(state) %>% summarise(pop = mean(population))
first <- function(flag) law %>% filter(flag) %>% group_by(state) %>% summarise(G = min(year))
G_pharm  <- first(law$pharm_any == 1)
G_either <- first(law$pharm_any == 1 | law$third_party == 1)
G_third  <- first(law$third_party == 1)
early <- inner_join(G_pharm, G_third, by = "state", suffix = c("_p", "_t")) %>%
  filter(G_t < G_p) %>% pull(state)

run <- function(G, drop = character(0), weighted = FALSE) {
  d <- y %>% left_join(G, by = "state") %>% left_join(pop, by = "state") %>%
    mutate(G = ifelse(is.na(G) | G > 2016, 0, G)) %>%
    filter(year >= 2005, year <= 2016, state != "North Dakota", !state %in% drop) %>%
    mutate(id = as.integer(factor(state)))
  cs <- att_gt("opioid_rate", "year", "id", "G", data = d, control_group = "notyettreated",
               base_period = "universal", weightsname = if (weighted) "pop" else NULL,
               allow_unbalanced_panel = TRUE, bstrap = TRUE, biters = 999, clustervars = "id")
  es <- aggte(cs, type = "dynamic", min_e = -8, max_e = 3, na.rm = TRUE)
  ov <- aggte(cs, type = "dynamic", min_e = 0, max_e = 3, na.rm = TRUE)
  pre <- es$egt <= -2
  data.frame(states = n_distinct(d$state), treated_by_2016 = n_distinct(d$state[d$G > 0]),
             avg_post = ov$overall.att, se = ov$overall.se,
             lo = ov$overall.att - 1.96 * ov$overall.se, hi = ov$overall.att + 1.96 * ov$overall.se,
             pre_min = min(es$att.egt[pre]), pre_max = max(es$att.egt[pre]),
             pre_sig = paste0(sum(abs(es$att.egt[pre] / es$se.egt[pre]) > 1.96, na.rm = TRUE), "/", sum(pre)))
}

specs <- list(pharm_only = list(G_pharm, character(0)), either = list(G_either, character(0)),
              drop_early = list(G_pharm, early))
tab <- do.call(rbind, lapply(names(specs), function(s) do.call(rbind, lapply(c(FALSE, TRUE), function(w)
  cbind(spec = paste(s, if (w) "pop-weighted" else "unweighted"), run(specs[[s]][[1]], specs[[s]][[2]], w))))))
cat("Early third-party states (dropped in drop_early):", paste(early, collapse = ", "), "\n\n")
print(mutate(tab, across(where(is.numeric), ~ round(.x, 2))))
write.csv(tab, "output/robustness_treatment_definition.csv", row.names = FALSE)
