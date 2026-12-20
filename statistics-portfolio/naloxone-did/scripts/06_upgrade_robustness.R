# Step 6 (backup slide): incremental effect of upgrading from standing-order pharmacist access to
# pharmacist DIRECT authority, among states that already had pharmacist access.
# Sample(s0): states with pharmacist access in effect by year s0; years s0..2021 (law data end Jan 2022).
#   Treated  = states upgrading to direct authority after s0 (cohort = first direct-authority year)
#   Controls = standing-order-only states (Colorado upgrades in 2022, outside the window)
#   Dropped  = states whose first pharmacist access was already direct authority
# Only four treated states per specification, so treat results as suggestive at most.
# Usage (from the project root): Rscript scripts/06_upgrade_robustness.R
suppressPackageStartupMessages({library(did); library(dplyr)})
set.seed(42)

y   <- read.csv("data/clean/state_year_opioid_rates_1999_2024.csv")
law <- read.csv("data/clean/naloxone_law_state_year.csv")
pop <- read.csv("data/clean/state_year_drug_deaths_1999_2016.csv") %>% filter(year == 2016) %>%
  select(state, pop = population)
first <- function(v) law %>% filter(.data[[v]] == 1) %>% group_by(state) %>% summarise(y = min(year))
adopt <- full_join(rename(first("pharm_any"), A = y), rename(first("pharm_direct"), D = y), by = "state")

run <- function(s0, weighted) {
  keep <- adopt %>% filter(!is.na(A), A <= s0, is.na(D) | D > A, is.na(D) | D > s0)
  d <- y %>% inner_join(keep, by = "state") %>% left_join(pop, by = "state") %>%
    filter(year >= s0, year <= 2021) %>%
    mutate(G = ifelse(is.na(D) | D > 2021, 0, D), id = as.integer(factor(state)))
  cs <- att_gt("opioid_rate", "year", "id", "G", data = d, control_group = "notyettreated",
               base_period = "universal", weightsname = if (weighted) "pop" else NULL,
               allow_unbalanced_panel = TRUE, bstrap = TRUE, biters = 999, clustervars = "id")
  ov <- aggte(cs, type = "dynamic", min_e = 0, na.rm = TRUE)
  tr <- d %>% filter(G > 0) %>% distinct(state, G)
  data.frame(spec = sprintf("start %d, %s", s0, if (weighted) "pop-weighted" else "unweighted"),
             n_states = n_distinct(d$state),
             treated = paste(sprintf("%s (%d)", tr$state, tr$G), collapse = ", "),
             avg_post = ov$overall.att, se = ov$overall.se,
             lo = ov$overall.att - 1.96 * ov$overall.se, hi = ov$overall.att + 1.96 * ov$overall.se)
}
tab <- do.call(rbind, lapply(c(2015, 2016), function(s0) rbind(run(s0, FALSE), run(s0, TRUE))))
print(mutate(tab, across(where(is.numeric), ~ round(.x, 2))))
write.csv(tab, "output/robustness_upgrade_direct_authority.csv", row.names = FALSE)
