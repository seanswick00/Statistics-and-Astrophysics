# STAT 544 -- Parametric hurricane cat bond trigger: Poisson vs Negative Binomial
# Trigger design modeled on the World Bank Jamaica "cat-in-a-grid" bonds:
#   a storm qualifies if any track point inside the box has central pressure <= 960 mb;
#   payout per qualifying storm slides linearly from 30% (960 mb) to 100% (<= 920 mb);
#   annual loss to investors is capped at 100% of principal.
# Data: IBTrACS v04r01, North Atlantic file (ibtracs.NA.list.v04r01.csv)

library(dplyr)
library(MASS)     # glm.nb / fitdistr
library(ggplot2)
set.seed(544)

# ---- Trigger parameters (change these to run scenarios) ----
YEARS   <- 1980:2025
BOX     <- list(lat = c(24, 31), lon = c(-98, -79))   # Gulf of Mexico + Florida
P_ATTACH <- 960   # mb: storms at or below this qualify (30% payout)
P_EXHAUST <- 920  # mb: at or below this, 100% payout
MIN_PAY  <- 0.30

# ---- Read data (row 2 of the file is a units row) ----
hdr <- names(read.csv("data/ibtracs.NA.list.v04r01.csv", nrows = 1))
ib  <- read.csv("data/ibtracs.NA.list.v04r01.csv", skip = 2, header = FALSE,
                col.names = hdr, na.strings = c(" ", ""), stringsAsFactors = FALSE)
# NOTE: na.strings must NOT include "NA" -- "NA" is the North Atlantic basin code.

trk <- ib %>%
  transmute(SID, SEASON = as.integer(SEASON), TRACK_TYPE,
            LAT = as.numeric(LAT), LON = as.numeric(LON),
            PRES = coalesce(as.numeric(USA_PRES), as.numeric(WMO_PRES))) %>%
  filter(SEASON %in% YEARS, TRACK_TYPE == "main")

# ---- Qualifying events: min pressure while inside the box, one row per storm ----
events <- trk %>%
  filter(between(LAT, BOX$lat[1], BOX$lat[2]), between(LON, BOX$lon[1], BOX$lon[2])) %>%
  group_by(SID, SEASON) %>%
  summarise(minP = min(PRES, na.rm = TRUE), .groups = "drop") %>%
  filter(is.finite(minP), minP <= P_ATTACH) %>%
  mutate(pay = pmin(1, pmax(MIN_PAY,
           MIN_PAY + (1 - MIN_PAY) * (P_ATTACH - minP) / (P_ATTACH - P_EXHAUST))))

counts <- events %>% count(SEASON, name = "N") %>%
  right_join(data.frame(SEASON = YEARS), by = "SEASON") %>%
  mutate(N = coalesce(N, 0L)) %>% arrange(SEASON)
x <- counts$N; n <- length(x)

cat("Qualifying events:", nrow(events), "\n")
cat(sprintf("Mean %.3f  Var %.3f  Dispersion %.2f\n", mean(x), var(x), var(x) / mean(x)))
print(table(x))

# ---- Fit both models ----
lam   <- mean(x)
ll_p  <- sum(dpois(x, lam, log = TRUE))
nbfit <- glm.nb(x ~ 1)
r     <- nbfit$theta
mu    <- exp(coef(nbfit)[1])
ll_nb <- as.numeric(logLik(nbfit))

LR <- 2 * (ll_nb - ll_p)
p_LR <- 0.5 * pchisq(LR, df = 1, lower.tail = FALSE)  # boundary: 50:50 chi-sq mixture
disp_stat <- (n - 1) * var(x) / lam
cat(sprintf("\nPoisson lambda = %.3f | NB mu = %.3f, size r = %.3f\n", lam, mu, r))
cat(sprintf("LR = %.2f, p = %.4f (boundary-corrected)\n", LR, p_LR))
cat(sprintf("AIC: Poisson %.2f, NB %.2f\n", -2 * ll_p + 2, -2 * ll_nb + 4))
cat(sprintf("Dispersion test: stat %.1f on %d df, p = %.4f\n",
            disp_stat, n - 1, pchisq(disp_stat, n - 1, lower.tail = FALSE)))

# ---- Observed vs expected frequency table ----
k <- 0:4
gof <- data.frame(
  N = c(as.character(k), ">=5"),
  Observed = c(sapply(k, function(j) sum(x == j)), sum(x >= 5)),
  Poisson  = n * c(dpois(k, lam), ppois(4, lam, lower.tail = FALSE)),
  NegBin   = n * c(dnbinom(k, size = r, mu = mu), pnbinom(4, size = r, mu = mu, lower.tail = FALSE)))
print(gof, digits = 3)

# ---- Attachment probability (closed form) ----
att_p  <- 1 - exp(-lam)
att_nb <- 1 - (r / (r + mu))^r
cat(sprintf("\nAttachment prob P(N>=1): empirical %.3f | Poisson %.3f | NB %.3f\n",
            mean(x >= 1), att_p, att_nb))

# ---- Expected loss by Monte Carlo (compound model) ----
# Annual loss = min(1, sum of per-event payouts); payouts resampled from observed events
sim_loss <- function(Ndraw) {
  sapply(Ndraw, function(N) if (N == 0) 0 else min(1, sum(sample(events$pay, N, TRUE))))
}
M <- 100000
Lp  <- sim_loss(rpois(M, lam))
Lnb <- sim_loss(rnbinom(M, size = r, mu = mu))
emp_loss <- events %>% group_by(SEASON) %>% summarise(L = min(1, sum(pay))) %>%
  right_join(data.frame(SEASON = YEARS), by = "SEASON") %>% mutate(L = coalesce(L, 0))

summary_tbl <- data.frame(
  Model = c("Empirical", "Poisson", "Neg. Binomial"),
  P_attach = c(mean(x >= 1), mean(Lp > 0), mean(Lnb > 0)),
  P_2plus  = c(mean(x >= 2), 1 - ppois(1, lam), 1 - pnbinom(1, size = r, mu = mu)),
  Exp_loss = c(mean(emp_loss$L), mean(Lp), mean(Lnb)),
  P_full_loss = c(mean(emp_loss$L >= 1), mean(Lp >= 1), mean(Lnb >= 1)))
print(summary_tbl, digits = 3)

# ---- Bootstrap CIs for attachment probability (resample seasons, refit) ----
B <- 2000
boot <- t(replicate(B, {
  xb <- sample(x, n, replace = TRUE)
  lb <- mean(xb)
  rb <- tryCatch(suppressWarnings(fitdistr(xb, "negative binomial")$estimate["size"]),
                 error = function(e) 1e6)
  c(pois = 1 - exp(-lb), nb = 1 - (rb / (rb + lb))^rb)
}))
cat("\nBootstrap 95% CI, P(N>=1):\n"); print(apply(boot, 2, quantile, c(.025, .975)), digits = 3)

# ---- Plot ----
plot_df <- data.frame(N = 0:6) %>%
  mutate(Observed = sapply(N, function(j) sum(x == j)),
         Poisson = n * dpois(N, lam),
         Negative_Binomial = n * dnbinom(N, size = r, mu = mu))
p <- ggplot(plot_df, aes(N)) +
  geom_col(aes(y = Observed), fill = "grey75") +
  geom_line(aes(y = Poisson, colour = "Poisson")) + geom_point(aes(y = Poisson, colour = "Poisson")) +
  geom_line(aes(y = Negative_Binomial, colour = "Negative Binomial")) +
  geom_point(aes(y = Negative_Binomial, colour = "Negative Binomial")) +
  labs(title = "Triggering storms per season: Gulf + Florida box, <= 960 mb",
       x = "Qualifying storms per season", y = "Number of seasons", colour = "Model") +
  theme_minimal()
ggsave("trigger_counts_fit.png", p, width = 7, height = 4.5, dpi = 150)
