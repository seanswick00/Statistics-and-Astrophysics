# STAT 554 project: do EI splice-junction windows differ in GC content from N (no-junction) windows?
# Base R only (no packages needed).
# Run from the project folder (the one that contains data/ and code/):
#   setwd("path/to/stat554_project"); source("code/gc_analysis.R")

# ---- 1. Load and decode -------------------------------------------------
dna <- read.csv("data/dna.csv")
dna$row_id <- seq_len(nrow(dna))

bits  <- as.matrix(dna[, 1:180])               # 60 letters x 3 bits (A=100, C=010, G=001, T=000)
is_C  <- bits[, seq(2, 180, by = 3)] == 1
is_G  <- bits[, seq(3, 180, by = 3)] == 1
is_gc <- is_C | is_G                           # rows x 60, TRUE where the letter is G or C
dna$gc <- rowMeans(is_gc[, -(29:32)])          # GC fraction, skipping the 4 junction-motif positions

# ---- 2. The sample (48 EI + 48 N, drawn with seed 554 in analysis.py, duplicates removed) ----
samp <- read.csv("data/sample_ei_vs_n.csv")    # columns: row_id, class, group, gc
m <- merge(samp, dna[, c("row_id", "gc")], by = "row_id", suffixes = c("_py", "_r"))
stopifnot(nrow(m) == 96, isTRUE(all.equal(m$gc_py, m$gc_r)))   # sanity check: R decoding matches Python
m$group <- factor(m$group, levels = c("EI", "N"))
ei <- m$gc_r[m$group == "EI"]
nn <- m$gc_r[m$group == "N"]

# ---- 3. EDA ---------------------------------------------------------------
tapply(m$gc_r, m$group, function(x) c(n = length(x), mean = mean(x), sd = sd(x), median = median(x)))

boxplot(gc_r ~ group, data = m, names = c("EI junction", "N (no junction)"),
        ylab = "GC fraction of window", main = "GC content by window type",
        col = c("#2a78d6", "#eb6834"))
stripchart(gc_r ~ group, data = m, vertical = TRUE, method = "jitter", pch = 16, add = TRUE)

# ---- 4. Assumption checks for the t-test ------------------------------------
shapiro.test(ei)                               # normality, EI
shapiro.test(nn)                               # normality, N
par(mfrow = c(1, 2))
qqnorm(ei, main = "EI junction"); qqline(ei)
qqnorm(nn, main = "N (no junction)"); qqline(nn)
par(mfrow = c(1, 1))
# Equal variances: Levene's test = ANOVA on absolute deviations from the group center
dev_mean   <- abs(m$gc_r - ave(m$gc_r, m$group, FUN = mean))     # classic Levene (center = mean)
dev_median <- abs(m$gc_r - ave(m$gc_r, m$group, FUN = median))   # Brown-Forsythe (center = median)
summary(aov(dev_mean   ~ group, data = m))     # p = 0.27
summary(aov(dev_median ~ group, data = m))     # p = 0.26
sd(ei) / sd(nn)

# ---- 5. Parametric: Welch two-sample t-test (two-sided) ---------------------
tt <- t.test(ei, nn)                           # Welch is R's default
tt
sp <- sqrt(((length(ei) - 1) * var(ei) + (length(nn) - 1) * var(nn)) / (length(ei) + length(nn) - 2))
cohens_d <- (mean(ei) - mean(nn)) / sp
cohens_d

# ---- 6. Resampling: permutation test on the difference in means -----------
set.seed(554)
B      <- 10000
obs    <- mean(ei) - mean(nn)
pooled <- c(ei, nn)
perm   <- replicate(B, {
  x <- sample(pooled)                          # shuffle the group labels
  mean(x[1:48]) - mean(x[49:96])
})
p_perm <- (sum(abs(perm) >= abs(obs) - 1e-12) + 1) / (B + 1)
p_perm                                         # 0.190481 with set.seed(554)
hist(perm, breaks = 50, col = "grey80", border = "white",
     main = "Permutation null distribution", xlab = "Difference in mean GC fraction (EI - N)")
abline(v = c(obs, -obs), col = c("#2a78d6", "grey40"), lwd = 2, lty = c(1, 2))

# ---- 7. Rank-based: Mann-Whitney U (Wilcoxon rank-sum) ---------------------------
wilcox.test(ei, nn, exact = FALSE)             # exact = FALSE because GC fractions have ties
