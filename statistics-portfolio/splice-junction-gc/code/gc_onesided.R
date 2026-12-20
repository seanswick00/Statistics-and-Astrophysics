# STAT 554 project: one-sided versions of the three tests (H1: mean GC of EI windows > N windows)
# These are the p-values shown on the final results slide. Run from the project folder:
#   setwd("path/to/stat554_project"); source("code/gc_onesided.R")
library(ggplot2)
dir.create("figures", showWarnings = FALSE)

dna <- read.csv("data/dna.csv"); dna$row_id <- seq_len(nrow(dna))
bits <- as.matrix(dna[, 1:180])
is_gc <- (bits[, seq(2, 180, by = 3)] == 1) | (bits[, seq(3, 180, by = 3)] == 1)
dna$gc <- rowMeans(is_gc[, -(29:32)])
samp <- read.csv("data/sample_ei_vs_n.csv")
m <- merge(samp[, c("row_id", "group")], dna[, c("row_id", "gc")], by = "row_id")
ei <- m$gc[m$group == "EI"]; nn <- m$gc[m$group == "N"]

# Welch t-test, one-sided (also gives a 95% lower confidence bound for the difference)
tt1 <- t.test(ei, nn, alternative = "greater"); tt1          # p = 0.0886, lower bound -0.0078
# Two-sided 95% CI shown on the slide
t.test(ei, nn)$conf.int                                      # (-0.0161, 0.0860)

# Permutation test, one-sided (same seed and shuffling as the two-sided version)
set.seed(554); B <- 10000; obs <- mean(ei) - mean(nn); pooled <- c(ei, nn)
perm <- replicate(B, { x <- sample(pooled); mean(x[1:48]) - mean(x[49:96]) })
p_perm1 <- (sum(perm >= obs - 1e-12) + 1) / (B + 1)
p_perm1                                                      # 0.0938

# Wilcoxon rank-sum, one-sided
w1 <- wilcox.test(ei, nn, alternative = "greater", exact = FALSE); w1   # p = 0.0524

# One-sided permutation figure (right tail only)
ink <- "#0b0b0b"; muted <- "#52514e"; grid <- "#d9d8d4"
th <- theme_minimal(base_size = 15) +
  theme(text = element_text(colour = ink), axis.text = element_text(colour = muted),
        panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
        panel.grid.major.y = element_line(colour = grid, linewidth = 0.4), plot.margin = margin(8, 12, 8, 8))
p5 <- ggplot(data.frame(perm), aes(perm)) +
  geom_histogram(bins = 50, fill = "#a9a8a2", colour = "white", linewidth = 0.3) +
  geom_vline(xintercept = obs, colour = "#2a78d6", linewidth = 1.1) +
  annotate("text", x = obs + 0.004, y = Inf, label = sprintf("observed\ndifference\n%+.3f", obs), hjust = 0, vjust = 1.3, size = 4.4, colour = ink, lineheight = 0.95) +
  labs(x = "Mean GC difference (EI minus N) after shuffling labels", y = "Number of shuffles") + th
ggsave("figures/fig5_perm_onesided.png", p5, width = 6.4, height = 4.2, dpi = 200, bg = "white")
