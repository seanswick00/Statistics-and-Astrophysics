# STAT 554 project: slide figures (R + ggplot2)
# Run from the project folder (contains data/ and code/); writes PNGs to figures/
#   setwd("path/to/stat554_project"); source("code/gc_figures.R")
library(ggplot2)
dir.create("figures", showWarnings = FALSE)

# ---- decode (same as gc_analysis.R) -------------------------------------
dna  <- read.csv("data/dna.csv")
dna$row_id <- seq_len(nrow(dna))
bits <- as.matrix(dna[, 1:180])
is_gc <- (bits[, seq(2, 180, by = 3)] == 1) | (bits[, seq(3, 180, by = 3)] == 1)
dna$gc <- rowMeans(is_gc[, -(29:32)])
dna$seq <- apply(bits, 1, paste, collapse = "")
dna$group <- c("EI", "IE", "N")[dna$class]
dd <- dna[!(duplicated(dna$seq) | duplicated(dna$seq, fromLast = TRUE)), ]   # drop every copy of repeated sequences

samp <- read.csv("data/sample_ei_vs_n.csv")
m <- merge(samp[, c("row_id", "group")], dna[, c("row_id", "gc")], by = "row_id")
m$group <- factor(m$group, levels = c("EI", "N"))
lab <- c(EI = "EI junction", N = "N (no junction)")
m$label <- factor(lab[as.character(m$group)], levels = lab)
cols <- c("EI junction" = "#2a78d6", "N (no junction)" = "#eb6834")
ink <- "#0b0b0b"; muted <- "#52514e"; grid <- "#d9d8d4"

th <- theme_minimal(base_size = 15) +
  theme(text = element_text(colour = ink), axis.text = element_text(colour = muted),
        panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
        panel.grid.major.y = element_line(colour = grid, linewidth = 0.4),
        strip.text = element_text(hjust = 0, face = "plain", size = 14), legend.position = "none",
        plot.margin = margin(8, 12, 8, 8))
save <- function(p, f, w = 6.4, h = 4.2) ggsave(file.path("figures", f), p, width = w, height = h, dpi = 200, bg = "white")

# 1. class counts (all de-duplicated windows)
cnt <- as.data.frame(table(group = factor(dd$group, levels = c("EI", "IE", "N"))))
cnt$label <- factor(c("EI junction", "IE junction", "N (no junction)"), levels = c("EI junction", "IE junction", "N (no junction)"))
p1 <- ggplot(cnt, aes(label, Freq, fill = label)) + geom_col(width = 0.6) +
  geom_text(aes(label = format(Freq, big.mark = ",")), vjust = -0.5, size = 5, colour = ink) +
  scale_fill_manual(values = c("EI junction" = "#2a78d6", "IE junction" = "#a9a8a2", "N (no junction)" = "#eb6834")) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  labs(x = NULL, y = "Number of 60-letter DNA windows") + th
save(p1, "fig1_counts.png")

# 2. GC by group: box + points + mean
p2 <- ggplot(m, aes(label, gc, colour = label, fill = label)) +
  geom_boxplot(alpha = 0.18, colour = muted, outlier.shape = NA, width = 0.45) +
  geom_point(position = position_jitter(width = 0.14, height = 0, seed = 3), size = 2.2, alpha = 0.9, shape = 21, colour = "white", stroke = 0.6) +
  stat_summary(fun = mean, geom = "point", shape = 23, size = 4.2, fill = "white", colour = ink, stroke = 1.2) +
  scale_colour_manual(values = cols) + scale_fill_manual(values = cols) +
  labs(x = NULL, y = "GC fraction of window") + th
save(p2, "fig2_box.png")

# 3. histograms, one panel per group
mu <- aggregate(gc ~ label, m, mean)
p3 <- ggplot(m, aes(gc, fill = label)) +
  geom_histogram(binwidth = 0.045, boundary = 0.3, colour = "white", linewidth = 0.6) +
  geom_vline(data = mu, aes(xintercept = gc), linetype = "dashed", colour = ink, linewidth = 0.7) +
  facet_wrap(~label, ncol = 1) + scale_fill_manual(values = cols) +
  scale_y_continuous(breaks = c(0, 5, 10)) +
  labs(x = "GC fraction of window", y = "Number of windows") + th
save(p3, "fig3_hist.png", h = 4.6)

# 4. normal Q-Q plots (assumption check)
p4 <- ggplot(m, aes(sample = gc, colour = label)) +
  stat_qq_line(colour = muted, linewidth = 0.6) + stat_qq(size = 2, alpha = 0.9) +
  facet_wrap(~label) + scale_colour_manual(values = cols) +
  labs(x = "Theoretical normal quantiles", y = "Observed GC fraction") + th
save(p4, "fig4_qq.png", w = 7.4, h = 3.8)

# 5. permutation null distribution (two-sided; same procedure and seed as gc_analysis.R)
ei <- m$gc[m$group == "EI"]; nn <- m$gc[m$group == "N"]
set.seed(554); B <- 10000; obs <- mean(ei) - mean(nn); pooled <- c(ei, nn)
perm <- replicate(B, { x <- sample(pooled); mean(x[1:48]) - mean(x[49:96]) })
pval <- (sum(abs(perm) >= abs(obs) - 1e-12) + 1) / (B + 1)
cat("permutation p =", pval, "\n")
p5 <- ggplot(data.frame(perm), aes(perm)) +
  geom_histogram(bins = 50, fill = "#a9a8a2", colour = "white", linewidth = 0.3) +
  geom_vline(xintercept = obs, colour = "#2a78d6", linewidth = 1.1) +
  geom_vline(xintercept = -obs, colour = muted, linewidth = 0.9, linetype = "dashed") +
  annotate("text", x = obs + 0.004, y = Inf, label = sprintf("observed\ndifference\n%+.3f", obs), hjust = 0, vjust = 1.3, size = 4.4, colour = ink, lineheight = 0.95) +
  labs(x = "Mean GC difference (EI minus N) after shuffling labels", y = "Number of shuffles") + th
save(p5, "fig5_perm.png")
