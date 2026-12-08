suppressPackageStartupMessages(library(ggplot2))

dir.create("results", showWarnings = FALSE)
set.seed(42)

n_samples <- 120L
latent <- rnorm(n_samples)
rna_mat <- outer(latent, c(rep(0.8, 10), rep(0, 30))) + matrix(rnorm(n_samples * 40, sd = 0.8), nrow = n_samples)
prot_mat <- outer(latent, c(rep(0.75, 10), rep(0, 20))) + matrix(rnorm(n_samples * 30, sd = 0.8), nrow = n_samples)

cor_pairs <- lapply(seq_len(10), function(i) {
r_val <- stats::cor(rna_mat[, i], prot_mat[, i], method = "pearson")
data.frame(
feature_pair = sprintf("PAIR_%02d", i),
pearson_r = round(r_val, 4),
abs_r = round(abs(r_val), 4),
stringsAsFactors = FALSE
)
})
cor_df <- do.call(rbind, cor_pairs)
write.csv(cor_df, "results/paired_assay_concordance.csv", row.names = FALSE)

p <- ggplot(cor_df, aes(x = reorder(feature_pair, pearson_r), y = pearson_r)) +
geom_col(fill = "#2b5c8f", width = 0.65) +
coord_flip(ylim = c(-0.2, 1.0)) +
labs(
title = "Cross-Assay Feature Concordance (RNA vs. Protein)",
x = "Matched Feature Pair",
y = "Pearson Correlation (r)"
) +
theme_minimal(base_size = 11)

ggsave("results/paired_assay_concordance.png", plot = p, width = 7.6, height = 4.6, dpi = 300)
