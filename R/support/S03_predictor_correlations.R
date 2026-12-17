# Supporting analysis S03: correlations among the landscape predictors ---------------------------------------------
# Spearman correlations among the landscape predictors of the model (the AEC habitat attributes and the land-cover
# shares under both weightings), for the sampled reaches and for all reaches of the model units. Correlated
# predictors matter for interpretation (SHAP credit is shared between them) more than for prediction.
# The figure shows, per set of reaches, the dendrogram of the predictors (average linkage on 1 - |rho|, with a line
# at |rho| = 0.7) above the heatmap of the correlations in the same order. Pairs above the threshold are listed,
# split into the two weightings of one land-cover class and pairs of different predictors.
# Reads data/interim/model (step 04).
# Writes: data/interim/support/S03/correlations_<set>.csv, pairs_<set>.csv;
#   outputs/support/S03_predictor_correlations_<set>.png; the figure of the supplement (Fig. S2, a page per set of
#   reaches) in outputs/figures/ with its rows of outputs/figure_index.csv

if (!exists("cfg")) source(file.path("R", "functions.R"))
source(file.path("R", "figure_functions.R"))
start_log("S03_predictor_correlations")
suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})
THRESHOLD <- 0.7

labels <- lookup("labels")
landscape <- c(names(HABITAT_FIELDS), LAND_COVER_PREDICTORS)
reaches <- read_csv(path_int("model", "reach_predictors.csv"), show_col_types = FALSE, num_threads = 1)
reaches <- filter(reaches, in_model, !is.na(LDI_HAiFLS_mean))
sampled <- unique(read_csv(path_int("model", "model_table.csv"), show_col_types = FALSE, num_threads = 1,
                           col_select = "ProvReachID")$ProvReachID)
sets <- list(sampled = reaches[reaches$ProvReachID %in% sampled, ], all = reaches)

# Display name: the short label and, for land cover, the weighting
display_name <- labels$short_label[match(landscape, labels$name)]
weighting <- labels$weighting[match(landscape, labels$name)]
display_name <- ifelse(is.na(weighting), display_name, paste0(display_name, " (", weighting, ")"))
class_of <- setNames(labels$short_label[match(landscape, labels$name)], display_name)

# Segments of a dendrogram (hclust) for ggplot: leaves at x = 1..n in the clustering order, joins at their height
dendrogram_segments <- function(tree) {
  n <- length(tree$order)
  leaf_x <- match(seq_len(n), tree$order)
  node_x <- numeric(n - 1)
  segments <- list()
  for (k in seq_len(n - 1)) {
    a <- tree$merge[k, 1]
    b <- tree$merge[k, 2]
    xa <- if (a < 0) leaf_x[-a] else node_x[a]
    xb <- if (b < 0) leaf_x[-b] else node_x[b]
    ya <- if (a < 0) 0 else tree$height[a]
    yb <- if (b < 0) 0 else tree$height[b]
    node_x[k] <- (xa + xb) / 2
    segments[[k]] <- tibble(x = c(xa, xb, xa), xend = c(xa, xb, xb),
                            y = c(ya, yb, tree$height[k]), yend = rep(tree$height[k], 3))
  }
  bind_rows(segments)
}

theme_set(theme_bw(base_size = 9))
pages <- list()
for (set in names(sets)) {
  X <- as.data.frame(sets[[set]][, landscape])
  names(X) <- display_name
  rho <- cor(X, method = "spearman", use = "pairwise.complete.obs")
  write_csv(as_tibble(rho, rownames = "predictor"), path_int("support", "S03", paste0("correlations_", set, ".csv")))

  pairs <- as_tibble(as.data.frame(as.table(rho))) %>%
    rename(a = Var1, b = Var2, rho = Freq) %>%
    mutate(a = as.character(a), b = as.character(b)) %>%
    filter(a < b, abs(rho) >= THRESHOLD) %>%
    mutate(same_class = class_of[a] == class_of[b]) %>%
    arrange(same_class, desc(abs(rho)))
  write_csv(pairs, path_int("support", "S03", paste0("pairs_", set, ".csv")))
  log_msg(set, " reaches (", nrow(X), "): ", sum(!pairs$same_class), " pairs of different predictors and ",
          sum(pairs$same_class), " same-class pairs with |rho| >= ", THRESHOLD)

  tree <- hclust(as.dist(1 - abs(rho)), method = "average")
  ordered <- rownames(rho)[tree$order]
  p_tree <- ggplot(dendrogram_segments(tree)) +
    geom_segment(aes(x = x, xend = xend, y = y, yend = yend)) +
    geom_hline(yintercept = 1 - THRESHOLD, linetype = 2, colour = "#b2182b") +
    scale_x_continuous(limits = c(0.5, length(ordered) + 0.5), expand = c(0, 0)) +
    labs(x = NULL, y = "1 - |ρ|") +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), panel.grid = element_blank())
  long <- as_tibble(as.data.frame(as.table(rho))) %>%
    rename(a = Var1, b = Var2, rho = Freq) %>%
    mutate(a = factor(a, levels = ordered), b = factor(b, levels = rev(ordered)))
  p_heat <- ggplot(long, aes(a, b, fill = rho)) +
    geom_tile(colour = "white") +
    geom_text(aes(label = sprintf("%.2f", rho)), size = 1.9) +
    scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", limits = c(-1, 1)) +
    scale_x_discrete(expand = c(0, 0)) +
    scale_y_discrete(expand = c(0, 0)) +
    labs(x = NULL, y = NULL, fill = "Spearman ρ") +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5), panel.grid = element_blank())
  title <- paste0("Landscape predictors, ", if (set == "sampled") "sampled reaches" else "all reaches of the model units",
                  " (n = ", nrow(X), ")")
  p <- p_tree / p_heat + plot_layout(heights = c(1, 4)) + plot_annotation(title = title)
  ggsave(path_out("support", paste0("S03_predictor_correlations_", set, ".png")), p, width = 10, height = 11, dpi = 200,
         bg = "white")
  pages[[set]] <- p
}

# The figure of the supplement (Fig. S2): the sampled reaches, then all reaches
figure_row <- save_pages(pages, "fig_supp_predictor_correlations", width = 10, height = 11, item = "Fig S2",
                         description = "Correlations among the landscape predictors (sampled reaches, all reaches)")
write_figure_index(list(figure_row), "S03")
log_msg("---- S03 finished")
