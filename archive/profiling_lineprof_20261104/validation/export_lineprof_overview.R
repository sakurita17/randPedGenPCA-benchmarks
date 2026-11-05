# Run from the benchmark repository root. Reads existing profiles only.
# This figure summarizes lineprof data; it is not a screenshot of lineprof's UI.
source("validation/view_lineprof.R")
if (!requireNamespace("ggplot2", quietly = TRUE)) stop("ggplot2 is required.")

folders <- file.path("output/profile_local_20261103", c("g500", "g4000"))
times <- profile_time_table(folders)
ranking <- aggregate(percent_of_sampled_time ~ function_name, times, max)
ranking <- ranking[order(-ranking$percent_of_sampled_time, ranking$function_name), ]
times$function_name <- factor(times$function_name, levels = rev(ranking$function_name))
times$case <- factor(times$genotyped, levels = c(500, 4000),
                     labels = c("500 genotyped", "4,000 genotyped"))
times$label <- sprintf("%.2f s | %.2f%%", times$inclusive_sampled_seconds,
                       times$percent_of_sampled_time)

p <- ggplot2::ggplot(times, ggplot2::aes(percent_of_sampled_time, function_name)) +
  ggplot2::geom_col(fill = "#3d78a8", width = 0.65) +
  ggplot2::geom_text(ggplot2::aes(label = label), hjust = 0, nudge_x = 1.5, size = 3.0) +
  ggplot2::facet_wrap(~ case, nrow = 1) +
  ggplot2::scale_x_continuous(limits = c(0, 140), breaks = c(0, 25, 50, 75, 100),
                             expand = ggplot2::expansion(mult = c(0, 0))) +
  ggplot2::scale_y_discrete(drop = FALSE) +
  ggplot2::labs(
    title = "All functions recorded by lineprof",
    subtitle = "Fixed pedigree: 20,000 individuals; 1,000 markers; H; q = 4; l = 20; seed = 123",
    x = "Inclusive sampled time (% of each profile)", y = NULL,
    caption = paste(
      "Labels: sampled seconds | percentage. Nested calls overlap: do not sum bars.",
      "Control wrappers include their callees; a large wrapper bar does not identify its own work as the bottleneck.",
      "Functions absent from a sampled profile have no bar. Summary of saved lineprof data, not the original viewer.",
      sep = "\n"
    )
  ) +
  ggplot2::theme_minimal(base_size = 11) +
  ggplot2::theme(panel.grid.major.y = ggplot2::element_blank(),
                 panel.grid.minor = ggplot2::element_blank(),
                 plot.caption = ggplot2::element_text(hjust = 0),
                 strip.text = ggplot2::element_text(face = "bold", size = 12))

out <- "output/profile_local_20261103"
ggplot2::ggsave(file.path(out, "all_functions_comparison.png"), p,
                width = 16, height = max(12, nrow(ranking) * 0.23 + 2.5),
                dpi = 160, bg = "white", limitsize = FALSE)
ggplot2::ggsave(file.path(out, "all_functions_comparison.pdf"), p,
                width = 16, height = max(12, nrow(ranking) * 0.23 + 2.5),
                limitsize = FALSE)
write.csv(times, file.path(out, "all_function_times.csv"), row.names = FALSE)
cat("Saved comparison figure (PNG and PDF) and CSV in:", normalizePath(out), "\n")
