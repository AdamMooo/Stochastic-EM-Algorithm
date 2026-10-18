# analyze_results.R
# ---------------------------------------------------------------------------
# Read outputs/sim_results.rds, produce bias / MSE / coverage summary tables
# and ggplot figures. Writes PNGs to outputs/figures/ and CSVs to
# outputs/tables/.
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})

results_path <- "outputs/sim_results.rds"
if (!file.exists(results_path)) {
  stop("Run simulations/compare_em_vs_sem.R first.")
}

all_res <- readRDS(results_path)

flat <- do.call(rbind, lapply(unlist(all_res, recursive = FALSE), function(r) {
  data.frame(
    n   = r$n, phi = r$phi, q = r$q, rep = r$rep,
    param = names(r$em_params),
    em    = unname(r$em_params),
    sem   = unname(r$sem_params),
    stringsAsFactors = FALSE
  )
}))

truth <- data.frame(
  param = c("eta", "phi", "q", "sigma", "lambda"),
  truth = c(1.5, NA, NA, 0.8, 0.5)
)
flat <- flat %>%
  left_join(truth, by = "param") %>%
  mutate(truth = ifelse(param == "phi", phi,
                 ifelse(param == "q",   q, truth)))

summary_tbl <- flat %>%
  pivot_longer(c(em, sem), names_to = "method", values_to = "estimate") %>%
  group_by(n, phi, q, param, method) %>%
  summarise(bias = mean(estimate - truth, na.rm = TRUE),
            mse  = mean((estimate - truth)^2, na.rm = TRUE),
            .groups = "drop")

write.csv(summary_tbl, "outputs/tables/bias_mse.csv", row.names = FALSE)

p <- ggplot(summary_tbl, aes(x = factor(n), y = bias, fill = method)) +
  geom_col(position = "dodge") +
  facet_grid(param ~ phi + q, scales = "free_y") +
  labs(x = "sample size n", y = "bias",
       title = "EM vs SEM bias across (n, phi, q) cells") +
  theme_bw()

ggsave("outputs/figures/bias_grid.png", p, width = 10, height = 7, dpi = 150)
message("Wrote outputs/tables/bias_mse.csv and outputs/figures/bias_grid.png")
