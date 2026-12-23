# Numerical verification of the signal-sparsity condition
# in Appendix E of the ParFilter manuscript.
#
# Run from the repository root.

library(ggplot2)
library(latex2exp)
library(RColorBrewer)

# Seed for reproducible future runs.
# The seed used for the archived figure was not recorded.
set.seed(1234567)

m <- 100000
q <- 0.05

pi0_vec <- c(0.95, 0.80, 0.65, 0.50)
xi_vec <- c(0.74, 0.76, 0.78, 0.80, 0.82)
n_vec <- c(2, 3, 4, 5)

dat_mat <- c()

for (n in n_vec) {
  for (pi0 in pi0_vec) {
    for (xi in xi_vec) {
      
      print(c(n, pi0, xi))
      
      H <- rbinom(n = m * n, size = 1, prob = 1 - pi0)
      H <- matrix(data = H, nrow = m, ncol = n)
      
      P <- matrix(
        data = runif(n = m * n),
        nrow = m,
        ncol = n
      )
      
      B <- matrix(
        data = rbeta(
          n = m * n,
          shape1 = 1 - xi,
          shape2 = 7
        ),
        nrow = m,
        ncol = n
      )
      
      P[H == 1] <- B[H == 1]
      
      Fmaxnq_vec <- rep(NA, n)
      
      for (j in 1:n) {
        PC_p <- pmin(
          apply(P[, -j, drop = FALSE], 1, max),
          1
        )
        
        Fmaxnq_vec[j] <- mean(PC_p <= q / n)
      }
      
      Fmaxnq <- mean(Fmaxnq_vec)
      
      PC_p <- apply(P, 1, max)
      Fnnq <- mean(PC_p <= q)
      
      dat_block <- rbind(
        c(1 / n - Fmaxnq, n, pi0, xi, "Fmaxnq"),
        c(1 / n - Fnnq, n, pi0, xi, "Fnnq")
      )
      
      dat_mat <- rbind(dat_mat, dat_block)
    }
  }
}

dat_df <- as.data.frame(dat_mat)

colnames(dat_df) <- c("value", "n", "pi0", "xi", "type")

dat_df$n_type <- paste(dat_df$n, dat_df$type, sep = "_")

dat_df$n <- as.factor(dat_df$n)
dat_df$pi0 <- as.factor(dat_df$pi0)
dat_df$type <- as.factor(dat_df$type)
dat_df$n_type <- as.factor(dat_df$n_type)

levels(dat_df$pi0) <- c(
  "pi[0] == 0.50",
  "pi[0] == 0.65",
  "pi[0] == 0.80",
  "pi[0] == 0.95"
)

levels(dat_df$type) <- c(
  "1/n - F^{(-j)} * (0.05/n)",
  "1/n - F*(0.05)"
)

dat_df$value <- as.numeric(dat_df$value)

math_labels <- c(
  "'1/2'-F^{(-j)}*'(0.05/2)'",
  "'1/2'-F*'(0.05)'",
  
  "'1/3'-F^{(-j)}*'(0.05/3)'",
  "'1/3'-F*'(0.05)'",
  
  "'1/4'-F^{(-j)}*'(0.05/4)'",
  "'1/4'-F*'(0.05)'",
  
  "'1/5'-F^{(-j)}*'(0.05/5)'",
  "'1/5'-F*'(0.05)'"
)

levs <- levels(dat_df$n_type)

line_vals <- setNames(
  c(
    "solid", "dashed", "solid", "dashed",
    "solid", "dashed", "solid", "dashed"
  ),
  levs
)

shape_vals <- setNames(
  c(16, 16, 17, 17, 15, 15, 18, 18),
  levs
)

alpha_vals <- setNames(
  c(1, 0.6, 1, 0.6, 1, 0.6, 1, 0.6),
  levs
)

col_vals <- setNames(
  brewer.pal(8, "Set1"),
  levs
)

p <- ggplot(
  dat_df,
  aes(
    x = xi,
    y = value,
    group = n_type,
    colour = n_type,
    linetype = n_type,
    shape = n_type,
    alpha = n_type
  )
) +
  geom_line(linewidth = 1) +
  geom_point(size = 2) +
  facet_grid(
    cols = vars(pi0),
    labeller = label_parsed
  ) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    colour = "black"
  ) +
  scale_colour_manual(
    values = col_vals,
    labels = parse(text = math_labels)
  ) +
  scale_linetype_manual(
    values = line_vals,
    labels = parse(text = math_labels)
  ) +
  scale_shape_manual(
    values = shape_vals,
    labels = parse(text = math_labels)
  ) +
  scale_alpha_manual(
    values = alpha_vals,
    labels = parse(text = math_labels)
  ) +
  labs(
    x = TeX(r'($\xi$)'),
    y = TeX(""),
    colour = NULL,
    linetype = NULL,
    shape = NULL,
    alpha = NULL
  ) +
  scale_x_discrete(
    expand = expansion(add = 0.3)
  ) +
  guides(
    colour = guide_legend(
      override.aes = list(
        colour = col_vals,
        linetype = line_vals,
        shape = shape_vals,
        alpha = alpha_vals,
        linewidth = 1.2,
        size = 3
      )
    ),
    linetype = "none",
    shape = "none",
    alpha = "none"
  ) +
  theme_bw() +
  theme(
    legend.position = "bottom",
    legend.justification = "center",
    legend.box.spacing = grid::unit(0, "lines"),
    legend.margin = margin(t = -3.0)
  )

# Save the newly generated figure without overwriting
# the original figure archived in results/.

output_dir <- file.path(
  Sys.getenv("PARFILTER_OUTPUT_DIR", "generated"),
  "condition_check"
)

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

ggsave(
  filename = file.path(output_dir, "ConditionCheck_v5.pdf"),
  plot = p,
  width = 9,
  height = 3
)