source("R/setup.R")
library(ggplot2)
library(latex2exp)
set.seed(1234567)
dir.create(file.path(Sys.getenv("PARFILTER_OUTPUT_DIR", "generated"), "deprived_power_plots"), recursive = TRUE, showWarnings = FALSE)

### Stouffer
demo_plot <- function(n, n_sims, m, q) {
  
  m_vec <- c(1, seq(10, m, 5))
  u_vec <- seq_len(n)
  
  dat_mat <- matrix(
    0,
    nrow = length(m_vec),
    ncol = n
  )
  
  # Progress bar
  cat("\nRunning n =", n, "\n")
  pb <- txtProgressBar(min = 0, max = n_sims, style = 3)
  
  for (iter in seq_len(n_sims)) {
    
    p_mat <- matrix(
      rbeta(m * n, shape1 = 0.50, shape2 = 7),
      nrow = m,
      ncol = n
    )
    
    for (u in u_vec) {
      
      pc_p <- vapply(
        seq_len(m),
        function(i) stouffer_fun(
          p_vec = p_mat[i, ],
          u = u
        ),
        numeric(1)
      )
      
      for (j in seq_along(m_vec)) {
        
        m_current <- m_vec[j]
        
        dat_mat[j, u] <- dat_mat[j, u] +
          mean(
            p.adjust(
              pc_p[seq_len(m_current)],
              method = "BH"
            ) <= q
          )
      }
    }
    
    # Update progress bar
    setTxtProgressBar(pb, iter)
  }
  
  close(pb)
  
  dat_mat <- dat_mat / n_sims
  
  dat_df <- data.frame(
    u = factor(rep(u_vec, each = length(m_vec))),
    Power = as.vector(dat_mat),
    m = rep(m_vec, times = n),
    n = paste("n =", n)
  )
  
  return(dat_df)
}

n_sims <- 1000
m <- 150
q <- 0.05
N <- 8

overall_dat <- do.call(
  rbind,
  lapply(2:N, function(n) {
    demo_plot(n, n_sims, m, q)
  })
)



PCdemo <- ggplot(overall_dat, aes(x = m, y = Power)) + 
  geom_line(aes(color = u, linetype = u), size = 0.75) +
  ylab(TeX(r'(Power)')) +
  xlab(TeX(r'($m$)')) +
  facet_wrap(~n, ncol = 1, strip.position="right") +
  theme_bw() +
  theme(legend.position = "bottom") +             # position at bottom
  scale_x_continuous(
    #breaks = c(1, 250, 500, 750, 1000),
    #limits = c(1, 1000),
    expand = c(0, 0)
  ) + 
  guides(colour = guide_legend(nrow = 1))

pdf(file = file.path(Sys.getenv("PARFILTER_OUTPUT_DIR", "generated"), "deprived_power_plots/PCdemos_more_n.pdf"),
    width = 4.8, height = 9.6)
PCdemo
dev.off()


n4_dat <- overall_dat[(overall_dat$n == "n = 4") & (overall_dat$m %in% 1:250), ]
#
PCdemo <- ggplot(n4_dat, aes(x = m, y = Power)) + 
  geom_line(aes(color = u, linetype = u), size = 0.75) +
  ylab(TeX(r'(Power)')) +
  xlab(TeX(r'($m$)')) +
  theme_bw() +
  theme(legend.position = "right") +             # position at bottom
  scale_x_continuous(
    #breaks = c(1, 50, 100, 150, 200, 250),
    #limits = c(1, 250),
    expand = c(0, 0)
  ) + 
  guides(colour = guide_legend(ncol = 1))

pdf(file = file.path(Sys.getenv("PARFILTER_OUTPUT_DIR", "generated"), "deprived_power_plots/PCdemo.pdf"),
    width = 6.4, height = 2.25)
PCdemo
dev.off()

## Fisher
demo_plot <- function(n, n_sims, m, q) {
  
  m_vec <- c(1, seq(10, m, 5))
  u_vec <- seq_len(n)
  
  dat_mat <- matrix(
    0,
    nrow = length(m_vec),
    ncol = n
  )
  
  # Progress bar
  cat("\nRunning n =", n, "\n")
  pb <- txtProgressBar(min = 0, max = n_sims, style = 3)
  
  for (iter in seq_len(n_sims)) {
    
    p_mat <- matrix(
      rbeta(m * n, shape1 = 0.50, shape2 = 7),
      nrow = m,
      ncol = n
    )
    
    for (u in u_vec) {
      
      pc_p <- vapply(
        seq_len(m),
        function(i) fisher_fun(
          p_vec = p_mat[i, ],
          u = u
        ),
        numeric(1)
      )
      
      for (j in seq_along(m_vec)) {
        
        m_current <- m_vec[j]
        
        dat_mat[j, u] <- dat_mat[j, u] +
          mean(
            p.adjust(
              pc_p[seq_len(m_current)],
              method = "BH"
            ) <= q
          )
      }
    }
    
    # Update progress bar
    setTxtProgressBar(pb, iter)
  }
  
  close(pb)
  
  dat_mat <- dat_mat / n_sims
  
  dat_df <- data.frame(
    u = factor(rep(u_vec, each = length(m_vec))),
    Power = as.vector(dat_mat),
    m = rep(m_vec, times = n),
    n = paste("n =", n)
  )
  
  return(dat_df)
}

n_sims <- 1000
m <- 150
q <- 0.05
N <- 8

overall_dat <- do.call(
  rbind,
  lapply(2:N, function(n) {
    demo_plot(n, n_sims, m, q)
  })
)



PCdemo <- ggplot(overall_dat, aes(x = m, y = Power)) + 
  geom_line(aes(color = u, linetype = u), size = 0.75) +
  ylab(TeX(r'(Power)')) +
  xlab(TeX(r'($m$)')) +
  facet_wrap(~n, ncol = 1, strip.position="right") +
  theme_bw() +
  theme(legend.position = "bottom") +             # position at bottom
  scale_x_continuous(
    #breaks = c(1, 250, 500, 750, 1000),
    #limits = c(1, 1000),
    expand = c(0, 0)
  ) + 
  guides(colour = guide_legend(nrow = 1))

pdf(file = file.path(Sys.getenv("PARFILTER_OUTPUT_DIR", "generated"), "deprived_power_plots/Fisher_PCdemos_more_n.pdf"),
    width = 4.8, height = 9.6)
PCdemo
dev.off()
