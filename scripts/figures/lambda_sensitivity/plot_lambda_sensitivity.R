library(ggplot2)
library(latex2exp)
library(ggpubr)
#xcoef_options <- c(0.0, 1.0, 1.5)
xmean_options <- c(0, 1.5, 3.0)
mu_options <- c(0.70, 0.72, 0.74, 0.76, 0.78)
u_n_options <- list(c(2,3),c(2,4),c(3,4),c(2,5),c(2,2),c(3,3),c(4,4),c(5,5))
paral_options <- 1:50
methods <- c("PF_10", "PF_30", "PF_50", "PF_70", "PF_90")


FDR_dat <- data.frame()
TPR_dat <- data.frame()
Imbalance_dat <- data.frame()
for(xmean in xmean_options){
  for(mu in mu_options){
    for(u_n in u_n_options){
      paral <- 1
      u <- u_n[1]
      n <- u_n[2]
      file.name <- paste(paste0(file.path(Sys.getenv("PARFILTER_OUTPUT_DIR", "generated"), "Independence_uleqn4_tuning"), "/"),"mu",mu,"setup",u,n,"xmean",xmean,"paral",paral,".RD",sep = "")
      load(file = file.name)
      fdr_dat <- cbind.data.frame(reshape2::melt(FDR_list),xmean,mu,paste(u,n, sep = ""))
      tpr_dat <- cbind.data.frame(reshape2::melt(TPR_list),xmean,mu,paste(u,n, sep = ""))
      imbalance_dat <- cbind.data.frame(reshape2::melt(imbalance_list),xmean,mu,paste(u,n, sep = ""))
      fdr_dat$value <- 0
      tpr_dat$value <- 0
      imbalance_dat$value <- 0
      for(paral in paral_options){
        u <- u_n[1]
        n <- u_n[2]
        file.name <- paste(paste0(file.path(Sys.getenv("PARFILTER_OUTPUT_DIR", "generated"), "Independence_uleqn4_tuning"), "/"),"mu",mu,"setup",u,n,"xmean",xmean,"paral",paral,".RD",sep = "")
        load(file = file.name)
        fdr_dat$value <- fdr_dat$value + cbind.data.frame(reshape2::melt(FDR_list),xmean,mu,paste(u,n, sep = ""))$value/max(paral_options)
        tpr_dat$value <- tpr_dat$value + cbind.data.frame(reshape2::melt(TPR_list),xmean,mu,paste(u,n, sep = ""))$value/max(paral_options)
        imbalance_dat$value <- imbalance_dat$value + cbind.data.frame(reshape2::melt(imbalance_list),xmean,mu,paste(u,n, sep = ""))$value/max(paral_options)
      }
      FDR_dat <- rbind.data.frame(FDR_dat,fdr_dat)
      TPR_dat <- rbind.data.frame(TPR_dat,tpr_dat)
      Imbalance_dat <- rbind.data.frame(Imbalance_dat,imbalance_dat)
    }
  }
}

names(FDR_dat) <- c("FDR", "Methods", "xmean", "mu", "un")
names(TPR_dat) <- c("TPR", "Methods", "xmean", "mu", "un")
names(Imbalance_dat) <- c("Balance", "Methods", "xmean", "mu", "un")
Balance_dat <- Imbalance_dat
Balance_dat$Balance <- 1-Balance_dat$Balance

q <- 0.05

FDR_dat$xmean <- as.factor(x = FDR_dat$xmean)
levels(FDR_dat$xmean) <- c("Non-informative~(psi == 0)",
                           "Mildly~informative~(psi == 1.5)",
                           "Most~informative~(psi == 3.0)")
FDR_dat$un <- as.factor(x = FDR_dat$un)
levels(FDR_dat$un) <- c("2/[2]","2/[3]","2/[4]","2/[5]","3/[3]","3/[4]","4/[4]","5/[5]")
levels(FDR_dat$un) <- c("2 / '['*2*']'",
                        "2 / '['*3*']'",
                        "2 / '['*4*']'",
                        "2 / '['*5*']'",
                        "3 / '['*3*']'",
                        "3 / '['*4*']'",
                        "4 / '['*4*']'",
                        "5 / '['*5*']'")

FDR_dat$Methods <- as.factor(x = FDR_dat$Methods)
levels(FDR_dat$Methods) <- c("ParFilter_lambda_0.10",
                             "ParFilter_lambda_0.30",
                             "ParFilter_lambda_0.50",
                             "ParFilter_lambda_0.70",
                             "ParFilter_lambda_0.90")

FDR_dat$Methods <- factor(FDR_dat$Methods, levels = c("ParFilter_lambda_0.10",
                                                      "ParFilter_lambda_0.30",
                                                      "ParFilter_lambda_0.50",
                                                      "ParFilter_lambda_0.70",
                                                      "ParFilter_lambda_0.90"))

TPR_dat$xmean <- as.factor(x = TPR_dat$xmean)
levels(TPR_dat$xmean) <- c("Non-informative~(psi == 0)",
                           "Mildly~informative~(psi == 1.5)",
                           "Most~informative~(psi == 3.0)")
TPR_dat$un <- as.factor(x = TPR_dat$un)
levels(TPR_dat$un) <- c("2/[2]","2/[3]","2/[4]","2/[5]","3/[3]","3/[4]","4/[4]","5/[5]")
levels(TPR_dat$un) <- c("2 / '['*2*']'",
                        "2 / '['*3*']'",
                        "2 / '['*4*']'",
                        "2 / '['*5*']'",
                        "3 / '['*3*']'",
                        "3 / '['*4*']'",
                        "4 / '['*4*']'",
                        "5 / '['*5*']'")

TPR_dat$Methods <- as.factor(x = TPR_dat$Methods)
levels(TPR_dat$Methods) <- c("ParFilter_lambda_0.10",
                             "ParFilter_lambda_0.30",
                             "ParFilter_lambda_0.50",
                             "ParFilter_lambda_0.70",
                             "ParFilter_lambda_0.90")
TPR_dat$Methods <- factor(TPR_dat$Methods, levels = c("ParFilter_lambda_0.10",
                                                      "ParFilter_lambda_0.30",
                                                      "ParFilter_lambda_0.50",
                                                      "ParFilter_lambda_0.70",
                                                      "ParFilter_lambda_0.90"))


color_ref <- c(12, 13, "#0006b1", "#DE7E5D", "#FF5722")

shape_ref <- c(2, 9, 7, 14, 1)

alpha_ref <- c(0.75, 0.75, 1, 0.75, 0.75)

line_ref <- c(11, 10, 1, 14, 12)

method_labels <- c(
  "ParFilter_lambda_0.10" = expression(ParFilter[lambda == 0.10]),
  "ParFilter_lambda_0.30" = expression(ParFilter[lambda == 0.30]),
  "ParFilter_lambda_0.50" = expression(ParFilter[lambda == 0.50]),
  "ParFilter_lambda_0.70" = expression(ParFilter[lambda == 0.70]),
  "ParFilter_lambda_0.90" = expression(ParFilter[lambda == 0.90])
)


FDR_plot <- ggplot(
  data = FDR_dat[FDR_dat$un %in% c(
    "2 / '['*2*']'",
    "3 / '['*3*']'", 
    "4 / '['*4*']'",
    "5 / '['*5*']'"
  ),],
  aes(
    x = mu,
    y = FDR,
    group = Methods,
    linetype = Methods,
    shape = Methods,
    color = Methods,
    alpha = Methods
  )
) +
  geom_line() +
  geom_point() +
  scale_shape_manual(
    values = shape_ref,
    labels = method_labels
  ) + 
  scale_color_manual(
    values = color_ref,
    labels = method_labels
  ) +
  scale_linetype_manual(
    values = line_ref,
    labels = method_labels
  ) +
  scale_alpha_manual(
    values = alpha_ref,
    labels = method_labels
  ) +
  facet_grid(un ~ xmean, labeller = label_parsed) +
  ylab(TeX(r'(FDR$_{rep}$)')) +
  xlab(TeX(r'($\xi$)')) +
  theme_bw() +
  geom_hline(
    yintercept = q,
    linetype = "dotted",
    size = 1
  ) +
  guides(
    color = guide_legend(direction = "horizontal")
  ) + 
  theme(
    legend.title = element_blank(),
    legend.box = "horizontal"
  )

TPR_plot <- ggplot(
  data = TPR_dat[TPR_dat$un %in% c(
    "2 / '['*2*']'",
    "3 / '['*3*']'", 
    "4 / '['*4*']'",
    "5 / '['*5*']'"
  ),],
  aes(
    x = mu,
    y = TPR,
    group = Methods,
    linetype = Methods,
    shape = Methods,
    color = Methods,
    alpha = Methods
  )
) +
  geom_line() +
  geom_point() +
  scale_shape_manual(
    values = shape_ref,
    labels = method_labels
  ) + 
  scale_color_manual(
    values = color_ref,
    labels = method_labels
  ) +
  scale_linetype_manual(
    values = line_ref,
    labels = method_labels
  ) +
  scale_alpha_manual(
    values = alpha_ref,
    labels = method_labels
  ) +
  facet_grid(un ~ xmean, labeller = label_parsed) +
  ylab(TeX(r'(TPR$_{rep}$)')) +
  xlab(TeX(r'($\xi$)')) +
  theme_bw() +
  theme(
    legend.title = element_blank(),
    legend.box = "horizontal"
  )

#pdf(file = "u = n Results_0153.pdf",
#    width = 9.6, height = 9.6)#12.8)
pdf(file = file.path(Sys.getenv("PARFILTER_OUTPUT_DIR", "generated"), "Independence_uleqn4_tuning/u_equal_n_Results_full_0153.pdf"),
    width = 9.6, height = 13.6)
ggarrange(FDR_plot,TPR_plot,ncol = 1, nrow = 2,
          common.legend = TRUE, legend = "bottom")
dev.off()

FDR_plot <- ggplot(
  data = FDR_dat[FDR_dat$un %in% c(
    "2 / '['*3*']'",
    "2 / '['*4*']'", 
    "2 / '['*5*']'",
    "3 / '['*4*']'"
  ),],
  aes(
    x = mu,
    y = FDR,
    group = Methods,
    linetype = Methods,
    shape = Methods,
    color = Methods,
    alpha = Methods
  )
) +
  geom_line() +
  geom_point() +
  scale_shape_manual(
    values = shape_ref,
    labels = method_labels
  ) + 
  scale_color_manual(
    values = color_ref,
    labels = method_labels
  ) +
  scale_linetype_manual(
    values = line_ref,
    labels = method_labels
  ) +
  scale_alpha_manual(
    values = alpha_ref,
    labels = method_labels
  ) +
  facet_grid(un ~ xmean, labeller = label_parsed) +
  ylab(TeX(r'(FDR$_{rep}$)')) +
  xlab(TeX(r'($\xi$)')) +
  theme_bw() +
  geom_hline(yintercept = q, linetype = "dotted", size = 1) +
  guides(color = guide_legend(direction = "horizontal")) + 
  theme(
    legend.title = element_blank(),
    legend.box = "horizontal"
  )

TPR_plot <- ggplot(
  data = TPR_dat[TPR_dat$un %in% c(
    "2 / '['*3*']'",
    "2 / '['*4*']'", 
    "2 / '['*5*']'",
    "3 / '['*4*']'"
  ),],
  aes(
    x = mu,
    y = TPR,
    group = Methods,
    linetype = Methods,
    shape = Methods,
    color = Methods,
    alpha = Methods
  )
) +
  geom_line() +
  geom_point() +
  scale_shape_manual(
    values = shape_ref,
    labels = method_labels
  ) + 
  scale_color_manual(
    values = color_ref,
    labels = method_labels
  ) +
  scale_linetype_manual(
    values = line_ref,
    labels = method_labels
  ) +
  scale_alpha_manual(
    values = alpha_ref,
    labels = method_labels
  ) +
  facet_grid(un ~ xmean, labeller = label_parsed) +
  ylab(TeX(r'(TPR$_{rep}$)')) +
  xlab(TeX(r'($\xi$)')) +
  theme_bw() +
  theme(
    legend.title = element_blank(),
    legend.box = "horizontal"
  )

pdf(file = file.path(Sys.getenv("PARFILTER_OUTPUT_DIR", "generated"), "Independence_uleqn4_tuning/u_less_n_Results_full_0153.pdf"),
    width = 9.6, height = 13.6)
ggarrange(FDR_plot,TPR_plot,ncol = 1, nrow = 2,
          common.legend = TRUE, legend = "bottom")
dev.off()


####
Balance_dat$xmean <- as.factor(x = Balance_dat$xmean)
levels(Balance_dat$xmean) <- c("Non-informative~(psi == 0)",
                               "Mildly~informative~(psi == 1.5)",
                               "Most~informative~(psi == 3.0)")
Balance_dat$un <- as.factor(x = Balance_dat$un)
levels(Balance_dat$un) <- c("2/[2]","2/[3]","2/[4]","2/[5]","3/[3]","3/[4]","4/[4]","5/[5]")
levels(Balance_dat$un) <- c("2 / '['*2*']'",
                            "2 / '['*3*']'",
                            "2 / '['*4*']'",
                            "2 / '['*5*']'",
                            "3 / '['*3*']'",
                            "3 / '['*4*']'",
                            "4 / '['*4*']'",
                            "5 / '['*5*']'")

Balance_dat$Methods <- as.factor(x = Balance_dat$Methods)
levels(Balance_dat$Methods) <- c("ParFilter_lambda_0.10",
                                  "ParFilter_lambda_0.30",
                                  "ParFilter_lambda_0.50",
                                  "ParFilter_lambda_0.70",
                                  "ParFilter_lambda_0.90")

Balance_dat$Methods <- factor(Balance_dat$Methods, levels = c("ParFilter_lambda_0.10",
                                                              "ParFilter_lambda_0.30",
                                                              "ParFilter_lambda_0.50",
                                                              "ParFilter_lambda_0.70",
                                                              "ParFilter_lambda_0.90"))


Balance_plot <- ggplot(
  data = Balance_dat[Balance_dat$un %in% c(
    "2 / '['*3*']'",
    "2 / '['*4*']'", 
    "3 / '['*4*']'",
    "2 / '['*5*']'"
  ),],
  aes(
    x = mu,
    y = Balance,
    group = Methods,
    linetype = Methods,
    shape = Methods,
    color = Methods,
    alpha = Methods
  )
) +
  geom_line() +
  geom_point() +
  scale_shape_manual(
    values = shape_ref,
    labels = method_labels
  ) + 
  scale_color_manual(
    values = color_ref,
    labels = method_labels
  ) +
  scale_linetype_manual(
    values = line_ref,
    labels = method_labels
  ) +
  scale_alpha_manual(
    values = alpha_ref,
    labels = method_labels
  ) +
  facet_grid(un ~ xmean, labeller = label_parsed) +
  ylab(TeX(r'(Balance)')) +
  xlab(TeX(r'($\xi$)')) +
  theme_bw() +
  theme(
    legend.title = element_blank(),
    legend.position = "bottom"
  )

pdf(file = file.path(Sys.getenv("PARFILTER_OUTPUT_DIR", "generated"), "Independence_uleqn4_tuning/Balance_0153.pdf"),
    width = 9.6, height = 6.4)
Balance_plot
dev.off()
