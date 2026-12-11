# ==============================================================================
# 02_generate_figures.R
# 300-dpi figures: thyroid hormone distributions by group, thyroid finding
# prevalence by group, and a forest plot of odds ratios across models.
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(scales)
})
dir.create(file.path("output", "figures"), recursive = TRUE, showWarnings = FALSE)
theme_set(theme_classic(base_size = 12))
grp_cols <- c(Control = "#56B4E9", IBD = "#D55E00")

dat <- read.csv(file.path("data", "synthetic_matched_case_control_n130.csv"))
dat$Group <- factor(dat$Group, levels = c("Control", "IBD"))

# Figure 1: thyroid laboratory values (log scale where skewed)
long <- dat %>%
  select(Group, `TSH (mIU/L)` = TSH_mIU_L, `Free T3 (pg/mL)` = Free_T3_pg_mL,
         `Free T4 (ng/dL)` = Free_T4_ng_dL, `Anti-TPO (IU/mL)` = Anti_TPO_IU_mL) %>%
  pivot_longer(-Group)
f1 <- ggplot(long, aes(Group, value, fill = Group)) +
  geom_boxplot(width = 0.55, outlier.shape = NA, alpha = 0.8) +
  geom_jitter(width = 0.12, size = 0.9, alpha = 0.5) +
  scale_y_log10() +
  facet_wrap(~name, scales = "free_y", nrow = 1) +
  scale_fill_manual(values = grp_cols, guide = "none") +
  labs(x = NULL, y = "Value (log scale)") +
  theme(strip.background = element_blank(), strip.text = element_text(face = "bold"))
ggsave(file.path("output", "figures", "Figure1_thyroid_labs_by_group.png"), f1, width = 11, height = 4.5, dpi = 300)

# Figure 2: prevalence of thyroid findings with Wilson 95% CIs
findings <- c(Thyroid_dysfunction = "Thyroid dysfunction", Anti_TPO_positive = "Anti-TPO positive",
              Thyroid_US_abnormal = "Abnormal ultrasound", Any_thyroid_abnormality = "Any abnormality")
prev <- do.call(rbind, lapply(names(findings), function(v) {
  do.call(rbind, lapply(levels(dat$Group), function(g) {
    x <- sum(dat[[v]][dat$Group == g]); n <- sum(dat$Group == g)
    ci <- prop.test(x, n, correct = FALSE)$conf.int
    data.frame(Finding = findings[[v]], Group = g, p = x / n, lo = ci[1], hi = ci[2])
  }))
}))
prev$Finding <- factor(prev$Finding, levels = findings)
f2 <- ggplot(prev, aes(Finding, p, fill = Group)) +
  geom_col(position = position_dodge(0.75), width = 0.7) +
  geom_errorbar(aes(ymin = lo, ymax = hi), position = position_dodge(0.75), width = 0.2) +
  scale_fill_manual(values = grp_cols) +
  scale_y_continuous(labels = percent, limits = c(0, NA)) +
  labs(x = NULL, y = "Prevalence (95% CI)", fill = NULL) +
  theme(legend.position = "top")
ggsave(file.path("output", "figures", "Figure2_thyroid_findings_prevalence.png"), f2, width = 8, height = 5, dpi = 300)

# Figure 3: odds ratios across models
or <- read.csv(file.path("output", "tables", "Table4_logistic_models_thyroid_dysfunction.csv"))
or$Model <- factor(or$Model, levels = rev(or$Model))
f3 <- ggplot(or, aes(OR, Model)) +
  geom_vline(xintercept = 1, linetype = "dashed") +
  geom_pointrange(aes(xmin = Lower_95CI, xmax = Upper_95CI), colour = "#D55E00") +
  scale_x_log10() +
  labs(x = "Odds ratio for thyroid dysfunction, IBD vs control (log scale)", y = NULL)
ggsave(file.path("output", "figures", "Figure3_odds_ratio_models.png"), f3, width = 8, height = 4, dpi = 300)

message("Figures written to output/figures")
