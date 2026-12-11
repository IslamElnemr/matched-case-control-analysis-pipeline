# ==============================================================================
# 01_statistical_analysis.R
# Tables 1-5 for a 1:1 matched case-control study: group comparisons with
# Hodges-Lehmann location shifts, age-adjusted median regression, unadjusted
# and adjusted logistic regression (profile-likelihood and Firth), and
# conditional logistic regression that respects the matched pairs.
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(quantreg)
  library(logistf)
  library(survival)
})
source(file.path("R", "utils_stats.R"))
dir.create(file.path("output", "tables"), recursive = TRUE, showWarnings = FALSE)

dat <- read.csv(file.path("data", "synthetic_matched_case_control_n130.csv"))
dat$Group <- factor(dat$Group, levels = c("Control", "IBD"))
dat$Case <- as.integer(dat$Group == "IBD")

compare_continuous <- function(vars) {
  do.call(rbind, lapply(vars, function(v) {
    wt <- suppressWarnings(wilcox.test(dat[[v]] ~ dat$Group, conf.int = TRUE, exact = FALSE))
    data.frame(Variable = v,
               Control = median_iqr(dat[[v]][dat$Group == "Control"], 2),
               IBD = median_iqr(dat[[v]][dat$Group == "IBD"], 2),
               # wilcox.test estimates Control minus IBD; reverse the sign to report IBD minus Control
               HL_shift_IBD_minus_Control = sprintf("%.2f (%.2f to %.2f)", -wt$estimate, -wt$conf.int[2], -wt$conf.int[1]),
               P_Wilcoxon = fmt_p(wt$p.value))
  }))
}
compare_binary <- function(vars) {
  do.call(rbind, lapply(vars, function(v) {
    tab <- table(dat$Group, factor(dat[[v]], levels = c(0, 1)))
    data.frame(Variable = v,
               Control = sprintf("%d (%.1f%%)", tab["Control", "1"], 100 * tab["Control", "1"] / sum(tab["Control", ])),
               IBD = sprintf("%d (%.1f%%)", tab["IBD", "1"], 100 * tab["IBD", "1"] / sum(tab["IBD", ])),
               HL_shift_IBD_minus_Control = "",
               P_Wilcoxon = fmt_p(fisher.test(tab)$p.value))
  }))
}

# ---- Table 1: demographic and clinical characteristics ------------------------
t1 <- compare_continuous(c("Age_years", "Height_cm", "Weight_kg", "BMI_kg_m2", "SBP_mmHg", "DBP_mmHg"))
cat_rows <- do.call(rbind, lapply(c("Sex", "Social_level"), function(v) {
  tab <- table(dat[[v]], dat$Group)
  data.frame(Variable = paste0(v, ": ", rownames(tab)),
             Control = sprintf("%d (%.1f%%)", tab[, "Control"], 100 * tab[, "Control"] / sum(tab[, "Control"])),
             IBD = sprintf("%d (%.1f%%)", tab[, "IBD"], 100 * tab[, "IBD"] / sum(tab[, "IBD"])),
             HL_shift_IBD_minus_Control = "",
             P_Wilcoxon = c(fmt_p(fisher.test(tab)$p.value), rep("", nrow(tab) - 1)))
}))
t1 <- rbind(t1, cat_rows, compare_binary("Family_history_thyroid"))
names(t1)[names(t1) == "P_Wilcoxon"] <- "P_value"
save_table(t1, "Table1_characteristics_by_group")

# IBD-specific characteristics
ibd <- dat[dat$Group == "IBD", ]
save_table(rbind(
  data.frame(Variable = c("Disease duration (years)", "Faecal calprotectin (ug/g)"),
             Summary = c(median_iqr(ibd$IBD_duration_years, 1), median_iqr(ibd$Fecal_calprotectin_ug_g, 0))),
  data.frame(Variable = paste0("Type: ", names(table(ibd$IBD_type))), Summary = sapply(names(table(ibd$IBD_type)), function(l) n_pct(ibd$IBD_type, l))),
  data.frame(Variable = paste0("Medication: ", names(table(ibd$Medication_category))),
             Summary = sapply(names(table(ibd$Medication_category)), function(l) n_pct(ibd$Medication_category, l)))
), "Table1B_IBD_characteristics")

# ---- Table 2: thyroid function, autoimmunity and ultrasound -------------------
t2 <- rbind(compare_continuous(c("TSH_mIU_L", "Free_T3_pg_mL", "Free_T4_ng_dL", "Anti_TPO_IU_mL", "TRAb_IU_L")),
            compare_binary(c("TSH_abnormal", "Free_T3_abnormal", "Free_T4_abnormal", "Anti_TPO_positive",
                             "TRAb_positive", "Thyroid_US_abnormal", "Thyroid_dysfunction", "Any_thyroid_abnormality")))
names(t2)[names(t2) == "P_Wilcoxon"] <- "P_value"
save_table(t2, "Table2_thyroid_outcomes_by_group")
pat <- table(dat$Thyroid_function_pattern, dat$Group)
save_table(data.frame(Pattern = rownames(pat), Control = pat[, "Control"], IBD = pat[, "IBD"],
                      Fisher_P = c(fmt_p(fisher.test(pat, simulate.p.value = TRUE, B = 20000)$p.value), rep("", nrow(pat) - 1))),
           "Table2B_thyroid_function_pattern")

# ---- Table 3: age-adjusted median regression ----------------------------------
set.seed(2026)  # bootstrap standard errors
t3 <- do.call(rbind, lapply(c("TSH_mIU_L", "Free_T3_pg_mL", "Free_T4_ng_dL", "Anti_TPO_IU_mL"), function(v) {
  fit <- rq(as.formula(paste(v, "~ Group + Age_years")), tau = 0.5, data = dat)
  s <- summary(fit, se = "boot", R = 1000)$coefficients
  est <- s["GroupIBD", "Value"]; se <- s["GroupIBD", "Std. Error"]
  data.frame(Outcome = v, Median_difference_IBD_vs_Control = round(est, 3),
             Lower_95CI = round(est - 1.96 * se, 3), Upper_95CI = round(est + 1.96 * se, 3),
             P_value = fmt_p(s["GroupIBD", "Pr(>|t|)"]))
}))
save_table(t3, "Table3_age_adjusted_median_regression")

# ---- Table 4: logistic regression for thyroid dysfunction ---------------------
or_row <- function(fit, label, term = "GroupIBD") {
  ci <- suppressMessages(confint(fit))[term, ]
  data.frame(Model = label, OR = round(exp(coef(fit)[term]), 2),
             Lower_95CI = round(exp(ci[1]), 2), Upper_95CI = round(exp(ci[2]), 2),
             P_value = fmt_p(summary(fit)$coefficients[term, 4]),
             Events = sum(fit$y), N = length(fit$y))
}
m0 <- glm(Thyroid_dysfunction ~ Group, family = binomial, data = dat)
m1 <- glm(Thyroid_dysfunction ~ Group + Age_years, family = binomial, data = dat)
m2 <- glm(Thyroid_dysfunction ~ Group + Age_years + Sex, family = binomial, data = dat)
firth <- logistf(Thyroid_dysfunction ~ Group + Age_years, data = dat)
clog <- clogit(Case ~ Thyroid_dysfunction + strata(Match_ID), data = dat)
t4 <- rbind(
  or_row(m0, "Unadjusted (profile-likelihood CI)"),
  or_row(m1, "Adjusted for age"),
  or_row(m2, "Adjusted for age and sex"),
  data.frame(Model = "Firth penalised, adjusted for age", OR = round(exp(coef(firth)["GroupIBD"]), 2),
             Lower_95CI = round(exp(firth$ci.lower["GroupIBD"]), 2), Upper_95CI = round(exp(firth$ci.upper["GroupIBD"]), 2),
             P_value = fmt_p(firth$prob["GroupIBD"]), Events = sum(dat$Thyroid_dysfunction), N = nrow(dat))
)
# Conditional logistic regression on the matched sets (case status as outcome,
# thyroid dysfunction as exposure). For 1:1 pairs the OR equals the ratio of
# discordant pairs, so it is directly comparable with the models above.
ct <- summary(clog)$conf.int
t4 <- rbind(t4, data.frame(Model = "Conditional logistic, matched pairs", OR = round(ct[1, 1], 2),
                           Lower_95CI = round(ct[1, 3], 2), Upper_95CI = round(ct[1, 4], 2),
                           P_value = fmt_p(summary(clog)$coefficients[1, 5]),
                           Events = sum(dat$Thyroid_dysfunction), N = nrow(dat)))
rownames(t4) <- NULL
save_table(t4, "Table4_logistic_models_thyroid_dysfunction")

# Events-per-variable check for the adjusted models
save_table(data.frame(Model = c("Age-adjusted", "Age- and sex-adjusted"),
                      Events = sum(dat$Thyroid_dysfunction), Parameters = c(2, 3),
                      EPV = round(sum(dat$Thyroid_dysfunction) / c(2, 3), 1)),
           "Table4B_events_per_variable")

# ---- Table 5: thyroid findings by IBD subtype ----------------------------------
t5 <- do.call(rbind, lapply(c("Thyroid_dysfunction", "Anti_TPO_positive", "Thyroid_US_abnormal", "Any_thyroid_abnormality"), function(v) {
  tab <- table(ibd$IBD_type, factor(ibd[[v]], levels = c(0, 1)))
  data.frame(Outcome = v,
             t(sapply(rownames(tab), function(r) sprintf("%d/%d (%.1f%%)", tab[r, "1"], sum(tab[r, ]), 100 * tab[r, "1"] / sum(tab[r, ])))),
             Fisher_P = fmt_p(fisher.test(tab)$p.value), check.names = FALSE)
}))
save_table(t5, "Table5_findings_by_IBD_subtype")

message("Tables written to output/tables")

# ---- Table 6: matched-pair (McNemar) analysis ----------------------------------
pairs <- dat %>% select(Match_ID, Group, Thyroid_dysfunction) %>%
  tidyr::pivot_wider(names_from = Group, values_from = Thyroid_dysfunction)
disc <- table(IBD = pairs$IBD, Control = pairs$Control)
b <- sum(pairs$IBD == 1 & pairs$Control == 0); c_ <- sum(pairs$IBD == 0 & pairs$Control == 1)
save_table(data.frame(Concordant_both = sum(pairs$IBD == 1 & pairs$Control == 1),
                      Concordant_neither = sum(pairs$IBD == 0 & pairs$Control == 0),
                      Discordant_case_only = b, Discordant_control_only = c_,
                      Matched_OR = round(b / max(c_, 0.5), 2),
                      Exact_McNemar_P = fmt_p(binom.test(b, b + c_)$p.value)),
           "Table6_matched_pairs_McNemar")
