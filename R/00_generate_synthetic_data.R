# ==============================================================================
# 00_generate_synthetic_data.R
# Builds a synthetic 1:1 matched case-control dataset (65 patients with
# inflammatory bowel disease and 65 healthy controls) with thyroid function,
# autoimmunity and ultrasound findings.
#
# Cases and controls are simulated separately from two Gaussian copulas, so the
# groups can differ in spread as well as in location (thyroid dysfunction sits
# in both tails of TSH). Parameters are aggregate only: quantiles, category
# proportions and latent correlations. Controls are then paired to cases on sex
# and nearest age to create matched sets. Derived variables (BMI, abnormal
# flags, thyroid function pattern) are computed from fixed reference ranges.
# No real participant record is used.
# ==============================================================================

source(file.path("R", "utils_synthetic.R"))

# ---- Aggregate simulation parameters (quantile curves + latent correlations) ----
spec_cases_margins <- list(
  Age_years = list(type = "numeric", digits = 0,
    p = c(0, 0.01, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95, 0.99, 1),
    q = c(19.5, 20, 22, 22.4, 23.6, 26, 27, 28.2, 29.4, 30, 31, 32, 32.2, 33, 34, 34.8, 36, 36, 37, 38, 39, 40, 40.25)),
  Sex = list(type = "categorical",
    levels = c("Female", "Male"),
    prob = c(0.523, 0.477)),
  Social_level = list(type = "categorical",
    levels = c("Low", "Middle", "High"),
    prob = c(0.308, 0.507, 0.185)),
  Height_cm = list(type = "numeric", digits = 1,
    p = c(0, 0.01, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95, 0.99, 1),
    q = c(145.5, 146.2, 149, 155.3, 156.7, 159, 160.7, 162.5, 163.4, 163.7, 164.8, 166.2, 168.1, 169.9, 171.1, 172.6, 173.6, 175.6, 176.4, 177.5, 180.4, 187.5, 189.3)),
  Weight_kg = list(type = "numeric", digits = 1,
    p = c(0, 0.01, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95, 0.99, 1),
    q = c(44.04, 45, 48.86, 54.1, 55.7, 58.76, 62.5, 65.1, 67, 67.84, 69.24, 70.5, 73.1, 74.04, 75.9, 77.26, 78.6, 80.06, 87.14, 89.16, 95.38, 100.7, 102)),
  SBP_mmHg = list(type = "numeric", digits = 0,
    p = c(0, 0.01, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95, 0.99, 1),
    q = c(91.5, 92.92, 98.6, 102.8, 107.6, 109.8, 113, 114.2, 115.4, 118.6, 120, 122, 124.2, 125, 127, 128, 132, 134, 135, 136.6, 139.8, 142.7, 143.4)),
  DBP_mmHg = list(type = "numeric", digits = 0,
    p = c(0, 0.01, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95, 0.99, 1),
    q = c(60.25, 60.64, 62.2, 64, 65.6, 67, 68, 69, 70, 72, 73.8, 75, 76, 77.4, 80.6, 81, 83, 84.2, 87, 87.6, 91, 97.96, 99.7)),
  Family_history_thyroid = list(type = "discrete",
    levels = c("0", "1"),
    prob = c(0.831, 0.169)),
  TSH_mIU_L = list(type = "numeric", digits = 3,
    p = c(0, 0.01, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95, 0.99, 1),
    q = c(-0.00575, 0.0082, 0.064, 0.316, 0.786, 1.068, 1.45, 1.726, 1.814, 1.99, 2.074, 2.29, 2.352, 2.512, 2.728, 2.838, 2.92, 2.984, 3.232, 4.076, 9.288, 15.71, 17.32)),
  Free_T3_pg_mL = list(type = "numeric", digits = 2,
    p = c(0, 0.01, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95, 0.99, 1),
    q = c(0.9948, 1.235, 2.196, 2.394, 2.514, 2.62, 2.82, 2.842, 2.942, 2.99, 3.11, 3.16, 3.21, 3.294, 3.45, 3.524, 3.63, 3.7, 3.774, 3.918, 6.54, 8.632, 9.155)),
  Free_T4_ng_dL = list(type = "numeric", digits = 2,
    p = c(0, 0.01, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95, 0.99, 1),
    q = c(0.353, 0.4196, 0.686, 0.816, 0.89, 0.93, 0.96, 0.992, 1.024, 1.05, 1.116, 1.18, 1.216, 1.274, 1.332, 1.388, 1.41, 1.42, 1.546, 1.748, 2.54, 3.28, 3.465)),
  Anti_TPO_IU_mL = list(type = "numeric", digits = 1,
    p = c(0, 0.01, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95, 0.99, 1),
    q = c(2.405, 2.764, 4.2, 5.12, 5.62, 5.96, 6.3, 7.56, 7.98, 8.16, 8.76, 10.3, 10.8, 12.6, 13.78, 16.04, 17.3, 19.92, 22.88, 33.32, 70.4, 147.1, 166.3)),
  TRAb_IU_L = list(type = "numeric", digits = 2,
    p = c(0, 0.01, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95, 0.99, 1),
    q = c(0.1555, 0.1664, 0.21, 0.264, 0.29, 0.316, 0.35, 0.36, 0.37, 0.39, 0.42, 0.43, 0.47, 0.48, 0.514, 0.618, 0.67, 0.742, 0.896, 1.004, 1.332, 2.626, 2.95)),
  Thyroid_US_abnormal = list(type = "discrete",
    levels = c("0", "1"),
    prob = c(0.8, 0.2)),
  IBD_type = list(type = "categorical",
    levels = c("Ulcerative colitis", "Crohn disease"),
    prob = c(0.6, 0.4)),
  IBD_duration_years = list(type = "numeric", digits = 1,
    p = c(0, 0.01, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95, 0.99, 1),
    q = c(0.135, 0.264, 0.78, 1.6, 1.96, 2.18, 2.5, 2.72, 3.04, 3.38, 3.7, 3.9, 4.64, 5.28, 5.84, 6.28, 6.9, 7.28, 8, 9.02, 10.34, 10.96, 11.12)),
  Fecal_calprotectin_ug_g = list(type = "numeric", digits = 0,
    p = c(0, 0.01, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95, 0.99, 1),
    q = c(66.15, 69.6, 83.4, 94.2, 121.4, 158.8, 173, 190.4, 209.6, 229.4, 238.6, 265, 284.2, 300, 329.2, 377.2, 408, 445, 500.4, 556.4, 668.8, 1314, 1475)),
  Medication_category = list(type = "categorical",
    levels = c("5-ASA", "Corticosteroid", "Immunomodulator", "Biologic therapy", "Combination therapy"),
    prob = c(0.354, 0.108, 0.123, 0.185, 0.231))
)

# Latent (normal-scale) correlation matrix, rows/columns in the order above
spec_cases_corr <- matrix(c(
   1.00,-0.10, 0.19,-0.23,-0.10, 0.16,-0.07,-0.09,-0.04, 0.19, 0.28,-0.04, 0.09, 0.19,-0.04, 0.10, 0.15, 0.05,
  -0.10, 1.00,-0.38, 0.89, 0.44,-0.29,-0.11, 0.42,-0.12, 0.01, 0.09,-0.30, 0.03,-0.02, 0.16,-0.28,-0.10, 0.02,
   0.19,-0.38, 1.00,-0.27, 0.08, 0.23, 0.03, 0.03, 0.17,-0.03, 0.01, 0.26, 0.07, 0.06,-0.12, 0.07, 0.16,-0.18,
  -0.23, 0.89,-0.27, 1.00, 0.54,-0.29, 0.03, 0.30,-0.06, 0.05, 0.06,-0.17, 0.04, 0.14, 0.05,-0.12,-0.15, 0.03,
  -0.10, 0.44, 0.08, 0.54, 1.00, 0.05, 0.15,-0.13,-0.19, 0.02, 0.02,-0.24, 0.07,-0.18, 0.02,-0.01,-0.08,-0.07,
   0.16,-0.29, 0.23,-0.29, 0.05, 1.00,-0.09,-0.33,-0.05, 0.05, 0.10,-0.14,-0.13,-0.11,-0.08,-0.05,-0.11, 0.01,
  -0.07,-0.11, 0.03, 0.03, 0.15,-0.09, 1.00,-0.08,-0.01,-0.22,-0.30,-0.11,-0.20,-0.19,-0.11, 0.19, 0.07, 0.12,
  -0.09, 0.42, 0.03, 0.30,-0.13,-0.33,-0.08, 1.00,-0.19, 0.10, 0.14, 0.40,-0.01,-0.04, 0.09,-0.24, 0.15, 0.12,
  -0.04,-0.12, 0.17,-0.06,-0.19,-0.05,-0.01,-0.19, 1.00,-0.40,-0.41, 0.28,-0.11, 0.34,-0.20, 0.08,-0.06,-0.11,
   0.19, 0.01,-0.03, 0.05, 0.02, 0.05,-0.22, 0.10,-0.40, 1.00, 0.88,-0.14, 0.63, 0.62,-0.20, 0.05,-0.06, 0.05,
   0.28, 0.09, 0.01, 0.06, 0.02, 0.10,-0.30, 0.14,-0.41, 0.88, 1.00,-0.14, 0.59, 0.56,-0.13,-0.04,-0.08, 0.06,
  -0.04,-0.30, 0.26,-0.17,-0.24,-0.14,-0.11, 0.40, 0.28,-0.14,-0.14, 1.00,-0.04, 0.11, 0.16, 0.09,-0.03,-0.05,
   0.09, 0.03, 0.07, 0.04, 0.07,-0.13,-0.20,-0.01,-0.11, 0.63, 0.59,-0.04, 1.00, 0.59,-0.11, 0.11,-0.09, 0.14,
   0.19,-0.02, 0.06, 0.14,-0.18,-0.11,-0.19,-0.04, 0.34, 0.62, 0.56, 0.11, 0.59, 1.00,-0.48, 0.24,-0.08,-0.06,
  -0.04, 0.16,-0.12, 0.05, 0.02,-0.08,-0.11, 0.09,-0.20,-0.20,-0.13, 0.16,-0.11,-0.48, 1.00,-0.23, 0.07, 0.19,
   0.10,-0.28, 0.07,-0.12,-0.01,-0.05, 0.19,-0.24, 0.08, 0.05,-0.04, 0.09, 0.11, 0.24,-0.23, 1.00, 0.05, 0.32,
   0.15,-0.10, 0.16,-0.15,-0.08,-0.11, 0.07, 0.15,-0.06,-0.06,-0.08,-0.03,-0.09,-0.08, 0.07, 0.05, 1.00, 0.08,
   0.05, 0.02,-0.18, 0.03,-0.07, 0.01, 0.12, 0.12,-0.11, 0.05, 0.06,-0.05, 0.14,-0.06, 0.19, 0.32, 0.08, 1.00
), nrow = 18, byrow = TRUE, dimnames = list(names(spec_cases_margins), names(spec_cases_margins)))

spec_cases <- list(margins = spec_cases_margins, corr = spec_cases_corr)

spec_controls_margins <- list(
  Age_years = list(type = "numeric", digits = 0,
    p = c(0, 0.01, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95, 0.99, 1),
    q = c(20.55, 20.64, 21, 22.4, 23, 24, 24, 25, 26, 26, 27, 28, 28, 29, 29.6, 30.8, 32, 33.2, 34.4, 35, 37, 39.72, 40.4)),
  Sex = list(type = "categorical",
    levels = c("Female", "Male"),
    prob = c(0.523, 0.477)),
  Social_level = list(type = "categorical",
    levels = c("Low", "Middle", "High"),
    prob = c(0.308, 0.507, 0.185)),
  Height_cm = list(type = "numeric", digits = 1,
    p = c(0, 0.01, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95, 0.99, 1),
    q = c(148.9, 149.2, 150.5, 152.7, 155.4, 157, 158.3, 161.1, 162.5, 163.9, 164.5, 166.4, 167.6, 168.7, 172, 174.9, 177, 179.3, 180.5, 182, 183.4, 188, 189.2)),
  Weight_kg = list(type = "numeric", digits = 1,
    p = c(0, 0.01, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95, 0.99, 1),
    q = c(43.73, 45, 50.08, 53.84, 56.02, 56.82, 58.8, 59.7, 62.74, 67.56, 69.24, 72.5, 73.6, 76.44, 77.52, 79.28, 81.8, 83.84, 89.08, 94.52, 98.08, 107.2, 109.5)),
  SBP_mmHg = list(type = "numeric", digits = 0,
    p = c(0, 0.01, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95, 0.99, 1),
    q = c(88.2, 90, 97.2, 104.2, 107.6, 109.8, 112, 115, 115.4, 118, 118.8, 119, 122, 122.8, 124.6, 126, 128, 129.2, 131.4, 134.2, 136.8, 143.8, 145.6)),
  DBP_mmHg = list(type = "numeric", digits = 0,
    p = c(0, 0.01, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95, 0.99, 1),
    q = c(57.05, 57.92, 61.4, 63.4, 67.6, 68.8, 70, 72.2, 73, 74, 74, 76, 76.2, 78.4, 80, 81, 85, 87, 87.4, 89.6, 90, 94.36, 95.45)),
  Family_history_thyroid = list(type = "discrete",
    levels = c("0", "1"),
    prob = c(0.908, 0.092)),
  TSH_mIU_L = list(type = "numeric", digits = 3,
    p = c(0, 0.01, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95, 0.99, 1),
    q = c(0.1965, 0.2716, 0.572, 0.998, 1.156, 1.24, 1.53, 1.702, 1.85, 2.036, 2.148, 2.29, 2.344, 2.594, 2.616, 2.682, 2.86, 2.938, 3.164, 3.558, 4.432, 17.19, 20.38)),
  Free_T3_pg_mL = list(type = "numeric", digits = 2,
    p = c(0, 0.01, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95, 0.99, 1),
    q = c(1.53, 1.582, 1.79, 2.014, 2.304, 2.428, 2.51, 2.604, 2.68, 2.71, 2.786, 2.86, 2.918, 3.046, 3.216, 3.328, 3.39, 3.474, 3.634, 3.75, 3.854, 3.956, 3.982)),
  Free_T4_ng_dL = list(type = "numeric", digits = 2,
    p = c(0, 0.01, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95, 0.99, 1),
    q = c(0.204, 0.324, 0.804, 0.944, 0.97, 1.008, 1.02, 1.06, 1.08, 1.128, 1.17, 1.21, 1.224, 1.274, 1.306, 1.32, 1.4, 1.414, 1.47, 1.51, 1.554, 1.667, 1.695)),
  Anti_TPO_IU_mL = list(type = "numeric", digits = 1,
    p = c(0, 0.01, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95, 0.99, 1),
    q = c(2.885, 3.412, 5.52, 5.94, 6.36, 7.08, 7.6, 8.46, 9.18, 9.98, 11, 12, 13.7, 14.74, 17.72, 22.32, 24.9, 29.08, 35.1, 39.6, 92.96, 178.4, 199.8)),
  TRAb_IU_L = list(type = "numeric", digits = 2,
    p = c(0, 0.01, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95, 0.99, 1),
    q = c(0.153, 0.1628, 0.202, 0.24, 0.24, 0.25, 0.31, 0.32, 0.334, 0.36, 0.396, 0.46, 0.47, 0.484, 0.536, 0.566, 0.63, 0.742, 0.784, 0.906, 1.062, 1.234, 1.277)),
  Thyroid_US_abnormal = list(type = "discrete",
    levels = c("0", "1"),
    prob = c(0.831, 0.169))
)

# Latent (normal-scale) correlation matrix, rows/columns in the order above
spec_controls_corr <- matrix(c(
   1.00,-0.20, 0.22,-0.13,-0.10,-0.06,-0.03,-0.02,-0.19, 0.07,-0.06,-0.19,-0.17,-0.14,
  -0.20, 1.00,-0.38, 0.94, 0.59, 0.33,-0.01, 0.05, 0.24,-0.37,-0.09,-0.03, 0.04, 0.09,
   0.22,-0.38, 1.00,-0.20,-0.21,-0.13,-0.41, 0.11,-0.05, 0.19, 0.00, 0.01,-0.16, 0.12,
  -0.13, 0.94,-0.20, 1.00, 0.59, 0.29,-0.04, 0.24, 0.30,-0.37,-0.23,-0.05,-0.06, 0.23,
  -0.10, 0.59,-0.21, 0.59, 1.00, 0.27, 0.06, 0.04, 0.33,-0.25,-0.17, 0.07,-0.05, 0.21,
  -0.06, 0.33,-0.13, 0.29, 0.27, 1.00, 0.09, 0.24, 0.07,-0.15,-0.02, 0.10, 0.03, 0.13,
  -0.03,-0.01,-0.41,-0.04, 0.06, 0.09, 1.00,-0.18, 0.11, 0.06,-0.16,-0.12, 0.07,-0.11,
  -0.02, 0.05, 0.11, 0.24, 0.04, 0.24,-0.18, 1.00,-0.19, 0.01, 0.05, 0.29,-0.33, 0.52,
  -0.19, 0.24,-0.05, 0.30, 0.33, 0.07, 0.11,-0.19, 1.00,-0.38,-0.55, 0.08,-0.08, 0.60,
   0.07,-0.37, 0.19,-0.37,-0.25,-0.15, 0.06, 0.01,-0.38, 1.00, 0.34, 0.07, 0.14,-0.32,
  -0.06,-0.09, 0.00,-0.23,-0.17,-0.02,-0.16, 0.05,-0.55, 0.34, 1.00,-0.02, 0.12,-0.41,
  -0.19,-0.03, 0.01,-0.05, 0.07, 0.10,-0.12, 0.29, 0.08, 0.07,-0.02, 1.00, 0.14, 0.61,
  -0.17, 0.04,-0.16,-0.06,-0.05, 0.03, 0.07,-0.33,-0.08, 0.14, 0.12, 0.14, 1.00,-0.10,
  -0.14, 0.09, 0.12, 0.23, 0.21, 0.13,-0.11, 0.52, 0.60,-0.32,-0.41, 0.61,-0.10, 1.00
), nrow = 14, byrow = TRUE, dimnames = list(names(spec_controls_margins), names(spec_controls_margins)))

spec_controls <- list(margins = spec_controls_margins, corr = spec_controls_corr)

n_pairs <- 65
cases <- simulate_copula(spec_cases, n = n_pairs, seed = 2026)
controls <- simulate_copula(spec_controls, n = n_pairs, seed = 2027)
cases$Group <- "IBD"; controls$Group <- "Control"
for (v in setdiff(names(cases), names(controls))) controls[[v]] <- NA
controls <- controls[, names(cases)]

# Pair each case with an unused control of the same sex and nearest age
controls$Match_ID <- NA_integer_
cases$Match_ID <- seq_len(n_pairs)
for (i in order(cases$Age_years)) {
  free <- which(is.na(controls$Match_ID))
  same <- free[controls$Sex[free] == cases$Sex[i]]
  pool <- if (length(same)) same else free
  j <- pool[which.min(abs(controls$Age_years[pool] - cases$Age_years[i]))]
  controls$Match_ID[j] <- cases$Match_ID[i]
}

dat <- rbind(cases, controls)
dat$Participant_ID <- sprintf("SYN-%03d", seq_len(nrow(dat)))

# Laboratory values cannot be negative
labs <- c("TSH_mIU_L", "Free_T3_pg_mL", "Free_T4_ng_dL", "Anti_TPO_IU_mL", "TRAb_IU_L")
dat[labs] <- lapply(dat[labs], function(x) pmax(x, 0.005))

# Reference ranges used for flags and patterns
ref <- list(TSH = c(0.5, 4.6), FT3 = c(1.8, 4.1), FT4 = c(0.65, 1.8), TPO = 35, TRAb = 1.5)
dat <- within(dat, {
  BMI_kg_m2         <- round(Weight_kg / (Height_cm / 100)^2, 1)
  TSH_abnormal      <- as.integer(TSH_mIU_L < ref$TSH[1] | TSH_mIU_L > ref$TSH[2])
  Free_T3_abnormal  <- as.integer(Free_T3_pg_mL < ref$FT3[1] | Free_T3_pg_mL > ref$FT3[2])
  Free_T4_abnormal  <- as.integer(Free_T4_ng_dL < ref$FT4[1] | Free_T4_ng_dL > ref$FT4[2])
  Anti_TPO_positive <- as.integer(Anti_TPO_IU_mL > ref$TPO)
  TRAb_positive     <- as.integer(TRAb_IU_L > ref$TRAb)
  Thyroid_function_pattern <- ifelse(TSH_mIU_L < ref$TSH[1] & (Free_T4_ng_dL > ref$FT4[2] | Free_T3_pg_mL > ref$FT3[2]), "Overt hyperthyroidism",
                              ifelse(TSH_mIU_L < ref$TSH[1], "Subclinical hyperthyroidism",
                              ifelse(TSH_mIU_L > ref$TSH[2] & Free_T4_ng_dL < ref$FT4[1], "Overt hypothyroidism",
                              ifelse(TSH_mIU_L > ref$TSH[2], "Subclinical hypothyroidism",
                              ifelse(Free_T3_pg_mL < ref$FT3[1], "Low T3 pattern", "Euthyroid")))))
  Thyroid_dysfunction <- as.integer(Thyroid_function_pattern != "Euthyroid")
  Any_thyroid_abnormality <- as.integer(Thyroid_dysfunction | Anti_TPO_positive | TRAb_positive | Thyroid_US_abnormal)
})

front <- c("Participant_ID", "Match_ID", "Group")
dat <- dat[order(dat$Match_ID, dat$Group != "IBD"), c(front, setdiff(names(dat), front))]
dir.create("data", showWarnings = FALSE)
write.csv(dat, file.path("data", "synthetic_matched_case_control_n130.csv"), row.names = FALSE, na = "")
message("Synthetic case-control dataset written: ", nrow(dat), " rows")
