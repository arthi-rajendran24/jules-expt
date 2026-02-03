# Load necessary libraries
# Ensure these are installed: install.packages(c("readr", "dplyr", "tidyr", "broom", "knitr"))
library(readr)
library(dplyr)
library(tidyr)
library(broom)
library(knitr)

# ==============================================================================
# 1. DATA LOADING AND CLEANING
# ==============================================================================

# Load dataset
data <- read_csv("RWD-Sample-data - Sheet1.csv", show_col_types = FALSE)

# Convert dates to Date objects
data <- data %>%
  mutate(
    admission_date = as.Date(admission_date),
    discharge_date = as.Date(discharge_date)
  )

# Calculate length_of_stay (overwrite existing)
data <- data %>%
  mutate(length_of_stay = as.numeric(discharge_date - admission_date))

# Data Quality Checks
# Verify admission_date < discharge_date
data <- data %>%
  filter(admission_date < discharge_date)

# Exclusion Criteria
# 1. Length of stay <= 0
# 2. Missing discharge_disposition
# 3. Missing primary_diagnosis
data_clean <- data %>%
  filter(length_of_stay > 0) %>%
  filter(!is.na(discharge_disposition)) %>%
  filter(!is.na(primary_diagnosis))

# ==============================================================================
# 2. PREPROCESSING
# ==============================================================================

# Derived Variables
data_clean <- data_clean %>%
  mutate(
    high_comorbidity = ifelse(comorbidity_score >= 5, 1, 0),
    polypharmacy_flag = ifelse(medication_count >= 10, 1, 0)
  )

# Imputation
# Function to calculate mode
get_mode <- function(v) {
  uniqv <- unique(v)
  uniqv[which.max(tabulate(match(v, uniqv)))]
}

# Impute missing values
# Binary/Categorical -> Mode
# Continuous -> Median
data_clean <- data_clean %>%
  mutate(
    sex = ifelse(is.na(sex), get_mode(sex[!is.na(sex)]), sex),
    discharge_disposition = ifelse(is.na(discharge_disposition), get_mode(discharge_disposition[!is.na(discharge_disposition)]), discharge_disposition),
    followup_scheduled = ifelse(is.na(followup_scheduled), get_mode(followup_scheduled[!is.na(followup_scheduled)]), followup_scheduled),
    age = ifelse(is.na(age), median(age, na.rm = TRUE), age),
    comorbidity_score = ifelse(is.na(comorbidity_score), median(comorbidity_score, na.rm = TRUE), comorbidity_score),
    prior_admissions_6m = ifelse(is.na(prior_admissions_6m), median(prior_admissions_6m, na.rm = TRUE), prior_admissions_6m),
    medication_count = ifelse(is.na(medication_count), median(medication_count, na.rm = TRUE), medication_count)
  )

# Encode categorical variables as factors
data_clean <- data_clean %>%
  mutate(
    sex = as.factor(sex),
    discharge_disposition = as.factor(discharge_disposition),
    readmitted_30d = as.factor(readmitted_30d) # Outcome variable
  )

# ==============================================================================
# 3. STATISTICAL ANALYSIS
# ==============================================================================

# ------------------------------------------------------------------------------
# 3.1 Descriptive Analysis
# ------------------------------------------------------------------------------

# Stratify by readmission status
descriptive_stats <- data_clean %>%
  group_by(readmitted_30d) %>%
  summarise(
    n = n(),
    mean_age = mean(age),
    median_los = median(length_of_stay),
    prop_female = mean(sex == "F"),
    mean_comorbidity = mean(comorbidity_score),
    mean_meds = mean(medication_count),
    prop_followup = mean(followup_scheduled)
  )

write_csv(descriptive_stats, "descriptive_stats.csv")

# ------------------------------------------------------------------------------
# 3.2 Inferential Analysis (Primary Model)
# ------------------------------------------------------------------------------

# Standardize continuous variables for Feature Importance (Standardized Coefficients)
data_scaled <- data_clean %>%
  mutate(across(c(age, comorbidity_score, prior_admissions_6m, medication_count, length_of_stay), scale))

# Logistic Regression Model
# Outcome: readmitted_30d
# Covariates: age, sex, comorbidity_score, prior_admissions_6m, medication_count, length_of_stay, discharge_disposition, followup_scheduled
model <- glm(readmitted_30d ~ age + sex + comorbidity_score + prior_admissions_6m +
               medication_count + length_of_stay + discharge_disposition + followup_scheduled,
             data = data_scaled, family = binomial)

# Calculate Odds Ratios and 95% CI
# Using the unscaled data for interpretable ORs would be standard for reporting risk,
# but for feature importance we typically look at standardized coeffs.
# The protocol asks for "Odds ratios with confidence intervals" AND "Feature importance ranking".
# I will run an unscaled model for the Risk Factors Table (ORs) and use the scaled model for Feature Importance.

model_unscaled <- glm(readmitted_30d ~ age + sex + comorbidity_score + prior_admissions_6m +
                        medication_count + length_of_stay + discharge_disposition + followup_scheduled,
                      data = data_clean, family = binomial)

# Extract Odds Ratios
risk_factors <- tidy(model_unscaled, exponentiate = TRUE, conf.int = TRUE) %>%
  select(term, estimate, conf.low, conf.high, p.value) %>%
  rename(odds_ratio = estimate)

write_csv(risk_factors, "risk_factors.csv")

# Feature Importance (Absolute value of standardized coefficients)
feature_importance <- tidy(model) %>%
  filter(term != "(Intercept)") %>%
  mutate(importance = abs(estimate)) %>%
  arrange(desc(importance)) %>%
  select(term, importance, estimate)

write_csv(feature_importance, "feature_importance.csv")

# ------------------------------------------------------------------------------
# 3.3 Subgroup Analyses
# ------------------------------------------------------------------------------

run_subgroup <- function(df, name) {
  tryCatch({
    m <- glm(readmitted_30d ~ age + sex + comorbidity_score + prior_admissions_6m +
               medication_count + length_of_stay + discharge_disposition + followup_scheduled,
             data = df, family = binomial)
    return(tidy(m, exponentiate = TRUE))
  }, error = function(e) return(NULL))
}

subgroup_results <- list(
  age_ge_65 = run_subgroup(filter(data_clean, age >= 65), "Age >= 65"),
  age_lt_65 = run_subgroup(filter(data_clean, age < 65), "Age < 65"),
  high_comorb = run_subgroup(filter(data_clean, high_comorbidity == 1), "High Comorbidity"),
  low_comorb = run_subgroup(filter(data_clean, high_comorbidity == 0), "Low Comorbidity"),
  home_discharge = run_subgroup(filter(data_clean, discharge_disposition == "Home"), "Home Discharge"),
  followup_yes = run_subgroup(filter(data_clean, followup_scheduled == 1), "Follow-up Scheduled"),
  followup_no = run_subgroup(filter(data_clean, followup_scheduled == 0), "No Follow-up")
)

# ------------------------------------------------------------------------------
# 3.4 Sensitivity Analyses
# ------------------------------------------------------------------------------

# 1. Alternative comorbidity thresholds
# Since we used >= 5 as main, let's try >= 3 and >= 7?
# Note: This affects the 'high_comorbidity' derived variable if used,
# but the main model uses the continuous score.
# If the intention is to check robustness of the continuous variable, it remains same.
# If the intention is to check the binary flag's predictive power:
sens_comorb_3 <- glm(readmitted_30d ~ (comorbidity_score >= 3) + age + sex, data = data_clean, family = binomial)
sens_comorb_7 <- glm(readmitted_30d ~ (comorbidity_score >= 7) + age + sex, data = data_clean, family = binomial)

# 2. Excluding extreme length of stay values (IQR method)
Q1 <- quantile(data_clean$length_of_stay, 0.25)
Q3 <- quantile(data_clean$length_of_stay, 0.75)
IQR <- Q3 - Q1
lower_bound <- Q1 - 1.5 * IQR
upper_bound <- Q3 + 1.5 * IQR

data_iqr <- data_clean %>%
  filter(length_of_stay >= lower_bound & length_of_stay <= upper_bound)

model_iqr <- glm(readmitted_30d ~ age + sex + comorbidity_score + prior_admissions_6m +
                   medication_count + length_of_stay + discharge_disposition + followup_scheduled,
                 data = data_iqr, family = binomial)

# 3. Removing patients with >= 4 prior admissions
data_prior <- data_clean %>%
  filter(prior_admissions_6m < 4)

model_prior <- glm(readmitted_30d ~ age + sex + comorbidity_score + prior_admissions_6m +
                     medication_count + length_of_stay + discharge_disposition + followup_scheduled,
                   data = data_prior, family = binomial)


# ==============================================================================
# 4. REPORT GENERATION
# ==============================================================================

report_content <- c(
  "# Real-World Analysis of 30-Day Hospital Readmissions",
  "",
  "## 1. Study Overview",
  paste("Total patients included in analysis:", nrow(data_clean)),
  paste("Readmission Rate:", round(mean(data_clean$readmitted_30d == "1") * 100, 2), "%"),
  "",
  "## 2. Descriptive Analysis",
  "Baseline characteristics stratified by readmission status:",
  kable(descriptive_stats, format = "markdown"),
  "",
  "## 3. Risk Factors (Multivariable Logistic Regression)",
  "Odds Ratios and 95% Confidence Intervals:",
  kable(risk_factors, format = "markdown"),
  "",
  "## 4. Feature Importance",
  "Based on absolute standardized coefficients:",
  kable(feature_importance, format = "markdown"),
  "",
  "## 5. Sensitivity Analysis Results",
  "### Excluding Extreme LOS (IQR Method)",
  paste("Number of records remaining:", nrow(data_iqr)),
  "Model results (IQR exclusion):",
  kable(tidy(model_iqr, exponentiate = TRUE), format = "markdown"),
  "",
  "### Excluding >= 4 Prior Admissions",
  paste("Number of records remaining:", nrow(data_prior)),
  "Model results (Prior admissions exclusion):",
  kable(tidy(model_prior, exponentiate = TRUE), format = "markdown")
)

writeLines(report_content, "analysis_report.md")

cat("Analysis complete. Files generated:\n")
cat("- descriptive_stats.csv\n")
cat("- risk_factors.csv\n")
cat("- feature_importance.csv\n")
cat("- analysis_report.md\n")
