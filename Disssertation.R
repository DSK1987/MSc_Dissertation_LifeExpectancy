# ===============================================================
# COMPLETE R SCRIPT — Chapter 4 (all tables & figures reproduced)
# + NEW: SECTION 4.2a Stepwise AIC Selection (LM)
# ===============================================================

# ----------------------------- Packages -----------------------------
suppressPackageStartupMessages({
  library(tidyverse)
  library(readr)
  library(stringr)
  library(broom)
  library(broom.mixed)
  library(lme4)
  library(geepack)
  library(clubSandwich)
  library(sandwich)
  library(car)
  library(MASS)       # masks dplyr::select; use dplyr:: prefixes
  library(performance)
  library(ggrepel)
  library(ggpubr)
  library(patchwork)
  library(data.table)
  library(scales)
  library(gridExtra)
  library(cowplot)
  library(corrplot)
  library(janitor)
  library(nlme)
})

# ---------------------- Paths & I/O --------------------------
DATA_CANDIDATES <- c("data/Life Expectancy Data.csv", "Life Expectancy Data.csv")
DATA_PATH <- DATA_CANDIDATES[file.exists(DATA_CANDIDATES)][1]
if (is.na(DATA_PATH)) stop("WHO CSV not found. Put 'Life Expectancy Data.csv' in working dir or data/")

DIR_OUT <- "output"
DIR_TBL <- file.path(DIR_OUT, "tables")
DIR_FIG <- file.path(DIR_OUT, "figures")
dir.create(DIR_OUT, showWarnings = FALSE, recursive = TRUE)
dir.create(DIR_TBL, showWarnings = FALSE, recursive = TRUE)
dir.create(DIR_FIG, showWarnings = FALSE, recursive = TRUE)

write_tbl <- function(df, fname) utils::write.csv(df, file.path(DIR_TBL, fname), row.names = FALSE)
save_fig <- function(p, fname, w = 8, h = 5.5, dpi = 320, bg = "white") {
  ggplot2::ggsave(file.path(DIR_FIG, fname), plot = p, width = w, height = h, dpi = dpi, bg = bg)
}

# ---------------------- Load & Clean Data --------------------
raw <- utils::read.csv(DATA_PATH, check.names = FALSE, stringsAsFactors = FALSE)
df  <- raw %>% janitor::clean_names()

needed <- c("country","year","status","life_expectancy","adult_mortality",
            "alcohol","bmi","gdp","schooling")

df <- df %>%
  dplyr::select(dplyr::any_of(needed)) %>%
  dplyr::mutate(
    country = as.factor(country),
    year    = as.integer(year),
    status  = if ("status" %in% names(.)) as.factor(status) else NA
  ) %>%
  dplyr::filter(!is.na(life_expectancy), life_expectancy > 0) %>%
  dplyr::mutate(
    log_gdp = log(gdp),
    year_c  = year - mean(year, na.rm = TRUE)
  )

who_data <- df %>%
  dplyr::select(country, year, year_c, status, life_expectancy,
                adult_mortality, alcohol, bmi, log_gdp, schooling) %>%
  stats::na.omit()

cat("\nData rows after complete-case filtering:", nrow(who_data),
    "\nDistinct countries:", dplyr::n_distinct(who_data$country), "\n\n")

# ===============================================================
# SECTION 4.1: DESCRIPTIVE OVERVIEW
# ===============================================================
desc_stats <- psych::describe(who_data[, c("life_expectancy","adult_mortality","alcohol","bmi","log_gdp","schooling","year")])
desc_table <- round(desc_stats[, c("n","mean","sd","min","max")], 2)
cat("\nTable 4.0: Descriptive Statistics\n"); print(desc_table)
write_tbl(as.data.frame(desc_table) %>% tibble::rownames_to_column("Variable"),
          "Table_4_0_Descriptive_Statistics.csv")

p41 <- ggplot(who_data, aes(x = factor(year), y = life_expectancy)) +
  geom_boxplot() +
  labs(title = "Figure 4.1: Life Expectancy by Year (2000–2015)", x = "Year", y = "Life Expectancy") +
  theme_minimal()
p41
save_fig(p41, "Fig_4_01_LE_by_Year.png")

p42 <- ggplot(who_data, aes(x = life_expectancy)) +
  geom_histogram(binwidth = 2, color = "black") +
  labs(title = "Figure 4.2: Histogram of Global Life Expectancy", x = "Life Expectancy", y = "Count") +
  theme_minimal()
p42
save_fig(p42, "Fig_4_02_LE_Histogram.png")

# ===============================================================
# SECTION 4.2a: STEPWISE AIC SELECTION (Linear Model)
# ===============================================================
# Use the complete-case 'who_data' to avoid row mismatch in stepAIC.
candidate_vars <- c("log_gdp","alcohol","bmi","schooling","adult_mortality","year_c")
full_formula   <- as.formula(paste("life_expectancy ~", paste(candidate_vars, collapse = " + ")))

# Null and Full models
null_mod <- lm(life_expectancy ~ 1, data = who_data)                   # intercept only
full_mod <- lm(full_formula, data = who_data)                          # all predictors

# Forward
fit_fwd  <- stepAIC(null_mod,
                    scope = list(lower = ~1, upper = full_formula),
                    direction = "forward", trace = TRUE)

# Backward
fit_bwd  <- stepAIC(full_mod, direction = "backward", trace = TRUE)

# Both
fit_both <- stepAIC(null_mod,
                    scope = list(lower = ~1, upper = full_formula),
                    direction = "both", trace = TRUE)

# Summaries & export
step_models <- list(Forward = fit_fwd, Backward = fit_bwd, Both = fit_both)
step_summ   <- purrr::map_df(names(step_models), function(nm) {
  m <- step_models[[nm]]
  tibble::tibble(
    Procedure = nm,
    AIC       = AIC(m),
    BIC       = BIC(m),
    Adj_R2    = summary(m)$adj.r.squared,
    Formula   = paste(deparse(formula(m)), collapse = "")
  )
})
cat("\nTable 4.1a: Stepwise AIC Selection Summary\n"); print(step_summ)
write_tbl(step_summ, "Table_4_1a_Stepwise_AIC_Summary.csv")

# Coefficients of the final 'both' model (you can switch to Forward/Backward if preferred)
coef_both <- broom::tidy(fit_both, conf.int = TRUE)
cat("\nTable 4.1b: Stepwise (Both) Final Model Coefficients\n"); print(coef_both)
write_tbl(coef_both, "Table_4_1b_Stepwise_Both_Final_Coefficients.csv")

# Optional: VIF for the selected 'both' model (exclude intercept)
vif_step <- tryCatch({
  car::vif(lm(formula(fit_both), data = who_data))
}, error = function(e) NA)
if (!all(is.na(vif_step))) {
  write_tbl(
    data.frame(Variable = names(vif_step), VIF = as.numeric(vif_step)),
    "Table_4_1c_Stepwise_Both_VIF.csv"
  )
}

# ===============================================================
# SECTION 4.2: GEE MODEL (Population-Averaged)
# ===============================================================
gee_model <- geeglm(
  life_expectancy ~ log_gdp + alcohol + bmi + schooling + adult_mortality + year_c,
  id = country, data = who_data, family = gaussian, corstr = "exchangeable"
)
cat("\nSummary: GEE Model\n"); print(summary(gee_model))

gee_table <- round(coef(summary(gee_model)), 4)
cat("\nTable 4.1: GEE Model Coefficients\n"); print(gee_table)
write_tbl(gee_table %>% as.data.frame() %>% tibble::rownames_to_column("Predictor"),
          "Table_4_1_GEE_Coefficients.csv")

p44 <- ggplot(who_data, aes(x = log_gdp, y = life_expectancy)) +
  geom_point(alpha = 0.4) +
  geom_smooth(method = "loess") +
  labs(title = "Figure 4.4: GDP per Capita (log) vs Life Expectancy", x = "log(GDP per capita)", y = "Life Expectancy") +
  theme_minimal()
p44
save_fig(p44, "Fig_4_04_LogGDP_vs_LE.png")

who_scaled <- who_data %>%
  dplyr::mutate(
    log_gdp_s         = scale(log_gdp)[,1],
    alcohol_s         = scale(alcohol)[,1],
    bmi_s             = scale(bmi)[,1],
    schooling_s       = scale(schooling)[,1],
    adult_mortality_s = scale(adult_mortality)[,1],
    year_c_s          = scale(year_c)[,1]
  )

gee_std <- geeglm(
  life_expectancy ~ log_gdp_s + alcohol_s + bmi_s + schooling_s + adult_mortality_s + year_c_s,
  id = country, data = who_scaled, family = gaussian, corstr = "exchangeable"
)

std_df <- data.frame(
  Predictor = names(coef(gee_std)),
  StdCoef   = as.numeric(coef(gee_std))
) %>% dplyr::filter(Predictor != "(Intercept)")

p45 <- ggplot(std_df, aes(x = reorder(Predictor, StdCoef), y = StdCoef, fill = StdCoef > 0)) +
  geom_bar(stat = "identity") +
  coord_flip() +
  labs(title = "Figure 4.5: Standardised Coefficients (GEE with scaled predictors)",
       x = "Predictor (scaled)", y = "Standardised Coefficient") +
  scale_fill_manual(values = c("TRUE" = "grey60", "FALSE" = "grey30")) +
  theme_minimal()
p45
save_fig(p45, "Fig_4_05_GEE_Standardised_Coefficients.png")

# ===============================================================
# SECTION 4.3: LME MODELS (Subject-Specific)
# ===============================================================
lme_ri <- nlme::lme(
  life_expectancy ~ log_gdp + alcohol + bmi + schooling + adult_mortality + year_c,
  random = ~ 1 | country, data = who_data, method = "REML"
)
cat("\nSummary: LME (Random Intercept)\n"); print(summary(lme_ri))

lme_rs <- nlme::lme(
  life_expectancy ~ log_gdp + alcohol + bmi + schooling + adult_mortality + year_c,
  random = ~ 1 + year_c | country, data = who_data, method = "REML"
)
cat("\nSummary: LME (Random Intercept + Random Slope for year_c)\n"); print(summary(lme_rs))

lme_ri_ml <- update(lme_ri, method = "ML")
lme_rs_ml <- update(lme_rs, method = "ML")
cat("\nLME RI vs RS (ML) comparison:\n"); print(anova(lme_ri_ml, lme_rs_ml))

lme_table <- as.data.frame(summary(lme_rs)$tTable)
lme_table$Predictor <- rownames(lme_table); rownames(lme_table) <- NULL
cat("\nTable 4.2: LME Fixed Effects (Random Intercept + Slope)\n"); print(lme_table)
write_tbl(lme_table, "Table_4_2_LME_RS_Fixed_Effects.csv")

lme_std <- nlme::lme(
  life_expectancy ~ log_gdp_s + alcohol_s + bmi_s + schooling_s + adult_mortality_s + year_c_s,
  random = ~ 1 + year_c_s | country, data = who_scaled, method = "REML"
)
std_lme_df <- data.frame(
  Predictor = names(nlme::fixef(lme_std)),
  StdCoef   = as.numeric(nlme::fixef(lme_std))
) %>% dplyr::filter(Predictor != "(Intercept)")
p46 <- ggplot(std_lme_df, aes(x = reorder(Predictor, StdCoef), y = StdCoef, fill = StdCoef > 0)) +
  geom_bar(stat = "identity") +
  coord_flip() +
  labs(title = "Figure 4.6: Standardised Fixed Effects (LME with scaled predictors)",
       x = "Predictor (scaled)", y = "Standardised Coefficient") +
  scale_fill_manual(values = c("TRUE" = "grey60", "FALSE" = "grey30")) +
  theme_minimal()
p46
save_fig(p46, "Fig_4_06_LME_Standardised_Fixed_Effects.png")

# ---- Random intercepts (Top/Bottom 15)
re_df <- nlme::ranef(lme_rs)
re_df$Country <- rownames(re_df)
int_col <- if ("(Intercept)" %in% names(re_df)) "(Intercept)" else names(re_df)[1]

ranef_df <- tibble::tibble(
  Country   = re_df$Country,
  Intercept = as.numeric(re_df[[int_col]]),
  year_c    = if ("year_c" %in% names(re_df)) as.numeric(re_df[["year_c"]]) else NA_real_
)

top_bottom <- dplyr::bind_rows(
  ranef_df %>% dplyr::arrange(dplyr::desc(Intercept)) %>% dplyr::slice_head(n = 15) %>% dplyr::mutate(Direction = "Top 15"),
  ranef_df %>% dplyr::arrange(Intercept)              %>% dplyr::slice_head(n = 15) %>% dplyr::mutate(Direction = "Bottom 15")
) %>% dplyr::mutate(Intercept = round(Intercept, 2))

cat("\nTable 4.3: Top/Bottom 15 Country Random Intercepts (LME RS)\n"); print(top_bottom)
write_tbl(top_bottom, "Table_4_3_Random_Intercepts_TopBottom15.csv")

p410 <- ggplot(top_bottom, aes(x = reorder(Country, Intercept), y = Intercept, fill = Intercept > 0)) +
  geom_col() +
  coord_flip() +
  labs(title = "Figure 4.10: Top and Bottom 15 Country-Level Random Intercepts",
       x = "Country", y = "Random Intercept Deviation") +
  scale_fill_manual(values = c("TRUE" = "grey60", "FALSE" = "grey30")) +
  theme_minimal()
p410
save_fig(p410, "Fig_4_10_TopBottom_Random_Intercepts.png")

# ===============================================================
# SECTION 4.3.1: TEMPORAL INTERACTIONS (Year)
# ===============================================================
lme_interact <- nlme::lme(
  life_expectancy ~ (log_gdp + alcohol + bmi + schooling + adult_mortality) * year_c,
  random = ~ 1 + year_c | country, data = who_data, method = "REML"
)
interaction_df <- as.data.frame(summary(lme_interact)$tTable)
interaction_df$Predictor <- rownames(interaction_df); rownames(interaction_df) <- NULL
cat("\nTable 4.3.1: Interaction Effects with year_c (LME RS)\n")
print(interaction_df[grepl(":", interaction_df$Predictor), ])
write_tbl(interaction_df, "Table_4_3_1_Interactions_with_Year_c.csv")

plot_data <- interaction_df %>%
  dplyr::filter(grepl(":", Predictor)) %>%
  dplyr::transmute(Predictor, Coefficient = as.numeric(Value))
p49 <- ggplot(plot_data, aes(x = reorder(Predictor, Coefficient), y = Coefficient, fill = Coefficient > 0)) +
  geom_col() +
  coord_flip() +
  labs(title = "Figure 4.9: Temporal Interaction Effects (Predictor × year_c)",
       x = "Interaction Term", y = "Coefficient") +
  scale_fill_manual(values = c("TRUE" = "grey60", "FALSE" = "grey30")) +
  theme_minimal()
p49
save_fig(p49, "Fig_4_09_Temporal_Interactions.png")

# ===============================================================
# SECTION 4.4: DIAGNOSTICS & MULTICOLLINEARITY
# ===============================================================
vif_model <- stats::lm(life_expectancy ~ log_gdp + alcohol + bmi + schooling + adult_mortality + year_c,
                       data = who_data)
vif_vals <- car::vif(vif_model)
cat("\nTable 4.5: Variance Inflation Factors (VIF)\n"); print(vif_vals)
write_tbl(
  data.frame(Variable = names(vif_vals), VIF = as.numeric(vif_vals)),
  "Table_4_5_VIF.csv"
)

corr_vars <- who_data %>%
  dplyr::select(life_expectancy, adult_mortality, alcohol, bmi, log_gdp, schooling, year)
corr_matrix <- round(stats::cor(corr_vars), 2)
cat("\nCorrelation matrix (rounded):\n"); print(corr_matrix)
write_tbl(
  corr_matrix %>%
    as.data.frame() %>%
    tibble::rownames_to_column("Var1"),
  "Correlation_Matrix.csv"
)

melted_corr <- reshape2::melt(corr_matrix)
p411 <- ggplot(melted_corr, aes(Var1, Var2, fill = value)) +
  geom_tile() +
  geom_text(aes(label = value)) +
  scale_fill_gradient2(low = "blue", high = "red", mid = "white", midpoint = 0) +
  labs(title = "Figure 4.11: Correlation Matrix") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
p411
save_fig(p411, "Fig_4_11_Correlation_Matrix.png")

residuals_LME <- residuals(lme_rs, type = "normalized")
fitted_LME    <- fitted(lme_rs)

p412 <- ggplot(data.frame(residuals = residuals_LME), aes(x = residuals)) +
  geom_histogram(aes(y = after_stat(density)), binwidth = 0.5, color = "black") +
  geom_density() +
  labs(title = "Figure 4.12: Histogram of Residuals (LME RS)") +
  theme_minimal()
p412
save_fig(p412, "Fig_4_12_Residuals_Hist.png")

p413 <- ggpubr::ggqqplot(residuals_LME) + labs(title = "Figure 4.13: Q-Q Plot of Residuals (LME RS)")
p413
save_fig(p413, "Fig_4_13_QQ_Residuals.png")

p414 <- ggplot(data.frame(Fitted = fitted_LME, Residuals = residuals_LME), aes(Fitted, Residuals)) +
  geom_point(alpha = 0.6) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  labs(title = "Figure 4.14: Residuals vs Fitted (LME RS)", x = "Fitted", y = "Residuals") +
  theme_minimal()
p414
save_fig(p414, "Fig_4_14_Resids_vs_Fitted.png")

# ===============================================================
# APPENDIX EXPORTS
# ===============================================================
appendix_df <- who_data %>%
  dplyr::mutate(
    fitted_lme = as.numeric(fitted_LME),
    resid_lme  = as.numeric(residuals_LME)
  ) %>%
  dplyr::select(country, year, life_expectancy, fitted_lme, resid_lme)

utils::write.csv(appendix_df, file.path(DIR_TBL, "WHO_Residuals__Real_Data_.csv"), row.names = FALSE)
cat("\nSaved Appendix Table A2 to tables/WHO_Residuals__Real_Data_.csv\n")

# ===================== End of Script ==========================
