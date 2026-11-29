manuf <- read.csv("D:\\Projects\\Oxford Thesis\\manufacturing-1.csv")
# Calculate excess return and store in new column y
manuf$y <- manuf$Manuf - manuf$RF
# Combine Year and Month into a "YYYY-MM" string for time-series plotting
manuf$Date <- sprintf("%04d-%02d", manuf$Year, manuf$Month)

# Data check
# Check the structure and variable types
str(manuf)

# Count the total number of missing values
sum(is.na(manuf))

# Check the frequency of recession and non-recession months
table(manuf$Recession)

# ------------------------------------------------------------------------------
# Part (a): Exploratory Data Analysis
# ------------------------------------------------------------------------------
vars <- c("y", "MktRF", "SMB", "HML", "RMW", "CMA", "Mom", "Manuf", "RF")

# Unbiased sample skewness (G1) and excess kurtosis (G2)
sample_skew <- function(x) {
  n <- length(x)
  z <- (x - mean(x)) / sd(x)
  (n / ((n - 1) * (n - 2))) * sum(z^3)
}

sample_excess_kurt <- function(x) {
  n <- length(x)
  z <- (x - mean(x)) / sd(x)
  (n * (n + 1)) / ((n - 1) * (n - 2) * (n - 3)) * sum(z^4) -
    (3 * (n - 1)^2) / ((n - 2) * (n - 3))
}

# Table 1: Summary statistics
summary_table <- data.frame(
  Mean           = sapply(manuf[vars], mean),
  SD             = sapply(manuf[vars], sd),
  Min            = sapply(manuf[vars], min),
  Q1             = sapply(manuf[vars], quantile, probs = 0.25),
  Median         = sapply(manuf[vars], median),
  Q3             = sapply(manuf[vars], quantile, probs = 0.75),
  Max            = sapply(manuf[vars], max),
  IQR            = sapply(manuf[vars], IQR),
  Skewness       = sapply(manuf[vars], sample_skew),
  ExcessKurtosis = sapply(manuf[vars], sample_excess_kurt)
)
round(summary_table, 3)

# Table 2: Pairwise correlation matrix
round(cor(manuf[c("y", "MktRF", "SMB", "HML", "RMW", "CMA", "Mom")]), 3)

# Table 3: Summary of y by Recession status
rec_summary <- do.call(
  data.frame,
  aggregate(y ~ Recession, data = manuf, FUN = function(x)
    c(n = length(x), Share = 100 * length(x) / nrow(manuf),
      Mean = mean(x), SD = sd(x), Median = median(x),
      Min = min(x), Max = max(x)))
)
round(rec_summary, 3)

# Key monthly means referenced in the text (Jan, min, max) without printing full 12-row table
month_means <- tapply(manuf$y, manuf$Month, mean)
round(c(Jan = month_means["1"],
        Min_Month = month_means[which.min(month_means)],
        Max_Month = month_means[which.max(month_means)]), 3)

# Figure 1: Univariate histograms with normal density overlays
par(mfrow = c(2, 4), mar = c(4, 4, 2.5, 1))
uni_vars <- c("y", "MktRF", "SMB", "HML", "RMW", "CMA", "Mom")
for (v in uni_vars) {
  x <- manuf[[v]]
  hist(x, breaks = 25, freq = FALSE, col = "steelblue", border = "white",
       main = paste("Distribution of", v), xlab = paste0(v, " (%)"))
  curve(dnorm(x, mean = mean(manuf[[v]]), sd = sd(manuf[[v]])),
        add = TRUE, col = "red", lwd = 1.5, lty = 2)
  abline(v = mean(x), col = "black", lty = 3)
}

# Figure 2: Bivariate plots 
par(mfrow = c(2, 4), mar = c(4, 4, 2.5, 1))
factors <- c("MktRF", "SMB", "HML", "RMW", "CMA", "Mom")
for (v in factors) {
  r_val <- cor(manuf[[v]], manuf$y)
  plot(manuf[[v]], manuf$y, pch = 16, cex = 0.6, col = rgb(0.27, 0.45, 0.70, 0.5),
       main = sprintf("y vs %s (r = %.2f)", v, r_val),
       xlab = paste0(v, " (%)"), ylab = "y (%)")
  abline(lm(manuf$y ~ manuf[[v]]), col = "firebrick", lwd = 2)
}
boxplot(y ~ Month, data = manuf, col = "lightblue",
        main = "y by Month", xlab = "Month", ylab = "y (%)")
abline(h = 0, lty = 2, col = "gray40")

boxplot(y ~ Recession, data = manuf, col = "lightsalmon",
        main = "y by Recession", xlab = "Recession (0 = No, 1 = Yes)", ylab = "y (%)")
abline(h = 0, lty = 2, col = "gray40")
# ------------------------------------------------------------------------------
# Part (b): CAPM and Multi-Factor Model Selection
# ------------------------------------------------------------------------------
# 1. Baseline CAPM
capm <- lm(y ~ MktRF, data = manuf)
summary(capm)
confint(capm, level = 0.95)

# Explicit test for H0: beta = 1
beta_hat <- coef(capm)["MktRF"]
beta_se  <- summary(capm)$coefficients["MktRF", "Std. Error"]
t_beta1  <- (beta_hat - 1) / beta_se
p_beta1  <- 2 * pt(abs(t_beta1), df = df.residual(capm), lower.tail = FALSE)
cat(sprintf("Test H0: beta = 1 -> t = %.4f, df = %d, p = %.4f\n",
            t_beta1, df.residual(capm), p_beta1))

# 2. Full 6-factor model and nested partial F-test vs CAPM
mod_full <- lm(y ~ MktRF + SMB + HML + RMW + CMA + Mom, data = manuf)
summary(mod_full)
anova(capm, mod_full)

# 3. Bidirectional stepwise selection by AIC (k = 2) and BIC (k = log(n))
# Note: R's step() always labels the criterion column "AIC" even when k = log(n) (BIC)
step_aic <- step(mod_full, direction = "both", trace = FALSE)
step_bic <- step(mod_full, direction = "both", k = log(nrow(manuf)), trace = FALSE)

# Construct Table 3 with explicit AIC and BIC columns
d_aic <- drop1(mod_full, k = 2)
d_bic <- drop1(mod_full, k = log(nrow(manuf)))

table3 <- data.frame(
  Df        = d_aic$Df,
  Sum_of_Sq = round(d_aic$`Sum of Sq`, 1),
  RSS       = round(d_aic$RSS, 1),
  AIC       = round(d_aic$AIC, 2),
  BIC       = round(d_bic$AIC, 2),
  row.names = rownames(d_aic)
)
table3[order(table3$AIC), ]
# ------------------------------------------------------------------------------
# Part (c): Calendar Effects
# ------------------------------------------------------------------------------
manuf$Jan <- as.integer(manuf$Month == 1)

mod_month_cont <- update(mod_full, . ~ . + Month)
mod_jan        <- update(mod_full, . ~ . + Jan)
mod_month_cat  <- update(mod_full, . ~ . + factor(Month))

# Nested partial F-tests against the 6-factor model from Part (b)
f_cont <- anova(mod_full, mod_month_cont)
f_jan  <- anova(mod_full, mod_jan)
f_cat  <- anova(mod_full, mod_month_cat)

# Summary comparison table (Table 5)
table5 <- data.frame(
  Model    = c("No calendar (Base)", "Continuous Month",
               "January indicator", "Categorical Month (12 levels)"),
  Extra_df = c(0, f_cont$Df[2], f_jan$Df[2], f_cat$Df[2]),
  Res_df   = c(df.residual(mod_full), df.residual(mod_month_cont),
               df.residual(mod_jan),  df.residual(mod_month_cat)),
  RSS      = round(c(deviance(mod_full), deviance(mod_month_cont),
                     deviance(mod_jan),  deviance(mod_month_cat)), 2),
  Adj_R2   = round(c(summary(mod_full)$adj.r.squared,
                     summary(mod_month_cont)$adj.r.squared,
                     summary(mod_jan)$adj.r.squared,
                     summary(mod_month_cat)$adj.r.squared), 4),
  F_stat   = round(c(NA, f_cont$F[2], f_jan$F[2], f_cat$F[2]), 3),
  p_value  = round(c(NA, f_cont$`Pr(>F)`[2], f_jan$`Pr(>F)`[2], f_cat$`Pr(>F)`[2]), 4),
  AIC      = round(c(AIC(mod_full), AIC(mod_month_cont),
                     AIC(mod_jan),  AIC(mod_month_cat)), 2),
  BIC      = round(c(BIC(mod_full), BIC(mod_month_cont),
                     BIC(mod_jan),  BIC(mod_month_cat)), 2)
)
table5

# Individual t-tests for the 1-df calendar terms
round(summary(mod_month_cont)$coefficients["Month", ], 4)
round(summary(mod_jan)$coefficients["Jan", ], 4)
# Part (d): Recession Effects
# ------------------------------------------------------------------------------
capm_rec <- lm(y ~ MktRF * Recession, data = manuf)
summary(capm_rec)
confint(capm_rec)
anova(capm, capm_rec)

full_rec <- lm(y ~ MktRF * Recession + SMB + HML + RMW + CMA + Mom, data = manuf)
summary(full_rec)
confint(full_rec)
anova(mod_full, full_rec)

# Inspect recession episodes
subset(manuf, Recession == 1, select = c(Year, Month, y, MktRF))
# ------------------------------------------------------------------------------
# Part (e): Model Diagnostics (Final 6-Factor Model)
# ------------------------------------------------------------------------------
install.packages(c("car", "lmtest"))
library(car)
library(lmtest)  # bptest(), dwtest()
par(mfrow = c(2, 2))
plot(mod_full)  # Standard R diagnostic suite

# Formal diagnostic tests
shapiro.test(residuals(mod_full))
bptest(mod_full)
dwtest(mod_full)
vif(mod_full)

# Externally studentised residuals, leverage, and Cook's distance
r_stud <- rstudent(mod_full)
h_val  <- hatvalues(mod_full)
cook_d <- cooks.distance(mod_full)

diag_df <- data.frame(
  Date = manuf$Date, y = manuf$y, Fitted = fitted(mod_full),
  Resid = residuals(mod_full), RStudent = r_stud,
  Leverage = h_val, CooksD = cook_d, Recession = manuf$Recession
)

# Top 10 by |rstudent| and by Cook's distance
head(diag_df[order(-abs(diag_df$RStudent)), ], 10)
head(diag_df[order(-diag_df$CooksD), ], 10)

# Sensitivity check: refit without highest Cook's D month (1999-12)
mod_no_top1 <- lm(y ~ MktRF + SMB + HML + RMW + CMA + Mom,
                  data = manuf[-which.max(cook_d), ])
cbind(Full = coef(mod_full), Without_1999_12 = coef(mod_no_top1),
      Diff = coef(mod_no_top1) - coef(mod_full))
# ------------------------------------------------------------------------------
# Part (f): Final Model Estimates, 95% CIs, and Beta = 1 Test
# ------------------------------------------------------------------------------
final_summary <- cbind(
  summary(mod_full)$coefficients,
  confint(mod_full, level = 0.95)
)
round(final_summary, 4)

# Test H0: beta_MktRF = 1 in the final 6-factor model
b_final  <- coef(mod_full)["MktRF"]
se_final <- summary(mod_full)$coefficients["MktRF", "Std. Error"]
t_final  <- (b_final - 1) / se_final
p_final  <- 2 * pt(abs(t_final), df = df.residual(mod_full), lower.tail = FALSE)
cat(sprintf("Final model H0: beta_MktRF = 1 -> t = %.4f, df = %d, p = %.4f\n",
            t_final, df.residual(mod_full), p_final))