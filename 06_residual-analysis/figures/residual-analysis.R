if (!requireNamespace("lmtest", quietly = TRUE)) install.packages("lmtest")
library(lmtest)

# Run with Rscript from the repository, lecture or figures directory.
dirs <- c("06_residual-analysis/figures", "figures", ".")
out <- dirs[file.exists(file.path(dirs, "residual-analysis.R"))][1]
stopifnot(!is.na(out))

save_pdf <- function(name, expr, width = 4.5, height = 3.6) {
    pdf(file.path(out, paste0(name, ".pdf")), width = width, height = height, pointsize = 11)
    on.exit(dev.off())
    par(mar = c(4, 4, 1.5, 1))
    force(expr)
    invisible(NULL)
}


# ---------------------------------------------------------------------------
# 1. Delivery time data and fitted model
# ---------------------------------------------------------------------------
delivery <- data.frame(
    y  = c(16.68, 11.50, 12.03, 14.88, 13.75, 18.11, 8.00, 17.83, 79.24, 21.50,
           40.33, 21.00, 13.50, 19.75, 24.00, 29.00, 15.35, 19.00, 9.50, 35.10,
           17.90, 52.32, 18.75, 19.83, 10.75),
    x1 = c(7, 3, 3, 4, 6, 7, 2, 7, 30, 5, 16, 10, 4, 6, 9, 10, 6, 7, 3, 17, 10, 26, 9, 8, 4),
    x2 = c(560, 220, 340, 80, 150, 330, 110, 210, 1460, 605, 688, 215, 255, 462, 448, 776,
           200, 132, 36, 770, 140, 810, 450, 635, 150)
)

fit <- lm(y ~ x1 + x2, data = delivery)
summary(fit)          # coefficients 2.341, 1.616, 0.0144; sigma-hat = 3.259

n <- nrow(delivery)
p <- length(coef(fit))


# ---------------------------------------------------------------------------
# 2. The five types of residuals, computed from the definitions
# ---------------------------------------------------------------------------
e   <- unname(resid(fit))                       # raw
h   <- unname(hatvalues(fit))                   # leverage h_ii
mse <- sum(e^2) / (n - p)                       # 10.624
d   <- e / sqrt(mse)                            # standardized
r   <- e / sqrt(mse * (1 - h))                  # studentized (R: rstandard)
pe  <- e / (1 - h)                              # PRESS residuals
s2i <- ((n - p) * mse - e^2 / (1 - h)) / (n - p - 1)   # S^2_(i)
ti  <- e / sqrt(s2i * (1 - h))                  # R-student (R: rstudent)

press <- sum(pe^2)                              # 459.04
press

# PRESS for the model with cases only, for comparison: 733.55
fit_cases <- lm(y ~ x1, data = delivery)
press_cases <- sum((resid(fit_cases) / (1 - hatvalues(fit_cases)))^2)
press_cases

# Agreement with the built-in functions
# (note the naming: R's rstandard() is the studentized residual r_i,
#  R's rstudent() is the R-student residual t_i)
stopifnot(isTRUE(all.equal(r,  unname(rstandard(fit)))))
stopifnot(isTRUE(all.equal(ti, unname(rstudent(fit)))))

resid_table <- data.frame(
    i = seq_len(n), y = delivery$y, yhat = unname(fitted(fit)),
    h = h, e = e, d = d, r = r, PRESS = pe, Rstudent = ti
)
print(round(resid_table, 4), row.names = FALSE)

# Rows shown in the slides: i = 1, 9, 10, 15, 20, 22
round(resid_table[c(1, 9, 10, 15, 20, 22), c("i", "h", "e", "d", "r", "PRESS", "Rstudent")], 3)

# Observation 9: effect of leaving it out of the variance estimate
c(MSE = mse, S2_9 = s2i[9], sqrt_1_minus_h9 = sqrt(1 - h[9]))    # 10.624, 5.905, 0.708


# ---------------------------------------------------------------------------
# 3. Formal tests
# ---------------------------------------------------------------------------
# Normality: Shapiro-Wilk on the studentized residuals (W = 0.923, p = 0.060)
shapiro.test(rstandard(fit))

# Constant variance
# Breusch-Pagan, studentized (Koenker) form, the default of bptest(): LM = 11.99, df = 2, p = 0.0025
bptest(fit)

# White: auxiliary regression on regressors, squares and cross-product: LM = 14.96, df = 5, p = 0.0105
bptest(fit, ~ x1 + x2 + I(x1^2) + I(x2^2) + x1:x2, data = delivery)

# Sensitivity to observation 9 (diagnostic only)
fit_no9 <- lm(y ~ x1 + x2, data = delivery[-9, ])
bptest(fit_no9)                       # LM = 3.22, p = 0.20
shapiro.test(rstandard(fit_no9))      # W = 0.970, p = 0.68

# Without observations 9 and 22 the Breusch-Pagan test rejects again: LM = 6.38, p = 0.041
fit_no9_22 <- lm(y ~ x1 + x2, data = delivery[-c(9, 22), ])
bptest(fit_no9_22)

# Sign pattern in the plot against fitted values:
# 10 of 14 residuals are positive for fitted values below 20, and 8 of 10 are negative
# for fitted values from 20 to 60. Observation 9 is the only one above 60.
table(cut(fitted(fit), c(0, 20, 60, 80)), ifelse(resid(fit) > 0, "positive", "negative"))

# Squared and interaction terms: SS_Res with all observations and without observation 9
# all 25: 233.7 -> 119.9; without observation 9: 124.0 -> 119.0
quadratic <- y ~ x1 + x2 + I(x1^2) + I(x2^2) + x1:x2
c(linear = deviance(fit), quadratic = deviance(lm(quadratic, data = delivery)))
c(linear = deviance(fit_no9), quadratic = deviance(lm(quadratic, data = delivery[-9, ])))


# ---------------------------------------------------------------------------
# 3b. Leverage: geometric intuition (synthetic simple-regression data)
# ---------------------------------------------------------------------------
set.seed(3)
n_lev <- 18
x_lev <- runif(n_lev, 2, 8)
y_lev <- 1 + 1.2 * x_lev + rnorm(n_lev, sd = 0.6)
x_far <- 16
y_far <- 1 + 1.2 * x_far + 0.3    # close to the trend line despite being far in x

x_all <- c(x_lev, x_far)
y_all <- c(y_lev, y_far)
fit_lev <- lm(y_all ~ x_all)
h_far <- hatvalues(fit_lev)[length(y_all)]     # 0.787
cutoff_lev <- 2 * 2 / (n_lev + 1)              # 0.211
c(h_far = h_far, cutoff = cutoff_lev)

save_pdf("leverage-geometry", {
    plot(x_lev, y_lev, pch = 19, xlim = range(x_all) + c(-0.5, 0.5), ylim = range(y_all) + c(-1, 1),
         xlab = "x", ylab = "y")
    points(x_far, y_far, pch = 19, col = "red")
    abline(fit_lev, lty = 2)
    abline(v = mean(x_all), lty = 3, col = "blue")    # mean of all points, including the far one
    text(mean(x_all), max(y_all) + 0.7, expression(bar(x)), col = "blue", pos = 4)
    legend("bottomright", legend = c("typical points", "high-leverage point"),
           col = c("black", "red"), pch = 19, bty = "n", cex = 0.8)
})


# ---------------------------------------------------------------------------
# 4. Delivery time figures (studentized residuals)
# ---------------------------------------------------------------------------
rs <- rstandard(fit)
label_obs <- function(x, y, obs = c(9, 22), pos = 2) text(x[obs], y[obs], labels = obs, pos = pos, cex = 0.8)

save_pdf("qq-delivery", {
    q <- qqnorm(rs, main = "", xlab = "Theoretical quantiles", ylab = "Studentized residual", pch = 19)
    qqline(rs)
    label_obs(q$x, q$y, pos = c(2, 1))
})

save_pdf("rvf-delivery", {
    plot(fitted(fit), rs, pch = 19, xlab = expression(hat(y)), ylab = "Studentized residual")
    abline(h = 0, lty = 2)
    label_obs(fitted(fit), rs)
})

save_pdf("rvx1-delivery", {
    plot(delivery$x1, rs, pch = 19, xlab = expression(x[1]~"(cases)"), ylab = "Studentized residual")
    abline(h = 0, lty = 2)
    label_obs(delivery$x1, rs)
})

save_pdf("rvx2-delivery", {
    plot(delivery$x2, rs, pch = 19, xlab = expression(x[2]~"(distance, ft)"), ylab = "Studentized residual")
    abline(h = 0, lty = 2)
    label_obs(delivery$x2, rs)
})


# ---------------------------------------------------------------------------
# 5. Simulated patterns
# ---------------------------------------------------------------------------
# Heavy-tailed sample with its own seed, chosen so that both tails are visible
set.seed(18)
heavy <- rt(100, df = 3)

set.seed(2025)
m <- 80

# Normal probability plot patterns
qq_panel <- function(x, main) {
    qqnorm(x, main = main, xlab = "Theoretical quantiles", ylab = "Sample quantiles", pch = 19, cex = 0.6)
    qqline(x)
}
save_pdf("qq-patterns", {
    par(mfrow = c(2, 2), mar = c(4, 4, 2, 1))
    qq_panel(rnorm(100), "Normal")
    invisible(rt(100, df = 3))    # unused draw, keeps the samples below unchanged
    qq_panel(heavy, "Heavy-tailed")
    qq_panel(runif(100, -1, 1), "Light-tailed")
    qq_panel(rexp(100) - 1, "Right-skewed")
}, width = 6, height = 5)

# Residuals vs fitted values patterns
res_plot <- function(fv, res) {
    plot(fv, res, pch = 19, cex = 0.7, xlab = "Fitted value", ylab = "Residual")
    abline(h = 0, lty = 2)
}

invisible({ runif(m); rnorm(2 * m); runif(m); rnorm(m) })    # unused draws, keep the plots below unchanged

x_nl  <- runif(m, 0, 10)
y_nl  <- 2 + 5 * x_nl - 0.3 * x_nl^2 + rnorm(m, sd = 0.7)
fit_nl <- lm(y_nl ~ x_nl)
save_pdf("pat-nonlinear", res_plot(fitted(fit_nl), resid(fit_nl)))

# a second curvature example, bowing the opposite way, for the mean-function exercise
x_nl2  <- runif(m, 0, 10)
y_nl2  <- 2 + 0.5 * x_nl2 + 0.35 * x_nl2^2 + rnorm(m, sd = 1.0)
fit_nl2 <- lm(y_nl2 ~ x_nl2)
save_pdf("pat-nonlinear2", res_plot(fitted(fit_nl2), resid(fit_nl2)))

# Residuals in time order: positive and negative autocorrelation
ar1 <- function(phi, len = 40) {
    a <- rnorm(len)
    z <- numeric(len)
    z[1] <- a[1]
    for (tt in 2:len) z[tt] <- phi * z[tt - 1] + a[tt]
    z
}
time_plot <- function(z) {
    plot(seq_along(z), z, type = "b", pch = 19, cex = 0.6, xlab = "Time order", ylab = "Residual")
    abline(h = 0, lty = 2)
}
save_pdf("time-positive", time_plot(ar1(0.9)))
save_pdf("time-negative", time_plot(ar1(-0.9)))


# ---------------------------------------------------------------------------
# 5b. New plots for the question slides, with their own seed
# ---------------------------------------------------------------------------
set.seed(61)
m_q <- 120
ols_plot <- function(x, y) {
    model <- lm(y ~ x)
    res_plot(fitted(model), resid(model))
}
funnel_q <- function(lo, hi, sd_fun) {
    x <- runif(m_q, lo, hi)
    ols_plot(x, x + rnorm(m_q, sd = sd_fun(x)))
}
bow_q <- function(size) {                                # observed proportions out of `size` trials
    x <- rbeta(200, 0.7, 0.7)                            # more points near 0 and 1
    ols_plot(x, rbinom(200, size, x) / size)
}
curve_q <- function(b1, b2, sd) {
    x <- runif(m_q, 0, 10)
    ols_plot(x, 20 + b1 * x + b2 * x^2 + rnorm(m_q, sd = sd))
}

# Which plots show nonconstant variance?
save_pdf("q-variance-1", funnel_q(10, 50, function(x) 0.12 * (55 - x)))     # spread falls
save_pdf("q-variance-2", funnel_q(10, 50, function(x) 2))                   # satisfactory
save_pdf("q-variance-3", bow_q(60))                                         # double bow

# What do these two patterns suggest?
save_pdf("q-mean-1", curve_q(-1, 0.4, 1.8))                                 # x^2 term with a positive coefficient
save_pdf("q-mean-2", curve_q(9, -0.5, 2.2))                                 # x^2 term with a negative coefficient

# Which assumption is violated in each plot?
save_pdf("q-review-1", bow_q(25))                                           # double bow
save_pdf("q-review-2", curve_q(12, -0.6, 3))                                # curvature
save_pdf("q-review-3", funnel_q(100, 300, function(x) 15))                  # satisfactory
save_pdf("q-review-4", funnel_q(100, 300, function(x) 0.15 * (x - 80)))     # spread grows

# The patterns as they are first shown: satisfactory, funnel, double bow
set.seed(21)
save_pdf("pat-ok",     funnel_q(5, 30, function(x) 1))
save_pdf("pat-funnel", funnel_q(5, 30, function(x) 0.15 * (x - 3)))
save_pdf("pat-bow",    bow_q(40))


# ---------------------------------------------------------------------------
# 6. Soft drink sales data: Durbin-Watson test
# ---------------------------------------------------------------------------
softdrink <- data.frame(
    year = 1:20,
    y = c(3083, 3149, 3218, 3239, 3295, 3374, 3475, 3569, 3597, 3725,
          3794, 3959, 4043, 4194, 4318, 4493, 4683, 4850, 5005, 5236),
    x = c(75, 78, 80, 82, 84, 88, 93, 97, 99, 104,
          109, 115, 120, 127, 135, 144, 153, 161, 170, 182)
)

fit_sd <- lm(y ~ x, data = softdrink)
coef(fit_sd)                                   # 1608.5, 20.091

e_sd <- unname(resid(fit_sd))
d_stat <- sum(diff(e_sd)^2) / sum(e_sd^2)      # 1.08
r1 <- sum(e_sd[-1] * e_sd[-length(e_sd)]) / sum(e_sd^2)
# The approximation 2(1 - phi_hat) leaves out the first and last residuals: 1.33 against DW = 1.08
c(DW = d_stat, two_times_1_minus_phi_hat = 2 * (1 - r1),
  end_terms = (e_sd[1]^2 + e_sd[length(e_sd)]^2) / sum(e_sd^2))

# H1: positive autocorrelation (default alternative = "greater")
dwtest(fit_sd)
# Tabulated bounds (alpha = 0.05, n = 20, k = 1): d_L = 1.20, d_U = 1.41  ->  d < d_L: reject H0

save_pdf("softdrink-time", {
    plot(softdrink$year, e_sd, type = "b", pch = 19, cex = 0.7, xlab = "Year", ylab = "Residual")
    abline(h = 0, lty = 2)
})


# ---------------------------------------------------------------------------
# 6b. More Examples
# ---------------------------------------------------------------------------
all_resid <- function(model) {
    e <- resid(model); h <- hatvalues(model)
    data.frame(yhat = fitted(model), h = h, e = e, d = e / sigma(model), r = rstandard(model),
               PRESS = e / (1 - h), S2 = influence(model)$sigma^2, Rstudent = rstudent(model))
}
press_of <- function(model) sum((resid(model) / (1 - hatvalues(model)))^2)
rs_plot <- function(model) {
    plot(fitted(model), rstandard(model), pch = 19, xlab = expression(hat(y)), ylab = "Studentized residual")
    abline(h = 0, lty = 2)
}

# Example 1: five observations from Lectures 4 and 5
small <- data.frame(x1 = c(-1, -1, 1, 1, 0), x2 = c(-1, 1, -1, 1, 0), y = c(3, 5, 8, 12, 7))
fit_small <- lm(y ~ x1 + x2, data = small)

# Example 2: cherry trees, without and with the square of the diameter
fit_trees  <- lm(Volume ~ Girth + Height, data = trees)
fit_trees2 <- lm(Volume ~ Girth + Height + I(Girth^2), data = trees)
save_pdf("ex-trees-1", rs_plot(fit_trees))
save_pdf("ex-trees-2", rs_plot(fit_trees2))

# Example 3: stopping distances of cars
fit_cars <- lm(dist ~ speed, data = cars)
aux_cars <- summary(lm(resid(fit_cars)^2 ~ speed, data = cars))$r.squared
save_pdf("ex-cars", rs_plot(fit_cars))

# Example 4: annual level of Lake Huron, 1875 to 1972
huron <- data.frame(level = as.numeric(LakeHuron), year = as.numeric(time(LakeHuron)))
fit_huron <- lm(level ~ year, data = huron)
e_huron <- unname(resid(fit_huron))
save_pdf("ex-huron", {
    plot(huron$year, e_huron, type = "b", pch = 19, cex = 0.6, xlab = "Year", ylab = "Residual (ft)")
    abline(h = 0, lty = 2)
})


# ---------------------------------------------------------------------------
# 7. Save the numbers used in the lecture
# ---------------------------------------------------------------------------
white <- ~ x1 + x2 + I(x1^2) + I(x2^2) + x1:x2
bp_row <- function(test) c(LM = unname(test$statistic), df = unname(test$parameter), p = unname(test$p.value))
sw_row <- function(model) { s <- shapiro.test(rstandard(model)); c(W = unname(s$statistic), p = s$p.value) }

old <- options(digits = 7, width = 100)
results <- capture.output({
    cat("DELIVERY TIME DATA   |   time in minutes, distance in feet\n")
    print(coef(fit))
    print(c(n = n, p = p, SSRes = sum(e^2), MSRes = mse, sigma_hat = sqrt(mse), PRESS = press))

    cat("\nPRESS with cases only, and with cases and distance\n")
    print(c(cases = press_cases, cases_distance = press))

    cat("\nLeverage cutoff 2p/n and the observations above it\n")
    print(c(cutoff = 2 * p / n, setNames(h, paste0("h", seq_len(n)))[h > 2 * p / n]))

    cat("\nResiduals: raw e, standardized d, studentized r, PRESS, R-student\n")
    print(cbind(i = seq_len(n), format(round(resid_table[-1], 4), nsmall = 4)), row.names = FALSE)

    cat("\nObservation 9\n")
    print(c(MSRes = mse, S2_9 = s2i[9], sqrt_1_minus_h9 = sqrt(1 - h[9])))

    cat("\nShapiro-Wilk test on the studentized residuals\n")
    print(rbind("all 25" = sw_row(fit), "without 9" = sw_row(fit_no9)))

    cat("\nTests for nonconstant variance\n")
    print(rbind("Breusch-Pagan, all 25" = bp_row(bptest(fit)),
                "White, all 25" = bp_row(bptest(fit, white, data = delivery)),
                "Breusch-Pagan, without 9" = bp_row(bptest(fit_no9)),
                "Breusch-Pagan, without 9 and 22" = bp_row(bptest(fit_no9_22))))

    cat("\nSigns of the residuals by fitted value\n")
    print(table(fitted = cut(fitted(fit), c(0, 20, 60, 80)),
                sign = ifelse(resid(fit) > 0, "positive", "negative")))

    cat("\nMean square of the studentized residuals by fitted value\n")
    print(tapply(r^2, cut(fitted(fit), c(0, 20, 60, 80)), mean))

    cat("\nSS_Res of the fitted model, and with squared and interaction terms added\n")
    print(rbind("all 25" = c(linear = deviance(fit), quadratic = deviance(lm(quadratic, data = delivery))),
                "without 9" = c(deviance(fit_no9), deviance(lm(quadratic, data = delivery[-9, ])))))

    cat("\n\nLEVERAGE PLOT (simulated data)\n")
    print(c(mean_x = mean(x_all), h_far = unname(h_far), cutoff = cutoff_lev))

    cat("\n\nSOFT DRINK SALES DATA   |   sales in units, advertising in thousands of dollars\n")
    print(coef(fit_sd))
    print(c(n = nrow(softdrink), DW = d_stat, phi_hat = r1, approx_2_1_minus_phi_hat = 2 * (1 - r1),
            p = unname(dwtest(fit_sd)$p.value)))
    cat("Tabulated bounds (alpha = 0.05, n = 20, k = 1): d_L = 1.20, d_U = 1.41\n")
    cat("\nResiduals in time order\n")
    print(round(e_sd, 4))

    cat("\n\nEXAMPLE 1: FIVE OBSERVATIONS\n")
    print(round(all_resid(fit_small), 4))
    print(c(PRESS = press_of(fit_small), SSRes = deviance(fit_small), tcrit_1df = qt(0.975, 1)))

    cat("\n\nEXAMPLE 2: CHERRY TREES   |   volume on diameter and height, then with diameter squared\n")
    print(rbind("without square" = c(PRESS = press_of(fit_trees), SSRes = deviance(fit_trees), bp_row(bptest(fit_trees))),
                "with square" = c(press_of(fit_trees2), deviance(fit_trees2), bp_row(bptest(fit_trees2)))))
    print(c(chisq_3df = qchisq(0.95, 3)))
    print(table(fitted = cut(fitted(fit_trees), c(0, 10, 23, 45, 70)),
                sign = ifelse(resid(fit_trees) > 0, "positive", "negative")))

    cat("\n\nEXAMPLE 3: STOPPING DISTANCES\n")
    print(coef(fit_cars))
    print(c(n = nrow(cars), R2_aux = aux_cars, bp_row(bptest(fit_cars)), chisq_1df = qchisq(0.95, 1)))
    print(sw_row(fit_cars))
    print(round(tail(sort(rstudent(fit_cars)), 3), 2))

    cat("\n\nEXAMPLE 4: LAKE HURON\n")
    print(coef(summary(fit_huron)))
    print(c(n = nrow(huron), sum_diff2 = sum(diff(e_huron)^2), sum_e2 = sum(e_huron^2),
            sum_lag = sum(e_huron[-1] * e_huron[-nrow(huron)])))
    print(c(DW = unname(dwtest(fit_huron)$statistic), phi_hat = sum(e_huron[-1] * e_huron[-nrow(huron)]) / sum(e_huron^2)))
})
options(old)
writeLines(trimws(results, which = "right"), file.path(out, "numeric-results.txt"))
