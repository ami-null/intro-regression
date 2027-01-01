# More Examples: Influence Measures (Lecture 7)
# Computes the numbers used in Examples 1 to 3
# Data: five observations from Lectures 4 to 6, hills (package MASS),
#       and trees (package datasets)
#
# Generates: influence-examples-results.txt

# Determine output directory
out_dir <- if (file.exists("influence-examples.R")) {
  "."
} else if (dir.exists("07_influence-outliers/figures")) {
  "07_influence-outliers/figures"
} else if (dir.exists("figures")) {
  "figures"
} else {
  "."
}

# ---- Helper functions --------------------------------------------------------
# Cutoffs used in the lecture, for a fitted model
cutoffs <- function(fit, alpha = 0.05) {
  n <- nobs(fit)
  p <- length(coef(fit))
  c(n = n, p = p, leverage = 2 * p / n,
    bonferroni = qt(1 - alpha / (2 * n), n - p - 1),
    cook_screen = 4 / n, dffits = 2 * sqrt(p / n))
}

# Influence measures for the chosen rows
measures <- function(fit, rows = seq_len(nobs(fit))) {
  all_rows <- data.frame(
    e_i     = resid(fit),
    h_ii    = hatvalues(fit),
    r_i     = rstandard(fit),
    t_i     = rstudent(fit),
    cooks_d = cooks.distance(fit),
    dffits  = dffits(fit)
  )
  round(all_rows[rows, ], 4)
}

# ---- Example 1: five observations --------------------------------------------
small <- data.frame(x1 = c(-1, -1, 1, 1, 0),
                    x2 = c(-1, 1, -1, 1, 0),
                    y  = c(3, 5, 8, 12, 7))
fit_small <- lm(y ~ x1 + x2, data = small)

# Coefficients without observation 1 from the leave-one-out formula, no refitting
X   <- model.matrix(fit_small)
e_1 <- resid(fit_small)[1]
h_1 <- hatvalues(fit_small)[1]
b_without1 <- coef(fit_small) - drop(solve(crossprod(X)) %*% X[1, ]) * e_1 / (1 - h_1)
stopifnot(isTRUE(all.equal(b_without1, coef(lm(y ~ x1 + x2, data = small[-1, ])))))

# ---- Example 2: Scottish hill races ------------------------------------------
# Time in minutes, distance in miles, climb in feet
hills <- MASS::hills
races <- c("Knock Hill", "Lairig Ghru", "Bens of Jura")
fit_hills <- lm(time ~ dist + climb, data = hills)

# Knock Hill left out, and its time replaced by 18.65 (Atkinson, 1988)
fit_no_knock <- lm(time ~ dist + climb, data = hills[rownames(hills) != "Knock Hill", ])
hills_changed <- hills
hills_changed["Knock Hill", "time"] <- 18.65
fit_changed <- lm(time ~ dist + climb, data = hills_changed)

# ---- Example 3: cherry trees -------------------------------------------------
# Volume in cubic feet, diameter (Girth) in inches, height in feet
fit_trees  <- lm(Volume ~ Girth + Height, data = trees)
fit_no31   <- lm(Volume ~ Girth + Height, data = trees[-31, ])
fit_trees2 <- lm(Volume ~ Girth + Height + I(Girth^2), data = trees)

# ---- Results -----------------------------------------------------------------
options(width = 130)
results <- capture.output({
  cat("--- Example 1: Influence by Hand ---\n")
  print(coef(fit_small))
  print(round(cutoffs(fit_small), 4))
  cat(sprintf("MSRes                             : %.4f\n", summary(fit_small)$sigma^2))
  print(measures(fit_small))
  cat(sprintf("r_1^2                             : %.4f\n", rstandard(fit_small)[1]^2))
  cat("Coefficients without observation 1:\n")
  print(round(b_without1, 4))

  cat("\n--- Example 2: Hill Races ---\n")
  print(signif(coef(fit_hills), 5))
  print(round(cutoffs(fit_hills), 4))
  print(cbind(hills[races, ], measures(fit_hills, races)))
  cat(sprintf("Knock Hill, predicted without it  : %.2f minutes (recorded time is %.1f times this)\n",
              predict(fit_no_knock, hills["Knock Hill", ]),
              hills["Knock Hill", "time"] / predict(fit_no_knock, hills["Knock Hill", ])))
  cat("Races with Cook's D above 1       :",
      names(which(cooks.distance(fit_hills) > 1)), "\n")
  cat("Races beyond the Bonferroni cutoff:",
      names(which(abs(rstudent(fit_hills)) > cutoffs(fit_hills)["bonferroni"])), "\n")

  cat("\nWith 18.65 minutes for Knock Hill:\n")
  print(measures(fit_changed, races))
  cat(sprintf("MSRes, recorded time              : %.2f\n", summary(fit_hills)$sigma^2))
  cat(sprintf("MSRes, 18.65 minutes              : %.2f\n", summary(fit_changed)$sigma^2))

  cat("\n--- Example 3: An Influential Tree ---\n")
  print(round(cutoffs(fit_trees), 4))
  print(cbind(trees[31, ], measures(fit_trees, 31)))
  cat(sprintf("DFBETAS of tree 31, diameter slope: %.4f\n", dfbetas(fit_trees)[31, "Girth"]))
  cat(sprintf("Diameter slope, all 31 trees      : %.4f (standard error %.4f)\n",
              coef(fit_trees)["Girth"], coef(summary(fit_trees))["Girth", 2]))
  cat(sprintf("Diameter slope, without tree 31   : %.4f\n", coef(fit_no31)["Girth"]))
  cat("Tree 31 after the square of the diameter is added:\n")
  print(measures(fit_trees2, 31))
})
cat(results, sep = "\n")
writeLines(trimws(results, which = "right"), file.path(out_dir, "influence-examples-results.txt"))
