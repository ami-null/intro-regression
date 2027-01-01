# Delivery Time Data: How Many DFBETAS Cross 2/sqrt(n) by Chance? (Lecture 7)
# Used on the slide "Question: Observations 1 and 24"
# Data: delivery.csv (n = 25, p = 3); only the regressor values are used
#
# Simulates responses with normal errors from a model that is correct for every
# route, keeps the 25 routes fixed, and counts how many of the 75 DFBETAS values
# exceed 2/sqrt(25) = 0.4 in absolute value. The true coefficients and sigma do
# not affect DFBETAS, so they are set to 0 and 1.
#
# Generates: dfbetas-simulation-results.txt

# Determine input/output directory
csv_path <- if (file.exists("delivery.csv")) {
  "delivery.csv"
} else if (file.exists("07_influence-outliers/figures/delivery.csv")) {
  "07_influence-outliers/figures/delivery.csv"
} else if (file.exists("figures/delivery.csv")) {
  "figures/delivery.csv"
} else {
  "delivery.csv"
}

delivery <- read.csv(csv_path)
n <- nrow(delivery)      # 25
dfb_cut <- 2 / sqrt(n)   # 0.40
n_sim <- 5000

set.seed(1)
crossings <- replicate(n_sim, {
  delivery$y <- rnorm(n)
  sum(abs(dfbetas(lm(y ~ cases + distance, data = delivery))) > dfb_cut)
})

results <- capture.output({
  cat("--- \"Question: Observations 1 and 24\": DFBETAS Beyond 2/sqrt(n) by Chance ---\n")
  cat(sprintf("Simulated data sets               : %d\n", n_sim))
  cat(sprintf("DFBETAS values per data set       : %d\n", 3 * n))
  cat(sprintf("Mean number beyond the cutoff     : %.2f\n", mean(crossings)))
  cat(sprintf("5%% and 95%% points of the number   : %.0f and %.0f\n",
              quantile(crossings, 0.05), quantile(crossings, 0.95)))
})
cat(results, sep = "\n")
writeLines(results, file.path(dirname(csv_path), "dfbetas-simulation-results.txt"))
