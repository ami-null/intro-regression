# Generate the utility-demand example from the course's utility data.
# Run Rscript path/to/utility-wls.R from any directory.
library(ggplot2)

script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
out <- dirname(normalizePath(script))
customers <- read.csv(file.path(out, "../../07_transformation-of-variables/figures/electric-utility.csv"))
ols <- lm(y ~ x, customers)
customers$error <- residuals(ols)
stopifnot(all(customers$x > 0), all(abs(customers$error) > 0))
spread <- lm(log(abs(error)) ~ log(x), customers)
exponent <- -2 * unname(coef(spread)[2])
weight_at <- function(x) (x / max(customers$x))^exponent
customers$weight <- weight_at(customers$x)
wls <- lm(y ~ x, customers, weights = weight)

theme_set(theme_minimal(base_size = 12) +
          theme(
              panel.background = element_rect(fill = "transparent", colour = NA),
              plot.background = element_rect(fill = "transparent", colour = NA),
              legend.background = element_rect(fill = "transparent", colour = NA),
              legend.box.background = element_rect(fill = "transparent", colour = NA),
              panel.grid.minor = element_blank(),
              legend.position = "bottom"
          ))
teal <- "#1b9e77"
blue <- "#386cb0"
orange <- "#d95f02"
save_plot <- function(name, plot, width = 6, height = 3.6) {
    ggsave(file.path(out, name), plot, width = width, height = height, bg = "transparent")
}

residual_plot <- ggplot(customers, aes(x, error)) +
    geom_hline(yintercept = 0, colour = blue, linetype = "dashed") +
    geom_point(colour = teal) + labs(x = "Usage (kWh)", y = "OLS residual (kW)")
save_plot("utility-ols-residuals.pdf", residual_plot)

# Symmetric stacks give each schematic an exact, visible local mean.
stacks <- expand.grid(x = 1:9, offset = c(-1, -.45, 0, .45, 1))
fan <- transform(stacks, residual = offset * (.15 + .19 * x),
                 panel = "A. Increasing spread")
bend <- transform(stacks, residual = (mean((1:9 - 5)^2) - (x - 5)^2) / 7 + .4 * offset,
                  panel = "B. Curved center")
patterns <- rbind(fan, bend)
centers <- aggregate(residual ~ x + panel, patterns, mean)
pattern_plot <- ggplot(patterns, aes(x, residual)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey55") +
    geom_line(data = centers, colour = blue, linewidth = .9) +
    geom_point(colour = teal) + facet_wrap(~panel) +
    labs(x = "Predictor value", y = "Observed minus fitted",
         caption = "Illustrative data. The blue line joins the mean residual at each predictor value.")
save_plot("residual-fan-and-bend.pdf", pattern_plot, 8, 3.5)

example <- data.frame(group = c("Error SD of 1 kW", "Error SD of 2 kW"), sd = c(1, 2), miss = 2)
example$miss_in_sd <- example$miss / example$sd
example$squared_contribution <- example$miss_in_sd^2
same_miss <- ggplot(example, aes(y = group)) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = blue) +
    geom_segment(aes(x = -sd, xend = sd, yend = group), linewidth = 4, colour = teal) +
    geom_point(aes(x = miss), colour = orange, size = 3.5) +
    scale_x_continuous(breaks = -2:2, limits = c(-2.4, 2.4)) +
    labs(x = "Difference from fitted demand (kW)", y = NULL,
         caption = "Bars extend one error SD on each side of zero. Both dots show a 2 kW miss.")
save_plot("utility-same-miss.pdf", same_miss, 6.8, 2.7)

trend <- data.frame(x = seq(min(customers$x), max(customers$x), length.out = 150))
trend$typical_miss <- exp(predict(spread, trend))
spread_plot <- ggplot(customers, aes(x, abs(error))) +
    geom_point(colour = teal) +
    geom_line(data = trend, aes(y = typical_miss), colour = blue, linewidth = 0.9) +
    labs(x = "Usage (kWh)", y = "Size of OLS miss (kW)",
         caption = "Line shows typical miss size (fitted geometric mean).")
save_plot("utility-spread.pdf", spread_plot)

grid <- data.frame(x = range(customers$x))
lines <- rbind(data.frame(grid, y = predict(ols, grid), model = "OLS"),
               data.frame(grid, y = predict(wls, grid), model = "WLS"))
fits <- ggplot(customers, aes(x, y)) + geom_point(colour = teal) +
    geom_line(data = lines, aes(colour = model, linetype = model), linewidth = 0.9) +
    scale_colour_manual(values = c(OLS = blue, WLS = orange)) +
    labs(x = "Usage (kWh)", y = "Demand (kW)", colour = NULL, linetype = NULL)
save_plot("utility-fits.pdf", fits)

panels <- rbind(data.frame(x = customers$x, error = customers$error, panel = "Raw OLS residual"),
                data.frame(x = customers$x, error = sqrt(customers$weight) * residuals(wls),
                           panel = "Weighted WLS residual"))
diagnostics <- ggplot(panels, aes(x, error)) +
    geom_hline(yintercept = 0, colour = blue, linetype = "dashed") +
    geom_point(colour = teal) + facet_wrap(~ panel, scales = "free_y") +
    labs(x = "Usage (kWh)", y = "Residual", caption = "Vertical scales differ. Compare the change in spread across usage within each panel.")
save_plot("utility-residuals.pdf", diagnostics, 8)

at_1000 <- data.frame(x = 1000)
mean_fit <- predict(wls, at_1000, se.fit = TRUE)
mean_interval <- predict(wls, at_1000, interval = "confidence")
individual_interval <- predict(wls, at_1000, interval = "prediction", weights = weight_at(1000))
individual_se <- sqrt(mean_fit$se.fit^2 + sigma(wls)^2 / weight_at(1000))
intervals <- data.frame(target = c("One new customer", "Mean demand"),
                        rbind(individual_interval, mean_interval), row.names = NULL)
interval_plot <- ggplot(intervals, aes(y = target)) +
    geom_segment(aes(x = lwr, xend = upr, yend = target), colour = blue, linewidth = 1.2) +
    geom_point(aes(x = fit), colour = orange, size = 3) +
    labs(x = "Demand at 1000 kWh (kW)", y = NULL, caption = "Dots show fitted demand. Lines show model-based 95% intervals.")
save_plot("utility-intervals.pdf", interval_plot, 6, 2.6)

root_w <- sqrt(customers$weight)
transformed <- lm(I(root_w * y) ~ 0 + root_w + I(root_w * x), customers)
stopifnot(isTRUE(all.equal(unname(coef(wls)), unname(coef(transformed)))),
          isTRUE(all.equal(coef(wls), coef(lm(y ~ x, customers, weights = 100 * weight)))),
          isTRUE(all.equal(unname(individual_interval[1, "upr"] - mean_fit$fit),
                           unname(qt(.975, df.residual(wls)) * individual_se))))
slope_summary <- function(fit) {
    c(intercept_kW = unname(coef(fit)[1]), slope_per_100 = 100 * unname(coef(fit)[2]),
      slope_SE_per_100 = 100 * coef(summary(fit))[2, 2])
}
usage_band <- cut(customers$x, quantile(customers$x), include.lowest = TRUE)
capture.output({
    cat("1. Utility sample:", nrow(customers), "customers. Usage range (kWh):", range(customers$x), "\n")
    cat("2-3. Illustrative 2 kW miss in two groups. Squared contributions use inverse-variance weights.\n")
    print(example, row.names = FALSE)
    cat("Doubling the SD gives one-quarter of the weight. Transformed-fit and weight-rescaling checks passed.\n")
    cat("4. Log absolute residual on log usage:\n")
    print(coef(summary(spread)))
    cat("Weight exponent:", exponent, "  Weight range:", range(customers$weight), "\n")
    cat("5. Slopes and model-based SEs in kW per 100 kWh:\n")
    print(rbind(OLS = slope_summary(ols), WLS = slope_summary(wls)))
    cat("6-7. Residual SD by usage quartile. Compare across quartiles within each row:\n")
    band_sd <- rbind(raw_OLS = tapply(residuals(ols), usage_band, sd),
                     weighted_WLS = tapply(root_w * residuals(wls), usage_band, sd))
    print(cbind(band_sd, highest_over_lowest = band_sd[, 4] / band_sd[, 1]))
    cat("8. At 1000 kWh: relative weight =", weight_at(1000), "  residual scale =", sigma(wls), "\n")
    intervals$SE <- c(individual_se, mean_fit$se.fit)
    print(intervals, row.names = FALSE)
    cat("Limits are model-based 95% intervals and treat estimated weights as fixed.\n")
}, file = file.path(out, "utility-wls.txt"))
