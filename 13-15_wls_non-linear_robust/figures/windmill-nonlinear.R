# Run with Rscript from any directory. Outputs cover frames 19-27.
library(ggplot2)
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
out <- dirname(normalizePath(script))
wind <- read.csv(file.path(out, "../../07_transformation-of-variables/figures/windmill.csv"))
mean_curve <- function(x, a, b, k) a - b * exp(-k * x)
start <- list(a = 2.1, b = 3.8, k = 0.30)
fit_curve <- function(initial) nls(y ~ mean_curve(x, a, b, k), wind, start = initial)
fit <- fit_curve(start)
second <- fit_curve(list(a = 2.8, b = 5, k = 0.25))
stopifnot(fit$convInfo$isConv, second$convInfo$isConv,
          max(abs(fitted(fit) - fitted(second))) < 1e-5)
ceiling_fit <- unname(coef(fit)["a"])
half_gap <- log(2) / unname(coef(fit)["k"])
quad <- lm(y ~ x + I(x^2), wind)
speed <- seq(min(wind$x), max(wind$x), length.out = 200)
fitted_at <- function(x) as.numeric(predict(fit, data.frame(x = x)))
initial_at <- function(x) do.call(mean_curve, c(list(x = x), start))

blue <- "#386cb0"
orange <- "#d95f02"
teal <- "#1b9e77"
theme_set(theme_minimal(base_size = 12) +
          theme(
              panel.background = element_rect(fill = "transparent", colour = NA),
              plot.background = element_rect(fill = "transparent", colour = NA),
              legend.background = element_rect(fill = "transparent", colour = NA),
              legend.box.background = element_rect(fill = "transparent", colour = NA),
              panel.grid.minor = element_blank(),
              legend.position = "bottom"
          ))
save_plot <- function(name, p, width = 6.6) {
    ggsave(file.path(out, paste0("windmill-nl-", name, ".pdf")), p,
           width = width, height = 3.8, bg = "transparent")
}
points <- ggplot(wind, aes(x, y)) + geom_point(colour = teal) +
    labs(x = "Wind speed (mph)", y = "DC output")
curve_layer <- function(x, y, colour, type = "solid") {
    geom_line(data = data.frame(x, y), aes(x, y), inherit.aes = FALSE,
              colour = colour, linetype = type, linewidth = 0.9)
}
plateau <- points + curve_layer(speed, fitted_at(speed), blue) +
    geom_hline(yintercept = ceiling_fit, linetype = "dashed", colour = blue)
save_plot("ceiling", plateau + labs(caption = "Horizontal line shows the fitted output ceiling."))

# Positive illustrative parameters keep the zero-speed starting gap visible.
demo_x <- seq(0, 12, length.out = 160)
shapes <- ggplot() + geom_hline(yintercept = 2.5, linetype = "dotted") +
    curve_layer(demo_x, mean_curve(demo_x, 2.5, 2, .2), orange, "dashed") +
    curve_layer(demo_x, mean_curve(demo_x, 2.5, 2, .5), blue) +
    annotate("segment", x = 0, xend = 0, y = .5, yend = 2.5, colour = teal) +
    labs(x = "Wind speed (mph)", y = "Illustrative DC output",
         caption = "Both start 2 units below 2.5. Rates per mph: 0.20 (dashed) and 0.50 (solid).")
save_plot("rates", shapes)

candidate <- function(x) mean_curve(x, 2.65, 5, .28)
models <- c("Curve A", "Curve B")
curves <- rbind(data.frame(x = speed, y = candidate(speed), model = models[1]),
                data.frame(x = speed, y = fitted_at(speed), model = models[2]))
marked <- wind[c(1, 3, which.max(wind$x)), ]
misses <- rbind(transform(marked, model = models[1], prediction = candidate(x)),
                transform(marked, model = models[2], prediction = fitted_at(x)))
save_plot("candidate-errors", points +
    geom_line(data = curves, colour = blue, linewidth = .9) +
    geom_segment(data = misses, aes(xend = x, yend = prediction), colour = orange, linewidth = .85) +
    facet_wrap(~model) + labs(caption = "Orange segments show the misses for the same three measurements."), 8)

first_guess <- points + curve_layer(speed, initial_at(speed), orange, "dashed")
save_plot("first-guess", first_guess +
              geom_hline(yintercept = start$a, colour = orange, linetype = "dotted") +
              labs(caption = "Dashed curve shows the starting guess. Its ceiling is 2.10."))
save_plot("refit", first_guess + curve_layer(speed, fitted_at(speed), blue) +
              labs(caption = "Dashed orange: starting curve. Solid blue: fitted curve."))

gaps <- data.frame(x = c(5, 5 + half_gap))
gaps$y <- fitted_at(gaps$x)
gaps$gap <- ceiling_fit - gaps$y
stopifnot(abs(gaps$gap[1] / gaps$gap[2] - 2) < 1e-8)
save_plot("half-gap", plateau +
    geom_segment(data = gaps, aes(xend = x, yend = ceiling_fit), linewidth = 1, colour = orange) +
    geom_label(data = gaps, aes(y = (y + ceiling_fit)/2, label = sprintf("%.2f", gap)),
               nudge_x = .46, size = 3.5) +
    labs(caption = sprintf("Gaps to the ceiling at %.2f and %.2f mph.", gaps$x[1], gaps$x[2])))

# Fit the other two parameters using only slower observations at each proposed ceiling.
slow <- subset(wind, x <= 6)
reveal <- c("1. Speeds up to 6 mph", "2. All measured speeds")
ceilings <- c(2.35, 2.85)
fixed_fits <- lapply(ceilings, function(limit) {
    nls(y ~ mean_curve(x, limit, b, k), data = slow, start = list(b = 5, k = .32))
})
partial <- do.call(rbind, lapply(seq_along(ceilings), function(i) {
    data.frame(x = speed, y = predict(fixed_fits[[i]], data.frame(x = speed)),
               limit = sprintf("%.2f", ceilings[i]))
}))
observations <- rbind(transform(slow, panel = reveal[1]), transform(wind, panel = reveal[2]))
save_plot("ceiling-evidence", ggplot(observations, aes(x, y)) +
    geom_line(data = partial, aes(colour = limit, linetype = limit), linewidth = .9) +
    geom_point(colour = teal) + facet_wrap(~ panel) +
    scale_colour_manual(values = c(blue, orange)) +
    labs(x = "Wind speed (mph)", y = "DC output", colour = "Assumed ceiling", linetype = "Assumed ceiling",
         caption = "Both curves were fitted using only speeds up to 6 mph."), 8)

res <- rbind(data.frame(x = wind$x, e = residuals(quad), model = "Quadratic"),
             data.frame(x = wind$x, e = residuals(fit), model = "Saturating"))
save_plot("residuals", ggplot(res, aes(x, e)) +
    geom_hline(yintercept = 0, colour = blue, linetype = "dashed") +
    geom_point(colour = teal) + facet_wrap(~ model) +
    labs(x = "Wind speed (mph)", y = "Observed minus fitted DC output"), 8)

future <- seq(max(speed), 15, length.out = 120)
prediction_grid <- function(x, region) {
    rbind(data.frame(x, y = predict(quad, data.frame(x)), model = "Quadratic", region),
          data.frame(x, y = fitted_at(x), model = "Saturating", region))
}
overlay <- rbind(prediction_grid(speed, "Measured range"), prediction_grid(future, "Beyond data"))
save_plot("extrapolation", points +
    geom_line(data = overlay, aes(colour = model, linetype = region), linewidth = .9) +
    scale_colour_manual(values = c(Quadratic = orange, Saturating = blue)) +
    scale_linetype_manual(values = c("Measured range" = "solid", "Beyond data" = "dashed")) +
    labs(colour = NULL, linetype = NULL))

capture.output({
    cat("Frames 19-20 | Fitted parameters and illustrative shape comparison\n")
    print(coef(fit))
    cat("Illustrative curves: ceiling 2.5, starting gap 2, rates 0.20 and 0.50 per mph.\n")
    cat("\nFrames 21-23 | Sum of squared output errors across all", nrow(wind), "observations\n")
    print(c(curve_A = sum((wind$y - candidate(wind$x))^2), curve_B = deviance(fit),
            starting_curve = sum((wind$y - initial_at(wind$x))^2)))
    cat("Starting parameters:\n")
    print(unlist(start))
    cat("Largest difference between predictions from two converged starts:",
        max(abs(fitted(fit) - fitted(second))), "\n")
    cat("\nFrame 24 | Speed increment that halves the remaining gap (mph):", half_gap, "\n")
    print(gaps, row.names = FALSE)
    cat("\nFrame 25 | Fixed-ceiling fits using", nrow(slow), "measurements at or below 6 mph\n")
    fast <- subset(wind, x > 6)
    print(data.frame(ceiling = ceilings, slow_RSS = sapply(fixed_fits, deviance),
                     faster_RMSE = sapply(fixed_fits, function(m) sqrt(mean((fast$y - predict(m, fast))^2)))),
          row.names = FALSE)
    cat("\nFrame 26 | Full-data residual sums of squares\n")
    print(c(quadratic = deviance(quad), saturating = deviance(fit)))
    cat("\nFrame 27 | Model predictions. Measured speeds range from", range(wind$x), "mph.\n")
    targets <- data.frame(x = c(10, 15))
    print(transform(targets, quadratic = predict(quad, targets), saturating = fitted_at(x)), row.names = FALSE)
}, file = file.path(out, "windmill-nonlinear.txt"))
