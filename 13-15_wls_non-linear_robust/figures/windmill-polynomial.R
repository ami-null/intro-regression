# Run with Rscript from any directory. The figures follow frames 10-18.
library(ggplot2)

script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
out <- dirname(normalizePath(script))
wind <- read.csv(file.path(out, "../../07_transformation-of-variables/figures/windmill.csv"))
center <- mean(wind$x)
wind$z <- wind$x - center
line <- lm(y ~ x, wind)
quad <- lm(y ~ z + I(z^2), wind)
output <- function(x) unname(predict(quad, data.frame(z = x - center)))
speed <- seq(min(wind$x), max(wind$x), length.out = 201)
curve <- data.frame(x = speed, y = output(speed))
peak <- center - unname(coef(quad)[2] / (2 * coef(quad)[3]))
stopifnot(isTRUE(all.equal(output(wind$x), unname(fitted(lm(y ~ x + I(x^2), wind))))))

blue <- "#386cb0"
teal <- "#1b9e77"
orange <- "#d95f02"
theme_set(theme_minimal(base_size = 12) +
          theme(
              panel.background = element_rect(fill = "transparent", colour = NA),
              plot.background = element_rect(fill = "transparent", colour = NA),
              legend.background = element_rect(fill = "transparent", colour = NA),
              legend.box.background = element_rect(fill = "transparent", colour = NA),
              panel.grid.minor = element_blank(),
              legend.position = "bottom"
          ))
save_plot <- function(name, plot, width = 6.3, height = 3.6) {
    ggsave(file.path(out, paste0("windmill-", name, ".pdf")), plot,
           width = width, height = height, bg = "transparent")
}
points <- ggplot(wind, aes(x, y)) + geom_point(colour = teal) +
    labs(x = "Wind speed (mph)", y = "DC output")
straight <- geom_abline(intercept = coef(line)[1], slope = coef(line)[2],
                        colour = blue, linetype = "dashed", linewidth = 0.8)
bend <- geom_line(data = curve, colour = orange, linewidth = 0.9)
save_plot("straight-line", points + straight)

res <- rbind(data.frame(x = wind$x, e = residuals(line), model = "Straight line"),
             data.frame(x = wind$x, e = residuals(quad), model = "Quadratic"))
res$model <- factor(res$model, levels = c("Straight line", "Quadratic"))
residual_plot <- function(data) {
    ggplot(data, aes(x, e)) +
        geom_hline(yintercept = 0, colour = blue, linetype = "dashed") +
        geom_point(colour = teal) + coord_cartesian(ylim = range(res$e)) +
        labs(x = "Wind speed (mph)", y = "Observed minus fitted DC output")
}
save_plot("linear-residuals", residual_plot(subset(res, model == "Straight line")))
save_plot("residuals", residual_plot(res) + facet_wrap(~ model), 8)

steps <- data.frame(x = c(4, 8), end = c(5, 9))
steps$y <- output(steps$x)
steps$top <- output(steps$end)
step_layers <- function(data) {
    list(geom_segment(data = data, aes(xend = end, yend = y), colour = blue,
                      linetype = "dashed"),
         geom_segment(data = data, aes(x = end, xend = end, yend = top),
                      colour = blue, linewidth = 1.3),
         geom_point(data = data, aes(x = end, y = top), colour = blue, size = 2))
}
save_plot("one-mph", points + bend + step_layers(steps) +
              scale_x_continuous(breaks = 2:10))
save_plot("two-fits", points + straight + bend +
              labs(caption = "Dashed blue: straight line. Solid orange: quadratic."))

typical <- data.frame(x = center, end = center + 1, y = output(center),
                      top = output(center + 1))
save_plot("centered-speed", points + bend + step_layers(typical) +
              geom_vline(xintercept = center, colour = blue, linetype = "dotted") +
              scale_x_continuous(breaks = c(3, center, center + 1, 10),
                  labels = c("3", "6.13", "7.13", "10"),
                  sec.axis = sec_axis(~ . - center, breaks = c(-3, 0, 1, 3),
                                      name = "Speed relative to the sample mean (mph)")))

save_plot("peak", points + bend + geom_rug(sides = "b", colour = teal) +
              geom_vline(xintercept = peak, colour = blue, linetype = "dashed") +
              geom_point(data = data.frame(x = peak, y = output(peak)), colour = blue, size = 2.5) +
              labs(caption = sprintf("Dashed line: fitted peak at %.2f mph.", peak)))
future_speed <- seq(max(speed), 15, length.out = 100)
future <- data.frame(x = future_speed, y = output(future_speed))
save_plot("continuation", points + bend +
              geom_vline(xintercept = max(speed), colour = "grey50", linetype = "dotted") +
              geom_line(data = future, colour = orange, linetype = "dashed", linewidth = 0.9) +
              labs(caption = "The dashed curve extends beyond the highest measured speed."))

capture.output({
    cat("Frames 10-11 | Windmill measurements:", nrow(wind), "\n")
    cat("Measured speeds (mph):", range(wind$x), "\nStraight-line coefficients:\n")
    print(coef(line))
    cat("\nFrame 12 | Fitted change over equal 1 mph increments\n")
    print(transform(steps, gain = top - y), row.names = FALSE)
    cat("\nFrames 13-15 | Quadratic coefficients for z = speed minus", center, "mph\n")
    print(coef(quad))
    print(transform(typical, gain = top - y), row.names = FALSE)
    cat("\nFrame 16 | Residual sums of squares\n")
    print(c(straight = deviance(line), quadratic = deviance(quad)))
    cat("\nFrame 17 | Fitted peak:", peak, "mph. Fitted output:", output(peak), "\n")
    cat("Measured speeds beyond fitted peak (mph):", sort(wind$x[wind$x > peak]), "\n")
    cat("Count beyond peak:", sum(wind$x > peak), "of", nrow(wind), "\n")
    cat("\nFrame 18 | Fitted output at upper data boundary and extrapolated to 15 mph\n")
    print(data.frame(mph = c(max(speed), 15), output = output(c(max(speed), 15))), row.names = FALSE)
}, file = file.path(out, "windmill-polynomial.txt"))
