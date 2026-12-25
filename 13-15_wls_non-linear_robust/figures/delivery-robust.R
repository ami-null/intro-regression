# Run with Rscript from any directory. Outputs cover frames 28-36.
library(ggplot2)
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
out <- dirname(normalizePath(script))
routes <- read.csv(file.path(out, "../../11_influence-outliers/figures/delivery.csv"))
ols <- lm(time ~ cases + distance, routes)
deleted <- update(ols, data = subset(routes, obs != 9))
c_huber <- 1.345
weight <- function(u) MASS::psi.huber(u, k = c_huber)
huber <- MASS::rlm(time ~ cases + distance, data = routes, psi = weight,
                   acc = 1e-8, maxit = 100)
stopifnot(huber$converged)
routes$ols <- fitted(ols)
routes$deleted <- predict(deleted, routes)
routes$huber <- fitted(huber)
routes$residual <- residuals(huber)
routes$u <- routes$residual / huber$s
routes$weight <- weight(routes$u)
routes$leverage <- hatvalues(ols)
stopifnot(max(abs(huber$w - routes$weight)) < 1e-6)
r9 <- subset(routes, obs == 9)
pair <- subset(routes, obs %in% c(9, 22))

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
save_plot <- function(name, plot, width = 6.5, height = 3.6) {
    ggsave(file.path(out, paste0("delivery-", name, ".pdf")), plot,
           width = width, height = height, bg = "transparent")
}

observed <- ggplot(routes, aes(ols, time)) +
    geom_abline(slope = 1, intercept = 0, colour = blue, linetype = "dashed") +
    geom_point(colour = teal) +
    geom_segment(data = r9, aes(xend = ols, yend = ols), colour = orange) +
    geom_point(data = r9, colour = orange, size = 2.8) +
    coord_equal() + labs(x = "OLS fitted time (min)", y = "Observed time (min)",
                         caption = "Orange marks route 9. The vertical gap is its residual.")
save_plot("observed", observed)

comparison <- data.frame(model = c("OLS without route 9", "Huber", "Full OLS"),
                         time = c(r9$deleted, r9$huber, r9$ols))
prediction_plot <- function(data) {
    data$model <- factor(data$model, levels = comparison$model)
    ggplot(data, aes(time, model)) +
        geom_vline(xintercept = r9$time, colour = orange, linetype = "dashed") +
        geom_segment(aes(xend = r9$time, yend = model), colour = "grey70") +
        geom_point(colour = blue, size = 3) +
        geom_text(aes(label = sprintf("%.2f", time)), nudge_y = .19, size = 3.6) +
        scale_x_continuous(limits = range(c(comparison$time, r9$time)) + c(-2, 2)) +
        labs(x = "Predicted delivery time for 30 cases and 1460 ft (min)", y = NULL,
             caption = sprintf("Dashed line: observed time %.2f min. Omitting route 9 requires extrapolation.", r9$time))
}
save_plot("omission", prediction_plot(subset(comparison, model != "Huber")))
save_plot("three-fits", prediction_plot(comparison))

u <- seq(-7, 7, by = .025)
loss <- rbind(data.frame(u, cost = u^2 / 2, model = "Least squares"),
              data.frame(u, cost = ifelse(abs(u) <= c_huber, u^2 / 2,
                                         c_huber * (abs(u) - c_huber / 2)), model = "Huber"))
loss_plot <- ggplot(loss, aes(u, cost, colour = model, linetype = model)) +
    geom_line(linewidth = 1) + scale_colour_manual(values = c(Huber = orange, "Least squares" = blue)) +
    labs(x = "Residual in units of typical error", y = "Loss", colour = NULL, linetype = NULL)
save_plot("loss", loss_plot)

# Match the MAD scale update that MASS::rlm uses with an OLS start.
initial_scale <- median(abs(residuals(ols))) / 0.6745
initial_weights <- weight(residuals(ols) / initial_scale)
first <- lm(time ~ cases + distance, routes, weights = initial_weights)
first_scale <- median(abs(residuals(first))) / 0.6745
stages <- c("OLS start", "After one refit", "Converged")
updates <- data.frame(route = rep(paste("Route", pair$obs), times = 3),
                      stage = factor(rep(stages, each = nrow(pair)), levels = stages),
                      weight = c(initial_weights[routes$obs %in% pair$obs],
                                 weight(residuals(first) / first_scale)[routes$obs %in% pair$obs],
                                 pair$weight))
iteration <- ggplot(updates, aes(stage, weight, group = route, colour = route, shape = route)) +
    geom_line(linewidth = .8) + geom_point(size = 3) +
    scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, .25)) +
    scale_colour_manual(values = c("Route 9" = orange, "Route 22" = blue)) +
    labs(x = NULL, y = "Huber weight for the next fit", colour = NULL, shape = NULL)
save_plot("reweighting", iteration)

location <- ggplot(routes, aes(cases, distance)) +
    geom_point(colour = teal) + geom_point(data = pair, colour = orange, size = 3) +
    geom_text(data = pair, aes(label = sprintf("Route %d  (w = %.2f)", obs, weight)),
              hjust = 1, nudge_x = -.7, size = 3.8) +
    labs(x = "Cases delivered", y = "Distance (ft)")
save_plot("route-location", location)

capture.output({
    cat("Delivery time (min) regressed on cases and distance (ft). Routes:", nrow(routes), "\n")
    cat("Frames 28-30 | Expected time for route 9\n")
    print(r9[c("obs", "cases", "distance", "time", "ols", "deleted")], row.names = FALSE)
    cat("Squared costs for illustrative 2- and 10-minute misses:", c(2,10)^2, "\n")
    cat("Largest distance after omitting route 9 (ft):", max(routes$distance[routes$obs != 9]), "\n")
    cat("Frames 31-32 | Loss plot uses half squared standardized errors near zero.\n")
    cat("Huber cutoff:", c_huber, "  Initial residual scale:", initial_scale,
        "  Final residual scale (min):", huber$s, "\n")
    print(updates, row.names = FALSE)
    cat("Frames 33-35 | Full-fit comparison and route diagnostics\n")
    print(comparison, row.names = FALSE)
    print(pair[c("obs", "cases", "distance", "time", "huber", "residual", "u", "weight", "leverage")],
          row.names = FALSE)
    cat("Fit coefficients: intercept in min, case slope in min/case, distance slope in min/ft.\n")
    print(rbind(OLS = coef(ols), Huber = coef(huber), OLS_without_9 = coef(deleted)))
    cat("Frame 36 | Illustrative pair at identical predictors: Huber weights for residuals\n")
    cat("of 1 and 4 residual-scale units:", weight(c(1, 4)), "\n")
    cat("The utility WLS rule gives equal weights at the same electricity usage.\n")
}, file = file.path(out, "delivery-robust.txt"))
