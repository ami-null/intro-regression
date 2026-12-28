# Figures and numbers for Lecture 5 (inference for multiple linear regression)
library(ggplot2)
library(MPV)

theme_lecture <- function() {
  theme_minimal(base_size = 11) +
    theme(
      panel.background = element_rect(fill = "transparent", colour = NA),
      plot.background  = element_rect(fill = "transparent", colour = NA),
      legend.background = element_rect(fill = "transparent", colour = NA),
      legend.box.background = element_rect(fill = "transparent", colour = NA),
      panel.grid.minor = element_blank(),
      axis.title = element_text(size = 10),
      axis.title.y = element_text(size = 10, angle = 90, margin = margin(r = 9)),
      axis.text = element_text(size = 9)
    )
}

# Run with Rscript from the repository, lecture or figures directory.
dirs <- c("05_mlr-inference/figures", "figures", ".")
out <- dirs[file.exists(file.path(dirs, "plots.r"))][1]
stopifnot(!is.na(out))
blue <- "#2b5c8f"
orange <- "#d95f02"
purple <- "#7570b3"
grey <- "#636363"

delivery <- softdrink
names(delivery) <- c("time", "cases", "distance")
fit <- lm(time ~ cases + distance, data = delivery)
slr <- lm(time ~ cases, data = delivery)
sm <- summary(fit)
X <- model.matrix(fit)
C <- solve(crossprod(X))
n <- nrow(X)
p <- ncol(X)
k <- p - 1
df <- n - p
ss_res <- sum(resid(fit)^2)
ss_t <- sum((delivery$time - mean(delivery$time))^2)
ss_reg <- ss_t - ss_res
ms_res <- ss_res / df
F0 <- (ss_reg / k) / ms_res
r2 <- ss_reg / ss_t
tcrit <- qt(.975, df)

# h00 = x0'(X'X)^{-1}x0 for a new route
h00 <- function(cases, distance) {
  x0 <- cbind(1, cases, distance)
  rowSums((x0 %*% C) * x0)
}
h_max <- max(hatvalues(fit))

# Smallest polygon around the observed (cases, distance) pairs
hull <- delivery[chull(delivery$cases, delivery$distance), c("cases", "distance")]
inside <- function(cases, distance) {
  mapply(function(a, b) {
    pts <- rbind(as.matrix(delivery[, c("cases", "distance")]), c(a, b))
    !(nrow(pts) %in% chull(pts))
  }, cases, distance)
}

intervals <- function(cases, distance) {
  new <- data.frame(cases, distance)
  ci <- predict(fit, new, interval = "confidence")
  pi <- predict(fit, new, interval = "prediction")
  data.frame(new, estimate = ci[, 1], mean_lo = ci[, 2], mean_hi = ci[, 3],
             new_lo = pi[, 2], new_hi = pi[, 3])
}

# Interval bands along routes of 275 ft, only where the data cover them
slice <- 275
grid <- seq(2, 30, by = .001)
covered <- range(grid[grid >= 2.5 & grid <= 14][inside(grid[grid >= 2.5 & grid <= 14], slice)])
limits <- c(3, 13)
stopifnot(limits[1] >= covered[1], limits[2] <= covered[2])
bands <- intervals(seq(limits[1], limits[2], length.out = 301), slice)
eight <- intervals(8, slice)
narrowest <- optimize(function(a) h00(a, slice), c(2, 30))$minimum
limit_h <- uniroot(function(a) h00(a, slice) - h_max, c(10, 30))$root

stopifnot(abs(F0 - sm$fstatistic[[1]]) < 1e-8,
          abs(F0 - (r2 / k) / ((1 - r2) / df)) < 1e-8,
          abs(r2 - sm$r.squared) < 1e-12,
          max(abs(sqrt(ms_res * diag(C)) - sm$coefficients[, 2])) < 1e-10,
          abs(eight$mean_hi - eight$estimate -
                tcrit * sqrt(ms_res * h00(8, slice))) < 1e-9,
          abs(eight$new_hi - eight$estimate -
                tcrit * sqrt(ms_res * (1 + h00(8, slice)))) < 1e-9)

bands_plot <- ggplot(bands, aes(cases, estimate)) +
  geom_ribbon(aes(ymin = new_lo, ymax = new_hi, fill = "One new delivery"), alpha = .22) +
  geom_ribbon(aes(ymin = mean_lo, ymax = mean_hi, fill = "Mean time"), alpha = .55) +
  geom_line(colour = blue, linewidth = .8) +
  geom_errorbar(data = eight, aes(ymin = new_lo, ymax = new_hi), width = .4,
                colour = purple, linewidth = .8) +
  geom_errorbar(data = eight, aes(ymin = mean_lo, ymax = mean_hi), width = .4,
                colour = orange, linewidth = 1.1) +
  scale_fill_manual("95% intervals", values = c("One new delivery" = purple,
                                                "Mean time" = orange)) +
  scale_x_continuous(breaks = seq(3, 13, 2)) +
  labs(x = "Cases (distance fixed at 275 ft)", y = "Delivery time (min)") +
  theme_lecture() + theme(legend.position = "bottom")

# Observed routes, their polygon, and the two candidate routes
routes <- data.frame(cases = c(8, 30), distance = c(275, 200),
                     label = c("(8, 275)", "(30, 200)"))
region_plot <- ggplot(delivery, aes(cases, distance)) +
  geom_polygon(data = hull, fill = blue, alpha = .08, colour = grey,
               linetype = 2, linewidth = .5) +
  geom_point(colour = blue, size = 1.6) +
  geom_point(data = routes, aes(shape = label), colour = orange, size = 3) +
  annotate("segment", x = 14.6, y = 160, xend = 8.7, yend = 262,
           colour = grey, linewidth = .4) +
  annotate("text", x = 14.9, y = 150, label = routes$label[1], hjust = 0, size = 3.3) +
  annotate("text", x = 29.2, y = 200, label = routes$label[2], hjust = 1, size = 3.3) +
  scale_shape_manual(values = c("(8, 275)" = 15, "(30, 200)" = 17), guide = "none") +
  scale_x_continuous(limits = c(0, 32), breaks = seq(0, 30, 5)) +
  scale_y_continuous(limits = c(0, 1550), breaks = seq(0, 1500, 500)) +
  labs(x = "Cases", y = "Distance (ft)") + theme_lecture()

plots <- list("fig-ci-pi-band" = bands_plot, "fig-data-region" = region_plot)
# Canvas sizes in inches. A smaller canvas gives larger text on the slide.
sizes <- list("fig-ci-pi-band" = c(4, 2.9), "fig-data-region" = c(4, 2.9))
for (key in names(plots)) {
  ggsave(file.path(out, paste0(key, ".pdf")), plots[[key]], device = cairo_pdf,
         width = sizes[[key]][1], height = sizes[[key]][2], bg = "transparent")
}

# Examples 1 and 2: the five observations from Lecture 4
small <- data.frame(x1 = c(-1, -1, 1, 1, 0), x2 = c(-1, 1, -1, 1, 0), y = c(3, 5, 8, 12, 7))
small_fit <- lm(y ~ x1 + x2, data = small)
small_C <- solve(crossprod(model.matrix(small_fit)))
small_points <- data.frame(x1 = c(.5, 2, 1.2), x2 = c(.5, 2, 0))
small_h00 <- apply(cbind(1, as.matrix(small_points)), 1, function(x) drop(x %*% small_C %*% x))

# Example 3: volume of cherry trees
trees_fit <- lm(Volume ~ Girth + Height, data = trees)

# Example 4: H0: beta_1 = 1.5 against beta_1 > 1.5
t_claim <- (sm$coefficients[2, 1] - 1.5) / sm$coefficients[2, 2]

# Numerical checks and slide-ready source values
options(digits = 10, width = 110, scipen = 5)
results <- capture.output({
  cat("DELIVERY TIME DATA   |   time in minutes, distance in feet, 95% intervals\n")
  print(c(n = n, p = p, SST = ss_t, SSReg = ss_reg, SSRes = ss_res,
          MSReg = ss_reg / k, MSRes = ms_res, F0 = F0,
          pF = pf(F0, k, df, lower.tail = FALSE), Fcrit = qf(.95, k, df), tcrit = tcrit))
  print(c(R2 = r2, R2adj = sm$adj.r.squared, r12 = cor(delivery$cases, delivery$distance),
          slr_slope = coef(slr)[[2]]))
  print(sm)
  cat("\n(X'X)^{-1}\n")
  print(C)
  cat("\n95% confidence intervals for the coefficients\n")
  print(confint(fit))
  cat("\nIntervals at 8 cases and 275 ft\n")
  print(data.frame(eight, h00 = h00(8, slice),
                   ci_half = eight$mean_hi - eight$estimate,
                   pi_half = eight$new_hi - eight$estimate))
  cat("\nRoutes of 275 ft: cases covered by the polygon, narrowest bands, and where h00 = h_max\n")
  print(c(from = covered[1], to = covered[2], narrowest = narrowest, h00_equals_hmax = limit_h))
  cat("\nExtrapolation check\n")
  check <- data.frame(cases = c(8, 19, 30), distance = c(275, 275, 200))
  print(data.frame(check, h00 = h00(check$cases, check$distance), h_max,
                   inside_polygon = inside(check$cases, check$distance)))
  cat("Largest hat value at observation", which.max(hatvalues(fit)), "\n")
  cat("\nWith and without rounding first\n")
  print(c(F_rounded = (0.9596 / 2) / (0.0404 / 22), F_exact = F0,
          t_rounded = 1.6159 / 0.1707, t_exact = sm$coefficients[2, 3]))
  cat("\nExamples 1 and 2: five observations\n")
  print(summary(small_fit))
  print(confint(small_fit))
  print(c(Fcrit = qf(.95, 2, 2), tcrit = qt(.975, 2), h_max = max(hatvalues(small_fit))))
  print(data.frame(small_points, h00 = small_h00))
  print(rbind(mean = predict(small_fit, small_points[1, ], interval = "confidence")[1, ],
              new = predict(small_fit, small_points[1, ], interval = "prediction")[1, ]))
  cat("\nExample 3: cherry trees\n")
  print(summary(trees_fit))
  print(confint(trees_fit))
  print(c(n = nrow(trees), Fcrit = qf(.95, 2, 28), tcrit = qt(.975, 28)))
  cat("\nExample 4: H0: beta_1 = 1.5 against beta_1 > 1.5\n")
  print(c(t0 = t_claim, tcrit = qt(.95, df), p = pt(t_claim, df, lower.tail = FALSE)))
})
writeLines(trimws(results, which = "right"), file.path(out, "numeric-results.txt"))
