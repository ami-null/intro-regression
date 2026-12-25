# Figures and numbers for Lecture 3 (maximum likelihood)
library(ggplot2)

rocket <- data.frame(
      x = c(15.50,23.75,8.00,17.00,5.50,19.00,24.00,2.50,7.50,11.00,
            13.00,3.75,25.00,9.75,22.00,18.00,6.00,12.50,2.00,21.50),
      y = c(2158.70,1678.15,2316.00,2061.30,2207.50,1708.30,1784.70,
            2575.00,2357.90,2256.70,2165.20,2399.55,1779.80,2336.75,
            1765.30,2053.50,2414.40,2200.50,2654.20,1753.70)
    )

theme_lecture <- function() {
  theme_minimal(base_size = 11) +
    theme(
      panel.background = element_rect(fill = "transparent", colour = NA),
      plot.background  = element_rect(fill = "transparent", colour = NA),
      legend.background = element_rect(fill = "transparent", colour = NA),
      legend.box.background = element_rect(fill = "transparent", colour = NA),
      panel.grid.minor = element_blank(),
      strip.text = element_text(size = 10, face = "bold", colour = "grey15"),
      strip.background = element_rect(fill = "#f0f0f0", colour = NA),
      axis.title = element_text(size = 10),
      axis.title.y = element_text(size = 10, angle = 90, margin = margin(r = 9)),
      axis.text = element_text(size = 9)
    )
}

# Run with Rscript from the repository, lecture or figures directory.
dirs <- c("02_slr-inference/figures", "figures", ".")
# Run with Rscript from the repository, lecture or figures directory.
dirs <- c("03_slr-mle/figures", "figures", ".")
out <- dirs[file.exists(file.path(dirs, "plots.r"))][1]
stopifnot(!is.na(out))
blue <- "#2b5c8f"
orange <- "#d95f02"
teal <- "#1b9e77"
grey <- "#636363"
axes <- labs(x = "Propellant age (weeks)", y = "Shear strength (psi)")
names(rocket) <- c("age", "strength")
x <- rocket$age
y <- rocket$strength
n <- length(y)
fit <- lm(strength ~ age, rocket)
b0 <- coef(fit)[[1]]
b1 <- coef(fit)[[2]]
ss <- sum(resid(fit)^2)
s2_ml <- ss / n
loglik <- function(b0, b1, s2) sum(dnorm(y, b0 + b1*x, sqrt(s2), log = TRUE))
stopifnot(abs(loglik(b0, b1, s2_ml) - as.numeric(logLik(fit))) < 1e-9)

# Normal density of strength at three ages, drawn sideways on the fitted line
sdml <- sqrt(s2_ml)
curves <- do.call(rbind, lapply(c(5, 13, 21), function(a) {
  e <- seq(-3, 3, length.out = 121)
  data.frame(age = a + 9*dnorm(e), strength = b0 + b1*a + sdml*e, at = a)
}))
normal_model <- ggplot(rocket, aes(age, strength)) +
  geom_polygon(data = curves, aes(group = at), fill = blue, alpha = .2) +
  geom_path(data = curves, aes(group = at), colour = blue, linewidth = .5) +
  geom_segment(data = data.frame(at = c(5, 13, 21)),
               aes(x = at, xend = at, y = b0 + b1*at - 3*sdml, yend = b0 + b1*at + 3*sdml),
               inherit.aes = FALSE, colour = grey, linetype = 2, linewidth = .3) +
  geom_abline(intercept = b0, slope = b1, colour = orange, linewidth = .8) +
  geom_point(colour = teal, size = 1.5) + axes + theme_lecture()

# Two candidate lines with the same intercept and the same error variance
slopes <- c(b1, -30)
labs2 <- c("Slope -37.15", "Slope -30")
cand <- do.call(rbind, lapply(1:2, function(k)
  transform(rocket, line = factor(labs2[k], labs2), est = b0 + slopes[k]*age)))
candidates <- ggplot(cand, aes(age, strength)) +
  geom_segment(aes(xend = age, yend = est), colour = grey, linewidth = .45) +
  geom_line(aes(y = est), colour = orange, linewidth = .85) +
  geom_point(colour = blue, size = 1.7) +
  facet_wrap(~line) + axes + theme_lecture()

# Log-likelihood against the slope, intercept and variance held fixed
g <- data.frame(slope = seq(-46, -28, length.out = 301))
g$ll <- sapply(g$slope, function(b) loglik(b0, b, s2_ml))
p <- data.frame(slope = slopes, ll = sapply(slopes, function(b) loglik(b0, b, s2_ml)))
slope_curve <- ggplot(g, aes(slope, ll)) +
  geom_line(colour = blue, linewidth = .9) +
  geom_vline(xintercept = b1, colour = grey, linetype = 2, linewidth = .4) +
  geom_point(data = p, colour = orange, size = 2.6) +
  geom_text(data = p, aes(label = sprintf("%.1f", ll)), nudge_y = c(1.6, 0),
            nudge_x = c(1.3, 1.5), size = 3.4, colour = orange) +
  scale_y_continuous(expand = expansion(mult = c(.05, .12))) +
  labs(x = expression(paste("Slope ", beta[1], " (psi per week)")), y = "Log-likelihood") + theme_lecture()

# Contours of the log-likelihood in the intercept and slope, variance held fixed
paper <- "#fafafa"  # slide background, behind the labels
sxx <- sum((x - mean(x))^2)
llmax <- loglik(b0, b1, s2_ml)
ellipse <- function(level, th = seq(0, 2*pi, length.out = 361)) {
  k <- 2*s2_ml*(llmax - level)
  db <- sqrt(k/sxx)*sin(th)
  data.frame(level, slope = b1 + db, int = b0 + sqrt(k/n)*cos(th) - mean(x)*db)
}
levels <- seq(-120, -140, by = -5)
rings <- do.call(rbind, lapply(levels, ellipse))
tips <- do.call(rbind, lapply(levels, ellipse, th = -pi/2))
stopifnot(max(abs(mapply(loglik, rings$int, rings$slope, s2_ml) - rings$level)) < 1e-6)
marks <- data.frame(slope = c(b1, -30), int = b0)
marks$ll <- mapply(loglik, marks$int, marks$slope, s2_ml)
contours <- ggplot(rings, aes(slope, int)) +
  geom_hline(yintercept = b0, colour = grey, linetype = 2, linewidth = .4) +
  geom_path(aes(group = level, alpha = level), colour = blue, linewidth = .7) +
  scale_alpha(range = c(.4, 1), guide = "none") +
  geom_label(data = tips, aes(label = level), size = 2.9, colour = blue, fill = paper,
             linewidth = 0, label.padding = unit(.08, "lines")) +
  geom_point(data = marks, colour = orange, size = 2.4) +
  geom_segment(data = marks, aes(xend = slope + c(3.6, 5), yend = int + c(170, 130)), colour = orange, linewidth = .35) +
  geom_label(data = marks, aes(x = slope + c(3.6, 5), y = int + c(170, 130), label = sprintf("%.1f", ll)),
             size = 3.4, colour = orange, fill = paper, linewidth = 0, label.padding = unit(.1, "lines")) +
  scale_y_continuous(labels = function(z) format(z, big.mark = ",")) +
  labs(x = expression(paste("Slope ", beta[1], " (psi per week)")),
       y = expression(paste("Intercept ", beta[0], " (psi)"))) + theme_lecture()

# What a residual costs under normal and Laplace errors
r <- seq(-4, 4, length.out = 401)
pen <- rbind(data.frame(r, cost = r^2/2, errors = "Normal"),
             data.frame(r, cost = abs(r), errors = "Laplace"))
penalty <- ggplot(pen, aes(r, cost, colour = errors, linetype = errors)) +
  geom_line(linewidth = .9) +
  scale_colour_manual(values = c(Normal = blue, Laplace = orange)) +
  labs(x = "Residual", y = "Log-likelihood lost", colour = "Errors", linetype = "Errors") +
  theme_lecture() + theme(legend.position = "top")

# Log-likelihood against the error variance at the fitted line
v <- data.frame(s2 = seq(3500, 22000, length.out = 401))
v$ll <- sapply(v$s2, function(s) loglik(b0, b1, s))
q <- data.frame(s2 = c(s2_ml, ss/(n-2)), name = c("SS/n", "SS/(n - 2)"))
q$ll <- sapply(q$s2, function(s) loglik(b0, b1, s))
variance_curve <- ggplot(v, aes(s2, ll)) +
  geom_line(colour = blue, linewidth = .9) +
  geom_vline(data = q, aes(xintercept = s2, colour = name), linetype = 2, linewidth = .6) +
  geom_point(data = q, aes(colour = name), size = 2.4) +
  scale_colour_manual(values = c("SS/n" = orange, "SS/(n - 2)" = teal),
                      breaks = q$name, labels = c("Maximum likelihood", "Residual mean square")) +
  scale_x_continuous(labels = function(z) format(z, big.mark = ",")) +
  labs(x = "Error variance (psi squared)", y = "Log-likelihood", colour = NULL) +
  theme_lecture() + theme(legend.position = "top")

save <- function(name, plot, w, h) ggsave(file.path(out, name), plot, width = w, height = h, device = cairo_pdf, bg = "transparent")
save("fig-normal-model.pdf", normal_model, 5.4, 2.9)
save("fig-candidate-lines.pdf", candidates, 5.6, 2.7)
save("fig-slope-loglik.pdf", slope_curve, 5.2, 2.7)
save("fig-contour-loglik.pdf", contours, 5.2, 3.2)
save("fig-penalty.pdf", penalty, 3.3, 2.8)
save("fig-variance-loglik.pdf", variance_curve, 5.2, 2.8)

# Least absolute deviations: some optimal line passes through two of the points
best <- c(Inf, NA, NA)
for (i in 1:(n-1)) for (j in (i+1):n) if (x[i] != x[j]) {
  m <- (y[j]-y[i])/(x[j]-x[i]); k <- y[i]-m*x[i]
  d <- sum(abs(y-k-m*x)); if (d < best[1]) best <- c(d, k, m)
}
null <- lm(strength ~ 1, rocket)
f0 <- anova(fit)[1,4]
lr <- 2*as.numeric(logLik(fit) - logLik(null))
stopifnot(abs(lr - n*log(1 + f0/(n-2))) < 1e-9)
tc <- qt(.975, n-2)
res <- c(ss_res = ss, s2_ml = s2_ml, ms_res = ss/(n-2), sigma_ml = sdml,
  ll_max = loglik(b0, b1, s2_ml), ll_slope30 = loglik(b0, -30, s2_ml), ss_slope30 = sum((y-b0+30*x)^2),
  ll_at_msres = q$ll[2], ll_null = as.numeric(logLik(null)), lr = lr, lr_p = pchisq(lr, 1, lower.tail = FALSE),
  lad_b0 = best[2], lad_b1 = best[3], lad_sum = best[1], ols_abs_sum = sum(abs(resid(fit))),
  lad_ss = sum((y-best[2]-best[3]*x)^2),
  half_ms = tc*sqrt(ss/(n-2)/sxx), half_ml = tc*sqrt(s2_ml/sxx), se_ml = sqrt(s2_ml/sxx),
  z_half_ml = 1.96*sqrt(s2_ml/sxx))
writeLines(sprintf("%-14s %.6g", names(res), res), file.path(out, "numeric-results.txt"))
