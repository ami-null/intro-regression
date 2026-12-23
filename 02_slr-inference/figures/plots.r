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
      axis.text = element_text(size = 9)
    )
}

# Run with Rscript from the repository, lecture or figures directory.
dirs <- c("02_slr-inference/figures", "figures", ".")
out <- dirs[file.exists(file.path(dirs, "plots.r"))][1]
stopifnot(!is.na(out))
blue <- "#2b5c8f"
orange <- "#d95f02"
teal <- "#1b9e77"
purple <- "#7570b3"
grey <- "#636363"
axes <- labs(x = "Propellant age (weeks)", y = "Shear strength (psi)")
names(rocket) <- c("age", "strength")
x <- rocket$age
y <- rocket$strength
xb <- mean(x)
yb <- mean(y)
sxx <- sum((x-xb)^2)
sxy <- sum((x-xb)*(y-yb))
fit <- lm(strength ~ age, rocket)
centred <- lm(strength ~ I(age - xb), rocket)
a <- anova(fit)
sm <- summary(fit)
s <- sigma(fit)
n <- nrow(rocket)
df <- df.residual(fit)
r2 <- sm$r.squared
intervals <- function(age) {
  new <- data.frame(age)
  ci <- predict(fit, new, interval = "confidence")
  pi <- predict(fit, new, interval = "prediction")
  data.frame(age, estimate = ci[,1], mean_lo = ci[,2], mean_hi = ci[,3],
             new_lo = pi[,2], new_hi = pi[,3])
}
ten <- intervals(10)
bands <- intervals(seq(min(x), max(x), length.out = 301))
stopifnot(isTRUE(all.equal(unname(fitted(fit)), unname(fitted(centred)))),
          abs(a[1,4] - sm$coefficients[2,3]^2) < 1e-9,
          abs(r2 - cor(x,y)^2) < 1e-12,
          abs(sum(a[,2]) - sum((y-yb)^2)) < 1e-7,
          abs(ten$mean_hi - ten$estimate -
                qt(.975,df)*s*sqrt(1/n+(10-xb)^2/sxx)) < 1e-9)

# Fitted line from Lecture 1, redrawn on a canvas close to its size on the slide
fitted_line <- ggplot(rocket, aes(age, strength)) +
  geom_point(colour = teal, size = 1.5) +
  geom_line(aes(y = fitted(fit)), colour = orange, linewidth = .8) +
  axes + theme_lecture()

# Comparing nested models on identical scales
models <- rbind(transform(rocket, model = "Mean only", estimate = yb),
                transform(rocket, model = "With age", estimate = fitted(fit)))
comparison <- ggplot(models, aes(age, strength)) +
  geom_segment(aes(xend = age, yend = estimate), colour = grey, linewidth = .45) +
  geom_line(aes(y = estimate), colour = orange, linewidth = .85) +
  geom_point(colour = blue, size = 1.9) +
  facet_wrap(~model) + axes + theme_lecture()

# Zoom in on observation 19, for which both contributions are positive.
i <- which.min(x)
yi <- y[i]
fi <- fitted(fit)[[i]]
parts <- data.frame(term = c("Total", "Regression", "Residual"),
                    start = c(yb, yb, fi), end = c(yi, fi, yi))
parts$psi <- parts$end - parts$start
parts$pos <- c(1, 2, 2)
levels_y <- c(yb, fi, yi)
decomposition <- ggplot(parts) +
  geom_hline(yintercept = levels_y, colour = "grey70", linetype = 2) +
  geom_segment(aes(x = pos, xend = pos, y = start, yend = end, colour = term),
               linewidth = 1, arrow = grid::arrow(ends = "both", length = unit(2,"mm"))) +
  geom_text(aes(x = pos+.06, y = (start+end)/2,
                label = sprintf("%s\n%.2f psi",term,psi), colour = term),
            hjust = 0, size = 3.5) +
  scale_colour_manual(values = c(Total = blue, Regression = teal, Residual = orange),
                      guide = "none") +
  scale_y_continuous(breaks = levels_y, labels = sprintf("%s   %.2f",
                     c("Mean", "Fitted", "Observed"), levels_y)) +
  scale_x_continuous(limits = c(.9,2.65), breaks = NULL) +
  labs(x = "Batch 19 at 2 weeks", y = "Shear strength (psi)") + theme_lecture()

# Pointwise intervals with nested crossbars at week 10
bands_plot <- ggplot(bands, aes(age, estimate)) +
  geom_ribbon(aes(ymin = new_lo, ymax = new_hi, fill = "One new batch"), alpha = .22) +
  geom_ribbon(aes(ymin = mean_lo, ymax = mean_hi, fill = "Mean strength"), alpha = .55) +
  geom_vline(xintercept = xb, linetype = 2, colour = grey) +
  annotate("text", x = xb+.4, y = 2790, label = "Mean age", hjust = 0, size = 3) +
  geom_line(colour = blue, linewidth = .8) +
  geom_point(data = rocket, aes(y = strength), size = 1.55, colour = blue) +
  geom_errorbar(data = ten, aes(ymin = new_lo, ymax = new_hi), width = .9,
                colour = purple, linewidth = .8) +
  geom_errorbar(data = ten, aes(ymin = mean_lo, ymax = mean_hi), width = .9,
                colour = orange, linewidth = 1.1) +
  scale_fill_manual("95% intervals", values = c("One new batch" = purple,
                                                "Mean strength" = orange)) +
  axes + theme_lecture() + theme(legend.position = "right")

# Same fitted line and physical range, with different choices of origin
origin <- data.frame(label = c("Age", "Age minus mean age"), offset = c(0, xb),
                     intercept = c(coef(fit)[[1]], yb))
both <- merge(rocket, origin)
both$weeks <- both$age - both$offset
both$estimate <- predict(fit, both)
centres <- ggplot(both, aes(weeks, strength)) +
  geom_vline(xintercept = 0, colour = grey, linetype = 2) +
  geom_line(aes(y = estimate), colour = blue, linewidth = .8) +
  geom_segment(data = origin[1,], aes(x = 0, xend = min(x), y = intercept,
               yend = fi), colour = blue, linetype = 2) +
  geom_point(colour = blue, size = 1.7) +
  geom_point(data = origin, aes(x = 0, y = intercept), colour = orange, size = 3) +
  facet_wrap(~label, scales = "free_x") +
  labs(x = "Weeks from the chosen origin", y = "Shear strength (psi)") + theme_lecture()


# Hypothetical designs. Hold n, mean age and error SD fixed.
design <- do.call(rbind, lapply(c(.5,1), function(k) {
  se <- s / (k * sqrt(sxx))
  b <- seq(-60,-14,length.out = 401)
  data.frame(scale = k, Sxx = k^2*sxx, SE = se, slope = b,
             density = dnorm(b, coef(fit)[[2]], se),
             design = sprintf("%s spread (SE %.2f)", if(k==1) "Original" else "Half", se))
}))
spread <- ggplot(design, aes(slope, density, colour = design, fill = design)) +
  geom_area(position = "identity", alpha = .12, colour = NA) +
  geom_line(linewidth = .9) +
  scale_colour_manual(values = c(orange, blue), aesthetics = c("colour","fill")) +
  labs(x = "Estimated slope (psi per week)", y = "Probability density",
       colour = NULL, fill = NULL, caption = "Normal model with 20 batches and fixed error SD") +
  theme_lecture() + theme(legend.position = "bottom")

# Construct samples with the same fitted line and exactly the same R-squared.
# Orthogonal noise leaves the fitted slope unchanged.
set.seed(42)
make_sample <- function(N, target = .05) {
  u <- seq(0, 10, length.out = N)
  noise <- residuals(lm(rnorm(N) ~ u))
  signal <- .25 * (u - 5)
  v <- 5 + signal + noise * sqrt(sum(signal^2)*(1-target)/(target*sum(noise^2)))
  model <- lm(v ~ u)
  stats <- summary(model)
  F0 <- unname(stats$fstatistic[1])
  p <- stats$coefficients[2,4]
  stopifnot(abs(stats$r.squared-target) < 1e-12,
            abs(F0-(N-2)*target/(1-target)) < 1e-10)
  panel <- sprintf("n = %d     R\u00b2 = %.2f\nF = %.3f     p = %.4f", N, stats$r.squared, F0, p)
  list(points = data.frame(u, v, line = fitted(model), panel),
       results = data.frame(N, R2 = stats$r.squared, F0, p, reject = p < .05))
}
samples <- lapply(c(20, 200), make_sample)
sample_data <- do.call(rbind, lapply(samples, function(z) z$points))
sample_results <- do.call(rbind, lapply(samples, function(z) z$results))
sample_data$panel <- factor(sample_data$panel, levels = unique(sample_data$panel))
significance <- ggplot(sample_data, aes(u, v)) +
  geom_point(colour = blue, size = 1.65, alpha = .78) +
  geom_line(aes(y = line), colour = orange, linewidth = .95) +
  facet_wrap(~panel) +
  labs(x = "Predictor", y = "Response", caption = "Simulated data") +
  theme_lecture() +
  scale_x_continuous(breaks = c(0, 5, 10)) +
  theme(strip.text = element_text(size = 15, face = "bold", lineheight = 1.05),
        axis.text = element_text(size = 13), axis.title = element_text(size = 14),
        plot.caption = element_text(size = 12))

plots <- list("fig-fitted-line" = fitted_line,
              "fig-model-comparison" = comparison, "fig-decomposition" = decomposition,
              "fig-ci-pi-band" = bands_plot, "fig-centring" = centres,
              "fig-slope-precision" = spread, "fig-significance" = significance)
# Canvas sizes in inches. A smaller canvas gives larger text on the slide.
sizes <- list("fig-fitted-line" = c(5, 2.2), "fig-centring" = c(5.6, 2.4),
              "fig-ci-pi-band" = c(5.8, 2.5), "fig-model-comparison" = c(4.4, 2.4),
              "fig-decomposition" = c(3.6, 2.6))
for (key in names(plots)) {
  size <- if(is.null(sizes[[key]])) c(6.6, 3.6) else sizes[[key]]
  ggsave(file.path(out,paste0(key,".pdf")), plots[[key]], device = cairo_pdf,
         width = size[1], height = size[2], bg = "transparent")
}

# Numerical checks and slide-ready source values
options(digits = 10, width = 110, scipen = 5)
tests <- function(b, se, null, df) {
  t <- (b-null)/se
  data.frame(estimate=b, SE=se, null, df, t, p=2*pt(-abs(t),df),
             lower=b-qt(.975,df)*se, upper=b+qt(.975,df)*se)
}
results <- capture.output({
  cat("ROCKET PROPELLANT   |   age in weeks, strength in psi, 95% intervals\n")
  print(c(n=n, xbar=xb, ybar=yb, Sxx=sxx, Sxy=sxy, SST=sum((y-yb)^2),
          r=cor(x,y), R2=r2, MSE=s^2, tcrit=qt(.975,df), Fcrit=qf(.95,1,df)))
  print(sm)
  print(confint(fit))
  print(a)
  cat("\nSlope tests\n")
  print(tests(coef(fit)[[2]],s/sqrt(sxx),c(0,-25,-35,-40,-50),df))
  cat("\nCentred age\n")
  print(coef(summary(centred)))
  print(confint(centred))
  cat("\nBatch 19 at age 2\n")
  print(parts[1:4])
  cat("\nPointwise intervals and standard errors\n")
  pred <- intervals(c(2,10,xb,25))
  h <- 1/n + (pred$age-xb)^2/sxx
  print(data.frame(pred,h,mean_SE=s*sqrt(h),prediction_SE=s*sqrt(1+h)))
  cat("\nHypothetical designs using the fitted parameters as population values\n")
  print(unique(design[1:3]))
  cat("\nFixed R-squared of 0.05 (simulated samples, alpha = 0.05)\n")
  print(sample_results)
  cat("\nExample 1   House prices in thousands per square foot\n")
  print(tests(.11,.02,c(0,.15),20))
  cat("\nExample 2   Partial ANOVA\n")
  print(c(SSR=120,SSE=40,MSE=40/15,F0=120/(40/15),p=pf(45,1,15,lower.tail=FALSE),
          R2=120/160,r=sqrt(120/160)))
  cat("\nExample 3   Negative slope\n")
  print(c(F0=(-4)^2,SE=-2.4/(-4),p=pf(16,1,25,lower.tail=FALSE),R2=16/41,r=-sqrt(16/41)))
  cat("\nExample 4   Used cars in thousands\n")
  print(tests(18.5,sqrt(2.5*(1/12+25/100)),20,10))
  cat("\nExamples 5 and 6   Exam scores\n")
  hours <- c(5,8)
  score <- 170/3 + 8/3*hours
  leverage <- .1 + (hours-5)^2/60
  ci <- qt(.975,8)*6*sqrt(leverage)
  pi <- qt(.975,8)*6*sqrt(1+leverage)
  print(data.frame(hours,score,ci,pi,mean_lo=score-ci,mean_hi=score+ci,
                   new_lo=score-pi,new_hi=score+pi))
  print(c(limiting_PI_half_width=qnorm(.975)*6))
})
writeLines(trimws(results, which = "right"),file.path(out,"numeric-results.txt"))
