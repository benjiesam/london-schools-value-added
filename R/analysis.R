# How much do London schools really differ?
# Multilevel value-added models and ranking uncertainty
#
# Run from the repository root:  Rscript R/analysis.R
# Outputs: figures/*.png, output/*.csv, output/results.txt

suppressPackageStartupMessages({
  library(lme4)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(patchwork)
})

set.seed(20261207)
dir.create("figures", showWarnings = FALSE)
dir.create("output", showWarnings = FALSE)
sink_file <- "output/results.txt"
cat("", file = sink_file)
say <- function(...) {
  txt <- paste0(...)
  cat(txt, "\n")
  cat(txt, "\n", file = sink_file, append = TRUE)
}

# ---------------------------------------------------------------- data ----
# The data ship with the CRAN package mlmRev (GPL >= 2). A CSV copy is kept in
# data/exam.csv so the script also runs without mlmRev installed.
if (requireNamespace("mlmRev", quietly = TRUE)) {
  data("Exam", package = "mlmRev")
} else {
  Exam <- read.csv("data/exam.csv", stringsAsFactors = TRUE)
  Exam$school <- factor(Exam$school)
}
Exam$sex <- relevel(factor(Exam$sex), ref = "F")
Exam$schgend <- factor(Exam$schgend, levels = c("mixed", "boys", "girls"))

n_j <- table(Exam$school)
say("Students: ", nrow(Exam), "; schools: ", nlevels(Exam$school))
say("Students per school: min ", min(n_j), ", median ", median(n_j),
    ", max ", max(n_j), "; schools with < 10 students: ", sum(n_j < 10))
say("Missing values: ", sum(is.na(Exam)))

# --------------------------------------------------------------- models ---
# ML fits for likelihood ratio tests of fixed effects and variance components
m0 <- lmer(normexam ~ 1 + (1 | school), Exam, REML = FALSE)
m1 <- lmer(normexam ~ standLRT + sex + (1 | school), Exam, REML = FALSE)
m2 <- lmer(normexam ~ standLRT + sex + (standLRT | school), Exam, REML = FALSE)
m3 <- lmer(normexam ~ standLRT + sex + schavg + schgend + (standLRT | school),
           Exam, REML = FALSE)

vc <- function(m) as.data.frame(VarCorr(m))
icc <- function(m) { v <- vc(m); v$vcov[1] / (v$vcov[1] + v$vcov[nrow(v)]) }

v0 <- vc(m0)
say("\n== Null model ==")
say(sprintf("Between-school variance %.4f, within-school variance %.4f, ICC = %.3f",
            v0$vcov[1], v0$vcov[2], icc(m0)))

v1 <- vc(m1)
say("\n== Random intercept with intake (standLRT) and sex ==")
say(sprintf("Between-school variance %.4f (%.1f%% reduction from null), residual %.4f (%.1f%% reduction)",
            v1$vcov[1], 100 * (1 - v1$vcov[1] / v0$vcov[1]),
            v1$vcov[2], 100 * (1 - v1$vcov[2] / v0$vcov[2])))
say(sprintf("Residual ICC = %.3f", icc(m1)))

# Random slope test: H0 puts the slope variance on the boundary, so the LRT
# statistic follows a 50:50 mixture of chi-square(1) and chi-square(2)
# (Self and Liang 1987; Stram and Lee 1994), not chi-square(2).
lrt_slope <- as.numeric(2 * (logLik(m2) - logLik(m1)))
p_naive <- pchisq(lrt_slope, 2, lower.tail = FALSE)
p_mix <- 0.5 * pchisq(lrt_slope, 1, lower.tail = FALSE) +
         0.5 * pchisq(lrt_slope, 2, lower.tail = FALSE)
v2 <- vc(m2)
say("\n== Random slope for intake ==")
say(sprintf("LRT = %.2f; naive chi2(2) p = %.2e; boundary-corrected mixture p = %.2e",
            lrt_slope, p_naive, p_mix))
say(sprintf("Intercept SD %.3f, slope SD %.3f, correlation %.3f, residual SD %.3f",
            v2$sdcor[1], v2$sdcor[2], v2$sdcor[3], v2$sdcor[4]))
b <- fixef(m2)["standLRT"]; s <- v2$sdcor[2]
say(sprintf("Fixed intake slope %.3f; 95%% of schools' slopes lie in roughly (%.3f, %.3f)",
            b, b - 1.96 * s, b + 1.96 * s))

# Contextual effect of school-mean intake, plus school gender composition
say("\n== Contextual model ==")
lrt_ctx <- anova(m2, m3)
say(sprintf("LRT adding schavg + schgend: chisq = %.2f on %d df, p = %.2e",
            lrt_ctx$Chisq[2], lrt_ctx$Df[2], lrt_ctx$`Pr(>Chisq)`[2]))
m3_reml <- update(m3, REML = TRUE)
ci3 <- confint(m3_reml, method = "Wald", parm = "beta_")
fx3 <- cbind(estimate = fixef(m3_reml), ci3)
print(round(fx3, 3))
capture.output(round(fx3, 3), file = sink_file, append = TRUE)
v3 <- vc(m3)
say(sprintf("Between-school intercept variance falls from %.4f (m2) to %.4f (m3): %.1f%% explained by composition",
            v2$vcov[1], v3$vcov[1], 100 * (1 - v3$vcov[1] / v2$vcov[1])))

# Parametric bootstrap check of the contextual effect (does not rely on Wald)
boot_ctx <- bootMer(m3_reml, function(f) fixef(f)["schavg"], nsim = 300,
                    type = "parametric", seed = 11)
say(sprintf("Parametric bootstrap 95%% CI for schavg (300 refits): (%.3f, %.3f)",
            quantile(boot_ctx$t, 0.025), quantile(boot_ctx$t, 0.975)))

# ------------------------------------------------------- value added -----
# "Type A" value added: school effects after adjusting for each student's own
# intake and sex (m2). This is the quantity league tables implicitly report.
va <- update(m2, REML = TRUE)
re <- ranef(va, condVar = TRUE)$school
pv <- attr(re, "postVar")               # 2 x 2 x J conditional covariances
J <- nrow(re)
schools <- data.frame(
  school = rownames(re),
  u0 = re[, 1], u1 = re[, 2],
  se0 = sqrt(pv[1, 1, ]),
  n = as.integer(n_j[rownames(re)])
)

# Raw (unshrunk) school effects: mean residual from the fixed part only
Exam$fixed_pred <- predict(va, re.form = NA)
raw <- Exam |> group_by(school) |>
  summarise(raw = mean(normexam - fixed_pred), .groups = "drop") |>
  mutate(school = as.character(school))
schools <- left_join(schools, raw, by = "school")
schools$shrink <- schools$u0 / schools$raw
say("\n== Shrinkage ==")
say(sprintf("Raw effect SD %.3f vs EB effect SD %.3f", sd(schools$raw), sd(schools$u0)))
say(sprintf("Median shrinkage factor (EB/raw) %.2f; for schools with < 20 students %.2f",
            median(schools$shrink[abs(schools$raw) > 0.02]),
            median(schools$shrink[schools$n < 20 & abs(schools$raw) > 0.02])))

# Interval for each school's effect, and how many exclude zero
schools$lo <- schools$u0 - 1.96 * schools$se0
schools$hi <- schools$u0 + 1.96 * schools$se0
say("\n== School effects at average intake ==")
say(sprintf("Schools whose 95%% interval excludes 0: %d of %d (above: %d, below: %d)",
            sum(schools$lo > 0 | schools$hi < 0), J,
            sum(schools$lo > 0), sum(schools$hi < 0)))

# ----------------------------------------------- rank uncertainty (A) ----
# Approximate posterior simulation (Goldstein and Spiegelhalter 1996):
# draw each school's effect from N(u_hat, conditional variance), rank, repeat.
S <- 10000
draws <- matrix(rnorm(S * J, schools$u0, schools$se0), nrow = S, byrow = TRUE)
ranks <- t(apply(-draws, 1, rank))      # rank 1 = highest value added
schools$rank <- rank(-schools$u0)
schools$rank_lo <- apply(ranks, 2, quantile, 0.025)
schools$rank_hi <- apply(ranks, 2, quantile, 0.975)
schools$p_top_q <- colMeans(ranks <= J / 4)
schools$p_bot_q <- colMeans(ranks > 3 * J / 4)
mid <- (J + 1) / 2
say("\n== Rank uncertainty: conditional-variance simulation (10,000 draws) ==")
say(sprintf("Median width of 95%% rank interval: %.0f places (out of %d)",
            median(schools$rank_hi - schools$rank_lo), J))
say(sprintf("Schools whose rank interval excludes the middle rank (%g): %d",
            mid, sum(schools$rank_hi < mid | schools$rank_lo > mid)))
say(sprintf("Schools certain (interval) to be in the top quarter: %d; bottom quarter: %d",
            sum(schools$rank_hi <= J / 4), sum(schools$rank_lo > 3 * J / 4)))
quarter <- function(r) findInterval(r, c(0.5, J / 4 + 0.5, J / 2 + 0.5, 3 * J / 4 + 0.5))
say(sprintf("Schools whose 95%% rank interval spans more than one quarter of the table: %d of %d",
            sum(quarter(schools$rank_lo) != quarter(schools$rank_hi)), J))
say(sprintf("Schools with >= 90%% probability of being in the top quarter: %d; bottom quarter: %d",
            sum(schools$p_top_q >= 0.9), sum(schools$p_bot_q >= 0.9)))

# ----------------------------------------------- rank uncertainty (B) ----
# Parametric bootstrap conditional on the estimated school effects:
# simulate new exam scores with use.u = TRUE, refit, re-rank. This adds the
# uncertainty in the fixed effects and variance components that (A) ignores.
B <- 500
boot_rank <- bootMer(va, function(f) rank(-ranef(f)$school[, 1]),
                     nsim = B, type = "parametric", use.u = TRUE, seed = 12)
schools$brank_lo <- apply(boot_rank$t, 2, quantile, 0.025)
schools$brank_hi <- apply(boot_rank$t, 2, quantile, 0.975)
say("\n== Rank uncertainty: parametric bootstrap (500 refits, use.u = TRUE) ==")
say(sprintf("Failed refits: %d", sum(!is.finite(boot_rank$t[, 1]))))
say(sprintf("Median width of 95%% rank interval: %.0f places",
            median(schools$brank_hi - schools$brank_lo)))
say(sprintf("Schools whose bootstrap rank interval excludes rank %g: %d",
            mid, sum(schools$brank_hi < mid | schools$brank_lo > mid)))
say(sprintf("Correlation of interval widths, method A vs B: %.2f",
            cor(schools$rank_hi - schools$rank_lo, schools$brank_hi - schools$brank_lo)))

# --------------------------------- does the ranking depend on intake? -----
# With random slopes, a school's value added is u0 + u1 * standLRT.
lrt_q <- quantile(Exam$standLRT, c(0.1, 0.9))
schools$va_low <- schools$u0 + schools$u1 * lrt_q[1]
schools$va_high <- schools$u0 + schools$u1 * lrt_q[2]
schools$rank_low <- rank(-schools$va_low)
schools$rank_high <- rank(-schools$va_high)
say(sprintf("SD of school effects for a low-intake student %.3f, high-intake student %.3f",
            sd(schools$va_low), sd(schools$va_high)))
rho <- cor(schools$rank_low, schools$rank_high, method = "spearman")
say("\n== Value added for low versus high intake students ==")
say(sprintf("standLRT 10th percentile %.2f, 90th percentile %.2f", lrt_q[1], lrt_q[2]))
say(sprintf("Spearman correlation of school ranks at low vs high intake: %.2f", rho))
say(sprintf("Schools moving 15 or more places: %d of %d; largest move %d places",
            sum(abs(schools$rank_low - schools$rank_high) >= 15), J,
            max(abs(schools$rank_low - schools$rank_high))))

# Type A vs Type B (contextualised) rankings
re3 <- ranef(m3_reml)$school
schools$rank_ctx <- rank(-re3[schools$school, 1])
say(sprintf("Spearman correlation, ranks with vs without school composition (m3 vs m2): %.2f",
            cor(schools$rank, schools$rank_ctx, method = "spearman")))
say(sprintf("Schools moving 10 or more places when composition is adjusted for: %d",
            sum(abs(schools$rank - schools$rank_ctx) >= 10)))

write.csv(schools, "output/school_effects.csv", row.names = FALSE)

# ------------------------------------------------------- diagnostics -----
say("\n== Diagnostics ==")
say(sprintf("Singular fit, value-added model: %s", isSingular(va)))
say(sprintf("Level-1 residual skewness %.3f, excess kurtosis %.3f",
            mean(scale(residuals(va))^3), mean(scale(residuals(va))^4) - 3))
say(sprintf("Shapiro-Wilk on school intercepts: W = %.3f, p = %.3f",
            shapiro.test(schools$u0)$statistic, shapiro.test(schools$u0)$p.value))

# ------------------------------------------------------------ figures -----
ink <- "#191919"; ink2 <- "#666666"; grid_col <- "#e6e6e6"
blue <- "#257de0"; orange <- "#f47230"; grey_mark <- "#b3b3b3"
theme_set(
  theme_minimal(base_size = 11) +
    theme(text = element_text(colour = ink),
          axis.text = element_text(colour = ink2),
          panel.grid.minor = element_blank(),
          panel.grid.major = element_line(colour = grid_col, linewidth = 0.3),
          plot.title = element_text(face = "bold", size = 12),
          plot.subtitle = element_text(colour = ink2, size = 9.5),
          plot.caption = element_text(colour = ink2, size = 8),
          plot.background = element_rect(fill = "white", colour = NA))
)

# Fig 1: school-specific intake slopes
grid_lrt <- seq(-2.5, 2.5, length.out = 2)
lines_df <- expand.grid(school = schools$school, standLRT = grid_lrt) |>
  left_join(schools[, c("school", "u0", "u1")], by = "school") |>
  mutate(pred = fixef(va)[1] + u0 + (fixef(va)["standLRT"] + u1) * standLRT)
avg_df <- data.frame(standLRT = grid_lrt,
                     pred = fixef(va)[1] + fixef(va)["standLRT"] * grid_lrt)
p1 <- ggplot(lines_df, aes(standLRT, pred, group = school)) +
  geom_line(colour = grey_mark, linewidth = 0.4, alpha = 0.8) +
  geom_line(data = avg_df, aes(group = NULL), colour = blue, linewidth = 1.2) +
  labs(title = "Schools differ more for high-intake students than low-intake ones",
       subtitle = sprintf("Predicted exam score (girls) by intake score for each of %d schools; blue line is the average school.\nIntercept SD %.2f, slope SD %.2f, intercept-slope correlation %.2f.",
                          J, v2$sdcor[1], v2$sdcor[2], v2$sdcor[3]),
       x = "Standardised London Reading Test at intake", y = "Predicted normalised exam score",
       caption = "Random intercept and slope model, REML. Data: mlmRev::Exam.")
ggsave("figures/fig1_school_slopes.png", p1, width = 7.5, height = 5, dpi = 200)

# Fig 2: shrinkage
p2 <- ggplot(schools, aes(raw, u0, size = n)) +
  geom_abline(slope = 1, intercept = 0, colour = ink2, linetype = "dashed", linewidth = 0.4) +
  geom_hline(yintercept = 0, colour = grid_col) +
  geom_point(colour = blue, alpha = 0.75, stroke = 0) +
  scale_size_area(max_size = 7, name = "Students") +
  coord_equal() +
  labs(title = "Empirical Bayes pulls small schools hardest toward the average",
       subtitle = "Each point is a school. Dashed line: no shrinkage.",
       x = "Raw school effect (mean residual from fixed part)",
       y = "Empirical Bayes school effect")
ggsave("figures/fig2_shrinkage.png", p2, width = 6.5, height = 6, dpi = 200)

# Fig 3: caterpillar of ranks with both interval types
cat_df <- schools |> arrange(rank) |> mutate(pos = row_number())
p3 <- ggplot(cat_df, aes(y = pos)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = 0.5, ymax = J / 4 + 0.5,
           fill = "#eef4fc") +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = 3 * J / 4 + 0.5, ymax = J + 0.5,
           fill = "#fdf0e9") +
  geom_vline(xintercept = mid, colour = ink2, linetype = "dashed", linewidth = 0.4) +
  geom_segment(aes(x = brank_lo, xend = brank_hi, yend = pos),
               colour = orange, linewidth = 0.6, alpha = 0.7,
               position = position_nudge(y = 0.25)) +
  geom_segment(aes(x = rank_lo, xend = rank_hi, yend = pos),
               colour = blue, linewidth = 0.6, position = position_nudge(y = -0.15)) +
  geom_point(aes(x = rank), colour = ink, size = 1.1) +
  scale_y_reverse(breaks = c(1, 17, 33, 49, 65)) +
  scale_x_continuous(breaks = c(1, 17, 33, 49, 65)) +
  labs(title = "Most school ranks are compatible with a large part of the league table",
       subtitle = "95% rank intervals. Blue: conditional-variance simulation. Orange: parametric bootstrap.\nShaded bands: top and bottom quarter. Dashed line: middle rank.",
       x = "Rank (1 = highest value added)", y = "Schools ordered by estimated rank")
ggsave("figures/fig3_rank_caterpillar.png", p3, width = 7, height = 8.5, dpi = 200)

# Fig 4: rank at low vs high intake
p4 <- ggplot(schools, aes(rank_low, rank_high)) +
  geom_abline(slope = 1, intercept = 0, colour = ink2, linetype = "dashed", linewidth = 0.4) +
  geom_point(colour = blue, size = 2, alpha = 0.8) +
  scale_x_continuous(breaks = c(1, 17, 33, 49, 65)) +
  scale_y_continuous(breaks = c(1, 17, 33, 49, 65)) +
  coord_equal() +
  labs(title = "Which students you ask about changes the league table",
       subtitle = sprintf("School rank for a student at the 10th vs 90th percentile of intake.\nSpearman correlation %.2f.", rho),
       x = "Rank for low-intake students", y = "Rank for high-intake students")
ggsave("figures/fig4_rank_by_intake.png", p4, width = 6, height = 6, dpi = 200)

# Fig 5: diagnostics
qq_df <- function(x) data.frame(theo = qnorm(ppoints(length(x))), obs = sort(scale(x)[, 1]))
d1 <- ggplot(qq_df(residuals(va)), aes(theo, obs)) +
  geom_abline(colour = ink2, linetype = "dashed") +
  geom_point(colour = blue, size = 0.5, alpha = 0.5) +
  labs(title = "Student-level residuals", x = "Normal quantile", y = "Standardised residual")
d2 <- ggplot(qq_df(schools$u0), aes(theo, obs)) +
  geom_abline(colour = ink2, linetype = "dashed") +
  geom_point(colour = blue, size = 1.5) +
  labs(title = "School intercepts", x = "Normal quantile", y = "Standardised EB effect")
d3 <- ggplot(data.frame(f = fitted(va), r = residuals(va)), aes(f, r)) +
  geom_hline(yintercept = 0, colour = ink2) +
  geom_point(colour = blue, size = 0.5, alpha = 0.3) +
  labs(title = "Residuals vs fitted", x = "Fitted", y = "Residual")
ggsave("figures/fig5_diagnostics.png", d1 + d2 + d3, width = 10, height = 3.6, dpi = 200)

writeLines(capture.output(sessionInfo()), "output/sessionInfo.txt")
say("\nDone.")
