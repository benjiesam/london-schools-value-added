# How much do London schools really differ?

**Multilevel value-added models and the uncertainty in school league tables**

School league tables rank schools by how much progress their students make. This project asks two questions of a classic inner London dataset:

1. After adjusting for what students could already do when they arrived, how much of the variation in exam results lies *between* schools?
2. Given that variation and the sampling noise around it, can we actually tell most schools apart, or is a league table mostly ranking noise?

## Data

`Exam` from the CRAN package [mlmRev](https://cran.r-project.org/package=mlmRev) (version 1.0.8, licence GPL ≥ 2): exam scores of **4,059 students in 65 inner London schools**, originally analysed by Goldstein, Rasbash et al. (1993), *A multilevel analysis of school examination results*, Oxford Review of Education 19, 425–433. The original source is the Centre for Multilevel Modelling, University of Bristol.

| Variable | Meaning |
|---|---|
| `normexam` | Normalised exam score at age 16 (outcome) |
| `standLRT` | Standardised London Reading Test score at intake, age 11 |
| `sex` | Student sex |
| `schavg` | School mean intake score |
| `schgend` | School gender composition (mixed, boys, girls) |

A copy of the data is in `data/exam.csv`, redistributed under the GPL of the source package. The script loads it from `mlmRev` when that package is installed and falls back to the CSV otherwise. There are no missing values. School sizes range from 2 to 198 students (median 60), and two schools have fewer than 10.

## Methods

All models are linear mixed models fitted with `lme4`.

| Model | Fixed part | School-level random part |
|---|---|---|
| m0 | intercept | intercept |
| m1 | intake + sex | intercept |
| m2 (value-added) | intake + sex | intercept + intake slope |
| m3 (contextual) | intake + sex + school mean intake + school gender | intercept + intake slope |

* **Variance components.** Intraclass correlations from m0 and m1.
* **Random slope test.** Likelihood ratio test of m2 against m1. The null value of the slope variance sits on the boundary of the parameter space, so the reference distribution is a 50:50 mixture of χ²(1) and χ²(2) (Self and Liang 1987; Stram and Lee 1994), not the naive χ²(2).
* **Contextual effect.** Does a school's average intake matter beyond a student's own intake? Tested by a likelihood ratio test and a 300-refit parametric bootstrap interval.
* **Value added.** Empirical Bayes (BLUP) school intercepts from m2 fitted by REML, compared with raw mean residuals to show shrinkage.
* **Rank uncertainty, two ways.**
  A. Conditional-variance simulation (Goldstein and Spiegelhalter 1996): 10,000 draws of every school effect from its conditional distribution, ranked each time.
  B. Parametric bootstrap conditional on the estimated school effects (`bootMer`, `use.u = TRUE`, 500 refits). This also propagates uncertainty in the fixed effects and variance components.
* **Does the ranking depend on which student you ask about?** Because slopes vary, a school's value added is `u0 + u1 × intake`. Rankings are compared at the 10th and 90th percentiles of intake.
* **Diagnostics.** Residual and random-effect normal QQ plots, residuals against fitted values, and a singular-fit check.

## Key results

All numbers below are printed by the script to `output/results.txt`.

**Between-school variation is real but modest.** In the null model, 16.6% of exam-score variance lies between schools (ICC 0.166). Adjusting for intake and sex removes 47.8% of the between-school variance and 33.7% of the within-school variance, leaving a residual ICC of 0.135.

**Schools differ in how steeply results rise with intake.** Adding a random slope improves fit substantially (LRT 42.6, boundary-corrected p = 3.1 × 10⁻¹⁰). The average intake slope is 0.553 with a school-level SD of 0.121, so about 95% of schools have slopes between 0.32 and 0.79. Intercepts and slopes correlate at 0.53: schools that do well for average students tend to do even better for high-intake ones. The SD of school effects is 0.22 for a student at the 10th percentile of intake but 0.37 at the 90th.

![School-specific regression lines](figures/fig1_school_slopes.png)

**School composition matters beyond a student's own intake.** Holding a student's own intake fixed, a one-unit higher school mean intake predicts a 0.27 higher exam score (Wald 95% CI 0.07 to 0.46; parametric bootstrap 0.07 to 0.48). Adding school mean intake and school gender composition improves fit (χ² = 12.3 on 3 df, p = 0.006) and explains 24% of the remaining between-school intercept variance. Girls' schools score 0.16 higher than mixed schools (CI 0.01 to 0.32); the boys' school difference, 0.19, has an interval that just includes zero (−0.002 to 0.38).

**Shrinkage is strongest exactly where raw league tables mislead most.** The SD of raw school effects is 0.33 against 0.28 after empirical Bayes shrinkage. The median school keeps 88% of its raw effect, while schools with fewer than 20 students keep only 39%.

![Shrinkage](figures/fig2_shrinkage.png)

**Most schools cannot be ranked with confidence.**

| Rank uncertainty summary | Simulation (A) | Bootstrap (B) |
|---|---|---|
| Median width of 95% rank interval (out of 65) | 26 places | 28 places |
| Schools whose interval excludes the middle rank (33) | 28 | 28 |

Interval widths from the two methods correlate at 0.96. Only 30 of 65 schools have a value-added interval that excludes zero (15 above, 15 below). Only 8 schools are confidently in the top quarter and 5 in the bottom quarter by the interval criterion. With a looser rule of at least 90% probability, the counts are 9 and 8. For 52 of the 65 schools, the 95% rank interval spans more than one quarter of the table. No school in the middle half has an interval confined to a single quarter.

![Rank caterpillar plot](figures/fig3_rank_caterpillar.png)

**The league table depends on which students you ask about.** Ranking schools by value added for a low-intake student versus a high-intake student gives a Spearman correlation of only 0.75. 21 schools move 15 or more places, and one moves 31 places. Adjusting for school composition (m3 versus m2) changes the ranking less (Spearman 0.90), but 16 schools still move 10 or more places.

![Rank by intake](figures/fig4_rank_by_intake.png)

**Diagnostics.** The value-added model is not singular. Student residuals are close to normal (skewness −0.15, excess kurtosis 0.15), and a Shapiro-Wilk test on the 65 school intercepts does not reject normality (W = 0.983, p = 0.50).

![Diagnostics](figures/fig5_diagnostics.png)

## Limitations

* **Old, single-cohort data.** The data come from inner London schools analysed in the early 1990s. The results illustrate methods and the size of ranking uncertainty; they say nothing about these schools today.
* **Value added is not a causal school effect.** The models adjust for intake score and sex only. Unmeasured student characteristics such as prior attainment in other subjects, family background or selection into schools could load onto the school effects. The contextual coefficient for school mean intake is particularly hard to interpret causally, because it mixes peer effects with selection and school resources.
* **Discrete scores.** Both `normexam` and `standLRT` take only about 70 distinct values, which produces the diagonal banding in the residuals versus fitted plot. A Gaussian model is a reasonable approximation but not exact.
* **Rank intervals are approximate.** Method A treats the fixed effects and variance components as known and ignores correlation between estimated school effects. Method B conditions on the estimated effects. A fully Bayesian model would integrate over all of these. Here the two methods agree closely, which suggests the conclusions are not sensitive to that choice.
* **Small schools.** Two schools have fewer than 10 students. Their estimates are heavily shrunk and their rank intervals are very wide (one spans ranks 5 to 63), which is the correct behaviour but means they carry little information.
* **Single outcome.** One normalised exam score can't capture everything a school does.

## Reproduce

```bash
# R 4.3.3; package versions are recorded in renv.lock
Rscript -e 'renv::restore()'   # optional
Rscript R/analysis.R           # about 40 seconds
```

The script writes the figures to `figures/`, the school-level estimates to `output/school_effects.csv`, the printed results to `output/results.txt`, and the session information to `output/sessionInfo.txt`. Random seeds are fixed.

## Repository layout

```
R/analysis.R              full analysis
data/exam.csv             mlmRev::Exam (GPL >= 2)
figures/                  five figures used above
output/results.txt        every number quoted in this README
output/school_effects.csv EB effects, rank intervals, low/high intake ranks per school
renv.lock                 package versions
```

## References

* Goldstein, H., Rasbash, J., et al. (1993). A multilevel analysis of school examination results. *Oxford Review of Education*, 19, 425–433.
* Goldstein, H. and Spiegelhalter, D. J. (1996). League tables and their limitations: statistical issues in comparisons of institutional performance. *JRSS A*, 159(3), 385–443.
* Self, S. G. and Liang, K.-Y. (1987). Asymptotic properties of maximum likelihood estimators and likelihood ratio tests under nonstandard conditions. *JASA*, 82, 605–610.
* Stram, D. O. and Lee, J. W. (1994). Variance components testing in the longitudinal mixed effects model. *Biometrics*, 50, 1171–1177.
* Bates, D., Mächler, M., Bolker, B. and Walker, S. (2015). Fitting linear mixed-effects models using lme4. *Journal of Statistical Software*, 67(1).

## Licence

Code: MIT. Data: GPL ≥ 2, as distributed in the mlmRev package.

## AI use

I used AI coding tools (Claude, by Anthropic) to write much of the R code and this README, and I checked each result against the data myself.
