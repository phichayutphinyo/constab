## =============================================================================
## simulate_cohort.R
##
## Builds data.RData, an EXAMPLE cohort, so that this repository can be run by
## anyone without any access to patient data.
##
## WHAT IT IS FOR
##   Checking that the code runs, that every path through it is exercised, and
##   that the pipeline produces output of the right shape. It answers the
##   question "does this code work", not "are the numbers in the article right".
##   For the second question, request the study cohort from the corresponding
##   author of the article.
##
## WHAT IT IS BUILT FROM
##   Summary statistics that describe the study cohort: its size, the outcome
##   prevalence, and the mean, standard deviation and range of each of the six
##   predictors. These are the ordinary contents of a baseline characteristics
##   table. No patient record, and no file derived from one, is read by this
##   script. It needs no input at all and will run on a bare machine.
##
## WHAT IT IS NOT
##   Not a synthetic twin of the study cohort. The correlation structure below
##   is a plausible clinical guess written down in the open, not the cohort's.
##   The outcome model is likewise invented, tuned only so that discrimination
##   lands near the 0.70 the study assumed for its sample size calculation.
##   Results obtained from this cohort will not match the study and are not
##   meant to.
##
## USAGE
##   Rscript R/simulate_cohort.R                 # writes data.RData in the root
##   The cohort it writes has the outcome first, named `admit`, then the six
##   predictors, and exactly 19,418 rows, because the harness asserts all three.
## =============================================================================

set.seed(20260811)

## The harness also asserts nrow(data) == 19418. That number is fixed in
## run_one_task.R and is not read from anywhere, so a
## cohort of any other size stops the run. The default here matches it.
N <- as.integer(Sys.getenv("CONSTAB_EXAMPLE_N", "19418"))
if (N != 19418) {
  warning("run_one_task.R asserts nrow(data) == 19418. ",
          "A cohort of ", N, " rows will stop the fitting stage. Use this ",
          "only for testing the generator itself.")
}
TARGET_PREVALENCE <- 0.403

## ---- the cohort summary statistics ------------------------------------------
## `digits` records the resolution each variable is recorded at, which matters:
## several methods here place knots or cut-points at quantiles, and a variable
## with few distinct values is what makes that awkward. An example cohort that
## was too smooth would hide the very code paths this file exists to exercise.
MARGINS <- data.frame(
  var    = c("age", "map",  "pr",  "rr",  "spo2", "temp"),
  mean   = c(49.59, 98.01, 90.07, 20.28, 97.46, 36.73),
  sd     = c(21.96, 17.25, 19.07,  3.41,  3.30,  0.83),
  min    = c(  1.0,  27.0,  26.0,   2.0,  18.0, 34.1),
  max    = c(105.0, 159.0, 219.0,  66.0, 100.0, 42.0),
  skew   = c( 0.00,  0.15,  0.55,  1.20, -2.20, 1.10),
  digits = c(    0,     0,     0,     0,     0,    1),
  stringsAsFactors = FALSE
)

## ---- an openly invented correlation structure ------------------------------
## Signs follow ordinary physiology: pulse and respiratory rate rise together,
## both rise as saturation falls, temperature tracks pulse. Magnitudes are
## deliberately modest. Nothing here was estimated from the study cohort.
RHO <- matrix(c(
  #        age    map     pr     rr   spo2   temp
           1.00,  0.28, -0.05,  0.02, -0.10, -0.05,   # age
           0.28,  1.00,  0.05, -0.02,  0.02,  0.00,   # map
          -0.05,  0.05,  1.00,  0.35, -0.22,  0.30,   # pr
           0.02, -0.02,  0.35,  1.00, -0.30,  0.12,   # rr
          -0.10,  0.02, -0.22, -0.30,  1.00, -0.08,   # spo2
          -0.05,  0.00,  0.30,  0.12, -0.08,  1.00),  # temp
  nrow = 6, byrow = TRUE,
  dimnames = list(MARGINS$var, MARGINS$var))

stopifnot(isSymmetric(RHO), all(eigen(RHO, only.values = TRUE)$values > 0))

## ---- draw ------------------------------------------------------------------
Z <- matrix(rnorm(N * 6), nrow = N) %*% chol(RHO)
colnames(Z) <- MARGINS$var

## A sinh-arcsinh tilt turns a normal into a skewed variable while leaving it
## easy to rescale back onto the target mean and standard deviation.
tilt <- function(z, skew) {
  if (abs(skew) < 1e-8) return(z)
  sinh(asinh(z) + skew)
}

data <- as.data.frame(lapply(seq_len(nrow(MARGINS)), function(k) {
  m <- MARGINS[k, ]
  x <- tilt(Z[, m$var], m$skew)
  x <- (x - mean(x)) / stats::sd(x)          # back to standard scale
  x <- m$mean + m$sd * x                     # onto the target moments
  x <- pmin(pmax(x, m$min), m$max)           # inside the recorded range
  round(x, m$digits)
}))
names(data) <- MARGINS$var

## ---- outcome ---------------------------------------------------------------
## A deliberately simple risk model: four linear terms, one V-shaped term in
## temperature, one threshold term in saturation. It is not the study's model.
## The intercept is solved for so that prevalence matches the study's 0.403,
## and SCALE was tuned once so that discrimination lands near 0.70. Both are
## reported below rather than asserted.
lp_raw <- with(data,
    0.030 * (age - 49.59) +
    0.010 * (map - 98.01) +
    0.018 * (pr  - 90.07) +
    0.060 * (rr  - 20.28) +
    0.045 * (97.46 - spo2) +
    0.500 * abs(temp - 36.73) +
    0.400 * as.numeric(spo2 < 95))
lp_raw <- lp_raw / stats::sd(lp_raw)

SCALE <- 0.84
lp <- SCALE * lp_raw
intercept <- stats::uniroot(
  function(a) mean(stats::plogis(a + lp)) - TARGET_PREVALENCE,
  interval = c(-20, 20))$root

data$admit <- stats::rbinom(N, 1, stats::plogis(intercept + lp))

## ---- report what was actually produced -------------------------------------
auc <- {
  p <- stats::plogis(intercept + lp)
  r <- rank(p)
  n1 <- sum(data$admit == 1); n0 <- sum(data$admit == 0)
  (sum(r[data$admit == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

cat("\nExample cohort\n")
cat("  rows              ", nrow(data), "\n")
cat("  outcome prevalence", sprintf("%.3f", mean(data$admit)),
    " (study cohort 0.403)\n")
cat("  oracle AUC        ", sprintf("%.3f", auc),
    " (sample size calculation assumed 0.70)\n\n")

comp <- data.frame(
  predictor = MARGINS$var,
  mean_here = round(sapply(MARGINS$var, function(v) mean(data[[v]])), 2),
  mean_ref  = MARGINS$mean,
  sd_here   = round(sapply(MARGINS$var, function(v) stats::sd(data[[v]])), 2),
  sd_ref    = MARGINS$sd,
  distinct  = sapply(MARGINS$var, function(v) length(unique(data[[v]]))),
  row.names = NULL)
print(comp, row.names = FALSE)

if (any(abs(comp$mean_here - comp$mean_ref) > 0.6) ||
    any(abs(comp$sd_here - comp$sd_ref) > 1.2)) {
  warning("A marginal drifted further from its target than expected. ",
          "Clamping at the recorded range does this when a variable is very ",
          "skewed. Harmless for a run check, but worth knowing.")
}

## Column order and name are not cosmetic. run_one_task.R
## asserts names(data)[1] == "admit", so the outcome must come first and must
## carry that name.
data <- data[, c("admit", MARGINS$var)]

## Provenance travels inside the object. spotcheck.R reads this to decide
## whether it can compare against the shipped intermediate results; the study
## cohort carries no such attribute.
attr(data, "constab_cohort") <- "example"
save(data, file = "data.RData")

writeLines(c(
  "The file data.RData in this repository is an EXAMPLE cohort.",
  "",
  "It was generated by data/make_example_cohort.R from numbers that are already",
  "summary statistics describing the study cohort: its size, the outcome",
  "prevalence, and the mean, standard deviation and range of each predictor.",
  "No patient record was read to produce it.",
  "",
  "It exists so that the pipeline can be run by anyone. It is not a synthetic",
  "twin of the study cohort: the correlation structure and the outcome model",
  "are invented and are written out in the open in that script. Numbers",
  "obtained from it will not match the study, and are not meant to.",
  "",
  "To reproduce the study, request the cohort from the corresponding",
  "author."), "EXAMPLE_COHORT.txt")

cat("\nWrote data.RData and EXAMPLE_COHORT.txt\n")
