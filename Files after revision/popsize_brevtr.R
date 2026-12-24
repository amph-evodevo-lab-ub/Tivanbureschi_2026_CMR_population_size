# Population size of adult Triturus ivanbureschi at Duboka pond (CMR 2026)
# Derived from the selected CJS model in E-SURGE: phi(.) p(.)  (rank 2, Table 3)
#
# N = n / [1 - (1 - p)^3]
#   n             = number of individuals captured at least once (all three sessions)
#   p             = per-session capture probability (selected model, equal for both sexes)
#   1 - (1 - p)^3 = probability of being captured at least once across the three sessions
# Assumes no losses within the study period (supported by phi ~ 1 in the selected model).
#
# Revised December 2026:
#   - counts are now read directly from the capture-history file
#     (the previous version used hard-coded counts of 127 / 38 / 89 instead of 147 / 49 / 98)
#   - the variance-covariance matrix is inflated by c-hat (goodness of fit, Test 3.SR)
#   - the sex ratio is reported with a binomial (Clopper-Pearson) CI, because with equal
#     capture probability for both sexes the estimated ratio equals the observed ratio

library(MASS)   # mvrnorm
library(boot)   # inv.logit

set.seed(2026)

# ---- settings ---------------------------------------------------------------
inp_file   <- "brevtiv.inp"   # capture histories (MARK/E-SURGE format; group 1 = females, group 2 = males)
beta_file  <- "beta.csv"      # beta estimates of the selected model (E-SURGE output)
vcov_file  <- "varcov.csv"    # variance-covariance matrix of the betas (E-SURGE output)
p_index    <- 3               # position of the capture-probability beta in beta.csv
n_occ      <- 3               # number of capture sessions
c_hat      <- 1.336           # variance inflation factor (Test 3.SR: chi2 = 2.67, df = 2)
n_iter     <- 10000           # number of parametric bootstrap iterations

# ---- counts from the capture histories --------------------------------------
inp   <- readLines(inp_file)
inp   <- inp[grepl(";", inp)]
parts <- strsplit(trimws(sub(";.*", "", inp)), "\\s+")
fem   <- sum(as.numeric(sapply(parts, `[`, 2)))   # group 1
mal   <- sum(as.numeric(sapply(parts, `[`, 3)))   # group 2
n_all <- fem + mal
cat("Individuals captured at least once:", n_all, "(females:", fem, ", males:", mal, ")\n")

# ---- parametric bootstrap of p ----------------------------------------------
estim_beta <- read.csv(beta_file, header = TRUE)
varcov     <- as.matrix(read.csv(vcov_file, header = FALSE))

Mu    <- estim_beta[, 2]
Sigma <- varcov * c_hat                       # inflate variances by c-hat
rp    <- mvrnorm(n_iter, Mu, Sigma)

p_sim   <- inv.logit(rp[, p_index])           # per-session capture probability
cum_sim <- 1 - (1 - p_sim)^n_occ              # probability of capture at least once

pop <- n_all / cum_sim
fem_N <- fem / cum_sim
mal_N <- mal / cum_sim

q <- function(x) quantile(x, probs = c(0.025, 0.5, 0.975))

# ---- sex ratio (males per female) --------------------------------------------
# With equal p for both sexes, p cancels out and the ratio equals mal / fem.
sr_est <- mal / fem
sr_ci  <- binom.test(mal, n_all)$conf.int     # Clopper-Pearson CI for the proportion of males
sr_ci  <- sr_ci / (1 - sr_ci)                 # converted to males per female

# ---- results ------------------------------------------------------------------
results <- data.frame(
  Variable = c("per-session capture probability",
               "probability of capture at least once (3 sessions)",
               "population size", "females", "males",
               "sex ratio (males per female)"),
  Q_0.025 = c(q(p_sim)[1], q(cum_sim)[1], q(pop)[1], q(fem_N)[1], q(mal_N)[1], sr_ci[1]),
  Q_0.5   = c(q(p_sim)[2], q(cum_sim)[2], q(pop)[2], q(fem_N)[2], q(mal_N)[2], sr_est),
  Q_0.975 = c(q(p_sim)[3], q(cum_sim)[3], q(pop)[3], q(fem_N)[3], q(mal_N)[3], sr_ci[2])
)
print(results, digits = 4)
write.csv(results, file = "results.csv", row.names = FALSE)
