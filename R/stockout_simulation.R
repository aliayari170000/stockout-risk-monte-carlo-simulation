# =============================================================================
# Monte Carlo Estimation of Stockout Risk under Normal and Crisis Conditions
# BA 325 – Business Simulation | Tunis Business School
#
# Full R code of the project (extracted from Stockout_Risk_Monte_Carlo.Rmd).
# HOW TO USE:
#   - Run from the repository root (data is read from data/BackOrders.csv).
#   - In RStudio: open the project folder as the working directory.
#   - Run it step by step with Ctrl+Enter to see each result and plot.
# Each "## ----" line marks the start of a section (chunk) of the report.
# =============================================================================

## ----setup, include=FALSE-----------------------------------------------------
# Global chunk options: show all code (required by the assignment),
# hide package start-up messages, keep figures where they are produced.
knitr::opts_chunk$set(echo = TRUE, message = FALSE, warning = FALSE,
                      fig.align = "center", comment = "#>")
options(scipen = 6)   # avoid scientific notation for moderate numbers


## ----load-data----------------------------------------------------------------
library(readr)   # fast CSV reading

# The file codes missing values as "NA", "Null" or empty cells.
backorders <- read_csv("data/BackOrders.csv",
                       na = c("NA", "Null", ""),
                       show_col_types = FALSE)

dim(backorders)   # number of products and number of columns


## ----cleaning-----------------------------------------------------------------
n_raw <- nrow(backorders)

# 1. Supplier performance columns code "unknown" as -99: set them to NA.
#    (They are not used in the simulation, so no rows are removed for them.)
backorders$perf_6_month_avg[backorders$perf_6_month_avg == -99]   <- NA
backorders$perf_12_month_avg[backorders$perf_12_month_avg == -99] <- NA

# 2. Keep only products for which the three model inputs are recorded.
has_inputs <- !is.na(backorders$lead_time) &
              !is.na(backorders$national_inv) &
              !is.na(backorders$in_transit_qty)

# Before deleting, check whether the products with a missing lead time
# behave differently (otherwise deleting them could bias the results).
missing_check <- table(LeadTimeMissing = is.na(backorders$lead_time),
                       Backorder = backorders$went_on_backorder)
missing_check
round(100 * prop.table(missing_check, margin = 1), 1)   # row percentages

clean <- backorders[has_inputs, ]
n_after_na <- nrow(clean)

# 3. Remove the isolated spike at exactly 52 weeks (likely a placeholder value).
n_52 <- sum(clean$lead_time == 52)
clean <- clean[clean$lead_time != 52, ]
n_clean <- nrow(clean)

c(raw = n_raw, after_missing = n_after_na, removed_52 = n_52, final = n_clean)


## ----store-missing-rates, include=FALSE---------------------------------------
rate_missing  <- 100 * prop.table(missing_check, 1)["TRUE", "Yes"]
rate_recorded <- 100 * prop.table(missing_check, 1)["FALSE", "Yes"]


## ----demand-rate--------------------------------------------------------------
clean$lambda_week <- (clean$sales_9_month / 9) * 12 / 52   # units per week

A   <- clean$national_inv + clean$in_transit_qty   # units available, A_i
L   <- clean$lead_time                            # lead time in weeks, L_i
mu  <- clean$lambda_week * L                      # expected demand during L
n_p <- nrow(clean)                                # number of products

summary(clean$lambda_week)


## ----leadtime-plot, fig.cap="Empirical lead-time distribution after cleaning."----
barplot(table(L), col = "steelblue", border = NA,
        xlab = "Lead time (weeks, assumed)", ylab = "Number of products",
        main = "Observed lead times")


## ----inverse-transform--------------------------------------------------------
set.seed(325)

lt_values <- sort(unique(L))                       # possible lead times x_j
lt_probs  <- as.numeric(table(L)) / n_p            # p_j
lt_cdf    <- cumsum(lt_probs)                      # F(x_j)

# Discrete inverse transform: smallest j such that F(x_j) >= U
U       <- runif(100000)
L_draws <- lt_values[findInterval(U, lt_cdf, left.open = TRUE) + 1]

# Validation: generated vs observed proportions for the main lead times
round(rbind(observed  = lt_probs[lt_values %in% c(2, 4, 8, 9, 12)],
            simulated = prop.table(table(L_draws))[c("2", "4", "8", "9", "12")]), 4)


## ----crisis-parameters--------------------------------------------------------
crisis <- list(delay_mean = 0.75,   # mean extra delay: +75% lead time
               delay_shape = 2,     # shape of the Gamma delay
               g_mean = 1.2,        # mean demand shock
               g_shape = 10,        # shape of the Gamma demand shock
               k = 2)               # product-level Gamma shape (overdispersion)

# Draw common shocks (M, G) for one or many crisis scenarios
draw_shocks <- function(R, par) {
  M <- 1 + rgamma(R, shape = par$delay_shape, rate = par$delay_shape / par$delay_mean)
  G <- rgamma(R, shape = par$g_shape, rate = par$g_shape / par$g_mean)
  list(M = M, G = G)
}


## ----exact-benchmark----------------------------------------------------------
# Exact probability of stockout for each product (Poisson tail).
# ppois(A, mu) = P(D <= A); for A < 0 it returns 0, so the stockout is certain.
theta_i      <- 1 - ppois(A, mu)
theta_exact  <- mean(theta_i)
theta_exact


## ----crude-mc-----------------------------------------------------------------
set.seed(325)
N <- 100000

J <- sample.int(n_p, N, replace = TRUE)    # step 1: random products
D <- rpois(N, lambda = mu[J])              # step 2: demand during the lead time
X <- as.numeric(D > A[J])                  # step 3: stockout indicator

theta_crude <- mean(X)                                  # estimate
se_crude    <- sqrt(theta_crude * (1 - theta_crude) / N) # MC standard error (Lect. 2)
ci_crude    <- theta_crude + c(-1, 1) * 1.96 * se_crude  # approximate 95% CI

round(c(estimate = theta_crude, SE = se_crude,
        lower_95 = ci_crude[1], upper_95 = ci_crude[2], exact = theta_exact), 5)


## ----strata-------------------------------------------------------------------
# Coverage ratio: how many lead times of demand the available stock covers.
coverage <- ifelse(mu > 0, A / mu, NA)
stratum  <- cut(coverage, breaks = c(-Inf, 0.5, 1, 1.5, 3, Inf), right = FALSE)
stratum  <- addNA(stratum)                        # NA = products with no demand
levels(stratum)[is.na(levels(stratum))] <- "no demand"

W        <- as.numeric(table(stratum)) / n_p      # stratum weights W_h
idx_by_h <- split(seq_len(n_p), stratum)          # products in each stratum

knitr::kable(data.frame(stratum = levels(stratum),
                         products = as.numeric(table(stratum)),
                         weight = round(W, 3),
                         mean_theta = round(tapply(theta_i, stratum, mean), 4)),
             caption = "Strata by coverage ratio", booktabs = TRUE)


## ----vr-comparison------------------------------------------------------------
set.seed(325)
N_vr <- 10000; B <- 200
n_h  <- round(N_vr * W)                 # proportional allocation n_h = N * W_h

one_run <- function() {
  # Crude and conditional MC share the same product draws
  J <- sample.int(n_p, N_vr, replace = TRUE)
  crude <- mean(rpois(N_vr, mu[J]) > A[J])
  cond  <- mean(theta_i[J])
  # Stratified versions: sample within each stratum, weight by W_h
  strat <- strat_cond <- 0
  for (h in seq_along(idx_by_h)) {
    Jh <- idx_by_h[[h]][sample.int(length(idx_by_h[[h]]), n_h[h], replace = TRUE)]
    strat      <- strat      + W[h] * mean(rpois(n_h[h], mu[Jh]) > A[Jh])
    strat_cond <- strat_cond + W[h] * mean(theta_i[Jh])
  }
  c(Crude = crude, Conditional = cond, Stratified = strat,
    `Stratified + Conditional` = strat_cond)
}

vr_runs <- t(replicate(B, one_run()))    # B x 4 matrix of estimates
vr_var  <- apply(vr_runs, 2, var)

vr_table <- data.frame(
  Method       = colnames(vr_runs),
  Mean         = round(colMeans(vr_runs), 5),
  SE           = signif(sqrt(vr_var), 3),
  VRF          = round(vr_var["Crude"] / vr_var, 2),
  SE_reduction = paste0(round(100 * (1 - sqrt(vr_var / vr_var["Crude"])), 1), "%"))
knitr::kable(vr_table, row.names = FALSE, booktabs = TRUE,
             caption = "Variance reduction at equal budget (N = 10,000, B = 200)")


## ----normal-portfolio---------------------------------------------------------
set.seed(325)
R_normal <- 1000
# Normal scenario: one full portfolio draw per scenario (crude simulation)
share_normal <- replicate(R_normal, mean(rpois(n_p, mu) > A))


## ----crisis-portfolio---------------------------------------------------------
set.seed(325)
R <- 5000

# Share of products out of stock, given the common shocks (M, G).
# D | M, G ~ NegBin(size = k, mean = mu * M * G)  (Gamma–Poisson composition)
crisis_share <- function(M, G, par) {
  mean(1 - pnbinom(A, size = par$k, mu = mu * M * G))
}

run_crisis <- function(R, par) {
  sh <- draw_shocks(R, par)
  vapply(seq_len(R), function(r) crisis_share(sh$M[r], sh$G[r], par), numeric(1))
}

share_crisis <- run_crisis(R, crisis)


## ----risk-measures------------------------------------------------------------
# VaR = 95% quantile; ES = average of the shares at or beyond the VaR
var_es <- function(s, p = 0.95) {
  v <- unname(quantile(s, p))
  c(VaR = v, ES = mean(s[s >= v]))
}

# Bootstrap the crisis scenarios to measure the precision of VaR and ES
set.seed(325)
boot <- t(replicate(500, var_es(sample(share_crisis, replace = TRUE))))

risk <- rbind(
  Normal = c(theta = mean(share_normal), SE = sd(share_normal) / sqrt(R_normal),
             var_es(share_normal)),
  Crisis = c(theta = mean(share_crisis), SE = sd(share_crisis) / sqrt(R),
             var_es(share_crisis)))
knitr::kable(signif(risk, 4), booktabs = TRUE,
             caption = "Portfolio stockout share: estimate, MC SE, 95% VaR and ES")


## ----loss-plot, fig.cap="Distribution of the portfolio stockout share in 5,000 crisis scenarios, with the normal-scenario level for comparison."----
hist(share_crisis, breaks = 50, col = "grey80", border = "white", freq = FALSE,
     xlim = range(c(share_crisis, share_normal)),
     xlab = "Share of products out of stock", main = "Normal vs crisis")
abline(v = mean(share_normal), col = "steelblue", lwd = 2)
abline(v = risk["Crisis", c("VaR", "ES")], col = c("darkorange", "red"),
       lwd = 2, lty = 2)
legend("topright", bty = "n", cex = 0.8, lwd = 2, lty = c(1, 2, 2),
       col = c("steelblue", "darkorange", "red"),
       legend = c("Normal level", "Crisis VaR 95%", "Crisis ES 95%"))


## ----sensitivity--------------------------------------------------------------
set.seed(325)
scenarios <- list(
  Mild     = modifyList(crisis, list(delay_mean = 0.25, g_mean = 1.05)),
  Moderate = crisis,
  Severe   = modifyList(crisis, list(delay_mean = 1.50, g_mean = 1.40)))

sens <- t(sapply(scenarios, function(par) {
  s <- run_crisis(2000, par)
  c(mean_delay = par$delay_mean, demand_shock = par$g_mean,
    theta = mean(s), var_es(s))
}))
knitr::kable(round(sens, 3), booktabs = TRUE,
             caption = "Crisis results by severity level (2,000 scenarios each)")


## ----rare-product-------------------------------------------------------------
rare_id <- which(clean$sku == 1197760)
A_r  <- A[rare_id]; mu_r <- mu[rare_id]
theta_rare_exact <- 1 - ppois(A_r, mu_r)
c(available = A_r, expected_demand = round(mu_r, 2),
  lead_time = L[rare_id], exact_theta = signif(theta_rare_exact, 4))


## ----importance-sampling------------------------------------------------------
set.seed(325)
N_rare <- 100000

# Crude Monte Carlo
D_crude    <- rpois(N_rare, mu_r)
X_crude    <- as.numeric(D_crude > A_r)
hits_crude <- sum(X_crude)

# Importance sampling with proposal q = Poisson(A)
mu_q <- A_r
D_is <- rpois(N_rare, mu_q)
w    <- dpois(D_is, mu_r) / dpois(D_is, mu_q)   # likelihood ratio p/q
Y_is <- (D_is > A_r) * w                       # weighted indicator

theta_is <- mean(Y_is)
se_is    <- sd(Y_is) / sqrt(N_rare)

# Theoretical variance of one crude draw: theta(1 - theta)
vrf_is <- (theta_rare_exact * (1 - theta_rare_exact)) / var(Y_is)

rare_table <- data.frame(
  Method   = c("Crude MC", "Importance sampling", "Exact"),
  Estimate = format(signif(c(mean(X_crude), theta_is, theta_rare_exact), 4),
                    scientific = TRUE),
  SE       = c(format(signif(c(sd(X_crude) / sqrt(N_rare), se_is), 3),
                      scientific = TRUE), "-"),
  Stockouts_observed = c(hits_crude, sum(D_is > A_r), NA))
knitr::kable(rare_table, booktabs = TRUE,
             caption = "Rare-event estimation, well-stocked product (N = 100,000)")


## ----rare-crisis--------------------------------------------------------------
set.seed(325)
sh <- draw_shocks(20000, crisis)
p_rare_crisis <- 1 - pnbinom(A_r, size = crisis$k, mu = mu_r * sh$M * sh$G)
theta_rare_crisis <- mean(p_rare_crisis)
c(estimate = round(theta_rare_crisis, 4),
  SE = signif(sd(p_rare_crisis) / sqrt(length(p_rare_crisis)), 3))


## ----summary-table------------------------------------------------------------
summary_tab <- data.frame(
  Quantity = c("theta normal (crude MC)", "theta normal (strat. + cond.)",
               "theta normal (exact)", "theta crisis", "Crisis VaR 95%",
               "Crisis ES 95%", "theta rare, normal (IS)", "theta rare, crisis"),
  Estimate = sapply(c(theta_crude, mean(vr_runs[, 4]), theta_exact,
                      risk["Crisis", "theta"], risk["Crisis", "VaR"],
                      risk["Crisis", "ES"], theta_is, theta_rare_crisis),
                    function(v) format(signif(v, 4))),
  MC_SE = sapply(c(se_crude, sqrt(vr_var[4]), NA, risk["Crisis", "SE"],
                   sd(boot[, "VaR"]), sd(boot[, "ES"]),
                   se_is, sd(p_rare_crisis) / sqrt(length(p_rare_crisis))),
                 function(v) if (is.na(v)) "-" else format(signif(v, 3))))
knitr::kable(summary_tab, booktabs = TRUE,
             caption = "Final estimates and Monte Carlo standard errors")


## ----running-mean, fig.cap="Running crude MC estimate with a 95% confidence band; dashed line = exact value."----
n_seq   <- seq_len(N)
run_est <- cumsum(X) / n_seq
run_se  <- sqrt(run_est * (1 - run_est) / n_seq)
keep    <- n_seq >= 100                     # skip the very noisy first draws

plot(n_seq[keep], run_est[keep], type = "l", log = "x", ylim = c(0.08, 0.18),
     xlab = "Number of simulations N (log scale)", ylab = "Running estimate",
     main = "Convergence of the crude estimator")
lines(n_seq[keep], (run_est + 1.96 * run_se)[keep], col = "grey50", lty = 3)
lines(n_seq[keep], (run_est - 1.96 * run_se)[keep], col = "grey50", lty = 3)
abline(h = theta_exact, col = "red", lty = 2)


## ----se-rate, fig.cap="Empirical standard error versus N on a log–log scale."----
set.seed(325)
N_grid <- c(500, 1000, 2000, 5000, 10000, 20000)
emp_se <- sapply(N_grid, function(n) {
  sd(replicate(100, { J <- sample.int(n_p, n, TRUE); mean(rpois(n, mu[J]) > A[J]) }))
})
slope <- coef(lm(log(emp_se) ~ log(N_grid)))[2]

plot(N_grid, emp_se, log = "xy", pch = 19, xlab = "N", ylab = "Empirical SE",
     main = paste0("Slope = ", round(slope, 3), " (theory: -0.5)"))
lines(N_grid, emp_se[1] * sqrt(N_grid[1] / N_grid), col = "red", lty = 2)


## ----repeated-runs, fig.cap="200 independent crude estimates (N = 10,000) with the theoretical normal curve."----
hist(vr_runs[, "Crude"], breaks = 25, freq = FALSE, col = "grey85", border = "white",
     xlab = "Estimate of theta",
     main = "Sampling distribution of the crude estimator")
curve(dnorm(x, theta_exact, sqrt(theta_exact * (1 - theta_exact) / N_vr)),
      add = TRUE, col = "red", lwd = 2)
c(empirical_SD = sd(vr_runs[, "Crude"]),
  theoretical_SE = sqrt(theta_exact * (1 - theta_exact) / N_vr))


## ----crisis-convergence, fig.cap="Running 95% VaR of the crisis stockout share."----
# Bootstrap standard errors (the 500 resamples were drawn in Section 4.3)
round(c(VaR = risk["Crisis", "VaR"], VaR_bootSE = sd(boot[, "VaR"]),
        ES = risk["Crisis", "ES"], ES_bootSE = sd(boot[, "ES"])), 4)

r_seq   <- seq(200, R, by = 100)
run_var <- sapply(r_seq, function(r) quantile(share_crisis[1:r], 0.95))
plot(r_seq, run_var, type = "l", xlab = "Number of crisis scenarios R",
     ylab = "Running VaR 95%", main = "Convergence of the crisis VaR")
abline(h = risk["Crisis", "VaR"], col = "red", lty = 2)


## ----validation-exact---------------------------------------------------------
z_score <- (theta_crude - theta_exact) / se_crude
round(c(crude = theta_crude, exact = theta_exact, z = z_score), 5)

# Is the exact value inside the 95% confidence interval?
theta_exact >= ci_crude[1] & theta_exact <= ci_crude[2]


## ----validation-observed------------------------------------------------------
y <- clean$went_on_backorder == "Yes"

# Average simulated probability for products that did / did not go on backorder
by_outcome <- tapply(theta_i, ifelse(y, "Went on backorder", "No backorder"), mean)

# AUC: probability that a random backordered product gets a higher risk score
# than a random non-backordered product (0.5 = no skill, 1 = perfect)
r   <- rank(theta_i)
auc <- (sum(r[y]) - sum(y) * (sum(y) + 1) / 2) / (sum(y) * sum(!y))

round(c(by_outcome, observed_rate = mean(y), model_rate = theta_exact, AUC = auc), 3)


## ----calibration-plot, fig.cap="Observed backorder rate by decile of model risk."----
decile <- cut(rank(theta_i, ties.method = "first"), 10, labels = FALSE)
calib  <- data.frame(predicted = tapply(theta_i, decile, mean),
                     observed  = tapply(y, decile, mean))
plot(calib$predicted, calib$observed, pch = 19, xlim = c(0, 1), ylim = c(0, 1),
     xlab = "Mean simulated stockout probability", ylab = "Observed backorder rate",
     main = "Calibration by risk decile")
abline(0, 1, lty = 2, col = "grey40")


## ----recommendations----------------------------------------------------------
# Products whose available quantity is already negative: customers are waiting
already_short <- sum(A < 0)

# Concentration of risk: share of expected stockouts caused by the riskiest products
ord       <- order(theta_i, decreasing = TRUE)
cum_share <- cumsum(theta_i[ord]) / sum(theta_i)
top10     <- cum_share[round(0.10 * n_p)]      # riskiest 10% of products
top15     <- cum_share[round(0.15 * n_p)]      # riskiest 15% of products

# Stock needed to reach 95% availability (P(no stockout) >= 0.95) in normal times
target_95  <- qpois(0.95, mu)                  # units needed for 95% availability
extra      <- pmax(target_95 - A, 0)           # missing units per product
at_risk    <- theta_i > 0.05                   # products below the 95% target
extra_need <- sum(extra[at_risk])
total_pos  <- sum(pmax(A, 0))                  # current stock (positive part)

# Stock that could be redeployed
excess     <- ifelse(!is.na(coverage) & coverage > 3, A - 3 * mu, 0)  # beyond 3 lead times
dead       <- mu == 0 & A > 0                  # no sales in 9 months but holding stock

# Lead-time lever: stockout rate if all lead times were 25% shorter / longer
theta_lt_down <- mean(1 - ppois(A, mu * 0.75))
theta_lt_up   <- mean(1 - ppois(A, mu * 1.25))
theta_long_lt <- mean(theta_i[L > 12])         # products with lead time > 12 weeks

# Rough cost of full crisis protection: 95% availability at the average crisis shock
set.seed(325)
sh_avg      <- draw_shocks(20000, crisis)
crisis_fact <- mean(sh_avg$M * sh_avg$G)
extra_cris  <- sum(pmax(qnbinom(0.95, size = crisis$k, mu = mu * crisis_fact) - A, 0))

reco <- data.frame(
  Indicator = c("Products already short (available < 0)",
                "Share of expected stockouts from riskiest 10% / 15%",
                "Products below 95% availability",
                "Extra units to reach 95% (share of current stock)",
                "Median extra units per at-risk product",
                "Units held beyond 3 lead times of demand",
                "Products with no sales in 9 months, units held",
                "Stockout rate if lead times -25% / +25%",
                "Stockout rate, lead time > 12 weeks",
                "Extra units for 95% availability in a crisis (approx.)"),
  Value = c(format(already_short, big.mark = ","),
            paste0(round(100 * top10), "% / ", round(100 * top15), "%"),
            format(sum(at_risk), big.mark = ","),
            paste0(format(extra_need, big.mark = ","), " (",
                   round(100 * extra_need / total_pos, 1), "%)"),
            format(median(extra[at_risk])),
            format(round(sum(excess)), big.mark = ","),
            paste0(format(sum(dead), big.mark = ","), " products, ",
                   format(sum(A[dead]), big.mark = ","), " units (",
                   round(100 * sum(A[dead]) / total_pos, 1), "% of stock)"),
            paste0(round(100 * theta_lt_down, 1), "% / ", round(100 * theta_lt_up, 1),
                   "% (now ", round(100 * theta_exact, 1), "%)"),
            paste0(round(100 * theta_long_lt, 1), "%"),
            paste0(format(round(extra_cris, -5), big.mark = ","), " (",
                   round(100 * extra_cris / total_pos), "% of stock)")))
knitr::kable(reco, booktabs = TRUE,
             caption = "Decision indicators derived from the simulation")


## ----session, include=FALSE---------------------------------------------------
sessionInfo()

