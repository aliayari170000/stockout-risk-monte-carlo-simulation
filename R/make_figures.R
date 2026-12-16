# Generates the figures shown in README.md (run from the repository root)
suppressWarnings(library(readr))
set.seed(325)
df <- suppressWarnings(read_csv("data/BackOrders.csv", na = c("NA", "Null", ""), show_col_types = FALSE))
clean <- df[!is.na(df$lead_time) & !is.na(df$national_inv) & !is.na(df$in_transit_qty) & df$lead_time != 52, ]
A  <- clean$national_inv + clean$in_transit_qty
mu <- (clean$sales_9_month / 9) * 12 / 52 * clean$lead_time
theta_i <- 1 - ppois(A, mu)

# 1. Normal vs crisis portfolio stockout share
share_normal <- replicate(300, mean(rpois(length(mu), mu) > A))
M <- 1 + rgamma(3000, 2, 2 / 0.75); G <- rgamma(3000, 10, 10 / 1.2)
share_crisis <- vapply(seq_along(M), function(r) mean(1 - pnbinom(A, size = 2, mu = mu * M[r] * G[r])), 0)
png("figures/normal_vs_crisis.png", 1400, 800, res = 160)
hist(share_crisis, breaks = 50, col = "grey80", border = "white", freq = FALSE,
     xlim = c(0.05, 0.45), xlab = "Share of products out of stock",
     main = "Portfolio stockout share: normal vs crisis")
abline(v = mean(share_normal), col = "steelblue", lwd = 3)
abline(v = quantile(share_crisis, 0.95), col = "darkorange", lwd = 2, lty = 2)
legend("topright", bty = "n", lwd = c(3, 2), lty = c(1, 2), col = c("steelblue", "darkorange"),
       legend = c("Normal level", "Crisis VaR 95%"))
dev.off()

# 2. Convergence of the crude estimator
N <- 100000; J <- sample.int(length(mu), N, TRUE); X <- as.numeric(rpois(N, mu[J]) > A[J])
n <- seq_len(N); est <- cumsum(X) / n; se <- sqrt(est * (1 - est) / n); k <- n >= 100
png("figures/convergence.png", 1400, 800, res = 160)
plot(n[k], est[k], type = "l", log = "x", ylim = c(0.08, 0.18), xlab = "Number of simulations (log scale)",
     ylab = "Estimate of theta", main = "Convergence to the exact value")
lines(n[k], (est + 1.96 * se)[k], col = "grey50", lty = 3); lines(n[k], (est - 1.96 * se)[k], col = "grey50", lty = 3)
abline(h = mean(theta_i), col = "red", lty = 2)
dev.off()
