# Monte Carlo Estimation of Stockout Risk under Normal and Crisis Conditions

How likely is a product to run out of stock before the next delivery arrives, and how much worse does that get in a COVID-style supply chain crisis?

This project answers that question with Monte Carlo simulation in R, using real inventory data on 57,314 products. It was built as the group project for **BA 325 – Business Simulation** (Dr. Riadh Aloui, Tunis Business School).

![Normal vs crisis](figures/normal_vs_crisis.png)

## Key results

| Measure | Result |
|---|---|
| Stockout risk, normal conditions | **12.7%** of products run out before replenishment |
| Stockout risk, moderate crisis (average) | **19.6%** |
| Crisis Value-at-Risk (95%) | **28.5%** |
| Crisis Expected Shortfall (95%) | **31.1%** |
| Well-stocked product, normal vs crisis | 1-in-128,000 chance becomes **37%** |
| Variance reduction (stratified + conditional MC) | Same precision with about **9x fewer** simulations |
| Rare event (importance sampling) | Crude MC saw 0 stockouts in 100,000 draws; IS estimated the probability accurately |

**Main insight:** in normal times, stockouts across products are independent and average out, so the stockout rate is stable. A crisis hits every product at once (longer delays and demand shocks together), so that diversification disappears and the risk becomes fat-tailed.

## Problem formulation

For each product, units available are known today (stock on hand + units in transit). Two quantities are random:

- **L**: supplier lead time, sampled from the empirical distribution in the data
- **D**: demand during the lead time, Poisson with each product's own sales rate

The target is

$$\theta = P(D > I + Q)$$

the probability that demand during the lead time exceeds the units available.

## Methods

| Technique | Used for |
|---|---|
| Discrete inverse transform | Sampling the spiky empirical lead-time distribution |
| Poisson model | Demand as a count of units per product |
| Composition (Gamma-Poisson mixture) | Overdispersed demand in the crisis model |
| Common shocks | Crisis delays and demand surges shared by all products |
| Crude Monte Carlo | Baseline estimate, validated against an exact benchmark |
| Conditional MC + stratified sampling | Variance reduction (VRF about 9) |
| Importance sampling | Rare stockout probability of order 10^-6 |
| VaR and Expected Shortfall | Portfolio risk measures under the crisis model |

## Validation

- The exact normal-model value (12.71%) lies inside the 95% confidence interval of the crude estimate.
- The Monte Carlo error falls with slope -0.501 on a log-log scale, matching the theoretical 1/sqrt(N) rate.
- Against the real backorder labels (not used to build the model), the simulated risk ranks products well: **AUC = 0.83**.
- Crisis parameters are scenario assumptions, so a mild / moderate / severe sensitivity analysis is reported.

![Convergence](figures/convergence.png)

## Business recommendations

1. **Act now on 822 products** whose stock plus incoming orders is already below zero.
2. **Watch a short list:** the riskiest 15% of products cause 95% of expected stockouts.
3. **Redeploy rather than buy:** reaching 95% availability needs only 4.9% more stock, while 8.7M surplus units sit in overstocked products.
4. **Use lead time as a lever:** 25% longer lead times raise the stockout rate from 12.7% to 15.0%; renegotiate with slow suppliers and set crisis priorities in advance.

## Repository structure

```
├── data/
│   └── BackOrders.csv               Backorder Prediction Dataset (Kaggle, K. Sheth, CC0)
├── report/
│   ├── Stockout_Risk_Monte_Carlo.Rmd   R Markdown source of the full report
│   └── Stockout_Risk_Report.pdf        Knitted report
├── R/
│   ├── stockout_simulation.R        All analysis code as a plain script
│   └── make_figures.R               Generates the README figures
└── figures/
```

## How to run

Requirements: R (4.3 or later) with `readr`, `knitr` and `rmarkdown`, plus a LaTeX distribution (e.g. `tinytex::install_tinytex()`) for PDF output.

```r
# Knit the full report (from the repository root)
rmarkdown::render("report/Stockout_Risk_Monte_Carlo.Rmd")

# Or run the analysis as a script
source("R/stockout_simulation.R")
```

The full report runs in about 1 to 3 minutes. All results use `set.seed(325)` and are reproducible.

## Limitations

- The dataset sample over-represents backorders, so absolute rates do not describe the real population.
- The lead-time unit is not stated in the data and is assumed to be weeks.
- The data contains no prices, so business quantities are expressed in units.
- Crisis parameters are stress-scenario assumptions, tested with a sensitivity analysis.

## Team

Hiba Chaabouni, Ghada Ben Amira, Mayssa Hammemi, Islem Ayeb, Ali Ayari.

## Data source

Backorder Prediction Dataset (Kaggle, K. Sheth, CC0), a sample of the data from the Kaggle competition *Predict Product Backorders*.
