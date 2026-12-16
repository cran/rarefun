## ----include = FALSE------------------------------------------------------------------------------
options(width = 100)
run_all <- requireNamespace("FSAdata", quietly = TRUE) &&
    requireNamespace("quantreg", quietly = TRUE) &&
    requireNamespace("ranger", quietly = TRUE)
knitr::opts_chunk$set(
    collapse = TRUE,
    comment = "#>",
    eval = TRUE,
    fig.width = 8,
    fig.height = 4.5,
    out.width = "90%",
    dpi = 150,
    message = FALSE
)

## -------------------------------------------------------------------------------------------------
library(rarefun)
library(dplyr)
library(ggplot2)
theme_set(theme_minimal())

## ----eval = run_all-------------------------------------------------------------------------------
library(quantreg)
library(ranger)

## ----checkfun, fig.cap = "The check function for three quantile probabilities.", fig.height = 3.5----
check_df <- expand.grid(u = seq(-2, 2, by = 0.05), tau = c(0.1, 0.5, 0.9)) |>
    mutate(loss = (tau - (u < 0)) * u,
           tau = factor(tau))

ggplot(check_df, aes(u, loss, color = tau)) +
    geom_line() +
    labs(x = "Residual, u = y - prediction", y = "Check loss", color = "Quantile")

## -------------------------------------------------------------------------------------------------
y <- c(1, 2, 3, 4, 10)
pinball_loss(obs = y, pred = 3, tau = 0.5)
pinball_loss(obs = y, pred = 3, tau = 0.9)

## -------------------------------------------------------------------------------------------------
candidates <- seq(0, 12, by = 0.5)
loss_09 <- sapply(candidates, function(p) pinball_loss(y, p, tau = 0.9))
candidates[which.min(loss_09)]
quantile(y, 0.9, type = 1)

## ----eval = run_all-------------------------------------------------------------------------------
data(InchLake2, package = "FSAdata")
fish <- InchLake2 |>
    group_by(species) |>
    filter(n() >= 25) |>
    ungroup() |>
    mutate(species = droplevels(species),
           logW = log(weight),
           logL = log(length)) |>
    as.data.frame()
table(fish$species)

## ----fishdata, eval = run_all, fig.cap = "Length-weight data of fish from Inch Lake, Wisconsin, on the log scale."----
ggplot(fish, aes(logL, logW, color = species)) +
    geom_point(alpha = 0.6) +
    labs(x = "log(length, inches)", y = "log(weight, g)", color = "Species")

## ----eval = run_all-------------------------------------------------------------------------------
set.seed(42)
test_idx <- unlist(lapply(split(seq_len(nrow(fish)), fish$species),
                          function(i) sample(i, round(0.3 * length(i)))))
train <- fish[-test_idx, ]
test <- fish[test_idx, ]
c(train = nrow(train), test = nrow(test))

## ----eval = run_all, warning = FALSE--------------------------------------------------------------
taus <- c(0.1, 0.5, 0.9)
m_rq <- rq(logW ~ logL + species, data = train, tau = taus)
m_rq_int <- rq(logW ~ logL * species, data = train, tau = taus)
set.seed(1)
m_qrf <- ranger(logW ~ logL + species, data = train, quantreg = TRUE, num.trees = 500)

## ----eval = run_all-------------------------------------------------------------------------------
pred_rq <- predict(m_rq, newdata = test)
pred_rq_int <- predict(m_rq_int, newdata = test)
pred_qrf <- predict(m_qrf, test, type = "quantiles", quantiles = taus)$predictions
colnames(pred_rq)
colnames(pred_qrf)

## ----eval = run_all-------------------------------------------------------------------------------
gof_qr(test$logW, pred_rq)

## ----eval = run_all-------------------------------------------------------------------------------
sapply(seq_along(taus), function(j) pinball_loss(test$logW, pred_rq[, j], taus[j]))

## ----gofcompare, eval = run_all, fig.cap = "Out-of-sample goodness of fit of three quantile regression models for fish weight. Higher R1 and lower ATWE are better.", fig.height = 3.5----
gof_all <- list("Linear QR" = pred_rq,
                "Linear QR, species slopes" = pred_rq_int,
                "Quantile random forest" = pred_qrf) |>
    lapply(function(p) gof_qr(test$logW, p))

gof_df <- bind_rows(lapply(names(gof_all), function(m) {
    data.frame(model = m,
               tau = taus,
               measure = rep(rownames(gof_all[[m]]), each = length(taus)),
               value = c(t(gof_all[[m]])))
}))

ggplot(gof_df, aes(factor(tau), value, color = model, group = model)) +
    geom_point(size = 2) +
    geom_line() +
    facet_wrap(~measure, scales = "free_y") +
    labs(x = "Quantile", y = NULL, color = "Model")

## ----eval = run_all-------------------------------------------------------------------------------
lapply(gof_all, round, 3)

## ----eval = run_all-------------------------------------------------------------------------------
data(PSalmonAK, package = "FSAdata")
salmon <- PSalmonAK |>
    filter(!is.na(escapement), !is.na(return), !is.na(SST)) |>
    mutate(logRS = log(return / escapement),
           S = escapement / 1000) |>
    select(year, S, SST, logRS)

fit_ricker <- function(data) rq(logRS ~ S + SST, data = data, tau = taus)
predict_rq <- function(model, data, tau) predict(model, newdata = data)

## ----eval = run_all-------------------------------------------------------------------------------
pt_ricker <- permutation_test_qr(
    data = salmon,
    response_col = "logRS",
    tau = taus,
    fit_fn = fit_ricker,
    predict_fn = predict_rq,
    MC = 999,
    seed = 1
)
pt_ricker

## ----permdist, eval = run_all, fig.cap = "Permutation distributions of R1 for the Ricker model with SST (999 permutations). Vertical lines mark the observed values.", fig.height = 3.5----
plot(pt_ricker)

## ----eval = run_all, warning = FALSE--------------------------------------------------------------
fit_ricker0 <- function(data) rq(logRS ~ S, data = data, tau = taus)
pt_ricker0 <- permutation_test_qr(
    data = salmon,
    response_col = "logRS",
    tau = taus,
    fit_fn = fit_ricker0,
    predict_fn = predict_rq,
    MC = 999,
    seed = 1
)
summary(pt_ricker0)

## ----eval = run_all, warning = FALSE--------------------------------------------------------------
fit_lw <- function(data) rq(logW ~ logL + species, data = data, tau = taus)
pt_lw <- permutation_test_qr(
    data = fish,
    response_col = "logW",
    tau = taus,
    fit_fn = fit_lw,
    predict_fn = predict_rq,
    group_col = "species",
    MC = 199,
    seed = 1
)
pt_lw
apply(pt_lw$permutation_R1, 2, range)

## ----eval = FALSE---------------------------------------------------------------------------------
# fit_qrf <- function(data) {
#     ranger::ranger(logW ~ logL + species, data = data, quantreg = TRUE,
#                    num.trees = 200, num.threads = 1)
# }
# predict_qrf <- function(model, data, tau) {
#     predict(model, data, type = "quantiles", quantiles = tau)$predictions
# }
# future::plan("multisession", workers = 4)
# pt_qrf <- permutation_test_qr(fish, response_col = "logW", tau = taus,
#                               fit_fn = fit_qrf, predict_fn = predict_qrf,
#                               group_col = "species", MC = 199, seed = 1,
#                               parallel = TRUE)
# future::plan("sequential")

