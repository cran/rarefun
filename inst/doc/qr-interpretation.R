## ----include = FALSE------------------------------------------------------------------------------
options(width = 100)
run_all <- requireNamespace("FSAdata", quietly = TRUE) &&
    requireNamespace("quantreg", quietly = TRUE) &&
    requireNamespace("ranger", quietly = TRUE)
knitr::opts_chunk$set(
    collapse = TRUE,
    comment = "#>",
    eval = run_all,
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
library(patchwork)
library(quantreg)
library(ranger)

## -------------------------------------------------------------------------------------------------
data(PSalmonAK, package = "FSAdata")
salmon <- PSalmonAK |>
    filter(!is.na(escapement), !is.na(return), !is.na(SST)) |>
    mutate(logRS = log(return / escapement),
           S = escapement / 1000) |>
    select(year, S, SST, logRS)
nrow(salmon)
summary(salmon)

## ----salmondata, fig.cap = "Pink salmon productivity, log(R/S), versus escapement and sea surface temperature (SST)."----
p1 <- ggplot(salmon, aes(S, logRS)) +
    geom_point() +
    labs(x = "Escapement (millions)", y = "log(R/S)")
p2 <- ggplot(salmon, aes(SST, logRS)) +
    geom_point() +
    labs(x = "SST (°C)", y = "log(R/S)")
p1 + p2 + plot_layout(axes = "collect")

## -------------------------------------------------------------------------------------------------
taus <- c(0.1, 0.5, 0.9)

## -------------------------------------------------------------------------------------------------
qr_lin <- rq(logRS ~ S + SST, data = salmon, tau = taus)
set.seed(1)
summary(qr_lin, se = "boot", R = 999)

## -------------------------------------------------------------------------------------------------
pd_lin_sst <- partial_qrf(qr_lin, pred.var = "SST", train = salmon, grid.resolution = 20)
head(pd_lin_sst)
levels(pd_lin_sst$Quantile)

## -------------------------------------------------------------------------------------------------
pd_lin_sst |>
    group_by(Quantile) |>
    summarize(slope = diff(range(logRS)) / diff(range(SST)))
coef(qr_lin)["SST", ]

## -------------------------------------------------------------------------------------------------
qr_spl <- rq(logRS ~ S + splines::bs(SST, df = 3), data = salmon, tau = taus)
pd_spl_sst <- partial_qrf(qr_spl, pred.var = "SST", train = salmon, grid.resolution = 20)

## -------------------------------------------------------------------------------------------------
set.seed(2024)
qrf <- ranger(logRS ~ S + SST, data = salmon,
              quantreg = TRUE, num.trees = 1000, min.node.size = 5)
pd_qrf_sst <- partial_qrf(qrf, pred.var = "SST", Q = taus, grid.resolution = 20)

## ----pdsst, fig.cap = "Partial dependence of pink salmon productivity on SST for the 0.1, 0.5, and 0.9 quantiles."----
pd_sst <- bind_rows(
    mutate(pd_lin_sst, model = "Linear QR"),
    mutate(pd_spl_sst, model = "Spline QR"),
    mutate(pd_qrf_sst, model = "Quantile random forest")
) |>
    mutate(model = factor(model, levels = c("Linear QR", "Spline QR", "Quantile random forest")))

ggplot(pd_sst, aes(SST, logRS, color = Quantile)) +
    geom_line() +
    geom_rug(data = salmon, aes(x = SST), inherit.aes = FALSE) +
    facet_wrap(~model) +
    scale_color_discrete(labels = taus) +
    guides(color = guide_legend(reverse = TRUE)) +
    labs(x = "SST (°C)", y = "log(R/S)")

## ----pdesc, fig.cap = "Partial dependence of pink salmon productivity on escapement for the 0.1, 0.5, and 0.9 quantiles."----
pd_esc <- bind_rows(
    mutate(partial_qrf(qr_lin, pred.var = "S", train = salmon, grid.resolution = 20),
           model = "Linear QR"),
    mutate(partial_qrf(qrf, pred.var = "S", Q = taus, grid.resolution = 20),
           model = "Quantile random forest")
)

ggplot(pd_esc, aes(S, logRS, color = Quantile)) +
    geom_line() +
    geom_rug(data = salmon, aes(x = S), inherit.aes = FALSE) +
    facet_wrap(~model) +
    scale_color_discrete(labels = taus) +
    guides(color = guide_legend(reverse = TRUE)) +
    labs(x = "Escapement (millions)", y = "log(R/S)")

## ----pd2d, fig.cap = "Partial dependence of the median log(R/S) on escapement and SST from the quantile random forest. Points show the observed data.", fig.height = 5----
pd_2d <- partial_qrf(qrf, pred.var = c("S", "SST"), Q = 0.5, grid.resolution = 15)

ggplot(pd_2d, aes(S, SST)) +
    geom_tile(aes(fill = logRS)) +
    geom_point(data = salmon, shape = 1) +
    scale_fill_viridis_c() +
    labs(x = "Escapement (millions)", y = "SST (°C)", fill = "Median\nlog(R/S)")

