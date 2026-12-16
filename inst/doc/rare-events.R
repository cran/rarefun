## ----include = FALSE------------------------------------------------------------------------------
options(width = 100)
knitr::opts_chunk$set(
    collapse = TRUE,
    comment = "#>",
    eval = TRUE,
    fig.width = 8,
    fig.height = 5,
    out.width = "90%",
    dpi = 150,
    message = FALSE
)
has_fsadata <- requireNamespace("FSAdata", quietly = TRUE)
has_heatwaver <- requireNamespace("heatwaveR", quietly = TRUE)

## -------------------------------------------------------------------------------------------------
library(rarefun)
library(dplyr)
library(ggplot2)
theme_set(theme_minimal())
library(patchwork)

## -------------------------------------------------------------------------------------------------
par(mfrow = c(1, 2))
plot(BJsales, ylab = "BJsales", xlab = "Time", las = 1)
grid()
plot(BJsales.lead, ylab = "BJsales.lead", xlab = "Time", las = 1)
grid()
par(mfrow = c(1, 1))

## -------------------------------------------------------------------------------------------------
set.seed(123)
res_sales <- rare_residuals(BJsales,
                            loess_args = list(span = 0.1),
                            iforest_args = list(ntrees = 100))
res_lead <- rare_residuals(BJsales.lead,
                           loess_args = list(span = 0.1),
                           iforest_args = list(ntrees = 100))

## -------------------------------------------------------------------------------------------------
p1 <- ggplot(res_sales$data, aes(x = time, y = value)) +
    geom_line(color = "gray50") +
    geom_point(data = subset(res_sales$data, is_anomaly_iforest),
               color = "red", size = 2) +
    labs(title = "BJsales with rare events identified with isolation forest",
         x = "Time", y = "BJsales")

p2 <- ggplot(res_lead$data, aes(x = time, y = value)) +
    geom_line(color = "gray50") +
    geom_point(data = subset(res_lead$data, is_anomaly_iforest),
               color = "red", size = 2) +
    labs(title = "BJsales.lead with rare events identified with isolation forest",
         x = "Time", y = "BJsales.lead")

p1 + p2 + plot_layout(ncol = 1, axes = "collect")

## -------------------------------------------------------------------------------------------------
res0 <- mcc(res_sales$data$is_anomaly_iforest,
            res_lead$data$is_anomaly_iforest,
            positive_class = "TRUE",
            ts = TRUE)
res0$mcc_bootstrap_pv
res0$chi_square_test$p.value

## -------------------------------------------------------------------------------------------------
mcc(res_sales$data$is_anomaly_iforest,
    dplyr::lag(res_lead$data$is_anomaly_iforest, 3),
    positive_class = "TRUE",
    ts = TRUE)

## -------------------------------------------------------------------------------------------------
res_lead$data |>
    filter(is_anomaly_iforest) |>
    mutate(type = ifelse(residual > 0, "positive", "negative")) |>
    select(time, value, type)

## -------------------------------------------------------------------------------------------------
p1 <- ggplot(res_sales$data, aes(x = time, y = value)) +
    geom_line(color = "gray50") +
    geom_point(data = subset(res_sales$data, is_anomaly_dbscan),
               color = "red", size = 2) +
    labs(title = "BJsales with rare events identified with DBSCAN",
         x = "Time", y = "BJsales")

p2 <- ggplot(res_lead$data, aes(x = time, y = value)) +
    geom_line(color = "gray50") +
    geom_point(data = subset(res_lead$data, is_anomaly_dbscan),
               color = "red", size = 2) +
    labs(title = "BJsales.lead with rare events identified with DBSCAN",
         x = "Time", y = "BJsales.lead")

p1 + p2 + plot_layout(ncol = 1, axes = "collect")

## -------------------------------------------------------------------------------------------------
thresholds <- seq(0.4, 0.9, by = 0.1)
results_list <- sapply(thresholds, function(thresh)
    sum(res_sales$data$score_iforest > thresh)
)
names(results_list) <- paste0("Threshold_", thresholds)
results_list

## -------------------------------------------------------------------------------------------------
p1 <- ggplot(res_sales$data, aes(x = time, y = value - residual)) +
    geom_line() +
    labs(title = "BJsales trend", x = "Time", y = "BJsales")

p2 <- ggplot(res_sales$data, aes(x = time, y = residual)) +
    geom_line() +
    labs(title = "BJsales trend residuals", x = "Time", y = "BJsales")

p1 + p2 + plot_layout(ncol = 1, axes = "collect")

## ----include = FALSE------------------------------------------------------------------------------
knitr::opts_chunk$set(eval = has_fsadata)

## -------------------------------------------------------------------------------------------------
data(PSalmonAK, package = "FSAdata")
salmon <- PSalmonAK |>
    filter(!is.na(escapement), !is.na(return), !is.na(SST)) |>
    mutate(logRS = log(return / escapement))
range(salmon$year)
nrow(salmon)

## -------------------------------------------------------------------------------------------------
set.seed(2024)
rare_rs <- rare_residuals(data.frame(time = salmon$year, value = salmon$logRS),
                          iforest_args = list(ntrees = 500))
rare_sst <- rare_residuals(data.frame(time = salmon$year, value = salmon$SST),
                           iforest_args = list(ntrees = 500))

## -------------------------------------------------------------------------------------------------
plot_rare <- function(res, ylab) {
    ggplot(res$data, aes(x = time, y = value)) +
        geom_line(color = "gray50") +
        geom_point(data = subset(res$data, is_anomaly_iforest),
                   color = "red", size = 2) +
        labs(x = "Brood year", y = ylab)
}
plot_rare(rare_rs, "log(R/S)") +
    plot_rare(rare_sst, "SST (°C)") +
    plot_layout(ncol = 1, axes = "collect")

## -------------------------------------------------------------------------------------------------
rare_years <- data.frame(
    year = salmon$year,
    logRS_rare = rare_rs$data$is_anomaly_iforest,
    logRS_sign = sign(rare_rs$data$residual),
    SST_rare = rare_sst$data$is_anomaly_iforest,
    SST_sign = sign(rare_sst$data$residual)
)
rare_years |>
    filter(logRS_rare | SST_rare)

## -------------------------------------------------------------------------------------------------
mcc_salmon <- mcc(rare_rs$data$is_anomaly_iforest,
                  rare_sst$data$is_anomaly_iforest,
                  positive_class = "TRUE",
                  ts = TRUE, l = 3)
mcc_salmon$confusion_matrix
mcc_salmon$mcc
mcc_salmon$mcc_bootstrap_pv

## ----include = FALSE------------------------------------------------------------------------------
knitr::opts_chunk$set(eval = TRUE)

## -------------------------------------------------------------------------------------------------
data(Annapolis)
head(Annapolis)
summary(Annapolis)

## -------------------------------------------------------------------------------------------------
ggplot(Annapolis, aes(x = date, y = tmax)) +
    geom_line(color = "gray50", linewidth = 0.3) +
    labs(x = "Date", y = "Maximum temperature (°C)")

## -------------------------------------------------------------------------------------------------
# Convert to a ts object (frequency = 365 for daily Daymet data)
tmax_ts <- ts(Annapolis$tmax, start = c(1980, 1), frequency = 365)

set.seed(456)
res_tmax <- rare_residuals(tmax_ts,
                           seasonal = TRUE,
                           period = frequency(tmax_ts),
                           stl_args = list(l.window = 365 * 2 + 1),
                           method = "iforest",
                           iforest_args = list(ntrees = 100, threshold = 0.6))

## -------------------------------------------------------------------------------------------------
tmax_anom <- res_tmax$data |>
    mutate(date = Annapolis$date,
           type = ifelse(residual > 0, "positive", "negative"))

tmax_anom |>
    filter(date >= as.Date("2015-01-01")) |>
    ggplot(aes(x = date, y = value)) +
    geom_line(color = "gray50", linewidth = 0.3) +
    geom_point(data = \(d) filter(d, is_anomaly_iforest),
               aes(color = type), size = 1.5) +
    labs(x = "Date", y = "Temperature (°C)", color = "Anomaly type") +
    scale_color_manual(values = c("positive" = "tomato", "negative" = "cornflowerblue"))

## -------------------------------------------------------------------------------------------------
anomalous_tmax <- tmax_anom |>
    filter(is_anomaly_iforest) |>
    select(date, value, residual, type)

head(anomalous_tmax, 10)
table(anomalous_tmax$type)

## -------------------------------------------------------------------------------------------------
p1 <- ggplot(res_tmax$data, aes(x = time, y = value - residual)) +
    geom_line(linewidth = 0.3) +
    labs(title = "Trend + seasonal components", x = "Year", y = "Temperature (°C)")

p2 <- ggplot(res_tmax$data, aes(x = time, y = residual)) +
    geom_line(linewidth = 0.3) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
    labs(title = "Residuals after STL", x = "Year", y = "Residual (°C)")

p1 + p2 + plot_layout(ncol = 1, axes = "collect")

## -------------------------------------------------------------------------------------------------
tmax_df <- data.frame(time = Annapolis$date, value = Annapolis$tmax)
set.seed(456)
res_clim <- rare_residuals(tmax_df,
                           seasonal = TRUE,
                           period = 365,
                           climatology_period = c("1981-01-01", "2010-12-31"),
                           method = "iforest",
                           iforest_args = list(ntrees = 100, threshold = 0.6))
res_clim$params$climatology_period

## -------------------------------------------------------------------------------------------------
seasonal_anom <- res_clim$data |>
    mutate(month = as.integer(format(time, "%m")),
           year = as.integer(format(time, "%Y")),
           # Assign December to the following year's winter
           year = ifelse(month == 12, year + 1, year),
           season = case_when(
               month %in% c(12, 1, 2) ~ "Winter",
               month %in% c(3, 4, 5) ~ "Spring",
               month %in% c(6, 7, 8) ~ "Summer",
               month %in% c(9, 10, 11) ~ "Fall"
           ),
           season = factor(season, levels = c("Winter", "Spring", "Summer", "Fall"))) |>
    filter(year >= 1981, year <= 2024) |>
    group_by(year, season) |>
    summarize(mean_anomaly = mean(residual_fourier, na.rm = TRUE),
              .groups = "drop")

ggplot(seasonal_anom, aes(x = year, y = mean_anomaly)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
    geom_line() +
    geom_point(size = 1) +
    facet_wrap(~season, ncol = 2) +
    labs(x = "Year", y = "Deviation from 1981-2010 climatology (°C)")

## ----include = FALSE------------------------------------------------------------------------------
knitr::opts_chunk$set(eval = has_heatwaver)

## -------------------------------------------------------------------------------------------------
hw <- rare_heatwaves(Annapolis,
                     date_col = "date",
                     value_col = "tmax",
                     climatology_period = c("1991-01-01", "2020-12-30"),
                     pctile = 90,
                     min_duration = 5)
nrow(hw$events)

## -------------------------------------------------------------------------------------------------
hw$events |>
    select(event_no, date_start, date_end, duration,
           intensity_max, intensity_cumulative) |>
    tail(10)

## -------------------------------------------------------------------------------------------------
hw$data |>
    filter(date >= as.Date("2022-01-01")) |>
    ggplot(aes(x = date, y = tmax)) +
    heatwaveR::geom_flame(aes(y2 = thresh), n = 5, fill = "salmon") +
    geom_line(aes(y = seas), color = "blue", linewidth = 0.5) +
    geom_line(aes(y = thresh), color = "darkgreen", linewidth = 0.5, linetype = "dashed") +
    geom_line(color = "black", linewidth = 0.3) +
    labs(x = "Date", y = "Temperature (°C)")

## -------------------------------------------------------------------------------------------------
cs <- rare_heatwaves(Annapolis,
                     date_col = "date",
                     value_col = "tmax",
                     climatology_period = c("1991-01-01", "2020-12-30"),
                     pctile = 10,
                     min_duration = 5,
                     cold_spells = TRUE)
nrow(cs$events)

cs$events |>
    select(event_no, date_start, date_end, duration,
           intensity_max, intensity_cumulative) |>
    tail(10)

## -------------------------------------------------------------------------------------------------
cs_recent <- cs$data |>
    filter(date >= as.Date("2022-01-01"))

ggplot(cs_recent, aes(x = date, y = tmax)) +
    geom_line(aes(y = seas), color = "blue", linewidth = 0.5) +
    geom_line(aes(y = thresh), color = "darkgreen", linewidth = 0.5, linetype = "dashed") +
    geom_line(color = "black", linewidth = 0.3) +
    geom_ribbon(data = filter(cs_recent, event),
                aes(x = date, ymin = tmax, ymax = thresh),
                fill = "cornflowerblue", color = NA) +
    labs(x = "Date", y = "Temperature (°C)")

## -------------------------------------------------------------------------------------------------
annual_hw <- hw$data |>
    mutate(year = as.integer(format(date, "%Y"))) |>
    group_by(year) |>
    summarize(heatwave_days = sum(event, na.rm = TRUE), .groups = "drop")
tail(annual_hw, 10)

## -------------------------------------------------------------------------------------------------
ggplot(annual_hw, aes(x = year, y = heatwave_days)) +
    geom_col(fill = "salmon") +
    labs(x = "Year", y = "Heatwave days")

## ----include = FALSE------------------------------------------------------------------------------
knitr::opts_chunk$set(eval = TRUE)

## -------------------------------------------------------------------------------------------------
x <- as.matrix(diff(BJsales), ncol = 1)
res_diffsales <- rare_iforest(x, ntrees = 100)

## -------------------------------------------------------------------------------------------------
table(res_diffsales$is_anomaly)
time(diff(BJsales))[res_diffsales$is_anomaly]

## -------------------------------------------------------------------------------------------------
x <- cbind(diff(BJsales), diff(BJsales.lead))
res_diffsales2 <- rare_iforest(x, ntrees = 100)
table(res_diffsales2$is_anomaly)

## -------------------------------------------------------------------------------------------------
x <- as.matrix(diff(BJsales), ncol = 1)
res_diffsales <- rare_dbscan(x)
table(res_diffsales$is_anomaly)
time(diff(BJsales))[res_diffsales$is_anomaly]

## -------------------------------------------------------------------------------------------------
x <- cbind(diff(BJsales), diff(BJsales.lead))
res_diffsales2 <- rare_dbscan(x)
table(res_diffsales2$is_anomaly)

## -------------------------------------------------------------------------------------------------
x |>
    as.data.frame() |>
    mutate(cluster = as.factor(res_diffsales2$cluster)) |>
    ggplot(aes(x = `diff(BJsales)`, y = `diff(BJsales.lead)`, color = cluster)) +
    geom_point(size = 2) +
    labs(color = "Cluster")

