## ----include = FALSE------------------------------------------------------------------------------
options(width = 100)
knitr::opts_chunk$set(
    collapse = TRUE,
    comment = "#>",
    eval = TRUE,
    fig.width = 7,
    fig.height = 4.5,
    out.width = "80%",
    dpi = 150,
    message = FALSE
)

## -------------------------------------------------------------------------------------------------
# install.packages("rarefun")
library(rarefun)

## -------------------------------------------------------------------------------------------------
library(ggplot2)
theme_set(theme_minimal())

## ----nile, fig.cap = "Annual flow of the Nile River at Aswan with rare events (red) identified with isolation forest."----
set.seed(1)
res_nile <- rare_residuals(Nile, method = "iforest", iforest_args = list(ntrees = 200))

ggplot(res_nile$data, aes(x = time, y = value)) +
    geom_line(color = "gray50") +
    geom_point(data = subset(res_nile$data, is_anomaly_iforest),
               color = "red", size = 2) +
    labs(x = "Year", y = expression("Annual flow (10"^8*" m"^3*")"))

## -------------------------------------------------------------------------------------------------
pca_result <- prcomp(mtcars, scale. = TRUE)
variance_explained <- pca_result$sdev^2
pc_number <- seq_along(variance_explained)

(knee <- kneedle(pc_number, variance_explained))

## ----kneedle, fig.cap = "PCA scree plot with the detected knee point."----------------------------
scree <- data.frame(pc = pc_number, variance = variance_explained)
knee_point <- data.frame(pc = unname(knee["x"]), variance = unname(knee["y"]))

ggplot(scree, aes(x = pc, y = variance)) +
    geom_line(linewidth = 0.8) +
    geom_point(size = 2) +
    geom_point(data = knee_point, color = "red", size = 4) +
    labs(x = "Principal component", y = "Variance explained")

## -------------------------------------------------------------------------------------------------
set.seed(123)
n1 <- 50
n2 <- 30
stations <- data.frame(
    lon = runif(n1, -77, -76),
    lat = runif(n1, 37, 39.5),
    id = paste0("A_", 1:n1)
)
monitors <- data.frame(
    lon = runif(n2, -77, -76),
    lat = runif(n2, 37, 39.5),
    id = paste0("B_", 1:n2)
)

# Match points within 10 km
matches <- match_spatial_points(stations, monitors, max_dist = 10000)
head(matches)

## -------------------------------------------------------------------------------------------------
nrow(matches) == nrow(stations)

