#@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
#@@@@@@@@@@@@@@@@@@@@@@@@ GAM on SOCAT and GOBM @@@@@@@@@@@@@@@@@@@@@@@@@@@@@
#@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
setwd("C:/Users/ROSSET/Documents/Docs/Polimi/Stats/Project")
setwd("~/Documents/Politecnico di Milano/NS/Non-Parametric-Project-SOCAT-and-GOBM")

library(data.table)
library(ggplot2)
library(sf)
library(rnaturalearth)
library(tidyr)
library(dplyr)
library(glue)
library(lubridate)
library(mgcv)
library(gratia)

socat <- read.csv("datasets/socat_clean.csv", header=TRUE)
SOCAT_paths <- read.csv("datasets/socat_roads.csv", header=TRUE)
GOBM_paths <- read.csv("datasets/gobm_roads.csv", header=TRUE)
names(GOBM_paths)[names(GOBM_paths) == "sfco2"] <- "fco2" # rename col
lon <- read.csv("datasets/lon_grid.csv", header=TRUE)
lat <- read.csv("datasets/lat_grid.csv", header=TRUE)

############################# PATH, VAR SELECTION | VISUALIZATION OF THE DATA
PATH_ID = "Path 1"  #SELECT THE PATH TO ANALYZE
MIN_NB_OBS <- 70    #SELECT THE PIXELS TO KEEP ON THIS PATH

good_space_1Ds <- SOCAT_paths %>%
  filter(path_id == PATH_ID) %>%
  group_by(space_1D) %>%
  summarise(
    n_obs = sum(!is.na(fco2)),
    .groups = "drop"
  ) %>%
  filter(n_obs > MIN_NB_OBS) %>%
  arrange(space_1D) %>%
  pull(space_1D)

############################# FILTERING OF THE DATA
SOCAT_seasonal_df <- SOCAT_paths %>%
  filter(as.Date(date) >= as.Date("2006-12-31")) %>%
  filter(as.Date(date) <= as.Date("2019-12-31")) %>%
  dplyr::filter(.data$path_id == PATH_ID) %>%
  dplyr::mutate(date = as.Date(date)) %>%
  dplyr::select(date, space_1D, fco2) %>%
  filter(space_1D %in% good_space_1Ds)

SOCAT_seasonal_df$time <- as.numeric(SOCAT_seasonal_df$date - min(SOCAT_seasonal_df$date)) # time index
SOCAT_seasonal_df$dayofyear <- yday(SOCAT_seasonal_df$date) # 1 to 366

GOBM_seasonal_df <- GOBM_paths %>%
  filter(as.Date(date) >= as.Date("2006-12-31")) %>%
  filter(as.Date(date) <= as.Date("2019-12-31")) %>%
  dplyr::filter(.data$path_id == PATH_ID) %>%
  dplyr::mutate(date = as.Date(date)) %>%
  dplyr::select(date, space_1D, fco2) %>%
  filter(!is.na(fco2)) %>%
  filter(space_1D %in% good_space_1Ds)

GOBM_seasonal_df$time <- as.numeric(GOBM_seasonal_df$date - min(GOBM_seasonal_df$date)) # time index
GOBM_seasonal_df$dayofyear <- yday(GOBM_seasonal_df$date) # 1 to 366

############################# GAM with no interactions
SOCAT_gam_seasonal_raw <- gam(
  fco2 ~
    s(space_1D, bs = "cr", k = 4) +      # spatial dependency
    s(time, bs = "cr", k = 10) +     # time trend
    s(dayofyear, bs = "cc", k = 10), # seasonality ("cc" means "cyclic cubic splines")
  data = SOCAT_seasonal_df,
  method = "REML",
  knots = list(dayofyear = c(0.5, 366.5))
)
summary(SOCAT_gam_seasonal_raw)
draw(SOCAT_gam_seasonal_raw, ncol = 3) +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(face = "bold", size = 12),
    axis.title = element_text(face = "bold")
  )

GOBM_gam_seasonal_raw <- gam(
  fco2 ~
    s(space_1D, bs = "cr", k = 4) +      # spatial dependency
    s(time, bs = "cr", k = 10) +     # time trend
    s(dayofyear, bs = "cc", k = 10), # seasonality ("cc" means "cyclic cubic splines")
  data = GOBM_seasonal_df,
  method = "REML",
  knots = list(dayofyear = c(0.5, 366.5))
)
summary(GOBM_gam_seasonal_raw)
draw(GOBM_gam_seasonal_raw, ncol = 3) +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(face = "bold", size = 12),
    axis.title = element_text(face = "bold")
  )

############################# GAM with interactions
SOCAT_gam_seasonal_raw_full <- gam(
  fco2 ~
    s(space_1D, bs = "cr", k = 4) +        # spatial dependency
    s(time, bs = "cr", k = 10) +       # time trend
    s(dayofyear, bs = "cc", k = 10) +  # seasonality
    ti(dayofyear, space_1D,                # interaction space/seasonality
       bs = c("cc", "cr"),
       k = c(10, 10)) +
    ti(time, dayofyear,                # interaction time/seasonality     
       bs = c("cr", "cc"),
       k = c(10, 10)),
  data = SOCAT_seasonal_df,
  method = "REML",
  knots = list(dayofyear = c(0.5, 366.5))
)
summary(SOCAT_gam_seasonal_raw_full)
plot(SOCAT_gam_seasonal_raw_full, pages = 1, shade = TRUE)

GOBM_gam_seasonal_raw_full <- gam(
  fco2 ~
    s(space_1D, bs = "cr", k = 4) +        # spatial dependency
    s(time, bs = "cr", k = 10) +       # time trend
    s(dayofyear, bs = "cc", k = 10) +  # seasonality
    ti(dayofyear, space_1D,                # interaction space/seasonality
       bs = c("cc", "cr"),
       k = c(10, 10)) +
    ti(time, dayofyear,                # interaction time/seasonality     
       bs = c("cr", "cc"),
       k = c(10, 10)),
  data = GOBM_seasonal_df,
  method = "REML",
  knots = list(dayofyear = c(0.5, 366.5))
)
summary(GOBM_gam_seasonal_raw_full)
plot(GOBM_gam_seasonal_raw_full, pages = 1, shade = TRUE)

par(mfrow=c(1,1))
############################# APPLICATION & PREDICTION ON DATA

# Predictions from GAM
SOCAT_seasonal_df$predicted <- predict(
  SOCAT_gam_seasonal_raw_full,
  newdata = SOCAT_seasonal_df,
  type = "response"
)

# Calculate spatial mean for each measurement date
SOCAT_mean_trend <- SOCAT_seasonal_df %>%
  group_by(time) %>%
  summarise(
    mean_fco2 = mean(fco2, na.rm = TRUE),
    mean_predicted = mean(predicted, na.rm = TRUE),
    .groups = "drop"
  )

### PLOT
ggplot() +
  geom_line(
    data = SOCAT_seasonal_df,
    aes(x = time, y = fco2, group = space_1D),
    colour = "grey70",
    alpha = 0.3
  ) +
  geom_line(
    data = SOCAT_mean_trend,
    aes(x = time, y = mean_fco2, colour = "Spatial mean"),
    linewidth = 0.8
  ) +
  geom_line(
    data = SOCAT_mean_trend,
    aes(x = time, y = mean_predicted, colour = "GAM prediction"),
    linewidth = 1.2
  ) +
  scale_colour_manual(
    values = c("Spatial mean" = "black", "GAM prediction" = "red")
  ) +
  labs(
    x = "Time",
    y = expression(CO[2]~flux),
    title = "CO2 flux along the path",
    subtitle = "Grey: individual pixels",
    colour = NULL
  ) +
  ylim(200, 500) +
  theme_classic() +
  theme(
    legend.position = c(0.98, 0.98),
    legend.justification = c(1, 1),
    legend.background = element_rect(fill = "white", colour = "grey80")
  )

############################# SEASONALITY & TREND EXTRACTION

# Extract the value of each term of the GAM model
SOCAT_term_mat <- predict(SOCAT_gam_seasonal_raw_full, type = "terms")
GOBM_term_mat <- predict(GOBM_gam_seasonal_raw_full, type = "terms")

# Calculate components
SOCAT_seasonal_df$trend_only <-                         # Trend only
  coef(SOCAT_gam_seasonal_raw_full)[["(Intercept)"]] +
  SOCAT_term_mat[, "s(time)"]
GOBM_seasonal_df$trend_only <-                         
  coef(GOBM_gam_seasonal_raw_full)[["(Intercept)"]] +
  GOBM_term_mat[, "s(time)"]

SOCAT_seasonal_df$seasonality_only <-                   # Seasonality only
  coef(SOCAT_gam_seasonal_raw_full)[["(Intercept)"]] +
  SOCAT_term_mat[, "s(dayofyear)"]
GOBM_seasonal_df$seasonality_only <-                   
  coef(GOBM_gam_seasonal_raw_full)[["(Intercept)"]] +
  GOBM_term_mat[, "s(dayofyear)"]

SOCAT_seasonal_df$trend_and_seasonality <-              # Both trend and seasonality
  coef(SOCAT_gam_seasonal_raw_full)[["(Intercept)"]] +
  SOCAT_term_mat[, "s(time)"] +
  SOCAT_term_mat[, "s(dayofyear)"]
GOBM_seasonal_df$trend_and_seasonality <-         
  coef(GOBM_gam_seasonal_raw_full)[["(Intercept)"]] +
  GOBM_term_mat[, "s(time)"] +
  GOBM_term_mat[, "s(dayofyear)"]
  

### PLOT
SOCAT_plot_df <- SOCAT_seasonal_df %>%
  dplyr::select(time, trend_only, seasonality_only,
                trend_and_seasonality) %>%
  pivot_longer(
    cols = -time,
    names_to = "component",
    values_to = "fco2"
  )

GOBM_plot_df <- GOBM_seasonal_df %>%
  dplyr::select(time, trend_only, seasonality_only,
                trend_and_seasonality) %>%
  pivot_longer(
    cols = -time,
    names_to = "component",
    values_to = "fco2"
  )

### COMBINE DATASETS

comparison_plot_df <- bind_rows(
  SOCAT_plot_df,
  GOBM_plot_df
)


### PLOT

ggplot(
  comparison_plot_df,
  aes(
    x = time,
    y = fco2,
    colour = component,
    linetype = dataset,
    group = interaction(component, dataset)
  )
) +
  geom_line(aes(linewidth = component)) +
  
  scale_linewidth_manual(
    values = c(
      "trend_only" = 0.8,
      "seasonality_only" = 0.8,
      "trend_and_seasonality" = 1.2
    ),
    guide = "none"
  ) +
  
  scale_colour_manual(
    values = c(
      "trend_only" = "#2878B5",
      "seasonality_only" = "#E69F00",
      "trend_and_seasonality" = "#239B56"
    ),
    labels = c(
      "trend_only" = "Long-term trend",
      "seasonality_only" = "Seasonality",
      "trend_and_seasonality" = "Trend + seasonality"
    )
  ) +
  
  scale_linetype_manual(
    values = c(
      "SOCAT" = "solid",
      "GOBM" = "dashed"
    )
  ) +
  
  labs(
    x = "Time",
    y = expression(CO[2] ~ flux),
    colour = "Component",
    linetype = "Dataset",
    title = expression("GAM decomposition of " ~ CO[2] ~ " flux"),
    subtitle = "Comparison of SOCAT (solid) and GOBM (dashed)"
  ) +
  
  theme_classic(base_size = 13) +
  theme(
    legend.position = "bottom",
    legend.box = "vertical",
    legend.text = element_text(size = 11),
    plot.title = element_text(face = "bold"),
    panel.grid.minor = element_blank()
  )
