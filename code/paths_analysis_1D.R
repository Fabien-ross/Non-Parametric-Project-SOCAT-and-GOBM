#@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
#@@@ PATH ANALYSIS (seasonal trend and etc.) @@@@
#@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@

setwd("C:/Users/ROSSET/Documents/Docs/Polimi/Stats/Project")

library(data.table)
library(ggplot2)
library(sf)
library(rnaturalearth)
library(tidyr)
library(dplyr)
library(glue)
library(lubridate)

socat_paths <- read.csv("datasets/socat_roads.csv", header=TRUE)
lon <- read.csv("datasets/lon_grid.csv", header=TRUE)
lat <- read.csv("datasets/lat_grid.csv", header=TRUE)

all_pixels <- expand.grid(
  lon = lon[[1]],
  lat = lat[[1]]
)

# remove probable errors of measure
socat_paths <- socat_paths %>%
  filter(fco2 <= 1000 | is.na(fco2)) %>%
  filter(as.Date(date) >= as.Date("2004-12-31"))

#@@@@@@@@@@@@@@@@@ PATH, VAR SELECTION | VISUALIZATION OF THE DATA
path_id = "Path 2"
y_var <- "fco2"

#@@@ HISTOGRAM OF MEASURES
socat_paths %>%
  filter(path_id == path_id) %>%
  count(date) %>%
  ggplot(aes(x = date, y = n)) +
  geom_col(fill = "grey50") +
  labs(
    title = glue("Number of observations per date along {path_id}"),
    x = "Date",
    y = "Number of rows"
  ) +
  theme_minimal()

#@@@ PATH SHAPES on every date
socat_paths %>%
  filter(path_id == path_id) %>%
  ggplot(aes(x = rank, y = .data[[y_var]], group = date, color = date)) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 1.5) +
  scale_color_grey(start = 0, end = 0.95) +
  labs(
    title = glue("Spatial distribution of {y_var} along {path_id}"),
    x = "Position along transect (pixel rank)",
    y = y_var
  ) +
  theme_minimal() +
  theme(legend.position = "none")

#@@@ TIME SERIES FOR EVERY PIXEL OF THE PATH

# Convert dates and identify the years
plot_data <- socat_paths %>%
  filter(.data$path_id == .env$path_id) %>%
  mutate(date = as.Date(date))

years <- seq(
  lubridate::year(min(plot_data$date, na.rm = TRUE)),
  lubridate::year(max(plot_data$date, na.rm = TRUE))
)

seasons <- data.frame(
  xmin = as.Date(c(
    paste0(years, "-04-01"), #april to...
    paste0(years, "-10-01")  #october
  ), format = "%Y-%m-%d"),
  xmax = as.Date(c(
    paste0(years, "-10-01"),    #october to...
    paste0(years + 1, "-04-01") #april
  ), format = "%Y-%m-%d"),
  season = rep(c("Summer", "Winter"), each = length(years))
)

ggplot(plot_data, aes(
  x = date,
  y = .data[[y_var]],
  group = rank,
  color = factor(rank)
)) +
  geom_rect(
    data = seasons,
    aes(
      xmin = xmin,
      xmax = xmax,
      ymin = -Inf,
      ymax = Inf,
      fill = season
    ),
    inherit.aes = FALSE,
    alpha = 0.2
  ) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 1.5) +
  scale_fill_manual(
    values = c(
      "Summer" = "lightyellow",
      "Winter" = "lightblue"
    )
  ) +
  scale_color_grey(start = 0, end = 0.95) +
  scale_x_date(
    date_breaks = "12 months",
    date_labels = "%b %Y"
  ) +
  labs(
    title = glue("Temporal evolution of {y_var} along {path_id}"),
    x = "Date",
    y = y_var
  ) +
  theme_minimal() +
  theme(
    legend.position = "none",
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

#@@@@@@@@@@@@@@@@@ SPLINE TRANSFORMATION

library(fda)

get_fco2_matrix <- function(path_id, k) {
  
  df <- socat_paths %>%
    filter(as.Date(date) >= as.Date("2006-12-31")) %>%
    filter(as.Date(date) <= as.Date("2019-12-31")) %>%
    dplyr::filter(.data$path_id == .env$path_id) %>%
    dplyr::mutate(
      date = as.Date(date),
      pixel = rank
    ) %>%
    dplyr::select(date, pixel, fco2) %>%
    tidyr::pivot_wider(
      names_from = pixel,
      values_from = fco2,
      names_sort = TRUE
    ) %>%
    dplyr::arrange(date) %>%
    as.data.frame()
  
  # Keep date and pixels with more than k non-NA values
  keep <- colSums(!is.na(df[, -1, drop = FALSE])) > k
  
  df <- df[, c(TRUE, keep), drop = FALSE]
  
  return(df)
}

# Example
fco2_df <- get_fco2_matrix("Path 1", 70)

head(fco2_df)
dim(fco2_df)

# Basis interpolation of data (smoothing)
time <- as.numeric(
  as.Date(fco2_df$date) - min(as.Date(fco2_df$date))
)

y <- as.matrix(fco2_df[, -1])
storage.mode(y) <- "numeric"

# Define basis
basis.1 <- create.fourier.basis(
  rangeval = range(time),
  nbasis = 41
)

basis.2 <- create.bspline.basis(
  rangeval = range(time),
  nbasis = 40,
  norder = 4
)

basis.3 <- create.bspline.basis(
  rangeval = range(time),
  nbasis = 20,
  norder = 4
)

chosen_basis <- basis.1

# Define roughness penalty
fdPar_obj <- fdPar(
  fdobj = chosen_basis,
  Lfdobj = 2,
  lambda = 1e4
)

# Fit each pixel independently
fd_list <- lapply(seq_len(ncol(y)), function(j) {
  
  valid <- is.finite(y[, j])
  
  if (sum(valid) < 15) return(NULL)
  
  smooth.basis(
    argvals = time[valid],
    y = y[valid, j],
    fdParobj = fdPar_obj
  )$fd
})

# Keep successfully fitted pixels
valid_pixels <- which(!sapply(fd_list, is.null))

fd_list <- fd_list[valid_pixels]

# Combine functional curves
fd_combined <- fd(
  coef = do.call(cbind, lapply(fd_list, coef)),
  basis = chosen_basis
)

# Plot
plot.fd(
  fd_combined,
  main = "Penalized B-spline evolution of fCO2",
  xlab = "Time (days)",
  ylab = "fCO2"
)

pca <- pca.fd(fd_combined,nharm=5,centerfns=TRUE)
plot(cumsum(pca$values)[1:35]/sum(pca$values),xlab='j',ylab='CPV',ylim=c(0.8,1))

layout(cbind(1,2))
plot(pca$harmonics[3,],col=1,ylab='FPC1',ylim=c(-0.1,0.08))
abline(h=0,lty=2)
plot(pca$harmonics[4,],col=2,ylab='FPC2',ylim=c(-0.1,0.08))



