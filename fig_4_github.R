###########################################################
############################# Region jump pattern
###########################################################


# ==============================================================================
# 1. Load Required Libraries
# ==============================================================================
library(sf)        
library(readr)
library(dplyr)     
library(tidyr)     
library(ggplot2)

# ==============================================================================
# 2. 
# ==============================================================================
jump_counts_cleaned <- read.csv("jump_counts_cleaned_2016_18.csv")
Korea <- st_read(dsn = "KOR_adm1.shp")

Korea <- Korea %>%
  dplyr::rename(Province = NAME_1) %>%          
  mutate(
    Province = recode(
      Province,
      "Ulsan" = "US", "Sejong" = "SJ", "Gyeonggi-do" = "GG", "Gangwon-do" = "GW",
      "Chungcheongbuk-do" = "CB", "Chungcheongnam-do" = "CN", "Jeollabuk-do" = "JB",
      "Jeollanam-do" = "JN", "Gyeongsangbuk-do" = "GB", "Gyeongsangnam-do" = "GN"
    )
  )

# 
suppressWarnings({
  province_centroids <- Korea %>%
    st_centroid() %>%
    mutate(
      lon = st_coordinates(.)[, 1],
      lat = st_coordinates(.)[, 2]
    ) %>%
    st_drop_geometry() %>%  
    dplyr::select(Province, lon, lat) %>%
    add_row(
      Province = "wild",
      lon      = 130.40,
      lat      = 37.0
    )
})

# ==============================================================================
# 3. Bayes Factor(BF) 
# ==============================================================================
spread_BF <- read_delim("spread.txt", delim = "\t", escape_double = FALSE, trim_ws = TRUE)

spread_BF_cleaned <- spread_BF %>%
  dplyr::rename(BF = BAYES_FACTOR, source = FROM, sink = TO) %>%
  mutate(
    source = case_when(source == "SJ" ~ "CB",  TRUE ~ source),
    sink   = case_when(sink == "SJ" ~ "CB", TRUE ~ sink)
  ) %>%
  group_by(source, sink) %>%
  summarise(BF = max(BF, na.rm = TRUE), .groups = "drop") 

# BF > 10 AND mean_proportion >= 5%
jump_count_BF <- jump_counts_cleaned %>%          
  left_join(spread_BF_cleaned, by = c("source", "sink")) %>% 
  arrange(desc(BF)) %>% 
  filter(BF > 10) %>% 
  filter(mean_proportion >= 5) # < 5% excluded for clarity

# ==============================================================================
# 4. 
# ==============================================================================
region_colors <- c(
  "CN" = "#80b1d3", "GG" = "#8dd3c7", "JB" = "#bebada", 
  "CB" = "#ffffb3", "JN" = "#fb8072"
)

Korea_colored <- Korea %>%
  mutate(
    fill_color = ifelse(Province %in% names(region_colors),
                        region_colors[Province], "#fafafa")
  )

arrow_df <- jump_count_BF %>% 
  left_join(province_centroids, by = c("source" = "Province")) %>%
  dplyr::rename(lon_src = lon, lat_src = lat) %>%
  left_join(province_centroids, by = c("sink" = "Province")) %>%
  dplyr::rename(lon_sink = lon, lat_sink = lat) %>%
  filter(!is.na(lon_src), !is.na(lon_sink))

# Jittering 
set.seed(123)                  
jitter_deg <- 0.05             

arrow_df_jit <- arrow_df %>%
  mutate(
    lon_src2  = lon_src  + runif(n(), -jitter_deg, jitter_deg),
    lat_src2  = lat_src  + runif(n(), -jitter_deg, jitter_deg),
    lon_sink2 = lon_sink + runif(n(), -jitter_deg, jitter_deg),
    lat_sink2 = lat_sink + runif(n(), -jitter_deg, jitter_deg)
  ) %>%
  group_by(source, sink) %>%                 
  slice_max(order_by = mean_proportion, n = 1, with_ties = FALSE) %>%  
  ungroup()

# ==============================================================================
# 5. ggplot2 
# ==============================================================================
sharper_arrow <- arrow(length = unit(0.40, "cm"), type = "closed", angle = 20)

ggplot() +
  geom_sf(
    data  = Korea_colored,
    aes(fill = fill_color),
    color  = "gray70", linewidth = 0.3, alpha = 0.6
  ) +
  scale_fill_identity() + 
  

  geom_curve(
    data = arrow_df_jit,
    aes(x = lon_src2, y = lat_src2,
        xend = lon_sink2, yend = lat_sink2,
        linewidth = mean_proportion + 1.5), 
    curvature = -0.80, color = "white", arrow = sharper_arrow, lineend = "round"
  ) +
  

  geom_curve(
    data = arrow_df_jit,
    aes(x = lon_src2, y = lat_src2,
        xend = lon_sink2, yend = lat_sink2,
        linewidth = mean_proportion),        
    curvature = -0.80, color = "black", arrow = sharper_arrow, lineend = "round", alpha = 0.9
  ) +
  
  scale_linewidth_continuous(range = c(0.5, 4), guide = "none") + 
  labs(title = "Avian Influenza Spread Dynamics Between Provinces",
       subtitle = "Connections supported by BF > 10. Transitions < 5% excluded for clarity.",
       x = NULL, y = NULL) +
  theme_minimal() +
  theme(
    panel.grid = element_blank(),
    axis.text = element_blank() 
  )







