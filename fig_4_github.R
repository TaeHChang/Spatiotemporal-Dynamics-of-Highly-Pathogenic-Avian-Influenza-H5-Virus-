################################################################################
# Figure 4: overall regional Markov-jump maps restricted to BF categories >10
#
# Inputs
#   - data/figure3/Figure3_region_transition_markov_jump_count_summary.csv
#   - data/figure4/KOR_adm/KOR_adm1.shp
#
# Plotting rules
#   - CB, CN, GG, JB, and JN are colored as administrative polygons.
#   - Sejong is colored with CB because SJ is recoded to CB in the analysis.
#   - Directed routes are shown only for BF categories >10 (for example >10,
#     >50, or >100). Categories such as ≤3 and 4–10 are excluded.
#   - Arrow width is proportional to the posterior mean Markov-jump count.
#   - No additional posterior-mean threshold or top-N filter is applied.
#   - Arrows use fixed curvature, reproducible endpoint jitter, and a white
#     underlay beneath the black geom_curve() layer.
################################################################################

# ==============================================================================
# 1. PACKAGES
# ==============================================================================

required_packages <- c(
  "sf", "readr", "dplyr", "stringr",
  "ggplot2", "patchwork", "scales"
)

missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]

if (length(missing_packages) > 0L) {
  stop(
    "Install these packages before running the script: ",
    paste(missing_packages, collapse = ", "),
    call. = FALSE
  )
}

suppressPackageStartupMessages({
  library(sf)
  library(readr)
  library(dplyr)
  library(stringr)
  library(ggplot2)
  library(patchwork)
  library(scales)
})

# ==============================================================================
# 2. EXACT PATHS
# ==============================================================================

# Run the script from the repository root, or set HPAI_PROJECT_ROOT
# to the repository root before sourcing this file.
project_root <- Sys.getenv("HPAI_PROJECT_ROOT", unset = ".")

transition_dir <- file.path(project_root, "data", "figure3")
map_dir <- file.path(project_root, "data", "figure4", "KOR_adm")
output_dir <- file.path(project_root, "outputs", "figure4")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

transition_exact <- file.path(
  transition_dir,
  "Figure3_region_transition_markov_jump_count_summary.csv"
)

adm1_exact <- file.path(
  map_dir,
  "KOR_adm1.shp"
)

find_numbered_csv <- function(directory, stem) {
  pattern <- paste0(
    "^",
    stringr::str_replace_all(
      stem,
      "([.()\\[\\]{}+*?^$|\\\\])",
      "\\\\\\1"
    ),
    "(?:[[:space:]]*\\([0-9]+\\))?\\.csv$"
  )
  
  hits <- list.files(
    directory,
    pattern = pattern,
    full.names = TRUE,
    ignore.case = TRUE
  )
  
  if (length(hits) == 0L) {
    return(NA_character_)
  }
  
  hits <- hits[
    order(file.info(hits)$mtime, decreasing = TRUE)
  ]
  
  hits[[1]]
}

transition_file <- if (file.exists(transition_exact)) {
  transition_exact
} else {
  find_numbered_csv(
    transition_dir,
    "Figure3_region_transition_markov_jump_count_summary"
  )
}

if (is.na(transition_file)) {
  stop(
    "Could not find the transition CSV in:\n",
    transition_dir,
    "\n\nExpected filename:\n",
    basename(transition_exact),
    call. = FALSE
  )
}

adm1_file <- if (file.exists(adm1_exact)) {
  adm1_exact
} else {
  adm1_hits <- list.files(
    map_dir,
    pattern = "adm1.*\\.shp$",
    full.names = TRUE,
    recursive = TRUE,
    ignore.case = TRUE
  )
  
  if (length(adm1_hits) == 0L) {
    stop(
      "Could not find an ADM1 shapefile in:\n",
      map_dir,
      "\n\nExpected filename:\n",
      basename(adm1_exact),
      call. = FALSE
    )
  }
  
  adm1_hits <- adm1_hits[
    order(file.info(adm1_hits)$mtime, decreasing = TRUE)
  ]
  
  adm1_hits[[1]]
}

message("Transition CSV: ", transition_file)
message("ADM1 shapefile: ", adm1_file)

# ==============================================================================
# 3. READ THE COMPACT TRANSITION SUMMARY
# ==============================================================================

read_transition_csv_flexible <- function(path) {
  encodings <- c("UTF-8", "CP949", "EUC-KR", "latin1")
  required <- c(
    "period", "source", "sink", "table_estimate", "BF"
  )
  diagnostics <- list()
  
  for (encoding_value in encodings) {
    attempt <- try(
      readr::read_csv(
        path,
        locale = readr::locale(encoding = encoding_value),
        show_col_types = FALSE,
        progress = FALSE,
        name_repair = "minimal"
      ),
      silent = TRUE
    )
    
    if (inherits(attempt, "try-error")) {
      next
    }
    
    names(attempt) <- trimws(
      sub("^\ufeff", "", names(attempt))
    )
    diagnostics[[encoding_value]] <- names(attempt)
    
    if (all(required %in% names(attempt))) {
      message(
        "Transition CSV read using ", encoding_value,
        "; columns: ",
        paste(names(attempt), collapse = ", ")
      )
      return(attempt)
    }
  }
  
  diagnostic_text <- if (length(diagnostics) == 0L) {
    "No readable header was detected."
  } else {
    paste(
      vapply(
        names(diagnostics),
        function(enc) {
          paste0(
            enc, ": ",
            paste(diagnostics[[enc]], collapse = ", ")
          )
        },
        character(1)
      ),
      collapse = "\n"
    )
  }
  
  stop(
    "Could not read the transition CSV with the required columns.\n",
    "Required: period, source, sink, table_estimate, BF\n\n",
    "Detected columns by encoding:\n",
    diagnostic_text,
    call. = FALSE
  )
}

transition_raw <- read_transition_csv_flexible(
  transition_file
)

parse_posterior_mean <- function(x) {
  # Examples:
  #   1.31 (95% HPD 0.00-4.00)
  #   <0.01 (95% HPD 0.00-0.00)
  suppressWarnings(
    readr::parse_number(
      as.character(x),
      locale = readr::locale(decimal_mark = ".")
    )
  )
}

bf_category_is_greater_than_10 <- function(x) {
  bf_text <- stringr::str_squish(as.character(x))
  bf_number <- suppressWarnings(
    readr::parse_number(
      bf_text,
      locale = readr::locale(decimal_mark = ".")
    )
  )
  
  # Categorical labels:
  #   >10, >50, >100, etc. are retained.
  categorical_gt <- stringr::str_detect(
    bf_text,
    "^\\s*>\\s*"
  ) & !is.na(bf_number) & bf_number >= 10
  
  # Also support a future file containing numeric BF values directly.
  plain_numeric <- stringr::str_detect(
    bf_text,
    "^\\s*[0-9]+(?:\\.[0-9]+)?\\s*$"
  ) & !is.na(bf_number) & bf_number > 10
  
  categorical_gt | plain_numeric
}

transition_df <- transition_raw %>%
  transmute(
    period = as.character(period),
    source = stringr::str_squish(as.character(source)),
    sink = stringr::str_squish(as.character(sink)),
    route = if ("route" %in% names(transition_raw)) {
      as.character(route)
    } else {
      paste(source, sink, sep = " -> ")
    },
    table_estimate = as.character(table_estimate),
    BF_category = stringr::str_squish(as.character(BF)),
    posterior_mean = parse_posterior_mean(table_estimate),
    BF_gt_10 = bf_category_is_greater_than_10(BF)
  ) %>%
  mutate(
    source = if_else(source == "SJ", "CB", source),
    sink = if_else(sink == "SJ", "CB", sink)
  ) %>%
  filter(
    period %in% c("2016-2018", "2020-2024"),
    source != sink,
    is.finite(posterior_mean)
  ) %>%
  group_by(period, source, sink) %>%
  summarise(
    posterior_mean = max(posterior_mean, na.rm = TRUE),
    table_estimate = first(table_estimate),
    BF_category = first(BF_category),
    BF_gt_10 = any(BF_gt_10),
    .groups = "drop"
  )

# ==============================================================================
# 4. READ ADM1 AND IDENTIFY THE PROVINCE FIELD
# ==============================================================================

Korea_raw <- sf::st_read(
  adm1_file,
  quiet = TRUE,
  stringsAsFactors = FALSE
) %>%
  sf::st_make_valid() %>%
  sf::st_transform(4326)

normalize_admin_text <- function(x) {
  x <- as.character(x)
  x[is.na(x)] <- ""
  
  x %>%
    stringr::str_to_lower() %>%
    stringr::str_replace_all("[[:space:]_.\\-'/()]", "")
}

province_code_from_value <- function(x) {
  raw <- trimws(as.character(x))
  upper <- toupper(raw)
  key <- normalize_admin_text(raw)
  
  valid_codes <- c(
    "SU", "BS", "DG", "IC", "GJ", "DJ", "US", "SJ",
    "GG", "GW", "CB", "CN", "JB", "JN", "GB", "GN", "JJ"
  )
  
  suffix_code <- stringr::str_match(
    upper,
    "(?:^|[._-])(SU|BS|DG|IC|GJ|DJ|US|SJ|GG|GW|CB|CN|JB|JN|GB|GN|JJ)$"
  )[, 2]
  
  numeric_code <- suppressWarnings(as.integer(raw))
  
  dplyr::case_when(
    upper %in% valid_codes ~ upper,
    !is.na(suffix_code) ~ suffix_code,
    
    numeric_code == 11L ~ "SU",
    numeric_code == 26L ~ "BS",
    numeric_code == 27L ~ "DG",
    numeric_code == 28L ~ "IC",
    numeric_code == 29L ~ "GJ",
    numeric_code == 30L ~ "DJ",
    numeric_code == 31L ~ "US",
    numeric_code == 36L ~ "SJ",
    numeric_code == 41L ~ "GG",
    numeric_code %in% c(42L, 51L) ~ "GW",
    numeric_code == 43L ~ "CB",
    numeric_code == 44L ~ "CN",
    numeric_code %in% c(45L, 52L) ~ "JB",
    numeric_code == 46L ~ "JN",
    numeric_code == 47L ~ "GB",
    numeric_code == 48L ~ "GN",
    numeric_code == 50L ~ "JJ",
    
    stringr::str_detect(
      key,
      "^(seoul|seoulspecialcity|서울|서울특별시)$"
    ) ~ "SU",
    stringr::str_detect(
      key,
      "^(busan|busanmetropolitancity|부산|부산광역시)$"
    ) ~ "BS",
    stringr::str_detect(
      key,
      "^(daegu|daegumetropolitancity|대구|대구광역시)$"
    ) ~ "DG",
    stringr::str_detect(
      key,
      "^(incheon|incheonmetropolitancity|인천|인천광역시)$"
    ) ~ "IC",
    stringr::str_detect(
      key,
      "^(gwangju|gwangjumetropolitancity|광주|광주광역시)$"
    ) ~ "GJ",
    stringr::str_detect(
      key,
      "^(daejeon|daejeonmetropolitancity|대전|대전광역시)$"
    ) ~ "DJ",
    stringr::str_detect(
      key,
      "^(ulsan|ulsanmetropolitancity|울산|울산광역시)$"
    ) ~ "US",
    stringr::str_detect(
      key,
      "^(sejong|sejongcity|sejongspecialselfgoverningcity|세종|세종시|세종특별자치시)$"
    ) ~ "SJ",
    
    stringr::str_detect(
      key,
      "^(gyeonggi|gyeonggido|kyonggi|kyonggido|경기|경기도)$"
    ) ~ "GG",
    stringr::str_detect(
      key,
      "^(gangwon|gangwondo|gangwonstate|kangwon|kangwondo|강원|강원도|강원특별자치도)$"
    ) ~ "GW",
    stringr::str_detect(
      key,
      "^(chungcheongbuk|chungcheongbukdo|chungchongbuk|chungchongbukdo|northchungcheong|chungbuk|충북|충청북도)$"
    ) ~ "CB",
    stringr::str_detect(
      key,
      "^(chungcheongnam|chungcheongnamdo|chungchongnam|chungchongnamdo|southchungcheong|chungnam|충남|충청남도)$"
    ) ~ "CN",
    stringr::str_detect(
      key,
      "^(jeollabuk|jeollabukdo|chollabuk|chollabukdo|northjeolla|jeonbuk|전북|전라북도|전북특별자치도)$"
    ) ~ "JB",
    stringr::str_detect(
      key,
      "^(jeollanam|jeollanamdo|chollanam|chollanamdo|southjeolla|jeonnam|전남|전라남도)$"
    ) ~ "JN",
    stringr::str_detect(
      key,
      "^(gyeongsangbuk|gyeongsangbukdo|kyongsangbuk|kyongsangbukdo|northgyeongsang|gyeongbuk|경북|경상북도)$"
    ) ~ "GB",
    stringr::str_detect(
      key,
      "^(gyeongsangnam|gyeongsangnamdo|kyongsangnam|kyongsangnamdo|southgyeongsang|gyeongnam|경남|경상남도)$"
    ) ~ "GN",
    stringr::str_detect(
      key,
      "^(jeju|jejudo|jejuprovince|jejuspecialselfgoverningprovince|제주|제주도|제주특별자치도)$"
    ) ~ "JJ",
    
    TRUE ~ NA_character_
  )
}

detect_province_column <- function(x) {
  attributes <- sf::st_drop_geometry(x)
  
  preferred_names <- c(
    "NAME_1", "name_1", "NAME1", "NL_NAME_1", "VARNAME_1",
    "CTP_ENG_NM", "CTP_KOR_NM", "CTPRVN_NM", "CTPRVN_CD",
    "SIDO_NM", "SIDO_ENG_NM", "ADM1_EN", "ADM1_KO",
    "ENG_NM", "KOR_NM", "Province", "province",
    "HASC_1", "ISO_1"
  )
  
  usable_columns <- names(attributes)[vapply(
    attributes,
    function(column) {
      is.character(column) ||
        is.factor(column) ||
        is.numeric(column) ||
        is.integer(column)
    },
    logical(1)
  )]
  
  candidate_columns <- unique(c(
    intersect(preferred_names, usable_columns),
    usable_columns
  ))
  
  scores <- lapply(candidate_columns, function(column_name) {
    mapped <- province_code_from_value(
      attributes[[column_name]]
    )
    
    tibble(
      column = column_name,
      mapped_rows = sum(!is.na(mapped)),
      mapped_distinct = length(unique(stats::na.omit(mapped)))
    )
  }) %>%
    bind_rows() %>%
    arrange(
      desc(mapped_distinct),
      desc(mapped_rows)
    )
  
  if (
    nrow(scores) == 0L ||
    scores$mapped_distinct[[1]] < 5L
  ) {
    stop(
      "Could not identify an ADM1 province-name/code field.\n",
      "Shapefile columns:\n  ",
      paste(names(attributes), collapse = ", "),
      call. = FALSE
    )
  }
  
  selected_column <- scores$column[[1]]
  
  message(
    "Province field detected: ",
    selected_column
  )
  
  list(
    column = selected_column,
    codes = province_code_from_value(
      attributes[[selected_column]]
    ),
    scores = scores
  )
}

province_detection <- detect_province_column(
  Korea_raw
)

focal_states <- c("CB", "CN", "GG", "JB", "JN")

Korea <- Korea_raw %>%
  mutate(
    Province_code = province_detection$codes,
    Map_state = case_when(
      Province_code == "SJ" ~ "CB",
      Province_code %in% focal_states ~ Province_code,
      TRUE ~ "Others"
    )
  )

# Figure 1 province colors
region_colors <- c(
  "CB" = "#2C75AA",
  "CN" = "#A8D3E3",
  "GG" = "#F8F6BD",
  "JB" = "#F3A962",
  "JN" = "#CB1F1F",
  "Others" = "#FAFAFA"
)

# ==============================================================================
# 5. CREATE ONE REFERENCE POINT PER MODEL STATE
# ==============================================================================

# Focal provinces are dissolved by analysis state. All remaining ADM1 polygons
# are dissolved into the grouped state Others.
suppressWarnings({
  state_centroids <- Korea %>%
    group_by(Map_state) %>%
    summarise(
      geometry = sf::st_union(geometry),
      .groups = "drop"
    ) %>%
    sf::st_transform(5179) %>%
    sf::st_centroid() %>%
    sf::st_transform(4326) %>%
    mutate(
      lon = sf::st_coordinates(.)[, 1],
      lat = sf::st_coordinates(.)[, 2],
      state = as.character(Map_state)
    ) %>%
    sf::st_drop_geometry() %>%
    select(state, lon, lat) %>%
    bind_rows(
      tibble(
        state = "wild",
        lon = 130.40,
        lat = 37.00
      )
    )
})

required_state_points <- unique(c(
  transition_df$source,
  transition_df$sink
))

missing_state_points <- setdiff(
  required_state_points,
  state_centroids$state
)

if (length(missing_state_points) > 0L) {
  stop(
    "No coordinate was created for model state(s): ",
    paste(missing_state_points, collapse = ", "),
    call. = FALSE
  )
}

# ==============================================================================
# 6. SELECT ROUTES BY BF CATEGORY
# ==============================================================================

# Keep all route categories explicitly defined as greater than 10:
#   >10, >50, >100, and any analogous future category.
# No posterior-mean threshold and no top-N selection are applied.
routes_to_plot <- transition_df %>%
  filter(BF_gt_10)

if (nrow(routes_to_plot) == 0L) {
  stop(
    "No routes matched the BF >10 category rule.\n",
    "BF categories detected:\n  ",
    paste(
      sort(unique(transition_df$BF_category)),
      collapse = ", "
    ),
    call. = FALSE
  )
}

message(
  "BF categories retained: ",
  paste(
    sort(unique(routes_to_plot$BF_category)),
    collapse = ", "
  )
)
message(
  "BF categories excluded: ",
  paste(
    sort(unique(
      transition_df$BF_category[!transition_df$BF_gt_10]
    )),
    collapse = ", "
  )
)

jitter_deg <- 0.05
arrow_curvature <- -0.80

prepare_arrow_data <- function(
    period_value,
    random_seed) {
  
  set.seed(random_seed)
  
  routes_to_plot %>%
    filter(period == period_value) %>%
    arrange(source, sink) %>%
    left_join(
      state_centroids,
      by = c("source" = "state")
    ) %>%
    rename(
      lon_src = lon,
      lat_src = lat
    ) %>%
    left_join(
      state_centroids,
      by = c("sink" = "state")
    ) %>%
    rename(
      lon_sink = lon,
      lat_sink = lat
    ) %>%
    mutate(
      lon_src2 =
        lon_src + runif(n(), -jitter_deg, jitter_deg),
      lat_src2 =
        lat_src + runif(n(), -jitter_deg, jitter_deg),
      lon_sink2 =
        lon_sink + runif(n(), -jitter_deg, jitter_deg),
      lat_sink2 =
        lat_sink + runif(n(), -jitter_deg, jitter_deg)
    )
}

arrow_df_2016_2018 <- prepare_arrow_data(
  "2016-2018",
  random_seed = 123
)

arrow_df_2020_2024 <- prepare_arrow_data(
  "2020-2024",
  random_seed = 456
)

max_posterior_mean <- max(
  routes_to_plot$posterior_mean,
  na.rm = TRUE
)

# The same linewidth scale is used in both periods.
linewidth_limits <- c(
  0,
  max_posterior_mean + 1.5
)

sharper_arrow <- grid::arrow(
  length = grid::unit(0.40, "cm"),
  type = "closed",
  angle = 20
)

# ==============================================================================
# 7. PLOT FUNCTION
# ==============================================================================

period_titles <- c(
  `2016-2018` = "October 2016–March 2018",
  `2020-2024` = "October 2020–March 2024"
)

make_overall_map <- function(
    arrow_data,
    period_value) {
  
  ggplot() +
    geom_sf(
      data = Korea,
      aes(fill = Map_state),
      color = "grey70",
      linewidth = 0.30,
      alpha = 0.60
    ) +
    scale_fill_manual(
      values = region_colors,
      breaks = names(region_colors),
      drop = FALSE,
      guide = "none"
    ) +
    
    # White underlay from the original code
    geom_curve(
      data = arrow_data,
      aes(
        x = lon_src2,
        y = lat_src2,
        xend = lon_sink2,
        yend = lat_sink2,
        linewidth = posterior_mean + 1.5
      ),
      curvature = arrow_curvature,
      color = "white",
      arrow = sharper_arrow,
      lineend = "round",
      inherit.aes = FALSE,
      show.legend = FALSE
    ) +
    
    # Black arrow from the original code
    geom_curve(
      data = arrow_data,
      aes(
        x = lon_src2,
        y = lat_src2,
        xend = lon_sink2,
        yend = lat_sink2,
        linewidth = posterior_mean
      ),
      curvature = arrow_curvature,
      color = "black",
      arrow = sharper_arrow,
      lineend = "round",
      alpha = 0.90,
      inherit.aes = FALSE,
      show.legend = FALSE
    ) +
    
    scale_linewidth_continuous(
      limits = linewidth_limits,
      range = c(0.50, 4.00),
      guide = "none"
    ) +
    
    coord_sf(
      xlim = c(124.5, 130.8),
      ylim = c(33.0, 38.8),
      expand = FALSE
    ) +
    
    labs(
      title = period_titles[[period_value]],
      x = NULL,
      y = NULL
    ) +
    
    theme_minimal(base_size = 11) +
    theme(
      panel.grid = element_blank(),
      axis.text = element_blank(),
      axis.title = element_blank(),
      axis.ticks = element_blank(),
      plot.title = element_text(
        face = "bold",
        size = 13,
        hjust = 0.5,
        margin = margin(b = 8)
      ),
      plot.margin = margin(6, 6, 6, 6)
    )
}

# ==============================================================================
# 8. BUILD, SAVE, AND DISPLAY
# ==============================================================================

figure4_2016_2018 <- make_overall_map(
  arrow_df_2016_2018,
  "2016-2018"
)

figure4_2020_2024 <- make_overall_map(
  arrow_df_2020_2024,
  "2020-2024"
)

figure4_combined <- (
  figure4_2016_2018 |
    figure4_2020_2024
) +
  patchwork::plot_layout(widths = c(1, 1))

save_three_formats <- function(
    plot_object,
    file_stem,
    width,
    height) {
  
  ggsave(
    paste0(file_stem, ".pdf"),
    plot = plot_object,
    width = width,
    height = height,
    units = "in",
    bg = "white"
  )
  
  ggsave(
    paste0(file_stem, ".tiff"),
    plot = plot_object,
    width = width,
    height = height,
    units = "in",
    dpi = 600,
    compression = "lzw",
    bg = "white"
  )
  
  ggsave(
    paste0(file_stem, ".png"),
    plot = plot_object,
    width = width,
    height = height,
    units = "in",
    dpi = 300,
    bg = "white"
  )
}

save_three_formats(
  figure4_2016_2018,
  file.path(
    output_dir,
    "Figure4A_BF_gt10_2016_2018"
  ),
  width = 7.2,
  height = 7.2
)

save_three_formats(
  figure4_2020_2024,
  file.path(
    output_dir,
    "Figure4B_BF_gt10_2020_2024"
  ),
  width = 7.2,
  height = 7.2
)

save_three_formats(
  figure4_combined,
  file.path(
    output_dir,
    "Figure4_BF_gt10_combined"
  ),
  width = 13.8,
  height = 7.2
)

readr::write_csv(
  bind_rows(
    arrow_df_2016_2018 %>%
      mutate(period = "2016-2018", .before = 1),
    arrow_df_2020_2024 %>%
      mutate(period = "2020-2024", .before = 1)
  ),
  file.path(
    output_dir,
    "Figure4_routes_displayed.csv"
  )
)

readr::write_csv(
  province_detection$scores,
  file.path(
    output_dir,
    "Figure4_ADM1_field_detection.csv"
  )
)

print(figure4_2016_2018)
print(figure4_2020_2024)
print(figure4_combined)

message("\nFigure 4 completed.")
message(
  "2016–2018 arrows drawn: ",
  nrow(arrow_df_2016_2018)
)
message(
  "2020–2024 arrows drawn: ",
  nrow(arrow_df_2020_2024)
)
message(
  "Route-selection criterion: BF category >10 ",
  "(including >10, >50, >100, etc.)"
)
message("Outputs saved to: ", output_dir)




