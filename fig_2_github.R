

################################################################################
# Figure 2: posterior Markov-jump counts and Markov rewards from BEAST 1.10.4
# complete-history logs and posterior tree files
#
# GitHub-ready single-file script
#
# Outputs
#   1. Directed host-transition Markov-jump counts with posterior means and
#      95% HPD intervals.
#   2. Markov rewards for domestic Anseriformes and domestic Galliformes,
#      plotted as points with 95% HPD intervals.
#   3. Raw monthly wild-to-poultry Markov-jump counts for October-March,
#      plotted as posterior means with 95% HPD intervals.
#
# Important interpretation
#   - Each completeHistory_1 row is treated as one retained posterior
#     stochastic history.
#   - Route/month combinations with no event are retained as zero counts.
#   - Monthly counts are NOT converted to proportions.
#   - Monthly counts are NOT divided by the number of epidemic seasons.
#   - Absolute monthly counts should therefore be interpreted primarily within
#     each analysis window, because the two windows differ in duration.
#   - BSSVS Bayes factors and Markov-jump magnitudes are separate quantities.
#
# Required R packages
#   stringr, dplyr, tidyr, purrr, lubridate, coda, ggplot2
#
# Install once if needed:
# install.packages(c(
#   "stringr", "dplyr", "tidyr", "purrr",
#   "lubridate", "coda", "ggplot2"
# ))
################################################################################

# ==============================================================================
# 0. USER SETTINGS -- edit only this section for local execution
# ==============================================================================

# Each input directory must contain:
#   - combined_Host_group.jumpHistory.log (or a close filename variation)
#   - combined_tree (or a close filename variation)
#
# Relative paths are recommended for a public GitHub repository. Absolute local
# paths may also be used in a private copy, but should not be committed.

input_dir_2016_2018 <- file.path(
  "data", "raw", "season_2016_2018_host"
)

input_dir_2020_2024 <- file.path(
  "data", "raw", "season_2020_2024_host"
)

output_root <- file.path("results", "figure2")

# Use "all_history" to replace the former across-phylogeny route proportions
# with actual route-specific counts. Other options are "continuous_window" and
# "epidemic_months".
overall_event_scope <- "all_history"

# Analysis windows use an exclusive endpoint.
analysis_periods <- list(
  list(
    input_dir = input_dir_2016_2018,
    period_label = "2016-2018",
    window_start = "2016-10-01 00:00:00",
    window_end = "2018-04-01 00:00:00",
    panel_network = "B",
    panel_monthly = "C"
  ),
  list(
    input_dir = input_dir_2020_2024,
    period_label = "2020-2024",
    window_start = "2020-10-01 00:00:00",
    window_end = "2024-04-01 00:00:00",
    panel_network = "E",
    panel_monthly = "F"
  )
)

# ==============================================================================
# 1. GENERIC HELPER FUNCTIONS
# ==============================================================================
required_packages <- c(
  "stringr", "dplyr", "tidyr", "purrr", "lubridate", "coda", "ggplot2"
)

missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]

if (length(missing_packages) > 0L) {
  stop(
    "Install the following packages before running the analysis: ",
    paste(missing_packages, collapse = ", "),
    call. = FALSE
  )
}

suppressPackageStartupMessages({
  library(stringr)
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(lubridate)
  library(coda)
  library(ggplot2)
})

empty_event_table <- function() {
  tibble(
    site = integer(),
    height = numeric(),
    source = character(),
    sink = character()
  )
}

parse_complete_history <- function(x) {
  # BEAST compact-history tuple:
  # {trait_site, height_before_MRST, source_state, destination_state}
  pattern <- "\\{([0-9]+),([0-9eE+.-]+),([^,{}]+),([^,{}]+)\\}"
  matches <- stringr::str_match_all(x, pattern)[[1]]

  if (nrow(matches) == 0L) {
    return(empty_event_table())
  }

  out <- tibble(
    site = as.integer(matches[, 2]),
    height = as.numeric(matches[, 3]),
    source = stringr::str_squish(matches[, 4]),
    sink = stringr::str_squish(matches[, 5])
  )

  if (anyNA(out$site) || anyNA(out$height) || any(out$height < 0)) {
    stop("Invalid trait-site index or event height in completeHistory_1.")
  }

  out
}

hpd95 <- function(x) {
  x <- as.numeric(x)

  if (!length(x)) {
    return(c(lower = NA_real_, upper = NA_real_))
  }

  if (length(unique(x)) == 1L) {
    return(c(lower = x[[1]], upper = x[[1]]))
  }

  interval <- coda::HPDinterval(coda::as.mcmc(x), prob = 0.95)
  c(
    lower = unname(interval[1, "lower"]),
    upper = unname(interval[1, "upper"])
  )
}

posterior_summary <- function(x) {
  x <- as.numeric(x)
  interval <- hpd95(x)

  tibble(
    n_draws = length(x),
    posterior_mean = mean(x),
    posterior_median = median(x),
    hpd_lower = interval[["lower"]],
    hpd_upper = interval[["upper"]],
    posterior_pr_gt_0 = mean(x > 0)
  )
}

clean_state_label <- function(x) {
  stringr::str_squish(stringr::str_remove(x, "\\s+[0-9]+$"))
}

recode_by_named_vector <- function(x, recode_map = NULL) {
  if (is.null(recode_map) || length(recode_map) == 0L) {
    return(x)
  }

  if (is.null(names(recode_map)) || any(names(recode_map) == "")) {
    stop("recode_map must be a named character vector.")
  }

  idx <- match(x, names(recode_map))
  replace <- !is.na(idx)
  x[replace] <- unname(recode_map[idx[replace]])
  x
}

read_complete_history_log <- function(history_file) {
  if (!file.exists(history_file)) {
    stop("History file does not exist: ", history_file)
  }

  history_df <- read.delim(
    history_file,
    header = TRUE,
    sep = "\t",
    quote = "",
    comment.char = "",
    fill = TRUE,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )

  required <- c("state", "completeHistory_1")
  missing <- setdiff(required, names(history_df))
  if (length(missing)) {
    stop("Missing required column(s): ", paste(missing, collapse = ", "))
  }

  history_df <- history_df %>%
    mutate(
      row_id = row_number(),
      state = as.numeric(state)
    )

  if (anyNA(history_df$state)) {
    stop("One or more MCMC state values could not be converted to numeric.")
  }

  # A decrease in raw MCMC state marks the beginning of a newly concatenated
  # chain. row_id is retained to guarantee unique draw IDs.
  state_reset <- c(TRUE, diff(history_df$state) < 0)

  history_df <- history_df %>%
    mutate(
      chain_id = cumsum(state_reset),
      draw_id = sprintf(
        "chain%02d_state%012.0f_row%06d",
        chain_id,
        state,
        row_id
      ),
      history_count = as.integer(
        stringr::str_match(
          completeHistory_1,
          "\\}\\s+([0-9]+)\\s*$"
        )[, 2]
      )
    )

  if (anyDuplicated(history_df$draw_id)) {
    stop("Constructed draw_id values are not unique.")
  }
  if (anyNA(history_df$history_count)) {
    stop("Could not extract the trailing event count from every history row.")
  }

  events <- purrr::map2_dfr(
    history_df$draw_id,
    history_df$completeHistory_1,
    function(draw_id, history_string) {
      parsed <- parse_complete_history(history_string)
      if (!nrow(parsed)) {
        return(tibble())
      }
      mutate(parsed, draw_id = draw_id, .before = 1)
    }
  )

  parsed_counts <- events %>%
    count(draw_id, name = "parsed_count")

  validation <- history_df %>%
    dplyr::select(any_of(c(
      "row_id", "chain_id", "state", "draw_id",
      "totalChangeCount", "history_count"
    ))) %>%
    left_join(parsed_counts, by = "draw_id") %>%
    mutate(
      parsed_count = replace_na(parsed_count, 0L),
      parser_matches_history = parsed_count == history_count
    )

  if ("totalChangeCount" %in% names(validation)) {
    validation <- validation %>%
      mutate(
        totalChangeCount = as.integer(totalChangeCount),
        parser_matches_totalChangeCount = parsed_count == totalChangeCount
      )
  }

  if (any(!validation$parser_matches_history)) {
    print(validation %>% filter(!parser_matches_history))
    stop("Parsed tuple count does not match the complete-history count.")
  }

  list(
    history = history_df,
    events = events,
    validation = validation
  )
}

add_calendar_time <- function(events, reference_date) {
  reference_time <- as.POSIXct(as.Date(reference_date), tz = "UTC")

  events %>%
    mutate(
      event_time = reference_time - height * 365.25 * 24 * 60 * 60,
      event_date = as.Date(event_time, tz = "UTC"),
      year = lubridate::year(event_time),
      month = lubridate::month(event_time)
    )
}

make_route_draws <- function(events, all_draw_ids, state_levels) {
  route_grid <- tidyr::expand_grid(
    draw_id = all_draw_ids,
    source = state_levels,
    sink = state_levels
  ) %>%
    filter(source != sink)

  events %>%
    filter(
      source %in% state_levels,
      sink %in% state_levels,
      source != sink
    ) %>%
    count(draw_id, source, sink, name = "jump_count") %>%
    right_join(route_grid, by = c("draw_id", "source", "sink")) %>%
    mutate(jump_count = replace_na(jump_count, 0L))
}

summarise_filter_stage <- function(events, stage, all_draw_ids) {
  per_draw <- tibble(draw_id = all_draw_ids) %>%
    left_join(events %>% count(draw_id, name = "n_events"), by = "draw_id") %>%
    mutate(n_events = replace_na(n_events, 0L))

  tibble(
    stage = stage,
    total_event_rows = sum(per_draw$n_events),
    posterior_draws = nrow(per_draw),
    mean_events_per_draw = mean(per_draw$n_events),
    median_events_per_draw = median(per_draw$n_events),
    zero_event_draws = sum(per_draw$n_events == 0L),
    zero_event_draw_percent = 100 * mean(per_draw$n_events == 0L)
  )
}

find_unique_input_file <- function(directory, patterns, label) {
  if (!dir.exists(directory)) {
    stop("Directory does not exist: ", directory)
  }

  files <- list.files(
    directory,
    full.names = TRUE,
    recursive = FALSE,
    all.files = FALSE
  )

  for (pattern in patterns) {
    hits <- files[
      stringr::str_detect(
        basename(files),
        stringr::regex(pattern, ignore_case = TRUE)
      )
    ]

    if (length(hits) == 1L) {
      return(normalizePath(hits, winslash = "/", mustWork = TRUE))
    }
    if (length(hits) > 1L) {
      stop(
        "More than one candidate ", label, " matched pattern '", pattern,
        "' in ", directory, ":\n",
        paste(basename(hits), collapse = "\n")
      )
    }
  }

  stop(
    "Could not locate ", label, " in ", directory, ".\nFiles present:\n",
    paste(basename(files), collapse = "\n")
  )
}

infer_latest_sampling_date <- function(tree_file) {
  if (!file.exists(tree_file)) {
    stop("Posterior-tree file does not exist: ", tree_file)
  }

  connection <- file(tree_file, open = "r", encoding = "UTF-8")
  on.exit(close(connection), add = TRUE)

  date_pattern <-
    "(?<![0-9])(?:19|20)[0-9]{2}-[0-9]{2}-[0-9]{2}(?![0-9])"
  date_strings <- character()

  repeat {
    line <- readLines(connection, n = 1L, warn = FALSE)
    if (!length(line)) {
      break
    }

    hits <- stringr::str_extract_all(line, date_pattern)[[1]]
    if (length(hits)) {
      date_strings <- c(date_strings, hits)
    }

    if (stringr::str_detect(line, "^\\s*tree\\s+STATE_")) {
      break
    }
  }

  date_strings <- unique(date_strings)
  if (!length(date_strings)) {
    stop("No YYYY-MM-DD sampling dates were found in: ", tree_file)
  }

  dates <- as.Date(date_strings)
  if (anyNA(dates)) {
    stop("At least one sampling date could not be parsed.")
  }

  max(dates)
}


# ==============================================================================
# 2. FIGURE 2 HOST-TRAIT ANALYSIS FUNCTIONS
# ==============================================================================

# Figure 2 host-transition Markov-jump and Markov-reward analysis.
#
# Primary outputs:
#   - directed host-transition counts across complete phylogenetic histories;
#   - Markov rewards for domestic Anseriformes and domestic Galliformes;
#   - raw monthly wild-to-poultry Markov-jump counts within each analysis window.
#
# Monthly counts are NOT converted to proportions and are NOT divided by the
# number of epidemic seasons. Therefore, comparisons of absolute monthly count
# magnitude should be made primarily within each analysis window.

figure2_host_colors <- c(
  wild = "#8797A4",
  domestic_Anseriformes = "#8F6495",
  domestic_Galliformes = "#9AAA7B"
)

figure2_host_labels <- c(
  wild = "Wild birds",
  domestic_Anseriformes = "Domestic Anseriformes",
  domestic_Galliformes = "Domestic Galliformes"
)

figure2_month_color <- "#82977A"

summarise_route_draws <- function(route_draws) {
  route_draws %>%
    group_by(source, sink) %>%
    group_modify(~ posterior_summary(.x$jump_count)) %>%
    ungroup() %>%
    rename(
      mean_count_window = posterior_mean,
      median_count_window = posterior_median,
      hpd_lower_window = hpd_lower,
      hpd_upper_window = hpd_upper,
      pr_at_least_one_window = posterior_pr_gt_0
    ) %>%
    mutate(
      arrow_label = sprintf("%.1f", mean_count_window),
      table_estimate = sprintf(
        "%.2f (95%% HPD %.2f-%.2f)",
        mean_count_window,
        hpd_lower_window,
        hpd_upper_window
      )
    )
}

summarise_monthly_draws <- function(monthly_draws, month_order) {
  month_labels <- c(
    `10` = "Oct", `11` = "Nov", `12` = "Dec",
    `1` = "Jan", `2` = "Feb", `3` = "Mar"
  )

  monthly_draws %>%
    group_by(month) %>%
    group_modify(~ posterior_summary(.x$jump_count)) %>%
    ungroup() %>%
    mutate(
      month_factor = factor(
        month,
        levels = month_order,
        labels = unname(month_labels[as.character(month_order)])
      )
    )
}

monthly_pairwise_contrasts <- function(monthly_draws, month_order) {
  wide <- monthly_draws %>%
    dplyr::select(draw_id, month, jump_count) %>%
    tidyr::pivot_wider(
      names_from = month,
      values_from = jump_count,
      names_prefix = "month_"
    )

  month_labels <- c(
    `10` = "Oct", `11` = "Nov", `12` = "Dec",
    `1` = "Jan", `2` = "Feb", `3` = "Mar"
  )

  purrr::map_dfr(combn(month_order, 2L, simplify = FALSE), function(pair) {
    month_a <- pair[[1]]
    month_b <- pair[[2]]
    difference <-
      wide[[paste0("month_", month_a)]] -
      wide[[paste0("month_", month_b)]]
    interval <- hpd95(difference)

    tibble(
      month_a = month_a,
      month_b = month_b,
      month_a_label = month_labels[[as.character(month_a)]],
      month_b_label = month_labels[[as.character(month_b)]],
      mean_difference = mean(difference),
      hpd_lower = interval[["lower"]],
      hpd_upper = interval[["upper"]],
      posterior_pr_a_gt_b = mean(difference > 0),
      posterior_pr_equal = mean(difference == 0),
      posterior_pr_a_lt_b = mean(difference < 0)
    )
  })
}

monthly_peak_probability <- function(monthly_draws, month_order) {
  month_labels <- c(
    `10` = "Oct", `11` = "Nov", `12` = "Dec",
    `1` = "Jan", `2` = "Feb", `3` = "Mar"
  )

  # Ties are divided equally across tied months so probabilities sum to 1.
  monthly_draws %>%
    group_by(draw_id) %>%
    mutate(
      draw_max = max(jump_count),
      number_tied_at_max = sum(jump_count == draw_max),
      peak_weight = if_else(
        jump_count == draw_max,
        1 / number_tied_at_max,
        0
      )
    ) %>%
    ungroup() %>%
    group_by(month) %>%
    summarise(
      posterior_pr_highest = mean(peak_weight),
      .groups = "drop"
    ) %>%
    mutate(
      month_factor = factor(
        month,
        levels = month_order,
        labels = unname(month_labels[as.character(month_order)])
      )
    )
}

analyse_host_window <- function(
    history_file,
    reference_date,
    window_start,
    window_end,
    period_label,
    overall_event_scope = c(
      "all_history", "continuous_window", "epidemic_months"
    ),
    output_dir = NULL) {

  overall_event_scope <- match.arg(overall_event_scope)
  window_start <- as.POSIXct(window_start, tz = "UTC")
  window_end <- as.POSIXct(window_end, tz = "UTC")

  if (window_end <= window_start) {
    stop("window_end must be later than window_start.")
  }

  epidemic_months <- c(10L, 11L, 12L, 1L, 2L, 3L)
  host_states <- c(
    "wild",
    "domestic_Anseriformes",
    "domestic_Galliformes"
  )
  poultry_states <- c(
    "domestic_Anseriformes",
    "domestic_Galliformes"
  )

  log_data <- read_complete_history_log(history_file)
  history_df <- log_data$history
  all_draw_ids <- history_df$draw_id

  all_events <- log_data$events %>%
    mutate(
      source = clean_state_label(source),
      sink = clean_state_label(sink)
    ) %>%
    add_calendar_time(reference_date)

  window_events <- all_events %>%
    filter(event_time >= window_start, event_time < window_end)

  epidemic_events <- window_events %>%
    filter(month %in% epidemic_months)

  overall_events <- switch(
    overall_event_scope,
    all_history = all_events,
    continuous_window = window_events,
    epidemic_months = epidemic_events
  )

  route_draws <- make_route_draws(
    events = overall_events,
    all_draw_ids = all_draw_ids,
    state_levels = host_states
  )

  route_summary <- summarise_route_draws(route_draws) %>%
    mutate(
      period = period_label,
      network_scope = overall_event_scope,
      .before = 1
    )

  # Raw monthly counts. Missing draw-month combinations are explicitly zero.
  monthly_draws <- epidemic_events %>%
    filter(source == "wild", sink %in% poultry_states) %>%
    count(draw_id, month, name = "jump_count") %>%
    complete(
      draw_id = all_draw_ids,
      month = epidemic_months,
      fill = list(jump_count = 0L)
    )

  monthly_summary <- summarise_monthly_draws(
    monthly_draws,
    month_order = epidemic_months
  ) %>%
    mutate(period = period_label, .before = 1)

  month_contrasts <- monthly_pairwise_contrasts(
    monthly_draws,
    month_order = epidemic_months
  ) %>%
    mutate(period = period_label, .before = 1)

  peak_probability <- monthly_peak_probability(
    monthly_draws,
    month_order = epidemic_months
  ) %>%
    mutate(period = period_label, .before = 1)

  audit <- bind_rows(
    summarise_filter_stage(
      all_events,
      "All parsed complete-history events",
      all_draw_ids
    ),
    summarise_filter_stage(
      window_events,
      "Events within the continuous analysis window",
      all_draw_ids
    ),
    summarise_filter_stage(
      epidemic_events,
      "Events occurring in October-March",
      all_draw_ids
    ),
    summarise_filter_stage(
      epidemic_events %>%
        filter(source == "wild", sink %in% poultry_states),
      "Wild-to-poultry events occurring in October-March",
      all_draw_ids
    )
  ) %>%
    mutate(period = period_label, .before = 1)

  result <- list(
    history = history_df,
    validation = log_data$validation,
    all_events = all_events,
    window_events = window_events,
    epidemic_events = epidemic_events,
    route_draws = route_draws,
    route_summary = route_summary,
    monthly_draws = monthly_draws,
    monthly_summary = monthly_summary,
    monthly_pairwise_contrasts = month_contrasts,
    monthly_peak_probability = peak_probability,
    audit = audit
  )

  if (!is.null(output_dir)) {
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

    write.csv(
      log_data$validation,
      file.path(output_dir, "complete_history_validation.csv"),
      row.names = FALSE
    )
    write.csv(
      audit,
      file.path(output_dir, "event_filter_audit.csv"),
      row.names = FALSE
    )
    write.csv(
      route_draws,
      file.path(output_dir, "host_route_counts_by_draw.csv"),
      row.names = FALSE
    )
    write.csv(
      route_summary,
      file.path(output_dir, "host_route_count_summary.csv"),
      row.names = FALSE
    )
    write.csv(
      monthly_draws,
      file.path(output_dir, "monthly_wild_to_poultry_counts_by_draw.csv"),
      row.names = FALSE
    )
    write.csv(
      monthly_summary,
      file.path(output_dir, "monthly_wild_to_poultry_count_summary.csv"),
      row.names = FALSE
    )
    write.csv(
      month_contrasts,
      file.path(output_dir, "monthly_pairwise_count_contrasts.csv"),
      row.names = FALSE
    )
    write.csv(
      peak_probability,
      file.path(output_dir, "monthly_peak_probability.csv"),
      row.names = FALSE
    )
  }

  result
}

extract_annotation_value <- function(tree_lines, annotation_name) {
  pattern <- paste0(annotation_name, "=([0-9eE+.-]+)")
  as.numeric(stringr::str_match(tree_lines, pattern)[, 2])
}

summarise_host_rewards <- function(
    tree_file,
    period_label,
    annotation_map = c(
      wild = "c_wild1",
      domestic_Anseriformes = "c_domestic_An1",
      domestic_Galliformes = "c_domestic_Gal1"
    )) {

  tree_lines <- readLines(tree_file, warn = FALSE)
  tree_lines <- tree_lines[
    stringr::str_detect(tree_lines, "^\\s*tree\\s+STATE_")
  ]

  if (!length(tree_lines)) {
    stop("No posterior tree lines were found in: ", tree_file)
  }

  reward_draws <- purrr::imap_dfc(
    annotation_map,
    function(annotation_name, host_name) {
      tibble(
        !!host_name := extract_annotation_value(tree_lines, annotation_name)
      )
    }
  ) %>%
    mutate(tree_draw = row_number(), .before = 1) %>%
    pivot_longer(
      cols = -tree_draw,
      names_to = "host_group",
      values_to = "reward_years"
    )

  if (anyNA(reward_draws$reward_years)) {
    stop("One or more reward annotations were not found. Check annotation_map.")
  }

  reward_summary <- reward_draws %>%
    group_by(host_group) %>%
    group_modify(~ posterior_summary(.x$reward_years)) %>%
    ungroup() %>%
    mutate(period = period_label, .before = 1)

  list(draws = reward_draws, summary = reward_summary)
}

make_host_transition_table <- function(route_summary) {
  route_order <- tibble(
    source = c(
      "wild", "domestic_Anseriformes",
      "wild", "domestic_Galliformes",
      "domestic_Anseriformes", "domestic_Galliformes"
    ),
    sink = c(
      "domestic_Anseriformes", "wild",
      "domestic_Galliformes", "wild",
      "domestic_Galliformes", "domestic_Anseriformes"
    ),
    route_order = 1:6
  )

  route_summary %>%
    left_join(route_order, by = c("source", "sink")) %>%
    mutate(
      source_label = recode_by_named_vector(source, figure2_host_labels),
      destination_label = recode_by_named_vector(sink, figure2_host_labels)
    ) %>%
    arrange(route_order) %>%
    transmute(
      period,
      network_scope,
      source = source_label,
      destination = destination_label,
      posterior_mean_markov_jumps = mean_count_window,
      posterior_median_markov_jumps = median_count_window,
      hpd95_lower = hpd_lower_window,
      hpd95_upper = hpd_upper_window,
      posterior_probability_at_least_one_jump = pr_at_least_one_window,
      figure_arrow_label = arrow_label,
      table_estimate
    )
}

make_reward_table <- function(
    reward_summary,
    publication_hosts = c(
      "domestic_Anseriformes", "domestic_Galliformes"
    )) {

  reward_summary %>%
    filter(host_group %in% publication_hosts) %>%
    mutate(
      host_order = match(host_group, publication_hosts),
      host_group_label = recode_by_named_vector(
        host_group,
        figure2_host_labels
      )
    ) %>%
    arrange(host_order) %>%
    transmute(
      period,
      host_group = host_group_label,
      posterior_mean_reward_years = posterior_mean,
      posterior_median_reward_years = posterior_median,
      hpd95_lower_years = hpd_lower,
      hpd95_upper_years = hpd_upper,
      n_posterior_trees = n_draws,
      table_estimate = sprintf(
        "%.2f (95%% HPD %.2f-%.2f)",
        posterior_mean,
        hpd_lower,
        hpd_upper
      )
    )
}

make_monthly_table <- function(monthly_summary) {
  monthly_summary %>%
    arrange(month_factor) %>%
    transmute(
      period,
      month = as.character(month_factor),
      posterior_mean_monthly_jumps = posterior_mean,
      posterior_median_monthly_jumps = posterior_median,
      hpd95_lower = hpd_lower,
      hpd95_upper = hpd_upper,
      posterior_probability_at_least_one_jump = posterior_pr_gt_0,
      figure_estimate = sprintf(
        "%.3f (95%% HPD %.3f-%.3f)",
        posterior_mean,
        hpd_lower,
        hpd_upper
      )
    )
}

plot_reward_points <- function(
    reward_summary,
    period_label,
    publication_hosts = c(
      "domestic_Anseriformes", "domestic_Galliformes"
    )) {

  short_labels <- c(
    domestic_Anseriformes = "Anseriformes",
    domestic_Galliformes = "Galliformes"
  )

  plot_data <- reward_summary %>%
    filter(host_group %in% publication_hosts) %>%
    mutate(
      host_group = factor(host_group, levels = publication_hosts),
      host_label = factor(
        recode_by_named_vector(as.character(host_group), short_labels),
        levels = unname(short_labels[publication_hosts])
      )
    )

  ggplot(
    plot_data,
    aes(
      x = host_label,
      y = posterior_mean,
      ymin = hpd_lower,
      ymax = hpd_upper
    )
  ) +
    geom_errorbar(width = 0.12, linewidth = 0.65, color = "grey25") +
    geom_point(aes(color = host_group), size = 3.3) +
    scale_color_manual(values = figure2_host_colors, drop = FALSE) +
    scale_y_continuous(expand = expansion(mult = c(0.03, 0.10))) +
    labs(
      title = period_label,
      x = NULL,
      y = "Cumulative lineage time (years)"
    ) +
    theme_classic(base_size = 10) +
    theme(
      legend.position = "none",
      axis.text.x = element_text(angle = 20, hjust = 1),
      plot.title = element_text(face = "bold", hjust = 0.5),
      plot.margin = margin(5, 6, 4, 5)
    )
}

plot_monthly_counts <- function(monthly_summary, period_label) {
  plot_data <- monthly_summary %>%
    arrange(month_factor)

  ggplot(
    plot_data,
    aes(
      x = month_factor,
      y = posterior_mean,
      ymin = hpd_lower,
      ymax = hpd_upper
    )
  ) +
    geom_errorbar(width = 0.16, linewidth = 0.65, color = "grey25") +
    geom_point(
      shape = 21,
      size = 3.3,
      stroke = 0.65,
      color = "grey20",
      fill = figure2_month_color
    ) +
    scale_y_continuous(expand = expansion(mult = c(0.03, 0.10))) +
    labs(
      title = period_label,
      x = NULL,
      y = "Posterior mean monthly Markov jumps"
    ) +
    theme_classic(base_size = 10) +
    theme(
      plot.title = element_text(face = "bold", hjust = 0.5),
      plot.margin = margin(5, 6, 4, 5)
    )
}

save_figure2_plot <- function(plot_object, file_stem, width, height) {
  ggsave(
    paste0(file_stem, ".pdf"),
    plot_object,
    width = width,
    height = height,
    units = "in"
  )

  ggsave(
    paste0(file_stem, ".tiff"),
    plot_object,
    width = width,
    height = height,
    units = "in",
    dpi = 600,
    compression = "lzw"
  )
}

run_figure2_host_period <- function(
    input_dir,
    period_label,
    window_start,
    window_end,
    panel_network,
    panel_monthly,
    output_root,
    overall_event_scope = "all_history") {

  input_dir <- normalizePath(input_dir, winslash = "/", mustWork = TRUE)

  history_file <- find_unique_input_file(
    input_dir,
    patterns = c(
      "^combined_Host_group\\.jumpHistory\\.log$",
      "Host_group.*jumpHistory\\.log$",
      "jumpHistory\\.log$"
    ),
    label = "host complete-history log"
  )

  tree_file <- find_unique_input_file(
    input_dir,
    patterns = c(
      "^combined[_ ]?tree(?:\\..*)?$",
      "combined.*tree"
    ),
    label = "combined posterior-tree file"
  )

  reference_date <- infer_latest_sampling_date(tree_file)
  output_dir <- file.path(output_root, gsub("[^0-9]", "_", period_label))
  details_dir <- file.path(output_dir, "calculation_details")
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  message("============================================================")
  message("Period: ", period_label)
  message("History file: ", history_file)
  message("Tree file: ", tree_file)
  message("Latest sampling date: ", reference_date)
  message("Output directory: ", output_dir)

  host_result <- analyse_host_window(
    history_file = history_file,
    reference_date = as.character(reference_date),
    window_start = window_start,
    window_end = window_end,
    period_label = period_label,
    overall_event_scope = overall_event_scope,
    output_dir = details_dir
  )

  reward_result <- summarise_host_rewards(
    tree_file = tree_file,
    period_label = period_label
  )

  transition_table <- make_host_transition_table(host_result$route_summary)
  reward_table <- make_reward_table(reward_result$summary)
  monthly_table <- make_monthly_table(host_result$monthly_summary)

  write.csv(
    transition_table,
    file.path(
      output_dir,
      paste0("Figure2", panel_network, "_host_transition_counts.csv")
    ),
    row.names = FALSE
  )
  write.csv(
    reward_table,
    file.path(
      output_dir,
      paste0("Figure2", panel_network, "_markov_reward_inset.csv")
    ),
    row.names = FALSE
  )
  write.csv(
    monthly_table,
    file.path(
      output_dir,
      paste0("Figure2", panel_monthly, "_monthly_jump_counts.csv")
    ),
    row.names = FALSE
  )
  write.csv(
    host_result$monthly_pairwise_contrasts,
    file.path(output_dir, "monthly_pairwise_count_contrasts.csv"),
    row.names = FALSE
  )
  write.csv(
    host_result$monthly_peak_probability,
    file.path(output_dir, "monthly_peak_probability.csv"),
    row.names = FALSE
  )

  reward_plot <- plot_reward_points(
    reward_result$summary,
    period_label = period_label
  )
  monthly_plot <- plot_monthly_counts(
    host_result$monthly_summary,
    period_label = period_label
  )

  save_figure2_plot(
    reward_plot,
    file.path(
      output_dir,
      paste0("Figure2", panel_network, "_reward_inset")
    ),
    width = 4.0,
    height = 3.2
  )
  save_figure2_plot(
    monthly_plot,
    file.path(
      output_dir,
      paste0("Figure2", panel_monthly, "_monthly_jump_counts")
    ),
    width = 4.2,
    height = 3.2
  )

  invisible(list(
    input = list(
      input_dir = input_dir,
      history_file = history_file,
      tree_file = tree_file,
      reference_date = reference_date,
      output_dir = output_dir
    ),
    host = host_result,
    rewards = reward_result,
    transition_table = transition_table,
    reward_table = reward_table,
    monthly_table = monthly_table,
    reward_plot = reward_plot,
    monthly_plot = monthly_plot
  ))
}


# ==============================================================================
# 4. RUN BOTH ANALYSIS WINDOWS AND WRITE COMBINED OUTPUTS
# ==============================================================================

dir.create(output_root, recursive = TRUE, showWarnings = FALSE)

results <- purrr::map(
  analysis_periods,
  function(period_config) {
    run_figure2_host_period(
      input_dir = period_config$input_dir,
      period_label = period_config$period_label,
      window_start = period_config$window_start,
      window_end = period_config$window_end,
      panel_network = period_config$panel_network,
      panel_monthly = period_config$panel_monthly,
      output_root = output_root,
      overall_event_scope = overall_event_scope
    )
  }
)

names(results) <- vapply(
  analysis_periods,
  function(x) x$period_label,
  character(1)
)

combined_dir <- file.path(output_root, "combined")
dir.create(combined_dir, recursive = TRUE, showWarnings = FALSE)

write.csv(
  dplyr::bind_rows(purrr::map(results, "transition_table")),
  file.path(combined_dir, "Figure2BE_host_transition_count_summary.csv"),
  row.names = FALSE
)

write.csv(
  dplyr::bind_rows(purrr::map(results, "reward_table")),
  file.path(combined_dir, "Figure2BE_markov_reward_summary.csv"),
  row.names = FALSE
)

write.csv(
  dplyr::bind_rows(purrr::map(results, "monthly_table")),
  file.path(combined_dir, "Figure2CF_monthly_jump_count_summary.csv"),
  row.names = FALSE
)

# Optional combined monthly plot with a common y-axis. Because the two analysis
# windows differ in duration, absolute values should be interpreted mainly
# within each facet rather than as a duration-adjusted between-window contrast.
monthly_both <- dplyr::bind_rows(
  purrr::map(results, ~ .x$host$monthly_summary)
)

p_monthly_combined <- ggplot2::ggplot(
  monthly_both,
  ggplot2::aes(
    x = month_factor,
    y = posterior_mean,
    ymin = hpd_lower,
    ymax = hpd_upper
  )
) +
  ggplot2::geom_errorbar(
    width = 0.16,
    linewidth = 0.65,
    color = "grey25"
  ) +
  ggplot2::geom_point(
    shape = 21,
    size = 3.2,
    stroke = 0.65,
    color = "grey20",
    fill = figure2_month_color
  ) +
  ggplot2::facet_wrap(~ period, nrow = 1, scales = "fixed") +
  ggplot2::scale_y_continuous(
    expand = ggplot2::expansion(mult = c(0.03, 0.10))
  ) +
  ggplot2::labs(
    x = NULL,
    y = "Posterior mean monthly Markov jumps"
  ) +
  ggplot2::theme_classic(base_size = 10) +
  ggplot2::theme(
    strip.background = ggplot2::element_blank(),
    strip.text = ggplot2::element_text(face = "bold")
  )

save_figure2_plot(
  p_monthly_combined,
  file.path(combined_dir, "Figure2CF_monthly_jump_counts"),
  width = 8.0,
  height = 3.3
)

message("Figure 2 analysis completed.")
message("Combined outputs: ", normalizePath(combined_dir, winslash = "/"))
