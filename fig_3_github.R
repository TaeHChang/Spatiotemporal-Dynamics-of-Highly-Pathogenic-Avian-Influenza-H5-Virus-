# ==============================================================================
# Figure 3: regional MCC trees colored by reconstructed ancestral regional state
#
# Regional states are collapsed to:
#   CB, CN, GG, JB, JN, wild, and Others
#
# Color scheme:
#   - wild: Figure 2 host-state color
#   - CB/CN/GG/JB/JN/Others: Figure 1 province colors
#
# Input directory:
#   data/figure3
#
# Expected files:
#   - mcc_tree_2016_2018...
#   - mcc_tree_2020_2024...
#   - season_2016_18....csv/.xlsx
#   - season_2020_24....csv/.xlsx
#
# Each tree is colored by the collapsed ancestral regional state. A one-column
# tip-aligned bar distinguishes Korean study sequences from international
# background sequences, matching the Figure 2 MCC-tree frame.
#
# Outputs for each period:
#   - PDF, TIFF, and PNG MCC-tree plots
#   - tip-level metadata and Korea/background counts
#   - node-level original and collapsed state table
#   - state-collapse mapping table
#   - run summary
# ==============================================================================

# ----------------------------------------------------------------------------
# 0. Package installation (run only once if needed)
# ----------------------------------------------------------------------------
# install.packages(c(
#   "BiocManager", "ape", "ggplot2", "dplyr", "stringr", "tibble", "rlang",
#   "readxl"
# ))
# BiocManager::install(c("treeio", "ggtree", "tidytree"))

required_packages <- c(
  "ape", "treeio", "ggtree", "tidytree",
  "ggplot2", "dplyr", "stringr", "tibble", "rlang"
)

missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]

if (length(missing_packages) > 0L) {
  stop(
    "Install the following packages before running this script: ",
    paste(missing_packages, collapse = ", "),
    call. = FALSE
  )
}

suppressPackageStartupMessages({
  library(ape)
  library(treeio)
  library(ggtree)
  library(tidytree)
  library(ggplot2)
  library(dplyr)
  library(stringr)
  library(tibble)
  library(rlang)
})

# ----------------------------------------------------------------------------
# 1. User settings
# ----------------------------------------------------------------------------
# Run the script from the repository root, or set HPAI_PROJECT_ROOT
# to the repository root before sourcing this file.
project_root <- Sys.getenv("HPAI_PROJECT_ROOT", unset = ".")

data_dir <- file.path(project_root, "data", "figure3")
output_dir <- file.path(project_root, "outputs", "figure3", "mcc")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# Exact colors sampled from Figure 1, with the wild-bird color from Figure 2.
region_colors <- c(
  "CB"     = "#2C75AA",
  "CN"     = "#A8D3E3",
  "GG"     = "#F8F6BD",
  "JB"     = "#F3A962",
  "JN"     = "#CB1F1F",
  "wild"   = "#5F7283",
  "Others" = "#CBCDCC"
)

# Compact legend labels, consistent with Figures 1 and 2.
region_labels <- c(
  "CB"     = "CB",
  "CN"     = "CN",
  "GG"     = "GG",
  "JB"     = "JB",
  "JN"     = "JN",
  "wild"   = "Wild birds",
  "Others" = "Others"
)

# Only these states remain separate. Every other non-missing state is grouped
# as Others. In the 2020–2024 analysis this can collapse states such as GB,
# GN, and SJ, depending on the input tree.
focal_states <- c("CB", "CN", "GG", "JB", "JN", "wild")
collapsed_state_levels <- c(focal_states, "Others")


# Tip-aligned sequence-origin bar, matching Figure 2.
origin_colors <- c(
  "Korea"      = "#404040",
  "Background" = "#D9D9D9"
)

origin_labels <- c(
  "Korea"      = "Korea",
  "Background" = "Background countries"
)

# Country values treated as the Korean study region.
korea_values <- tolower(c(
  "Korea", "Republic of Korea", "Korea, Republic of",
  "South Korea", "ROK"
))

# ----------------------------------------------------------------------------
# 2. Helper functions
# ----------------------------------------------------------------------------
find_one_file <- function(directory, patterns, description) {
  if (!dir.exists(directory)) {
    stop("Directory does not exist:\n", directory, call. = FALSE)
  }
  
  all_files <- list.files(
    directory,
    full.names = TRUE,
    recursive = FALSE,
    all.files = FALSE
  )
  
  hits <- unique(unlist(lapply(patterns, function(pattern) {
    all_files[grepl(pattern, basename(all_files), ignore.case = TRUE)]
  })))
  
  if (length(hits) > 0L) {
    file_info <- file.info(hits)
    hits <- hits[!is.na(file_info$isdir) & !file_info$isdir]
  }
  
  if (length(hits) == 0L) {
    stop(
      "Could not find ", description, " in:\n", directory,
      "\nPatterns searched:\n  ", paste(patterns, collapse = "\n  "),
      call. = FALSE
    )
  }
  
  if (length(hits) > 1L) {
    stop(
      "More than one candidate was found for ", description, ":\n  ",
      paste(hits, collapse = "\n  "),
      "\nRemove duplicate files or set the path explicitly.",
      call. = FALSE
    )
  }
  
  hits[[1]]
}


read_metadata_file <- function(metadata_file) {
  extension <- tolower(tools::file_ext(metadata_file))
  
  if (extension %in% c("xlsx", "xls")) {
    if (!requireNamespace("readxl", quietly = TRUE)) {
      stop(
        "The metadata file is an Excel workbook. Install readxl first: ",
        "install.packages('readxl')",
        call. = FALSE
      )
    }
    
    metadata <- as.data.frame(
      readxl::read_excel(metadata_file),
      stringsAsFactors = FALSE
    )
  } else if (extension %in% c("csv", "txt")) {
    # The supplied metadata files use a Korean Windows encoding. Fallbacks
    # allow the same code to work if later copies are saved as UTF-8.
    encodings <- c("CP949", "UTF-8-BOM", "UTF-8", "EUC-KR", "latin1")
    metadata <- NULL
    
    for (encoding in encodings) {
      attempt <- try(
        utils::read.csv(
          metadata_file,
          fileEncoding = encoding,
          stringsAsFactors = FALSE,
          check.names = FALSE
        ),
        silent = TRUE
      )
      
      if (!inherits(attempt, "try-error") &&
          all(c("Isolate_Id", "Country") %in% names(attempt))) {
        metadata <- attempt
        break
      }
    }
    
    if (is.null(metadata)) {
      stop(
        "The metadata CSV could not be read with the expected encodings, or ",
        "it does not contain Isolate_Id and Country columns: ",
        metadata_file,
        call. = FALSE
      )
    }
  } else {
    stop(
      "Unsupported metadata extension: .", extension,
      ". Use CSV, XLSX, or XLS.",
      call. = FALSE
    )
  }
  
  required_columns <- c("Isolate_Id", "Country")
  missing_columns <- setdiff(required_columns, names(metadata))
  
  if (length(missing_columns) > 0L) {
    stop(
      "Missing required metadata columns: ",
      paste(missing_columns, collapse = ", "),
      call. = FALSE
    )
  }
  
  metadata
}

prepare_tip_origin_data <- function(
    mcc_tree,
    metadata,
    korea_values
) {
  phylo_tree <- ape::as.phylo(mcc_tree)
  tip_labels <- phylo_tree$tip.label
  
  metadata <- metadata %>%
    dplyr::mutate(
      Isolate_Id = trimws(as.character(.data$Isolate_Id)),
      Country = trimws(as.character(.data$Country))
    )
  
  if (anyDuplicated(metadata$Isolate_Id)) {
    duplicate_ids <- unique(
      metadata$Isolate_Id[duplicated(metadata$Isolate_Id)]
    )
    
    stop(
      "Duplicated Isolate_Id values were found in the metadata:\n  ",
      paste(utils::head(duplicate_ids, 10), collapse = "\n  "),
      call. = FALSE
    )
  }
  
  missing_metadata <- setdiff(tip_labels, metadata$Isolate_Id)
  extra_metadata <- setdiff(metadata$Isolate_Id, tip_labels)
  
  if (length(missing_metadata) > 0L) {
    stop(
      "Some MCC-tree tips have no matching Isolate_Id in the metadata (n = ",
      length(missing_metadata), "):\n  ",
      paste(utils::head(missing_metadata, 10), collapse = "\n  "),
      call. = FALSE
    )
  }
  
  if (length(extra_metadata) > 0L) {
    warning(
      "Metadata rows not present in this MCC tree will be ignored (n = ",
      length(extra_metadata), ")."
    )
  }
  
  tip_metadata <- metadata %>%
    dplyr::filter(.data$Isolate_Id %in% tip_labels) %>%
    dplyr::mutate(
      Sequence_origin = dplyr::case_when(
        is.na(.data$Country) | .data$Country == "" ~ NA_character_,
        tolower(.data$Country) %in% korea_values ~ "Korea",
        TRUE ~ "Background"
      ),
      Sequence_origin = factor(
        .data$Sequence_origin,
        levels = c("Korea", "Background")
      )
    )
  
  if (anyNA(tip_metadata$Sequence_origin)) {
    stop(
      "One or more tree tips have missing Country information.",
      call. = FALSE
    )
  }
  
  # gheatmap matches rows to tree taxa through row names.
  origin_matrix <- data.frame(
    Sequence_origin = tip_metadata$Sequence_origin,
    row.names = tip_metadata$Isolate_Id,
    check.names = FALSE
  )
  
  origin_counts <- tip_metadata %>%
    dplyr::count(.data$Sequence_origin, name = "n_sequences", .drop = FALSE) %>%
    dplyr::mutate(
      Sequence_origin = as.character(.data$Sequence_origin),
      proportion = .data$n_sequences / sum(.data$n_sequences)
    )
  
  list(
    tip_metadata = tip_metadata,
    origin_matrix = origin_matrix,
    origin_counts = origin_counts
  )
}

infer_latest_sampling_date_from_tree <- function(tree_file) {
  tree_lines <- readLines(tree_file, warn = FALSE, encoding = "UTF-8")
  
  date_strings <- unlist(
    stringr::str_extract_all(
      tree_lines,
      "(?<![0-9])(?:19|20)[0-9]{2}-[0-9]{2}-[0-9]{2}(?![0-9])"
    ),
    use.names = FALSE
  )
  
  date_strings <- unique(date_strings[nzchar(date_strings)])
  
  if (length(date_strings) == 0L) {
    stop(
      "No YYYY-MM-DD sampling dates were found in the MCC-tree file: ",
      tree_file,
      call. = FALSE
    )
  }
  
  parsed_dates <- suppressWarnings(as.Date(date_strings))
  
  if (all(is.na(parsed_dates))) {
    stop(
      "Sampling dates were detected but could not be parsed in: ", tree_file,
      call. = FALSE
    )
  }
  
  max(parsed_dates, na.rm = TRUE)
}

infer_region_state_column <- function(mcc_tree) {
  tree_table <- suppressMessages(tidytree::as_tibble(mcc_tree))
  available_columns <- names(tree_table)
  
  preferred_columns <- c(
    "department_en.states",
    "Department.states",
    "province.states",
    "Province.states",
    "region.states",
    "Region.states",
    "location.states",
    "Location.states"
  )
  
  matched <- preferred_columns[preferred_columns %in% available_columns]
  
  if (length(matched) >= 1L) {
    return(matched[[1]])
  }
  
  candidate_columns <- available_columns[
    grepl(
      "department.*states$|province.*states$|region.*states$|location.*states$",
      available_columns,
      ignore.case = TRUE
    )
  ]
  
  if (length(candidate_columns) == 1L) {
    return(candidate_columns[[1]])
  }
  
  stop(
    "Could not uniquely identify the ancestral regional-state annotation.\n",
    "Expected department_en.states. Available columns include:\n  ",
    paste(available_columns, collapse = ", "),
    call. = FALSE
  )
}

clean_region_state <- function(x) {
  x <- as.character(x)
  x <- stringr::str_squish(x)
  x <- stringr::str_remove(x, '^"')
  x <- stringr::str_remove(x, '"$')
  x <- stringr::str_remove(x, "\\s+[0-9]+$")
  x[x == ""] <- NA_character_
  x
}

collapse_region_state <- function(x, focal_states) {
  cleaned <- clean_region_state(x)
  
  collapsed <- dplyr::case_when(
    is.na(cleaned) ~ NA_character_,
    cleaned %in% focal_states ~ cleaned,
    TRUE ~ "Others"
  )
  
  factor(collapsed, levels = c(focal_states, "Others"))
}

make_node_state_table <- function(mcc_tree, state_column, focal_states) {
  tree_table <- suppressMessages(tidytree::as_tibble(mcc_tree))
  
  state_values <- tree_table[[state_column]]
  
  tibble::tibble(
    node = tree_table$node,
    label = if ("label" %in% names(tree_table)) tree_table$label else NA_character_,
    is_tip = if ("isTip" %in% names(tree_table)) tree_table$isTip else NA,
    regional_state_original = clean_region_state(state_values),
    regional_state_collapsed = collapse_region_state(
      state_values,
      focal_states = focal_states
    )
  )
}

make_state_mapping_table <- function(node_state_table) {
  node_state_table %>%
    dplyr::filter(!is.na(.data$regional_state_original)) %>%
    dplyr::distinct(
      .data$regional_state_original,
      .data$regional_state_collapsed
    ) %>%
    dplyr::arrange(
      factor(
        .data$regional_state_collapsed,
        levels = collapsed_state_levels
      ),
      .data$regional_state_original
    )
}

save_region_tree_plot <- function(
    plot_object,
    output_stem,
    output_dir,
    plot_width,
    plot_height,
    dpi_tiff = 600
) {
  pdf_file <- file.path(output_dir, paste0(output_stem, ".pdf"))
  tiff_file <- file.path(output_dir, paste0(output_stem, ".tiff"))
  png_file <- file.path(output_dir, paste0(output_stem, ".png"))
  
  ggplot2::ggsave(
    pdf_file,
    plot = plot_object,
    width = plot_width,
    height = plot_height,
    units = "in",
    bg = "white",
    limitsize = FALSE
  )
  
  ggplot2::ggsave(
    tiff_file,
    plot = plot_object,
    width = plot_width,
    height = plot_height,
    units = "in",
    dpi = dpi_tiff,
    compression = "lzw",
    bg = "white",
    limitsize = FALSE
  )
  
  ggplot2::ggsave(
    png_file,
    plot = plot_object,
    width = plot_width,
    height = plot_height,
    units = "in",
    dpi = 300,
    bg = "white",
    limitsize = FALSE
  )
  
  c(pdf = pdf_file, tiff = tiff_file, png = png_file)
}

# ----------------------------------------------------------------------------
# 3. Regional MCC-tree plotting function
# ----------------------------------------------------------------------------
plot_regional_mcc_tree <- function(
    tree_file,
    metadata_file,
    period_label,
    output_stem,
    output_dir,
    region_colors,
    region_labels,
    focal_states,
    legend_states = c(focal_states, "Others"),
    origin_colors,
    origin_labels,
    korea_values,
    ladderize = TRUE,
    show_sample_counts = FALSE,
    plot_width = 9.0,
    plot_height = NULL,
    branch_size = NULL,
    country_bar_width = 0.035,
    country_bar_offset_fraction = 0.012,
    dpi_tiff = 600
) {
  message("\n============================================================")
  message("Period: ", period_label)
  message("MCC tree: ", tree_file)
  message("Metadata: ", metadata_file)
  
  mcc_tree <- treeio::read.beast(tree_file)
  metadata <- read_metadata_file(metadata_file)
  latest_sampling_date <- infer_latest_sampling_date_from_tree(tree_file)
  state_column <- infer_region_state_column(mcc_tree)
  
  phylo_tree <- ape::as.phylo(mcc_tree)
  n_tips <- length(phylo_tree$tip.label)
  
  tip_origin <- prepare_tip_origin_data(
    mcc_tree = mcc_tree,
    metadata = metadata,
    korea_values = korea_values
  )
  
  node_state_table <- make_node_state_table(
    mcc_tree = mcc_tree,
    state_column = state_column,
    focal_states = focal_states
  )
  
  state_mapping <- make_state_mapping_table(node_state_table)
  
  observed_original_states <- sort(unique(stats::na.omit(
    node_state_table$regional_state_original
  )))
  
  collapsed_to_others <- setdiff(observed_original_states, focal_states)
  
  if (length(collapsed_to_others) > 0L) {
    message(
      "Collapsed to Others: ",
      paste(collapsed_to_others, collapse = ", ")
    )
  } else {
    message("No observed state required collapsing to Others.")
  }
  
  # Use a user-specified branch width when supplied. Otherwise, select a
  # size automatically according to tree size.
  if (is.null(branch_size)) {
    branch_size <- if (n_tips <= 100L) {
      0.75
    } else if (n_tips <= 250L) {
      0.52
    } else {
      0.50
    }
  }
  
  if (!is.numeric(branch_size) || length(branch_size) != 1L ||
      is.na(branch_size) || branch_size <= 0) {
    stop("branch_size must be one positive numeric value.", call. = FALSE)
  }
  
  if (is.null(plot_height)) {
    plot_height <- max(7.0, min(18.0, 6.0 + n_tips * 0.030))
  }
  
  tree_depth <- max(
    ape::node.depth.edgelength(phylo_tree),
    na.rm = TRUE
  )
  
  country_bar_offset <- max(
    tree_depth * country_bar_offset_fraction,
    tree_depth * 0.004
  )
  
  korea_n <- sum(
    tip_origin$tip_metadata$Sequence_origin == "Korea",
    na.rm = TRUE
  )
  background_n <- sum(
    tip_origin$tip_metadata$Sequence_origin == "Background",
    na.rm = TRUE
  )
  
  subtitle_text <- if (isTRUE(show_sample_counts)) {
    sprintf(
      "n = %d sequences: %d Korea; %d background",
      n_tips,
      korea_n,
      background_n
    )
  } else {
    NULL
  }
  
  # Attach only the new state field by node, avoiding duplicate label/isTip
  # columns already stored in the ggtree object. Branches are colored by the
  # state assigned to their descendant node, as in the Figure 2 MCC-tree plot.
  plot_state_data <- node_state_table %>%
    dplyr::select(node, regional_state_collapsed)
  
  base_plot <- ggtree::ggtree(
    mcc_tree,
    mrsd = format(latest_sampling_date, "%Y-%m-%d"),
    ladderize = ladderize,
    size = branch_size
  )
  
  base_plot <- base_plot %<+% plot_state_data +
    ggplot2::aes(color = .data$regional_state_collapsed) +
    ggplot2::scale_color_manual(
      name = "Ancestral regional state",
      values = region_colors,
      breaks = legend_states,
      labels = unname(region_labels[legend_states]),
      drop = FALSE,
      na.value = "#BDBDBD"
    ) +
    ggtree::theme_tree2() +
    ggplot2::labs(
      title = period_label,
      subtitle = subtitle_text,
      x = "Calendar year",
      y = NULL
    ) +
    ggplot2::theme(
      plot.background = ggplot2::element_rect(fill = "white", color = NA),
      panel.background = ggplot2::element_rect(fill = "white", color = NA),
      plot.title = ggplot2::element_text(
        face = "bold",
        size = 14,
        hjust = 0.5
      ),
      plot.subtitle = ggplot2::element_text(
        size = 9,
        hjust = 0.5
      ),
      axis.title.x = ggplot2::element_text(size = 10),
      axis.text.x = ggplot2::element_text(size = 9, color = "black"),
      axis.line.x = ggplot2::element_line(color = "black", linewidth = 0.4),
      axis.ticks.x = ggplot2::element_line(color = "black", linewidth = 0.35),
      legend.position = "right",
      legend.title = ggplot2::element_text(face = "bold", size = 9),
      legend.text = ggplot2::element_text(size = 8),
      legend.box = "vertical",
      plot.margin = ggplot2::margin(8, 12, 8, 8)
    )
  
  # Add the same one-column tip-aligned Korea/background bar used in Figure 2.
  final_plot <- ggtree::gheatmap(
    base_plot,
    tip_origin$origin_matrix,
    offset = country_bar_offset,
    width = country_bar_width,
    colnames = FALSE,
    color = NA
  ) +
    ggplot2::scale_fill_manual(
      name = "Sequence origin",
      values = origin_colors,
      breaks = names(origin_colors),
      labels = unname(origin_labels[names(origin_colors)]),
      drop = FALSE,
      na.value = "#FFFFFF"
    ) +
    # gheatmap extends the x-range; restore the tree calendar-time axis.
    ggtree::scale_x_ggtree() +
    ggplot2::guides(
      color = ggplot2::guide_legend(
        order = 1,
        override.aes = list(size = 1.6)
      ),
      fill = ggplot2::guide_legend(order = 2)
    ) +
    ggplot2::scale_y_continuous(
      expand = ggplot2::expansion(mult = c(0.002, 0.002))
    )
  
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  
  output_files <- save_region_tree_plot(
    plot_object = final_plot,
    output_stem = output_stem,
    output_dir = output_dir,
    plot_width = plot_width,
    plot_height = plot_height,
    dpi_tiff = dpi_tiff
  )
  
  tip_file <- file.path(
    output_dir,
    paste0(output_stem, "_tip_metadata.csv")
  )
  origin_count_file <- file.path(
    output_dir,
    paste0(output_stem, "_origin_counts.csv")
  )
  node_file <- file.path(
    output_dir,
    paste0(output_stem, "_node_states.csv")
  )
  mapping_file <- file.path(
    output_dir,
    paste0(output_stem, "_state_mapping.csv")
  )
  count_file <- file.path(
    output_dir,
    paste0(output_stem, "_collapsed_state_counts.csv")
  )
  run_file <- file.path(
    output_dir,
    paste0(output_stem, "_run_summary.csv")
  )
  
  utils::write.csv(
    tip_origin$tip_metadata,
    tip_file,
    row.names = FALSE,
    fileEncoding = "UTF-8"
  )
  
  utils::write.csv(
    tip_origin$origin_counts,
    origin_count_file,
    row.names = FALSE,
    fileEncoding = "UTF-8"
  )
  
  utils::write.csv(
    node_state_table,
    node_file,
    row.names = FALSE,
    fileEncoding = "UTF-8"
  )
  
  utils::write.csv(
    state_mapping,
    mapping_file,
    row.names = FALSE,
    fileEncoding = "UTF-8"
  )
  
  collapsed_state_counts <- node_state_table %>%
    dplyr::filter(!is.na(.data$regional_state_collapsed)) %>%
    dplyr::count(
      .data$regional_state_collapsed,
      name = "n_nodes",
      .drop = FALSE
    )
  
  utils::write.csv(
    collapsed_state_counts,
    count_file,
    row.names = FALSE,
    fileEncoding = "UTF-8"
  )
  
  run_summary <- data.frame(
    period = period_label,
    tree_file = tree_file,
    metadata_file = metadata_file,
    n_tips = n_tips,
    n_korea = korea_n,
    n_background = background_n,
    most_recent_sampling_date = as.character(latest_sampling_date),
    ancestral_state_column = state_column,
    original_states = paste(observed_original_states, collapse = "; "),
    states_collapsed_to_others = paste(collapsed_to_others, collapse = "; "),
    pdf_file = unname(output_files[["pdf"]]),
    tiff_file = unname(output_files[["tiff"]]),
    png_file = unname(output_files[["png"]]),
    stringsAsFactors = FALSE
  )
  
  utils::write.csv(
    run_summary,
    run_file,
    row.names = FALSE,
    fileEncoding = "UTF-8"
  )
  
  message("Most recent sampling date: ", latest_sampling_date)
  message("Tree tips: ", n_tips)
  message("Korea: ", korea_n, "; background: ", background_n)
  message("Ancestral-state field: ", state_column)
  message("Saved PDF: ", output_files[["pdf"]])
  message("Saved TIFF: ", output_files[["tiff"]])
  message("Saved PNG: ", output_files[["png"]])
  
  invisible(list(
    plot = final_plot,
    tree = mcc_tree,
    tip_metadata = tip_origin$tip_metadata,
    origin_counts = tip_origin$origin_counts,
    node_states = node_state_table,
    state_mapping = state_mapping,
    run_summary = run_summary
  ))
}

# ----------------------------------------------------------------------------
# 4. Locate the two MCC-tree files and two metadata files
# ----------------------------------------------------------------------------
tree_2016_2018 <- find_one_file(
  data_dir,
  patterns = c(
    "^mcc[_ .-]*tree[_ .-]*2016[_ .-]*2018",
    "mcc.*2016.*2018"
  ),
  description = "the 2016-2018 regional MCC tree"
)


metadata_2016_2018 <- find_one_file(
  data_dir,
  patterns = c(
    "^season[_ .-]*2016[_ .-]*18.*\\.(csv|xlsx|xls)$",
    "2016.*18.*\\.(csv|xlsx|xls)$"
  ),
  description = "the 2016-2018 sequence metadata file"
)

tree_2020_2024 <- find_one_file(
  data_dir,
  patterns = c(
    "^mcc[_ .-]*tree[_ .-]*2020[_ .-]*2024",
    "mcc.*2020.*2024"
  ),
  description = "the 2020-2024 regional MCC tree"
)


metadata_2020_2024 <- find_one_file(
  data_dir,
  patterns = c(
    "^season[_ .-]*2020[_ .-]*24.*\\.(csv|xlsx|xls)$",
    "2020.*24.*\\.(csv|xlsx|xls)$"
  ),
  description = "the 2020-2024 sequence metadata file"
)

# ----------------------------------------------------------------------------
# 5. Produce the two period-specific plots
# ----------------------------------------------------------------------------
figure3_mcc_2016_2018 <- plot_regional_mcc_tree(
  tree_file = tree_2016_2018,
  metadata_file = metadata_2016_2018,
  period_label = "2016–2018",
  output_stem = "Figure3_MCC_region_country_bar_2016_2018",
  output_dir = output_dir,
  region_colors = region_colors,
  region_labels = region_labels,
  focal_states = focal_states,
  legend_states = focal_states,
  origin_colors = origin_colors,
  origin_labels = origin_labels,
  korea_values = korea_values,
  ladderize = TRUE,
  show_sample_counts = FALSE,
  plot_width = 9.0,
  plot_height = 7.5,
  branch_size = 0.75,
  country_bar_width = 0.035
)

figure3_mcc_2020_2024 <- plot_regional_mcc_tree(
  tree_file = tree_2020_2024,
  metadata_file = metadata_2020_2024,
  period_label = "2020–2024",
  output_stem = "Figure3_MCC_region_country_bar_2020_2024",
  output_dir = output_dir,
  region_colors = region_colors,
  region_labels = region_labels,
  focal_states = focal_states,
  legend_states = c(focal_states, "Others"),
  origin_colors = origin_colors,
  origin_labels = origin_labels,
  korea_values = korea_values,
  ladderize = TRUE,
  show_sample_counts = FALSE,
  plot_width = 9.5,
  plot_height = 16.0,
  branch_size = 0.8,
  country_bar_width = 0.030
)

# Display both plots in an interactive R session.
print(figure3_mcc_2016_2018$plot)
print(figure3_mcc_2020_2024$plot)

message("\nAll regional MCC-tree outputs were saved to:\n", output_dir)


################################################################################
# Revised Figure 3: regional Markov-jump heatmaps and Markov-reward point plots
#
# The two MCC-tree panels are prepared separately. This script creates the
# corresponding regional-transition panels for the revised Figure 3:
#
#   Figure 3B: October 2016-March 2018
#   Figure 3D: October 2020-March 2024
#
# Each panel contains:
#   1. A heatmap of posterior mean ACTUAL Markov-jump counts by directed
#      source-destination pair. Counts are not converted to proportions.
#   2. A compact Markov-reward plot showing posterior means and 95% HPD
#      intervals for CB, CN, GG, JB, and JN.
#
# The grouped state Others is excluded from the 2016–2018 heatmap and retained
# in the 2020–2024 heatmap. Reward plots show only CB, CN, GG, JB, and JN.
#
# Input files
#   Figure3_region_transition_markov_jump_count_summary.csv
#   Figure3_region_markov_reward_summary.csv
#
# Main outputs
#   Figure3B_heatmap_reward_2016_2018.pdf/.tiff/.png
#   Figure3D_heatmap_reward_2020_2024.pdf/.tiff/.png
#   Standalone heatmap and reward plots for each period
################################################################################

# Install once if needed:
# install.packages(c("dplyr", "tidyr", "ggplot2", "scales", "patchwork"))

required_packages <- c("dplyr", "tidyr", "ggplot2", "scales", "patchwork")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]

if (length(missing_packages) > 0L) {
  stop(
    "Install the following packages before running the script: ",
    paste(missing_packages, collapse = ", "),
    call. = FALSE
  )
}

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(scales)
  library(patchwork)
})

# ==============================================================================
# 1. USER SETTINGS
# ==============================================================================

# Run the script from the repository root, or set HPAI_PROJECT_ROOT
# to the repository root before sourcing this file.
project_root <- Sys.getenv("HPAI_PROJECT_ROOT", unset = ".")

data_dir <- file.path(project_root, "data", "figure3")
output_dir <- file.path(
  project_root, "outputs", "figure3", "heatmap_reward"
)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# The script first looks for the exact filenames below. If they do not exist,
# it accepts a numbered copy such as "...(1).csv" or "...(2).csv".
transition_stem <- "Figure3_region_transition_markov_jump_count_summary"
reward_stem <- "Figure3_region_markov_reward_summary"

find_input_csv <- function(directory, file_stem) {
  exact_file <- file.path(directory, paste0(file_stem, ".csv"))
  if (file.exists(exact_file)) {
    return(exact_file)
  }
  
  pattern <- paste0(
    "^", file_stem,
    "(?:[[:space:]]*\\([0-9]+\\))?\\.csv$"
  )
  
  hits <- list.files(
    directory,
    pattern = pattern,
    full.names = TRUE,
    recursive = TRUE,
    ignore.case = TRUE
  )
  
  if (length(hits) == 0L) {
    stop(
      "Could not find ", file_stem, ".csv below:\n", directory,
      call. = FALSE
    )
  }
  
  if (length(hits) > 1L) {
    stop(
      "More than one candidate was found for ", file_stem, ":\n",
      paste(hits, collapse = "\n"),
      "\nKeep one file or assign its exact path in the USER SETTINGS section.",
      call. = FALSE
    )
  }
  
  hits[[1]]
}

transition_file <- find_input_csv(data_dir, transition_stem)
reward_file <- find_input_csv(data_dir, reward_stem)

# The order is shared with the regional MCC trees.
state_order <- c("wild", "CB", "CN", "GG", "JB", "JN", "Others")
state_order_2016 <- c("wild", "CB", "CN", "GG", "JB", "JN")
sink_order <- rev(state_order)
sink_order_2016 <- rev(state_order_2016)

# Wild and Others are not included in the reward inset. Wild-bird sequences and
# domestic regional sequences were not represented under comparable sampling
# frameworks, and Others is a combined visualization category rather than one
# province.
reward_states <- c("CB", "CN", "GG", "JB", "JN")
period_order <- c("2016-2018", "2020-2024")

state_labels <- c(
  wild = "Wild",
  CB = "CB",
  CN = "CN",
  GG = "GG",
  JB = "JB",
  JN = "JN",
  Others = "Others"
)

period_labels <- c(
  `2016-2018` = "October 2016-March 2018",
  `2020-2024` = "October 2020-March 2024"
)

# Province colors for the Markov-reward points match Figure 1.
region_colors <- c(
  CB = "#2C75AA",
  CN = "#A8D3E3",
  GG = "#F8F6BD",
  JB = "#F3A962",
  JN = "#CB1F1F",
  Others = "#CBCDCC"
)

# Blue palette matched to the original submitted Figure 3 heatmaps.
heatmap_blue_palette <- c(
  "#F7FBFF",
  "#DEEBF7",
  "#9ECAE1",
  "#4292C6",
  "#08519C"
)

# The two analysis windows have different durations and very different count
# ranges. FALSE gives each heatmap its own color range, preserving within-window
# patterns; actual values remain printed in every cell. Set TRUE to impose one
# common color scale across the two windows.
use_common_heatmap_scale <- FALSE

# A linear scale is used so color-bar tick intervals are evenly spaced.
heatmap_transform <- "identity"

# Reward plots also use period-specific x-axis limits by default. Set TRUE if a
# common cross-period axis is preferred.
use_common_reward_scale <- FALSE

# ==============================================================================
# 2. READ AND VALIDATE INPUTS
# ==============================================================================

read_csv_flexible <- function(path, required_columns) {
  # Read the file as text first so that a UTF-8 BOM attached to the first
  # column name can be removed reliably on Windows. CP949/EUC-KR fallbacks
  # are retained for later files saved with a Korean Windows encoding.
  encodings <- c("UTF-8", "CP949", "EUC-KR", "latin1")
  detected_columns <- list()
  
  for (encoding in encodings) {
    lines <- try(
      readLines(
        path,
        encoding = encoding,
        warn = FALSE,
        skipNul = TRUE
      ),
      silent = TRUE
    )
    
    if (inherits(lines, "try-error") || length(lines) == 0L) {
      next
    }
    
    # Remove a true UTF-8 BOM and its common mojibake representation.
    lines[1] <- sub("^\ufeff", "", lines[1])
    lines[1] <- sub("^ï»¿", "", lines[1])
    
    attempt <- try(
      read.csv(
        text = paste(lines, collapse = "\n"),
        stringsAsFactors = FALSE,
        check.names = FALSE,
        strip.white = TRUE,
        comment.char = "",
        quote = "\""
      ),
      silent = TRUE
    )
    
    if (inherits(attempt, "try-error")) {
      next
    }
    
    names(attempt) <- trimws(names(attempt))
    names(attempt) <- sub("^\ufeff", "", names(attempt))
    names(attempt) <- sub("^ï»¿", "", names(attempt))
    
    detected_columns[[encoding]] <- names(attempt)
    
    if (all(required_columns %in% names(attempt))) {
      message(
        "Read ", basename(path), " using ", encoding,
        "; columns detected: ", paste(names(attempt), collapse = ", ")
      )
      return(attempt)
    }
  }
  
  diagnostic_text <- if (length(detected_columns) == 0L) {
    "No readable header was detected."
  } else {
    paste(
      vapply(
        names(detected_columns),
        function(enc) {
          paste0(
            enc, ": ",
            paste(detected_columns[[enc]], collapse = ", ")
          )
        },
        character(1)
      ),
      collapse = "\n"
    )
  }
  
  stop(
    "Could not read the CSV with the expected columns:\n",
    path,
    "\n\nRequired columns:\n  ",
    paste(required_columns, collapse = ", "),
    "\n\nColumns detected during the read attempts:\n",
    diagnostic_text,
    call. = FALSE
  )
}

# Only identifier columns are required at the file-reading stage.
# Summary statistics can be read directly from numeric columns or reconstructed
# from table_estimate, e.g.:
#   1.31 (95% HPD 0.00-4.00)
required_transition_columns <- c(
  "period", "source", "sink"
)

required_reward_columns <- c(
  "period", "state"
)

transition_df <- read_csv_flexible(
  transition_file,
  required_transition_columns
)

reward_df <- read_csv_flexible(
  reward_file,
  required_reward_columns
)

# Parse posterior summaries from table_estimate when compact CSV files do not
# contain separate posterior_mean or HPD columns.
add_estimate_columns <- function(
    data,
    data_name,
    require_hpd = FALSE) {
  
  has_table_estimate <- "table_estimate" %in% names(data)
  
  if (!"posterior_mean" %in% names(data)) {
    if (!has_table_estimate) {
      stop(
        data_name,
        " must contain either posterior_mean or table_estimate.",
        call. = FALSE
      )
    }
    
    estimate_text <- as.character(data$table_estimate)
    estimate_text <- gsub("[\u2013\u2014\u2212]", "-", estimate_text)
    
    mean_text <- sub(
      "^\\s*<?\\s*([0-9eE+.-]+).*$",
      "\\1",
      estimate_text,
      perl = TRUE
    )
    
    data$posterior_mean <- suppressWarnings(
      as.numeric(mean_text)
    )
  }
  
  if (isTRUE(require_hpd)) {
    missing_hpd_columns <- setdiff(
      c("hpd_lower", "hpd_upper"),
      names(data)
    )
    
    if (length(missing_hpd_columns) > 0L) {
      if (!has_table_estimate) {
        stop(
          data_name,
          " must contain hpd_lower and hpd_upper, or table_estimate.",
          call. = FALSE
        )
      }
      
      estimate_text <- as.character(data$table_estimate)
      estimate_text <- gsub("[\u2013\u2014\u2212]", "-", estimate_text)
      
      lower_text <- sub(
        "^.*HPD\\s*([0-9eE+.-]+)\\s*-\\s*([0-9eE+.-]+).*$",
        "\\1",
        estimate_text,
        ignore.case = TRUE,
        perl = TRUE
      )
      
      upper_text <- sub(
        "^.*HPD\\s*([0-9eE+.-]+)\\s*-\\s*([0-9eE+.-]+).*$",
        "\\2",
        estimate_text,
        ignore.case = TRUE,
        perl = TRUE
      )
      
      if (!"hpd_lower" %in% names(data)) {
        data$hpd_lower <- suppressWarnings(
          as.numeric(lower_text)
        )
      }
      
      if (!"hpd_upper" %in% names(data)) {
        data$hpd_upper <- suppressWarnings(
          as.numeric(upper_text)
        )
      }
    }
  }
  
  data$posterior_mean <- suppressWarnings(
    as.numeric(data$posterior_mean)
  )
  
  if ("hpd_lower" %in% names(data)) {
    data$hpd_lower <- suppressWarnings(
      as.numeric(data$hpd_lower)
    )
  }
  
  if ("hpd_upper" %in% names(data)) {
    data$hpd_upper <- suppressWarnings(
      as.numeric(data$hpd_upper)
    )
  }
  
  if (anyNA(data$posterior_mean)) {
    bad_rows <- which(is.na(data$posterior_mean))
    
    stop(
      "Could not derive posterior_mean for ",
      data_name,
      " row(s): ",
      paste(utils::head(bad_rows, 10L), collapse = ", "),
      call. = FALSE
    )
  }
  
  if (
    isTRUE(require_hpd) &&
    (
      anyNA(data$hpd_lower) ||
      anyNA(data$hpd_upper)
    )
  ) {
    stop(
      "Could not derive complete 95% HPD bounds for ",
      data_name,
      ".",
      call. = FALSE
    )
  }
  
  data
}

transition_df <- add_estimate_columns(
  transition_df,
  data_name = "transition table",
  require_hpd = FALSE
)

reward_df <- add_estimate_columns(
  reward_df,
  data_name = "reward table",
  require_hpd = TRUE
)

numeric_transition_columns <- intersect(
  c(
    "n_draws", "posterior_mean", "posterior_median",
    "hpd_lower", "hpd_upper", "posterior_pr_gt_0"
  ),
  names(transition_df)
)
numeric_reward_columns <- intersect(
  c(
    "n_draws", "posterior_mean", "posterior_median",
    "hpd_lower", "hpd_upper", "posterior_pr_gt_0"
  ),
  names(reward_df)
)

transition_df <- transition_df %>%
  filter(
    period %in% period_order,
    source %in% state_order,
    sink %in% state_order
  ) %>%
  mutate(
    across(all_of(numeric_transition_columns), as.numeric),
    period = factor(period, levels = period_order),
    source = as.character(source),
    sink = as.character(sink)
  )

reward_df <- reward_df %>%
  filter(
    period %in% period_order,
    state %in% reward_states
  ) %>%
  mutate(
    across(all_of(numeric_reward_columns), as.numeric),
    period = factor(period, levels = period_order),
    state = as.character(state)
  )

unknown_transition_states <- setdiff(
  unique(c(transition_df$source, transition_df$sink)),
  state_order
)
unknown_reward_states <- setdiff(unique(reward_df$state), state_order)

if (length(unknown_transition_states) > 0L) {
  stop(
    "Transition table contains state(s) not listed in state_order: ",
    paste(unknown_transition_states, collapse = ", "),
    call. = FALSE
  )
}
if (length(unknown_reward_states) > 0L) {
  stop(
    "Reward table contains state(s) not listed in state_order: ",
    paste(unknown_reward_states, collapse = ", "),
    call. = FALSE
  )
}

common_fill_max <- max(transition_df$posterior_mean, na.rm = TRUE)
common_reward_max <- max(
  reward_df$hpd_upper[reward_df$state %in% reward_states],
  na.rm = TRUE
)

# ==============================================================================
# 3. HEATMAP FUNCTIONS
# ==============================================================================

make_linear_fill_scale <- function(max_value, target_intervals = 4L) {
  if (!is.finite(max_value) || max_value <= 0) {
    return(list(limit = 1, breaks = c(0, 1)))
  }
  
  # pretty() gives round labels such as 0, 1, 2, ... or 0, 10, 20, ...
  # Because the heatmap scale is linear, these labels are also evenly spaced
  # along the color bar.
  candidate_breaks <- pretty(
    c(0, max_value),
    n = target_intervals
  )
  candidate_breaks <- candidate_breaks[candidate_breaks >= 0]
  
  upper_limit <- min(
    candidate_breaks[candidate_breaks >= max_value]
  )
  
  if (!is.finite(upper_limit)) {
    upper_limit <- max(candidate_breaks)
  }
  
  breaks <- candidate_breaks[candidate_breaks <= upper_limit]
  
  list(
    limit = upper_limit,
    breaks = breaks
  )
}

format_jump_label <- function(x) {
  ifelse(
    is.na(x),
    "",
    ifelse(
      x > 0 & x < 0.01,
      "<0.01",
      ifelse(x >= 10, sprintf("%.1f", x), sprintf("%.2f", x))
    )
  )
}

prepare_heatmap_data <- function(data, period_value) {
  active_state_order <- if (period_value == "2016-2018") {
    state_order_2016
  } else {
    state_order
  }
  
  active_sink_order <- if (period_value == "2016-2018") {
    sink_order_2016
  } else {
    sink_order
  }
  
  period_data <- data %>%
    filter(
      as.character(period) == period_value,
      source %in% active_state_order,
      sink %in% active_state_order
    )
  
  observed_states <- union(period_data$source, period_data$sink)
  
  expand_grid(
    source = active_state_order,
    sink = active_state_order
  ) %>%
    left_join(
      period_data %>%
        select(
          source,
          sink,
          posterior_mean,
          any_of(c(
            "n_draws",
            "posterior_median",
            "hpd_lower",
            "hpd_upper",
            "posterior_pr_gt_0",
            "transition_class",
            "route",
            "table_estimate"
          ))
        ),
      by = c("source", "sink")
    ) %>%
    mutate(
      diagonal = source == sink,
      structurally_absent =
        !(source %in% observed_states & sink %in% observed_states),
      tile_type = case_when(
        diagonal ~ "diagonal",
        structurally_absent ~ "not represented",
        TRUE ~ "route"
      ),
      cell_label = if_else(
        tile_type == "route",
        format_jump_label(posterior_mean),
        ""
      ),
      # Match the ordering of the original submitted Figure 3.
      source = factor(source, levels = rev(active_state_order)),
      sink = factor(sink, levels = active_sink_order)
    )
}

plot_transition_heatmap <- function(data, period_value, fill_max) {
  plot_data <- prepare_heatmap_data(data, period_value)
  
  fill_scale <- make_linear_fill_scale(fill_max)
  
  route_data <- plot_data %>%
    filter(tile_type == "route") %>%
    mutate(
      fill_fraction = posterior_mean / fill_scale$limit,
      text_color = if_else(fill_fraction >= 0.55, "white", "black")
    )
  
  ggplot(plot_data, aes(x = sink, y = source)) +
    geom_tile(
      data = filter(plot_data, tile_type == "not represented"),
      fill = "#D9D9D9",
      color = "white",
      linewidth = 0.55
    ) +
    geom_tile(
      data = filter(plot_data, tile_type == "diagonal"),
      fill = "white",
      color = "white",
      linewidth = 0.55
    ) +
    geom_tile(
      data = route_data,
      aes(fill = posterior_mean),
      color = "white",
      linewidth = 0.55
    ) +
    geom_text(
      data = route_data,
      aes(label = cell_label, color = text_color),
      size = 2.85,
      show.legend = FALSE
    ) +
    scale_color_identity() +
    scale_fill_gradientn(
      name = "Posterior mean\nMarkov jumps",
      colours = heatmap_blue_palette,
      limits = c(0, fill_scale$limit),
      breaks = fill_scale$breaks,
      labels = scales::label_number(accuracy = 0.01, trim = TRUE),
      oob = scales::squish,
      guide = guide_colorbar(
        title.position = "top",
        title.hjust = 0.5,
        label.position = "right",
        barheight = grid::unit(3.0, "cm"),
        barwidth = grid::unit(0.42, "cm"),
        ticks = TRUE,
        frame.colour = "grey35"
      )
    ) +
    scale_x_discrete(labels = state_labels, drop = FALSE) +
    scale_y_discrete(labels = state_labels, drop = FALSE) +
    coord_fixed() +
    labs(
      title = unname(period_labels[period_value]),
      x = "Destination state",
      y = "Source state"
    ) +
    theme_classic(base_size = 10) +
    theme(
      plot.title = element_text(face = "bold", hjust = 0.5, size = 11.5),
      axis.text.x = element_text(angle = 45, hjust = 1, color = "black"),
      axis.text.y = element_text(color = "black"),
      axis.line = element_blank(),
      axis.ticks = element_blank(),
      legend.title = element_text(size = 8.5, lineheight = 0.95),
      legend.text = element_text(size = 8),
      legend.spacing.y = grid::unit(0.08, "cm"),
      plot.margin = margin(6, 6, 6, 6)
    )
}

# ==============================================================================
# 4. MARKOV-REWARD POINT + 95% HPD FUNCTIONS
# ==============================================================================

plot_region_rewards <- function(data, period_value, reward_limit = NULL) {
  plot_data <- data %>%
    filter(
      as.character(period) == period_value,
      state %in% reward_states
    ) %>%
    mutate(state = factor(state, levels = rev(reward_states)))
  
  if (nrow(plot_data) != length(reward_states)) {
    warning(
      "Not all five focal provinces were found in the reward table for ",
      period_value, "."
    )
  }
  
  ggplot(plot_data, aes(x = posterior_mean, y = state)) +
    geom_segment(
      aes(
        x = hpd_lower,
        xend = hpd_upper,
        y = state,
        yend = state
      ),
      linewidth = 0.75,
      color = "grey30"
    ) +
    geom_point(
      aes(fill = state),
      shape = 21,
      size = 3.3,
      stroke = 0.65,
      color = "grey20"
    ) +
    scale_fill_manual(values = region_colors[reward_states], guide = "none") +
    scale_x_continuous(
      limits = if (is.null(reward_limit)) c(0, NA) else c(0, reward_limit),
      expand = expansion(mult = c(0, 0.08))
    ) +
    labs(
      title = "Markov rewards",
      x = "Cumulative lineage time (years)",
      y = NULL
    ) +
    theme_classic(base_size = 9) +
    theme(
      plot.title = element_text(face = "bold", size = 9.5, hjust = 0.5),
      axis.text.y = element_text(face = "bold", color = "black"),
      axis.text.x = element_text(color = "black"),
      axis.title.x = element_text(size = 8.2),
      plot.margin = margin(22, 4, 6, 4)
    )
}

# ==============================================================================
# 5. CREATE FIGURE 3B AND 3D
# ==============================================================================

make_period_panel <- function(period_value) {
  fill_max <- if (isTRUE(use_common_heatmap_scale)) {
    common_fill_max
  } else {
    max(
      transition_df$posterior_mean[
        as.character(transition_df$period) == period_value
      ],
      na.rm = TRUE
    )
  }
  
  reward_limit <- if (isTRUE(use_common_reward_scale)) {
    common_reward_max
  } else {
    NULL
  }
  
  heatmap_plot <- plot_transition_heatmap(
    transition_df,
    period_value,
    fill_max
  )
  
  reward_plot <- plot_region_rewards(
    reward_df,
    period_value,
    reward_limit = reward_limit
  )
  
  # A compact right-side inset-like panel is used rather than overlaying the
  # reward plot on top of source-destination cells.
  combined_plot <- patchwork::wrap_plots(
    heatmap_plot,
    reward_plot,
    nrow = 1,
    widths = c(3.55, 1.25)
  )
  
  list(
    heatmap = heatmap_plot,
    reward = reward_plot,
    combined = combined_plot
  )
}

save_plot_formats <- function(plot_object, file_stem, width, height) {
  ggplot2::ggsave(
    file.path(output_dir, paste0(file_stem, ".pdf")),
    plot_object,
    width = width,
    height = height,
    units = "in",
    bg = "white",
    limitsize = FALSE
  )
  
  ggplot2::ggsave(
    file.path(output_dir, paste0(file_stem, ".tiff")),
    plot_object,
    width = width,
    height = height,
    units = "in",
    dpi = 600,
    compression = "lzw",
    bg = "white",
    limitsize = FALSE
  )
  
  ggplot2::ggsave(
    file.path(output_dir, paste0(file_stem, ".png")),
    plot_object,
    width = width,
    height = height,
    units = "in",
    dpi = 300,
    bg = "white",
    limitsize = FALSE
  )
}

figure3_2016_2018 <- make_period_panel("2016-2018")
figure3_2020_2024 <- make_period_panel("2020-2024")

save_plot_formats(
  figure3_2016_2018$combined,
  "Figure3B_heatmap_reward_2016_2018",
  width = 9.0,
  height = 5.2
)
save_plot_formats(
  figure3_2020_2024$combined,
  "Figure3D_heatmap_reward_2020_2024",
  width = 9.0,
  height = 5.2
)

save_plot_formats(
  figure3_2016_2018$heatmap,
  "Figure3B_heatmap_only_2016_2018",
  width = 6.3,
  height = 5.2
)
save_plot_formats(
  figure3_2020_2024$heatmap,
  "Figure3D_heatmap_only_2020_2024",
  width = 6.3,
  height = 5.2
)

save_plot_formats(
  figure3_2016_2018$reward,
  "Figure3B_reward_only_2016_2018",
  width = 3.3,
  height = 3.1
)
save_plot_formats(
  figure3_2020_2024$reward,
  "Figure3D_reward_only_2020_2024",
  width = 3.3,
  height = 3.1
)

figure3_BD_preview <- patchwork::wrap_plots(
  figure3_2016_2018$combined,
  figure3_2020_2024$combined,
  ncol = 1
)

save_plot_formats(
  figure3_BD_preview,
  "Figure3BD_heatmap_reward_preview",
  width = 9.0,
  height = 10.4
)

# Display the four component plots separately in an interactive R session.
# Running these lines opens each plot individually in the RStudio Plots pane.
print(figure3_2016_2018$heatmap)
print(figure3_2016_2018$reward)
print(figure3_2020_2024$heatmap)
print(figure3_2020_2024$reward)

message("Transition input: ", transition_file)
message("Reward input: ", reward_file)
message("Figure 3 heatmap/reward outputs saved to: ", output_dir)







