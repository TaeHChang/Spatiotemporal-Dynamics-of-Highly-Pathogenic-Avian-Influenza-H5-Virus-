###########################################################
############################# Region jump pattern 
###########################################################


# 1. Load Required Libraries
# ------------------------------------------------------------------------------
library(ape)        # Phylogenetic tree parsing
library(stringr)    # Regular expression parsing
library(dplyr)      # Data manipulation
library(tidyr)      # Handling missing combinations (complete, nesting)
library(lubridate)  # Date/time extraction
library(purrr)      # Functional programming & binding
library(fs)         # File system operations
library(coda)       # MCMC diagnostics and 95% HPD interval calculation
library(ggplot2)

# 2. Input File Paths (Modify these paths as needed)
# ------------------------------------------------------------------------------
tree_file     <- "C:/Users/redwo/OneDrive/바탕 화면/My papers/Phylogenetic/Avian Influenza/H5 in Korea data/sequence/korea beast/clade_data/2344b/Seasonal_Analysis/season_wildadd_world/season_2016_18/region/combined/combined_tree"
combined_file <- "C:/Users/redwo/OneDrive/바탕 화면/My papers/Phylogenetic/Avian Influenza/H5 in Korea data/sequence/korea beast/clade_data/2344b/Seasonal_Analysis/season_wildadd_world/season_2016_18/region/combined/combined_region.jumpHistory.log"

# 3. Read Data & Sanity Check
# ------------------------------------------------------------------------------
trees <- read.nexus(tree_file)
state_vec <- as.integer(sub(".*STATE_([0-9]+).*", "\\1", names(trees)))
stopifnot(length(trees) == length(state_vec)) # Ensure matching lengths

history_df <- read.table(
  combined_file, header = TRUE, sep = "\t", fill = TRUE,
  stringsAsFactors = FALSE, check.names = FALSE
)

# 4. Define Parsing & Time-Scaling Functions
# ------------------------------------------------------------------------------
# Extract jumps from completeHistory format: {branch, time, from, to}
extract_jumps <- function(s){
  pat <- "\\{([0-9]+),([0-9eE+.-]+),([^,]+),([^}]+)\\}"
  m   <- str_match_all(s, pat)[[1]]
  if (!nrow(m)) return(NULL)
  tibble(
    count = as.integer(m[,2]) + 1,
    time  = as.numeric(m[,3]), # Absolute time (backward from MRST)
    from  = m[,4],
    to    = m[,5]
  )
}

# Map jump history to tree and calculate exact calendar dates
process_state <- function(tr, state_num, hist_str){
  tip_dates <- as.Date(
    sapply(strsplit(tr$tip.label, "\\|"), `[`, 2),
    format = "%Y-%m-%d"
  )
  latest_dt <- max(tip_dates, na.rm = TRUE) # Most Recent Sample Time (MRST)
  
  dep   <- node.depth.edgelength(tr)
  tip_h <- max(dep)
  
  j <- extract_jumps(hist_str)
  if (is.null(j)) return(NULL)
  
  event_h <- j$time
  if (any(is.na(event_h) | event_h < 0 | event_h > tip_h)) return(NULL)
  
  event_dt <- latest_dt - event_h * 365.25 # Convert absolute height to calendar date
  
  tibble(
    state = state_num,
    time  = event_h,
    from  = j$from,
    to    = j$to,
    date  = event_dt,
    year  = lubridate::year(event_dt),
    month = lubridate::month(event_dt)
  )
}

# 5. Extract and Cache Jumps (Memory-safe Chunking)
# ------------------------------------------------------------------------------
save_dir <- "D:/chunk/jump_chunks_region" 
dir_create(save_dir)

block_size <- 1000
res_list   <- vector("list", length = block_size)
k_out <- 0; file_idx <- 0

for (i in seq_along(trees)) {
  st       <- state_vec[i]
  hist_str <- history_df$completeHistory_1[ history_df$state == st ]
  
  if (length(hist_str)) {
    tmp <- process_state(trees[[i]], st, hist_str[[1]])
    if (!is.null(tmp)) {
      k_out <- k_out + 1
      res_list[[k_out]] <- tmp
    }
  }
  
  if (i %% block_size == 0 || i == length(trees)) {
    if (k_out > 0) {
      file_idx <- file_idx + 1
      chunk_df <- bind_rows(res_list[seq_len(k_out)])
      saveRDS(chunk_df, file = file.path(save_dir, sprintf("chunk_%04d.rds", file_idx)))
      rm(chunk_df); res_list[seq_len(k_out)] <- list(NULL); k_out <- 0
      gc()
    }
    message("Processed tree ", i, " / ", length(trees))
  }
}

rds_files <- dir(save_dir, "\\.rds$", full.names = TRUE)
all_jumps <- purrr::map_dfr(rds_files, readRDS)

# 6. Data Filtering & Bayesian Proportion Calculation
# ------------------------------------------------------------------------------
# Helper to remove trailing numbers from category labels
clean_category <- function(category) {
  gsub("\\s\\d+$", "", category)
}

all_jumps_filt <- all_jumps %>%
  filter(
    (year > 2016 | (year == 2016 & month >= 9)) & 
      (year < 2018 | (year == 2018 & month <= 4))   
  ) %>%
  mutate(
    source = clean_category(from),
    sink   = clean_category(to)
  ) %>%
  mutate(
    source = ifelse(source == "SJ", "CB", source),
    sink   = ifelse(sink   == "SJ", "CB", sink)
  ) %>%
  filter(source != "Human") 

# Calculate jump proportions per MCMC state using Jeffreys prior (Additive smoothing)
jump_counts_per_state <- all_jumps_filt %>%
  group_by(state, source, sink) %>%
  summarise(n = n(), .groups = "drop") %>%
  # Fill 0 for pathways that didn't occur in specific trees to prevent missing state data
  complete(state = state_vec, nesting(source, sink), fill = list(n = 0)) %>%
  group_by(state) %>%
  mutate(
    n_prior = n + 0.5,                  # Apply Jeffreys prior (avoids zero-frequency problem)
    total_prior = sum(n_prior),
    prop = n_prior / total_prior        # Posterior proportion per tree
  ) %>%
  ungroup()

# 7. Final Summary: Mean Proportion & 95% HPD Intervals
# ------------------------------------------------------------------------------
final_markov_jumps <- jump_counts_per_state %>%
  group_by(source, sink) %>%
  summarise(
    mean_proportion = mean(prop) * 100,                     # Convert to percentage
    hpd_lower = HPDinterval(as.mcmc(prop))[1, 1] * 100,
    hpd_upper = HPDinterval(as.mcmc(prop))[1, 2] * 100,
    .groups = "drop"
  ) %>%
  arrange(desc(mean_proportion))

# View final aggregated result
print(final_markov_jumps)


############## HEatmap
ordered_levels <- c("JB", "JN", "CN", "GG", "CB", "wild", "others")
keep_levels <- c("JB", "JN", "CN", "GG", "CB", "wild")

jump_counts_cleaned <- final_markov_jumps %>%
  group_by(source, sink) %>%
  summarise(
    mean_proportion = sum(mean_proportion),
    .groups = "drop"
  ) %>%
  mutate(
    source = factor(source, levels = ordered_levels),
    sink   = factor(sink,   levels = ordered_levels)
  ) 


ggplot(jump_counts_cleaned, aes(x = sink, y = source, fill = mean_proportion)) +
  geom_tile(color = "white") +
  scale_fill_gradient(low = "#f0f0f0", high = "#67001f", name = "Markov Jumps") +
  labs(
    title = "Markov Jump Counts Between Regions",
    x = "Sink", y = "Source"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid = element_blank()
  )


#### Markov Rewards

region_colors <- c(
  "wild" = "#8A2BE2",
  "others" = "gray90",
  "CN"     = "#80b1d3",
  "GG"     = "#8dd3c7",
  "JB"     = "#B57EDC",
  "CB"     = "#ffd54f",
  "JN"     = "#fb8072"
)


# 1.
reward_df <- data.frame(
  Region = c("JN", "JB", "CN", "GG", "CB"),
  Reward = c(3.2, 1.4, 0.2, 0.9, 0.1),
  HPD_lower = c(1.5, 0.4, 0.1, 0.3, 0.05),
  HPD_upper = c(5.8, 3.9, 0.5, 1.4, 0.2)
)

custom_order <- c("JN", "JB", "CN", "GG", "CB")
reward_df$Region <- factor(reward_df$Region, levels = custom_order)

ggplot(reward_df, aes(x = Region, y = Reward, fill = Region)) +
  geom_bar(stat = "identity", width = 0.6) +
  geom_segment(
    aes(x = Region, xend = Region, y = HPD_lower, yend = HPD_upper),
    color = "gray30", linewidth = 0.8
  ) +
  geom_point(
    aes(y = Reward),
    color = "gray30", size = 2
  ) +
  
  scale_fill_manual(values = region_colors) +
  labs(
    title = "Markov Reward by Region with 95% HPD Interval",
    x = "Region",
    y = "Reward"
  ) +
  theme_minimal() +
  theme(
    legend.position = "none",
    axis.text.x = element_text(angle = 15, hjust = 1),
    panel.grid = element_blank()
  )





