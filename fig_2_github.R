

#####################################################################################################################
#######################  posterior tree / wild to domestic jump proportion 
#####################################################################################################################
library(ape)       
library(stringr)   
library(dplyr)     
library(tidyr)    
library(lubridate) 
library(purrr)     
library(fs)       
library(coda)
library(ggplot2)

# ==============================================================================

# ==============================================================================
tree_file <- "C:/Users/taehee/OneDrive/바탕 화면/My papers/Phylogenetic/Avian Influenza/H5 in Korea data/sequence/korea beast/clade_data/2344b/Seasonal_Analysis/season_wildadd_world/season_2016_18/combined/combined_tree"
combined_file <- "C:/Users/taehee/OneDrive/바탕 화면/My papers/Phylogenetic/Avian Influenza/H5 in Korea data/sequence/korea beast/clade_data/2344b/Seasonal_Analysis/season_wildadd_world/season_2016_18/combined/combined_Host_group.jumpHistory.log"


trees <- read.nexus(tree_file)
state_vec <- as.integer(sub(".*STATE_([0-9]+).*", "\\1", names(trees)))

# Sanity check
stopifnot(length(trees) == length(state_vec))


history_df <- read.table(
  combined_file,
  header = TRUE,
  sep    = "\t",
  fill   = TRUE,
  stringsAsFactors = FALSE,
  check.names      = FALSE
)

# ==============================================================================

# ==============================================================================
## 3-1) History 
extract_jumps <- function(s){
  pat <- "\\{([0-9]+),([0-9eE+.-]+),([^,]+),([^}]+)\\}"
  m   <- str_match_all(s, pat)[[1]]
  if (!nrow(m)) return(NULL)
  tibble(
    count = as.integer(m[,2]) + 1,        
    time  = as.numeric(m[,3]),             
    from  = m[,4],
    to    = m[,5]
  )
}


process_state <- function(tr, state_num, hist_str){
  tip_dates <- as.Date(
    sapply(strsplit(tr$tip.label, "\\|"), `[`, 2),
    format = "%Y-%m-%d"
  )
  latest_dt <- max(tip_dates, na.rm = TRUE)
  

  dep   <- node.depth.edgelength(tr)
  tip_h <- max(dep)
  
  j <- extract_jumps(hist_str)
  if (is.null(j)) return(NULL)
  
  event_h <- j$time                      
  if (any(is.na(event_h) | event_h < 0 | event_h > tip_h)) return(NULL)
  
  event_dt <- latest_dt - event_h * 365.25
  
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

# ==============================================================================
# ==============================================================================
save_dir <- "D:/chunk/jump_chunks"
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
  
  # Flush 
  if (i %% block_size == 0 || i == length(trees)) {
    if (k_out > 0) {
      file_idx <- file_idx + 1
      chunk_df <- bind_rows(res_list[seq_len(k_out)])
      saveRDS(chunk_df, 
              file = file.path(save_dir, sprintf("chunk_%04d.rds", file_idx)))
      rm(chunk_df); res_list[seq_len(k_out)] <- list(NULL); k_out <- 0
      gc()
    }
    message("processed ", i, " / ", length(trees))
  }
}

#  RDS 
rds_files <- dir(save_dir, "\\.rds$", full.names = TRUE)
all_jumps <- purrr::map_dfr(rds_files, readRDS)

# ==============================================================================

# ==============================================================================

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
  )


month_levels <- c(10, 11, 12, 1, 2, 3)


wild_jumps_monthly_count <- all_jumps_filt %>%
  filter(source == "wild") %>%                       
  filter(month %in% month_levels) %>% 
  group_by(state, month) %>%          
  summarise(n = n(), .groups = "drop") %>% 
  complete(state, month = month_levels, fill = list(n = 0))


wild_jumps_proportion <- wild_jumps_monthly_count %>%
  group_by(state) %>%
  mutate(
    n_prior     = n + 0.5,                            # Zero-frequency 
    total_prior = sum(n_prior),
    prop        = n_prior / total_prior
  ) %>%
  ungroup()

# ==============================================================================

# ==============================================================================
monthly_hpd <- wild_jumps_proportion %>%
  group_by(month) %>%
  summarise(
    mean_prop = mean(prop),
    hpd_lower = HPDinterval(as.mcmc(prop))[1, 1],
    hpd_upper = HPDinterval(as.mcmc(prop))[1, 2],
    .groups = "drop"
  )


print(monthly_hpd)



## 
ggplot(monthly_hpd,
       aes(x = factor(month, levels = month_levels),
           y = mean_prop * 100)) +  # ✅ prop → mean_prop로 수정
  geom_bar(stat = "identity", fill = "#8A2BE2", width = 0.8) +

  geom_errorbar(
    aes(ymin = hpd_lower * 100, ymax = hpd_upper * 100),
    width = 0.2,
    color = "gray30",
    linewidth = 0.8
  ) +
  
  labs(x = "Month", y = "Wild → Domestic Proportion (%)",
       title = "Monthly Proportion with 95% HPD") +
  theme_minimal() +
  theme(
    axis.text.x  = element_text(angle = 0, hjust = 0.5),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_blank()
  )


############ Markov Rewards
############ Tracer, Spread3 manually 

# 1.  point estimate + 95% HPD
reward_df <- data.frame(
  HostGroup = c("domestic_Anseriformes", "domestic_Galliformes"),
  Reward = c(5.1, 1.4),
  HPD_lower = c(2.8, 0.5),
  HPD_upper = c(7.6, 2.7)
)

colors <- c(
  "domestic_Galliformes" = "#1b9e77",    
  "domestic_Anseriformes" = "#d95f02"   
)


custom_order <- c("domestic_Anseriformes", "domestic_Galliformes")
reward_df$HostGroup <- factor(reward_df$HostGroup, levels = custom_order)

ggplot(reward_df, aes(x = HostGroup, y = Reward, fill = HostGroup)) +
  geom_bar(stat = "identity", width = 0.6) +
  
  geom_segment(
    aes(x = HostGroup, xend =HostGroup, y = HPD_lower, yend = HPD_upper),
    color = "gray30", linewidth = 0.8
  ) +
  
  geom_point(
    aes(y = Reward),
    color = "gray30", size = 2
  ) +
  
  scale_fill_manual(values = colors) +
  labs(
    title = "Markov Reward by Host with 95% HPD Interval",
    x = "Host",
    y = "Reward"
  ) +
  theme_minimal() +
  theme(
    legend.position = "none",
    axis.text.x = element_text(angle = 15, hjust = 1),
    panel.grid = element_blank()
  )





