#####################################
############### GLM
#####################################


library(tidyverse) 
library(scales)    
library(lme4)     
library(car)       
library(emmeans)  



df_combined_merged <- read_csv("C:\\Users\\taehee\\OneDrive\\바탕 화면\\My papers\\Phylogenetic\\Avian Influenza\\H5 in Korea data\\환경변수/discrete_glm_data_rev2.csv")
names(df_combined_merged)


df_sampled <- df_combined_merged %>% 
  mutate(slaughter = Anseriformes_slaughter + Galliformes_slaughter)


######################################################################################
##### Wild as source 
######################################################################################



###################### log  + z-score .
vars_to_log_std <- c("mean_agri_total"   ,          "mean_agri"     ,             
                     "sum_preci_cold"    ,          "sum_preci_total"    ,        
                     "Anseriformes_mean_farm"  ,    "Galliformes_mean_farm"  ,     "Anseriformes_mean_abundance",
                     "Galliformes_mean_abundance",  "total_area_km2"      ,        "Anas_formosa_mean"    ,      
                     "Anas_acuta_mean"   ,          "Anser_albifrons_mean"   ,     "Anas_crecca_mean"      ,     
                     "Aix_galericulata_mean"   ,    "Anas_platyrhynchos_mean"   ,  "Anser_fabalis_mean"    ,     
                     "Anas_zonorhyncha_mean",  "hazard_mean"  ,   "dst_sample", "forest_loss_mean", "disinfection", "Anseriformes_slaughter",
                     "Galliformes_slaughter", "slaughter", "mean_pred_SR")

df_combined_merged_stan <- df_sampled %>% 
  ## (a) log
  mutate(across(all_of(vars_to_log_std),
                ~ log(.x + 1e-6),
                .names = "{.col}_log")) %>%
  
  ## (b) z‑score 
  mutate(across(ends_with("_log"),
                ~ as.numeric(scale(.)),
                .names = "{.col}_z")) %>% 
  rename(
    period_var = period,
    stepID_var = stepID
  )  %>% 
  mutate(
    w_BF = BF / (1 + BF),               
    w_BF = pmin(pmax(w_BF, 0.05), 0.99)  
  ) %>% 
  mutate(stepID_global = interaction(period_var, stepID_var, drop = TRUE))



#################### Multi model 


fit_log_1_fix <- lmer(log_lambda ~ forest_loss_mean_log_z + mean_pred_SR_log_z +  hazard_mean_log_z + 
                        Anseriformes_mean_farm_log_z + dst_sample_log_z + period_var +
                        (1 | destination) + (1 | stepID_global), 
                      data = df_combined_merged_stan,
                      control = lmerControl(check.conv.grad = "ignore")) 

summary(fit_log_1_fix)
vif(fit_log_1_fix)


order_vec <- c(
  "forest_loss_mean_log_z",
  "mean_pred_SR_log_z",
  "hazard_mean_log_z",
  "Anseriformes_mean_farm_log_z",
  "dst_sample_log_z",
  "period_var"           
)


coef_mat <- summary(fit_log_1_fix)$coefficients

fit_coefs_df <- as_tibble(coef_mat, rownames = "term") %>%
  filter(term != "(Intercept)") %>%
  transmute(
    term,
    estimate = Estimate,
    se       = `Std. Error`,
    lower95  = estimate - 1.96 * se,
    upper95  = estimate + 1.96 * se,
    order_key = case_when(
      grepl("^period_var", term) ~ "period_var",
      TRUE                       ~ term
    ),
    variable = case_when(
      grepl("^period_var", term) ~ "period_var",
      TRUE                       ~ term
    ),
    sig = case_when(
      lower95 > 0 ~ "Positive",
      upper95 < 0 ~ "Negative",
      TRUE        ~ "NS"
    )
  )


present_keys <- unique(fit_coefs_df$order_key)
order_use    <- order_vec[order_vec %in% present_keys]
others       <- setdiff(present_keys, order_use) 
y_levels <- rev(c(order_use, others))

fit_coefs_df <- fit_coefs_df %>%
  mutate(variable = factor(variable, levels = y_levels))


fit_coefs_df_rr <- fit_coefs_df %>%
  mutate(
    ratio      = exp(estimate),     
    ratio_low  = exp(lower95),      
    ratio_high = exp(upper95)       
  )



ggplot(fit_coefs_df_rr,
       aes(y = variable,
           x = ratio,
           xmin = ratio_low,
           xmax = ratio_high,
           color = sig)) +
  geom_vline(xintercept = 1, linetype = "dashed", linewidth = .4) +
  geom_errorbarh(height = 0, linewidth = .8, alpha = 0.6) +
  geom_point(size = 4) +
  scale_x_continuous(
    trans = "log10",
    breaks = c(0.5, 0.75, 1, 1.5, 2, 3),  
    labels = scales::label_number(accuracy = 0.01)
  ) +
  scale_color_manual(values = c(Positive = "#DC143C",
                                Negative = "#0000CD",
                                NS        = "#696969")) +
  labs(x = "Rate ratio (exp β), log10 scale",
       y = NULL,
       color = "95% CI vs 1") +
  theme_minimal(base_size = 13) +
  theme(panel.grid.major.y = element_blank())




#################################################################
############### interaction 
##################################################################

# reference level
df_combined_merged_stan$period_var <- factor(df_combined_merged_stan$period_var)
df_combined_merged_stan$period_var <- relevel(df_combined_merged_stan$period_var, ref = "2016_18")
levels(df_combined_merged_stan$period_var)  # "2016_18"

fit_log_farm_interact <- lmer(
  log_lambda ~ Anseriformes_mean_farm_log_z * period_var + forest_loss_mean_log_z + mean_pred_SR_log_z 
  + hazard_mean_log_z +  dst_sample_log_z +
    (1 | destination) + (1 | stepID_global),
  data = df_combined_merged_stan,
  control = lmerControl(check.conv.grad = "ignore")
)

library(emmeans)

emtr <- emtrends(
  fit_log_farm_interact,
  ~ period_var,
  var = "Anseriformes_mean_farm_log_z"
)

summary(emtr)


pairs(emtr)


emtr_rr <- summary(emtr, infer = c(TRUE, TRUE)) |>
  transform(
    RR      = exp(Anseriformes_mean_farm_log_z.trend),
    RR_low  = exp(asymp.LCL),
    RR_high = exp(asymp.UCL)
  )
emtr_rr

emtr_df <- as.data.frame(emtr)

plot_df <- emtr_df %>%
  mutate(
    RR     = exp(Anseriformes_mean_farm_log_z.trend),
    RR_low = exp(asymp.LCL),
    RR_high= exp(asymp.UCL),
    label  = ifelse(period_var == "2016_18",
                    "Farm (2016–18): 1 SD",
                    "Farm (2020–24): 1 SD"),
    sig    = case_when(
      RR_low  > 1 ~ "Positive",
      RR_high < 1 ~ "Negative",
      TRUE        ~ "NS"
    )
  )

ggplot(plot_df,
       aes(y = label, x = RR, xmin = RR_low, xmax = RR_high, color = sig)) +
  geom_vline(xintercept = 1, linetype = "dashed", linewidth = .4) +
  geom_errorbarh(height = 0, linewidth = .8, alpha = .7) +
  geom_point(size = 4) +
  scale_x_continuous(
    trans  = "log10",
    breaks = c(0.5, 0.75, 1, 1.5, 2, 3),
    labels = scales::label_number(accuracy = 0.01)
  ) +
  scale_color_manual(values = c(Positive = "#DC143C",
                                Negative = "#0000CD",
                                NS        = "#696969")) +
  labs(x = "Rate ratio (exp β), log10 scale",
       y = NULL,
       color = "95% CI vs 1",
       title = "Farm simple slopes by period (from emtrends)") +
  theme_minimal(base_size = 13) +
  theme(panel.grid.major.y = element_blank())



##########################################################
############## Final / interaction
#############################################################


## ---- 1) 
coef_mat <- summary(fit_log_farm_interact)$coefficients

base_coefs_df <- as_tibble(coef_mat, rownames = "term") %>%
  filter(term != "(Intercept)") %>%
  filter(!grepl("Anseriformes_mean_farm_log_z:period_var", term)) %>%
  filter(term != "Anseriformes_mean_farm_log_z") %>%
  transmute(
    term,
    estimate = Estimate,
    se       = `Std. Error`,
    lower95  = estimate - 1.96 * se,
    upper95  = estimate + 1.96 * se,
    RR       = exp(estimate),
    RR_low   = exp(lower95),
    RR_high  = exp(upper95),
    sig      = case_when(
      lower95 > 0 ~ "Positive",
      upper95 < 0 ~ "Negative",
      TRUE        ~ "NS"
    ),
    label = case_when(
      term == "forest_loss_mean_log_z" ~ "Forest loss (z)",
      term == "mean_pred_SR_log_z"     ~ "Predator (z)",
      term == "hazard_mean_log_z"      ~ "Hazard (z)",
      term == "dst_sample_log_z"       ~ "Sample (z)",
      grepl("^period_var", term)       ~ "Period 2020–24 vs 2016–18 (at farm=0)",
      TRUE ~ term
    )
  )


## ---- 2)
emtr <- emtrends(
  fit_log_farm_interact,
  ~ period_var,
  var = "Anseriformes_mean_farm_log_z"
)

# CI asymp.LCL/asymp.UCL
emtr_df <- as.data.frame(emtr) %>%
  mutate(
    RR     = exp(Anseriformes_mean_farm_log_z.trend),
    RR_low = exp(asymp.LCL),
    RR_high= exp(asymp.UCL),
    label  = ifelse(period_var == "2016_18", "Farm (2016–18): 1 SD",
                    "Farm (2020–24): 1 SD"),
    sig    = case_when(
      RR_low  > 1 ~ "Positive",
      RR_high < 1 ~ "Negative",
      TRUE        ~ "NS"
    )
  ) %>%
  transmute(
    label,
    estimate = Anseriformes_mean_farm_log_z.trend,   # log
    lower95  = log(RR_low),                      
    upper95  = log(RR_high),
    RR, RR_low, RR_high, sig
  )

## ---- 3) 
plot_df_rr <- bind_rows(
  base_coefs_df %>% dplyr::select(label, estimate, lower95, upper95, RR, RR_low, RR_high, sig),
  emtr_df       %>% dplyr::select(label, estimate, lower95, upper95, RR, RR_low, RR_high, sig)
)

## ---- 4) order
order_labels <- c(
  "Farm (2020–24): 1 SD",
  "Farm (2016–18): 1 SD",
  "Period 2020–24 vs 2016–18 (at farm=0)",
  "Forest loss (z)",
  "Predator (z)",
  "Hazard (z)",
  "Sample (z)"
)

plot_df_rr <- plot_df_rr %>%
  mutate(label = factor(label, levels = rev(order_labels))) %>%
  filter(label != "Sample (z)") %>% 
  identity()

## ---- 5) 
ggplot(plot_df_rr,
       aes(y = label, x = RR, xmin = RR_low, xmax = RR_high, color = sig)) +
  geom_vline(xintercept = 1, linetype = "dashed", linewidth = .4) +
  geom_errorbarh(height = 0, linewidth = .8, alpha = 0.7) +
  geom_point(size = 4) +
  scale_x_continuous(
    trans  = "log10",
    breaks = c(0.5, 0.75, 1, 1.5, 2, 3),
    labels = scales::label_number(accuracy = 0.01)
  ) +
  scale_color_manual(values = c(Positive = "#DC143C",
                                Negative = "#0000CD",
                                NS        = "#696969")) +
  labs(x = "Rate ratio (exp β), log10 scale",
       y = NULL,
       color = "95% CI vs 1",
       title = "Fixed effects (RR) + Farm simple slopes by period (from emtrends)") +
  theme_minimal(base_size = 13) +
  theme(panel.grid.major.y = element_blank())



######################################################
###################### random effect
######################################################


# ---- 1) 
extract_re_with_ci <- function(fit, group_name, parm = "(Intercept)") {
  re_all <- ranef(fit, condVar = TRUE)
  stopifnot(group_name %in% names(re_all))
  
  re_df <- re_all[[group_name]]                      
  pv    <- attr(re_all[[group_name]], "postVar")     
  # intercept
  se <- sqrt(sapply(seq_len(dim(pv)[3]), function(i) pv[1, 1, i]))
  
  tibble(
    group    = group_name,
    level    = rownames(re_df),
    mean_log = re_df[[parm]],
    se       = se
  ) %>%
    mutate(
      low      = mean_log - 1.96 * se,
      high     = mean_log + 1.96 * se,
      RR       = exp(mean_log),
      RR_low   = exp(low),
      RR_high  = exp(high)
    )
}

# ---- 2) 
re_dest <- extract_re_with_ci(fit_log_farm_interact, "destination")

re_df <- re_dest %>%
  mutate(
    sig = dplyr::case_when(
      low  > 0 ~ "Positive",
      high < 0 ~ "Negative",
      TRUE     ~ "NS"
    ),
    group = "Destination"
  ) %>%
  mutate(level = factor(level, levels = sort(unique(level))))


# ---- 3) 
ggplot(re_df,
       aes(x = level, y = RR, ymin = RR_low, ymax = RR_high, color = sig)) +
  geom_hline(yintercept = 1, linetype = "dashed", linewidth = .4) +
  geom_errorbar(width = 0, linewidth = 0.8, alpha = 0.7) +
  geom_point(size = 4) +
  scale_y_continuous(
    trans  = "log10",
    breaks = c(0.5, 0.75, 1, 1.5, 2, 3),
    labels = scales::label_number(accuracy = 0.01)
  ) +
  scale_color_manual(values = c(Positive = "#DC143C", 
                                Negative = "#0000CD", 
                                NS = "#696969")) +
  labs(x = "Destination region",
       y = "Rate ratio (exp random effect), log10 scale",
       color = "95% CI vs 1",
       title = "Random effects (RR) by destination region") +
  theme_minimal(base_size = 13) +
  theme(panel.grid.major.x = element_blank(),
        axis.text.x = element_text(angle = 45, hjust = 1))









