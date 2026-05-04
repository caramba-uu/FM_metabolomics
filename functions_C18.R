#####-------- FUNCTIONS FOR DATA ANLYSIS OF GLORIA Metabolomics (C18) --------#####

#####-------- METADATA --------#####
metadata_table <- function(metadata_df, sd_or_range) {
  correlating_factors <-
    c(
      "Age",
      "BMI",
      "Pain duration",
      "FM duration",
      "VAS avg",
      "VAS max",
      "FIQ",
      "HAD A",
      "HAD D",
      "SF-36 PCS",
      "SF-36 MCS",
      "MFI GF",
      "PSQI",
      "PPT avg",
      "CPM",
      "IgG+SGC%")
  
  met_res_table <-
    data.frame(matrix(
      data = NA,
      nrow = 13,
      ncol = 10
    ))
  colnames(met_res_table) <-
    c(
      "",
      "HC",
      "FM",
      "FM mild",
      "FM severe",
      "Low IgG+SGC%",
      "High IgG+SGC%",
      "FM vs. HC",
      "HC, FM mild, FM severe",
      "High vs. low IgG+SGC%"
    )
  met_res_table[1, ] <-
    c(
      "Samples",
      sum(metadata_df$VASavg_max_FIQ_2clusters == "HC"),
      sum(metadata_df$FM1_HC0 == "1"),
      sum(metadata_df$VASavg_max_FIQ_2clusters == "mild"),
      sum(metadata_df$VASavg_max_FIQ_2clusters == "severe"),
      length((
        metadata_df %>% dplyr::filter(FM1_HC0 == "1" &
                                        `IgG+SGC%` < 50)
      )$VASavg_max_FIQ_2clusters),
      length((
        metadata_df %>% dplyr::filter(FM1_HC0 == "1" &
                                        `IgG+SGC%` >= 50)
      )$VASavg_max_FIQ_2clusters),
      NA,
      NA,
      NA
    )
  if (sd_or_range == "sd") {
    for (i in 1:length(correlating_factors)) {
      tmp_data <-
        metadata_df[, c(
          "FM1_HC0",
          correlating_factors[i],
          "BMI",
          "IgG+SGC%",
          "VASavg_max_FIQ_2clusters"
        )]
      tmp_data$binding <- NA
      tmp_data[tmp_data$`IgG+SGC%` < 50, "binding"] <- "low"
      tmp_data[tmp_data$`IgG+SGC%` >= 50, "binding"] <- "high"
      tmp_data <-
        tmp_data[, c("FM1_HC0",
                     correlating_factors[i],
                     "VASavg_max_FIQ_2clusters",
                     "binding")]
      colnames(tmp_data) <-
        c("FM1_HC0",
          "factor",
          "VASavg_max_FIQ_2clusters",
          "binding")
      
      if (length(unique(tmp_data[!is.na(tmp_data$factor), ]$FM1_HC0)) == 2) {
        p_FM_HC <-
          wilcox.test(factor ~ FM1_HC0,
                      data = tmp_data)$p.value
        p_FM_sev <- kruskal.test(factor ~ VASavg_max_FIQ_2clusters,
                                 data = tmp_data)$p.value
        p_binding <- wilcox.test(factor ~ binding,
                                 data = tmp_data %>% dplyr::filter(FM1_HC0 == "1"))$p.value
        
        p_FM_HC <- format_pVal(p_FM_HC)
        p_FM_sev <- format_pVal(p_FM_sev)
        p_binding <- format_pVal(p_binding)
        
        met_res_table[i + 1, ] <-
          c(
            correlating_factors[i],
            paste0(round(mean(
              unlist(metadata_df[metadata_df$VASavg_max_FIQ_2clusters == "HC", correlating_factors[i]]), na.rm = T
            ), 1), "±", round(sd(
              unlist(metadata_df[metadata_df$VASavg_max_FIQ_2clusters == "HC", correlating_factors[i]]), na.rm = T
            ), 1)),
            paste0(round(mean(
              unlist(metadata_df[metadata_df$FM1_HC0 == "1", correlating_factors[i]]), na.rm = T
            ), 1), "±", round(sd(
              unlist(metadata_df[metadata_df$FM1_HC0 == "1", correlating_factors[i]]), na.rm = T
            ), 1)),
            paste0(round(mean(
              unlist(metadata_df[metadata_df$VASavg_max_FIQ_2clusters == "mild", correlating_factors[i]]), na.rm = T
            ), 1), "±", round(sd(
              unlist(metadata_df[metadata_df$VASavg_max_FIQ_2clusters == "mild", correlating_factors[i]]), na.rm = T
            ), 1)),
            paste0(round(mean(
              unlist(metadata_df[metadata_df$VASavg_max_FIQ_2clusters == "severe", correlating_factors[i]]), na.rm = T
            ), 1), "±", round(sd(
              unlist(metadata_df[metadata_df$VASavg_max_FIQ_2clusters == "severe", correlating_factors[i]]), na.rm = T
            ), 1)),
            paste0(round(mean(
              unlist((
                metadata_df %>% dplyr::filter(FM1_HC0 == "1" &
                                                `IgG+SGC%` < 50)
              )[, correlating_factors[i]]), na.rm = T
            ), 1), "±", round(sd(
              unlist((
                metadata_df %>% dplyr::filter(FM1_HC0 == "1" &
                                                `IgG+SGC%` < 50)
              )[, correlating_factors[i]]), na.rm = T
            ), 1)),
            paste0(round(mean(
              unlist((
                metadata_df %>% dplyr::filter(FM1_HC0 == "1" &
                                                `IgG+SGC%` >= 50)
              )[, correlating_factors[i]]), na.rm = T
            ), 1), "±", round(sd(
              unlist((
                metadata_df %>% dplyr::filter(FM1_HC0 == "1" &
                                                `IgG+SGC%` >= 50)
              )[, correlating_factors[i]]), na.rm = T
            ), 1)),
            p_FM_HC,
            p_FM_sev,
            p_binding
          )
      } else {
        p_FM_sev <- wilcox.test(factor ~ VASavg_max_FIQ_2clusters,
                                data = tmp_data %>% dplyr::filter(FM1_HC0 == "1"))$p.value
        p_FM_sev <- format_pVal(p_FM_sev)
        p_binding <- wilcox.test(factor ~ binding,
                                 data = tmp_data %>% dplyr::filter(FM1_HC0 == "1"))$p.value
        p_binding <- format_pVal(p_binding)
        
        met_res_table[i + 1, ] <-
          c(
            correlating_factors[i],
            NA,
            paste0(round(mean(
              unlist(metadata_df[metadata_df$FM1_HC0 == "1", correlating_factors[i]]), na.rm = T
            ), 1), "±", round(sd(
              unlist(metadata_df[metadata_df$FM1_HC0 == "1", correlating_factors[i]]), na.rm = T
            ), 1)),
            paste0(round(mean(
              unlist(metadata_df[metadata_df$VASavg_max_FIQ_2clusters == "mild", correlating_factors[i]]), na.rm = T
            ), 1), "±", round(sd(
              unlist(metadata_df[metadata_df$VASavg_max_FIQ_2clusters == "mild", correlating_factors[i]]), na.rm = T
            ), 1)),
            paste0(round(mean(
              unlist(metadata_df[metadata_df$VASavg_max_FIQ_2clusters == "severe", correlating_factors[i]]), na.rm = T
            ), 1), "±", round(sd(
              unlist(metadata_df[metadata_df$VASavg_max_FIQ_2clusters == "severe", correlating_factors[i]]), na.rm = T
            ), 1)),
            paste0(round(mean(
              unlist((
                metadata_df %>% dplyr::filter(FM1_HC0 == "1" &
                                                `IgG+SGC%` < 50)
              )[, correlating_factors[i]]), na.rm = T
            ), 1), "±", round(sd(
              unlist((
                metadata_df %>% dplyr::filter(FM1_HC0 == "1" &
                                                `IgG+SGC%` < 50)
              )[, correlating_factors[i]]), na.rm = T
            ), 1)),
            paste0(round(mean(
              unlist((
                metadata_df %>% dplyr::filter(FM1_HC0 == "1" &
                                                `IgG+SGC%` >= 50)
              )[, correlating_factors[i]]), na.rm = T
            ), 1), "±", round(sd(
              unlist((
                metadata_df %>% dplyr::filter(FM1_HC0 == "1" &
                                                `IgG+SGC%` >= 50)
              )[, correlating_factors[i]]), na.rm = T
            ), 1)),
            NA,
            p_FM_sev,
            p_binding
          )
      }
    }
  } else if (sd_or_range == "range") {
    for (i in 1:length(correlating_factors)) {
      tmp_data <-
        metadata_df[, c(
          "FM1_HC0",
          correlating_factors[i],
          "BMI",
          "IgG+SGC%",
          "VASavg_max_FIQ_2clusters"
        )]
      tmp_data$binding <- NA
      tmp_data[tmp_data$`IgG+SGC%` < 50, "binding"] <- "low"
      tmp_data[tmp_data$`IgG+SGC%` >= 50, "binding"] <- "high"
      tmp_data <-
        tmp_data[, c("FM1_HC0",
                     correlating_factors[i],
                     "VASavg_max_FIQ_2clusters",
                     "binding")]
      colnames(tmp_data) <-
        c("FM1_HC0",
          "factor",
          "VASavg_max_FIQ_2clusters",
          "binding")
      
      if (length(unique(tmp_data[!is.na(tmp_data$factor), ]$FM1_HC0)) == 2) {
        p_FM_HC <-
          wilcox.test(factor ~ FM1_HC0,
                      data = tmp_data)$p.value
        p_FM_sev <- kruskal.test(factor ~ VASavg_max_FIQ_2clusters,
                                 data = tmp_data)$p.value
        p_binding <- wilcox.test(factor ~ binding,
                                 data = tmp_data %>% dplyr::filter(FM1_HC0 == "1"))$p.value
        
        p_FM_HC <- format_pVal(p_FM_HC)
        p_FM_sev <- format_pVal(p_FM_sev)
        p_binding <- format_pVal(p_binding)
        
        met_res_table[i + 1, ] <-
          c(
            correlating_factors[i],
            paste0(round(mean(
              unlist(metadata_df[metadata_df$VASavg_max_FIQ_2clusters == "HC", correlating_factors[i]]), na.rm = T
            ), 1), " (", round(min(
              unlist(metadata_df[metadata_df$VASavg_max_FIQ_2clusters == "HC", correlating_factors[i]]), na.rm = T
            ), 1), " - ", round(max(
              unlist(metadata_df[metadata_df$VASavg_max_FIQ_2clusters == "HC", correlating_factors[i]]), na.rm = T
            ), 1), ")"),
            paste0(round(mean(
              unlist(metadata_df[metadata_df$FM1_HC0 == "1", correlating_factors[i]]), na.rm = T
            ), 1), " (", round(min(
              unlist(metadata_df[metadata_df$FM1_HC0 == "1", correlating_factors[i]]), na.rm = T
            ), 1), " - ", round(max(
              unlist(metadata_df[metadata_df$FM1_HC0 == "1", correlating_factors[i]]), na.rm = T
            ), 1), ")"),
            paste0(round(mean(
              unlist(metadata_df[metadata_df$VASavg_max_FIQ_2clusters == "mild", correlating_factors[i]]), na.rm = T
            ), 1), " (", round(min(
              unlist(metadata_df[metadata_df$VASavg_max_FIQ_2clusters == "mild", correlating_factors[i]]), na.rm = T
            ), 1), " - ", round(max(
              unlist(metadata_df[metadata_df$VASavg_max_FIQ_2clusters == "mild", correlating_factors[i]]), na.rm = T
            ), 1), ")"),
            paste0(round(mean(
              unlist(metadata_df[metadata_df$VASavg_max_FIQ_2clusters == "severe", correlating_factors[i]]), na.rm = T
            ), 1), " (", round(min(
              unlist(metadata_df[metadata_df$VASavg_max_FIQ_2clusters == "severe", correlating_factors[i]]), na.rm = T
            ), 1), " - ", round(max(
              unlist(metadata_df[metadata_df$VASavg_max_FIQ_2clusters == "severe", correlating_factors[i]]), na.rm = T
            ), 1), ")"),
            paste0(round(mean(
              unlist((
                metadata_df %>% dplyr::filter(FM1_HC0 == "1" &
                                                `IgG+SGC%` < 50)
              )[, correlating_factors[i]]), na.rm = T
            ), 1), " (", round(min(
              unlist((
                metadata_df %>% dplyr::filter(FM1_HC0 == "1" &
                                                `IgG+SGC%` < 50)
              )[, correlating_factors[i]]), na.rm = T
            ), 1), " - ", round(max(
              unlist((
                metadata_df %>% dplyr::filter(FM1_HC0 == "1" &
                                                `IgG+SGC%` < 50)
              )[, correlating_factors[i]]), na.rm = T
            ), 1), ")"),
            paste0(round(mean(
              unlist((
                metadata_df %>% dplyr::filter(FM1_HC0 == "1" &
                                                `IgG+SGC%` >= 50)
              )[, correlating_factors[i]]), na.rm = T
            ), 1), " (", round(min(
              unlist((
                metadata_df %>% dplyr::filter(FM1_HC0 == "1" &
                                                `IgG+SGC%` >= 50)
              )[, correlating_factors[i]]), na.rm = T
            ), 1), " - ", round(max(
              unlist((
                metadata_df %>% dplyr::filter(FM1_HC0 == "1" &
                                                `IgG+SGC%` >= 50)
              )[, correlating_factors[i]]), na.rm = T
            ), 1), ")"),
            p_FM_HC,
            p_FM_sev,
            p_binding
          )
      } else {
        p_FM_sev <- wilcox.test(factor ~ VASavg_max_FIQ_2clusters,
                                data = tmp_data %>% dplyr::filter(FM1_HC0 == "1"))$p.value
        p_FM_sev <- format_pVal(p_FM_sev)
        p_binding <- wilcox.test(factor ~ binding,
                                 data = tmp_data %>% dplyr::filter(FM1_HC0 == "1"))$p.value
        p_binding <- format_pVal(p_binding)
        
        met_res_table[i + 1, ] <-
          c(
            correlating_factors[i],
            NA,
            paste0(round(mean(
              unlist(metadata_df[metadata_df$FM1_HC0 == "1", correlating_factors[i]]), na.rm = T
            ), 1), " (", round(min(
              unlist(metadata_df[metadata_df$FM1_HC0 == "1", correlating_factors[i]]), na.rm = T
            ), 1), " - ", round(max(
              unlist(metadata_df[metadata_df$FM1_HC0 == "1", correlating_factors[i]]), na.rm = T
            ), 1), ")"),
            paste0(round(mean(
              unlist(metadata_df[metadata_df$VASavg_max_FIQ_2clusters == "mild", correlating_factors[i]]), na.rm = T
            ), 1), " (", round(min(
              unlist(metadata_df[metadata_df$VASavg_max_FIQ_2clusters == "mild", correlating_factors[i]]), na.rm = T
            ), 1), " - ", round(max(
              unlist(metadata_df[metadata_df$VASavg_max_FIQ_2clusters == "mild", correlating_factors[i]]), na.rm = T
            ), 1), ")"),
            paste0(round(mean(
              unlist(metadata_df[metadata_df$VASavg_max_FIQ_2clusters == "severe", correlating_factors[i]]), na.rm = T
            ), 1), " (", round(min(
              unlist(metadata_df[metadata_df$VASavg_max_FIQ_2clusters == "severe", correlating_factors[i]]), na.rm = T
            ), 1), " - ", round(max(
              unlist(metadata_df[metadata_df$VASavg_max_FIQ_2clusters == "severe", correlating_factors[i]]), na.rm = T
            ), 1), ")"),
            paste0(round(mean(
              unlist((
                metadata_df %>% dplyr::filter(FM1_HC0 == "1" &
                                                `IgG+SGC%` < 50)
              )[, correlating_factors[i]]), na.rm = T
            ), 1), " (", round(min(
              unlist((
                metadata_df %>% dplyr::filter(FM1_HC0 == "1" &
                                                `IgG+SGC%` < 50)
              )[, correlating_factors[i]]), na.rm = T
            ), 1), " - ", round(max(
              unlist((
                metadata_df %>% dplyr::filter(FM1_HC0 == "1" &
                                                `IgG+SGC%` < 50)
              )[, correlating_factors[i]]), na.rm = T
            ), 1), ")"),
            paste0(round(mean(
              unlist((
                metadata_df %>% dplyr::filter(FM1_HC0 == "1" &
                                                `IgG+SGC%` >= 50)
              )[, correlating_factors[i]]), na.rm = T
            ), 1), " (", round(min(
              unlist((
                metadata_df %>% dplyr::filter(FM1_HC0 == "1" &
                                                `IgG+SGC%` >= 50)
              )[, correlating_factors[i]]), na.rm = T
            ), 1), " - ", round(max(
              unlist((
                metadata_df %>% dplyr::filter(FM1_HC0 == "1" &
                                                `IgG+SGC%` >= 50)
              )[, correlating_factors[i]]), na.rm = T
            ), 1), ")"),
            NA,
            p_FM_sev,
            p_binding
          )
      }
    }
  } else {
    stop("Choose sd or range")
  }
  
  return(met_res_table)
}

#####-------- NORMALIZATION --------#####
median_norm <- function(dt, range){
  adj_df <- dt
  for (i in range){
    feature_name <- colnames(dt)[i]
    temp = dt[, c(feature_name, "Batch")]
    names(temp)[1] <- "feature"
    temp <- temp %>% group_by(Batch) %>%
      dplyr::mutate("feature_adj" = feature - median(feature, na.rm=T)) %>%
      ungroup()
    adj_df[, i] <- unlist(temp$feature_adj)
  }
  return(adj_df)
}

#####-------- LINEAR REGRESSION --------#####

model_FM_HC <- function (dt, range) {
  FM_res <-
    data.frame(matrix(NA,
                      ncol = 8,
                      nrow = 0))
  names(FM_res) <-
    c(
      'FeatureIndex',
      'FC_FM_HC',
      'pVal_FM_HC',
      'Est_Age_FM_HC',
      'pVal_Age_FM_HC',
      'Est_BMI_FM_HC',
      'pVal_BMI_FM_HC',
      "conf_FM_HC"
    )
  
  for (i in range) {
    feature_name <- colnames(dt)[i]
    temp = dt[, c(feature_name,
                  "Age",
                  "BMI",
                  "FM1_HC0")]
    names(temp)[1] <- "feature"
    temp = temp[!is.na(temp$feature), ]
    mdl = lm(feature ~ Age + BMI + factor(FM1_HC0, levels = c("0", "1")), data = temp)
    
    FM_res <-
      rbind(
        FM_res,
        data.frame(
          "FeatureIndex" = feature_name,
          "FC_FM_HC" =  summary(mdl)[["coefficients"]]['factor(FM1_HC0, levels = c("0", "1"))1', "Estimate"],
          "pVal_FM_HC" =  summary(mdl)[["coefficients"]]['factor(FM1_HC0, levels = c("0", "1"))1', "Pr(>|t|)"],
          "Est_Age_FM_HC" = summary(mdl)[["coefficients"]]["Age", "Estimate"],
          "pVal_Age_FM_HC" = summary(mdl)[["coefficients"]]["Age", "Pr(>|t|)"],
          "Est_BMI_FM_HC" = summary(mdl)[["coefficients"]]["BMI", "Estimate"],
          "pVal_BMI_FM_HC" = summary(mdl)[["coefficients"]]["BMI", "Pr(>|t|)"],
          "conf_FM_HC" = paste0("[", confint(mdl, 'factor(FM1_HC0, levels = c("0", "1"))1')[1], " - ", confint(mdl, 'factor(FM1_HC0, levels = c("0", "1"))1')[2], "]")
        )
      )
  }
  return(FM_res)
}

model_FM_severity <-
  function (dt, range) {
    pair_res <-
      data.frame(matrix(NA,
                        ncol = 14,
                        nrow = 0))
    names(pair_res) <-
      c(
        'FeatureIndex',
        'FC_FMs_HC',
        'FC_FMs_FMm',
        'FC_FMm_HC',
        'pVal_FMs_HC',
        'pVal_FMs_FMm',
        'pVal_FMm_HC',
        'pVal_anova',
        'Est_Age',
        'pVal_Age',
        'pVal_Age_anova',
        'Est_BMI',
        'pVal_BMI',
        'pVal_BMI_anova'
      )
    
    for (i in range) {
      feature_name <- colnames(dt)[i]
      temp = dt[, c(feature_name,
                    "Age",
                    "BMI",
                    "VASavg_max_FIQ_2clusters")]
      names(temp)[1] <- "feature"
      temp = temp[!is.na(temp$feature),]
      mdl = lm(feature ~ Age + BMI + VASavg_max_FIQ_2clusters, data = temp)
      anova_df <- Anova(mdl, type = c("II"), test.statistic = "F")
      
      pair_contr <-
        as.data.frame(contrast(emmeans(mdl, specs = "VASavg_max_FIQ_2clusters"), method = "pairwise", adjust = "none"))
      pair_res <-
        rbind(
          pair_res,
          data.frame(
            "FeatureIndex" = feature_name,
            "FC_FMs_HC" =  pair_contr[pair_contr$contrast == "severe - HC", "estimate"],
            "FC_FMs_FMm" = pair_contr[pair_contr$contrast == "severe - mild", "estimate"],
            "FC_FMm_HC" = pair_contr[pair_contr$contrast == "mild - HC", "estimate"],
            "pVal_FMs_HC" =  pair_contr[pair_contr$contrast == "severe - HC", "p.value"],
            "pVal_FMs_FMm" = pair_contr[pair_contr$contrast == "severe - mild", "p.value"],
            "pVal_FMm_HC" = pair_contr[pair_contr$contrast == "mild - HC", "p.value"],
            "pVal_anova" = anova_df["VASavg_max_FIQ_2clusters", "Pr(>F)"],
            "Est_Age" = summary(mdl)[["coefficients"]]["Age", "Estimate"],
            "pVal_Age" = summary(mdl)[["coefficients"]]["Age", "Pr(>|t|)"],
            'pVal_Age_anova' = anova_df["Age", "Pr(>F)"],
            "Est_BMI" = summary(mdl)[["coefficients"]]["BMI", "Estimate"],
            "pVal_BMI" = summary(mdl)[["coefficients"]]["BMI", "Pr(>|t|)"],
            "pVal_BMI_anova" = anova_df["BMI", "Pr(>F)"]
          )
        )
    }
    return(pair_res)
  }

model_SGC <- function(dt, range) {
  regression_SGC <-
    data.frame(matrix(NA,
                      ncol = 8,
                      nrow = 0))
  names(regression_SGC) <-
    c(
      'FeatureIndex',
      'FC_SGC',
      'pVal_SGC',
      'Est_Age_SGC',
      'pVal_Age_SGC',
      'Est_BMI_SGC',
      'pVal_BMI_SGC',
      'conf_SGC'
    )
  
  for (i in range) {
    feature_name <- colnames(dt)[i]
    temp = dt[, c(feature_name,
                  "Age",
                  "BMI",
                  "binding",
                  "FM1_HC0")]
    names(temp)[1] <- "comp"
    temp = temp[!is.na(temp$comp),]
    mdl = lm(comp ~ Age + BMI + binding, data = temp)
    
    regression_SGC <-
      rbind(
        regression_SGC,
        data.frame(
          "FeatureIndex" = feature_name,
          "FC_SGC" =  summary(mdl)[["coefficients"]]["bindingHigh IgG+SGC%", "Estimate"],
          "pVal_SGC" = summary(mdl)[["coefficients"]]["bindingHigh IgG+SGC%", "Pr(>|t|)"],
          "Est_Age_SGC" = summary(mdl)[["coefficients"]]["Age", "Estimate"],
          "pVal_Age_SGC" = summary(mdl)[["coefficients"]]["Age", "Pr(>|t|)"],
          "Est_BMI_SGC" = summary(mdl)[["coefficients"]]["BMI", "Estimate"],
          "pVal_BMI_SGC" = summary(mdl)[["coefficients"]]["BMI", "Pr(>|t|)"],
          "conf_SGC" = paste0("[", confint(mdl, "bindingHigh IgG+SGC%")[1], " - ", confint(mdl, "bindingHigh IgG+SGC%")[2], "]")
        )
      )
  }
  return(regression_SGC)
}

#####-------- ADJUSTMENT --------#####


#' Adjust concentrations for age and BMI
#' `adj_age_bmi` adjust for BMI and age with linear model
#'
#' @param `df` Data frame with samples as rows and features as columns with normally distibuted values(log2)
#' @param `range` Range of number of columns containing features
#'
#' @author Jenny Jakobsson
#' @return Data frame adjusted for BMI and age based only on FM
adj_age_bmi <- function(df, range) {
  adjusted <- df
  for (i in range) {
    temp <- df[, c(names(df)[i], "Age", "BMI", "Filename", "FM1_HC0")]
    names(temp)[1] <- "lipid"
    # The BMI effect is calculated based on both groups
    temp_FM_notna <- temp[!is.na(temp$lipid),]
    
    lin_mdl <- summary(lm(lipid ~ Age + BMI + FM1_HC0, data = temp_FM_notna))$coefficients
    age_est <- lin_mdl["Age", "Estimate"]
    age_pval <- lin_mdl["Age", "Pr(>|t|)"]
    bmi_est <- lin_mdl["BMI", "Estimate"]
    bmi_pval <- lin_mdl["BMI", "Pr(>|t|)"]
    # Remove the age and BMI effect
    adjusted[, i] <- adjusted[, i] - age_est * adjusted$Age - bmi_est * adjusted$BMI
  }
  return(adjusted)
}

#####-------- FORMATTING --------#####
format_pVal <- function(pVal) {
  return(signif(pVal, digits = 4))
}
#####-------- PLSDA --------#####

fit_plsda <- function(x, y, ...) {
  f <- try(opls(x, y, fig.pdfC="none", info.txtC="none", permI=0), silent=TRUE) #, predI=min(10,ncol(x)), permI=0)
  ##At least two latent variables
  if (inherits(f, "try-error")) {
    if (ncol(x)>1) {
      f <- opls(x, y, fig.pdfC="none", info.txtC="none", permI=0, predI=2)
    } else if (ncol(x)==1) {
      f <- opls(x, y, fig.pdfC="none", info.txtC="none", permI=0, predI=1)
    }
  } else if (ncol(x)>1 & ncol(f@loadingMN)<2) {
    f <- opls(x, y, fig.pdfC="none", info.txtC="none", permI=0, predI=2)
  }
  return(f)
}

predict_plsda <- function(object, x, ...) {
  xteMN <- scale(as.matrix(x), object@xMeanVn, object@xSdVn)
  xscoresMN <-  xteMN %*% object@weightStarMN
  yTesScaMN <- xteMN %*% object@coefficientMN
  yTesMN <- scale(scale(yTesScaMN, FALSE, 1 / object@ySdVn),
                  -object@yMeanVn,
                  FALSE)
  yTestMCN <- object@suppLs$.char2numF(yTesMN, c2nL = FALSE)
  if (length(levels(object@suppLs$y)) == 2) {
    return(data.frame(
      prediction = factor(yTestMCN[, 1]),
      probability = as.numeric(yTesMN[, 1]),
      scores = xscoresMN
    ))
  } else {
    return(data.frame(
      prediction = factor(yTestMCN),
      probability = as.numeric(yTesMN),
      scores = xscoresMN,
      row.names = rownames(xscoresMN)
    ))
  }
}

vip_plsda <- function(object) {
  object@vipVn
}

hoPLSDA <- function(X, Y, holdouts=index_crossval(Y, 5, 10)) {
  ho(X, Y, holdouts, fitfn=fit_plsda, predictfn=predict_plsda, vipfn=vip_plsda)
}

plotscores <- function (fit) {
  pred <- fit$pred %>% left_join(fit$pred %>% filter(h==0) %>% dplyr::select(id, p1, p2), by="id", suffix=c("", "_0"))
  ## Check the direction of p1 and p2
  pred <- pred %>% group_by(h) %>% mutate(r1=cor(p1, p1_0), r2=cor(p2, p2_0), p1=ifelse(r1>0, p1, -p1), p2=ifelse(r2>0, p2, -p2))
  
  pl <- pred %>% filter(h==0|holdout) %>% ggplot(aes(p1, p2, shape=Y, color=Y)) + xlab(sprintf("t1 (%.2f%%)", 100*fit$fit0@modelDF['p1','R2X'])) + ylab(sprintf("t2 (%.2f%%)", 100*fit$fit0@modelDF['p2','R2X']))
  pl + geom_point(size=1,aes(alpha = h == 0)) + geom_line(
    data = pl$data %>% group_by(id, h == 0) %>% dplyr::summarize(
      p1 = mean(p1),
      p2 = mean(p2),
      Y = unique(Y)
    ),
    aes(group = id),
    show.legend = FALSE
  ) + theme_bw() + scale_alpha_discrete(guide = "none") + theme(
    axis.text = element_text(size = 12),
    axis.title = element_text(size = 16),
    legend.text = element_text(size = 12),
    legend.title = element_text(size = 16)
  )
}


plotloadings <- function(fit, vipname=1.8, vipframe=2) {
  vip2 <- names(which(sort(fit$fit0@vipVn, decreasing=TRUE)>=vipframe))
  vip1 <- setdiff(names(which(sort(fit$fit0@vipVn, decreasing=TRUE)>=vipname)), vip2)
  pll <- fit$fit0@loadingMN %>% as.data.frame() %>% rownames_to_column("varid") %>% mutate(id=varid) %>% 
    ggplot(aes(x=p1, y=p2, label=varid)) + geom_point() + geom_vline(xintercept=0) + geom_hline(yintercept=0) + 
    theme_bw() + xlab(sprintf("p1 (%.2f%%)", 100*fit$fit0@modelDF['p1','R2X'])) + 
    ylab(sprintf("p2 (%.2f%%)", 100*fit$fit0@modelDF['p2','R2X']))
  pll + geom_text_repel(data=pll$data %>% filter(id %in% vip1)) + 
    geom_label_repel(data=pll$data %>% filter(id %in% vip2))
}


plotvip <- function(fit, cutoff = 1.8) {
  # The VIP values for model trained on all samples are shown as red points and the variations in VIP from the cross-validation models are shown in boxplots.
  o <-
    fit$vip %>% arrange(-vip) %>% dplyr::filter(h == 0) %>% pull(var)
  plvip <-
    fit$vip %>% group_by(var) %>% mutate(vip0 = vip[h == 0]) %>% filter(h != 0, vip0 > cutoff) %>% dplyr::mutate(id = gsub("^v[0-9]*", "", var))
  plvip %>% ggplot(aes(x = factor(var, levels = o), y = vip)) + geom_boxplot() + geom_point(
    data = plvip %>% dplyr::select(var, vip0) %>% distinct(),
    color = "red",
    aes(y = vip0)
  ) + theme_bw() + theme(axis.text.x = element_text(
    angle = 90,
    vjust = 0.5,
    hjust = 1,
    size = rel(1.8)
  )) + xlab("") + ylab("VIP")
}

fitperf <- function(f, level) {
  pf <- f$pred %>% filter(holdout) %>% group_by(h) %>% dplyr::summarize(ER=mean(pred != Y), acc=mean(pred==Y), auc={a<-try(as.numeric(auc(roc(Y~lpred,direction="<", levels = level))), silent=TRUE); if (inherits(a, "try-error")) NA else a}) 
}

#####-------- CORRELATION --------#####

correlation <-
  function(correlating_factors,
           num_feat,
           data,
           correlation_method= "spearman") {
    corr <-
      apply(data[, 1:num_feat], 2, function(x) {
        feat_corr <- c()
        for (j in 1:length(correlating_factors)) {
          dt_temp <- na.omit(cbind(x, data[, correlating_factors[j]]))
          if (dim(dt_temp)[1] > 1) {
            # Spearman's correlation for each correlated factor to each comp
            corr_temp <-
              cor.test(dt_temp[, 1],
                       dt_temp[, 2],
                       method = correlation_method,
                       exact = F)
            feat_corr[j] <- corr_temp$estimate
          } else {
            feat_corr[j] <- NA
          }
        }
        return(feat_corr)
      })
    pVal <-
      apply(data[, 1:num_feat], 2, function(x) {
        feat_pVal <- c()
        for (j in 1:length(correlating_factors)) {
          dt_temp <- na.omit(cbind(x, data[, correlating_factors[j]]))
          if (dim(dt_temp)[1] > 1) {
            # Spearman's correlation for each correlated factor to each comp
            corr_temp <-
              cor.test(dt_temp[, 1],
                       dt_temp[, 2],
                       method = correlation_method,
                       exact = F)
            feat_pVal[j] <- corr_temp$p.value
          } else {
            feat_pVal[j] <- -1
          }
        }
        return(feat_pVal)
      })
    
    corr_t <- data.frame(t(corr))
    colnames(corr_t) = correlating_factors
    temp_pVal_t <- data.frame(t(pVal))
    colnames(temp_pVal_t) = correlating_factors
    return(list("corr" = corr_t, "pVal" = temp_pVal_t))
  }

#####-------- PLOTTING --------#####

FC_heatmap <-
  function(FC_dt,
           pVal_dt,
           clust_tree = NULL,
           Breaks,
           Color,
           fontsz = 8,
           fontsz_num = 10,
           legend_param = NULL,
           title = "",
           right_annotation = NULL) {
    if (is.null(clust_tree) & is.null(legend_param)){
      ht_mp <- 
        ComplexHeatmap::pheatmap(
          as.matrix(FC_dt),
          cluster_rows = F,
          cluster_cols = F,
          color = Color,
          breaks = Breaks,
          right_annotation = right_annotation,
          border_color = "#8E8E8E",
          number_color = "black",
          column_title = title,
          angle_col = "315",
          column_title_gp = gpar(fontface = "bold"),
          display_numbers = matrix(
            ifelse(
              as.matrix(pVal_dt) < 0.05 &
                as.matrix(pVal_dt) >= 0,
              round(as.matrix(FC_dt), 2),
              ""
            ),
            nrow(pVal_dt)
          ),
          fontsize = fontsz,
          fontsize_number = fontsz_num,
          legend = F
        )
    } else if (is.null(clust_tree) & !is.null(legend_param)){
      ht_mp <- 
        ComplexHeatmap::pheatmap(
          as.matrix(FC_dt),
          cluster_rows = F,
          cluster_cols = F,
          color = Color,
          breaks = Breaks,
          angle_col = "315",
          right_annotation = right_annotation,
          border_color = "#8E8E8E",
          number_color = "black",
          column_title = title,
          column_title_gp = gpar(fontface = "bold"),
          display_numbers = matrix(
            ifelse(
              as.matrix(pVal_dt) < 0.05 &
                as.matrix(pVal_dt) >= 0,
              round(as.matrix(FC_dt), 2),
              ""
            ),
            nrow(pVal_dt)
          ),
          fontsize = fontsz,
          fontsize_number = fontsz_num,
          heatmap_legend_param = legend_param
        )
    } else if (!is.null(clust_tree) & is.null(legend_param)){
      ht_mp <- 
        ComplexHeatmap::pheatmap(
          as.matrix(FC_dt),
          cluster_rows = clust_tree,
          cluster_cols = F,
          color = Color,
          breaks = Breaks,
          angle_col = "315",
          right_annotation = right_annotation,
          border_color = "#8E8E8E",
          number_color = "black",
          column_title = title,
          column_title_gp = gpar(fontface = "bold"),
          display_numbers = matrix(
            ifelse(
              as.matrix(pVal_dt) < 0.05 &
                as.matrix(pVal_dt) >= 0,
              round(as.matrix(FC_dt), 2),
              ""
            ),
            nrow(pVal_dt)
          ),
          fontsize = fontsz,
          fontsize_number = fontsz_num,
          legend = F
        )
    } else if(!is.null(clust_tree) & !is.null(legend_param)) {
      ht_mp <- 
        ComplexHeatmap::pheatmap(
          as.matrix(FC_dt),
          cluster_rows = clust_tree,
          cluster_cols = F,
          color = Color,
          breaks = Breaks,
          angle_col = "315",
          right_annotation = right_annotation,
          border_color = "#8E8E8E",
          number_color = "black",
          column_title = title,
          column_title_gp = gpar(fontface = "bold"),
          display_numbers = matrix(
            ifelse(
              as.matrix(pVal_dt) < 0.05 &
                as.matrix(pVal_dt) >= 0,
              round(as.matrix(FC_dt), 2),
              ""
            ),
            nrow(pVal_dt)
          ),
          fontsize = fontsz,
          fontsize_number = fontsz_num,
          heatmap_legend_param = legend_param
        )
    }
    return(ht_mp)
  }

correlation_heatmap <-
  function(corr,
           pVal,
           title_name = "Correlation heatmap",
           myColor = colorRampPalette(c("#2111B6", "#FFFFFF", "#b4000a"))(300),
           palettelength = 300,
           clustering = F,
           clust_obj = NULL,
           font_size = 8,
           legend_title = "r",
           legend = F,
           annotation = NULL) {
    max_corr <-
      max(max(corr, na.rm = T),
          -min(corr, na.rm = T))
    myBreaks <-
      c(
        seq(-max_corr, 0, length.out = ceiling(palettelength / 2) + 1),
        seq((max_corr) / palettelength,
            max_corr,
            length.out = floor(palettelength / 2)
        )
      )
    
    if (clustering & legend) {
      legend_params <- list(
        at = c(
          -round(max_corr, 1),
          -round(max_corr, 1) / 2,
          0,
          round(max_corr, 1) / 2,
          round(max_corr, 1)
        ),
        color_bar = "continuous",
        title = legend_title,
        legend_height = unit(3, "cm"),
        title_gp = gpar(fontsize = 0.8*font_size),
        labels_gp = gpar(fontsize = 0.8*font_size)
      )
      
      heatmap <- ComplexHeatmap::pheatmap(
        as.matrix(corr),
        cluster_rows = clust_obj,
        cluster_cols = F,
        right_annotation = annotation,
        angle_col = "315",
        color = myColor,
        display_numbers = matrix(
          ifelse(
            as.matrix(pVal) < 0.05 & as.matrix(pVal) >= 0,
            round(as.matrix(corr), 2),
            ""
          ),
          nrow(pVal)
        ),
        breaks = myBreaks,
        main = title_name,
        fontsize = font_size,
        border_color = "#8E8E8E",
        number_color = "black",
        fontsize_number = 0.8*font_size,
        heatmap_legend_param = legend_params
      )
    } else if (clustering & !legend) {
      heatmap <- ComplexHeatmap::pheatmap(
        as.matrix(corr),
        cluster_rows = clust_obj,
        cluster_cols = F,
        angle_col = "315",
        color = myColor,
        right_annotation = annotation,
        display_numbers = matrix(
          ifelse(
            as.matrix(pVal) < 0.05 & as.matrix(pVal) >= 0,
            round(as.matrix(corr), 2),
            ""
          ),
          nrow(pVal)
        ),
        breaks = myBreaks,
        main = title_name,
        fontsize = font_size,
        border_color = "#8E8E8E",
        number_color = "black",
        fontsize_number = 0.8*font_size,
        legend = F
      )
    } else if (!clustering & legend) {
      legend_params <- list(
        at = c(
          -round(max_corr, 1),
          -round(max_corr, 1) / 2,
          0,
          round(max_corr, 1) / 2,
          round(max_corr, 1)
        ),
        color_bar = "continuous",
        title = legend_title,
        legend_height = unit(3, "cm"),
        title_gp = gpar(fontsize = 0.8*font_size),
        labels_gp = gpar(fontsize = 0.8*font_size)
      )
      heatmap <- ComplexHeatmap::pheatmap(
        as.matrix(corr),
        cluster_rows = F,
        cluster_cols = F,
        angle_col = "315",
        right_annotation = annotation,
        color = myColor,
        display_numbers = matrix(
          ifelse(
            as.matrix(pVal) < 0.05 & as.matrix(pVal) >= 0,
            round(as.matrix(corr), 2),
            ""
          ),
          nrow(pVal)
        ),
        breaks = myBreaks,
        main = title_name,
        fontsize = font_size,
        border_color = "#8E8E8E",
        number_color = "black",
        fontsize_number = 0.8 * font_size,
        heatmap_legend_param = legend_params
      )
    } else if(!clustering & !legend) {
      heatmap <- ComplexHeatmap::pheatmap(
        as.matrix(corr),
        cluster_rows = F,
        cluster_cols = F,
        angle_col = "315",
        right_annotation = annotation,
        color = myColor,
        display_numbers = matrix(
          ifelse(
            as.matrix(pVal) < 0.05 & as.matrix(pVal) >= 0,
            round(as.matrix(corr), 2),
            ""
          ),
          nrow(pVal)
        ),
        breaks = myBreaks,
        main = title_name,
        fontsize = font_size,
        border_color = "#8E8E8E",
        number_color = "black",
        fontsize_number = 0.8 * font_size,
        legend = F
      )
    }
    return(heatmap)
  }

save_ComplexHeatmap_png <-
  function(x,
           filename,
           width = 7,
           height = 7,
           units = "in",
           res = 300) {
    stopifnot(!missing(x))
    stopifnot(!missing(filename))
    png(
      filename,
      width = width,
      height = height,
      units = units,
      res = res
    )
    draw(x)
    dev.off()
  }

save_ComplexHeatmap_tiff <-
  function(x,
           filename,
           width = 7,
           height = 7,
           units = "in",
           res = 300) {
    stopifnot(!missing(x))
    stopifnot(!missing(filename))
    tiff(
      filename,
      width = width,
      height = height,
      units = units,
      res = res
    )
    draw(x)
    dev.off()
  }

plot_SGC <- function(data_df,
                     feat,
                     title_name,
                     subtitle_name = "",
                     feat_data,
                     fig_num = NULL,
                     x_col,
                     x_lab,
                     y_lab = bquote(Log[2] ~ "concentration"),
                     pVal,
                     shape_col,
                     palette = c("#2111B6", "#b4000a")) {
  data_df <- data_df[, c(feat, x_col)]
  df_joined <- feat_data[, c("FeatureIndex", pVal)]
  
  colnames(df_joined) <- c("FeatureIndex", "pVal")
  df_joined$group1 <- "Low IgG+SGC%"
  df_joined$group2 <- "High IgG+SGC%"
  max_feat <- max(data_df[, feat], na.rm = T)
  df_joined[df_joined$group1 == "Low IgG+SGC%" &
              df_joined$group2 == "High IgG+SGC%", "y.position"] <-
    max(unlist(data_df[, feat]), na.rm = T) + 0.2*sd(unlist(data_df[, feat]), na.rm = T)
  df_joined <- df_joined %>% dplyr::filter(FeatureIndex == feat)
  
  for (i in 1:dim(df_joined)[1]) {
    p <- round(df_joined[i, "pVal"], 6)
    if (p >= 0.05) {
      df_joined[i, "p.signif"] <- "ns"
    } else if (p > 0.01) {
      df_joined[i, "p.signif"] <- "*"
    } else if (p > 0.001) {
      df_joined[i, "p.signif"] <- "**"
    } else if (p > 0.0001) {
      df_joined[i, "p.signif"] <- "***"
    } else if (p > 0.00001) {
      df_joined[i, "p.signif"] <- "****"
    } else if (p > 0.000001) {
      df_joined[i, "p.signif"] <- "*****"
    }
  }
  
  plot <-
    data_df %>% ggboxplot(
      x = x_col,
      y = feat,
      fill = x_col,
      palette = palette,
      outlier.shape = NA
    ) +
    geom_point(size = 0.5,
               aes(shape = !!shape_col),
               position = position_jitterdodge()) +
    labs(
      title = title_name,
      subtitle = subtitle_name,
      x = x_lab,
      y = y_lab,
      tag = fig_num
    ) + theme_bw() +
    theme(legend.position = "none") +
    stat_pvalue_manual(
      df_joined,
      label = "p.signif",
      label.size = 3,
      vjust = -0.1
    ) +
    scale_y_continuous(expand = expansion(mult = c(0.2, 0.15)))
  
  return(plot)
}

plot_FM_HC <- function(data_df,
                       feat,
                       title_name,
                       subtitle_name = "",
                       feat_data,
                       fig_num = NULL,
                       x_col,
                       x_lab,
                       y_lab = bquote(Log[2] ~ "concentration"),
                       pVal,
                       shape_col,
                       palette = c("#2111B6", "#b4000a")) {
  data_df <- data_df[, c(feat, x_col)]

  df_joined <- feat_data[, c("FeatureIndex", pVal)]
  colnames(df_joined) <- c("FeatureIndex", "pVal")
  df_joined$group1 <- "HC"
  df_joined$group2 <- "FM"
  max_feat <- max(data_df[, feat], na.rm = T)
  df_joined[df_joined$group1 == "HC" &
              df_joined$group2 == "FM", "y.position"] <-
    max(unlist(data_df[, feat]), na.rm = T) + 0.2 * sd(unlist(data_df[, feat]), na.rm = T)
  df_joined <- df_joined %>% dplyr::filter(FeatureIndex == feat)
  
  for (i in 1:dim(df_joined)[1]) {
    p <- round(df_joined[i, "pVal"], 6)
    if (p >= 0.05) {
      df_joined[i, "p.signif"] <- "ns"
    } else if (p > 0.01) {
      df_joined[i, "p.signif"] <- "*"
    } else if (p > 0.001) {
      df_joined[i, "p.signif"] <- "**"
    } else if (p > 0.0001) {
      df_joined[i, "p.signif"] <- "***"
    } else if (p > 0.00001) {
      df_joined[i, "p.signif"] <- "****"
    } else if (p > 0.000001) {
      df_joined[i, "p.signif"] <- "*****"
    }
  }
  
  plot <-
    data_df %>% ggboxplot(
      x = x_col,
      y = feat,
      fill = x_col,
      palette = palette,
      outlier.shape = NA
    ) +
    geom_point(size = 0.5,
               aes(shape = !!shape_col),
               position = position_jitterdodge()) +
    labs(
      title = title_name,
      subtitle = subtitle_name,
      x = x_lab,
      y = y_lab,
      tag = fig_num
    ) + theme_bw() +
    theme(legend.position = "none") +
    stat_pvalue_manual(
      df_joined,
      label = "p.signif",
      label.size = 3,
      vjust = -0.1
    ) +
    scale_y_continuous(expand = expansion(mult = c(0.2, 0.15)))
  
  return(plot)
}


plot_FM_sev <-
  function(dt,
           feat,
           title_name,
           subtitle_name,
           feat_data,
           fig_num = NULL,
           x_col,
           x_lab = "",
           palette) {
    dt <- dt[,c(feat, x_col)]
    df_s <-
      feat_data %>% dplyr::select(FeatureIndex, pVal_FMs_HC_BMI28) %>%
      dplyr::rename("pVal" = pVal_FMs_HC_BMI28)
    df_s$group1 <- "FM severe"
    df_s$group2 <- "HC"
    
    df_m <- feat_data %>%
      dplyr::select(FeatureIndex, pVal_FMm_HC_BMI28) %>%
      dplyr::rename(pVal = pVal_FMm_HC_BMI28)
    df_m$group1 <- "FM mild"
    df_m$group2 <- "HC"
    
    df_s_m <- feat_data %>%
      dplyr::select(FeatureIndex, pVal_FMs_FMm_BMI28) %>%
      dplyr::rename("pVal" = pVal_FMs_FMm_BMI28)
    df_s_m$group1 <- "FM severe"
    df_s_m$group2 <- "FM mild"
    
    df_joined <- full_join(df_s, df_m, by = c("FeatureIndex", "pVal", "group1", "group2")) %>% full_join(df_s_m, by = c("FeatureIndex", "pVal", "group1", "group2"))
    df_joined <- df_joined %>% dplyr::filter(FeatureIndex == feat)
    max_feat <- max(dt[, feat], na.rm = T)
    df_joined[df_joined$group1 == "FM mild" & df_joined$group2 == "HC", "y.position"] <- max_feat + 0.5*sd(dt[, feat], na.rm = T)
    df_joined[df_joined$group1 == "FM severe" & df_joined$group2 == "FM mild", "y.position"] <- max_feat + 1.3*sd(dt[, feat], na.rm = T)
    df_joined[df_joined$group1 == "FM severe" & df_joined$group2 == "HC", "y.position"] <- max_feat + 3*sd(dt[, feat], na.rm = T)
    
    for (i in 1:dim(df_joined)[1]) {
      p <- round(df_joined[i, "pVal"], 6)
      if (p >= 0.05) {
        df_joined[i, "p.signif"] <- "ns"
      } else if (p > 0.01) {
        df_joined[i, "p.signif"] <- "*"
      } else if (p > 0.001) {
        df_joined[i, "p.signif"] <- "**"
      } else if (p > 0.0001) {
        df_joined[i, "p.signif"] <- "***"
      } else if (p > 0.00001) {
        df_joined[i, "p.signif"] <- "****"
      } else if (p > 0.000001) {
        df_joined[i, "p.signif"] <- "*****"
      }
    }
    
    plot <- dt %>% ggboxplot(x = x_col, y=feat, fill = x_col, palette=palette, outlier.shape = NA) +
      geom_point(size=0.7, aes_string(shape = x_col), position = position_jitterdodge()) +
      labs(title = title_name,
           subtitle = subtitle_name,
           x = x_lab,
           y = bquote(Log[2] ~ "intensity"),
           tag = fig_num) +
      theme_classic() + theme(legend.position = "none",
                              axis.title = element_text(color = "black"),
                              axis.text = element_text(color = "black")) + 
      stat_pvalue_manual(df_joined, label = "p.signif", label.size=3, vjust=-0.1) +
      scale_y_continuous(expand = expansion(mult = c(0.2, 0.15)))
    
    return(plot)
  }


vulcano_plot <- function(data, title_name) {
  plotdata <- data %>% mutate(pVal = -log10(data$pVal))
  vulcan_plot_raw_pval <-
    ggplot(plotdata, aes(x = FC, y = pVal)) +
    geom_point(size = 0.5) +
    scale_color_brewer(palette = "Set1") +
    theme_classic() +
    labs(title = title_name,
         x = bquote(Log[2]~"Estimate"),
         y = bquote(-Log[10]~"p-value")) + geom_hline(yintercept = -log10(0.001),
                                                        linetype = "dashed") + geom_hline(yintercept = -log10(0.01), linetype = "dashed") +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed") + xlim(-2, 2) +
    ylim(0, 6) +
    geom_vline(xintercept = log2(1.5)) + geom_vline(xintercept = -log2(1.5)) + annotate(
      geom = "text",
      x = 2,
      y = (-log10(0.065)),
      label = "p = 0.05",
      size = 3
    ) + annotate(
      geom = "text",
      x = 2,
      y = (-log10(0.0014)),
      label = "p = 0.001",
      size = 3
    )  + annotate(
      geom = "text",
      x = 2,
      y = (-log10(0.014)),
      label = "p = 0.01",
      size = 3
    )
  return(vulcan_plot_raw_pval)
  
}

vulcano_plot_ids <- function(data, title_name, label_data, dot_color = "red") {
  res = left_join(data, label_data %>% dplyr::select(FeatureIndex, MatchName), by="FeatureIndex") %>% dplyr::rename("Lipid" = FeatureIndex)
  plotdata <- res %>% dplyr::mutate(pVal = -log10(pVal))
  plotdata$regl <-
    unlist(lapply(plotdata$FC, function(x) {
      if (x>0) {
        return("up")
      }
      if (x<=0) {
        return("down")
      }
    }))
  vulcan_plot_raw_pval <-
    ggplot() +
    geom_point(
      data = plotdata %>% dplyr::filter(!Lipid %in% label_data$FeatureIndex),
      aes(x = FC, y = pVal),
      color = "grey"
    ) + geom_point(
      data = plotdata %>% dplyr::filter(Lipid %in% label_data$FeatureIndex),
      aes(x = FC, y = pVal, color = regl)
    ) +
    theme_bw() +
    labs(
      title = title_name,
      x = bquote(Log[2]~"FC"),
      y =bquote(-Log[10]~"p-value")
    ) +
    geom_label_repel(
      data = plotdata %>% dplyr::filter(Lipid %in% label_data$FeatureIndex),
      aes(
        x = FC,
        y = pVal,
        label = MatchName
      ),
      color = "black",
      min.segment.length = 0,
      box.padding = 0.5,
      point.padding = 0,
      max.overlaps = Inf,
      size = 2.5
    ) +
    theme(legend.position = "none") + scale_colour_manual(values = c("#2111B6", "#b4000a"))
  
  return(vulcan_plot_raw_pval)
}
