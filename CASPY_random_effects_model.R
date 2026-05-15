## META ANALYSIS OF SOIL PROPERTIES UNDER CONSERVATION AGRICULTURE (CA) PRACTICES
# This code analyses CA soil properties and yield (CASPY) under climatic and soil contexts

# Mosisa Tujuba Wakjira
# October 2025

# PACKAGES 
install.packages("metafor")
install.packages("readr") # read csv files
install.packages("dplyr") # data manipulation
install.packages("ggplot2") # visualization
install.packages("readxl")
install.packages("tidyverse")
install.packages("lsmeans")
install.packages("MuMin") # read csv files
install.packages("lme4") # data manipulation
install.packages("nlme") # visualization
install.packages("openxlsx")


## PACKAGES LOADED
library(lsmeans)
library(MuMIn)
library(lme4)
library(nlme)
library(metafor)
library(readr)
library(dplyr)
library(ggplot2)
library(readxl)
library(tidyverse)
library(openxlsx)
library(boot)

## WORKING DIRECTORY
setwd("D:/AgHyCA/FSI/WP 1")
par(mfrow = c(3, 3), mar = c(4, 4, 2, 1))
## DATAFRAME
df <- read_excel("Soil properties and yield data.xlsx", sheet = "all",.name_repair = "universal")
colnames(df) <- gsub("\\.","_",colnames(df))

## THE ANALYSIS WAS PERFORMED ON NINE VARIABLES OF INTEREST (voi):
# bulk density (bd), soil organic matter (som), near-saturated hydraulic conductivity (Kh)
# saturated hydraulic conductivity (Ks), plant-available water capacity (awc), 
# unavailable water capacity at wilting point (uawc), air-filled porosity (afp), 
# penetration resistance (pen), and crop yield (yld)

# Output file names of each voi
voi_name_output <- c("Output_bd.xlsx","Output_som.xlsx","Output_Kh.xlsx","Output_Ks.xlsx","Output_awc.xlsx","Output_uawc.xlsx","Output_afp.xlsx","Output_pen.xlsx","Output_yld.xlsx") # voi name
voi_col <- array(c(13,17,31,34,27,23,25,36,38,39)) # voi column ID in the df

# Analysis loop over each voi
for (voi in 1:9) {
  df_voi <- df[, c(3:12, voi_col[voi], voi_col[voi] + 1)] # Subset df for each voi
  colnames(df_voi)[11] <- "Control"  # rename the voi control and treatment columns
  colnames(df_voi)[12] <- "Treatment"
  
  # remove studies for which the voi is not available from df_voi
  df_voi <- df_voi[!is.na(df_voi[[12]]), ] 
  
  # Log-transformed treatment to control ratio (lnRR)
  if (voi == 10) {
    df_voi <- df[, c(3:12, voi_col[voi], voi_col[voi] + 2)] # Subset df for each voi
    colnames(df_voi)[11] <- "Control"  # rename the voi control and treatment columns
    colnames(df_voi)[12] <- "Treatment"
    df_voi <- df_voi[!is.na(df_voi[[12]]), ]
    df_voi$lnRR <- df_voi$Inf_Type
  } else {
    df_voi$lnRR <- log(df_voi$Treatment / df_voi$Control)
  }
  
  # Within-study variance (var_lnRR) was estimated for each CA practice based on the number 
  # of replication following Pittelkow et al., 2015, for each practice
  # Standard error (se) was then estimated from the estimated variance 
  df_voi$var_lnRR <- (2/df_voi$No_of_replications)
  df_voi$se <- sqrt(df_voi$var_lnRR)/sqrt(df_voi$No_of_replications)
  
  mu <- mean(df_voi$lnRR, na.rm = TRUE)
  sigma <- sd(df_voi$lnRR, na.rm = TRUE)
  outliers <- abs(df_voi$lnRR - mu) > 5*sigma;
  
  # CA practices other than the five (NT, RT, NT+RR, RT+RR and CT+RR) were removed
  nca <- df_voi$Treatment_code > 5 
  df_voi_outlierRemoved <- df_voi[!nca, ] 
  df_voi <- df_voi_outlierRemoved
  
  df_voi <- df_voi%>%
    group_by(Site_ID, Treatment_code) %>%
    mutate(
      NObSiteCA = n(),
      var_lnRR2 = var_lnRR / NObSiteCA
    ) %>%
    ungroup()
  
  # Subset df_voi for each CA practice
  ca_list <- c("NT","RT","NT+RR","RT+RR","CT+RR")
  
  # Factors
  
  factor <- c("Agroclimate","Soil","Duration")
  factor_col <- c(3,4,7)
  
  # Subset based on factors
  factor_class <- matrix(
    c("Dry","sDry","Humid",
      "Sand","Loam","Clay",
      "1y3","4y9",">10y"),
    nrow = 3, ncol = 3,
    byrow = TRUE
  )
  
  # Overall effects (without subsetting) per CA
  casp_factors <- createWorkbook() # store outputs
  casp_results <- data.frame(
    model_name = character(),
    ES_random  = numeric(),
    LME_EF = numeric(),
    ci_lb      = numeric(),
    ci_ub      = numeric(),
    p_value_REML    = numeric(),
    p_value_clim    = numeric(),
    p_value_soil    = numeric(),
    p_value_dur    = numeric(),
    I2         = numeric(),
    k         = numeric(),
    ns        = numeric(),
    CAP_effect = numeric(),
    p_value_CAP = numeric(),
    stringsAsFactors = FALSE
  )
  addWorksheet(casp_factors, "Factors")
  
  #ES was determined using random effect meta-analysis (rma.mv from metafor)
  # Site location ID was used as a random variable.
  rma_cap <- rma.mv(
    yi = lnRR,
    V = var_lnRR,
    mods = ~ Treatment_code,
    random = ~ 1 | Site_ID,
    method = "ML",
    data = df_voi
  )
  
  
  for (ca in 1:5) {
    df_voi_ca <- df_voi[df_voi$Treatment_code == ca, ]
    df_voi_ca <- df_voi_ca[!is.na(df_voi_ca$Control), ]
    
    # remove outliers: response ratio over 5*std were removed following (Pittelkow et al., 2015)
    mu <- mean(df_voi_ca$lnRR, na.rm = TRUE)
    sigma <- sd(df_voi_ca$lnRR, na.rm = TRUE)
    outliers <- abs(df_voi_ca$lnRR - mu) > 5*sigma;
    
    # Remove the CA practices other than the five (NT, RT, NT+RR, RT+RR and CT+RR)
    nca <- df_voi_ca$Treatment_code > 5 
    df_voi_outlierRemoved <- df_voi_ca[!nca, ] 
    df_voi_ca <- df_voi_outlierRemoved
    
    # Skip if data is insufficient and may cause the code to fail
    if (nrow(df_voi_ca) < 5 && length(unique(df_voi_ca$Site_ID)) < 2) {
      next
    }
    
    # When multiple observations were drawn from the same site per response 
    # variable under each practice, variance estimates were divided by the 
    # number of observations for that response
    df_voi_ca <- df_voi_ca %>%
      group_by(Site_ID) %>%
      mutate(
        NObSite = n(),
        var_lnRR2 = var_lnRR / NObSite
      ) %>%
      ungroup()
    
    #Overall effect size under each CA practice 
    rma_ES <- rma.mv(
      yi = lnRR, 
      V = var_lnRR2,
      random = ~ 1 | Site_ID,
      method = "ML",
      data = df_voi_ca
    )
    
    ## SIGNIFICANCE OF CLIMATIC, SOIL AND DURATION FACTORS
    # Random effect meta regression (using rma.mv) was used to test the significance of 
    # the influences of these factors on the variables of interest under each CA practice
    df_voi_ca$AI <- as.numeric(df_voi_ca$AI)
    df_voi_ca$Soil_texture_ID <- as.numeric(df_voi_ca$Soil_texture_ID)
    df_voi_ca$Duration_of_CA <- as.numeric(df_voi_ca$Duration_of_CA)
    rma_mod <- rma.mv(
      yi = lnRR,
      V = var_lnRR2,
      mods = ~ AI + Soil_texture_ID + Duration_of_CA,
      random = ~ 1 | Site_ID,
      method = "ML",
      data = df_voi_ca
    )
    
    # Store the outputs
    casp_results <- rbind(casp_results, data.frame(
      model_name = ca_list[ca],
      ES_random  = rma_ES$beta[1],
      ci_lb      = rma_ES$ci.lb[1],
      ci_ub      = rma_ES$ci.ub[1],
      p_value_REML    = rma_ES$pval[1],
      p_value_clim    = rma_mod$pval[2],
      p_value_soil    = rma_mod$pval[3],
      p_value_dur    = rma_mod$pval[4],
      k         = rma_ES$k,
      ns        = length(unique(df_voi_ca$Study_ID)),
      CAP_effect = rma_cap$beta[2],
      p_value_CAP = rma_cap$pval[2]
    ))
    writeData(casp_factors, "Factors", casp_results)
    
   
    # Subset analysis by each factor (climate, soil type and practice duration)
    ###########################################################################
    for (factor in 1:3) {
      
      for (fclass in 2:4) {
        df_voi_ca_fclass <- df_voi_ca[df_voi_ca[ ,factor_col[factor]] == fclass-1, ]
        if (nrow(df_voi_ca_fclass) < 5 && length(unique(df_voi_ca_fclass$Site_ID)) < 2) {
          next
        }
        df_voi_ca_fclass <- df_voi_ca_fclass %>%
          group_by(Site_ID) %>%
          mutate(
            NObSite = n(),
            var_lnRR2 = var_lnRR / NObSite
          ) %>%
          ungroup()
        
        rma_ES <- rma.mv(
          yi = lnRR,
          V = var_lnRR2,
          random = ~ 1 | Site_ID,
          method = "ML",
          data = df_voi_ca_fclass
        )
        
        # Store the outputs
        casp_results <- rbind(casp_results, data.frame(
          model_name = factor_class[factor,fclass-1],
          ES_random  = rma_ES$beta[1],
          ci_lb      = rma_ES$ci.lb[1],
          ci_ub      = rma_ES$ci.ub[1],
          p_value_REML    = rma_ES$pval[1],
          p_value_clim    = rma_mod$pval[2],
          p_value_soil    = rma_mod$pval[3],
          p_value_dur    = rma_mod$pval[4],
          k         = rma_ES$k,
          ns        = length(unique(df_voi_ca_fclass$Study_ID)),
          CAP_effect = rma_cap$beta[1],
          p_value_CAP = rma_cap$pval[1]
        ))
      }
      writeData(casp_factors, "Factors", casp_results)
    }
  }
  saveWorkbook(casp_factors, voi_name_output[voi], overwrite = TRUE)
}
