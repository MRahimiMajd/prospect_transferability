library(prospect)


prospect_inversion <- function(Ref_df, sp_name , start, end, re=FALSE) {
  # ==============================================================================
  # Parameters:
  # Ref_df  : Data frame containing reflectance spectra (must include 'ID' and wavelengths as column names)
  # sp_name : Species name (for output file naming)
  # start   : Starting wavelength for PROSPECT inversion (numeric or character)
  # end     : Ending wavelength for PROSPECT inversion (numeric or character)
  # re      : Logical, whether this is a re-inversion (for output filename)
  # 
  # Returns:
  # Data frame of the selected inversion parameters + the original reflectance columns 
  # ==============================================================================
  if (!"ID" %in% names(Ref_df)) stop("An 'ID' column is needed in the data frame.")
  
  start <- as.character(start)
  end <- as.character(end)
  
  print('PROSPECT inversion using full spectral range')
  
  
  lambda_cols <- as.character(as.numeric(start):as.numeric(end))
  wavelengths <- as.numeric(lambda_cols)

  print(setdiff(lambda_cols, colnames(Ref_df))) 
  
  inversion_df <- data.frame()
  
  for (i in 1:nrow(Ref_df)) {
    print(paste("Processing sample:", i))
    
    HSR <- Ref_df[i, lambda_cols]
    ID <- Ref_df[i, 'ID']
   
    SpecData <- FitSpectralData(lambda = wavelengths, Refl = as.numeric(HSR))
    inv0 <- Invert_PROSPECT(
      SpecPROSPECT = SpecData$SpecPROSPECT,
      Refl = as.numeric(HSR),
      PROSPECT_version = 'D',
      Parms2Estimate = "ALL"
    )

    inv0 <- inv0[, c("N", "CHL", "CAR", "ANT", "EWT", "LMA"), drop = FALSE]

    inv <- cbind(ID, inv0)
    inversion_df <- rbind(inversion_df, inv)
  } 

  HSR_all <- Ref_df[, lambda_cols, drop = FALSE]
  output_df <- cbind(inversion_df, HSR_all)


  if (!dir.exists("res")) {
    dir.create("res")
  }
  
  if (re) {
  write_path <- paste("res/", sp_name, "_", start, "to", end, "_ReInversion_on_FirstSimulatedHSR.csv", sep = "")
} else {
  write_path <- paste("res/", sp_name, "_", start, "to", end, "_FirstInversion_on_MeasuredHSR.csv", sep = "")
}

  write.csv(output_df, file = write_path, row.names = FALSE)

  return(output_df)
}

prospect_simulation <- function(inv_df, sp_name, start=400, end=2500 , re=FALSE){
  # ==============================================================================
  # Parameters:
  # inv_df  : Data frame with inversion results (must include 'ID', 'N', 'CHL', 'CAR', 'ANT', 'EWT', 'LMA')
  # sp_name: Species name (for output file naming)
  # start   : Starting wavelength for PROSPECT simulation (numeric or character)
  # end     : Ending wavelength for PROSPECT simulation (numeric or character)
  # re     : Logical, whether this is a re-simulation (for output filename)
  #
  # Returns:
  # Data frame with the given parameters + simulated reflectance ({start}–{end} nm)
  # ==============================================================================
  start <- as.character(start)
  end <- as.character(end)
 
  wavelengths_full <- as.numeric(start):as.numeric(end)
  Adjusted_Spec <- FitSpectralData(lambda = wavelengths_full)

  hsr_df <- data.frame()

  for (j in 1:nrow(inv_df)) {
    print(paste("Processing sample:", j))
  
    params <- inv_df[j, c('ID', 'N', 'CHL', 'CAR', 'ANT', 'EWT', 'LMA')]
    
    LRT_VSWIR <- PROSPECT(
      SpecPROSPECT = Adjusted_Spec$SpecPROSPECT,
      N = params$N,
      CHL = params$CHL,
      CAR = params$CAR,
      ANT = params$ANT,
      EWT = params$EWT,
      LMA = params$LMA,
    )

    reflectance_values <- t(LRT_VSWIR[, 'Reflectance'])
    colnames(reflectance_values) <- as.character(LRT_VSWIR[, 'wvl']) 

    
    row <- cbind(params, reflectance_values)
    hsr_df <- rbind(hsr_df, row)}
  
  if (!dir.exists("res")) {
    dir.create("res")
  }
  
  
   if (re) {
  write_path <- paste("res/", sp_name, "_", start, "to", end, "_ReSimulation_on_ReInvertedHSR.csv", sep = "")
  } else {
    write_path <- paste("res/", sp_name, "_", start, "to", end, "_FirstSimulation_on_FirstInvertedHSR.csv", sep = "")
  }

  write.csv(hsr_df, file = write_path, row.names = FALSE)
  
  return(hsr_df)
}

run_prospect <- function(Ref_df, sp_name, start, end, re_start, re_end, reinversion=TRUE){
  # ==============================================================================
  # Ref_df      : Data frame of measured reflectance (must include 'ID' + wavelengths as colnames)
  # sp_name     : Species name (for output file naming)
  # start, end  : Wavelength range (numeric or character) for first inversion/simulation
  # re_start, re_end : Wavelength range (numeric or character) for re-inversion/resimulation
  #   Note: for simulations we by default use the full spectrum (400-2500) regardless of re_start and re_end.
  #         To have a different range, it must be specified in the function call below.
  # reinversion : Logical; whether to run re-inversion & re-simulation
  #
  # Returns:
  # A named list of 4 data frames:
  #   - inv_on_meas_df: inversion results based on measured reflectance
  #   - sim_on_inv_df : simulated reflectance based on the first inversion parameters
  #   - reinv_on_sim_df: re-inversion based on simulated reflectance (if reinversion = TRUE)
  #   - resim_on_reinv_df: re-simulation based on re-inversion output (if reinversion = TRUE)
  # ==============================================================================
  print('Inversion')
  inv_meas_df <- prospect_inversion(Ref_df, sp_name, start, end)
  
  print('Simulation')
  sim_inv_df <- prospect_simulation(inv_meas_df, sp_name)

  reinv_sim_df <- NA
  resim_reinv_df <- NA
  if (reinversion==TRUE){
    print('Re-Inversion')
    reinv_sim_df <- prospect_inversion(sim_inv_df, sp_name, re_start, re_end, re=TRUE)
    
    print('Re-Simulation')
    resim_reinv_df <- prospect_simulation(reinv_sim_df, sp_name, re=TRUE)
  }
  return(list(
    inv_on_meas_df = inv_meas_df,
    sim_on_inv_df = sim_inv_df,
    reinv_on_sim_df = reinv_sim_df,
    resim_on_reinv_df = resim_reinv_df
  ))
}

#============================================== Test
reinv <- TRUE
start_lambda <- 400
end_lambda <- 2500
restart_lambda <- 400
reend_lambda <- 2500
################## Given csv data
# setwd("...") # Replace with your actual path
# df <- read.csv("....csv", check.names = FALSE) # Replace with actual filename
# data_name = 'data_name' # for output filename
##################
################## Download ANGERS data set 
# LeafDB <- download_LeafDB(dbName = 'ANGERS')
# reflectance_data = as.data.frame(t(LeafDB$Refl))
# colnames(reflectance_data) <- LeafDB$lambda 
# data_name='ANGERS'
# df <- cbind(ID = seq_len(nrow(reflectance_data)), reflectance_data)
# df <-  head(df, 10) # take the first 20 rows for testing
# end_lambda <- 2450 # The range of ANGERS data is 400-2450
################## Parameters 

params <- c('ID', 'N', 'CHL', 'CAR', 'ANT', 'EWT', 'LMA')

############### Run
result_list <- run_prospect(
  Ref_df = df,
  sp_name = data_name,
  start = start_lambda,
  end = end_lambda,
  re_start = restart_lambda,
  re_end = reend_lambda,
  reinversion = reinv
)


################## Plot
inv_meas_df <- result_list$inv_on_meas_df
sim_inv_df  <- result_list$sim_on_inv_df
reinv_sim_df    <- result_list$reinv_on_sim_df
resim_reinv_df    <- result_list$resim_on_reinv_df

Pinv <- inv_meas_df[, params, drop=FALSE]

lambda_inv <- as.character(start_lambda:end_lambda)


HSRmeas <- inv_meas_df[, intersect(lambda_inv, colnames(inv_meas_df)), drop = FALSE]
HSRsim  <- sim_inv_df[,  intersect(lambda_inv, colnames(sim_inv_df)),  drop = FALSE]


HSRcor <- diag(cor(HSRsim, HSRmeas, method = "pearson"))
plot(start_lambda:end_lambda, HSRcor, ylim = c(0, 1), type = 'l', main = "HSR Correlation", ylab = "r", xlab = "Wavelength (nm)")

if (reinv) {
  lambda_reinv <- as.character(start_lambda:reend_lambda)
  HSRre  <- reinv_sim_df[, intersect(lambda_reinv, colnames(reinv_sim_df)), drop = FALSE]
  HSRres <- resim_reinv_df[, intersect(lambda_reinv, colnames(resim_reinv_df)), drop = FALSE]
  HSRcor_reinv <- diag(cor(HSRre, HSRsim, method = "pearson"))
  plot(start_lambda:end_lambda, HSRcor_reinv, ylim = c(0, 1), type = 'l', main = "HSR Re-Inversion Correlation", ylab = "r", xlab = "Wavelength (nm)")

  Preinv <- reinv_sim_df[, params, drop=FALSE]
  param_cor <- diag(cor(Pinv, Preinv, method = "pearson"))
  print(param_cor)
}
