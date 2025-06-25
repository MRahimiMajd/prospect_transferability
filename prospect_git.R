library(prospect)


prospect_inversion <- function(Ref_df, sp_name , start, end, re=FALSE) {
  
  #filename = name of the file
  #start = wavelength at which you want to start
  #end = wavelength at which you want to stop
  #re = TRUE if it is reinversion FALSE if not
  
  result = NULL
  
  if(re==FALSE){
    re_sub=""
  }else{
    re_sub="re"
  }
  
  
  P2E <- 'ALL'  # Estimate all PROSPECT parameters
  
  print('PROSPECT inversion using full spectral range')
  
  
  column_index <- which(names(Ref_df) == start)
  column_end <- which(names(Ref_df) == end)
  
  wavelengths <- as.numeric(names(Ref_df)[column_index:column_end])
  
  inversion_df <- data.frame()
  
 
  for (i in 1:nrow(Ref_df)) {
    print(paste("Processing sample:", i))
    
    HSR <- Ref_df[i, column_index:column_end]
    ID <- Ref_df[i, 'ID']

    SpecData <- FitSpectralData(lambda = wavelengths, 
                                Refl = as.numeric(HSR))
    inv0 <- Invert_PROSPECT(SpecPROSPECT = SpecData$SpecPROSPECT, 
                            Refl = as.numeric(HSR),
                            PROSPECT_version = 'D',
                            Parms2Estimate = P2E)
    
    inv <- cbind(ID, inv0)
    inversion_df <- rbind(inversion_df, inv)
  }
  

  if (!dir.exists("res")) {
    dir.create("res")
  }
  
  
  write_path <- paste("res/", sp_name, "_", start, "_", end, "_mes_", re_sub, "inversion_param_D.csv", sep = "")
  HSR_all <- Ref_df[, column_index:column_end]
  output_df <- cbind(inversion_df, HSR_all)
  write.csv(output_df, file = write_path, row.names = FALSE)
  
  return(inversion_df)
}

prospect_simulation <- function(inv_df, sp_name, re=FALSE){
  #filename = name of the file
  #start = wavelength at which you want to start
  #end = wavelength at which you want to stop
  #re = TRUE if it is reinversion FALSE if not
  start='400'
  end='2500'
  if(re==FALSE){
    re_sub=""
  }else{
    re_sub="re"
  }
  
  hsr_df <- data.frame()
   
  for (j in 1:nrow(inv_df)) {
    print(paste("Processing sample:", j))
    

    params <- inv_df[j, c('ID', 'N', 'CHL', 'CAR', 'ANT', 'EWT', 'LMA')]
    LRT_VSWIR <- PROSPECT(N = params$N, CHL = params$CHL, CAR = params$CAR, ANT = params$ANT, 
                          EWT = params$EWT, LMA = params$LMA, PROT = 0, CBC = 0, alpha = 40)
    
    reflectance_values <- LRT_VSWIR[,'Reflectance']
    
    wavelengths_full <- as.numeric(start):as.numeric(end)
    
    valid_indices <- which(wavelengths_full >= as.numeric(start) & wavelengths_full <= as.numeric(end))
    
    LRT_VSWIR_filtered <- reflectance_values[valid_indices]
    wavelengths_filtered <- wavelengths_full[valid_indices]
    
    LRT_VSWIR_filtered <- t(LRT_VSWIR_filtered)
    colnames(LRT_VSWIR_filtered) <- wavelengths_filtered

    row <- cbind(params, LRT_VSWIR_filtered)
    hsr_df <- rbind(hsr_df, row)}
  
  if (!dir.exists("res")) {
    dir.create("res")
  }

  write_path <- paste("res/", sp_name,"_", start, "_", end, "_param-", re_sub, "simulated_hsr.csv", sep = "")
  write.csv(hsr_df, file = write_path, row.names = FALSE)
  
  return(hsr_df)
}

run_prospect <- function(Ref_df, sp_name, start, end, re_start, re_end, reinversion=TRUE){
  # filename = name of the file
  # start = start of the wavelength range
  # end = stop of the wavelength range
  # with_ANT = TRUE if ANT should be used FALSE if not
  # reinversion = TRUE if it is reinversion FALSE if not
  print('Inversion')
  inv_df <- prospect_inversion(Ref_df, sp_name, start, end)
  
  print('Simulation')
  sim_df <- prospect_simulation(inv_df, sp_name)
  
  if (reinversion==TRUE){
    print('Re-Inversion')
    reinv_df <- prospect_inversion(sim_df, sp_name, re_start, re_end, re=TRUE)
    
    print('Re-Simulation')
    resim_df <- prospect_simulation(reinv_df, sp_name, re=TRUE)
  }
}

################### ANGERS data set 
LeafDB <- download_LeafDB(dbName = 'ANGERS')
reflectance_data = as.data.frame(t(LeafDB$Refl))
colnames(reflectance_data) <- 400:2450
traits=as.data.frame((LeafDB$DataBioch))
ID=0:307
df <- cbind(ID, traits, reflectance_data)
run_prospect(df,'ANGERS','400','2450','400','2500',reinversion = TRUE)

################## Given csv data
# setwd("...") # file_derectory
# data <- read.csv("....csv", check.names = FALSE) # csv file
# data_name = 'UNL_Camelina'
# run_prospect(data,data_name,'400','2500','400','2500', reinversion = TRUE)

