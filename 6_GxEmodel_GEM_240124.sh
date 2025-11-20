#!/bin/bash


if [ $# -ne 1 ] ; then
  echo "you must specify an integer argument"
  exit
fi


PATH_SET=""   
PATH_DATADIR_GENR_450K=""
PATH_DATADIRMETH_GENR_450K=""
PATH_DATADIR_GENR_EPIC=""
PATH_DATADIRMETH_GENR_EPIC=""
PATH_DATADIR_ALS_450K=""
PATH_DATADIRMETH_ALS_450K=""
PATH_SOURCEFILES=""
PATH_GEM_SCRIPTS=""
PATH_GEM_RESULTS_GENR_450K=""
PATH_GEM_RESULTS_GENR_EPIC=""
PATH_GEM_RESULTS_ALS_450K=""




cd ${PATH_SET}

i=${1}

  echo "${i} start GENR 450K GEM script maken"
  
  ################################ write GEM script - GENR 450K
  #Load packages      
  echo "source(paste0('${PATH_SOURCEFILES}','/1_Matrix_eQTL_engine2.R'))" > ${PATH_GEM_SCRIPTS}/GEM_GxEmodel_GENR_450K_240124_${i}.R
  echo "source(paste0('${PATH_SOURCEFILES}','/2_Sourcefile_adjusted_240124.R'))" >> ${PATH_GEM_SCRIPTS}/GEM_GxEmodel_GENR_450K_240124_${i}.R
  
  
  echo "library(parallel)" >> ${PATH_GEM_SCRIPTS}/GEM_GxEmodel_GENR_450K_240124_${i}.R   
  echo "library(dplyr)" >> ${PATH_GEM_SCRIPTS}/GEM_GxEmodel_GENR_450K_240124_${i}.R      
  echo "library(data.table)" >> ${PATH_GEM_SCRIPTS}/GEM_GxEmodel_GENR_450K_240124_${i}.R  
  
  echo "snp_file_name = paste('${PATH_DATADIR_GENR_450K}', 'snp_240124.txt', sep = '/')" >> ${PATH_GEM_SCRIPTS}/GEM_GxEmodel_GENR_450K_240124_${i}.R 
  echo "covariate_file_name = paste('${PATH_DATADIR_GENR_450K}', 'gxe_240124.txt', sep = '/')" >> ${PATH_GEM_SCRIPTS}/GEM_GxEmodel_GENR_450K_240124_${i}.R  
  echo "methylation_file_name = paste0('${PATH_DATADIRMETH_GENR_450K}', '/','methylation_wins_240124_','${i}','.txt')" >> ${PATH_GEM_SCRIPTS}/GEM_GxEmodel_GENR_450K_240124_${i}.R 
  
  echo "GxEmodel_pv = 1" >> ${PATH_GEM_SCRIPTS}/GEM_GxEmodel_GENR_450K_240124_${i}.R     
  
  
  #GxEmodel
  echo "GxEmodel_result_file_name = paste0('${PATH_GEM_RESULTS_GENR_450K}', '/','Result_GxEmodel_GENR_450K_240124_','${i}','.csv')" >> ${PATH_GEM_SCRIPTS}/GEM_GxEmodel_GENR_450K_240124_${i}.R               
  echo "GEM_GxEmodel(snp_file_name, covariate_file_name, methylation_file_name, GxEmodel_pv, GxEmodel_result_file_name)" >> ${PATH_GEM_SCRIPTS}/GEM_GxEmodel_GENR_450K_240124_${i}.R
  ############################### end GEM script - GENR 450K
  
  
  echo "${i} start GENR EPIC GEM script maken"
  
  ################################ write GEM script - GENR EPIC
  #Load packages      
  echo "source(paste0('${PATH_SOURCEFILES}','/1_Matrix_eQTL_engine2.R'))" > ${PATH_GEM_SCRIPTS}/GEM_GxEmodel_GENR_EPIC_240124_${i}.R
  echo "source(paste0('${PATH_SOURCEFILES}','/2_Sourcefile_adjusted_240124.R'))" >> ${PATH_GEM_SCRIPTS}/GEM_GxEmodel_GENR_EPIC_240124_${i}.R
  
  
  echo "library(parallel)" >> ${PATH_GEM_SCRIPTS}/GEM_GxEmodel_GENR_EPIC_240124_${i}.R   
  echo "library(dplyr)" >> ${PATH_GEM_SCRIPTS}/GEM_GxEmodel_GENR_EPIC_240124_${i}.R      
  echo "library(data.table)" >> ${PATH_GEM_SCRIPTS}/GEM_GxEmodel_GENR_EPIC_240124_${i}.R  
  
  echo "snp_file_name = paste('${PATH_DATADIR_GENR_EPIC}', 'snp_epic_240124.txt', sep = '/')" >> ${PATH_GEM_SCRIPTS}/GEM_GxEmodel_GENR_EPIC_240124_${i}.R 
  echo "covariate_file_name = paste('${PATH_DATADIR_GENR_EPIC}', 'gxe_epic_240124.txt', sep = '/')" >> ${PATH_GEM_SCRIPTS}/GEM_GxEmodel_GENR_EPIC_240124_${i}.R  
  echo "methylation_file_name = paste0('${PATH_DATADIRMETH_GENR_EPIC}', '/','methylation_wins_epic_240124_','${i}','.txt')" >> ${PATH_GEM_SCRIPTS}/GEM_GxEmodel_GENR_EPIC_240124_${i}.R 
  
  echo "GxEmodel_pv = 1" >> ${PATH_GEM_SCRIPTS}/GEM_GxEmodel_GENR_EPIC_240124_${i}.R     
  
  
  #GxEmodel
  echo "GxEmodel_result_file_name = paste0('${PATH_GEM_RESULTS_GENR_EPIC}', '/','Result_GxEmodel_GENR_EPIC_240124_','${i}','.csv')" >> ${PATH_GEM_SCRIPTS}/GEM_GxEmodel_GENR_EPIC_240124_${i}.R               
  echo "GEM_GxEmodel(snp_file_name, covariate_file_name, methylation_file_name, GxEmodel_pv, GxEmodel_result_file_name)" >> ${PATH_GEM_SCRIPTS}/GEM_GxEmodel_GENR_EPIC_240124_${i}.R
  ############################### end GEM script - GENR EPIC
  
  
  echo "${i} start ALSPAC R GEM script maken"
  
  ################################ write GEM script - ALSPAC 450K
  #Load packages      
  echo "source(paste0('${PATH_SOURCEFILES}','/1_Matrix_eQTL_engine2.R'))" > ${PATH_GEM_SCRIPTS}/GEM_GxEmodel_ALS_450K_240124_${i}.R
  echo "source(paste0('${PATH_SOURCEFILES}','/2_Sourcefile_adjusted_240124.R'))" >> ${PATH_GEM_SCRIPTS}/GEM_GxEmodel_ALS_450K_240124_${i}.R
  
  
  echo "library(parallel)" >> ${PATH_GEM_SCRIPTS}/GEM_GxEmodel_ALS_450K_240124_${i}.R   
  echo "library(dplyr)" >> ${PATH_GEM_SCRIPTS}/GEM_GxEmodel_ALS_450K_240124_${i}.R      
  echo "library(data.table)" >> ${PATH_GEM_SCRIPTS}/GEM_GxEmodel_ALS_450K_240124_${i}.R  
  
  echo "snp_file_name = paste('${PATH_DATADIR_ALS_450K}', 'snp_als_450k_240124.txt', sep = '/')" >> ${PATH_GEM_SCRIPTS}/GEM_GxEmodel_ALS_450K_240124_${i}.R 
  echo "covariate_file_name = paste('${PATH_DATADIR_ALS_450K}', 'gxe_als_450k_240124.txt', sep = '/')" >> ${PATH_GEM_SCRIPTS}/GEM_GxEmodel_ALS_450K_240124_${i}.R  
  echo "methylation_file_name = paste0('${PATH_DATADIRMETH_ALS_450K}', '/','methylation_wins_als_450k_240124_','${i}','.txt')" >> ${PATH_GEM_SCRIPTS}/GEM_GxEmodel_ALS_450K_240124_${i}.R 
  
  echo "GxEmodel_pv = 1" >> ${PATH_GEM_SCRIPTS}/GEM_GxEmodel_ALS_450K_240124_${i}.R     
  
  
  #GxEmodel
  echo "GxEmodel_result_file_name = paste0('${PATH_GEM_RESULTS_ALS_450K}', '/','Result_GxEmodel_ALS_450K_240124_','${i}','.csv')" >> ${PATH_GEM_SCRIPTS}/GEM_GxEmodel_ALS_450K_240124_${i}.R               
  echo "GEM_GxEmodel(snp_file_name, covariate_file_name, methylation_file_name, GxEmodel_pv, GxEmodel_result_file_name)" >> ${PATH_GEM_SCRIPTS}/GEM_GxEmodel_ALS_450K_240124_${i}.R
  ############################### end GEM script - ALSPAC 450K
  
  echo "${i} start R GEM scripten runnen"
  
  ###Load R   (check versies met module spider R)
  module load 2022
  module load R/4.2.1-foss-2022a
  
  ###Run GEM.R GENR 450K  (288 scripts already made)
  srun Rscript ${PATH_GEM_SCRIPTS}/GEM_GxEmodel_GENR_450K_240124_${i}.R && \              
 
  ###Run GEM.R GENR EPIC  
  srun Rscript ${PATH_GEM_SCRIPTS}/GEM_GxEmodel_GENR_EPIC_240124_${i}.R && \              
  
  ###Run GEM.R ALSPAC 450K                                                           
  srun Rscript ${PATH_GEM_SCRIPTS}/GEM_GxEmodel_ALS_450K_240124_${i}.R && \             
  
  
  echo "${i} start significant selecteren GEM results"

  ###select GEM GENR 450K p < 1e-8  (> OUTPUT in file.i for GENR 450K)                 
  awk -v i=${i} '{ if ($5 < 5.00e-8) {print $0, i} }' FS=',' ${PATH_GEM_RESULTS_GENR_450K}/Result_GxEmodel_GENR_450K_240124_${i}.csv > ${PATH_GEM_RESULTS_GENR_450K}/Result_GxEmodel_GENR_450K_240124_${i}_sign_gwide.txt && \     
  
  ###select GEM GENR EPIC p < 1e-8  (> OUTPUT in file.i for GENR EPIC)                 
  awk -v i=${i} '{ if ($5 < 5.00e-8) {print $0, i} }' FS=',' ${PATH_GEM_RESULTS_GENR_EPIC}/Result_GxEmodel_GENR_EPIC_240124_${i}.csv > ${PATH_GEM_RESULTS_GENR_EPIC}/Result_GxEmodel_GENR_EPIC_240124_${i}_sign_gwide.txt && \     
  
  ###select GEM ALSPAC 450K p < 1e-8  (> OUTPUT in file.i for ALSPAC 450K)             
  awk -v i=${i} '{ if ($5 < 5.00e-8) {print $0, i} }' FS=',' ${PATH_GEM_RESULTS_ALS_450K}/Result_GxEmodel_ALS_450K_240124_${i}.csv > ${PATH_GEM_RESULTS_ALS_450K}/Result_GxEmodel_ALS_450K_240124_${i}_sign_gwide.txt && \     
  
  

 




