#!/bin/bash


if [ $# -ne 1 ] ; then
  echo "you must specify an integer argument"
  exit
fi


PATH_SET=""   
PATH_GEM_RESULTS_GENR_450K=""
PATH_GEM_RESULTS_GENR_EPIC=""
PATH_GEM_RESULTS_ALS_450K=""
PATH_METAL_SFTWR=""
PATH_MA_SCRIPTS=""
PATH_MA_RESULTS=""


cd ${PATH_SET}

i=${1}


  echo "${i} start metal scripten maken"
  
  ################################ write METAL script
  ### Make METAL script
  echo "SCHEME   STDERR" > ${PATH_MA_SCRIPTS}/metal_gxemodel_240124_${i}.txt
  echo "GENOMICCONTROL OFF" >>  ${PATH_MA_SCRIPTS}/metal_gxemodel_240124_${i}.txt
  echo "COLUMNCOUNTING LENIENT" >> ${PATH_MA_SCRIPTS}/metal_gxemodel_240124_${i}.txt
  
  echo "SEPARATOR   COMMA" >> ${PATH_MA_SCRIPTS}/metal_gxemodel_240124_${i}.txt
  
  # Describe and process the input files
  echo "MARKER   snp_cpg" >> ${PATH_MA_SCRIPTS}/metal_gxemodel_240124_${i}.txt
  echo "EFFECT   beta" >> ${PATH_MA_SCRIPTS}/metal_gxemodel_240124_${i}.txt
  echo "STDERRLABEL   se" >> ${PATH_MA_SCRIPTS}/metal_gxemodel_240124_${i}.txt
  echo "STDERR   se" >> ${PATH_MA_SCRIPTS}/metal_gxemodel_240124_${i}.txt
  echo "PVAL     pvalue" >> ${PATH_MA_SCRIPTS}/metal_gxemodel_240124_${i}.txt
  
  echo "PROCESS ${PATH_GEM_RESULTS_GENR_450K}/Result_GxEmodel_GENR_450K_240124_${i}.csv" >> ${PATH_MA_SCRIPTS}/metal_gxemodel_240124_${i}.txt
  echo "PROCESS ${PATH_GEM_RESULTS_GENR_EPIC}/Result_GxEmodel_GENR_EPIC_240124_${i}.csv" >> ${PATH_MA_SCRIPTS}/metal_gxemodel_240124_${i}.txt
  echo "PROCESS ${PATH_GEM_RESULTS_ALS_450K}/Result_GxEmodel_ALS_450K_240124_${i}.csv" >> ${PATH_MA_SCRIPTS}/metal_gxemodel_240124_${i}.txt
  
  # Execute meta-analysis
  echo "OUTFILE ${PATH_MA_RESULTS}/MA_GxEmodel_${i}_240124 .txt" >> ${PATH_MA_SCRIPTS}/metal_gxemodel_240124_${i}.txt
  echo "VERBOSE      ON" >> ${PATH_MA_SCRIPTS}/metal_gxemodel_240124_${i}.txt
  echo "ANALYZE HETEROGENEITY" >> ${PATH_MA_SCRIPTS}/metal_gxemodel_240124_${i}.txt
  ############################### end write METAL script
  
  echo "${i} start metal scripten runnen"

  ###Run MA GENR & 450K              
  ${PATH_METAL_SFTWR} ${PATH_MA_SCRIPTS}/metal_gxemodel_240124_${i}.txt  && \
  
  
  echo "${i} start significant selecteren MA"
  
  ###select MA p < 1e-8             
  awk '{ if ($6 < 5.00e-8) { print } }' FS='\t' ${PATH_MA_RESULTS}/MA_GxEmodel_${i}_2401241.txt > ${PATH_MA_RESULTS}/MA_GxEmodel_${i}_240124_signs_gwide.txt  && \ 
    

  ###select MA p < 1.55e-12 
  awk '{ if ($6 < 1.55e-12) { print } }' FS='\t' ${PATH_MA_RESULTS}/MA_GxEmodel_${i}_240124_signs_gwide.txt > ${PATH_MA_RESULTS}/MA_GxEmodel_${i}_240124_signs_allwide.txt  && \ 


  ###zip MA             &&
  pigz -p 40 ${PATH_MA_RESULTS}/MA_GxEmodel_${i}_2401241.txt 

 