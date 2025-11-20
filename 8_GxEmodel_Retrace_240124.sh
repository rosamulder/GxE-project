#!/bin/bash


if [ $# -ne 1 ] ; then
  echo "you must specify an integer argument"
  exit
fi


PATH_SET=""   
PATH_GEM_RESULTS_GENR_450K=""
PATH_GEM_RESULTS_GENR_EPIC=""
PATH_GEM_RESULTS_ALS_450K=""
PATH_MA_RESULTS=""
PATH_MA_RETRACE_SCRIPTS=""
PATH_MA_RETRACE_IN_GENR_450K=""
PATH_MA_RETRACE_IN_GENR_EPIC=""
PATH_MA_RETRACE_IN_ALS_450K=""



cd ${PATH_SET}

i=${1}

  echo "${i} start significant selecteren uit originele resultaten GENR 450K" 
  
  ###select MA p<1.55e-12's from GEM GENR 450K results           
  #first remove any result file that may already be there
  rm -f ${PATH_MA_RETRACE_IN_GENR_450K}/GxE_hits_retrace_allwide_inGENR_450K_240124_${i}.txt
  
  #create commands script 
  awk -v OFS='\t' '{print $1 ","}' ${PATH_MA_RESULTS}/MA_GxEmodel_${i}_240124_signs_allwide.txt | awk '{print "LC_ALL=C grep -F " $1 " ${PATH_GEM_RESULTS_GENR_450K}/Result_GxEmodel_GENR_450K_240124_'${i}'.csv >> ${PATH_MA_RETRACE_IN_GENR_450K}/GxE_hits_retrace_allwide_inGENR_450K_240124_'${i}'.txt"}' > ${PATH_MA_RETRACE_SCRIPTS}/GxE_hits_retrace_allwide_inGENR_450K_commands_240124_${i}.txt   && \

  #run commands
  source ${PATH_MA_RETRACE_SCRIPTS}/GxE_hits_retrace_allwide_inGENR_450K_commands_240124_${i}.txt  && \
  
  
  echo "${i} start zippen GENR 450K resultaten" 
  
  ###zip GEM GENR 450K          
  pigz -p 4 ${PATH_GEM_RESULTS_GENR_450K}/Result_GxEmodel_GENR_450K_240124_${i}.csv
  
  

  echo "${i} start significant selecteren uit originele resultaten GENR EPIC" 
  
  ###select MA p<1.55e-12's from GEM GENR EPIC results           
  #first remove any result file that may already be there
  rm -f ${PATH_MA_RETRACE_IN_GENR_EPIC}/GxE_hits_retrace_allwide_inGENR_EPIC_240124_${i}.txt
  
  #create commands script 
  awk -v OFS='\t' '{print $1 ","}' ${PATH_MA_RESULTS}/MA_GxEmodel_${i}_240124_signs_allwide.txt | awk '{print "LC_ALL=C grep -F " $1 " ${PATH_GEM_RESULTS_GENR_EPIC}/Result_GxEmodel_GENR_EPIC_240124_'${i}'.csv >> ${PATH_MA_RETRACE_IN_GENR_EPIC}/GxE_hits_retrace_allwide_inGENR_EPIC_240124_'${i}'.txt"}' > ${PATH_MA_RETRACE_SCRIPTS}/GxE_hits_retrace_allwide_inGENR_EPIC_commands_240124_${i}.txt   && \

  #run commands
  source ${PATH_MA_RETRACE_SCRIPTS}/GxE_hits_retrace_allwide_inGENR_EPIC_commands_240124_${i}.txt  && \
  
  
  echo "${i} start zippen GENR EPIC resultaten" 
  
  ###zip GEM GENR EPIC          
  pigz -p 4 ${PATH_GEM_RESULTS_GENR_EPIC}/Result_GxEmodel_GENR_EPIC_240124_${i}.csv

  

  echo "${i} start significant selecteren uit originele resultaten ALSPAC" 

  ###select MA p<1.55e-12's from GEM ALSPAC 450K results           
  #first remove any result file that may already be there
  rm -f ${PATH_MA_RETRACE_IN_ALS_450K}/GxE_hits_retrace_allwide_inALS_450K_240124_${i}.txt
  
  #create commands script  
  awk -v OFS='\t' '{print $1 ","}' ${PATH_MA_RESULTS}/MA_GxEmodel_${i}_240124_signs_allwide.txt | awk '{print "LC_ALL=C grep -F " $1 " ${PATH_GEM_RESULTS_ALS_450K}/Result_GxEmodel_ALS_450K_240124_'${i}'.csv >> ${PATH_MA_RETRACE_IN_ALS_450K}/GxE_hits_retrace_allwide_inALS_450K_240124_'${i}'.txt"}' > ${PATH_MA_RETRACE_SCRIPTS}/GxE_hits_retrace_allwide_inALS_450K_commands_240124_${i}.txt   && \
  
  #run commands
  source ${PATH_MA_RETRACE_SCRIPTS}/GxE_hits_retrace_allwide_inALS_450K_commands_240124_${i}.txt  && \
  

  echo "${i} start zippen ALSPAC resultaten" 

  ###zip GEM ALS 450K            &&
  pigz -p 4 ${PATH_GEM_RESULTS_ALS_450K}/Result_GxEmodel_ALS_450K_240124_${i}.csv
  
  
  echo "${i} start output file DONE"

  ###Output file : done_with_i.txt           &&
  echo -n "DONE :)" > ${PATH_MA_RESULTS}/done_with_${i}.txt || { echo "Error in iteration $i"; break; }



