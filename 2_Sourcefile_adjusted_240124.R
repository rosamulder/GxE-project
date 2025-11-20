#' GEM_Emodel Analysis
#'
#' GEM_Emodel is to find the association between methylation and environmental factor genome widely.
#'
#' GEM_Emodel finds the association between methylation and environment genome-wide by performing matrix 
#' based iterative correlation and memory-efficient data analysis instead of millions of linear regressions 
#' (N = number_of_CpGs). The methylation data are the measurements for CpG probes, for example, 450,000 CpGs 
#' from Illumina Infinium HumanMethylation450 Array. The environmental factor can be a particular phenotype or environment 
#' factor from,for example, birth outcomes, maternal conditions or disease traits. The output of GEM_Emodel
#' for particular environmental factor is a list of CpGs that are potential epigenetic biomarkers.
#' GEM_Emodel runs linear regression like lm (M ~ E + covt), where M is a matrix with methylation data,
#' E is a matrix with environment factor and covt is a matrix with covariates, and all read from the
#' formatted text data file.
#'
#'
#' @param env_file_name Text file with rows representing environment factor and columns representing samples, such as the example data file "env.txt".
#' @param covariate_file_name Text file with rows representing covariate factors and columns representing samples, such as the example data file "cov.txt".
#' @param methylation_file_name Text file with rows representing methylation profiles for CpGs, and columns representing samples,  such as the example data file "methylation.txt".
#' @param Emodel_pv The pvalue cut off. Associations with significances at Emodel_pv level or below are saved to output_file_name, with corresponding estimate of effect size (slope coefficient), test statistics and p-value. Default value is 1.0.
#' @param output_file_name The result file with each row presenting a CpG and its association with environment, which contains CpGID, estimate of effect size (slope coefficient), test statistics, pvalue and FDR at each column.
#' @param qqplot_file_name Image file name to present the QQ-plot for all p-value distribution.
#' @param savePlot If save the plot.
#'
#' @return save results automatically
#' @export
#'
#' @examples
#' DATADIR = system.file('extdata',package='GEM')
#' RESULTDIR = getwd()
#' env_file = paste(DATADIR, "env.txt", sep = .Platform$file.sep)
#' covariate_file = paste(DATADIR, "cov.txt", sep = .Platform$file.sep)
#' methylation_file = paste(DATADIR, "methylation.txt", sep = .Platform$file.sep)
#' Emodel_pv = 1
#' output_file = paste(RESULTDIR, "Result_Emodel.txt", sep = .Platform$file.sep)
#' qqplot_file = paste(RESULTDIR, "QQplot_Emodel.jpg", sep = .Platform$file.sep)
#' GEM_Emodel(env_file, covariate_file, methylation_file, Emodel_pv, output_file, qqplot_file)
GEM_Emodel <-
  function(env_file_name, covariate_file_name, methylation_file_name,
           Emodel_pv, output_file_name, qqplot_file_name, savePlot = TRUE) {
    
    errorCovariance = numeric();
    
    env <- SlicedData$new();
    env$fileDelimiter = "\t";      # the TAB character
    env$fileOmitCharacters = "NA"; # denote missing values;
    env$fileSkipRows = 1;          # one row of column labels
    env$fileSkipColumns = 1;       # one column of row labels
    env$fileSliceSize = 2000;      # read file in slices of 2,000 rows
    env$LoadFile(env_file_name);
    
    cvrt <- SlicedData$new();
    cvrt$fileDelimiter = "\t";      # the TAB character
    cvrt$fileOmitCharacters = "NA"; # denote missing values;
    cvrt$fileSkipRows = 1;          # one row of column labels
    cvrt$fileSkipColumns = 1;       # one column of row labels
    if (length(covariate_file_name) > 0) {
      cvrt$LoadFile(covariate_file_name);
    }
    
    cpg = SlicedData$new();
    cpg$fileDelimiter = "\t";      # the TAB character
    cpg$fileOmitCharacters = "NA"; # denote missing values;
    cpg$fileSkipRows = 1;          # one row of column labels
    cpg$fileSkipColumns = 1;       # one column of row labels
    cpg$fileSliceSize = 2000;      # read file in slices of 2,000 rows
    cpg$LoadFile(methylation_file_name);
    
    ## Run the analysis
    Emodel <- Matrix_eQTL_engine2(
      snps = env,
      gene = cpg,
      cvrt = cvrt,
      output_file_name =  NULL,
      pvOutputThreshold = Emodel_pv,
      useModel = modelLINEAR,
      errorCovariance = errorCovariance,
      verbose = FALSE,
      pvalue.hist = "qqplot",
      min.pv.by.genesnp = FALSE,
      noFDRsaveMemory = FALSE,
      addInfo = "CpGs"
    )
    
    unlink(output_file_name);
    ## Results:
    cat('Analysis done in: ', Emodel$time.in.sec, ' seconds', '\n');
    #show(Emodel$all$eqtls)
    R2 = Emodel$all$eqtls$statistic ^ 2 / (Emodel$all$eqtls$statistic ^ 2 + Emodel$param$dfFull);         #rm: this was turned off, turned it on
    Emodel$all$eqtls$dfFull = rep(Emodel$param$dfFull, length(Emodel$all$eqtls$gene));                    #rm: added
    
    Emodel$all$eqtls$beta_se = Emodel$all$eqtls$beta / Emodel$all$eqtls$statistic;                        #rm: added 

    
    
    result_Emodel <- bind_cols(
      as.character(Emodel$all$eqtls$gene),
      Emodel$all$eqtls$beta,
      Emodel$all$eqtls$beta_se,                                                                           #rm: added
      Emodel$all$eqtls$statistic,
      Emodel$all$eqtls$dfFull,                                                                            #rm: added
      R2,                                                                                                 #rm: added
      Emodel$all$eqtls$pvalue
      #Emodel$all$eqtl$FDR                                                                                #rm: turned off      #rm: NOTE this says 'eqtl' not 'eqtls' seems wrong, but the column does get outputted                                                             
    )
    colnames(result_Emodel) <- c("cpg", "beta", "se", "Tstat", "dfFull", "R2", "pvalue")                  #rm: removed 'FDR'   #rm: added se, dfFull and R2, changed 'stats' into 'Tstat'  
    
    # write.table( result_Emodel, output_file_name, sep = "\t", row.names = FALSE, quote = FALSE)         #rm: turned off
    
    fwrite( result_Emodel, output_file_name, row.names = FALSE, compress="gzip")                          #rm: added fwrite() & turned gzip on, instead of write.table()

    # if(savePlot){                                                                                       #rm: turned off
    #   jpeg(qqplot_file_name, width = 2000, height = 2000, res = 300)
    #   plot(Emodel, pch = 16, cex = 0.7)
    #   dev.off()
    # }else{
    #   plot(Emodel, pch = 16, cex = 0.7)
    # }
    
  }


#' GEM_Gmodel Analysis
#'
#' GEM_Gmodel creates a methQTL genome-wide map.
#'
#' GEM_Gmodel creates a methQTL genome-wide map by performing matrix based iterative correlation and memory-efficient 
#' data analysis instead of millions of linear regressions (N = number_of_CpGs x number_of_SNPs)
#' between methylation and genotyping. Polymorphisms close to CpGs in the same chromosome (cis-) or different chromosome (trans-)
#' often form methylation quantitative trait loci (methQTLs) with CpGs. In GEM_Gmodel, MethQTLs can be discovered by correlating
#' single nucleotide polymorphism (SNP) data with CpG methylation from the same samples, by linear regression lm (M ~ G + covt),
#' where M is a matrix with methylation data, G is a matrix with genotype data and covt is a matrix with covariates,
#' and all read from the formatted text data file. The methylation data are the measurements for CpG probes, for example,
#' 450,000 CpGs from Illumina Infinium HumanMethylation450 Array. The genotype data are encoded as 1,2,3 or any three 
#' distinct values for major allele homozygote (AA),
#' heterozygote (AB) and minor allele homozygote (BB). The linear regression is adjusted by covariates read from covariate data file.
#' The output of GEM_Gmodel is a list of CpG-SNP pairs, where the SNP is the best fit to explain the particular CpG. The significant
#' association between CpG-SNP pair suggests the methylation driven by genotyping variants, which is so called methylation quantitative
#' trait loci (methQTL).
#'
#' @param snp_file_name Text file with rows representing genotype encoded as 1,2,3 or any three distinct values for major allele homozygote (AA), heterozygote (AB) and minor allele homozygote (BB) and columns representing samples, such as the example data file "snp.txt".
#' @param covariate_file_name Text file with rows representing covariate factors and columns representing samples, such as the example data file "cov.txt".
#' @param methylation_file_name Text file with rows representing methylation profiles for CpGs, and columns representing samples,  such as the example data file "methylation.txt".
#' @param Gmodel_pv The pvalue cut off. Associations with significances at Gmodel_pv level or below are saved to output_file_name, with corresponding estimate of effect size (slope coefficient), test statistics and p-value. Default value is 5.0E-08.
#' @param output_file_name The result file with each row presenting a CpG and its association with SNP, which contains CpGID, SNPID, estimate of effect size (slope coefficient), test statistics, pvalue and FDR at each column.
#' 
#' @return save results automatically
#' @export
#'
#' @examples
#' DATADIR = system.file('extdata',package='GEM')
#' RESULTDIR = getwd()
#' snp_file = paste(DATADIR, "snp.txt", sep = .Platform$file.sep)
#' covariate_file = paste(DATADIR, "cov.txt", sep = .Platform$file.sep)
#' methylation_file = paste(DATADIR, "methylation.txt", sep = .Platform$file.sep)
#' Gmodel_pv = 1e-04
#' output_file = paste(RESULTDIR, "Result_Gmodel.txt", sep = .Platform$file.sep)
#' GEM_Gmodel(snp_file, covariate_file, methylation_file, Gmodel_pv, output_file)
GEM_Gmodel <-
  function(snp_file_name, covariate_file_name, methylation_file_name, 
           Gmodel_pv, output_file_name)                                                                
  {
    
    errorCovariance = numeric();
    
    snp = SlicedData$new();
    snp$fileDelimiter = "\t";      # the TAB character
    snp$fileOmitCharacters = "NA"; # denote missing values;
    snp$fileSkipRows = 1;          # one row of column labels
    snp$fileSkipColumns = 1;       # one column of row labels
    snp$fileSliceSize = 2000;      # read file in slices of 2,000 rows
    snp$LoadFile(snp_file_name);
    
    cvrt = SlicedData$new();
    cvrt$fileDelimiter = "\t";      # the TAB character
    cvrt$fileOmitCharacters = "NA"; # denote missing values;
    cvrt$fileSkipRows = 1;          # one row of column labels
    cvrt$fileSkipColumns = 1;       # one column of row labels
    if (length(covariate_file_name) > 0) {
      cvrt$LoadFile(covariate_file_name);
    }
    
    cpg = SlicedData$new();
    cpg$fileDelimiter = "\t";      # the TAB character
    cpg$fileOmitCharacters = "NA"; # denote missing values;
    cpg$fileSkipRows = 1;          # one row of column labels
    cpg$fileSkipColumns = 1;       # one column of row labels
    cpg$fileSliceSize = 2000;      # read file in slices of 2,000 rows
    cpg$LoadFile(methylation_file_name);
    
    
    ## Run the analysis
    Gmodel = Matrix_eQTL_engine2(
      snps = snp,
      gene = cpg,
      cvrt = cvrt,
      output_file_name = NULL,
      pvOutputThreshold = Gmodel_pv,
      useModel = modelLINEAR,
      errorCovariance = errorCovariance,
      verbose = FALSE,
      pvalue.hist = "qqplot",
      min.pv.by.genesnp = FALSE,
      noFDRsaveMemory = FALSE,
      addInfo = "methQTL"
    );
    
    unlink(output_file_name);
    ## Results:
    cat('Analysis done in: ', Gmodel$time.in.sec, ' seconds', '\n');
    R2 = Gmodel$all$eqtls$statistic ^ 2 / (Gmodel$all$eqtls$statistic ^ 2 + Gmodel$param$dfFull);               #rm:  turned back on for when using p<0.05
    

    Gmodel$all$eqtls$beta_se = Gmodel$all$eqtls$beta / Gmodel$all$eqtls$statistic;                              #rm:  turned back on for when using p<0.05  #rm: added but not using  
    
    
    result_Gmodel <- bind_cols(                                                                                 #rm:  changed colbind() into bind_cols()
      # as.character(Gmodel$all$eqtls$gene),                                                                    #rm:  turned off, replaced with snp_gene
      # as.character(Gmodel$all$eqtls$snps),                                                                    #rm:  turned off, replaced with snp_gene
      as.character(paste(Gmodel$all$eqtls$snps, Gmodel$all$eqtls$gene, sep="_")),                               #rm:  added
      Gmodel$all$eqtls$beta,                                                                                    
      Gmodel$all$eqtls$beta_se,                                                                                 #rm:  added for when using p<0.05
      #Gmodel$all$eqtls$statistic,                                                                              #rm:  turned off (beta/se=Tstat, so redundant)
      R2,                                                                                                       #rm:  added for when using p<0.05
      Gmodel$all$eqtls$pvalue                                                                                   #rm:  took out 'Gmodel$all$eqtls$FDR'
    )
    colnames(result_Gmodel) <- c("snp_cpg", "beta", "se", "R2", "pvalue")                                       #rm:  added 'se', 'R2' for when using p<0.05     #rm 210506: took out FDR, changed 'stats' into 'Tstat'   #rm 240103: removed 'Tstat'   #rm 240401: changed 'cpg', 'snp' into 'snp_cpg'
    
    # write.table(                                                                                              #rm:  turned off
    #   result_Gmodel, output_file_name, sep = "\t", row.names = FALSE, quote = FALSE
    # )
    
    fwrite(                                                                                                     #rm:  added frwite() & turned gzip on instead of write.table()
      result_Gmodel, output_file_name, row.names = FALSE                                                        #rm:  removed ', compress="gzip"'
    )
  }




#' GEM_GxEmodel
#'
#' GEM_GxEmodel tests the ability of the interaction of gene and environmental factor to predict DNA methylation level.
#'
#' GEM_GxEmodel explores how the genotype can work in interaction with environment (GxE) to influence specific DNA 
#' methylation level, by performing matrix based iterative correlation and memory-efficient data analysis 
#' among methylation, genotyping and environment. 
#' This has greatly released the computational burden for GxE study from billions of linear
#' regression (N = number_of_CpGs x number_of_SNPs x number_of_environment) and made it possible to be accomplished in an 
#' efficient way.
#' The linear regression is lm (M ~ G x E + covt), where M is a matrix with methylation data, G is a matrix with genotype data,
#' E is environment data and covt is covariate matrix. E values is combined into covariate file as the last row, and all read from the formatted text data file. The output of
#' GEM_GxEmodel is a list of CpG-SNP-Env triplets, where the environment factor segregated in genotype group fits to explain
#' the particular CpG. The significant association suggests the association between methylation and environment can be better
#' explained by segregation in genotype groups (GxE).
#'
#' @param snp_file_name Text file with rows representing genotype encoded as 1,2,3 or any three distinct values for major allele homozygote (AA), heterozygote (AB) and minor allele homozygote (BB) and columns representing samples, such as the example data file "snp.txt".
#' @param covariate_file_name Text file with rows representing covariate factors and the envirnoment value, and the environment value should be put in the last row, and columns representing samples, such as the example data file "gxe.txt".
#' @param methylation_file_name Text file with rows representing methylation profiles for CpGs, and columns representing samples,  such as the example data file "methylation.txt".
#' @param GxEmodel_pv The pvalue cut off. Associations with significances at GxEmodel_pv level or below are saved to output_file_name, with corresponding estimate of effect size (slope coefficient), test statistics and p-value. Default value is 5.0E-08.
#' @param output_file_name The result file with each row presenting a CpG and its association with SNPxEnv, which contains CpGID, SNPID, estimate of effect size (slope coefficient), test statistics, pvalue and FDR at each column.
#' @param topKplot The top number of topKplot CpG-SNP-Env triplets will be presented into charts to demonstrate how environment values segregated by SNP groups can explain methylation. 
#' @param savePlot if save the plot.
#'    
#' @return save results automatically
#' @import ggplot2
#' @export
#'
#' @examples
#' DATADIR = system.file('extdata',package='GEM')
#' RESULTDIR = getwd()
#' snp_file = paste(DATADIR, "snp.txt", sep = .Platform$file.sep)
#' covariate_file = paste(DATADIR, "gxe.txt", sep = .Platform$file.sep)
#' methylation_file = paste(DATADIR, "methylation.txt", sep = .Platform$file.sep)
#' GxEmodel_pv = 1e-4
#' output_file = paste(RESULTDIR, "Result_GxEmodel.txt", sep = .Platform$file.sep)
#' GEM_GxEmodel(snp_file, covariate_file, methylation_file, GxEmodel_pv, output_file)
GEM_GxEmodel <-
  function(snp_file_name, covariate_file_name, methylation_file_name, 
           GxEmodel_pv, output_file_name, topKplot = 10, savePlot=TRUE)           
  {
    
    errorCovariance = numeric();
    
    snp = SlicedData$new();
    snp$fileDelimiter = "\t";      # the TAB character
    snp$fileOmitCharacters = "NA"; # denote missing values;
    snp$fileSkipRows = 1;          # one row of column labels
    snp$fileSkipColumns = 1;       # one column of row labels
    snp$fileSliceSize = 2000;      # read file in slices of 2,000 rows
    snp$LoadFile(snp_file_name);
    
    cvrt = SlicedData$new();
    cvrt$fileDelimiter = "\t";      # the TAB character
    cvrt$fileOmitCharacters = "NA"; # denote missing values;
    cvrt$fileSkipRows = 1;          # one row of column labels
    cvrt$fileSkipColumns = 1;       # one column of row labels
    if (length(covariate_file_name) > 0) {
      cvrt$LoadFile(covariate_file_name);
    }
    
    cpg = SlicedData$new();
    cpg$fileDelimiter = "\t";      # the TAB character
    cpg$fileOmitCharacters = "NA"; # denote missing values;
    cpg$fileSkipRows = 1;          # one row of column labels
    cpg$fileSkipColumns = 1;       # one column of row labels
    cpg$fileSliceSize = 2000;      # read file in slices of 2,000 rows
    cpg$LoadFile(methylation_file_name);
    
    
    ## Run the analysis
    GxEmodel = Matrix_eQTL_engine2(
      snps = snp,
      gene = cpg,
      cvrt = cvrt,
      output_file_name = NULL,
      pvOutputThreshold = GxEmodel_pv,
      useModel = modelLINEAR_CROSS,
      errorCovariance = errorCovariance,
      verbose = FALSE,
      pvalue.hist = "qqplot",
      min.pv.by.genesnp = FALSE,
      noFDRsaveMemory = FALSE,
      addInfo = "cpg-snp pairs"
    );
    
    ## Results:
    cat('Analysis done in: ', GxEmodel$time.in.sec, ' seconds', '\n');
    GxEmodel$all$eqtls$R2 = GxEmodel$all$eqtls$statistic ^ 2 / (GxEmodel$all$eqtls$statistic ^                  
                                               2 + GxEmodel$param$dfFull);
    
    # if(!is.null(topKplot) && is.numeric(topKplot) && topKplot > 0){                                           #rm: turned off this plot thing
    #   if(topKplot > length(GxEmodel$all$eqtl$pvalue))
    #     topKplot <- length(GxEmodel$all$eqtl$pvalue)
    #   for(i in 1:topKplot){
    #     snpiname <- GxEmodel$all$eqtl$snps[i]
    #     cpginame <- GxEmodel$all$eqtl$gene[i]
    #     
    #     snpi<- snp$FindRow(snpiname)$row[1, ]
    #     cpgi<- cpg$FindRow(cpginame)$row[1, ]
    #     
    #     sceData <- data.frame(snp = factor(snpi, levels=c(1,2,3), labels=c("AA", "AB", "BB")),
    #                           cpg = as.numeric(cpgi),
    #                           env = as.numeric(cvrt$getSlice(1)[dim(cvrt)[1], ]))
    #     
    #     dp <- ggplot(sceData, aes_string(x="env", y="cpg")) + geom_point() +
    #       geom_smooth(method=lm, se=FALSE, colour = "red") +
    #       facet_grid(. ~ snp) + theme_bw() + xlab("Environmental factor") + ylab(paste0(cpginame, " profile")) +
    #       theme(strip.text.x = element_text(size=12, face="bold"))
    #     
    #     if(savePlot){
    #       ggsave(paste0(dirname(output_file_name), .Platform$file.sep,
    #                     snpiname, " x ", cpginame, ".png"),
    #              dp, width=12, height=7)
    #     }else{
    #       print(dp)
    #     }
    #     
    #   }
    # }
    
    GxEmodel$all$eqtls$beta_se = GxEmodel$all$eqtls$beta / GxEmodel$all$eqtls$statistic;                        #rm: added 
    
    result_GxEmodel <- bind_cols (                                                                              #rm:  changed colbind() into bind_cols()
      # as.character(GxEmodel$all$eqtls$gene),                                                                  #rm:  turned off, replaced with snp_gene
      # as.character(GxEmodel$all$eqtls$snps),                                                                  #rm:  turned off, replaced with snp_gene
      as.character(paste(GxEmodel$all$eqtls$snps, GxEmodel$all$eqtls$gene, sep="_")),                           #rm:  added
      GxEmodel$all$eqtls$beta,                                                                                             
      GxEmodel$all$eqtls$beta_se,                                                                               #rm:  added for when using p<0.05
      #GxEmodel$all$eqtls$statistic,                                                                            #rm:  turned off (beta/se=Tstat, so redundant)
      GxEmodel$all$eqtls$R2,                                                                                    #rm:  added for when using p<0.05
      GxEmodel$all$eqtls$pvalue                                                                                 #rm:  took out 'GxEmodel$all$eqtls$FDR'
    )
    
    colnames(result_GxEmodel) <- c("snp_cpg", "beta", "se", "R2", "pvalue")                                     #rm:  added 'se', 'R2' for when using p<0.05     #rm: took out FDR, changed 'stats' into 'Tstat'   #rm 240103: removed 'Tstat'   #rm 240401: changed 'cpg', 'snp' into 'snp_cpg'
    
    # write.table(                                                                                              #rm:  turned off
    #   result_GxEmodel, output_file_name, sep = "\t", row.names = FALSE, quote = FALSE
    # )
    
    fwrite(                                                                                                     #rm:  added frwite() & turned gzip on instead of write.table()
      result_GxEmodel, output_file_name, row.names=FALSE                                                        #rm:  removed ', compress="gzip"'
    )
    
    
    #jpeg(qqplot_file_name, width = 2000, height = 2000, res = 300)
    #plot(GxEmodel, pch = 16, cex = 0.7);
    #dev.off()
  }





#' GEM_GWASmodel                                                                                                #rm: changed some stuff here as well but haven't tested this
#' 
#' 
#' GEM_GWASmodel performs genome wide association study (GWAS).
#' 
#' GEM_GWASmodel finds the association between genetic variants and environment genome-wide by performing matrix 
#' based iterative correlation and memory-efficient data analysis instead of millions of linear regressions 
#' (N = number_of_SNPs). The environmental factor can be a particular phenotype or environment 
#' factor from,for example, birth outcomes, maternal conditions or disease traits. 
#' The genotype data are encoded as 1,2,3 or any three 
#' distinct values for major allele homozygote (AA),
#' heterozygote (AB) and minor allele homozygote (BB). The linear regression is adjusted by covariates read from covariate data file.
#' The output of GEM_GWASmodel is a list of SNPs and their association with environment. 
#' GEM_GWASmodel runs linear regression like lm (E ~ G + covt), where G is a matrix with genotype data,
#' E is a matrix with environment factor and covt is a matrix with covariates, and all read from the
#' formatted text data file.
#' 
#' 
#' @export
#' @param env_file_name Text file with rows representing environment factor and columns representing samples, such as the example data file "env.txt".
#' @param snp_file_name Text file with rows representing genotype encoded as 1,2,3 or any three distinct values for major allele homozygote (AA), heterozygote (AB) and minor allele homozygote (BB) and columns representing samples, such as the example data file "snp.txt".
#' @param covariate_file_name Text file with rows representing covariate factors,  and columns representing samples, such as the example data file "cov.txt".
#' @param GWASmodel_pv The pvalue cut off. Associations with significances at GWASmodel_pv level or below are saved to output_file_name, with corresponding estimate of effect size (slope coefficient), test statistics and p-value. Default value is 5.0E-08.
#' @param output_file_name The result file with each row presenting a SNP and its association with environment, which contains SNPID, estimate of effect size (slope coefficient), test statistics, pvalue and FDR at each column.
#' @param qqplot_file_name Output QQ plot for all pvalues.
#'
#' @return save results automatically
#' @examples
#' DATADIR = system.file('extdata',package='GEM')
#' RESULTDIR = getwd()
#' snp_file = paste(DATADIR, "snp.txt", sep = .Platform$file.sep)
#' covariate_file = paste(DATADIR, "cov.txt", sep = .Platform$file.sep)
#' env_file = paste(DATADIR, "env.txt", sep = .Platform$file.sep)
#' GWASmodel_pv = 1e-5
#' output_file = paste(RESULTDIR, "Result_GxEmodel.txt", sep = .Platform$file.sep)
#' qqplot_file = paste(RESULTDIR, "Result_GxEmodel.jpeg", sep = .Platform$file.sep)
#' GEM_GWASmodel(env_file, snp_file, covariate_file, GWASmodel_pv, output_file, qqplot_file)
GEM_GWASmodel <-
  function(env_file_name, snp_file_name, covariate_file_name,
           GWASmodel_pv, output_file_name, qqplot_file_name)
  {
    
    errorCovariance = numeric();
    
    snp = SlicedData$new();
    snp$fileDelimiter = "\t";      # the TAB character
    snp$fileOmitCharacters = "NA"; # denote missing values;
    snp$fileSkipRows = 1;          # one row of column labels
    snp$fileSkipColumns = 1;       # one column of row labels
    snp$fileSliceSize = 2000;      # read file in slices of 2,000 rows
    snp$LoadFile(snp_file_name);
    
    cvrt = SlicedData$new();
    cvrt$fileDelimiter = "\t";      # the TAB character
    cvrt$fileOmitCharacters = "NA"; # denote missing values;
    cvrt$fileSkipRows = 1;          # one row of column labels
    cvrt$fileSkipColumns = 1;       # one column of row labels
    if (length(covariate_file_name) > 0) {
      cvrt$LoadFile(covariate_file_name);
    }
    
    env = SlicedData$new();
    env$fileDelimiter = "\t";      # the TAB character
    env$fileOmitCharacters = "NA"; # denote missing values;
    env$fileSkipRows = 1;          # one row of column labels
    env$fileSkipColumns = 1;       # one column of row labels
    env$fileSliceSize = 2000;      # read file in slices of 2,000 rows
    env$LoadFile(env_file_name);
    
    
    ## Run the analysis
    GWASmodel = Matrix_eQTL_engine2(
      snps = snp,
      gene = env,
      cvrt = cvrt,
      output_file_name = NULL,
      pvOutputThreshold = GWASmodel_pv,
      useModel = modelLINEAR,
      errorCovariance = errorCovariance,
      verbose = FALSE,
      pvalue.hist = "qqplot",
      min.pv.by.genesnp = FALSE,
      noFDRsaveMemory = FALSE,
      addInfo = "SNPs"
    );
    
    ## Results:
    cat('Analysis done in: ', GWASmodel$time.in.sec, ' seconds', '\n');
    R2 = GWASmodel$all$eqtls$statistic ^ 2 / (GWASmodel$all$eqtls$statistic ^
                                                2 + GWASmodel$param$dfFull);
    
    Gwasmodel$all$eqtls$beta_se = GxEmodel$all$eqtls$beta / GxEmodel$all$eqtls$statistic;                    #rm: added 
    
    result_GWASmodel <- bind_cols(                                                                           #rm: changed cbind() into
      as.character(GWASmodel$all$eqtl$snps),
      GWASmodel$all$eqtls$beta,
      GWASmodel$all$eqtls$beta_se,                                                                           #rm: added
      GWASmodel$all$eqtls$statistic,
      GWASmodel$all$eqtls$dfFull,                                                                            #rm: added
      R2,                                                                                                    #rm: added
      GWASmodel$all$eqtl$pvalue,                                                                             #rm: note that it says 'eqtl' not 'eqtls'. Did not test thist part of the code but seems wrong
      GWASmodel$all$eqtl$FDR                                                                                 #rm: it says 'eqtl'
    )
    
    colnames(result_GWASmodel) <- c("snp", "beta", "se", "Tstat", "dfFull", "R2", "pvalue", "FDR")  #rm: added se, dfFull and R2, changed 'stat' into 'Tstat'
    
    # write.table(                                                                            #rm: turned off
    #   result_GWASmodel, output_file_name, sep = "\t", row.names = FALSE, quote = FALSE
    # )
    
    
    fwrite(                                                                                   #rm: changed write.table() into fwrite() and turned gzip on
      result_GWASmodel, output_file_name, row.names = FALSE, compress="gzip" 
    )
    
    # jpeg(                                                                                   #rm: turned off
    #   qqplot_file_name, width = 2000, height = 2000, res = 300
    # )
    # plot(GWASmodel, pch = 16, cex = 0.7);
    # dev.off()
  }



