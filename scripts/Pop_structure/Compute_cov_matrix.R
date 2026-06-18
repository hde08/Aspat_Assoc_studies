library(sp,lib.loc="/home/hdenis/R/x86_64-pc-linux-gnu-library/4.3")
library(adegenet)
library(dartR)

path="/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Assoc_studies_clean_data/Prefilter_data/"
outpath="/home/hdenis/Github/Aspat_Assoc_studies/results/cov_matrices/"

maf=0.05

args=commandArgs(trailingOnly = TRUE)
Group=as.character(args[1])

#Convert vcf file to genlight object
gbr_nc_genlight=gl.read.vcf(paste0(path,"aspat_clean_all_chr_SNP_GQ20_20mis_maf",maf,"_LD0.2_Group",Group,".vcf.gz"),verbose=NULL)
   
cov=glPca(gbr_nc_genlight,parallel=T,nf=10)

saveRDS(cov,paste0(outpath,"aspat_clean_all_chr_SNP_GQ20_20mis_maf",maf,"_LD0.2_Group",Group,".cov.rds"))

  
#Other version for each group independently 
#path="/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Vcf_files/GWAS_files/"
#outpath="/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Assoc_studies_outputs/Popgen/"
#
#for(i in 1:2){
##    gbr_nc_genlight=gl.read.vcf(paste0(path,"aspat_clean_all_chr_SNP_filtered_2_20mis_Group",i,"_LD0.2.vcf.gz"),verbose=NULL)
#    
#    gbr_nc_genlight=gl.read.vcf(paste0(path,"aspat_clean_all_chr_SNP_filtered_2_20mis_Group",i,"_LD0.2_norelat.vcf.gz"),verbose=NULL)
#    
#    Nsites=length(gbr_nc_genlight$loc.names)
#    
#    cov=glPca(gbr_nc_genlight,parallel=T)
#    
#    saveRDS(cov,paste0(outpath,"aspat_clean_all_chr_SNP_filtered_2_20mis_Group",i,"LD0.2_MAF0.05.cov.rds"))
#}
#
# ##For global GEA dataset 
# #path="/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Vcf_files/GWAS_files/"
# #outpath="/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Assoc_studies_outputs/Popgen/"
# #
# #for(i in 1:2){
# ##    gbr_nc_genlight=gl.read.vcf(paste0(path,"aspat_clean_all_chr_SNP_filtered_2_20mis_Group",i,"_LD0.2.vcf.gz"),verbose=NULL)
# #    
# #    gbr_nc_genlight=gl.read.vcf(paste0(path,"aspat_clean_all_chr_SNP_filtered_2_20mis_Group",i,"_LD0.2_norelat.vcf.gz"),verbose=NULL)
# #    
# #    Nsites=length(gbr_nc_genlight$loc.names)
# #    
# #    cov=glPca(gbr_nc_genlight,parallel=T)
# #    
# #    saveRDS(cov,paste0(outpath,"aspat_clean_all_chr_SNP_filtered_2_20mis_Group",i,"LD0.2_MAF0.05.cov.rds"))
# #}
# 
# #Version on latest dataset 
# relat_thresholds=c("0.2","0.4")
# relat_thresholds=c("0.2")
# 
# path="/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Vcf_files/GWAS_files/Imputed_files/"
# 
# Group="1234"
# GQ="20"
# 
# for(r in relat_thresholds){
# 
#   vcf_file <- paste0(paste0(path,"aspat_clean_all_chr_SNP_filtered_2_GQ",GQ,"_0mis_imputed_maf0.05_maxgeno95_Group",Group,"_relat",r,"_LD0.2.vcf.gz"))
#   
#   #Load vcf file as genlight object 
#   group_genlight=gl.read.vcf(vcf_file,verbose=NULL)
#   
#   Nsites=length(group_genlight$loc.names)
#   
#   
#   #Genlight object details
#   print(group_genlight)
#   
#   #Number of SNPs
#   print(Nsites)
#   
#   #Number of missing genotypes 
#   sum(is.na(as.matrix(group_genlight)))
#   
#   #Compute covariance matrix (retain first 10 axes)
#   cov=glPca(group_genlight,parallel=T,nf=10)
#   
#   saveRDS(cov,paste0(path,"aspat_clean_all_chr_SNP_filtered_2_GQ",GQ,"_0mis_imputed_maf0.05_maxgeno95_Group",Group,"_relat",r,"_LD0.2.cov.rds"))
# 
# }
