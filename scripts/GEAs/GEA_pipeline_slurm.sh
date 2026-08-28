#!/bin/bash
#Execute file : sbatch /home/hdenis/Github/Aspat_Assoc_studies/scripts/GEAs/GEA_pipeline_slurm.sh

##SBATCH --clusters=dell_r740xd

### partition
##SBATCH --nodelist=pecnea-02
#SBATCH --partition=local

### JOB NAME
#SBATCH -J GEA

### WALLTIME
#SBATCH -t 3-00:00:00

#MEMORY
#SBATCH --mem=2G # RAM per job given in megabytes (M), gigabytes (G), or terabytes (T)


#Output and error directory
#SBATCH -o /home/hdenis/Slurm/gea_%A_%a.o   #Standard output 
#SBATCH -e /home/hdenis/Slurm/gea_%A_%a.e     # standard error

#SBATCH --nodes=1               # use 1 node
#SBATCH --ntasks-per-node=1     # use 1 for single and multi core jobs
#SBATCH --cpus-per-task=1		# number of cores per job

#SBATCH --array=1-100%1  	# job array 1-6%2      

### Ressources

# This job's working directory :
echo Working Directory is $SLURM_SUBMIT_DIR
export PBS_O_WORKDIR=$SLURM_SUBMIT_DIR

echo Running on host `hostname`
echo Time is `date`
echo Directory is `pwd`
echo NTASKS $SLURM_NTASKS

echo This job runs on the following processors :
##PBS_NODEFILE=`srun hostname`
PBS_NODEFILE=$SLURM_SUBMIT_DIR/node_list_$SLURM_JOB_ID.txt
printf '%s\n' `srun hostname` > $PBS_NODEFILE
export PBS_NODEFILE=$PBS_NODEFILE

###echo `cat $SLURM_JOB_NODELIST`
#`scontrol show hostnames $SLURM_JOB_NODELIST`

NPROCS=`wc -l < $PBS_NODEFILE`
NNODES=`uniq $PBS_NODEFILE | wc -l`
echo This job has allocated $NPROCS cpus
echo This job has allocated $NNODES servers


rm $PBS_NODEFILE

###############################################################################################
########### 1. Detect loci associated with environmental gradients using RDA ##################
###############################################################################################

#This script enables to run a GEA pipeline composed of several steps, all in one go in order to automatize the process in a faster and more convenient way. The script can be refined to be ran across multiple populations and parameters setting in an efficient way. 

#1.1 Perform genome scans based on RDA 

G=${SLURM_ARRAY_TASK_ID} #Group ID : to select appropriate genotype file
GQ=15 #Genotype quality filter
MISS=30 #Missingness filter before imputation
analysis="multivariate" #Type of RDA (multivariate/univariate)
vars="DHW_max" #Predictors considered in the RDA model, only relevant if type=="univariate"
vars="SST_mean"
vars="DHW_max,SST_mean"
axes=2 #Number of RDA axes retained to detect outlier loci 
filt="sp_bg_imputed_maf0.05_gf95" #Post-imputation filter information

#Rscript -e "rmarkdown::render('/home/hdenis/Github/Aspat_Assoc_studies/scripts/GEAs/RDA.Rmd', params = list(Group = '${G}', GQ = '${GQ}', MISS = '${MISS}', type = '${analysis}', vars = '${vars}',axes='${axes}',filt='${filt}'))"

#1.1.1 Dense SNP regions with many correlated SNPs cause issue in the RDA framework causing extreme SNP loadings. 
#To prevent this we first downsample the most dense SNP region prior to performing the analysis 
#filt="sp_bg_imputed_maf0.05_gf95_LD0.9"
#
#Rscript -e "rmarkdown::render('/home/hdenis/Github/Aspat_Assoc_studies/scripts/GEAs/RDA.Rmd', params = list(Group = '${G}', GQ = '${GQ}', MISS = '${MISS}', type = '${analysis}', vars = '${vars}',axes='${axes}',filt='${filt}'))"

#1.2 Perform a RDA with environmental permutations to generate a null distribution
#G=3
#filt="sp_bg_imputed_maf0.05_gf95_LD0.9"
#permut=${SLURM_ARRAY_TASK_ID}
#
#Rscript -e "rmarkdown::render('/home/hdenis/Github/Aspat_Assoc_studies/scripts/GEAs/RDA_permutation.Rmd', params = list(Group = '${G}', GQ = '${GQ}', MISS = '${MISS}', type = '${analysis}', vars = '${vars}',axes='${axes}',filt='${filt}',permutation='${permut}'))"

#1.3 As an alternative perform the GEA using univariate method Kendall Thau 
#Rscript -e "rmarkdown::render('/home/hdenis/Github/Aspat_Assoc_studies/scripts/GEAs/kendall_thau.Rmd', params = list(Group = '${G}', GQ = '${GQ}', MISS = '${MISS}', vars = '${vars}',filt='${filt}'))"

#Perform permutations with the Kendall thau method
#G=4
#permut=${SLURM_ARRAY_TASK_ID}
#Rscript -e "rmarkdown::render('/home/hdenis/Github/Aspat_Assoc_studies/scripts/GEAs/kendall_thau_permutation.Rmd', params = list(Group = '${G}', GQ = '${GQ}', MISS = '${MISS}', vars = '${vars}',filt='${filt}',permutation='${permut}'))"

###############################################################################################
########### 2. Aggregate SNP scores using the WZA method                     ##################
###############################################################################################

#Use the pvalues from the RDA to apply the WZA method (Booker 2023)
#We observe LD decays rapidly within each population (r2<0.2 within 1-2kb). Following autho's recommandation we compute windows scores based on a window size larger than LD decay (5kb) and compare the results to other window sizes (10 and 20 kb). 

#2.1 First we compute the WZA for the real data
#G=${SLURM_ARRAY_TASK_ID} #Group ID : to select appropriate genotype file
#GQ=15 #Genotype quality filter
#MISS=30 #Missingness filter before imputation
#analysis="multivariate" #Type of RDA (multivariate/univariate)
#filt="sp_bg_imputed_maf0.05_gf95_LD0.9" #Post-imputation filter information
#method="RDA"
#
#VCF="aspat_clean_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss_relat0.2_Group${G}_${filt}"
#
#RDA_OUTPUT="RDA_DHW_max_SST_mean_Group${G}_GQ${GQ}_${MISS}miss_${filt}_locus_pvalues.txt"
#
#WINDOW_SIZES=(5000 10000 20000)
#
#for SIZE in "${WINDOW_SIZES[@]}"; do
#  WZA_FILE="RDA_DHW_max_SST_mean_Group${G}_GQ${GQ}_${MISS}miss_${filt}_locus_pvalues_WZA_format_${SIZE}bp.csv"
#  
#  WZA_OUTPUT="RDA_DHW_max_SST_mean_Group${G}_GQ${GQ}_${MISS}miss_${filt}_WZA_${SIZE}bp.csv"
#
#  bash /home/hdenis/Github/Aspat_Assoc_studies/scripts/GEAs/WZA_slurm.sh \
#  $SIZE \
#  $VCF \
#  $WZA_FILE \
#  $RDA_OUTPUT \
#  $WZA_OUTPUT \
#  F \
#  $method
#  
#done


#2.2 Then we compute it for RDA based on environmental permutations
GQ=15 #Genotype quality filter
MISS=30 #Missingness filter before imputation
analysis="multivariate" #Type of RDA (multivariate/univariate)
filt="sp_bg_imputed_maf0.05_gf95_LD0.9" #Post-imputation filter information
method="RDA"

G=4
VCF="aspat_clean_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss_relat0.2_Group${G}_${filt}"

permut=${SLURM_ARRAY_TASK_ID}

RDA_OUTPUT="RDA_DHW_max_SST_mean_Group${G}_GQ${GQ}_${MISS}miss_${filt}_locus_pvalues_permut${permut}.txt"

WINDOW_SIZES=(5000 10000 20000)

for SIZE in "${WINDOW_SIZES[@]}"; do
  WZA_FILE="RDA_DHW_max_SST_mean_Group${G}_GQ${GQ}_${MISS}miss_${filt}_locus_pvalues_permut${permut}_WZA_format_${SIZE}bp.csv"
  
  WZA_OUTPUT="RDA_DHW_max_SST_mean_Group${G}_GQ${GQ}_${MISS}miss_${filt}_permut${permut}_WZA_${SIZE}bp.csv"

  bash /home/hdenis/Github/Aspat_Assoc_studies/scripts/GEAs/WZA_slurm.sh \
  $SIZE \
  $VCF \
  $WZA_FILE \
  $RDA_OUTPUT \
  $WZA_OUTPUT \
  T \
  $method
done

#2.3 Apply the WZA method to the output of Kendall thau correlation
#G=${SLURM_ARRAY_TASK_ID} #Group ID : to select appropriate genotype file
#GQ=15 #Genotype quality filter
#MISS=30 #Missingness filter before imputation
#filt="sp_bg_imputed_maf0.05_gf95" #Post-imputation filter information
#method="kendall"
#vars="DHW_max"
#vars="SST_mean"
#
#VCF="aspat_clean_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss_relat0.2_Group${G}_${filt}"
#
#KENDALL_OUTPUT="Kendall_thau_correlation_${vars}_Group${G}_GQ${GQ}_${MISS}miss_${filt}.txt"
#
#WINDOW_SIZES=(5000 10000 20000)
#
#for SIZE in "${WINDOW_SIZES[@]}"; do
#  WZA_FILE="Kendall_thau_correlation_${vars}_Group${G}_GQ${GQ}_${MISS}miss_${filt}_locus_pvalues_WZA_format_${SIZE}bp.csv"
#  
#  WZA_OUTPUT="Kendall_thau_correlation_${vars}_Group${G}_GQ${GQ}_${MISS}miss_${filt}_WZA_${SIZE}bp.csv"
#
#  bash /home/hdenis/Github/Aspat_Assoc_studies/scripts/GEAs/WZA_slurm.sh \
#  $SIZE \
#  $VCF \
#  $WZA_FILE \
#  $KENDALL_OUTPUT \
#  $WZA_OUTPUT \
#  "F" \
#  $method
#  
#done

#Same for permutations 
#G=4
#permut=${SLURM_ARRAY_TASK_ID}
#
#GQ=15 #Genotype quality filter
#MISS=30 #Missingness filter before imputation
#filt="sp_bg_imputed_maf0.05_gf95" #Post-imputation filter information
#method="kendall"
#vars="DHW_max"
#vars="SST_mean"
#
#VCF="aspat_clean_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss_relat0.2_Group${G}_${filt}"
#
#KENDALL_OUTPUT="Kendall_thau_correlation_${vars}_Group${G}_GQ${GQ}_${MISS}miss_${filt}_permut${permut}.txt"
#
#WINDOW_SIZES=(5000 10000 20000)
#
#for SIZE in "${WINDOW_SIZES[@]}"; do
#  WZA_FILE="Kendall_thau_correlation_${vars}_Group${G}_GQ${GQ}_${MISS}miss_${filt}_permut${permut}_locus_pvalues_WZA_format_${SIZE}bp.csv"
#  
#  WZA_OUTPUT="Kendall_thau_correlation_${vars}_Group${G}_GQ${GQ}_${MISS}miss_${filt}_WZA_permut${permut}_${SIZE}bp.csv"
#
#  bash /home/hdenis/Github/Aspat_Assoc_studies/scripts/GEAs/WZA_slurm.sh \
#  $SIZE \
#  $VCF \
#  $WZA_FILE \
#  $KENDALL_OUTPUT \
#  $WZA_OUTPUT \
#  "T" \
#  $method
#  
#done

############### OLD VERSION OF THE SCRIPT #################""


#1.Compute covariance matrix from vcf file (optional to add if already computed)
#Rscript /home/hdenis/Coral-Genomics/Analyses_Scripts/Compute_SNP_cov_matrix.R

#1.1 Run sensitivity analyses 
#cd $INDIR
#
#Rscript -e 'rmarkdown::render('/home/hdenis/Coral-Genomics/Scripts/Assoc_studies/RDA_sensitivity_analyses.Rmd', params = list(Group = '$G', relat = '$r', GQ='$GQ', type = '$t', vars = '$vars'))'


#2.1 Perform a Redundancy analysis 
#If t = 'RDA' a standard RDA analysis is performed (no neutral structure correction)
#If t = 'pRDA' a partial RDA analysis is performed, including host principal components as conditional variables
#INDIR='/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Assoc_studies_outputs/RDA/'
#cd $INDIR
#Rscript -e 'rmarkdown::render('/home/hdenis/Coral-Genomics/Scripts/Assoc_studies/RDA.Rmd', params = list(Group = '$G', relat = '$r', GQ='$GQ', type = '$t', vars = '$vars'))'

#2.2 Perform a Global pRDA model across populations 
#INDIR='/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Assoc_studies_outputs/RDA/'
#cd $INDIR
#G='1234'
#GQ=15 #Genotype quality filter
#r='0.2' #Max relatedness between individuals 
#t='pRDA' #Type of RDA model ran 
#vars='MMM_5km,DHW_avg_5km,SST_AR_5km,SSTmean_change_5km,DHW_max_5km,DHW_freq_sup8_5km,DHW_freq_sup4_5km,SSTmax_99th_percentile_5km' #Predictors considered in the RDA model 
#axes=2 #Number of RDA axes retained to detect outlier loci 

#Rscript -e 'rmarkdown::render('/home/hdenis/Coral-Genomics/Scripts/Assoc_studies/RDA_Global.Rmd', params = list(Group = '$G', relat = '$r', GQ='$GQ', type = '$t', vars = '$vars'))'



#2.2 Create p-values background distribution by running similar RDA models with randomly shuffled environmental values
#G=3
#INDEX=${SLURM_ARRAY_TASK_ID}
#r='0.2' #Max relatedness between individuals 
#t='RDA' #Type of RDA model ran 
#Rscript -e 'rmarkdown::render('/home/hdenis/Coral-Genomics/Scripts/Assoc_studies/RDA_permutation.Rmd', params = list(Group = '$G', relat = '$r', GQ='$GQ', type = '$t', vars = '$vars', axes = '$axes',replicate = '$INDEX'))'

#Create background pvalues distribution using global dataset 
#INDEX=${SLURM_ARRAY_TASK_ID}
#G='1234'
#GQ=15 #Genotype quality filter
#r='0.2' #Max relatedness between individuals 
#t='pRDA' #Type of RDA model ran 
#Rscript -e 'rmarkdown::render('/home/hdenis/Coral-Genomics/Scripts/Assoc_studies/RDA_permutation_Global.Rmd', params = list(Group = '$G', relat = '$r', GQ='$GQ', type = '$t', vars = '$vars', axes = '$axes',replicate = '$INDEX'))'









#Same for the MMMonly RDA
#OUTDIR='/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Assoc_studies_outputs/WZA/'
#INDIR='/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Assoc_studies_outputs/RDA/'
#INFILE='${INDIR}RDA_locus_pvalues_Group${G}_GQ${GQ}_relat${r}_${t}_MMMonly.txt'
#
#WINDOW_SIZES=(5000 10000 20000 30000 40000 50000)
#WINDOW_SIZES=(20000)
#for SIZE in '${WINDOW_SIZES[@]}'; do
#  OUTFILE='${INDIR}RDA_locus_pvalues_Group${G}_GQ${GQ}_relat${r}_${t}_MMMonly_WZA_format_${SIZE}bp.csv'
#  OUTFILE_SHIFTED='${INDIR}RDA_locus_pvalues_Group${G}_GQ${GQ}_relat${r}_${t}_MMMonly_WZA_format_${SIZE}bp_shifted10kb.csv'
#  WZA_OUTPUT='${OUTDIR}RDA_Group${G}_GQ${GQ}_relat${r}_${t}_MMMonly_WZA_${SIZE}bp.csv'
#  WZA_OUTPUT_SHIFTED='${OUTDIR}RDA_Group${G}_GQ${GQ}_relat${r}_${t}_MMMonly_WZA_${SIZE}bp_shifted10kb.csv'
#  source /home/hdenis/Coral-Genomics/Scripts/Assoc_studies/WZA.sh
#done

#3.2 Apply the WZA to the permuted datasets 
#G=3
#GQ=15
#r='0.2' #Max relatedness between individuals 
#t='RDA_MMMonly'
##t='RDA'
#INDEX=${SLURM_ARRAY_TASK_ID}
#OUTDIR='/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Assoc_studies_outputs/WZA/Permuted_datasets_WZA/'
#INDIR='/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Assoc_studies_outputs/RDA/Permuted_datasets/'
#INFILE='${INDIR}RDA_locus_pvalues_Group${G}_GQ${GQ}_relat${r}_${t}_envpermuted_${INDEX}.txt'
#
##WINDOW_SIZES=(2000 5000 10000 20000 50000)
#WINDOW_SIZES=(20000)
#for SIZE in '${WINDOW_SIZES[@]}'; do
#  OUTFILE='${INDIR}RDA_locus_pvalues_Group${G}_GQ${GQ}_relat${r}_${t}_envpermuted_${INDEX}_WZA_format_${SIZE}bp.csv'
#  OUTFILE_SHIFTED='${INDIR}RDA_locus_pvalues_Group${G}_GQ${GQ}_relat${r}_${t}_envpermuted_${INDEX}_WZA_format_${SIZE}bp_shifted10kb.csv'
#  WZA_OUTPUT='${OUTDIR}RDA_Group${G}_GQ${GQ}_relat${r}_${t}_envpermuted_${INDEX}_WZA_${SIZE}bp.csv'
#  WZA_OUTPUT_SHIFTED='${OUTDIR}RDA_Group${G}_GQ${GQ}_relat${r}_${t}_envpermuted_${INDEX}_WZA_${SIZE}bp_shifted10kb.csv'
#  
#  source /home/hdenis/Coral-Genomics/Scripts/Assoc_studies/WZA.sh
#done
#

##Same for MMM only
#INDEX=${SLURM_ARRAY_TASK_ID}
#OUTDIR='/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Assoc_studies_outputs/WZA/Permuted_datasets_WZA/'
#INDIR='/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Assoc_studies_outputs/RDA/Permuted_datasets/'
#INFILE='${INDIR}RDA_locus_pvalues_Group${G}_GQ${GQ}_relat${r}_${t}_MMMonly_envpermuted_${INDEX}.txt'
#
#WINDOW_SIZES=(5000 10000 20000 30000 40000 50000)
#WINDOW_SIZES=(20000)
#for SIZE in '${WINDOW_SIZES[@]}'; do
#  OUTFILE='${INDIR}RDA_locus_pvalues_Group${G}_GQ${GQ}_relat${r}_${t}_MMMonly_envpermuted_${INDEX}_WZA_format_${SIZE}bp.csv'
#  OUTFILE_SHIFTED='${INDIR}RDA_locus_pvalues_Group${G}_GQ${GQ}_relat${r}_${t}_MMMonly_envpermuted_${INDEX}_WZA_format_${SIZE}bp_shifted10kb.csv'
#  WZA_OUTPUT='${OUTDIR}RDA_Group${G}_GQ${GQ}_relat${r}_${t}_MMMonly_envpermuted_${INDEX}_WZA_${SIZE}bp.csv'
#  WZA_OUTPUT_SHIFTED='${OUTDIR}RDA_Group${G}_GQ${GQ}_relat${r}_${t}_MMMonly_envpermuted_${INDEX}_WZA_${SIZE}bp_shifted10kb.csv'
#  
#  source /home/hdenis/Coral-Genomics/Scripts/Assoc_studies/WZA.sh
##  if [ ! -f '$WZA_OUTPUT_SHIFTED' ]; then
##  echo 'File does not exist: $WZA_OUTPUT_SHIFTED'
##    
##  else
##    echo 'File exists: $WZA_OUTPUT_SHIFTED'
##  fi
#done

#3.3 Create genomic permutations of the WZA method
#For this approach individual SNPs are randomly assigned to each of the window
#G=1
#INDEX=${SLURM_ARRAY_TASK_ID}
#OUTDIR='/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Assoc_studies_outputs/WZA/RDA_permuted_WZA/'
#INDIR='/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Assoc_studies_outputs/RDA/'
#
#WINDOW_SIZES=(2000 5000 10000 20000 50000)
#for SIZE in '${WINDOW_SIZES[@]}'; do
#  INFILE='${INDIR}RDA_locus_pvalues_Group${G}_GQ${GQ}_relat${r}_${t}_WZA_format_${SIZE}bp.csv'
#  OUTFILE='${INDIR}Genomic_permutations/RDA_locus_pvalues_Group${G}_GQ${GQ}_relat${r}_${t}_genomicpermuted_${INDEX}_WZA_format_${SIZE}bp.csv'
#  WZA_OUTPUT='${OUTDIR}RDA_Group${G}_GQ${GQ}_relat${r}_${t}_genomicpermuted_${INDEX}_WZA_${SIZE}bp.csv'
#  source /home/hdenis/Coral-Genomics/Scripts/Assoc_studies/WZA_genomic_permutations.sh
#done



#4. Apply the PicMin method to test for signals of repeated adaptation
#N=3
#WINDOW_SIZES=(5000 10000 20000 30000 40000 50000)
#for SIZE in '${WINDOW_SIZES[@]}'; do
#  FILE='RDA_Group${G}_GQ${GQ}_relat${r}_${t}_WZA_${SIZE}bp.csv'
#  OUTFILE='Group134_results_${N}lineages_relat${r}_GQ${GQ}_window_${SIZE}bp'
#  Rscript -e 'rmarkdown::render('/home/hdenis/Coral-Genomics/Scripts/Assoc_studies/PicMin.Rmd', params = list(size = '$SIZE', r = '$r', GQ='$GQ', type = '$t', file = '$FILE', outfile= '$OUTFILE'))'
#done

#4.1 Apply PicMin to permuted datasets 
#10 random environmental permutations for all sample sizes 

#5. Visualize the results using the GEA_plots.Rmd script


#5. Grep specific SNPs and genotypes in specific windows of interest based on GEA findings 
#Here we will get 
#1/ top SNPs showing signals of association within each population
#2/ SNps in regions showing signals of repeated adapation among populations
#Note that extracting genotype data is faster using bcftools on vcf file than from .raw files 
#INDIR='/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Vcf_files/GWAS_files/Imputed_files/'
#OUTDIR='/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Assoc_studies_outputs/PicMin/'
#
##5.1. Select top SNPs
#INDIR='/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Vcf_files/GWAS_files/Imputed_files/'
#OUTDIR='/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Assoc_studies_outputs/RDA/'
#GQ=15 #Genotype quality filter
#r='0.2' #Max relatedness between individuals 
#t='RDA'
#G=${SLURM_ARRAY_TASK_ID}
#OUTPUT_FILE='${OUTDIR}RDA_top10_kSNPs_genotypes_Group${G}_GQ${GQ}_relat${r}.txt'
#
#awk 'NR > 1 {start = $9 - 1; print 'scaffold_' $8 '\t' start '\t' $9}' '${OUTDIR}RDA_top10k_SNPs_Group${G}_GQ${GQ}_relat${r}.txt' > regions${G}.bed
#
#INFILE='${INDIR}aspat_clean_all_chr_SNP_filtered_2_GQ${GQ}_0mis_imputed_maf0.05_maxgeno95_Group${G}_relat${r}.vcf.gz'
#tabix $INFILE 
#
#bcftools query -R regions${G}.bed -f '[%CHROM\t%POS\t%SAMPLE\t%GT\n]' $INFILE > $OUTPUT_FILE
#
#rm regions${G}.bed





##5.2. Select SNPs within repeated windows 
#SIZE=10000
#awk 'NR > 1 {print $6 '\t' $7 '\t' $8}' '${OUTDIR}PicMin_RDA_WZA_top_Windows_Group134_GQ15_relat0.2_RDA_${SIZE}bp_BH.txt' > regions${G}.bed
#OUTPUT_FILE='${OUTDIR}PicMin_top_SNPs_genotypes_subset_Group${G}_relat${r}_${t}_${SIZE}bp_BH.txt'
#INFILE='${INDIR}aspat_clean_all_chr_SNP_filtered_2_GQ${GQ}_0mis_imputed_maf0.05_Group${G}_relat${r}.vcf.gz'
#
#bcftools query -R regions${G}.bed -f '[%CHROM\t%POS\t%SAMPLE\t%GT\n]' $INFILE > $OUTPUT_FILE
#
#rm regions${G}.bed
#
#aspat_clean_all_chr_SNP_filtered_2_GQ15_0mis_imputed_maf0.05_Group2_relat0.2.vcf.gz

#5.3 Get MAF value from candidate SNPs
#INDIR='/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Vcf_files/GWAS_files/Imputed_files/'
#OUTDIR='/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Assoc_studies_outputs/RDA/'
#GQ=15 #Genotype quality filter
#r='0.2' #Max relatedness between individuals 
#t='RDA'
#G=4
#G2=3
#
#plink --vcf '${INDIR}aspat_clean_all_chr_SNP_filtered_2_GQ${GQ}_0mis_imputed_nomaf_Group${G}.vcf.gz' --keep '${INDIR}aspat_clean_filtered2_Group${G}_relat${r}_plinkformat.filelist.txt' --allow-extra-chr --freq --out '${INDIR}aspat_clean_all_chr_SNP_filtered_2_GQ${GQ}_0mis_imputed_nomaf_Group${G}_relat${r}' --const-fid --set-missing-var-ids @:#[Aspat]
#
#G_LIST=(1 3 4)
#G2_LIST=(1 2 3 4)
#
#for G in '${G_LIST[@]}'; do
#  for G2 in '${G2_LIST[@]}'; do
#      echo 'Running for G=$G vs G2=$G2'
#      OUTPUT_FILE='${OUTDIR}Candidates_MAF/Significant_SNPs_Group${G}_GQ${GQ}_relat${r}_RDA_MMMonly_q0.01_freq_Group${G2}.txt'
#
#      awk -F',' '{sub(/_[^_]*$/, '', $3); print $3}' '${OUTDIR}Significant_SNPs_Group${G}_GQ${GQ}_relat${r}_RDA_MMMonly_q0.01.csv' > locus.txt
#
#      cat '${INDIR}aspat_clean_all_chr_SNP_filtered_2_GQ${GQ}_0mis_imputed_nomaf_Group${G2}_relat${r}.frq" | grep -F -f locus.txt > $OUTPUT_FILE
#      
#  done
#done

