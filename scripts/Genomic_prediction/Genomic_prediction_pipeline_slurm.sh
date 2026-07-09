#!/bin/bash
#Execute file : sbatch /home/hdenis/Github/Aspat_Assoc_studies/scripts/Genomic_prediction/Genomic_prediction_pipeline_slurm.sh

##SBATCH --clusters=dell_r740xd

### partition
##SBATCH --nodelist=pecnea-02
#SBATCH --partition=local

### JOB NAME
#SBATCH -J GP

### WALLTIME
#SBATCH -t 3-00:00:00

#MEMORY
#SBATCH --mem=5G # RAM per job given in megabytes (M), gigabytes (G), or terabytes (T)


#Output and error directory
#SBATCH -o /home/hdenis/Slurm/gp_%A_%a.o   #Standard output 
#SBATCH -e /home/hdenis/Slurm/gp_%A_%a.e     # standard error

#SBATCH --nodes=1               # use 1 node
#SBATCH --ntasks-per-node=1     # use 1 for single and multi core jobs
#SBATCH --cpus-per-task=1		# number of cores per job

#SBATCH --array=1-20%3  	# job array 1-6%2      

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
########### 1. Perform Genomic prediction using rrBLUP                         ################
###############################################################################################

#REFDIR="/home/hdenis/Github/Aspat_Assoc_studies/data/Ref_genomes/"
#REF="Amil_scaffolds_final_v3"
#
#INDIR="/nvme/bio/data_hdenis/Genomic_prediction/Geno_pheno_data/"
#OUTDIR="/home/hdenis/Github/Aspat_Assoc_studies/results/gwas/"
#COVAR_DIR="/home/hdenis/Github/Aspat_Assoc_studies/data/GWAS_covariates/"
#
#G=3
#INDEX=${SLURM_ARRAY_TASK_ID}
#
#MISS=30
#GQ=20
#FILT="_relat0.2"
#
#TRAIT="Chlorophyll"
#METRIC="ED25_raw"
##METRIC="6C_BLUE"
#
#
##TRAIT="In_situ_MIG"
##METRIC="raw"
#
##TRAIT="In_situ_mortality"
##METRIC="binary"
#
#INPUT_FILE_HWE="aspat_clean_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_sp_bg_imputed_maf0.05_gf95_hwe1e10_${TRAIT}_${METRIC}"
#
##1. Convert bim,fam,bed files to raw format to import in R 
#plink --bfile "${INDIR}${INPUT_FILE_HWE}" --allow-extra-chr --recode A --const-fid --out "${INDIR}${INPUT_FILE_HWE}"
#
#rm "${INDIR}${INPUT_FILE_HWE}.nosex"
#rm "${INDIR}${INPUT_FILE_HWE}.log"
#
##2. Perform prediction using rrBLUP
#K=5 #Number of K-fold cross validation 
#
#TRAIT_METRIC="${TRAIT}_${METRIC}"
#
##2.1 Fit one model with only the random effect of phenotypes 
#MODEL="geno"
#COVAR="locationID"
#Rscript -e "rmarkdown::render('/home/hdenis/Github/Aspat_Assoc_studies/scripts/Genomic_prediction/rrBLUP.Rmd', params = list(trait_metric = '$TRAIT_METRIC',GQ='$GQ', index= '$INDEX',fold='$K',Group='Group$G',model='$MODEL',covar='$COVAR'))"
#
##2.1 Fit one model with random effect of phenotypes + Reef site as fixed effect 
##MODEL="geno_covar"
##COVAR="locationID"
##Rscript -e "rmarkdown::render('/home/hdenis/Github/Aspat_Assoc_studies/scripts/Genomic_prediction/rrBLUP.Rmd', params = list(trait_metric = '$TRAIT_METRIC',GQ='$GQ', index= '$INDEX',fold='$K',Group='Group$G',model='$MODEL',covar='$COVAR'))"
#
##2.3 Fit models including only fixed effect covariates of increasing complexity
#MODEL="env"
#COVAR="locationID"
#Rscript -e "rmarkdown::render('/home/hdenis/Github/Aspat_Assoc_studies/scripts/Genomic_prediction/rrBLUP.Rmd', params = list(trait_metric = '$TRAIT_METRIC',GQ='$GQ', index= '$INDEX',fold='$K',Group='Group$G',model='$MODEL',covar='$COVAR'))"
#
##2.4 Fit full covariate model + GEBV
#
#if [ "$TRAIT_METRIC" == "Chlorophyll_ED25_raw" ]; then
#  MODEL="geno_covar"
#  COVAR="Env_PC1+Env_PC2+Depth_corrected+DHW_collection+Symb_PCo2+Symb_PCo3"
#  Rscript -e "rmarkdown::render('/home/hdenis/Github/Aspat_Assoc_studies/scripts/Genomic_prediction/rrBLUP.Rmd', params = list(trait_metric = '$TRAIT_METRIC',GQ='$GQ', index= '$INDEX',fold='$K',Group='Group$G',model='$MODEL',covar='$COVAR'))"
#  
#elif [ "$TRAIT_METRIC" == "In_situ_MIG_raw" ]; then
#  MODEL="geno_covar"
#  COVAR="SST_peak_before_survey+DHW_peak_before_survey+Env_PC1+Env_PC2+Depth_corrected+Symb_PCo2+Symb_PCo3"
#  Rscript -e "rmarkdown::render('/home/hdenis/Github/Aspat_Assoc_studies/scripts/Genomic_prediction/rrBLUP.Rmd', params = list(trait_metric = '$TRAIT_METRIC',GQ='$GQ', index= '$INDEX',fold='$K',Group='Group$G',model='$MODEL',covar='$COVAR'))"
#
#fi



###############################################################################################
########### 2. Perform Genomic prediction using BGLR for binary traits         ################
###############################################################################################


REFDIR="/home/hdenis/Github/Aspat_Assoc_studies/data/Ref_genomes/"
REF="Amil_scaffolds_final_v3"

INDIR="/nvme/bio/data_hdenis/Genomic_prediction/Geno_pheno_data/"
OUTDIR="/home/hdenis/Github/Aspat_Assoc_studies/results/gwas/"
COVAR_DIR="/home/hdenis/Github/Aspat_Assoc_studies/data/GWAS_covariates/"

G=1
INDEX=${SLURM_ARRAY_TASK_ID}

MISS=30
GQ=20
FILT="_relat0.2"

TRAIT="In_situ_mortality"
METRIC="binary"

INPUT_FILE_HWE="aspat_clean_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_sp_bg_imputed_maf0.05_gf95_hwe1e10_${TRAIT}_${METRIC}"

#1. Convert bim,fam,bed files to raw format to import in R 
plink --bfile "${INDIR}${INPUT_FILE_HWE}" --allow-extra-chr --recode A --const-fid --out "${INDIR}${INPUT_FILE_HWE}"

rm "${INDIR}${INPUT_FILE_HWE}.nosex"
rm "${INDIR}${INPUT_FILE_HWE}.log"

#2. Perform prediction using rrBLUP
K=5 #Number of K-fold cross validation 

TRAIT_METRIC="${TRAIT}_${METRIC}"

#2.1 Fit one model with only the random effect of phenotypes 
MODEL="geno"
COVAR="locationID"
Rscript -e "rmarkdown::render('/home/hdenis/Github/Aspat_Assoc_studies/scripts/Genomic_prediction/BGLR.Rmd', params = list(trait_metric = '$TRAIT_METRIC',GQ='$GQ', index= '$INDEX',fold='$K',Group='Group$G',model='$MODEL',covar='$COVAR'))"

#2.1 Fit one model with random effect of phenotypes + Reef site as fixed effect 
#MODEL="geno_covar"
#COVAR="locationID"
#Rscript -e "rmarkdown::render('/home/hdenis/Github/Aspat_Assoc_studies/scripts/Genomic_prediction/BGLR.Rmd', params = list(trait_metric = '$TRAIT_METRIC',GQ='$GQ', index= '$INDEX',fold='$K',Group='Group$G',model='$MODEL',covar='$COVAR'))"

#2.3 Fit models including only fixed effect covariates of increasing complexity
MODEL="env"
COVAR="locationID"
Rscript -e "rmarkdown::render('/home/hdenis/Github/Aspat_Assoc_studies/scripts/Genomic_prediction/BGLR.Rmd', params = list(trait_metric = '$TRAIT_METRIC',GQ='$GQ', index= '$INDEX',fold='$K',Group='Group$G',model='$MODEL',covar='$COVAR'))"

#2.4 Fit full covariate model + GEBV
MODEL="geno_covar"
COVAR="SST_peak+DHW_peak+Env_PC1+Env_PC2+Depth_corrected+Symb_PCo2+Symb_PCo3"
Rscript -e "rmarkdown::render('/home/hdenis/Github/Aspat_Assoc_studies/scripts/Genomic_prediction/BGLR.Rmd', params = list(trait_metric = '$TRAIT_METRIC',GQ='$GQ', index= '$INDEX',fold='$K',Group='Group$G',model='$MODEL',covar='$COVAR'))"




