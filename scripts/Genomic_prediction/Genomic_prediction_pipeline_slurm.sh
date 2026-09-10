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
#SBATCH --mem=15G # RAM per job given in megabytes (M), gigabytes (G), or terabytes (T)


#Output and error directory
#SBATCH -o /home/hdenis/Slurm/gp_%A_%a.o   #Standard output 
#SBATCH -e /home/hdenis/Slurm/gp_%A_%a.e     # standard error

#SBATCH --nodes=1               # use 1 node
#SBATCH --ntasks-per-node=1     # use 1 for single and multi core jobs
#SBATCH --cpus-per-task=1		# number of cores per job

#SBATCH --array=1-20%2	# job array 1-6%2      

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
#G=1
#INDEX=${SLURM_ARRAY_TASK_ID}
#
#MISS=30
#GQ=15
#FILT="_relat0.2"
#
#TRAIT="Chlorophyll"
#METRIC="ED25_raw"
##METRIC="6C_BLUE"
#
#TRAIT="In_situ_MIG"
#METRIC="raw"
#
##TRAIT="In_situ_mortality"
##METRIC="binary"
#
#INPUT_FILE_HWE="aspat_clean_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_sp_bg_imputed_maf0.05_gf95_hwe1e10_${TRAIT}_${METRIC}"
#
##1. Convert bim,fam,bed files to raw format to import in R 
##plink --bfile "${INDIR}${INPUT_FILE_HWE}" --allow-extra-chr --recode A --const-fid --out "${INDIR}${INPUT_FILE_HWE}"
##
##rm "${INDIR}${INPUT_FILE_HWE}.nosex"
##rm "${INDIR}${INPUT_FILE_HWE}.log"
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
#MODEL="geno_covar"
#COVAR="locationID"
#Rscript -e "rmarkdown::render('/home/hdenis/Github/Aspat_Assoc_studies/scripts/Genomic_prediction/rrBLUP.Rmd', params = list(trait_metric = '$TRAIT_METRIC',GQ='$GQ', index= '$INDEX',fold='$K',Group='Group$G',model='$MODEL',covar='$COVAR'))"
#
##2.3 Fit models including only fixed effect covariates of increasing complexity + all covariates and GEBV 
#if [ "$TRAIT_METRIC" == "Chlorophyll_ED25_raw" ]; then
#  MODEL="env"
#  COVAR="Env_PC1+Env_PC2+Depth_corrected+DHW_collection+Symb_PCo2+Symb_PCo3"
#  Rscript -e "rmarkdown::render('/home/hdenis/Github/Aspat_Assoc_studies/scripts/Genomic_prediction/rrBLUP.Rmd', params = list(trait_metric = '$TRAIT_METRIC',GQ='$GQ', index= '$INDEX',fold='$K',Group='Group$G',model='$MODEL',covar='$COVAR'))"
#  
#elif [ "$TRAIT_METRIC" == "In_situ_MIG_raw" ]; then
#  MODEL="env"
#  COVAR="SST_peak_before_survey+DHW_peak_before_survey+Env_PC1+Env_PC2+Depth_corrected+Symb_PCo2+Symb_PCo3"
#  Rscript -e "rmarkdown::render('/home/hdenis/Github/Aspat_Assoc_studies/scripts/Genomic_prediction/rrBLUP.Rmd', params = list(trait_metric = '$TRAIT_METRIC',GQ='$GQ', index= '$INDEX',fold='$K',Group='Group$G',model='$MODEL',covar='$COVAR'))"
#
#fi



###############################################################################################
########### 2. Perform Genomic prediction using BGLR for binary traits         ################
###############################################################################################


#REFDIR="/home/hdenis/Github/Aspat_Assoc_studies/data/Ref_genomes/"
#REF="Amil_scaffolds_final_v3"
#
#INDIR="/nvme/bio/data_hdenis/Genomic_prediction/Geno_pheno_data/"
#OUTDIR="/home/hdenis/Github/Aspat_Assoc_studies/results/gwas/"
#COVAR_DIR="/home/hdenis/Github/Aspat_Assoc_studies/data/GWAS_covariates/"
#
#G=1
#INDEX=${SLURM_ARRAY_TASK_ID}
#
#MISS=30
#GQ=20
#FILT="_relat0.2"
#
#TRAIT="In_situ_mortality"
#METRIC="binary"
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
#Rscript -e "rmarkdown::render('/home/hdenis/Github/Aspat_Assoc_studies/scripts/Genomic_prediction/BGLR.Rmd', params = list(trait_metric = '$TRAIT_METRIC',GQ='$GQ', index= '$INDEX',fold='$K',Group='Group$G',model='$MODEL',covar='$COVAR'))"
#
##2.1 Fit one model with random effect of phenotypes + Reef site as fixed effect 
##MODEL="geno_covar"
##COVAR="locationID"
##Rscript -e "rmarkdown::render('/home/hdenis/Github/Aspat_Assoc_studies/scripts/Genomic_prediction/BGLR.Rmd', params = list(trait_metric = '$TRAIT_METRIC',GQ='$GQ', index= '$INDEX',fold='$K',Group='Group$G',model='$MODEL',covar='$COVAR'))"
#
##2.3 Fit models including only fixed effect covariates of increasing complexity
#MODEL="env"
#COVAR="locationID"
#Rscript -e "rmarkdown::render('/home/hdenis/Github/Aspat_Assoc_studies/scripts/Genomic_prediction/BGLR.Rmd', params = list(trait_metric = '$TRAIT_METRIC',GQ='$GQ', index= '$INDEX',fold='$K',Group='Group$G',model='$MODEL',covar='$COVAR'))"
#
##2.4 Fit full covariate model + GEBV
#MODEL="geno_covar"
#COVAR="SST_peak+DHW_peak+Env_PC1+Env_PC2+Depth_corrected+Symb_PCo2+Symb_PCo3"
#Rscript -e "rmarkdown::render('/home/hdenis/Github/Aspat_Assoc_studies/scripts/Genomic_prediction/BGLR.Rmd', params = list(trait_metric = '$TRAIT_METRIC',GQ='$GQ', index= '$INDEX',fold='$K',Group='Group$G',model='$MODEL',covar='$COVAR'))"


###############################################################################################
########### 3. Perform Genomic prediction using Polygenic Risk Scores (PRS)    ################
###############################################################################################

#REFDIR="/home/hdenis/Github/Aspat_Assoc_studies/data/Ref_genomes/"
#REF="Amil_scaffolds_final_v3"
#
#INDIR="/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Assoc_studies_clean_data/Geno_pheno_data/"
#OUTDIR="/home/hdenis/Github/Aspat_Assoc_studies/results/genomic_prediction/PRS/"
#COVAR_DIR="/home/hdenis/Github/Aspat_Assoc_studies/data/GWAS_covariates/"
#GEMMA_DIR="/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Assoc_studies_clean_data/GEMMA_data/PRS/"
#
#G=3
#
#INDEX=${SLURM_ARRAY_TASK_ID} #Index running from 1 to 20 
#
#MISS=30
#GQ=15
#FILT="_relat0.2"
#
#TRAIT="Chlorophyll"
#METRIC="ED25_raw"
#
###TRAIT="In_situ_MIG"
###METRIC="raw"
###
###TRAIT="In_situ_mortality"
###METRIC="binary"
#
#INPUT_FILE_HWE="aspat_clean_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_sp_bg_imputed_maf0.05_gf95_hwe1e10_${TRAIT}_${METRIC}"
#
#K=5 #Number of K-fold cross validation 
#
#TRAIT_METRIC="${TRAIT}_${METRIC}"
#
##Important to save train/tests dataset for each 5-fold cross validation to ensure models of increasing complexity can be built on the same sets of samples
#
##3.1 Split dataset in train/test using 20 x 5-fold cross validation
#
## Randomly assign individuals with non-missing phenotype to 5 folds
#awk '$6 != -9 {print NR, $1, $2}' "${INDIR}${INPUT_FILE_HWE}.fam" | shuf |
#awk '{print $1, $2, $3, (NR-1)%5+1}' \
#> "${OUTDIR}/gwas/Group${G}_${TRAIT_METRIC}_folds_${INDEX}.txt"
#
## Create train/test lists #Replace here by 1-5
#for FOLD in {1..5}; do
#
#    # Test = current fold
#    awk -v f=$FOLD '$4 == f {print $2, $3}' \
#    "${OUTDIR}/gwas/Group${G}_${TRAIT_METRIC}_folds_${INDEX}.txt" \
#    > "${OUTDIR}/gwas/Group${G}_${TRAIT_METRIC}_${INDEX}_test_fold${FOLD}.txt"
#
#    # Train = all other folds
#    awk -v f=$FOLD '$4 != f {print $2, $3}' \
#    "${OUTDIR}/gwas/Group${G}_${TRAIT_METRIC}_folds_${INDEX}.txt" \
#    > "${OUTDIR}/gwas/Group${G}_${TRAIT_METRIC}_${INDEX}_train_fold${FOLD}.txt"
#        
#    #Subset original dataset into train/test datasets 
#    INPUT_FILE_HWE_train="${INPUT_FILE_HWE}_${INDEX}_train_fold${FOLD}"
#    INPUT_FILE_HWE_test="${INPUT_FILE_HWE}_${INDEX}_test_fold${FOLD}"
#    
#    plink \
#    --bfile "${INDIR}${INPUT_FILE_HWE}" \
#    --keep "${OUTDIR}/gwas/Group${G}_${TRAIT_METRIC}_${INDEX}_train_fold${FOLD}.txt" \
#    --make-bed \
#    --out "${INDIR}${INPUT_FILE_HWE_train}" \
#    --allow-extra-chr \
#    --const-fid \
#    --keep-allele-order
#    
#    plink \
#    --bfile "${INDIR}${INPUT_FILE_HWE}" \
#    --keep "${OUTDIR}/gwas/Group${G}_${TRAIT_METRIC}_${INDEX}_test_fold${FOLD}.txt" \
#    --make-bed \
#    --out "${INDIR}${INPUT_FILE_HWE_test}" \
#    --allow-extra-chr \
#    --const-fid \
#    --keep-allele-order
#    
#    
#    rm "${INDIR}${INPUT_FILE_HWE_train}.nosex"
#    rm "${INDIR}${INPUT_FILE_HWE_train}.log"
#    
#    #Get original indices in .fam file fotr training individuals
#    awk -v f=$FOLD '$4 != f {print $1}' \
#    "${OUTDIR}/gwas/Group${G}_${TRAIT_METRIC}_folds_${INDEX}.txt" \
#    > "${OUTDIR}/gwas/Group${G}_${TRAIT_METRIC}_${INDEX}_train_indices_fold${FOLD}.txt"
#    
#    
#    #3.2 Perform the GWAS using each train dataset
#    MODEL="lmm_covar"
#    
#    if [ "$TRAIT" == "In_situ_mortality" ]; then
#        COVAR_FILE="${TRAIT}_${METRIC}_Group${G}_Depth_SST_peak_Symb_PCo2_Symb_PCo3_GEMMA.txt"
#        COVAR_SHORT="Depth_SST_peak_Symb_PCo2_Symb_PCo3"
#    
#    elif [ "$TRAIT" == "In_situ_MIG_raw" ]; then
#        COVAR_FILE="${TRAIT}_${METRIC}_Group${G}_Depth_Symb_PCo2_Symb_PCo3_GEMMA.txt"
#        COVAR_SHORT="Depth_Symb_PCo2_Symb_PCo3"
#    
#    else
#        COVAR_FILE="${TRAIT}_${METRIC}_Group${G}_Symb_PCo2_Symb_PCo3_locationID_GEMMA.txt"
#        COVAR_SHORT="Symb_PCo2_Symb_PCo3_locationID"
#    fi
#    
#    #Subset GEMMA covariate file using train indices
#    COVAR_TRAIN="${COVAR_FILE%.txt}_${INDEX}_train_fold${FOLD}.txt"
#    
#    awk 'NR==FNR {keep[$1]=1; next} keep[FNR]' \
#    "${OUTDIR}/gwas/Group${G}_${TRAIT_METRIC}_${INDEX}_train_indices_fold${FOLD}.txt" \
#    "${COVAR_DIR}${COVAR_FILE}" \
#    > "${OUTDIR}gwas/${COVAR_TRAIN}"
#    
#    #Perform GWAS on train dataset 
#    bash /home/hdenis/Github/Aspat_Assoc_studies/scripts/GWAS/GEMMA.sh \
#      "$TRAIT" \
#      "$METRIC" \
#      "${INPUT_FILE_HWE_train}" \
#      "${OUTDIR}gwas/${COVAR_TRAIN}" \
#      "$MODEL"
#      
#    GWAS_OUTPUT="/home/hdenis/Github/Aspat_Assoc_studies/results/gwas/${INPUT_FILE_HWE_train}_${MODEL}_${COVAR_SHORT}_GEMMA_${INDEX}_train_fold${FOLD}.txt.assoc.txt"
#      
#    #Prepare GEMMA output for clumping (SNP_ID and p_wald)
#    awk 'BEGIN{OFS="\t"} NR==1 {print "SNP","P"; next} {print $2,$12}' \
#    "${GWAS_OUTPUT}" \
#    > ${OUTDIR}/gwas/Group${G}_${TRAIT_METRIC}_${INDEX}_train_fold${FOLD}_clump.txt  
#    
#    #3.3 Perform LD cluming on GWAS results
#    plink \
#    --bfile "${INDIR}${INPUT_FILE_HWE_train}" \
#    --clump ${OUTDIR}/gwas/Group${G}_${TRAIT_METRIC}_${INDEX}_train_fold${FOLD}_clump.txt \
#    --allow-extra-chr \
#    --const-fid \
#    --clump-p1 1 \
#    --clump-p2 1 \
#    --clump-r2 0.5 \
#    --clump-kb 25 \
#    --clump-snp-field SNP \
#    --clump-field P \
#    --out ${OUTDIR}/gwas/Group${G}_${TRAIT_METRIC}_${INDEX}_train_fold${FOLD}_GWAS
#    
#    #Get indexed SNPs from the clumping
#    awk 'NR > 1 {print $3}' "${OUTDIR}/gwas/Group${G}_${TRAIT_METRIC}_${INDEX}_train_fold${FOLD}_GWAS.clumped" \
#    > "${OUTDIR}/gwas/Group${G}_${TRAIT_METRIC}_${INDEX}_train_fold${FOLD}_index_snps.txt" #CHECK which column has the index info 
#    
#    #Compute PRS from increasingly stringent p-value thresholds
#    for P in 1e-1 1e-2 1e-3 1e-4 1e-5 1e-6
#    do
#    
#      #Keep clumped index SNPs with GWAS p-value below P threshold
#      awk -v p="$P" '
#        NR==FNR {keep[$1]=1; next}
#        NR==1 {print "SNP","A1","BETA"; next}
#        ($2 in keep && $12 <= p) {print $2,$5,$8}
#    ' "${OUTDIR}/gwas/Group${G}_${TRAIT_METRIC}_${INDEX}_train_fold${FOLD}_index_snps.txt" "${GWAS_OUTPUT}" \
#    > "${OUTDIR}/gwas/Group${G}_${TRAIT_METRIC}_${INDEX}_train_fold${FOLD}_PRS_${P}.txt"
#    
#      #Compute PRS in the train set
#      plink \
#        --bfile "${INDIR}${INPUT_FILE_HWE_train}" \
#        --score "${OUTDIR}/gwas/Group${G}_${TRAIT_METRIC}_${INDEX}_train_fold${FOLD}_PRS_${P}.txt" 1 2 3 header  \
#        --allow-extra-chr \
#        --const-fid \
#        --out "${OUTDIR}/gwas/Group${G}_${TRAIT_METRIC}_${INDEX}_train_fold${FOLD}_PRS_${P}"
#        
#        #Compute PRS in the test set
#      plink \
#        --bfile "${INDIR}${INPUT_FILE_HWE_test}" \
#        --score "${OUTDIR}/gwas/Group${G}_${TRAIT_METRIC}_${INDEX}_train_fold${FOLD}_PRS_${P}.txt" 1 2 3 header  \
#        --allow-extra-chr \
#        --const-fid \
#        --out "${OUTDIR}/gwas/Group${G}_${TRAIT_METRIC}_${INDEX}_test_fold${FOLD}_PRS_${P}"
#        
#        #Discard unecessary files This needs to be edited below
#      rm "${OUTDIR}/gwas/Group${G}_${TRAIT_METRIC}_${INDEX}_train_fold${FOLD}_PRS_${P}.log"
#      rm "${OUTDIR}/gwas/Group${G}_${TRAIT_METRIC}_${INDEX}_train_fold${FOLD}_PRS_${P}.nosex"
#      rm "${OUTDIR}/gwas/Group${G}_${TRAIT_METRIC}_${INDEX}_test_fold${FOLD}_PRS_${P}.log"
#      rm "${OUTDIR}/gwas/Group${G}_${TRAIT_METRIC}_${INDEX}_test_fold${FOLD}_PRS_${P}.nosex"
#      rm "${OUTDIR}/gwas/Group${G}_${TRAIT_METRIC}_${INDEX}_train_fold${FOLD}_PRS_${P}.txt"
#
#  done
#  
#    #Discard unecessary files This needs to be edited below
#    rm "${OUTDIR}/gwas/Group${G}_${TRAIT_METRIC}_${INDEX}_train_fold${FOLD}_index_snps.txt"
#    rm "${OUTDIR}/gwas/Group${G}_${TRAIT_METRIC}_${INDEX}_train_fold${FOLD}_GWAS.clumped"
#    rm "${OUTDIR}/gwas/Group${G}_${TRAIT_METRIC}_${INDEX}_train_fold${FOLD}_GWAS.log"
#    rm "${OUTDIR}/gwas/Group${G}_${TRAIT_METRIC}_${INDEX}_train_fold${FOLD}_GWAS.nosex"
#    rm ${OUTDIR}/gwas/Group${G}_${TRAIT_METRIC}_${INDEX}_train_fold${FOLD}_clump.txt
#    rm "${OUTDIR}gwas/${COVAR_TRAIN}"
#    rm "${OUTDIR}/gwas/Group${G}_${TRAIT_METRIC}_${INDEX}_train_indices_fold${FOLD}.txt"
#    rm "/home/hdenis/Github/Aspat_Assoc_studies/results/gwas/${INPUT_FILE_HWE_train}_${MODEL}_${COVAR_SHORT}_GEMMA_${INDEX}_train_fold${FOLD}.txt.assoc.txt"
#    rm "/home/hdenis/Github/Aspat_Assoc_studies/results/gwas/${INPUT_FILE_HWE_train}_${MODEL}_${COVAR_SHORT}_GEMMA_${INDEX}_train_fold${FOLD}.txt.log.txt"
#    rm "/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Assoc_studies_clean_data/GEMMA_data/${INPUT_FILE_HWE_train}.cXX.txt"
#    rm "/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Assoc_studies_clean_data/GEMMA_data/${INPUT_FILE_HWE_train}.log.txt"
#    
#
#done
#
#rm "${OUTDIR}/gwas/Group${G}_${TRAIT_METRIC}_folds_${INDEX}.txt"


###############################################################################################
########### 4. Add information from GEA for Genomic Prediction                 ################
###############################################################################################
  
##4.1 Perform the RDA analysis using leave-one-reef out approach to indentify robust SNP-env associations independent of sampling design
#
#G=1 #Group ID : to select appropriate genotype file
#GQ=15 #Genotype quality filter
#MISS=30 #Missingness filter before imputation
#analysis="multivariate" #Type of RDA (multivariate/univariate)
#vars="DHW_max" #Predictors considered in the RDA model, only relevant if type=="univariate"
#vars="SST_mean"
#vars="DHW_max,SST_mean"
#axes=2 #Number of RDA axes retained to detect outlier loci 
#filt="sp_bg_imputed_maf0.05_gf95_LD0.9" #Post-imputation filter information
#
#index=${SLURM_ARRAY_TASK_ID}
#
#Rscript -e "rmarkdown::render('/home/hdenis/Github/Aspat_Assoc_studies/scripts/GEAs/RDA_leave_one_out.Rmd', params = list(Group = '${G}', GQ = '${GQ}', MISS = '${MISS}', type = '${analysis}', vars = '${vars}',axes='${axes}',filt='${filt}',index='${index}'))"
#
##4.2 Determine a set of core GEA-associated SNPs
#FDR=0.01 #Significance threshold to select significant SNPs 
#NREEF=11 #Percentage of leave-one-out models in which the SNPs need to be significant 
#
#Rscript -e "rmarkdown::render('/home/hdenis/Github/Aspat_Assoc_studies/scripts/Genomic_prediction/GEA_markers.Rmd', params = list(fdr = '${FDR}',nreef='${NREEF}'))"
#
##Perform LD clumping on these SNPs
#INDIR="/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Assoc_studies_clean_data/Postfilter_data/"
#OUTDIR="/home/hdenis/Github/Aspat_Assoc_studies/results/genomic_prediction/rrBLUP_gea/"
#
#INFILE="aspat_clean_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss_relat0.2_Group${G}_${filt}"
#
#plink \
#    --bfile "${INDIR}${INFILE}" \
#    --clump ${OUTDIR}/GEA_fdr${FDR}_nreef${NREEF}_clump.txt \
#    --allow-extra-chr \
#    --const-fid \
#    --clump-p1 1 \
#    --clump-p2 1 \
#    --clump-r2 0.5 \
#    --clump-kb 25 \
#    --clump-snp-field locus \
#    --clump-field meanq \
#    --out ${OUTDIR}${INFILE}_FDR${FDR}_nreef${NREEF}
#    
#rm ${OUTDIR}${INFILE}_FDR${FDR}_nreef${NREEF}.nosex
#rm ${OUTDIR}${INFILE}_FDR${FDR}_nreef${NREEF}.log


#4.3 Perform genomic prediction in rrBLUP / BGLR with prioritization of these GEA-associated SNPs

#4.3.1 Set most significant hits as fixed effects

K=5
G=1
MISS=30
GQ=15
FILT="_relat0.2"

TRAIT="Chlorophyll"
METRIC="ED25_raw"

TRAIT="In_situ_MIG"
METRIC="raw"

TRAIT_METRIC="${TRAIT}_${METRIC}"

INDEX=${SLURM_ARRAY_TASK_ID}

FDR=0.01
NREEF=11

#MODEL="gea_fixed"
#COVAR=""
#Rscript -e "rmarkdown::render('/home/hdenis/Github/Aspat_Assoc_studies/scripts/Genomic_prediction/rrBLUP_GEA.Rmd', params = list(trait_metric = '$TRAIT_METRIC',GQ='$GQ', index= '$INDEX',fold='$K',Group='Group$G',fdr='$FDR',model='$MODEL',covar='$COVAR'))"

#MODEL="gea_fixed_multivariate"
#
#if [ "$TRAIT_METRIC" == "Chlorophyll_ED25_raw" ]; then
#  COVAR="Env_PC1+Env_PC2+Depth_corrected+DHW_collection+Symb_PCo2+Symb_PCo3"
#elif [ "$TRAIT_METRIC" == "In_situ_MIG_raw" ]; then
#  COVAR="SST_peak_before_survey+DHW_peak_before_survey+Env_PC1+Env_PC2+Depth_corrected+Symb_PCo2+Symb_PCo3"
#fi
#
#Rscript -e "rmarkdown::render('/home/hdenis/Github/Aspat_Assoc_studies/scripts/Genomic_prediction/rrBLUP_GEA.Rmd', params = list(trait_metric = '$TRAIT_METRIC',GQ='$GQ', index= '$INDEX',fold='$K',Group='Group$G',fdr='$FDR',model='$MODEL',covar='$COVAR'))"

#4.3.2 Only use most significant GEA hits in the random matrix 
MODEL="gea_random"
COVAR=""
Rscript -e "rmarkdown::render('/home/hdenis/Github/Aspat_Assoc_studies/scripts/Genomic_prediction/rrBLUP_GEA.Rmd', params = list(trait_metric = '$TRAIT_METRIC',GQ='$GQ', index= '$INDEX',fold='$K',Group='Group$G',fdr='$FDR',nreef='$NREEF',model='$MODEL',covar='$COVAR'))"

MODEL="gea_random_multivariate"

if [ "$TRAIT_METRIC" == "Chlorophyll_ED25_raw" ]; then
  COVAR="Env_PC1+Env_PC2+Depth_corrected+DHW_collection+Symb_PCo2+Symb_PCo3"
elif [ "$TRAIT_METRIC" == "In_situ_MIG_raw" ]; then
  COVAR="SST_peak_before_survey+DHW_peak_before_survey+Env_PC1+Env_PC2+Depth_corrected+Symb_PCo2+Symb_PCo3"
fi

Rscript -e "rmarkdown::render('/home/hdenis/Github/Aspat_Assoc_studies/scripts/Genomic_prediction/rrBLUP_GEA.Rmd', params = list(trait_metric = '$TRAIT_METRIC',GQ='$GQ', index= '$INDEX',fold='$K',Group='Group$G',fdr='$FDR',nreef='$NREEF',model='$MODEL',covar='$COVAR'))"


##NOTE : for this approach, important to contrast this to a matrix of random SNPs sharing similar MAF/Fst across reefs
#
##NOTE, an alternative would be to include the complete SNP matrix and weight SNPs according to their GEA score but need to find an appropriate way of doing it 


###############################################################################################
########### 5. Add GEA information in BGLR                                     ################
###############################################################################################


#REFDIR="/home/hdenis/Github/Aspat_Assoc_studies/data/Ref_genomes/"
#REF="Amil_scaffolds_final_v3"
#
#INDIR="/nvme/bio/data_hdenis/Genomic_prediction/Geno_pheno_data/"
#OUTDIR="/home/hdenis/Github/Aspat_Assoc_studies/results/gwas/"
#COVAR_DIR="/home/hdenis/Github/Aspat_Assoc_studies/data/GWAS_covariates/"
#
#G=1
#INDEX=${SLURM_ARRAY_TASK_ID}
#
#MISS=30
#GQ=15
#FILT="_relat0.2"
#
#TRAIT="In_situ_mortality"
#METRIC="binary"
#
#INPUT_FILE_HWE="aspat_clean_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_sp_bg_imputed_maf0.05_gf95_hwe1e10_${TRAIT}_${METRIC}"
#
##1. Convert bim,fam,bed files to raw format to import in R 
##plink --bfile "${INDIR}${INPUT_FILE_HWE}" --allow-extra-chr --recode A --const-fid --out "${INDIR}${INPUT_FILE_HWE}"
##
##rm "${INDIR}${INPUT_FILE_HWE}.nosex"
##rm "${INDIR}${INPUT_FILE_HWE}.log"
#
##2. Perform prediction using BGLR
#K=5 #Number of K-fold cross validation 
#
#FDR=0.01
#
#TRAIT_METRIC="${TRAIT}_${METRIC}"
#
##MODEL="gea_fixed"
##COVAR=""
##Rscript -e "rmarkdown::render('/home/hdenis/Github/Aspat_Assoc_studies/scripts/Genomic_prediction/BGLR_GEA.Rmd', params = list(trait_metric = '$TRAIT_METRIC',GQ='$GQ', index= '$INDEX',fold='$K',Group='Group$G',model='$MODEL',fdr='$FDR',covar='$COVAR'))"
##
##MODEL="gea_fixed_multivariate"
##COVAR="SST_peak_before_survey+DHW_peak_before_survey+Env_PC1+Env_PC2+Depth_corrected+Symb_PCo2+Symb_PCo3"
##Rscript -e "rmarkdown::render('/home/hdenis/Github/Aspat_Assoc_studies/scripts/Genomic_prediction/BGLR_GEA.Rmd', params = list(trait_metric = '$TRAIT_METRIC',GQ='$GQ', index= '$INDEX',fold='$K',Group='Group$G',model='$MODEL',fdr='$FDR',covar='$COVAR'))"
#
#
##4.3.2 Only use most significant GEA hits in the random matrix 
#MODEL="gea_random"
#COVAR=""
#Rscript -e "rmarkdown::render('/home/hdenis/Github/Aspat_Assoc_studies/scripts/Genomic_prediction/BGLR_GEA.Rmd', params = list(trait_metric = '$TRAIT_METRIC',GQ='$GQ', index= '$INDEX',fold='$K',Group='Group$G',model='$MODEL',fdr='$FDR',covar='$COVAR'))"
#
#MODEL="gea_random_multivariate"
#COVAR="SST_peak_before_survey+DHW_peak_before_survey+Env_PC1+Env_PC2+Depth_corrected+Symb_PCo2+Symb_PCo3"
#Rscript -e "rmarkdown::render('/home/hdenis/Github/Aspat_Assoc_studies/scripts/Genomic_prediction/BGLR_GEA.Rmd', params = list(trait_metric = '$TRAIT_METRIC',GQ='$GQ', index= '$INDEX',fold='$K',Group='Group$G',model='$MODEL',fdr='$FDR',covar='$COVAR'))"
#
#
#



