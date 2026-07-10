#!/bin/bash
#Execute file : sbatch /home/hdenis/Github/Aspat_Assoc_studies/scripts/GWAS/GEMMA_slurm.sh

#Run GEMMA v0.98.5 Linear models and Linear mixed models for GWAS 

INDIR="/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Assoc_studies_clean_data/Geno_pheno_data/"
GEMMA_DIR="/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Assoc_studies_clean_data/GEMMA_data/"
OUTDIR="/home/hdenis/Github/Aspat_Assoc_studies/results/gwas/"

TRAIT="$1"
METRIC="$2"
INPUT_FILE="$3"
COVAR_FILE="$4"
MODEL="$5"

echo "Running analysis with model = $MODEL"
echo "Running analysis with phenotype = $TRAIT_$METRIC"

#Run GEMMA linear mixed model using the kinship matrix
#Even individuals that have missing phenotypes values can be included in the model
#They won't be used in the LMM but will be used in the computation of the kinship matrix
#They will also be used to predict values based on individuals with non missing phenotypes

#INPUT files : 
#1. Genotypes & Phenotypes in ped format (format geno_pheno_slurm.sh script)
#2. Covariates files (optional) in txt formatted for GEMMA (GWAS_covariates.Rmd script)  

#1. Create GRM if necessary 
if [[ "$MODEL" == "lmm" || "$MODEL" == "lmm_covar" ]]; then

#  #LD-pruning of dataset
#  plink \
#  --bfile "${INDIR}${INPUT_FILE}" \
#  --allow-extra-chr \
#  --indep-pairwise 200 20 0.2 \
#  --const-fid \
#  --out "${GEMMA_DIR}${INPUT_FILE}"
#  
#  plink \
#  --bfile "${INDIR}${INPUT_FILE}" \
#  --allow-extra-chr \
#  --extract "${GEMMA_DIR}${INPUT_FILE}.prune.in" \
#  --const-fid \
#  --make-bed \
#  --out "${GEMMA_DIR}${INPUT_FILE}.pruned"
#  
#  rm 
#  rm "${INDIR}${INPUT_FILE_HWE}.log"
#
#  #Compute kinship matrix 
#  /home/hdenis/Programs/gemma-0.98.5-linux-static-AMD64 -bfile "${GEMMA_DIR}${INPUT_FILE}.pruned" -gk 1 -outdir ${GEMMA_DIR} -o ${INPUT_FILE}
#  
#  rm ${GEMMA_DIR}${INPUT_FILE}.pru*
#  rm ${GEMMA_DIR}${INPUT_FILE}.nosex*
  
  
  #No LD-pruning of dataset

  #Compute kinship matrix 
  /home/hdenis/Programs/gemma-0.98.5-linux-static-AMD64 -bfile "${INDIR}${INPUT_FILE}" -gk 1 -outdir ${GEMMA_DIR} -o ${INPUT_FILE}
  
  rm ${GEMMA_DIR}${INPUT_FILE}.pru*
  rm ${GEMMA_DIR}${INPUT_FILE}.nosex*

fi

#2. Run the GWAS model 
if [ "$MODEL" == "lm" ]; then

  #Run a univariate standard linear model 
  
  /home/hdenis/Programs/gemma-0.98.5-linux-static-AMD64 -bfile ${INDIR}${INPUT_FILE} -lm 1 -outdir ${OUTDIR} -o ${INPUT_FILE}_lm
  
  elif [ "$MODEL" == "lmm" ]; then
  
  #Run a linear mixed effect model 
  #This includes a kinship matrix
  /home/hdenis/Programs/gemma-0.98.5-linux-static-AMD64 -bfile ${INDIR}${INPUT_FILE} -k ${GEMMA_DIR}${INPUT_FILE}.cXX.txt -lmm 1 -outdir ${OUTDIR} -o ${INPUT_FILE}_lmm
  
  elif [ "$MODEL" == "lmm_covar" ]; then
  
  #Run the same model as above including the covariate file 
  
  COVAR_SHORT=$(basename "$COVAR_FILE")
  COVAR_SHORT=${COVAR_SHORT#*Group?_}
  COVAR_SHORT=${COVAR_SHORT%_GEMMA.txt}
  
  /home/hdenis/Programs/gemma-0.98.5-linux-static-AMD64 -bfile ${INDIR}${INPUT_FILE} -k ${GEMMA_DIR}${INPUT_FILE}.cXX.txt -c ${COVAR_FILE}  -lmm 1 -outdir ${OUTDIR} -o ${INPUT_FILE}_lmm_covar_${COVAR_SHORT}
  
  else

  echo "Mis-specified model: $MODEL"
  
fi

#-c parameter

#Notes from GEMMA documentation
#By default SNPs with missingness above 5% will be discarded (change with -miss)
#By default SNPs with MAF<1 will be discarded (change with -maf)
#By default SNPs with r2 with any covariate >0.9999 will be discarded
#Option to specify hwe filter (with option -hwe 0 or -notsnp) no filtration based on HWE is done 
#Choice of statistical test : lm 1 (Wald test), lm 2 (Likelihood ratio testp, lm 3 (score test), lm4 (all three test) 
#Computation of kinship matrix : -gk 1 calculates the centered relatedness matrix, -gk 2 computes the standardized relatedness matrix 
#A genotype by environment effect can be included that tests for SNP main effect and environmental main effect while testing for the interaction term -> Here we might want to use MMM as an environmental effect (-gxe)

