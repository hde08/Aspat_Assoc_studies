#!/bin/bash
#Execute file : sbatch /home/hdenis/Github/Aspat_Assoc_studies/scripts/GWAS/GWAS_pipeline_slurm.sh

##SBATCH --clusters=dell_r740xd

### partition
##SBATCH --nodelist=pecnea-02
#SBATCH --partition=local

### JOB NAME
#SBATCH -J GWAS

### WALLTIME
#SBATCH -t 3-00:00:00

#MEMORY
#SBATCH --mem=2G # RAM per job given in megabytes (M), gigabytes (G), or terabytes (T)


#Output and error directory
#SBATCH -o /home/hdenis/Slurm/gwas_%A_%a.o   #Standard output 
#SBATCH -e /home/hdenis/Slurm/gwas_%A_%a.e     # standard error

#SBATCH --nodes=1               # use 1 node
#SBATCH --ntasks-per-node=1     # use 1 for single and multi core jobs
#SBATCH --cpus-per-task=1		# number of cores per job

#SBATCH --array=1  	# job array 1-6%2      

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
########### 1. Perform GWAS with phenotypic traits                           ##################
###############################################################################################

#Preliminary formatting of files following GEMMA format performed with the script format_geno_peno_slurm.sh 
#GEMMA takes as input files in plink format (bed,bim,fam)

REFDIR="/home/hdenis/Github/Aspat_Assoc_studies/data/Ref_genomes/"
REF="Amil_scaffolds_final_v3"

INDIR="/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Assoc_studies_clean_data/Geno_pheno_data/"
OUTDIR="/home/hdenis/Github/Aspat_Assoc_studies/results/gwas/"
COVAR_DIR="/home/hdenis/Github/Aspat_Assoc_studies/data/GWAS_covariates/"

G=${SLURM_ARRAY_TASK_ID}

MISS=30
GQ=15
FILT="_relat0.2"

TRAIT="Chlorophyll"
METRIC="ED25_raw"
#METRIC="6C_BLUE"


TRAIT="In_situ_MIG"
METRIC="raw"

TRAIT="In_situ_mortality"
METRIC="binary"

INPUT_FILE="aspat_clean_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_sp_bg_imputed_maf0.05_gf95_${TRAIT}_${METRIC}"
INPUT_FILE_HWE="aspat_clean_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_sp_bg_imputed_maf0.05_gf95_hwe1e10_${TRAIT}_${METRIC}"

#1. Filter out SNPs with Hardy Weinberg p-values below 1e-10
plink \
  --bfile "${INDIR}${INPUT_FILE}" \
  --allow-extra-chr \
  --hwe 1e-10 \
  --make-bed \
  --const-fid \
  --out "${INDIR}${INPUT_FILE_HWE}"
  
rm "${INDIR}${INPUT_FILE_HWE}.nosex"
rm "${INDIR}${INPUT_FILE_HWE}.log"
  
#2. Run a GWAS in GEMMA on the specified population and trait 


#2.1 Run a simple linear model with no structure correction
MODEL="lm"
COVAR_FILE=""

bash /home/hdenis/Github/Aspat_Assoc_studies/scripts/GWAS/GEMMA.sh \
  "$TRAIT" \
  "$METRIC" \
  "$INPUT_FILE_HWE" \
  "$COVAR_FILE" \
  "$MODEL"

#2.2 Run a linear mixed models including structure correction through a genomic relationship matrix
MODEL="lmm"
COVAR_FILE=""

bash /home/hdenis/Github/Aspat_Assoc_studies/scripts/GWAS/GEMMA.sh \
  "$TRAIT" \
  "$METRIC" \
  "$INPUT_FILE_HWE" \
  "$COVAR_FILE" \
  "$MODEL"

#2.3 Run a linear mixed models including structure correction through a genomic relationship matrix & covariates
MODEL="lmm_covar"
COVAR_FILE="${COVAR_DIR}${TRAIT}_${METRIC}_Group${G}_locationID_GEMMA.txt"

bash /home/hdenis/Github/Aspat_Assoc_studies/scripts/GWAS/GEMMA.sh \
  "$TRAIT" \
  "$METRIC" \
  "$INPUT_FILE_HWE" \
  "$COVAR_FILE" \
  "$MODEL"
  
if [ "$TRAIT" == "In_situ_mortality" ]; then
  COVAR_FILE="${COVAR_DIR}${TRAIT}_${METRIC}_Group${G}_SST_peak_Symb_PCo2_Symb_PCo3_GEMMA.txt"
else
  COVAR_FILE="${COVAR_DIR}${TRAIT}_${METRIC}_Group${G}_Symb_PCo2_Symb_PCo3_GEMMA.txt"
fi



bash /home/hdenis/Github/Aspat_Assoc_studies/scripts/GWAS/GEMMA.sh \
  "$TRAIT" \
  "$METRIC" \
  "$INPUT_FILE_HWE" \
  "$COVAR_FILE" \
  "$MODEL"


if [ "$TRAIT" == "In_situ_mortality" ]; then
  COVAR_FILE="${COVAR_DIR}${TRAIT}_${METRIC}_Group${G}_SST_peak_Symb_PCo2_Symb_PCo3_locationID_GEMMA.txt"
else
  COVAR_FILE="${COVAR_DIR}${TRAIT}_${METRIC}_Group${G}_Symb_PCo2_Symb_PCo3_locationID_GEMMA.txt"
fi

bash /home/hdenis/Github/Aspat_Assoc_studies/scripts/GWAS/GEMMA.sh \
  "$TRAIT" \
  "$METRIC" \
  "$INPUT_FILE_HWE" \
  "$COVAR_FILE" \
  "$MODEL"
  
  

############### PREVIOUS SCRIPT VERSIONS ####################################"

#Association studies by genomic clusters
#GQ="15"
#G=${SLURM_ARRAY_TASK_ID}
#r="0.2"
#m="lmm_covar"
#p="quantile_normalized"
#g=$GQ
#TRAIT="Chl_ED50"



#Global GWAS on multiple genomic clusters
#GQ="15"
#G="1"
#r="0.2"
#m="lmm_covar"
#p="quantile_normalized"
#g=$GQ
#TRAIT="Chlorophyll_ED50"

#GWAS on natural bleaching and mortality traits
#GQ="15"
#G="1"
#r="0.2"
#m="lmm_covar"
#p="binary"
#g=$GQ
#TRAIT="In_situ_mortality"

#GQ="15"
#G="1"
#r="0.2"
#m="lmm_covar"
#p="untransformed"
#g=$GQ
#TRAIT="In_situ_bleaching"

#1. Perform a Genome Wide Association study 
#Different options are possible to produce sets of pvalues for all loci across the genome

#1.1 Perform GWAS in GEMMA
#source /home/hdenis/Coral-Genomics/Scripts/Assoc_studies/GEMMA.sh
#
##1.2 Alternatively perform GWAS in plink for binary trait (lm model)
#PLINKDIR="/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Assoc_studies_outputs/PLINK/"
#plink --bfile ${INDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}_relat${r}_geno_pheno_${p} --allow-extra-chr --allow-no-sex --logistic  --out ${PLINKDIR}/Group${G}_GQ${g}_relat${r}_${TRAIT}_${p}_lm



#1.2 Determine genome-wide significance using 500 permutations per GWAS 
#N_PERMUTATION=50
#source /home/hdenis/Coral-Genomics/Scripts/Assoc_studies/GWAS_significance.sh

#1.3 Get GWAS significance based on the number of independent markers 

#
#LD=0.1
#plink --vcf "${INDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}_relat${r}.vcf.gz" --allow-extra-chr --indep-pairwise 200 20 $LD --out "${INDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}_relat${r}_LD$LD" --const-fid --keep-allele-order --set-missing-var-ids @:#[Aspat]
#
#plink --vcf "${INDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}_relat${r}.vcf.gz" --allow-extra-chr --extract "${INDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}_relat${r}_LD$LD.prune.in" --out "${INDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}_relat${r}_LD$LD" --const-fid --keep-allele-order --recode vcf-iid bgz --set-missing-var-ids @:#[Aspat] 
#
#num_snps=$(zcat "${INDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}_relat${r}_LD$LD.vcf.gz" | grep -v '^[#;]' | wc -l)
#
##echo -e "Group\tGQ_threshold\tRelatedness_threshold\tLD_correlation_threshold\tNumber_indep_SNPs" >> "${OUTDIR}/GWAS_significance/Independent_SNPs_number_r0.2.txt"
#echo -e "Group${G}\t${g}\t${r}\t$LD\t${num_snps}" >> "${OUTDIR}/GWAS_significance/Independent_SNPs_number_r0.2.txt"

#1.3 Genomic predictions using rrBLUP
#Note you need to produce bootstrap GWAS before running this
#GQ="15"
#G="1"
#r="0.2"
#p="binary"
#g=$GQ
#TRAIT="In_situ_mortality"
#INDEX=${SLURM_ARRAY_TASK_ID}
#Rscript -e "rmarkdown::render('/home/hdenis/Coral-Genomics/Scripts/Assoc_studies/rrBLUP_predictive_accuracy.Rmd', params = list(predicted_var = '$TRAIT', index= '$INDEX'))"

#GQ="15"
#G="1"
#r="0.2"
#p="untransformed"
#g=$GQ
#TRAIT="In_situ_bleaching"
#GROUP="1"
#TRAIT="MIG"
#INDEX=${SLURM_ARRAY_TASK_ID}
#Rscript -e "rmarkdown::render('/home/hdenis/Coral-Genomics/Scripts/Assoc_studies/rrBLUP_predictive_accuracy_v2.Rmd', params = list(predicted_var = '$TRAIT', index= '$INDEX', group='$GROUP'))"
#


#for INDEX in {1..100}; do
#  Rscript -e "rmarkdown::render('/home/hdenis/Coral-Genomics/Scripts/Assoc_studies/rrBLUP_predictive_accuracy_v2.Rmd', params = list(predicted_var = '$TRAIT', index= '$INDEX', group='$GROUP'))"
#done

#Genomic prediction using random forest 
#TRAIT="Chl_ED50"
##TRAIT="MIG" 
##TRAIT="Mortality"
#INDEX=${SLURM_ARRAY_TASK_ID}
#
#Rscript -e "rmarkdown::render('/home/hdenis/Coral-Genomics/Scripts/Assoc_studies/Random_forest_prediction.Rmd', params = list(predicted_var = '$TRAIT', index= '$INDEX'))"


#2. Aggregate pvalues in windows using the WZA method 

      
#2.1 The pvalue file needs to be formatted in a specific way to use as input in the WZA tool 

#File with minor allele frequencies
#We use the af field from GEMMA which contains this information but computed on the specific set of individuals
#used to build the model 

#Format p.values to the WZA format 
#G=${SLURM_ARRAY_TASK_ID}
#TRAIT="In_situ_mortality"
##TRAIT="Chl_ED50"
#p="quantile_normalized"


#
#INDIR="/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Assoc_studies_outputs/GEMMA/"
#INFILE="${INDIR}Group${G}_GQ${GQ}_relat${r}_${TRAIT}_${p}_${m}.assoc.txt"
#OUTDIR="/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Assoc_studies_outputs/WZA/"
#
#WINDOW_SIZES=(5000 10000 20000 30000 40000 50000)
#WINDOW_SIZES=(20000)
#for SIZE in "${WINDOW_SIZES[@]}"; do
#  #File defining  windows across the genome 
#  OUTPUT_BED="${OUTDIR}${REF}_windows_${SIZE}bp.bed"
#  OUTFILE="${INDIR}GEMMA_locus_pvalues_Group${G}_GQ${GQ}_relat${r}_${TRAIT}_${p}_${m}_WZA_format_${SIZE}bp.csv"
#  SHIFTED_OUTPUT_BED="${OUTDIR}${REF}_windows_${SIZE}bp_shifted10kb.bed"
#  OUTFILE_SHIFTED="${INDIR}GEMMA_locus_pvalues_Group${G}_GQ${GQ}_relat${r}_${TRAIT}_${p}_${m}_WZA_format_${SIZE}bp_shifted10kb.csv"
#  
#  awk -F'\t' 'NR==FNR {
#  # Store window data indexed by scaffold
#    win[$1][NR] = $2 "," $3 "," $4;  # Scaffold -> [start, end, window_name]
#    next
#  } 
#  BEGIN { FS=" " }  # Set field separator to space for INFILE
#  {
#  
#  for (i = 1; i <= NF; i++) {
#    if ($i == "af") maf = i;
#    if ($i == "p_wald") pval = i;
#    if ($i == "rs") rs = i;
#  }
#  
#      # Split the locus column to get scaffold and position
#      split($2, a, ":");
#      split(a[2], b, "[");
#      scaffold = a[1];
#      pos = b[1];
#  
#      # If the scaffold exists in the win array, process its windows
#      if (scaffold in win) {
#          for (i in win[scaffold]) {
#              split(win[scaffold][i], w, ",");  # Split window into [start, end, window_name]
#              if (pos >= w[1] && pos < w[2]) {  # If SNP falls within the window range
#                  print $pval "," $rs "," w[3] "," $maf;  # Append window name to the SNP record
#                  next;  # Stop checking further windows for this SNP (optimization)
#              }
#          }
#      }
#      # If no window is found, append "NA" 
#      #print $0 ",NA";  
#  }' "$OUTPUT_BED" "$INFILE" > "$OUTFILE"
#  #
#  ##Change the header name 
#  sed -i '1i p.values,locus,window_name,MAF' "$OUTFILE"
#  
#  #Now we can use this file to run the WZA analysis 
#  source activate WZA
# python3 /home/hdenis/Coral-Genomics/Scripts/Assoc_studies/general_WZA_script.py --correlations ${OUTFILE} --summary_stat p.values --window "window_name" --MAF MAF --output "${OUTDIR}GEMMA_Group${G}_GQ${GQ}_relat${r}_${TRAIT}_${p}_${m}_WZA_${SIZE}bp.csv" --sep ","
#      
##Same for the shifted dataset 
#  awk -F'\t' 'NR==FNR {
#  # Store window data indexed by scaffold
#    win[$1][NR] = $2 "," $3 "," $4;  # Scaffold -> [start, end, window_name]
#    next
#  } 
#  BEGIN { FS=" " }  # Set field separator to space for INFILE
#  {
#  
#  for (i = 1; i <= NF; i++) {
#    if ($i == "af") maf = i;
#    if ($i == "p_wald") pval = i;
#    if ($i == "rs") rs = i;
#  }
#  
#      # Split the locus column to get scaffold and position
#      split($2, a, ":");
#      split(a[2], b, "[");
#      scaffold = a[1];
#      pos = b[1];
#  
#      # If the scaffold exists in the win array, process its windows
#      if (scaffold in win) {
#          for (i in win[scaffold]) {
#              split(win[scaffold][i], w, ",");  # Split window into [start, end, window_name]
#              if (pos >= w[1] && pos < w[2]) {  # If SNP falls within the window range
#                  print $pval "," $rs "," w[3] "," $maf;  # Append window name to the SNP record
#                  next;  # Stop checking further windows for this SNP (optimization)
#              }
#          }
#      }
#      # If no window is found, append "NA" 
#      #print $0 ",NA";  
#  }' "$SHIFTED_OUTPUT_BED" "$INFILE" > "$OUTFILE_SHIFTED"
#  #
#  ##Change the header name 
#  sed -i '1i p.values,locus,window_name,MAF' "$OUTFILE_SHIFTED"
#  
#  #Now we can use this file to run the WZA analysis 
#  source activate WZA
#  python3 /home/hdenis/Coral-Genomics/Scripts/Assoc_studies/general_WZA_script.py --correlations ${OUTFILE_SHIFTED} --summary_stat p.values --window "window_name" --MAF MAF --output "${OUTDIR}GEMMA_Group${G}_GQ${GQ}_relat${r}_${TRAIT}_${p}_${m}_WZA_${SIZE}bp_shifted10kb.csv" --sep ","
#
#done

#2.2 Apply the WZA to the permuted datasets (100 replicates per group)
#G=1
#GQ="15"
#r="0.2"
#m="lmm_covar"
#p="quantile_normalized"
#g=$GQ
#TRAIT="Chl_ED50"
#
#INDEX=${SLURM_ARRAY_TASK_ID}
#INDIR="/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Assoc_studies_outputs/GEMMA/GWAS_significance/"
#INFILE="${INDIR}Group${G}_GQ${GQ}_relat${r}_${TRAIT}_${p}_${m}_shuffled_${INDEX}.assoc.txt"
#OUTDIR="/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Assoc_studies_outputs/WZA/Permuted_datasets_WZA/"
#
#
#WINDOW_SIZES=(5000 10000 20000 30000 40000 50000)
#WINDOW_SIZES=(20000)
#for SIZE in "${WINDOW_SIZES[@]}"; do
#  #File defining  windows across the genome 
#  OUTPUT_BED="/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Assoc_studies_outputs/WZA/${REF}_windows_${SIZE}bp.bed"
#  SHIFTED_OUTPUT_BED="/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Assoc_studies_outputs/WZA/${REF}_windows_${SIZE}bp_shifted10kb.bed"
#  
#  OUTFILE="${INDIR}GEMMA_locus_pvalues_Group${G}_GQ${GQ}_relat${r}_${TRAIT}_${p}_${m}_shuffled_${INDEX}_WZA_format_${SIZE}bp.csv"
#  OUTFILE_SHIFTED="${INDIR}GEMMA_locus_pvalues_Group${G}_GQ${GQ}_relat${r}_${TRAIT}_${p}_${m}_shuffled_${INDEX}_WZA_format_${SIZE}bp_shifted10kb.csv"
#  
##  awk -F'\t' 'NR==FNR {
##  # Store window data indexed by scaffold
##    win[$1][NR] = $2 "," $3 "," $4;  # Scaffold -> [start, end, window_name]
##    next
##  } 
##  BEGIN { FS=" " }  # Set field separator to space for INFILE
##  {
##  
##  for (i = 1; i <= NF; i++) {
##    if ($i == "af") maf = i;
##    if ($i == "p_wald") pval = i;
##    if ($i == "rs") rs = i;
##  }
##  
##      # Split the locus column to get scaffold and position
##      split($2, a, ":");
##      split(a[2], b, "[");
##      scaffold = a[1];
##      pos = b[1];
##  
##      # If the scaffold exists in the win array, process its windows
##      if (scaffold in win) {
##          for (i in win[scaffold]) {
##              split(win[scaffold][i], w, ",");  # Split window into [start, end, window_name]
##              if (pos >= w[1] && pos < w[2]) {  # If SNP falls within the window range
##                  print $pval "," $rs "," w[3] "," $maf;  # Append window name to the SNP record
##                  next;  # Stop checking further windows for this SNP (optimization)
##              }
##          }
##      }
##      # If no window is found, append "NA" 
##      #print $0 ",NA";  
##  }' "$OUTPUT_BED" "$INFILE" > "$OUTFILE"
##  #
##  ##Change the header name 
##  sed -i '1i p.values,locus,window_name,MAF' "$OUTFILE"
##  
##  #Now we can use this file to run the WZA analysis 
##  source activate WZA
##  python3 /home/hdenis/Coral-Genomics/Scripts/Assoc_studies/general_WZA_script.py --correlations ${OUTFILE} --summary_stat p.values --window "window_name" --MAF MAF --output "${OUTDIR}GEMMA_Group${G}_GQ${GQ}_relat${r}_${TRAIT}_${p}_${m}_shuffled_${INDEX}_WZA_${SIZE}bp.csv" --sep ","
##  
#  
#  #Same for the shifted dataset 
#  awk -F'\t' 'NR==FNR {
#  # Store window data indexed by scaffold
#    win[$1][NR] = $2 "," $3 "," $4;  # Scaffold -> [start, end, window_name]
#    next
#  } 
#  BEGIN { FS=" " }  # Set field separator to space for INFILE
#  {
#  
#  for (i = 1; i <= NF; i++) {
#    if ($i == "af") maf = i;
#    if ($i == "p_wald") pval = i;
#    if ($i == "rs") rs = i;
#  }
#  
#      # Split the locus column to get scaffold and position
#      split($2, a, ":");
#      split(a[2], b, "[");
#      scaffold = a[1];
#      pos = b[1];
#  
#      # If the scaffold exists in the win array, process its windows
#      if (scaffold in win) {
#          for (i in win[scaffold]) {
#              split(win[scaffold][i], w, ",");  # Split window into [start, end, window_name]
#              if (pos >= w[1] && pos < w[2]) {  # If SNP falls within the window range
#                  print $pval "," $rs "," w[3] "," $maf;  # Append window name to the SNP record
#                  next;  # Stop checking further windows for this SNP (optimization)
#              }
#          }
#      }
#      # If no window is found, append "NA" 
#      #print $0 ",NA";  
#  }' "$SHIFTED_OUTPUT_BED" "$INFILE" > "$OUTFILE_SHIFTED"
#  #
#  ##Change the header name 
#  sed -i '1i p.values,locus,window_name,MAF' "$OUTFILE_SHIFTED"
#  
#  #Now we can use this file to run the WZA analysis 
#  source activate WZA
#  python3 /home/hdenis/Coral-Genomics/Scripts/Assoc_studies/general_WZA_script.py --correlations ${OUTFILE_SHIFTED} --summary_stat p.values --window "window_name" --MAF MAF --output "${OUTDIR}GEMMA_Group${G}_GQ${GQ}_relat${r}_${TRAIT}_${p}_${m}_shuffled_${INDEX}_WZA_${SIZE}bp_shifted10kb.csv" --sep ","
#      
#done
#


#3. Apply PicMin on WZA results
#WINDOW_SIZES=(10000 15000 20000 30000)
#for SIZE in "${WINDOW_SIZES[@]}"; do
#  Rscript -e "rmarkdown::render('/home/hdenis/Coral-Genomics/Scripts/Assoc_studies/PicMin_GWAS.Rmd', params = list(size = '$SIZE', r = '$r', GQ='$GQ', model = '$m',phenotype = '$p'))"
#done

#5. Perform jackniffing to evalute the accuracy of PGS at predicting acute stress response
#GQ="20"
#G=1
#INDEX=${SLURM_ARRAY_TASK_ID}
#r="0.2"
#m="lmm"
#p="quantile_normalized"
#g=$GQ
#
#OUTDIR="/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Assoc_studies_outputs/GEMMA/PGS_accuracy/"
#
#source /home/hdenis/Coral-Genomics/Scripts/Assoc_studies/GEMMA_PGS.sh

##5.1. Select top SNPs
#INDIR="/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Vcf_files/GWAS_files/Imputed_files/"
#OUTDIR="/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Assoc_studies_outputs/GEMMA/"
#GQ=15 #Genotype quality filter
#r="0.2" #Max relatedness between individuals 
#t="RDA"
#G=${SLURM_ARRAY_TASK_ID}
#OUTPUT_FILE="${OUTDIR}GWAS_top10k_SNPs_genotypes_Group${G}_GQ${GQ}_relat${r}.txt"
#
#awk 'NR > 1 {start = $13 - 1; end = $13; print $1 "\t" start "\t" end}' "${OUTDIR}GWAS_top10k_SNPs_Group${G}_GQ${GQ}_relat${r}.txt" > regions${G}.bed
#
#INFILE="${INDIR}aspat_clean_all_chr_SNP_filtered_2_GQ${GQ}_0mis_imputed_maf0.05_maxgeno95_Group${G}_relat${r}.vcf.gz"
#
#bcftools query -R regions${G}.bed -f '[%CHROM\t%POS\t%SAMPLE\t%GT\n]' $INFILE > $OUTPUT_FILE
#
#rm regions${G}.bed

#Select top SNPs

#5.2  Select top SNPs from in situ GWAS data
#INDIR="/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Vcf_files/GWAS_files/Imputed_files/"
#OUTDIR="/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Assoc_studies_outputs/GEMMA/"
#GQ=15 #Genotype quality filter
#r="0.2" #Max relatedness between individuals 
#t="RDA"
#G="1"
#TRAIT="In_situ_mortality"
#TRAIT="In_situ_bleaching"
#OUTPUT_FILE="${OUTDIR}GWAS_${TRAIT}_top10k_SNPs_genotypes_Group${G}_GQ${GQ}_relat${r}.txt"
#
#awk 'NR > 1 {start = $13 - 1; end = $13; print $1 "\t" start "\t" end}' "${OUTDIR}GWAS_${TRAIT}_top10k_SNPs_Group${G}_GQ${GQ}_relat${r}.txt" > regions${G}.bed
#
#INFILE="${INDIR}aspat_clean_all_chr_SNP_filtered_2_GQ${GQ}_0mis_imputed_maf0.05_maxgeno95_Group${G}_relat${r}.vcf.gz"
#
#bcftools query -R regions${G}.bed -f '[%CHROM\t%POS\t%SAMPLE\t%GT\n]' $INFILE > $OUTPUT_FILE
#
#rm regions${G}.bed
#
##5.3 Create sets of random SNPs for comparison (n=50)
## Extract all SNP positions, shuffle, select 10,000, convert to BED format (0-based)
#
#for K in {1..50}; do
#  OUTPUT_FILE="${OUTDIR}Random_genotypes/random10k_SNPs_genotypes_Group${G}_GQ${GQ}_relat${r}_set${K}.txt"
#  bcftools query -f '%CHROM\t%POS\n' "$INFILE" \
#      | shuf \
#      | head -n 10000 \
#      | awk -v OFS='\t' '{print $1, $2 - 1, $2}' > regions${G}.bed
#      
#  bcftools query -R regions${G}.bed -f '[%CHROM\t%POS\t%SAMPLE\t%GT\n]' $INFILE > $OUTPUT_FILE
#done


