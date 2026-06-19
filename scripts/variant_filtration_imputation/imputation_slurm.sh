#!/bin/bash
#Execute file : sbatch /home/hdenis/Github/Aspat_Assoc_studies/scripts/variant_filtration_imputation/imputation_slurm.sh

##SBATCH --clusters=dell_r740xd

### partition
##SBATCH --nodelist=nea-sms 
#SBATCH --partition=local

### JOB NAME
#SBATCH -J IMPUTE

### WALLTIME
#SBATCH -t 3-00:00:00

#MEMORY
#SBATCH --mem=20G # RAM per job given in megabytes (M), gigabytes (G), or terabytes (T)


#Output and error directory
#SBATCH -o /home/hdenis/Slurm/impute_%A_%a.o   #Standard output 
#SBATCH -e /home/hdenis/Slurm/impute_%A_%a.e     # standard error

#SBATCH --nodes=1               # use 1 node
#SBATCH --ntasks-per-node=1     # use 1 for single and multi core jobs
#SBATCH --cpus-per-task=3		# number of cores per job

#SBATCH --array=1-14%4   	# job array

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

### Ressources : Load compatible java version
#module load gcc-11.4.1/jdk/17.0.2_openjdk-rplh5ry


# This job's working directory :
echo Working Directory is $PBS_O_WORKDIR
cd $PBS_O_WORKDIR

ulimit -s unlimited

rm $PBS_NODEFILE

################################################################################
########### 1. Assessment of imputation accuracy using Beagle ##################
################################################################################

#Here we asses the accuracy of the phasing+imputation approach implemented in Beagle v5.5 for our 4 Acropora cf. spathulata populations for different filtering schemes. 

INDIR="/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Assoc_studies_clean_data/Prefilter_data/"
OUTDIR="/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Assoc_studies_clean_data/Imputation_accuracy_data/"

GQ_LIST=(15 20)
MISS_LIST=(20 30)
G=${SLURM_ARRAY_TASK_ID}

BASE="aspat_clean"

#1.1 In-silico downsampling of high coverage individuals
#Pick 10 individuals with lowest missingness in each population and down sample them to random amount of missing data by masking genotypes
#Exclude original individuals from the dataset for the imputation 

#1.1.1 Compute missingness (individual/sites) in the dataset using plink for the most stringently filtered dataset 
#GQ=20
#MISS=30
#FILT="_allrelated"
#
#plink --vcf "${INDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}.vcf.gz" --allow-extra-chr --out "${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_miss" --threads 4 --missing --const-fid --keep-allele-order --set-missing-var-ids @:#[Aspat] 
#
#rm "${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_miss.nosex"
#rm "${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_miss.log"
#
##1.1.2 Pick 10 individuals with lowest missingness 
#SAMPLE_LIST="${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_downsample.filelist.txt"
#
#cat "${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_miss.imiss" |  tail -n +2 | sort -k6,6n | awk '{print $2}' | head -n 10 > "${SAMPLE_LIST}"
#
##Highest missingness observed across individuals 
#MAX_MISS=$(cat "${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_miss.imiss" |  tail -n +2 | sort -k6,6n | awk '{print $6}' | tail -n 1)
#
#
##Downsample each of these 10 individuals to distinct amount of missing data
#DOWNSAMPLED_VCF_LIST=()
#while read -r SAMPLE; do
#    echo "Downsampling sample: ${SAMPLE}" 
#    
#    #Pick random downsampling percentage
#    INV_MISS=$(awk -v min=0.05 -v max="$MAX_MISS" 'BEGIN {srand(); x = min + rand() * (max - min); print 1 - x}')
#    
#    echo -e "Group${G}\t${SAMPLE}\t${INV_MISS}" >> "${OUTDIR}Downsampling_percentage${FILT}.txt"
#    
#    INPUT_VCF="${INDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}.vcf.gz"
#    OUTPUT_VCF="${OUTDIR}${SAMPLE}_GQ${GQ}_${MISS}mis${FILT}_Group${G}_downsampled.vcf.gz"
#    BED_FILE="${OUTDIR}${SAMPLE}_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_masked.bed"
#    
#    rm -f "$BED_FILE"
#
#    # Use bcftools to extract and mask random amount of genotypes 
#    bcftools view -s "${SAMPLE}" "$INPUT_VCF" | \
#    awk -v downsampling_percentage="$INV_MISS" -v bed_file="$BED_FILE" -v seed="$(date +%s%N)" '
#    BEGIN {
#        OFS="\t";
#        srand(seed);
#    }
#
#    # Keep headers
#    /^#/ { print; next }
#
#    {
#        site_set_to_missing = 0
#
#        for (i = 10; i <= NF; i++) {
#            split($i, genotypes, ":")
#
#            # More robust missing check
#            if (genotypes[1] !~ /^\./) {
#                if (rand() > downsampling_percentage) {
#                    genotypes[1] = "./."
#
#                    # Reconstruct genotype safely
#                    reconstructed = genotypes[1]
#                    for (j = 2; j <= length(genotypes); j++) {
#                        reconstructed = reconstructed ":" genotypes[j]
#                    }
#
#                    $i = reconstructed
#                    site_set_to_missing = 1
#                }
#            }
#        }
#
#        # Write BED if any genotype was masked
#        if (site_set_to_missing == 1) {
#            print $1, $2-1, $2 >> bed_file
#        }
#
#        print
#    }
#    ' | bcftools view -O z -o "$OUTPUT_VCF"
#    
#    echo "Downsampling complete! Output written to $OUTPUT_VCF"
#    echo "Missing sites written to $BED_FILE"
#    
#    
#    #Change sample name to include the downsampled info 
#    REHEADER_FILE="${OUTDIR}${SAMPLE}_reheader.txt"
#    echo "${SAMPLE}_downsampled" > "$REHEADER_FILE"
#
#    bcftools reheader -s "$REHEADER_FILE" \
#        -o "${OUTPUT_VCF}.tmp" "$OUTPUT_VCF"
#
#    mv "${OUTPUT_VCF}.tmp" "$OUTPUT_VCF"
#    
#    #Re-index vcf file 
#    tabix "$OUTPUT_VCF"
#    
#    # Cleanup
#    rm "$REHEADER_FILE"
#    
#    #Add to the downsampled list 
#    DOWNSAMPLED_VCF_LIST+=("$OUTPUT_VCF")
#    
#done < "${SAMPLE_LIST}"
#
##1.1.3 Remove original samples from the global vcf file (to avoid biasing accuracy estimates) and append the in-silico downsampled samples 
#
#BASE_VCF="${INDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}.vcf.gz"
#FILTERED_BASE_VCF="${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_filtered.vcf.gz"
#DOWNSAMPLED_VCF="${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_downsampled.vcf.gz"
#
## Remove samples that have been downsampled 
#bcftools view -S ^"$SAMPLE_LIST" "$BASE_VCF" -O z -o "$FILTERED_BASE_VCF"
#
##bcftools view "$BASE_VCF" -O z -o "$FILTERED_BASE_VCF"
#
## Index new file 
#tabix "$FILTERED_BASE_VCF"
#
## Combine all downsampled VCFs
#VCF_FILES=("${DOWNSAMPLED_VCF_LIST[@]}" "$FILTERED_BASE_VCF")
#
## Merge everything
#bcftools merge "${VCF_FILES[@]}" -O z \
#    -o "$DOWNSAMPLED_VCF"
#    
#tabix "$DOWNSAMPLED_VCF"
#    
##Clean up 
#rm "$FILTERED_BASE_VCF"
#rm "$FILTERED_BASE_VCF.tbi"
#rm -f "${DOWNSAMPLED_VCF_LIST[@]}"
#rm -f "${DOWNSAMPLED_VCF_LIST[@]/%/.tbi}"
#
##1.2 Format correction of missing data for compatibility with Beagle
##Beagle produces errors when some genotypes have missing data represented as "." rather than "./." which is the case for some phased genotypes 
##Thus we will replace them using the script below 
#REFORMATED_VCF="${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_downsampled_reformated.vcf.gz"
#
#bcftools view "$DOWNSAMPLED_VCF" | \
#awk -F'\t' 'BEGIN {OFS="\t"} 
#/^#/ {print; next} 
#{
#    for (i=10; i<=NF; i++) { 
#        split($i, a, ":"); 
#        
#        if (a[1] == ".") {
#            a[1] = "./."
#        }
#
#        reconstructed = a[1]
#        for (j = 2; j <= length(a); j++) {
#            reconstructed = reconstructed ":" a[j]
#        }
#
#        $i = reconstructed
#    } 
#    print 
#}' | bgzip -c > "$REFORMATED_VCF"
#
## Replace safely
#mv "$REFORMATED_VCF" "$DOWNSAMPLED_VCF"
#
## Re-index
#tabix "$DOWNSAMPLED_VCF"
#
#
##1.3 Perform imputation using Beagle v5.5
#DOWNSAMPLED_VCF="${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_downsampled.vcf.gz"
#IMPUTED_VCF="${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_imputed"
#
#java -Xmx150g -jar //home/hdenis/Programs/beagle/beagle.27Feb25.75f.jar  gt="$DOWNSAMPLED_VCF" out="$IMPUTED_VCF" gp=true ap=true ne=10000 iterations=12 nthreads=12  
#
#tabix "${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_imputed.vcf.gz"
#
##Cleanup 
#rm "$DOWNSAMPLED_VCF"
#rm "$DOWNSAMPLED_VCF.tbi"
#
##1.4 Measure imputation accuracy for masked genotypes 
##Metrics = R2 and minor allele discrepancy 
#
##Index original file
#tabix "${INDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}.vcf.gz"
#
#while read -r SAMPLE; do
#  BED_FILE="${OUTDIR}${SAMPLE}_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_masked.bed"
#  OUTPUT_FILE="${OUTDIR}${SAMPLE}_GQ${GQ}_${MISS}mis${FILT}_imputed_genotypes.txt"
#  VCF_DOWNSAMPLED="${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_imputed.vcf.gz"
#  VCF_ORIGINAL="${INDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}.vcf.gz"
#  
#  #Extract the downsampled individual and original genotypes at the masked sites
#  bcftools view -R "$BED_FILE" -s "${SAMPLE}" "$VCF_ORIGINAL" | \
#bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t[%GT\t]\n' > "${OUTDIR}${SAMPLE}_GQ${GQ}_${MISS}mis_original_tmp.txt"
#  
#  #Extract the downsampled individual and imputed genotypes at the masked sites
#  bcftools view -R "$BED_FILE" -s "${SAMPLE}_downsampled" "$VCF_DOWNSAMPLED" | \
#bcftools query -f '[%GT]\n' > "${OUTDIR}${SAMPLE}_GQ${GQ}_${MISS}mis_imputed_tmp.txt"
#
#  #Concatenate in single file 
#  paste "${OUTDIR}${SAMPLE}_GQ${GQ}_${MISS}mis_original_tmp.txt" "${OUTDIR}${SAMPLE}_GQ${GQ}_${MISS}mis_imputed_tmp.txt" > "$OUTPUT_FILE"
#  
#  #Clean up 
#  rm "${OUTDIR}${SAMPLE}_GQ${GQ}_${MISS}mis_original_tmp.txt"
#  rm "${OUTDIR}${SAMPLE}_GQ${GQ}_${MISS}mis_imputed_tmp.txt"
#  rm "${OUTDIR}${SAMPLE}_GQ${GQ}_${MISS}mis_imiss_Group${G}_masked.bed"
#  
#done < "${SAMPLE_LIST}"
#
##1.5 Compute MAF from the original genotypes to assess effect of MAF filtering on imputation accuracy 
#plink --vcf "${INDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}.vcf.gz" --allow-extra-chr --out "${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}" --freq --const-fid --keep-allele-order --set-missing-var-ids @:#[Aspat] 
#
#rm "${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}.log"
#rm "${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}.nosex"


#Accuracy of the imputation is then plotted using plot_imputation_accuracy.Rmd 


#################################################################################
#Slightly different approach for the GQ15 datasets as we only use sites with GQ>20 to compute imputation accuracy

#GQ=15
#MISS=30
#FILT="_allrelated"
#
##plink --vcf "${INDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}.vcf.gz" --allow-extra-chr --out "${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_miss" --threads 4 --missing --const-fid --keep-allele-order --set-missing-var-ids @:#[Aspat] 
##
##rm "${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_miss.nosex"
##rm "${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_miss.log"
#
##1.1.2 Pick 10 individuals with lowest missingness 
##Alternatively pick 20 
#SAMPLE_LIST="${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_downsample.filelist.txt"
#
#cat "${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_miss.imiss" |  tail -n +2 | sort -k6,6n | awk '{print $2}' | head -n 20 > "${SAMPLE_LIST}"
#
##Highest missingness observed across individuals 
#MAX_MISS=$(cat "${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_miss.imiss" |  tail -n +2 | sort -k6,6n | awk '{print $6}' | tail -n 1)
#
##Alternative pick random individuals to avoid biasing 
##shuf "${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_miss.imiss" \
##  | tail -n +2 \
##  | awk '{print $2}' \
##  | head -n 10 \
##  > "${SAMPLE_LIST}"
#
##Downsample each of these 10 individuals to distinct amount of missing data, only downsamples sites that have a GQ>20 
#DOWNSAMPLED_VCF_LIST=()
#while read -r SAMPLE; do
#    echo "Downsampling sample: ${SAMPLE}" 
#    
#    #Pick random downsampling percentage
#    INV_MISS=$(awk -v min=0.05 -v max="$MAX_MISS" 'BEGIN {srand(); x = min + rand() * (max - min); print 1 - x}')
#    
#    echo -e "Group${G}\t${SAMPLE}\t${INV_MISS}" >> "${OUTDIR}Downsampling_percentage_GQ${GQ}_${MISS}mis${FILT}.txt"
#    
#    INPUT_VCF="${INDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}.vcf.gz"
#    OUTPUT_VCF="${OUTDIR}${SAMPLE}_GQ${GQ}_${MISS}mis${FILT}_Group${G}_downsampled.vcf.gz"
#    BED_FILE="${OUTDIR}${SAMPLE}_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_masked.bed"
#    
#    GQ_THRES=20
#    
#    rm -f "$BED_FILE"
#
#     #Use bcftools to extract and mask random amount of genotypes 
#    bcftools view -s "${SAMPLE}" "$INPUT_VCF" | \
#    awk -v downsampling_percentage="$INV_MISS" -v gq_thresh="$GQ_THRES" -v bed_file="$BED_FILE" -v seed="$(date +%s%N)" '
#    BEGIN {
#        OFS="\t";
#        srand(seed);
#    }
#
#     #Keep headers
#    /^#/ { print; next }
#
#    {
#        site_set_to_missing = 0
#
#        for (i = 10; i <= NF; i++) {
#            split($i, genotypes, ":")
#            gt=genotypes[1]
#            gq=genotypes[5]
#
#             #More robust missing check
#            if (gt !~ /^\./ && gq>= gq_thresh) {
#                if (rand() > downsampling_percentage) {
#                    genotypes[1] = "./."
#
#                     #Reconstruct genotype safely
#                    reconstructed = genotypes[1]
#                    for (j = 2; j <= length(genotypes); j++) {
#                        reconstructed = reconstructed ":" genotypes[j]
#                    }
#
#                    $i = reconstructed
#                    site_set_to_missing = 1
#                }
#            }
#        }
#
#         #Write BED if any genotype was masked
#        if (site_set_to_missing == 1) {
#            print $1, $2-1, $2 >> bed_file
#        }
#
#        print
#    }
#    ' | bcftools view -O z -o "$OUTPUT_VCF"
#    
#    echo "Downsampling complete! Output written to $OUTPUT_VCF"
#    echo "Missing sites written to $BED_FILE"
#    
#    
#    #Change sample name to include the downsampled info 
#    REHEADER_FILE="${OUTDIR}${SAMPLE}_reheader.txt"
#    echo "${SAMPLE}_downsampled" > "$REHEADER_FILE"
#
#    bcftools reheader -s "$REHEADER_FILE" \
#        -o "${OUTPUT_VCF}.tmp" "$OUTPUT_VCF"
#
#    mv "${OUTPUT_VCF}.tmp" "$OUTPUT_VCF"
#    
#    #Re-index vcf file 
#    tabix "$OUTPUT_VCF"
#    
#     #Cleanup
#    rm "$REHEADER_FILE"
#    
#    #Add to the downsampled list 
#    DOWNSAMPLED_VCF_LIST+=("$OUTPUT_VCF")
#    
#done < "${SAMPLE_LIST}"
#
##1.1.3 Remove original samples from the global vcf file (to avoid biasing accuracy estimates) and append the in-silico downsampled samples 
#
#BASE_VCF="${INDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}.vcf.gz"
#FILTERED_BASE_VCF="${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_filtered.vcf.gz"
#DOWNSAMPLED_VCF="${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_downsampled.vcf.gz"
#
# #Remove samples that have been downsampled 
#bcftools view -S ^"$SAMPLE_LIST" "$BASE_VCF" -O z -o "$FILTERED_BASE_VCF"
#
##bcftools view "$BASE_VCF" -O z -o "$FILTERED_BASE_VCF"
#
# #Index new file 
#tabix "$FILTERED_BASE_VCF"
#
# #Combine all downsampled VCFs
#VCF_FILES=("${DOWNSAMPLED_VCF_LIST[@]}" "$FILTERED_BASE_VCF")
#
# #Merge everything
#bcftools merge "${VCF_FILES[@]}" -O z \
#    -o "$DOWNSAMPLED_VCF"
#    
#tabix "$DOWNSAMPLED_VCF"
#    
##Clean up 
##rm "$FILTERED_BASE_VCF"
##rm "$FILTERED_BASE_VCF.tbi"
##rm -f "${DOWNSAMPLED_VCF_LIST[@]}"
##rm -f "${DOWNSAMPLED_VCF_LIST[@]/%/.tbi}"
#
##1.2 Format correction of missing data for compatibility with Beagle
##Beagle produces errors when some genotypes have missing data represented as "." rather than "./." which is the case for some phased genotypes 
##Thus we will replace them using the script below 
#REFORMATED_VCF="${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_downsampled_reformated.vcf.gz"
#
#bcftools view "$DOWNSAMPLED_VCF" | \
#awk -F'\t' 'BEGIN {OFS="\t"} 
#/^#/ {print; next} 
#{
#    for (i=10; i<=NF; i++) { 
#        split($i, a, ":"); 
#        
#        if (a[1] == ".") {
#            a[1] = "./."
#        }
#
#        reconstructed = a[1]
#        for (j = 2; j <= length(a); j++) {
#            reconstructed = reconstructed ":" a[j]
#        }
#
#        $i = reconstructed
#    } 
#    print 
#}' | bgzip -c > "$REFORMATED_VCF"
#
# #Replace safely
#mv "$REFORMATED_VCF" "$DOWNSAMPLED_VCF"
#
# #Re-index
#tabix "$DOWNSAMPLED_VCF"
#
#
##1.3 Perform imputation using Beagle v5.5
#DOWNSAMPLED_VCF="${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_downsampled.vcf.gz"
#IMPUTED_VCF="${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_imputed"
#
#java -Xmx150g -jar //home/hdenis/Programs/beagle/beagle.27Feb25.75f.jar  gt="$DOWNSAMPLED_VCF" out="$IMPUTED_VCF" gp=true ap=true ne=10000 iterations=12 nthreads=12  
#
#tabix "${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_imputed.vcf.gz"

#Cleanup 
#rm "$DOWNSAMPLED_VCF"
#rm "$DOWNSAMPLED_VCF.tbi"

##1.4 Measure imputation accuracy for masked genotypes 
##Metrics = R2 and minor allele discrepancy 
#
##Index original file
#tabix "${INDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}.vcf.gz"
#
#while read -r SAMPLE; do
#  BED_FILE="${OUTDIR}${SAMPLE}_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_masked.bed"
#  OUTPUT_FILE="${OUTDIR}${SAMPLE}_GQ${GQ}_${MISS}mis${FILT}_imputed_genotypes.txt"
#  VCF_DOWNSAMPLED="${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_imputed.vcf.gz"
#  VCF_ORIGINAL="${INDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}.vcf.gz"
#  
#  #Extract the downsampled individual and original genotypes at the masked sites
#  bcftools view -s "${SAMPLE}" -R "$BED_FILE" -Ou "$VCF_ORIGINAL" | \
#bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t[%GT\t]\n' > "${OUTDIR}${SAMPLE}_GQ${GQ}_${MISS}mis_original_tmp.txt"
#  
#  #Extract the downsampled individual and imputed genotypes at the masked sites
#  bcftools view -s "${SAMPLE}_downsampled" -R "$BED_FILE" -Ou "$VCF_DOWNSAMPLED" | \
#bcftools query -f '[%GT]\n' > "${OUTDIR}${SAMPLE}_GQ${GQ}_${MISS}mis_imputed_tmp.txt"
#
#  #Concatenate in single file 
#  paste "${OUTDIR}${SAMPLE}_GQ${GQ}_${MISS}mis_original_tmp.txt" "${OUTDIR}${SAMPLE}_GQ${GQ}_${MISS}mis_imputed_tmp.txt" > "$OUTPUT_FILE"
#  
#  #Clean up 
#  rm "${OUTDIR}${SAMPLE}_GQ${GQ}_${MISS}mis_original_tmp.txt"
#  rm "${OUTDIR}${SAMPLE}_GQ${GQ}_${MISS}mis_imputed_tmp.txt"
#  rm "${OUTDIR}${SAMPLE}_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_masked.bed"
#  
#done < "${SAMPLE_LIST}"
#
##1.5 Compute MAF from the original genotypes to assess effect of MAF filtering on imputation accuracy 
#plink --vcf "${INDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}.vcf.gz" --allow-extra-chr --out "${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}" --freq --const-fid --keep-allele-order --set-missing-var-ids @:#[Aspat] 
#
#rm "${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}.log"
#rm "${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}.nosex"


#########################THINK TO ADD SOMETHING TO DIFFERENTIATE THE OUTPUT ###########"""

#Alternative to run quicker using arrays 
#INDIR="/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Assoc_studies_clean_data/Prefilter_data/"
#OUTDIR="/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Assoc_studies_clean_data/Imputation_accuracy_data/"
#BASE="aspat_clean"
#
#GQ=15
#MISS=30
#FILT="_allrelated"
#
#G=1
#
#SAMPLE_LIST="${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_downsample.filelist.txt"
#
#mapfile -t SAMPLES < "$SAMPLE_LIST"
#
#SAMPLE="${SAMPLES[$((SLURM_ARRAY_TASK_ID-1))]}"
#
#BED_FILE="${OUTDIR}${SAMPLE}_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_masked.bed"
#OUTPUT_FILE="${OUTDIR}${SAMPLE}_GQ${GQ}_${MISS}mis${FILT}_imputed_genotypes.txt"
#VCF_DOWNSAMPLED="${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_imputed.vcf.gz"
#VCF_ORIGINAL="${INDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}.vcf.gz"
#  
##Extract the downsampled individual and original genotypes at the masked sites
#bcftools view -s "${SAMPLE}" -R "$BED_FILE" -Ou "$VCF_ORIGINAL" | \
#bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t[%GT\t]\n' > "${OUTDIR}${SAMPLE}_GQ${GQ}_${MISS}mis_original_tmp.txt"
#  
##Extract the downsampled individual and imputed genotypes at the masked sites
#bcftools view -s "${SAMPLE}_downsampled" -R "$BED_FILE" -Ou "$VCF_DOWNSAMPLED" | \
#bcftools query -f '[%GT]\n' > "${OUTDIR}${SAMPLE}_GQ${GQ}_${MISS}mis_imputed_tmp.txt"
#
##Concatenate in single file 
#paste "${OUTDIR}${SAMPLE}_GQ${GQ}_${MISS}mis_original_tmp.txt" "${OUTDIR}${SAMPLE}_GQ${GQ}_${MISS}mis_imputed_tmp.txt" > "$OUTPUT_FILE"
#  
##Clean up 
#rm "${OUTDIR}${SAMPLE}_GQ${GQ}_${MISS}mis_original_tmp.txt"
#rm "${OUTDIR}${SAMPLE}_GQ${GQ}_${MISS}mis_imputed_tmp.txt"
#rm "${OUTDIR}${SAMPLE}_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_masked.bed"


##################################################################################
#Same but doing phasing with shapeit5 instead of beagle

INDIR="/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Assoc_studies_clean_data/Prefilter_data/"
OUTDIR="/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Assoc_studies_clean_data/Imputation_accuracy_data/"
BASE="aspat_clean"

G=${SLURM_ARRAY_TASK_ID}


GQ=15
MISS=30
FILT="_allrelated"

#plink --vcf "${INDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}.vcf.gz" --allow-extra-chr --out "${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_miss" --threads 4 --missing --const-fid --keep-allele-order --set-missing-var-ids @:#[Aspat] 
#
#rm "${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_miss.nosex"
#rm "${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_miss.log"
#
##1.1.2 Pick 10 individuals with lowest missingness 
#SAMPLE_LIST="${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_downsample.filelist.txt"
#
#cat "${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_miss.imiss" |  tail -n +2 | sort -k6,6n | awk '{print $2}' | head -n 20 > "${SAMPLE_LIST}"
#
##Highest missingness observed across individuals 
#MAX_MISS=$(cat "${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_miss.imiss" |  tail -n +2 | sort -k6,6n | awk '{print $6}' | tail -n 1)
#
#
##Downsample each of these 10 individuals to distinct amount of missing data, only downsamples sites that have a GQ>20 
#DOWNSAMPLED_VCF_LIST=()
#while read -r SAMPLE; do
#    echo "Downsampling sample: ${SAMPLE}" 
#    
#    #Pick random downsampling percentage
#    INV_MISS=$(awk -v min=0.05 -v max="$MAX_MISS" 'BEGIN {srand(); x = min + rand() * (max - min); print 1 - x}')
#    
#    echo -e "Group${G}\t${SAMPLE}\t${INV_MISS}" >> "${OUTDIR}Downsampling_percentage_GQ${GQ}_${MISS}mis${FILT}_shapeit5.txt"
#    
#    INPUT_VCF="${INDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}.vcf.gz"
#    OUTPUT_VCF="${OUTDIR}${SAMPLE}_GQ${GQ}_${MISS}mis${FILT}_Group${G}_downsampled.vcf.gz"
#    BED_FILE="${OUTDIR}${SAMPLE}_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_masked.bed"
#    
#    GQ_THRES=20
#    
#    rm -f "$BED_FILE"
#
#    # Use bcftools to extract and mask random amount of genotypes 
#    bcftools view -s "${SAMPLE}" "$INPUT_VCF" | \
#    awk -v downsampling_percentage="$INV_MISS" -v gq_thresh="$GQ_THRES" -v bed_file="$BED_FILE" -v seed="$(date +%s%N)" '
#    BEGIN {
#        OFS="\t";
#        srand(seed);
#    }
#
#    # Keep headers
#    /^#/ { print; next }
#
#    {
#        site_set_to_missing = 0
#
#        for (i = 10; i <= NF; i++) {
#            split($i, genotypes, ":")
#            gt=genotypes[1]
#            gq=genotypes[5]
#
#            # More robust missing check
#            if (gt !~ /^\./ && gq>= gq_thresh) {
#                if (rand() > downsampling_percentage) {
#                    genotypes[1] = "./."
#
#                    # Reconstruct genotype safely
#                    reconstructed = genotypes[1]
#                    for (j = 2; j <= length(genotypes); j++) {
#                        reconstructed = reconstructed ":" genotypes[j]
#                    }
#
#                    $i = reconstructed
#                    site_set_to_missing = 1
#                }
#            }
#        }
#
#        # Write BED if any genotype was masked
#        if (site_set_to_missing == 1) {
#            print $1, $2-1, $2 >> bed_file
#        }
#
#        print
#    }
#    ' | bcftools view -O z -o "$OUTPUT_VCF"
#    
#    echo "Downsampling complete! Output written to $OUTPUT_VCF"
#    echo "Missing sites written to $BED_FILE"
#    
#    
#    #Change sample name to include the downsampled info 
#    REHEADER_FILE="${OUTDIR}${SAMPLE}_reheader.txt"
#    echo "${SAMPLE}_downsampled" > "$REHEADER_FILE"
#
#    bcftools reheader -s "$REHEADER_FILE" \
#        -o "${OUTPUT_VCF}.tmp" "$OUTPUT_VCF"
#
#    mv "${OUTPUT_VCF}.tmp" "$OUTPUT_VCF"
#    
#    #Re-index vcf file 
#    tabix "$OUTPUT_VCF"
#    
#    # Cleanup
#    rm "$REHEADER_FILE"
#    
#    #Add to the downsampled list 
#    DOWNSAMPLED_VCF_LIST+=("$OUTPUT_VCF")
#    
#done < "${SAMPLE_LIST}"
#
##1.1.3 Remove original samples from the global vcf file (to avoid biasing accuracy estimates) and append the in-silico downsampled samples 
#
#BASE_VCF="${INDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}.vcf.gz"
#FILTERED_BASE_VCF="${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_filtered.vcf.gz"
#DOWNSAMPLED_VCF="${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_downsampled.vcf.gz"
#
## Remove samples that have been downsampled 
#bcftools view -S ^"$SAMPLE_LIST" "$BASE_VCF" -O z -o "$FILTERED_BASE_VCF"
#
##bcftools view "$BASE_VCF" -O z -o "$FILTERED_BASE_VCF"
#
## Index new file 
#tabix "$FILTERED_BASE_VCF"
#
## Combine all downsampled VCFs
#VCF_FILES=("${DOWNSAMPLED_VCF_LIST[@]}" "$FILTERED_BASE_VCF")
#
## Merge everything
#bcftools merge "${VCF_FILES[@]}" -O z \
#    -o "$DOWNSAMPLED_VCF"
#    
#tabix "$DOWNSAMPLED_VCF"
#    
##Clean up 
#rm "$FILTERED_BASE_VCF"
#rm "$FILTERED_BASE_VCF.tbi"
#rm -f "${DOWNSAMPLED_VCF_LIST[@]}"
#rm -f "${DOWNSAMPLED_VCF_LIST[@]/%/.tbi}"
#
##1.2 Format correction of missing data for compatibility with Beagle
##Beagle produces errors when some genotypes have missing data represented as "." rather than "./." which is the case for some phased genotypes 
##Thus we will replace them using the script below 
#REFORMATED_VCF="${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_downsampled_reformated.vcf.gz"
#
#bcftools view "$DOWNSAMPLED_VCF" | \
#awk -F'\t' 'BEGIN {OFS="\t"} 
#/^#/ {print; next} 
#{
#    for (i=10; i<=NF; i++) { 
#        split($i, a, ":"); 
#        
#        if (a[1] == ".") {
#            a[1] = "./."
#        }
#
#        reconstructed = a[1]
#        for (j = 2; j <= length(a); j++) {
#            reconstructed = reconstructed ":" a[j]
#        }
#
#        $i = reconstructed
#    } 
#    print 
#}' | bgzip -c > "$REFORMATED_VCF"
#
## Replace safely
#mv "$REFORMATED_VCF" "$DOWNSAMPLED_VCF"
#
## Re-index
#tabix "$DOWNSAMPLED_VCF"
#
##1.3.1 Perform phasing using shapeit5
##Shapeit5 forces phasing to be done by chromosome 
#DOWNSAMPLED_VCF="${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_downsampled.vcf.gz"
#PHASED_VCF="${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_shapeit5_phased.vcf.gz"
#
#for chr in scaffold_{1..14}; do
#  echo "Phasing $chr"
#  PHASED_VCF_CHR="${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_shapeit5_phased_${chr}.bcf"
#  
#  /home/hdenis/Programs/shapeit5_compiled/phase_common_static --input "$DOWNSAMPLED_VCF" --output "$PHASED_VCF_CHR" --log "${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_shapeit5_phased_${chr}.log"  --region "$chr" --thread 10 --output-format bcf 
#  
#done

chr="scaffold_${SLURM_ARRAY_TASK_ID}"
G=4

DOWNSAMPLED_VCF="${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_downsampled.vcf.gz"
PHASED_VCF="${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_shapeit5_phased.vcf.gz"

PHASED_VCF_CHR="${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_shapeit5_phased_${chr}.bcf"
  
/home/hdenis/Programs/shapeit5_compiled/phase_common_static --input "$DOWNSAMPLED_VCF" --output "$PHASED_VCF_CHR" --log "${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_shapeit5_phased_${chr}.log"  --region "$chr" --thread 3 --output-format bcf 

#
##Aggregate vcf files together 
#bcftools concat \
#  ${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_shapeit5_phased_scaffold_*.bcf \
#  -Oz -o "$PHASED_VCF"
#
#bcftools index "$PHASED_VCF"
#
#rm "${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_shapeit5_phased_scaffold_*.vcf.gz"
#
##1.3.2 Perform imputation using Beagle v5.5
#
#IMPUTED_VCF="${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_shapeit5_phased_beagle_imputed"
#
#java -Xmx150g -jar //home/hdenis/Programs/beagle/beagle.27Feb25.75f.jar  gt="$PHASED_VCF" out="$IMPUTED_VCF" gp=true ap=true ne=10000 iterations=12 nthreads=12  
#
#tabix "${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_shapeit5_phased_beagle_imputed.vcf.gz"

##1.3.2 Perform phasing using shapeit5 with phase_common + phase_rare -> not for now, unlikely to be necessary 
#PHASED_VCF_RARE="${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_shapeit5_phased_rare.vcf.gz"
#
#for chr in scaffold_{1..14}; do
#  echo "Phasing $chr"
#  PHASED_VCF_CHR="${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_shapeit5_phased_${chr}.bcf"
#  PHASED_VCF_CHR_RARE="${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_shapeit5_phased_rare_${chr}.bcf"
#  
##  /home/hdenis/Programs/shapeit5_compiled/phase_common_static --input "$DOWNSAMPLED_VCF" --output "$PHASED_VCF_CHR" --log "${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_shapeit5_phased_${chr}.log"  --region "$chr" --thread 10 --output-format bcf 
#
#  read MINPOS MAXPOS < <(
#  bcftools query -f '%POS\n' "${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_shapeit5_phased_${chr}.bcf" \
#  | awk '
#    NR==1 {min=$1; max=$1}
#    {if($1<min) min=$1; if($1>max) max=$1}
#    END {print min, max}
#  '
#)
#
#  /home/hdenis/Programs/shapeit5_compiled/phase_rare_static --input "$DOWNSAMPLED_VCF" --scaffold "$PHASED_VCF"  --output "$PHASED_VCF_CHR_RARE" --log "${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_shapeit5_phased_rare_${chr}.log" --thread 10 --input-region "$chr:$MINPOS-$MAXPOS" --scaffold-region "$chr:$MINPOS-$MAXPOS"
#  
#done
#
#Aggregate vcf files together 
#bcftools concat \
#  ${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_shapeit5_phased_rare_scaffold_*.bcf \
#  -Oz -o "$PHASED_VCF_RARE"
#
#bcftools index "$PHASED_VCF_RARE"

#rm "${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_shapeit5_phased_scaffold_*.vcf.gz"

#1.3.2 Perform imputation using Beagle v5.5

#IMPUTED_VCF="${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_shapeit5_phased_rare_beagle_imputed"
#
#java -Xmx150g -jar //home/hdenis/Programs/beagle/beagle.27Feb25.75f.jar  gt="$PHASED_VCF_RARE" out="$IMPUTED_VCF" gp=true ap=true ne=10000 iterations=12 nthreads=10  
#
#tabix "${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_shapeit5_phased_rare_beagle_imputed.vcf.gz"


#
##Cleanup 
##rm "$DOWNSAMPLED_VCF"
##rm "$DOWNSAMPLED_VCF.tbi"
#
##Index original file
#tabix "${INDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}.vcf.gz"
#
##1.4 Compute MAF from the original genotypes to assess effect of MAF filtering on imputation accuracy 
#plink --vcf "${INDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}.vcf.gz" --allow-extra-chr --out "${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}" --freq --const-fid --keep-allele-order --set-missing-var-ids @:#[Aspat] 
#
#rm "${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}.log"
#rm "${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}.nosex"

#1.5 Measure imputation accuracy for masked genotypes 
#Metrics = R2 and minor allele discrepancy 

#while read -r SAMPLE; do
#  BED_FILE="${OUTDIR}${SAMPLE}_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_masked.bed"
#  OUTPUT_FILE="${OUTDIR}${SAMPLE}_GQ${GQ}_${MISS}mis${FILT}_imputed_genotypes.txt"
#  VCF_DOWNSAMPLED="${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_imputed.vcf.gz"
#  VCF_ORIGINAL="${INDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}.vcf.gz"
#  
#  #Extract the downsampled individual and original genotypes at the masked sites
#  bcftools view -s "${SAMPLE}" -R "$BED_FILE" -Ou "$VCF_ORIGINAL" | \
#bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t[%GT\t]\n' > "${OUTDIR}${SAMPLE}_GQ${GQ}_${MISS}mis_original_tmp.txt"
#  
#  #Extract the downsampled individual and imputed genotypes at the masked sites
#  bcftools view -s "${SAMPLE}_downsampled" -R "$BED_FILE" -Ou "$VCF_DOWNSAMPLED" | \
#bcftools query -f '[%GT]\n' > "${OUTDIR}${SAMPLE}_GQ${GQ}_${MISS}mis_imputed_tmp.txt"
#
#  #Concatenate in single file 
#  paste "${OUTDIR}${SAMPLE}_GQ${GQ}_${MISS}mis_original_tmp.txt" "${OUTDIR}${SAMPLE}_GQ${GQ}_${MISS}mis_imputed_tmp.txt" > "$OUTPUT_FILE"
#  
#  #Clean up 
#  rm "${OUTDIR}${SAMPLE}_GQ${GQ}_${MISS}mis_original_tmp.txt"
#  rm "${OUTDIR}${SAMPLE}_GQ${GQ}_${MISS}mis_imputed_tmp.txt"
#  rm "${OUTDIR}${SAMPLE}_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_masked.bed"
#  
#done < "${SAMPLE_LIST}"
#
#Alternative to run quicker using arrays 
#INDIR="/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Assoc_studies_clean_data/Prefilter_data/"
#OUTDIR="/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Assoc_studies_clean_data/Imputation_accuracy_data/"
#BASE="aspat_clean"
#
#GQ=15
#MISS=20
#FILT="_allrelated"
#
#G=1
#
#SAMPLE_LIST="${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_downsample.filelist.txt"
#
#mapfile -t SAMPLES < "$SAMPLE_LIST"
#
#SAMPLE="${SAMPLES[$((SLURM_ARRAY_TASK_ID-1))]}"
#
#BED_FILE="${OUTDIR}${SAMPLE}_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_masked.bed"
#OUTPUT_FILE="${OUTDIR}${SAMPLE}_GQ${GQ}_${MISS}mis${FILT}_shapeit5_phased_imputed_genotypes.txt"
#VCF_DOWNSAMPLED="${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_shapeit5_phased_beagle_imputed.vcf.gz"
#VCF_ORIGINAL="${INDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}.vcf.gz"
#  
##Extract the downsampled individual and original genotypes at the masked sites
#bcftools view -s "${SAMPLE}" -R "$BED_FILE" -Ou "$VCF_ORIGINAL" | \
#bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t[%GT\t]\n' > "${OUTDIR}${SAMPLE}_GQ${GQ}_${MISS}mis_original_tmp.txt"
#  
##Extract the downsampled individual and imputed genotypes at the masked sites
#bcftools view -s "${SAMPLE}_downsampled" -R "$BED_FILE" -Ou "$VCF_DOWNSAMPLED" | \
#bcftools query -f '[%GT]\n' > "${OUTDIR}${SAMPLE}_GQ${GQ}_${MISS}mis_imputed_tmp.txt"
#
##Concatenate in single file 
#paste "${OUTDIR}${SAMPLE}_GQ${GQ}_${MISS}mis_original_tmp.txt" "${OUTDIR}${SAMPLE}_GQ${GQ}_${MISS}mis_imputed_tmp.txt" > "$OUTPUT_FILE"
#  
##Clean up 
#rm "${OUTDIR}${SAMPLE}_GQ${GQ}_${MISS}mis_original_tmp.txt"
#rm "${OUTDIR}${SAMPLE}_GQ${GQ}_${MISS}mis_imputed_tmp.txt"
#rm "${OUTDIR}${SAMPLE}_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_masked.bed"

#################################################################################
#Same approach but downsampling across SNPs this time 

##1.6 Pick SNPs with low missingness (<5%)
#SITE_LIST="${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss_Group${G}_downsample.sitelist.txt"
#SITE_MASK_RATE="${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss_Group${G}_downsample.sitelist.maskrate.bed"
#
#cat "${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss_Group${G}_miss.lmiss" |  tail -n +2 | awk '$5 < 0.05' | awk '{
#    split($2, a, ":");      # scaffold_14:11528000[Aspat]
#    split(a[2], b, "[");    # 11528000[Aspat]
#    chrom = $1;
#    pos = b[1];
#    start = pos - 1;
#    end = pos;
#    print chrom "\t" start "\t" end
#}' > "${SITE_LIST}"
#
##1.7 Mask these SNPs with random amount of missing data (10% - 50%)
#awk 'BEGIN{srand()}
#{
#    rate = 0.1 + rand()*0.4   # 10%–50%
#    print $1"\t"$2"\t"$3"\t"rate
#}' "$SITE_LIST" > "$SITE_MASK_RATE"
#
#
##Mask these sites in the VCF file 
#INPUT_VCF="${INDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss_Group${G}.vcf.gz"
#OUTPUT_VCF="${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_Group${G}_downsampled_sites.vcf.gz"
#MASKED_BED="${OUTDIR}${BASE}_GQ${GQ}_${MISS}mis_imiss_Group${G}_masked_genotypes.bed"
#
#bcftools view "$INPUT_VCF" | \
#bcftools annotate -a "$SITE_MASK_RATE" \
#  -c CHROM,FROM,TO,INFO/RATE \
#  -h <(echo '##INFO=<ID=RATE,Number=1,Type=Float,Description="Site masking rate">') | \
#awk -v masked_file="$MASKED_BED" '
#BEGIN {
#    OFS="\t";
#    srand();
#}
#
#/^#/ {
#    # capture sample IDs from VCF header
#    if ($0 ~ /^#CHROM/) {
#        for (i = 10; i <= NF; i++) {
#            sample[i-9] = $i
#        }
#    }
#    print;
#    next
#}
#
#{
#    match($8, /RATE=([0-9.]+)/, m)
#    rate = m[1] + 0
#
#    chrom = $1
#    pos   = $2
#
#    for (i = 10; i <= NF; i++) {
#
#        split($i, g, ":")
#        orig_gt = g[1]
#
#        if (orig_gt !~ /^\./) {
#
#            if (rand() < rate) {
#
#                # log BEFORE masking
#                print chrom, pos, sample[i-9], orig_gt >> masked_file
#
#                g[1] = "./."
#            }
#
#            reconstructed = g[1]
#            for (j = 2; j <= length(g); j++) {
#                reconstructed = reconstructed ":" g[j]
#            }
#
#            $i = reconstructed
#        }
#    }
#
#    print
#}
#' | bcftools view -Oz -o "$OUTPUT_VCF"
#
#tabix "$OUTPUT_VCF"
#
##1.8 Format correction of missing data for compatibility with Beagle
##Beagle produces errors when some genotypes have missing data represented as "." rather than "./." which is the case for some phased genotypes 
##Thus we will replace them using the script below 
#DOWNSAMPLED_VCF="${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_Group${G}_downsampled_sites.vcf.gz"
#REFORMATED_VCF="${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_Group${G}_downsampled_sites_reformated.vcf.gz"
#
#bcftools view "$DOWNSAMPLED_VCF" | \
#awk -F'\t' 'BEGIN {OFS="\t"} 
#/^#/ {print; next} 
#{
#    for (i=10; i<=NF; i++) { 
#        split($i, a, ":"); 
#        
#        if (a[1] == ".") {
#            a[1] = "./."
#        }
#
#        reconstructed = a[1]
#        for (j = 2; j <= length(a); j++) {
#            reconstructed = reconstructed ":" a[j]
#        }
#
#        $i = reconstructed
#    } 
#    print 
#}' | bgzip -c > "$REFORMATED_VCF"
#
## Replace safely
#mv "$REFORMATED_VCF" "$DOWNSAMPLED_VCF"
#
## Re-index
#tabix "$DOWNSAMPLED_VCF"
#
#
##1.9 Perform imputation using Beagle v5.5
#IMPUTED_VCF="${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_0mis_imiss_Group${G}_imputed_sites"
#
#java -Xmx340g -jar //home/hdenis/Programs/beagle/beagle.27Feb25.75f.jar  gt="$DOWNSAMPLED_VCF" out="$IMPUTED_VCF" gp=true ap=true ne=10000 iterations=12 nthreads=12  
#
#tabix "${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_0mis_imiss_Group${G}_imputed_sites.vcf.gz"
#
##1.10 Extract imputed genotypes at the masked positions and add it to the BED file 
#MASKED_BED="${OUTDIR}${BASE}_GQ${GQ}_${MISS}mis_imiss_Group${G}_masked_genotypes.bed"
#IMPUTED_BED="${OUTDIR}${BASE}_GQ${GQ}_${MISS}mis_imiss_Group${G}_imputed_genotypes.bed"
#
##Create a temporary query file 
#awk 'NR>1 {print $1":"$2"\t"$3}' "${MASKED_BED}" > "${MASKED_BED}_query_map.txt"
#
##Extract only genotypes for the masked sites 
#bcftools view -R <(cut -f1 "${MASKED_BED}_query_map.txt" | sort -u | tr ':' '\t') "${IMPUTED_VCF}.vcf.gz" | \
#bcftools query -f '%CHROM\t%POS\t[\t%SAMPLE=%GT]\n' > "${IMPUTED_BED}.tmp"
#
##Convert to long format for import in R
#awk '
#{
#    chrom=$1; pos=$2;
#
#    for(i=3;i<=NF;i++){
#        split($i,a,"=");
#        print chrom, pos, a[1], a[2]
#    }
#}' OFS="\t" "${IMPUTED_BED}.tmp" > "${IMPUTED_BED}"
#
##Cleanup 
#rm "${MASKED_BED}_query_map.txt"
#rm "${IMPUTED_BED}.tmp"
#
##Merge final files
#FINAL_GT_BED="${OUTDIR}${BASE}_GQ${GQ}_${MISS}mis_imiss_Group${G}_original_and_imputed_genotypes.bed"
#
#join -1 1 -2 1 \
#<(awk '{print $1":"$2":"$3, $0}' "${MASKED_BED}" | LC_ALL=C sort -k1,1) \
#<(awk '{print $1":"$2":"$3, $0}' "${IMPUTED_BED}" | LC_ALL=C sort -k1,1) \
#| awk '{
#    chrom=$2
#    pos=$3
#    sample=$4
#    orig_gt=$5
#    imp_gt=$NF
#
#    print chrom, pos, sample, orig_gt, imp_gt
#}' OFS="\t" \
#> "${FINAL_GT_BED}"
#
#rm "${MASKED_BED}"
#rm "${IMPUTED_BED}"
#
##1.11 Compute MAF from the original genotypes to assess effect of MAF filtering on imputation accuracy 
#plink --vcf "${INDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss_Group${G}.vcf.gz" --allow-extra-chr --out "${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss_Group${G}" --freq --const-fid --keep-allele-order --set-missing-var-ids @:#[Aspat] 
#
#rm "${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss_Group${G}.log"
#rm "${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss_Group${G}.nosex"
#
##Accuracy of imputation visualized using plot_imputation_accuracy.Rmd script 

################################################################################
########### 2. Imputation on the final dataset without downsampling ############
################################################################################

##Based on preliminary imputation accuracy tests, imputation accuracy is maximized for sites with GQ>15, 30% missingness and keeping all related individuals 
##Performing the imputation with Beagle or Shapeit5 + Beagle does not change the results therefore we only use Beagle for simplicity 
#
#INDIR="/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Assoc_studies_clean_data/Prefilter_data/"
#OUTDIR="/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Assoc_studies_clean_data/Postfilter_data/"
#
#G=${SLURM_ARRAY_TASK_ID}
#
#BASE="aspat_clean"
#
#GQ=15
#MISS=30
#FILT="_allrelated"
#
#INPUT_VCF="${INDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}.vcf.gz"
#IMPUTED_VCF="${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_shapeit5_phased_beagle_imputed"
#REFORMATED_VCF="${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_reformated.vcf.gz"
#
##2.1 Reformat for Beagle 
##Beagle produces errors when some genotypes have missing data represented as "." rather than "./." which is the case for some phased genotypes 
##Thus we will replace them using the script below 

#bcftools view "$INPUT_VCF" | \
#awk -F'\t' 'BEGIN {OFS="\t"} 
#/^#/ {print; next} 
#{
#    for (i=10; i<=NF; i++) { 
#        split($i, a, ":"); 
#        
#        if (a[1] == ".") {
#            a[1] = "./."
#        }
#
#        reconstructed = a[1]
#        for (j = 2; j <= length(a); j++) {
#            reconstructed = reconstructed ":" a[j]
#        }
#
#        $i = reconstructed
#    } 
#    print 
#}' | bgzip -c > "$REFORMATED_VCF"
#
#
##Re-index
#tabix "$REFORMATED_VCF"

##2.2 Perform phasing using shapeit5 
#PHASED_VCF="${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_shapeit5_phased.vcf.gz"

#for chr in scaffold_{1..14}; do
#  echo "Phasing $chr"
#  PHASED_VCF_CHR="${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_shapeit5_phased_${chr}.bcf"
#  
#  /home/hdenis/Programs/shapeit5_compiled/phase_common_static --input "$REFORMATED_VCF" --output "$PHASED_VCF_CHR" --log "${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_shapeit5_phased_${chr}.log"  --region "$chr" --thread 10 --output-format bcf 
#  
#done


##Aggregate vcf files together 
#bcftools concat \
#  ${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_shapeit5_phased_scaffold_*.bcf \
#  -Oz -o "$PHASED_VCF"
#
#bcftools index "$PHASED_VCF"
#
#rm "${OUTDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss${FILT}_Group${G}_shapeit5_phased_scaffold_*.vcf.gz"
#
##2.3 Perform imputation with Beagle 
#java -Xmx150g -jar //home/hdenis/Programs/beagle/beagle.27Feb25.75f.jar  gt="$PHASED_VCF" out="$IMPUTED_VCF" gp=true ap=true ne=10000 iterations=12 nthreads=12  
#
#tabix "${IMPUTED_VCF}.vcf.gz"




