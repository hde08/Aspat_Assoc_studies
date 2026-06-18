#!/bin/bash -l

#PBS -P d85
  
##Possible options are normal or hugemem
#PBS -q hugemem 

## The number of cpus specified should be a multiple of 48
#PBS -l ncpus=48 

#PBS -l walltime=48:00:00

## Raise to 380GB if needed 
#PBS -l mem=380GB 

#PBS -l storage=scratch/d85+gdata/hh5

#PBS -l wd

#PBS -o /home/600/hd9321/PBS_log/

#PBS -e /home/600/hd9321/PBS_log/

#Impute missing variants using BEAGLE 5.3 

INDIR="/scratch/d85/hd9321/Vcf_files/"
OUTDIR="/scratch/d85/hd9321/Vcf_files/Impute_accuracy/"
BASE="aspat_clean"
G="123"
cd $INDIR 

#1. Downsample some of the highest coverage individuals to assess accuracy of the imputation 

#source /g/data/hh5/public/apps/miniconda3/bin/activate base
conda activate vcftools 
module load bcftools

#The script has now been modified to perform the imputation on the set of loci with GQ>15
GQ="20"

##1.1 Compute missingness per sample and pick the 5 individuals per group with the lowest missingness

#Processing of global dataset 
vcftools --gzvcf "${INDIR}${BASE}_all_chr_SNP_filtered_2_GQ${GQ}_20mis_nomaf_Group${G}.vcf.gz" --out "${INDIR}${BASE}_all_chr_SNP_filtered_2_GQ${GQ}_20mis_nomaf_Group${G}"  --temp /scratch/d85/hd9321/tmp/ --missing-indv

> "${INDIR}${BASE}_all_chr_SNP_filtered_2_GQ${GQ}_20mis_nomaf_Group${G}.impute.filelist.txt"
GROUP_LIST=(Group1 Group2 Group3)
for GROUP in "${GROUP_LIST[@]}"; do
  cat "${INDIR}Group123_Global_GWAS_relat0.2_popfile.txt" | grep "$GROUP" | awk '{print $1}' > "${INDIR}Group123_Global_GWAS_relat0.2_popfile_${GROUP}_subset.txt"
  
  cat "${INDIR}${BASE}_all_chr_SNP_filtered_2_GQ${GQ}_20mis_nomaf_Group${G}.imiss" | grep -f "${INDIR}Group123_Global_GWAS_relat0.2_popfile_${GROUP}_subset.txt" |  tail -n +2 | sort -k5,5n | awk '{print $1}' | head -n 5 >> "${INDIR}${BASE}_all_chr_SNP_filtered_2_GQ${GQ}_20mis_nomaf_Group${G}.impute.filelist.txt"
done

#Processing of single population dataset 
#vcftools --gzvcf "${INDIR}${BASE}_all_chr_SNP_filtered_2_GQ${GQ}_20mis_nomaf_Group${G}.vcf.gz" --out "${INDIR}${BASE}_all_chr_SNP_filtered_2_GQ${GQ}_20mis_nomaf_Group${G}"  --temp /scratch/d85/hd9321/tmp/ --missing-indv
#
#tail -n +2 "${INDIR}${BASE}_all_chr_SNP_filtered_2_GQ${GQ}_20mis_nomaf_Group${G}.imiss" | sort -k5,5n | awk '{print $1}' | head -n 5 > "${INDIR}${BASE}_all_chr_SNP_filtered_2_GQ${GQ}_20mis_nomaf_Group${G}.impute.filelist.txt"


SAMPLE_LIST="${INDIR}${BASE}_all_chr_SNP_filtered_2${GQ}_20mis_nomaf_Group${G}.impute.filelist.txt"


#1.2 Downsample those individuals to 40% missingness (corresponding to the higher amount of missing data among individuals ) 
#For each downsampled invividual keep track of variants that have been downsampled 
DOWNSAMPLED_VCF_LIST=()
downsampling_percentage=0.6

for SAMPLE in $(cat ${SAMPLE_LIST}); do
    echo "Downsampling sample: ${SAMPLE}" 
        
    # Use bcftools to view the VCF for the specific sample and then downsample the genotypes
    bcftools view -s ${SAMPLE} "${INDIR}${BASE}_all_chr_SNP_filtered_2_GQ${GQ}_20mis_nomaf_Group${G}.vcf.gz" | \
    awk -v downsampling_percentage="$downsampling_percentage" -v bed_file="${OUTDIR}${SAMPLE}_GQ${GQ}_masked.bed" '
    BEGIN {OFS="\t"}
    # Keep header lines as is (those starting with "##" or "#")
    /^#/ {print $0; next}
    
    # For each VCF record, loop through the genotypes (starting from the 10th column)
    {
        # Initialize a flag to track if this site has any genotypes set to missing
        site_set_to_missing = 0
    
        # Loop through the genotype columns (10th column onwards)
        for (i=10; i<=NF; i++) {
            # Split the genotype information into the FORMAT fields and sample genotypes
            split($i, genotypes, ":")  # Split genotype field into GT and the rest
    
            # If the genotype is not missing (./.), randomly set it to missing based on the downsampling percentage
            if (genotypes[1] != "./.") {
                rand_val = rand()
                if (rand_val > downsampling_percentage) {
                    genotypes[1] = "./." # Set genotype to missing
                    reconstructed = ""
                    for (j = 2; j in genotypes; j++) {
                        reconstructed = reconstructed ":" genotypes[j]
                    }
                    $i = genotypes[1] reconstructed  # Rebuild the genotype field with missing value
                    site_set_to_missing = 1  # Mark that this site has been downsampled to missing
                }
            }
        }
        
        # If any genotype was set to missing, write the site coordinates to the BED file
        if (site_set_to_missing == 1) {
            # Assuming VCF columns: CHROM, POS (1-based), REF, ALT (columns 1,2)
            print $1, $2-1, $2 > bed_file  # Write chromosome, start (POS-1), and end (POS) to the BED file
        }
        
        # Print the VCF record (downsampled genotype)
        print $0
    }
    ' > "${OUTDIR}${SAMPLE}_GQ${GQ}.bcf"
    
    echo "Downsampling complete! Output written to $OUTPUT_VCF"
    echo "Missing sites written to $BED_FILE"
    
    #Convert back the bcf to vcf format 
    bcftools view -O z -o "${OUTDIR}${SAMPLE}_GQ${GQ}.vcf.gz" "${OUTDIR}${SAMPLE}_GQ${GQ}.bcf"
    
    #Change sample name to include the downsampled info 
    echo "${SAMPLE}_downsampled" >  "${OUTDIR}${SAMPLE}_reheader.txt"
    bcftools reheader -s "${OUTDIR}${SAMPLE}_reheader.txt" -o "${OUTDIR}${SAMPLE}_GQ${GQ}_downsampled.vcf.gz" "${OUTDIR}${SAMPLE}_GQ${GQ}.vcf.gz"
    mv "${OUTDIR}${SAMPLE}_GQ${GQ}_downsampled.vcf.gz" "${OUTDIR}${SAMPLE}_GQ${GQ}.vcf.gz"
    
    #Re-index vcf file 
    /home/600/hd9321/Programs/htslib/tabix "${OUTDIR}${SAMPLE}_GQ${GQ}.vcf.gz"
    
    #Remove bcf file 
    rm "${OUTDIR}${SAMPLE}_GQ${GQ}.bcf"
    
    #Add to the downsampled list 
    DOWNSAMPLED_VCF_LIST+=("${OUTDIR}${SAMPLE}_GQ${GQ}.vcf.gz")
    
done 

#1.3 Add those downsampled vcf to the general vcf file before performing imputation
BASE_VCF="${INDIR}${BASE}_all_chr_SNP_filtered_2_GQ${GQ}_20mis_nomaf_Group${G}.vcf.gz"
VCF_FILES=$(cat "$DOWNSAMPLED_VCF_LIST")
VCF_FILES="${DOWNSAMPLED_VCF_LIST[@]} ${BASE_VCF}"

#Make sure all files have their index 
/home/600/hd9321/Programs/htslib/tabix $BASE_VCF


bcftools merge $VCF_FILES -O z -o "${INDIR}${BASE}_all_chr_SNP_filtered_2_GQ${GQ}_20mis_nomaf_withdownsampled_Group${G}.vcf.gz"


#Beagle produces errors when some genotypes have missing data represented as "." rather than "./." which is the case for some phased genotypes 
#Thus we will replace them using the script below 
zcat "${INDIR}${BASE}_all_chr_SNP_filtered_2_GQ${GQ}_20mis_nomaf_withdownsampled_Group${G}.vcf.gz" | \
awk -F'\t' 'BEGIN {OFS="\t"} 
/^#/ {print; next} 
{
    for (i=10; i<=NF; i++) { 
        split($i, a, ":"); 
        if (a[1] == ".") a[1] = "./.";  # Change missing GT to ./.
        reconstructed = ""
        for (j = 2; j in a; j++) {
          reconstructed = reconstructed ":" a[j]
        }
        $i = a[1] reconstructed; 
    } 
    print 
}' | /home/600/hd9321/Programs/htslib/bgzip > "${INDIR}${BASE}_all_chr_SNP_filtered_2_GQ${GQ}_20mis_nomaf_withdownsampled_Group${G}_reformated.vcf.gz"

#Re-index newly created vcf file 
/home/600/hd9321/Programs/htslib/tabix "${INDIR}${BASE}_all_chr_SNP_filtered_2_GQ${GQ}_20mis_nomaf_withdownsampled_Group${G}_reformated.vcf.gz"



#1.4 Perform the imputation on the total sets of samples, including those downsampled in silico 
#Try beagle 5.5 instead as 5.3 is not outputting genotypes likelihood 

#Beagle version 5 and above have weird behavior were genotypes posterior probabilities are only outputted if the site is completely missing in the samples (i.e. not genotyped) but present in the reference panel. 
#To get those posterior probabilities donwgrading to beagle 4.0 is required 

start=`date +%s`
echo start imputing genotypes 

#v5.5
java -Xmx340g -jar /home/600/hd9321/Programs/beagle.17Dec24.224.jar gt="${INDIR}${BASE}_all_chr_SNP_filtered_2_GQ${GQ}_20mis_nomaf_withdownsampled_Group${G}_reformated.vcf.gz" out="${INDIR}${BASE}_all_chr_SNP_filtered_2_GQ${GQ}_0mis_imputed_nomaf_withdownsampled_Group${G}" gp=true ap=true ne=10000 iterations=12 nthreads=48  

#java -Xmx340g -jar /home/600/hd9321/Programs/beagle.17Dec24.224.jar gt="${INDIR}${BASE}_scaffold1_SNP_filtered_2_20mis_nomaf_Group${G}_reformated.vcf.gz" out="${INDIR}${BASE}_scaffold1_SNP_filtered_2_0mis_imputed_nomaf_Group${G}" gp=true ap=true ne=10000 iterations=12 nthreads=48  

#v5.1
#java -Xmx340g -jar /home/600/hd9321/Programs/beagle.18May20.d20.jar gt="${INDIR}${BASE}_all_chr_SNP_filtered_2_20mis_nomaf_withdownsampled_Group${G}_reformated.vcf.gz" out="${INDIR}${BASE}_all_chr_SNP_filtered_2_0mis_imputed_nomaf_withdownsampled_Group${G}_v5.1" gp=true ne=10000 iterations=12 nthreads=48  

#v4.1
#java -Xmx340g -jar /home/600/hd9321/Programs/beagle.r1399.jar gt="${INDIR}${BASE}_all_chr_SNP_filtered_2${GQ}_20mis_nomaf_withdownsampled_Group${G}_reformated.vcf.gz" out="${INDIR}${BASE}_all_chr_SNP_filtered_2${GQ}_0mis_imputed_nomaf_withdownsampled_Group${G}_v4.1" gprobs=true phase-its=12 nthreads=48


end=`date +%s`
echo Execution time was `expr $(( ($end - $start) / 60))` minutes. 

#Re-index imputed vcf file 
/home/600/hd9321/Programs/htslib/tabix "${INDIR}${BASE}_all_chr_SNP_filtered_2_GQ${GQ}_0mis_imputed_nomaf_withdownsampled_Group${G}.vcf.gz"


#1.5 Assess imputation accuracy through concordance of imputed and initially obtained genotypes
#Create file to store imputation info 
ACCURACY_FILE="${OUTDIR}Group${G}_imputation_accuracy${GQ}.txt"
echo -e "Nsites\tSample\tMatching sites\tTotal sites\tProportion matching\tMatching non reference sites\tTotal non reference sites\tProportion matching non-reference\tPearson correlation (r)\tR² (Imputation Accuracy)" > $ACCURACY_FILE

SAMPLE_LIST="${INDIR}${BASE}_all_chr_SNP_filtered_2_GQ${GQ}_20mis_nomaf_Group${G}.impute.filelist.txt"
for SAMPLE in $(cat ${SAMPLE_LIST}); do
  BED_FILE="${OUTDIR}${SAMPLE}_GQ${GQ}_masked.bed"
  OUTPUT_FILE="${OUTDIR}${SAMPLE}_imputed_genotypes.txt"
  VCF_FILE="${INDIR}${BASE}_all_chr_SNP_filtered_2_GQ${GQ}_0mis_imputed_nomaf_withdownsampled_Group${G}.vcf.gz"
  
  NSITES=$(bcftools view -H "${VCF_FILE}" | wc -l)
  
  # Filter VCF to retain only sites present in the BED file
  bcftools view -R "$BED_FILE" "$VCF_FILE" -Oz -o "${OUTDIR}${SAMPLE}_GQ${GQ}_imputed_tmp.vcf.gz"
  bcftools index "${OUTDIR}${SAMPLE}_GQ${GQ}_imputed_tmp.vcf.gz"

  # Extract genotypes for SAMPLE and SAMPLE_downsampled
  DOWNSAMPLED="${SAMPLE}_downsampled"
  bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t[%GT\t]\n' -s "$SAMPLE,$DOWNSAMPLED" "${OUTDIR}${SAMPLE}_GQ${GQ}_imputed_tmp.vcf.gz" > "$OUTPUT_FILE"

  rm "${OUTDIR}${SAMPLE}${GQ}_imputed_tmp.vcf.gz"
  rm "${OUTDIR}${SAMPLE}${GQ}_imputed_tmp.vcf.gz.csi"
  
  # Compute imputation accuracy 
  total_sites=0
  matching_sites=0
  non_ref_sites=0
  matching_non_ref_sites=0

  awk -v ACCURACY_FILE="$ACCURACY_FILE" -v SAMPLE="$SAMPLE" -v NSITES=$NSITES 'NR > 1 {  # Skip header
    # Convert phased genotypes (e.g., 0|0, 0|1, 1|1) to numeric values
    # 0|0 -> 0, 0|1 -> 1, 1|1 -> 2
    if ($5 == "0|0") { $5 = 0 }
    else if ($5 == "0|1" || $5 == "1|0") { $5 = 1 }
    else if ($5 == "1|1") { $5 = 2 }
    
    if ($6 == "0|0") { $6 = 0 }
    else if ($6 == "0|1" || $6 == "1|0") { $6 = 1 }
    else if ($6 == "1|1") { $6 = 2 }

    # Ensure genotype values are numeric (0, 1, or 2)
    if ($5 ~ /^[012]$/ && $6 ~ /^[012]$/) {
        true_sum += $5
        imputed_sum += $6
        true_sq_sum += $5 * $5
        imputed_sq_sum += $6 * $6
        true_imputed_sum += $5 * $6
        
        if ($5 == $6) {matching_sites++}  # Compare GT columns
        total_sites++
        
        if ($5 != 0) {  # Non-reference site
            non_ref_sites++
            if ($5 == $6) {matching_non_ref_sites++}  # Match at non-reference site
        }
    }
  } END {
    if (total_sites > 0) {
        mean_true = true_sum / total_sites
        mean_imputed = imputed_sum / total_sites
        
        numerator = true_imputed_sum - total_sites * mean_true * mean_imputed
        denominator = sqrt((true_sq_sum - total_sites * mean_true^2) * (imputed_sq_sum - total_sites * mean_imputed^2))
        
        if (denominator != 0) {
            # Pearsons correlation coefficient
            r = numerator / denominator  
            # R²
            r2 = r * r  
        } else {
            r = "undefined"
            r2 = "undefined"
        }

        proportion_matching_non_ref = (non_ref_sites > 0) ? matching_non_ref_sites / non_ref_sites : "undefined"
        
        # Output summary to console
        print "Sample:", ARGV[1]
        print "Matching sites:", matching_sites
        print "Total sites:", total_sites
        print "Proportion matching:", matching_sites / total_sites
        print "Proportion matching non-reference:", proportion_matching_non_ref
        print "Pearson correlation (r):", r
        print "R² (Imputation Accuracy):", r2
        print "----------------------"

        # Write to file
        print "\t" NSITES "\t" SAMPLE "\t" matching_sites "\t" total_sites "\t" (matching_sites / total_sites) "\t" matching_non_ref_sites "\t" non_ref_sites "\t" proportion_matching_non_ref "\t" r "\t" r2 >> ACCURACY_FILE

    } else {
        print "No valid sites found in", ARGV[1]
    }
  }' "$OUTPUT_FILE"

  rm "$OUTPUT_FILE"
done




#Re-assess imputation accuracy after performing MAF>0.05 filtering 
#vcftools --gzvcf "${INDIR}${BASE}_all_chr_SNP_filtered_2_0mis_imputed_nomaf_withdownsampled_Group${G}.vcf.gz" --maf 0.05 --recode --recode-INFO-all --stdout | /home/600/hd9321/Programs/htslib/bgzip -c > "${INDIR}${BASE}_all_chr_SNP_filtered_2_0mis_imputed_maf0.05_withdownsampled_Group${G}.vcf.gz"
#
#/home/600/hd9321/Programs/htslib/tabix "${INDIR}${BASE}_all_chr_SNP_filtered_2_0mis_imputed_maf0.05_withdownsampled_Group${G}.vcf.gz"


#ACCURACY_FILE="${OUTDIR}Group${G}_maf0.05_imputation_accuracy.txt"
#echo -e "Sample\tMatching sites\tTotal sites\tProportion matching\tProportion matching non-reference\tPearson correlation (r)\tR² (Imputation Accuracy)" > $ACCURACY_FILE
#
#SAMPLE_LIST="${INDIR}${BASE}_all_chr_SNP_filtered_2_20mis_nomaf_Group${G}.impute.filelist.txt"
#for SAMPLE in $(cat ${SAMPLE_LIST}); do
#  BED_FILE="${OUTDIR}${SAMPLE}_GQ20_masked.bed"
#  OUTPUT_FILE="${OUTDIR}${SAMPLE}_imputed_genotypes.txt"
#  VCF_FILE="${INDIR}${BASE}_all_chr_SNP_filtered_2_0mis_imputed_maf0.05_withdownsampled_Group${G}.vcf.gz"
#  
#  # Filter VCF to retain only sites present in the BED file
#  bcftools view -R "$BED_FILE" "$VCF_FILE" -Oz -o "${OUTDIR}${SAMPLE}_Q20_imputed_tmp.vcf.gz"
#  bcftools index "${OUTDIR}${SAMPLE}_Q20_imputed_tmp.vcf.gz"
#
#  # Extract genotypes for SAMPLE and SAMPLE_downsampled
#  DOWNSAMPLED="${SAMPLE}_downsampled"
#  bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t[%GT\t]\n' -s "$SAMPLE,$DOWNSAMPLED" "${OUTDIR}${SAMPLE}_Q20_imputed_tmp.vcf.gz" > "$OUTPUT_FILE"
#
#  rm "${OUTDIR}${SAMPLE}_Q20_imputed_tmp.vcf.gz"
#  rm "${OUTDIR}${SAMPLE}_Q20_imputed_tmp.vcf.gz.csi"
#  
#  # Compute imputation accuracy 
#  total_sites=0
#  matching_sites=0
#  non_ref_sites=0
#  matching_non_ref_sites=0
#
#  awk -v ACCURACY_FILE="$ACCURACY_FILE" -v SAMPLE="$SAMPLE" 'NR > 1 {  # Skip header
#    # Convert phased genotypes (e.g., 0|0, 0|1, 1|1) to numeric values
#    # 0|0 -> 0, 0|1 -> 1, 1|1 -> 2
#    if ($5 == "0|0") { $5 = 0 }
#    else if ($5 == "0|1" || $5 == "1|0") { $5 = 1 }
#    else if ($5 == "1|1") { $5 = 2 }
#    
#    if ($6 == "0|0") { $6 = 0 }
#    else if ($6 == "0|1" || $6 == "1|0") { $6 = 1 }
#    else if ($6 == "1|1") { $6 = 2 }
#
#    # Ensure genotype values are numeric (0, 1, or 2)
#    if ($5 ~ /^[012]$/ && $6 ~ /^[012]$/) {
#        true_sum += $5
#        imputed_sum += $6
#        true_sq_sum += $5 * $5
#        imputed_sq_sum += $6 * $6
#        true_imputed_sum += $5 * $6
#        
#        if ($5 == $6) {matching_sites++}  # Compare GT columns
#        total_sites++
#        
#        if ($5 != 0) {  # Non-reference site
#            non_ref_sites++
#            if ($5 == $6) {matching_non_ref_sites++}  # Match at non-reference site
#        }
#    }
#  } END {
#    if (total_sites > 0) {
#        mean_true = true_sum / total_sites
#        mean_imputed = imputed_sum / total_sites
#        
#        numerator = true_imputed_sum - total_sites * mean_true * mean_imputed
#        denominator = sqrt((true_sq_sum - total_sites * mean_true^2) * (imputed_sq_sum - total_sites * mean_imputed^2))
#        
#        if (denominator != 0) {
#            # Pearsons correlation coefficient
#            r = numerator / denominator  
#            # R²
#            r2 = r * r  
#        } else {
#            r = "undefined"
#            r2 = "undefined"
#        }
#
#        proportion_matching_non_ref = (non_ref_sites > 0) ? matching_non_ref_sites / non_ref_sites : "undefined"
#        
#        # Output summary to console
#        print "Sample:", ARGV[1]
#        print "Matching sites:", matching_sites
#        print "Total sites:", total_sites
#        print "Proportion matching:", matching_sites / total_sites
#        print "Proportion matching non-reference:", proportion_matching_non_ref
#        print "Pearson correlation (r):", r
#        print "R² (Imputation Accuracy):", r2
#        print "----------------------"
#
#        # Write to file
#        print SAMPLE "\t" matching_sites "\t" total_sites "\t" (matching_sites / total_sites) "\t" proportion_matching_non_ref "\t" r "\t" r2 >> ACCURACY_FILE
#
#    } else {
#        print "No valid sites found in", ARGV[1]
#    }
#  }' "$OUTPUT_FILE"
#
#  rm "$OUTPUT_FILE"
#done

#Assess accuracy with different levels of filtering based on Genotype probability field (GP) (none, 0.9 and 0.95)
#Also assess number of SNPs removed based on different thresholds 
#For this part genotypes are imputed using Beagle 4.1 

#/home/600/hd9321/Programs/htslib/tabix "${INDIR}${BASE}_all_chr_SNP_filtered_2_0mis_imputed_nomaf_withdownsampled_Group${G}_v4.1.vcf.gz"

#ACCURACY_FILE="${OUTDIR}Group${G}_nomaf_imputation_accuracy_v4.1_v2.txt"
##echo -e "GenoProb\tNsites\tSample\tMatching sites\tTotal sites\tProportion matching\tMatching non reference sites\tTotal non reference sites\tProportion matching non-reference\tPearson correlation (r)\tR² (Imputation Accuracy)" > $ACCURACY_FILE
#
#SAMPLE_LIST="${INDIR}${BASE}_all_chr_SNP_filtered_2_20mis_nomaf_Group${G}.impute.filelist.txt"
#
#GENO_PROBS=(0.5 0.75)
#for P in ${GENO_PROBS[@]};
#    do
#    
##    if [[ ! -f "${INDIR}${BASE}_all_chr_SNP_filtered_2_0mis_imputed_nomaf_withdownsampled_Group${G}_v4.1_genoprob${P}.vcf.gz" ]]; then
##      echo "File does not exist: $FILE"
##      #Remove variants that have a genotype probability below threshold and Remove sites that now have missing data 
##      bcftools +setGT "${INDIR}${BASE}_all_chr_SNP_filtered_2_0mis_imputed_nomaf_withdownsampled_Group${G}_v4.1.vcf.gz" -- -t q -n . -e "FORMAT/GP>=${P}" | \
##      bcftools view -e 'GT="./."' -O z -o "${INDIR}${BASE}_all_chr_SNP_filtered_2_0mis_imputed_nomaf_withdownsampled_Group${G}_v4.1_genoprob${P}.vcf.gz"
##    else
##      echo "File already exists, skipping."
##    fi
#    
##    
##    
#    /home/600/hd9321/Programs/htslib/tabix "${INDIR}${BASE}_all_chr_SNP_filtered_2_0mis_imputed_nomaf_withdownsampled_Group${G}_v4.1_genoprob${P}.vcf.gz"
#    
#    #Count sites after this filtering 
#    NSITES=$(bcftools view -H "${INDIR}${BASE}_all_chr_SNP_filtered_2_0mis_imputed_nomaf_withdownsampled_Group${G}_v4.1_genoprob${P}.vcf.gz" | wc -l)
#    
#    #Compute the accuracy as before, including different levels of genotypes filtering 
#    for SAMPLE in $(cat ${SAMPLE_LIST}); do
#    BED_FILE="${OUTDIR}${SAMPLE}_GQ20_masked.bed"
#    OUTPUT_FILE="${OUTDIR}${SAMPLE}_imputed_genotypes.txt"
#    VCF_FILE="${INDIR}${BASE}_all_chr_SNP_filtered_2_0mis_imputed_nomaf_withdownsampled_Group${G}_v4.1_genoprob${P}.vcf.gz"
#    
#    # Filter VCF to retain only sites present in the BED file
#    bcftools view -R "$BED_FILE" "$VCF_FILE" -Oz -o "${OUTDIR}${SAMPLE}_Q20_imputed_tmp.vcf.gz"
#    bcftools index "${OUTDIR}${SAMPLE}_Q20_imputed_tmp.vcf.gz"
#  
#    # Extract genotypes for SAMPLE and SAMPLE_downsampled
#    DOWNSAMPLED="${SAMPLE}_downsampled"
#    bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t[%GT\t]\n' -s "$SAMPLE,$DOWNSAMPLED" "${OUTDIR}${SAMPLE}_Q20_imputed_tmp.vcf.gz" > "$OUTPUT_FILE"
#  
#    rm "${OUTDIR}${SAMPLE}_Q20_imputed_tmp.vcf.gz"
#    rm "${OUTDIR}${SAMPLE}_Q20_imputed_tmp.vcf.gz.csi"
#    
#    # Compute imputation accuracy 
#    total_sites=0
#    matching_sites=0
#    non_ref_sites=0
#    matching_non_ref_sites=0
#  
#    awk -v ACCURACY_FILE="$ACCURACY_FILE" -v SAMPLE="$SAMPLE" -v PROB="$P" -v NSITES="$NSITES" 'NR > 1 {  # Skip header
#      # Convert phased genotypes (e.g., 0|0, 0|1, 1|1) to numeric values
#      # 0|0 -> 0, 0|1 -> 1, 1|1 -> 2
#      if ($5 == "0|0") { $5 = 0 }
#      else if ($5 == "0|1" || $5 == "1|0") { $5 = 1 }
#      else if ($5 == "1|1") { $5 = 2 }
#      
#      if ($6 == "0|0") { $6 = 0 }
#      else if ($6 == "0|1" || $6 == "1|0") { $6 = 1 }
#      else if ($6 == "1|1") { $6 = 2 }
#  
#      # Ensure genotype values are numeric (0, 1, or 2)
#      if ($5 ~ /^[012]$/ && $6 ~ /^[012]$/) {
#          true_sum += $5
#          imputed_sum += $6
#          true_sq_sum += $5 * $5
#          imputed_sq_sum += $6 * $6
#          true_imputed_sum += $5 * $6
#          
#          if ($5 == $6) {matching_sites++}  # Compare GT columns
#          total_sites++
#          
#          if ($5 != 0) {  # Non-reference site
#              non_ref_sites++
#              if ($5 == $6) {matching_non_ref_sites++}  # Match at non-reference site
#          }
#      }
#    } END {
#      if (total_sites > 0) {
#          mean_true = true_sum / total_sites
#          mean_imputed = imputed_sum / total_sites
#          
#          numerator = true_imputed_sum - total_sites * mean_true * mean_imputed
#          denominator = sqrt((true_sq_sum - total_sites * mean_true^2) * (imputed_sq_sum - total_sites * mean_imputed^2))
#          
#          if (denominator != 0) {
#              # Pearsons correlation coefficient
#              r = numerator / denominator  
#              # R²
#              r2 = r * r  
#          } else {
#              r = "undefined"
#              r2 = "undefined"
#          }
#  
#          proportion_matching_non_ref = (non_ref_sites > 0) ? matching_non_ref_sites / non_ref_sites : "undefined"
#          
#          # Output summary to console
#          print "Sample:", ARGV[1]
#          print "Genotype Probability Threshold:", PROB
#          print "Nsites retained:", NSITES
#          print "Matching sites:", matching_sites
#          print "Total sites:", total_sites
#          print "Proportion matching:", matching_sites / total_sites
#          print "Proportion matching non-reference:", proportion_matching_non_ref
#          print "Pearson correlation (r):", r
#          print "R² (Imputation Accuracy):", r2
#          print "----------------------"
#  
#          # Write to file
#          print PROB "\t" NSITES "\t" SAMPLE "\t" matching_sites "\t" total_sites "\t" (matching_sites / total_sites) "\t" matching_non_ref_sites "\t" non_ref_sites "\t" proportion_matching_non_ref "\t" r "\t" r2 >> ACCURACY_FILE
#  
#      } else {
#          print "No valid sites found in", ARGV[1]
#      }
#    }' "$OUTPUT_FILE"
#  
#    rm "$OUTPUT_FILE"
#  done
#    
#    
#done
#





#bcftools query -f '%CHROM\t%POS\t%ID\t%REF\t%ALT\t%QUAL\t%FILTER\t%INFO\t%FORMAT\t[%SAMPLE\t%GT\t%AD\t%DP\t%GQ\t%PL]\n' -r scaffold_1:10932494 -s CB3-20_pe_aln_Amilleporav3 "${INDIR}${BASE}_all_chr_SNP_filtered_2_20mis_nomaf_withdownsampled_Group${G}_reformated.vcf.gz"

#1.6 Remove the artificially downsampled individuals from the final vcf file with no missing data 
#vcftools --gzvcf "${INDIR}${BASE}_all_chr_SNP_filtered_2_0mis_imputed_nomaf_withdownsampled_Group${G}.vcf.gz" --maf 0.05 --recode --recode-INFO-all --stdout | /home/600/hd9321/Programs/htslib/bgzip -c > "${INDIR}${BASE}_all_chr_SNP_filtered_2_0mis_imputed_maf0.05_Group${G}.vcf.gz"

#1.7 change the header Append previous header to newly generated file as it is discarded by beagle 



#1.7 Filter file with imputed genotypes for MAF and max genotype frequency



#The final file is now ready for use in GEA analyses 




############## Debugging ################

#Repeat the procedure for scaffold_1
#Beagle seems to produce errors when some genotypes have missing data represented as "." rather than "./." which is the case for some phased genotypes 
#Thus we will replace them using the script below 
#
#zcat "${INDIR}${BASE}_scaffold1_SNP_filtered_2_20mis_nomaf_Group${G}.vcf.gz" | \
#awk -F'\t' 'BEGIN {OFS="\t"} 
#/^#/ {print; next} 
#{
#    for (i=10; i<=NF; i++) { 
#        split($i, a, ":"); 
#        if (a[1] == ".") a[1] = "./.";  # Change missing GT to ./.
#        reconstructed = ""
#        for (j = 2; j in a; j++) {
#          reconstructed = reconstructed ":" a[j]
#        }
#        $i = a[1] reconstructed; 
#    } 
#    print 
#}' | /home/600/hd9321/Programs/htslib/bgzip > "${INDIR}${BASE}_scaffold1_SNP_filtered_2_20mis_nomaf_Group${G}_reformated.vcf.gz"
#
##Re-index newly created vcf file 
#/home/600/hd9321/Programs/htslib/tabix "${INDIR}${BASE}_scaffold1_SNP_filtered_2_20mis_nomaf_Group${G}_reformated.vcf.gz"












