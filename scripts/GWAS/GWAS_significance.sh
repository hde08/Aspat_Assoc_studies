#!/bin/bash

#This script performs permutation test in a GWAS to determine genome wide significance threshold


#PATH
INDIR="/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Vcf_files/GWAS_files/"
BASE="aspat_clean"
OUTDIR="/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Assoc_studies_outputs/GEMMA/GWAS_significance/"

REFDIR="/nvme/disk0/lecellier_data/WGS_GBR_data/Ref_genomes/"
REF="Amil_scaffolds_final_v3"

#Other parameter arguments are inherited from parent script

#To determine an appropriate significance threshold for this dataset we create N=1000 permuted datasets were phenotype values are randomly shuffled across individuals
#Then we pick the minimal p-value for each permutation and save it into a file
#We use the 95th percentile of -log10(p-value) as our Genome Wide Significance threshold

#Extract phenotype values
PEDFILE="${INDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}_relat${r}_geno_pheno_${p}.ped"
awk '{print $6}' "$PEDFILE" > "${OUTDIR}Group${G}_GQ${g}_relat${r}_${p}_pheno_values.txt"

#Re-initizalize the min pvalue file
#rm "${OUTDIR}Group${G}_GQ${g}_relat${r}_Chl_ED50_${p}_${m}_shuffled_minpvalues.txt"

for i in $(seq 1 $N_PERMUTATION)
  do
  
  echo "Shuffled GWAS number $i"
  
  #For each replicate, we shuffle phenotype values among individuals 
  shuf "${OUTDIR}Group${G}_GQ${g}_relat${r}_${p}_pheno_values.txt" > "${OUTDIR}Group${G}_GQ${g}_relat${r}_${p}_pheno_values_shuffled.txt"
  paste -d ' ' <(cut -d' ' -f1-5 "$PEDFILE") "${OUTDIR}Group${G}_GQ${g}_relat${r}_${p}_pheno_values_shuffled.txt" <(cut -d' ' -f7- "$PEDFILE") > "${PEDFILE%.ped}_shuffled.ped"
  
  #Recreate corresponding bim and fam files
  plink --ped ${INDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}_relat${r}_geno_pheno_${p}_shuffled.ped --map ${INDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}_relat${r}.map --allow-extra-chr --const-fid --make-bed --out ${INDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}_relat${r}_geno_pheno_${p}_shuffled

  #Now we run a GWAS and save the results (we use the model, phenotype etc. specified in the parent script 
  if [ "$m" = "lm" ]; then
      echo "Running a standard linear model"
      /home/hdenis/Programs/gemma-0.98.5-linux-static-AMD64 -bfile ${INDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}_relat${r}_geno_pheno_${p}_shuffled -lm 1 -outdir ${OUTDIR} -o Group${G}_GQ${g}_relat${r}_Chl_ED50_${p}_lm_shuffled_${i}
      
      rm ${OUTDIR}Group${G}_GQ${g}_relat${r}_Chl_ED50_${p}_lm_shuffled_${i}.log.txt
      
    elif [ "$m" = "lmm" ]; then
      echo "Running a linear mixed model"
      /home/hdenis/Programs/gemma-0.98.5-linux-static-AMD64 -bfile ${INDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}_relat${r}_geno_pheno_${p}_shuffled -k ${INDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}_relat${r}_${p}.cXX.txt -lmm 1 -outdir ${OUTDIR} -o Group${G}_GQ${g}_relat${r}_Chl_ED50_${p}_lmm_shuffled_${i}
      
      rm ${OUTDIR}Group${G}_GQ${g}_relat${r}_Chl_ED50_${p}_lmm_shuffled_${i}.log.txt
    
    else
      echo "Running a linear mixed model with covariates"
      /home/hdenis/Programs/gemma-0.98.5-linux-static-AMD64 -bfile ${INDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}_relat${r}_geno_pheno_${p}_shuffled -k ${INDIR}Imputed_files/${BASE}_all_chr_SNP_filtered_2_GQ${g}_0mis_imputed_maf0.05_maxgeno95_Group${G}_relat${r}_${p}.cXX.txt -c "/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Vcf_files/GWAS_files/Variables/Covariates_symb_DHWcol_Group${G}_GQ${g}_relat${r}_${p}.txt" -lmm 1 -outdir ${OUTDIR} -o Group${G}_GQ${g}_relat${r}_Chl_ED50_${p}_lmm_covar_shuffled_${i}
      
      rm ${OUTDIR}Group${G}_GQ${g}_relat${r}_Chl_ED50_${p}_lmm_covar_shuffled_${i}.log.txt
    fi
    
    #We extract the minimal pvalue from the output file and store it in a new file 
    OUTPUT="${OUTDIR}Group${G}_GQ${g}_relat${r}_Chl_ED50_${p}_${m}_shuffled_${i}.assoc.txt"
    awk '
NR == 1 { next } 
$12 ~ /^[0-9.eE+-]+$/ && $12+0 > 0 {
    if (min == "" || $12+0 < min)
        min = $12+0
}
END { print (min == "") ? "No valid p-values" : min }
' "${OUTPUT}" >> "${OUTDIR}Group${G}_GQ${g}_relat${r}_Chl_ED50_${p}_${m}_shuffled_minpvalues.txt"

    
    #rm $OUTPUT

  echo "Run completed" 
done

#Remove intermediate files
rm "${PEDFILE%.ped}_shuffled.ped"
rm "${PEDFILE%.ped}_shuffled.fam"
rm "${PEDFILE%.ped}_shuffled.log"
rm "${PEDFILE%.ped}_shuffled.bed"
rm "${PEDFILE%.ped}_shuffled.bim"
rm "${PEDFILE%.ped}_shuffled.nosex"
rm "${OUTDIR}Group${G}_GQ${g}_relat${r}_${p}_pheno_values_shuffled.txt"