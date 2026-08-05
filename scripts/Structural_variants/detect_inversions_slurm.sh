#!/bin/bash
#Execute file : sbatch /home/hdenis/Github/Aspat_Assoc_studies/scripts/variant_filtration_imputation/detect_inversions_slurm.sh

##SBATCH --clusters=dell_r740xd

### partition
#SBATCH --nodelist=nea-sms
#SBATCH --partition=lake

### JOB NAME
#SBATCH -J INV

### WALLTIME
#SBATCH -t 3-00:00:00

#MEMORY
#SBATCH --mem=10G # RAM per job given in megabytes (M), gigabytes (G), or terabytes (T)


#Output and error directory
#SBATCH -o /home/hdenis/Slurm/inv_%A_%a.o   #Standard output 
#SBATCH -e /home/hdenis/Slurm/inv_%A_%a.e     # standard error

#SBATCH --nodes=1               # use 1 node
#SBATCH --ntasks-per-node=1     # use 1 for single and multi core jobs
#SBATCH --cpus-per-task=1		# number of cores per job

#SBATCH --array=2-4%4       	# job array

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

#1. Prefilter VCF files to investigate local population structure along the genome 
#Retain sites with <20% missingness and MAF>0.05

INDIR="/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Assoc_studies_clean_data/Prefilter_data/"
OUTDIR="/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Assoc_studies_clean_data/Local_structure_data/"
BASE="aspat_clean"

G=${SLURM_ARRAY_TASK_ID}

#Remove related individuals and perform MAF filtering
KEEP_SAMPLES="${INDIR}${BASE}_filtered_2_relat0.2_Group${G}.plinkformat.filelist.txt"

#Filter VCF files using plink 
plink --vcf "${INDIR}${BASE}_all_chr_SNP_GQ20_20mis_imiss_Group${G}.vcf.gz" --keep "${KEEP_SAMPLES}"  --allow-extra-chr --maf 0.05 --out "${OUTDIR}${BASE}_all_chr_SNP_GQ20_20mis_maf0.05_Group${G}" --const-fid --keep-allele-order --make-bed --recode vcf-iid bgz --set-missing-var-ids @:#[Aspat] 

#Recode to tped for import with lostruct
plink --vcf "${OUTDIR}${BASE}_all_chr_SNP_GQ20_20mis_maf0.05_Group${G}.vcf.gz" --recode transpose --const-fid --keep-allele-order --allow-extra-chr --out "${OUTDIR}${BASE}_all_chr_SNP_GQ20_20mis_maf0.05_Group${G}" --set-missing-var-ids @:#[Aspat] 

#Remove unecessary files
rm "${OUTDIR}${BASE}_all_chr_SNP_GQ20_20mis_maf0.05_Group${G}.nosex"
rm "${OUTDIR}${BASE}_all_chr_SNP_GQ20_20mis_maf0.05_Group${G}.log"


#2. Create subset of the SNP data for each region delineated using pcadapt 
tail -n +2 "${OUTDIR}region_coordinates_Group${G}_pcadapt.txt" | \
while read region chr start end size; do
  plink --bfile "${OUTDIR}${BASE}_all_chr_SNP_GQ20_20mis_maf0.05_Group${G}" \
        --chr $chr \
        --from-bp $start \
        --to-bp $end \
        --const-fid \
        --keep-allele-order \
        --allow-extra-chr \
        --make-bed \
        --out "${OUTDIR}${BASE}_all_chr_SNP_GQ20_20mis_maf0.05_Group${G}_region_${region}" \
        --set-missing-var-ids @:#[Aspat] 
        
  rm "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ20_20mis_maf0.05_Group${G}_region_${region}.nosex"
  rm "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ20_20mis_maf0.05_Group${G}_region_${region}.log"
done

#3. Compute heterosigosity within the region R9 which is a putative inversion
plink --bfile "${OUTDIR}${BASE}_all_chr_SNP_GQ20_20mis_maf0.05_Group${G}_region_R9" \
        --const-fid \
        --keep-allele-order \
        --allow-extra-chr \
        --het \
        --out "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ20_20mis_maf0.05_Group${G}_region_R9" 
  
rm "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ20_20mis_maf0.05_Group${G}_region_R9.nosex"
rm "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ20_20mis_maf0.05_Group${G}_region_R9.log"

#4.1 Separate individuals from the different haplotypes in distinct files to compute LD decay separately
inv="R9"
cat "${OUTDIR}Group${G}_${inv}_haplotypes_k3.txt" | grep "A/B" | awk '{print 0, $1}' > "${OUTDIR}AB_individuals_${inv}_Group${G}.txt" #List of heterozygotes

cat "${OUTDIR}Group${G}_${inv}_haplotypes_k3.txt" | grep "B/B" | awk '{print 0, $1}' > "${OUTDIR}BB_individuals_${inv}_Group${G}.txt" #List of most frequent homozygotes

#Same thing for K=9
cat "${OUTDIR}Group${G}_${inv}_haplotypes_k9.txt" | grep "A/B-F/F" | awk '{print 0, $1}' > "${OUTDIR}AB_FF_individuals_${inv}_Group${G}.txt" #List of heterozygotes
cat "${OUTDIR}Group${G}_${inv}_haplotypes_k9.txt" | grep "B/B-F/F" | awk '{print 0, $1}' > "${OUTDIR}BB_FF_individuals_${inv}_Group${G}.txt" #List of heterozygotes
cat "${OUTDIR}Group${G}_${inv}_haplotypes_k9.txt" | grep "A/B-R/F" | awk '{print 0, $1}' > "${OUTDIR}AB_RF_individuals_${inv}_Group${G}.txt" #List of heterozygotes
cat "${OUTDIR}Group${G}_${inv}_haplotypes_k9.txt" | grep "B/B-R/F" | awk '{print 0, $1}' > "${OUTDIR}BB_RF_individuals_${inv}_Group${G}.txt" #List of heterozygotes


#4.2 Extend the ped file limit to visualize LD outside the inversion (200kb flanking the inversion)
REFDIR="/nvme/disk0/lecellier_data/WGS_GBR_data/Ref_genomes/"
REF="Amil_scaffolds_final_v3"
cut -f1,2 "${REFDIR}${REF}.fa.fai" > "${REFDIR}${REF}_chr_sizes.txt"

DELTA=500000
DELTA_SHORT="0.5"

tail -n +2 "${OUTDIR}region_coordinates_Group${G}_pcadapt.txt" | grep "R9" | \
while read region chr start end size; do

  # Expand region by ±1 Mb
  new_start=$((start - DELTA))
  new_end=$((end + DELTA))

  # Ensure start is not negative
  if [ "$new_start" -lt 0 ]; then
    new_start=0
  fi

  # Use last chromosome position if the new_end exceeds the chromosome length 
  chr_len=$(awk -v c="$chr" '$1==c {print $2}' "${REFDIR}${REF}_chr_sizes.txt")
  if [ "$new_end" -gt "$chr_len" ]; then
    new_end=$chr_len
  fi

  plink --bfile "${OUTDIR}${BASE}_all_chr_SNP_GQ20_20mis_maf0.05_Group${G}" \
        --chr $chr \
        --from-bp $new_start \
        --to-bp $new_end \
        --const-fid \
        --keep-allele-order \
        --allow-extra-chr \
        --make-bed \
        --out "${OUTDIR}${BASE}_all_chr_SNP_GQ20_20mis_maf0.05_Group${G}_inversion_${inv}_flanked_${DELTA_SHORT}Mb" \
        --set-missing-var-ids @:#[Aspat]

  rm "${OUTDIR}${BASE}_all_chr_SNP_GQ20_20mis_maf0.05_Group${G}_inversion_${inv}_flanked_${DELTA_SHORT}Mb.nosex"
  rm "${OUTDIR}${BASE}_all_chr_SNP_GQ20_20mis_maf0.05_Group${G}_inversion_${inv}_flanked_${DELTA_SHORT}Mb.log"

done



#4.3 Compute pairwise LD across all sites in these regions for homozygous and heterozygotes 
plink --bfile "${OUTDIR}${BASE}_all_chr_SNP_GQ20_20mis_maf0.05_Group${G}_inversion_${inv}_flanked_${DELTA_SHORT}Mb" \
      --keep "${OUTDIR}AB_individuals_${inv}_Group${G}.txt" \
      --r2 \
      --ld-window-kb 999999 \
      --ld-window 999999 \
      --ld-window-r2 0\
      --threads 2 \
      --keep-allele-order \
      --allow-extra-chr \
      --const-fid \
      --out "${OUTDIR}${BASE}_all_chr_SNP_GQ20_20mis_maf0.05_Group${G}_inversion_${inv}_flanked_${DELTA_SHORT}Mb_AB"
      
rm "${OUTDIR}${BASE}_all_chr_SNP_GQ20_20mis_maf0.05_Group${G}_inversion_${inv}_flanked_${DELTA_SHORT}Mb_AB.log"
rm "${OUTDIR}${BASE}_all_chr_SNP_GQ20_20mis_maf0.05_Group${G}_inversion_${inv}_flanked_${DELTA_SHORT}Mb_AB.nosex"
      
plink --bfile "${OUTDIR}${BASE}_all_chr_SNP_GQ20_20mis_maf0.05_Group${G}_inversion_${inv}_flanked_${DELTA_SHORT}Mb" \
      --keep "${OUTDIR}BB_individuals_${inv}_Group${G}.txt" \
      --r2 \
      --ld-window-kb 999999 \
      --ld-window 999999 \
      --ld-window-r2 0 \
      --threads 2 \
      --keep-allele-order \
      --allow-extra-chr \
      --const-fid \
      --out "${OUTDIR}${BASE}_all_chr_SNP_GQ20_20mis_maf0.05_Group${G}_inversion_${inv}_flanked_${DELTA_SHORT}Mb_BB"
      
rm "${OUTDIR}${BASE}_all_chr_SNP_GQ20_20mis_maf0.05_Group${G}_inversion_${inv}_flanked_${DELTA_SHORT}Mb_BB.log"
rm "${OUTDIR}${BASE}_all_chr_SNP_GQ20_20mis_maf0.05_Group${G}_inversion_${inv}_flanked_${DELTA_SHORT}Mb_BB.nosex"

#Same for K=9

plink --bfile "${OUTDIR}${BASE}_all_chr_SNP_GQ20_20mis_maf0.05_Group${G}_inversion_${inv}_flanked_${DELTA_SHORT}Mb" \
      --keep "${OUTDIR}AB_FF_individuals_${inv}_Group${G}.txt" \
      --r2 \
      --ld-window-kb 999999 \
      --ld-window 999999 \
      --ld-window-r2 0\
      --threads 2 \
      --keep-allele-order \
      --allow-extra-chr \
      --const-fid \
      --out "${OUTDIR}haplotypes_ld/${BASE}_all_chr_SNP_GQ20_20mis_maf0.05_Group${G}_inversion_${inv}_flanked_${DELTA_SHORT}Mb_AB_FF"
      
rm "${OUTDIR}haplotypes_ld/${BASE}_all_chr_SNP_GQ20_20mis_maf0.05_Group${G}_inversion_${inv}_flanked_${DELTA_SHORT}Mb_AB_FF.log"
rm "${OUTDIR}haplotypes_ld/${BASE}_all_chr_SNP_GQ20_20mis_maf0.05_Group${G}_inversion_${inv}_flanked_${DELTA_SHORT}Mb_AB_FF.nosex"

plink --bfile "${OUTDIR}${BASE}_all_chr_SNP_GQ20_20mis_maf0.05_Group${G}_inversion_${inv}_flanked_${DELTA_SHORT}Mb" \
      --keep "${OUTDIR}BB_FF_individuals_${inv}_Group${G}.txt" \
      --r2 \
      --ld-window-kb 999999 \
      --ld-window 999999 \
      --ld-window-r2 0\
      --threads 2 \
      --keep-allele-order \
      --allow-extra-chr \
      --const-fid \
      --out "${OUTDIR}haplotypes_ld/${BASE}_all_chr_SNP_GQ20_20mis_maf0.05_Group${G}_inversion_${inv}_flanked_${DELTA_SHORT}Mb_BB_FF"
      
rm "${OUTDIR}haplotypes_ld/${BASE}_all_chr_SNP_GQ20_20mis_maf0.05_Group${G}_inversion_${inv}_flanked_${DELTA_SHORT}Mb_BB_FF.log"
rm "${OUTDIR}haplotypes_ld/${BASE}_all_chr_SNP_GQ20_20mis_maf0.05_Group${G}_inversion_${inv}_flanked_${DELTA_SHORT}Mb_BB_FF.nosex"

plink --bfile "${OUTDIR}${BASE}_all_chr_SNP_GQ20_20mis_maf0.05_Group${G}_inversion_${inv}_flanked_${DELTA_SHORT}Mb" \
      --keep "${OUTDIR}BB_RF_individuals_${inv}_Group${G}.txt" \
      --r2 \
      --ld-window-kb 999999 \
      --ld-window 999999 \
      --ld-window-r2 0\
      --threads 2 \
      --keep-allele-order \
      --allow-extra-chr \
      --const-fid \
      --out "${OUTDIR}haplotypes_ld/${BASE}_all_chr_SNP_GQ20_20mis_maf0.05_Group${G}_inversion_${inv}_flanked_${DELTA_SHORT}Mb_BB_RF"
      
rm "${OUTDIR}haplotypes_ld/${BASE}_all_chr_SNP_GQ20_20mis_maf0.05_Group${G}_inversion_${inv}_flanked_${DELTA_SHORT}Mb_BB_RF.log"
rm "${OUTDIR}haplotypes_ld/${BASE}_all_chr_SNP_GQ20_20mis_maf0.05_Group${G}_inversion_${inv}_flanked_${DELTA_SHORT}Mb_BB_RF.nosex"

plink --bfile "${OUTDIR}${BASE}_all_chr_SNP_GQ20_20mis_maf0.05_Group${G}_inversion_${inv}_flanked_${DELTA_SHORT}Mb" \
      --keep "${OUTDIR}AB_RF_individuals_${inv}_Group${G}.txt" \
      --r2 \
      --ld-window-kb 999999 \
      --ld-window 999999 \
      --ld-window-r2 0\
      --threads 2 \
      --keep-allele-order \
      --allow-extra-chr \
      --const-fid \
      --out "${OUTDIR}haplotypes_ld/${BASE}_all_chr_SNP_GQ20_20mis_maf0.05_Group${G}_inversion_${inv}_flanked_${DELTA_SHORT}Mb_AB_RF"
      
rm "${OUTDIR}haplotypes_ld/${BASE}_all_chr_SNP_GQ20_20mis_maf0.05_Group${G}_inversion_${inv}_flanked_${DELTA_SHORT}Mb_AB_RF.log"
rm "${OUTDIR}haplotypes_ld/${BASE}_all_chr_SNP_GQ20_20mis_maf0.05_Group${G}_inversion_${inv}_flanked_${DELTA_SHORT}Mb_AB_RF.nosex"




####### TRASH 

#Same thing for the file not MAF filtered
tail -n +2 "${OUTDIR}inversion_coordinates_Group${G}_pcadapt.txt" | \
while read inv chr start end size; do
  plink --vcf "${INDIR}${BASE}_all_chr_SNP_filtered_2_GQ20_20mis_nomaf_Group${G}.vcf.gz" \
        --chr $chr \
        --from-bp $start \
        --to-bp $end \
        --const-fid \
        --keep-allele-order \
        --allow-extra-chr \
        --make-bed \
        --out "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ20_20mis_nomaf_Group${G}_inversion_${inv}" \
        --set-missing-var-ids @:#[Aspat] 
        
  rm "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ20_20mis_nomaf_Group${G}_inversion_${inv}.nosex"
  rm "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ20_20mis_nomaf_Group${G}_inversion_${inv}.log"
done


plink --bfile inv_region --distance square --out ibs

#Compute heterosigosity without applying the MAF filter 
tail -n +2 "${OUTDIR}inversion_coordinates_Group${G}_pcadapt.txt" | \
while read inv chr start end size; do
  plink --bfile "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ20_20mis_nomaf_Group${G}_inversion_${inv}" \
        --const-fid \
        --keep-allele-order \
        --allow-extra-chr \
        --het \
        --out "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ20_20mis_nomaf_Group${G}_inversion_${inv}" \
  
  rm "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ20_20mis_nomaf_Group${G}_inversion_${inv}.nosex"
  rm "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ20_20mis_nomaf_Group${G}_inversion_${inv}.log"
done

#4. Compute individual missingness
G=1
inv="L6"

plink --bfile "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ20_20mis_nomaf_Group${G}_inversion_${inv}" \
        --const-fid \
        --keep-allele-order \
        --allow-extra-chr \
        --missing \
        --out "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ20_20mis_nomaf_Group${G}_inversion_${inv}"
        
#Compute global Het even outside the inversion
plink --vcf "${INDIR}${BASE}_all_chr_SNP_filtered_2_GQ20_20mis_nomaf_Group${G}.vcf.gz" \
        --const-fid \
        --keep-allele-order \
        --allow-extra-chr \
        --het \
        --out "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ20_20mis_nomaf_Group${G}" 

#Convert to raw format for import in r 
plink --bfile "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ20_20mis_maf0.05_Group${G}_inversion_${inv}" \
        --const-fid \
        --keep-allele-order \
        --allow-extra-chr \
        --recode A \
        --out "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ20_20mis_maf0.05_Group${G}_inversion_${inv}"


#4. Compute pairwise LD within the inversion and in surrounding regions 
#Do it separately for homozygotes of the most common haplotype and heterosigotes 



#4.2 Separate individuals between heterozygotes and homozygotes for the majority haplotype 

#Create txt file with list of individuals



#4.3 Compute pairwise LD across all sites in these regions for homozygous and heterozygotes 
plink --bfile "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ20_20mis_maf0.05_Group${G}_inversion_${inv}_flanked_${DELTA_SHORT}Mb" \
      --keep "${OUTDIR}AB_individuals_${inv}_Group${G}_pcadapt.txt" \
      --r2 \
      --ld-window-kb 999999 \
      --ld-window 999999 \
      --ld-window-r2 0\
      --threads 2 \
      --keep-allele-order \
      --allow-extra-chr \
      --const-fid \
      --out "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ20_20mis_maf0.05_Group${G}_inversion_${inv}_flanked_${DELTA_SHORT}Mb_AB"
      
rm "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ20_20mis_maf0.05_Group${G}_inversion_${inv}_flanked_${DELTA_SHORT}Mb_AB.log"
rm "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ20_20mis_maf0.05_Group${G}_inversion_${inv}_flanked_${DELTA_SHORT}Mb_AB.nosex"
      
plink --bfile "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ20_20mis_maf0.05_Group${G}_inversion_${inv}_flanked_${DELTA_SHORT}Mb" \
      --keep "${OUTDIR}${HOM_MFREQ_NO_SLASH}_individuals_${inv}_Group${G}_pcadapt.txt" \
      --r2 \
      --ld-window-kb 999999 \
      --ld-window 999999 \
      --ld-window-r2 0 \
      --threads 2 \
      --keep-allele-order \
      --allow-extra-chr \
      --const-fid \
      --out "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ20_20mis_maf0.05_Group${G}_inversion_${inv}_flanked_${DELTA_SHORT}Mb_${HOM_MFREQ_NO_SLASH}"
      
rm "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ20_20mis_maf0.05_Group${G}_inversion_${inv}_flanked_${DELTA_SHORT}Mb_${HOM_MFREQ_NO_SLASH}.log"
rm "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ20_20mis_maf0.05_Group${G}_inversion_${inv}_flanked_${DELTA_SHORT}Mb_${HOM_MFREQ_NO_SLASH}.nosex"


#4.4 As sanity check look at depth, mapping quality and missingness for each inversion genotype
inv="L6"
G="1"

inv="L3"
G="2"

#Extract samples belonging to each inversion genotype
cat "${OUTDIR}inversion_genotypes_${inv}_Group${G}_pcadapt.txt" | grep "A/B" | awk '{print $NF}' > "${OUTDIR}AB_individuals_${inv}_Group${G}_pcadapt_bcf.txt"
cat "${OUTDIR}inversion_genotypes_${inv}_Group${G}_pcadapt.txt" | grep "B/B" | awk '{print $NF}' > "${OUTDIR}BB_individuals_${inv}_Group${G}_pcadapt_bcf.txt"
cat "${OUTDIR}inversion_genotypes_${inv}_Group${G}_pcadapt.txt" | grep "A/A" | awk '{print $NF}' > "${OUTDIR}AA_individuals_${inv}_Group${G}_pcadapt_bcf.txt"

#Extract inversion coordinates
read chr start end <<< $(awk -v inv="$inv" '$1==inv {print $2, $3, $4}' "${OUTDIR}inversion_coordinates_Group${G}_pcadapt.txt")

#Re-filter initial vcf file to retain individuals from each genotype and SNPs within the inversion with bcftools 
bcftools view -S "${OUTDIR}AB_individuals_${inv}_Group${G}_pcadapt_bcf.txt" \
              -r ${chr}:${start}-${end} \
              "${INDIR}${BASE}_all_chr_SNP_filtered_2_GQ20_20mis_nomaf_Group${G}.vcf.gz" \
              -O z -o "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ20_20mis_nomaf_Group${G}_inversion_${inv}_AB.vcf.gz"
              
bcftools view -S "${OUTDIR}BB_individuals_${inv}_Group${G}_pcadapt_bcf.txt" \
              -r ${chr}:${start}-${end} \
              "${INDIR}${BASE}_all_chr_SNP_filtered_2_GQ20_20mis_nomaf_Group${G}.vcf.gz" \
              -O z -o "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ20_20mis_nomaf_Group${G}_inversion_${inv}_BB.vcf.gz"
              
bcftools view -S "${OUTDIR}AA_individuals_${inv}_Group${G}_pcadapt_bcf.txt" \
              -r ${chr}:${start}-${end} \
              "${INDIR}${BASE}_all_chr_SNP_filtered_2_GQ20_20mis_nomaf_Group${G}.vcf.gz" \
              -O z -o "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ20_20mis_nomaf_Group${G}_inversion_${inv}_AA.vcf.gz"
              
#4.5 Check whether the inversions nomenclature is consistent across the two GBR populations

#4.5.1 Merge vcf files together 
ls ${OUTDIR}*_inversion_*_AB.vcf.gz > ${OUTDIR}vcf_list.txt
ls ${OUTDIR}*_inversion_*_AA.vcf.gz >> ${OUTDIR}vcf_list.txt
ls ${OUTDIR}*_inversion_*_BB.vcf.gz >> ${OUTDIR}vcf_list.txt

#Index vcf files
while read vcf; do
    bcftools index -t "$vcf"
done < ${OUTDIR}vcf_list.txt

#Merge vcf files 
bcftools merge -l ${OUTDIR}vcf_list.txt -Oz -o ${OUTDIR}chr9_inversion_Group12_all_genotypes.vcf.gz

#Convert to bed format
plink --vcf ${OUTDIR}chr9_inversion_Group12_all_genotypes.vcf.gz \
--keep-allele-order \
--allow-extra-chr \
--const-fid \
--make-bed \
--out ${OUTDIR}chr9_inversion_Group12_all_genotypes

#Compute IBS between individuals 
plink --bfile ${OUTDIR}chr9_inversion_Group12_all_genotypes \
--distance square ibs \
--allow-extra-chr \
--const-fid \
--out ${OUTDIR}chr9_inversion_Group12_all_genotypes_ibs_matrix 

#Add all individuals from Group 3 and Group 4 populations 
bcftools view -r ${chr}:${start}-${end} \
              "${INDIR}${BASE}_all_chr_SNP_filtered_2_GQ20_20mis_nomaf_Group3.vcf.gz" \
              -O z -o "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ20_20mis_nomaf_Group3_inversion_${inv}.vcf.gz"
              
bcftools view -r ${chr}:${start}-${end} \
              "${INDIR}${BASE}_all_chr_SNP_filtered_2_GQ20_20mis_nomaf_Group4.vcf.gz" \
              -O z -o "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ20_20mis_nomaf_Group4_inversion_${inv}.vcf.gz"

echo "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ20_20mis_nomaf_Group3_inversion_${inv}.vcf.gz" >> ${OUTDIR}vcf_list.txt
echo "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ20_20mis_nomaf_Group4_inversion_${inv}.vcf.gz" >> ${OUTDIR}vcf_list.txt

while read vcf; do
    bcftools index -t "$vcf"
done < ${OUTDIR}vcf_list.txt

bcftools merge -l ${OUTDIR}vcf_list.txt -Oz -o ${OUTDIR}chr9_inversion_Group1234_all_genotypes.vcf.gz

plink --vcf ${OUTDIR}chr9_inversion_Group1234_all_genotypes.vcf.gz \
--keep-allele-order \
--allow-extra-chr \
--const-fid \
--make-bed \
--out ${OUTDIR}chr9_inversion_Group1234_all_genotypes

#Compute IBS between individuals 
plink --bfile ${OUTDIR}chr9_inversion_Group1234_all_genotypes \
--distance square ibs \
--allow-extra-chr \
--const-fid \
--out ${OUTDIR}chr9_inversion_Group1234_all_genotypes_ibs_matrix 
              
#Compute site-level statistics (missingness, depth, mapping quality) within the inversion for each inversion genotype

#Per site mapping quality 
bcftools query -f '%CHROM\t%POS\t%INFO/MQ\n' \
    "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ20_20mis_nomaf_Group${G}_inversion_${inv}_AB.vcf.gz" > "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ20_20mis_nomaf_Group${G}_inversion_${inv}_AB_site_mq.txt"
    
bcftools query -f '%CHROM\t%POS\t%INFO/MQ\n' \
    "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ20_20mis_nomaf_Group${G}_inversion_${inv}_AA.vcf.gz" > "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ20_20mis_nomaf_Group${G}_inversion_${inv}_AA_site_mq.txt"
    
bcftools query -f '%CHROM\t%POS\t%INFO/MQ\n' \
    "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ20_20mis_nomaf_Group${G}_inversion_${inv}_BB.vcf.gz" > "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ20_20mis_nomaf_Group${G}_inversion_${inv}_BB_site_mq.txt"
    
#Per site missingness and depth 
vcftools --gzvcf "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ20_20mis_nomaf_Group${G}_inversion_${inv}_AB.vcf.gz" \
         --site-mean-depth \
         --out "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ20_20mis_nomaf_Group${G}_inversion_${inv}_AB"
         
vcftools --gzvcf "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ20_20mis_nomaf_Group${G}_inversion_${inv}_AB.vcf.gz" \
         --missing-site \
         --out "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ20_20mis_nomaf_Group${G}_inversion_${inv}_AB"
         
rm "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ20_20mis_nomaf_Group${G}_inversion_${inv}_AB.log"



vcftools --gzvcf "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ20_20mis_nomaf_Group${G}_inversion_${inv}_AA.vcf.gz" \
         --site-mean-depth \
         --out "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ20_20mis_nomaf_Group${G}_inversion_${inv}_AA"
         
vcftools --gzvcf "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ20_20mis_nomaf_Group${G}_inversion_${inv}_AA.vcf.gz" \
         --missing-site \
         --out "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ20_20mis_nomaf_Group${G}_inversion_${inv}_AA"
         
rm "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ20_20mis_nomaf_Group${G}_inversion_${inv}_AA.log"



vcftools --gzvcf "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ20_20mis_nomaf_Group${G}_inversion_${inv}_BB.vcf.gz" \
         --site-mean-depth \
         --out "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ20_20mis_nomaf_Group${G}_inversion_${inv}_BB"
         
vcftools --gzvcf "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ20_20mis_nomaf_Group${G}_inversion_${inv}_BB.vcf.gz" \
         --missing-site \
         --out "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ20_20mis_nomaf_Group${G}_inversion_${inv}_BB"
         
rm "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ20_20mis_nomaf_Group${G}_inversion_${inv}_BB.log"

#Test doing LD filtering to see if I obtain results more similar to those obtained with adegenet 
plink --vcf "${INDIR}${BASE}_all_chr_SNP_filtered_2_GQ20_20mis_nomaf_Group${G}.vcf.gz" --keep "${FILTER_FILE_PLINK}"  --allow-extra-chr --maf 0.05 --indep-pairwise 200 20 0.2 --out "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ20_20mis_maf0.05_LD0.2_Group${G}" --const-fid --keep-allele-order --set-missing-var-ids @:#[Aspat] 

plink --vcf "${INDIR}${BASE}_all_chr_SNP_filtered_2_GQ20_20mis_nomaf_Group${G}.vcf.gz" --keep "${FILTER_FILE_PLINK}" --allow-extra-chr --extract "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ20_20mis_maf0.05_LD0.2_Group${G}.prune.in" --out "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ20_20mis_maf0.05_LD0.2_Group${G}" --const-fid --keep-allele-order --make-bed --set-missing-var-ids @:#[Aspat] 


rm "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ20_20mis_maf0.05_LD0.2_Group${G}.nosex"
rm "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ20_20mis_maf0.05_LD0.2_Group${G}.log"

#Try thinning the Group3 dataset to the same marker density as the Group1 to see if it solves the odd pvalue pattern 
plink --bfile "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ20_20mis_maf0.05_Group${G}" --allow-extra-chr --const-fid --keep-allele-order --write-snplist --out "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ20_20mis_maf0.05_Group${G}_snplist"

shuf -n 130000 "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ20_20mis_maf0.05_Group${G}_snplist.snplist" > "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ20_20mis_maf0.05_Group${G}_random_130k_snps.txt"

plink --bfile "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ20_20mis_maf0.05_Group${G}" --extract "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ20_20mis_maf0.05_Group${G}_random_130k_snps.txt"  --allow-extra-chr --const-fid --keep-allele-order --out "${OUTDIR}${BASE}_all_chr_SNP_filtered_2_GQ20_20mis_maf0.05_Group${G}_thinned13k_random" --make-bed


#5. Check for a reference bias by re-analyzing this dataset using genotype likelihood 

#5.1 Create a clean BAM file list containing the same individuals as in the final VCF files
bcftools query -l "${INDIR}${BASE}_all_chr_SNP_filtered_2_GQ20_20mis_nomaf_Group1.vcf.gz" | sed 's|^|/tgt_bck2/data_lecellier/WGS_GBR_data/BAM_files/|; s|$|_MARKED_DUP.bam|' \
> ${OUTDIR}bam_list_Group1.txt

#Correct site names FITZ -> FITI to match BAM file names 
sed -i 's/FITZ/FITI/g' ${OUTDIR}bam_list_Group1.txt

bcftools query -l "${INDIR}${BASE}_all_chr_SNP_filtered_2_GQ20_20mis_nomaf_Group2.vcf.gz" | sed 's|^|/tgt_bck2/data_lecellier/WGS_GBR_data/BAM_files/|; s|$|_MARKED_DUP.bam|' \
> ${OUTDIR}bam_list_Group2.txt

#Correct site names FITZ -> FITR to match BAM file names 
sed -i 's/FITZ/FITR/g' ${OUTDIR}bam_list_Group2.txt

bcftools query -l "${INDIR}${BASE}_all_chr_SNP_filtered_2_GQ20_20mis_nomaf_Group3.vcf.gz" | sed 's|^|/tgt_bck2/data_lecellier/WGS_NC_data/Aligned_files/|; s|$|_MARKED_DUP.bam|' \
> ${OUTDIR}bam_list_Group3.txt

bcftools query -l "${INDIR}${BASE}_all_chr_SNP_filtered_2_GQ20_20mis_nomaf_Group4.vcf.gz" | sed 's|^|/tgt_bck2/data_lecellier/WGS_NC_data/Aligned_files/|; s|$|_MARKED_DUP.bam|' \
> ${OUTDIR}bam_list_Group4.txt

#5.2 Create beagle file and accessories files from BAM files only for the inversion region (and 200kb flanking the inversion)
REF="/nvme/disk0/lecellier_data/WGS_GBR_data/Ref_genomes/Amil_scaffolds_final_v3.fa"

G=1

chrX="scaffold_9"
inv_start=1156326
inv_end=1273443
DELTA=200000
start=$((inv_start - DELTA))
end=$((inv_end + DELTA))

N_FILES=$(cat ${OUTDIR}bam_list_Group${G}.txt | wc -l)
MIN_N=$((80*N_FILES/100))

angsd -b ${OUTDIR}bam_list_Group${G}.txt \
-ref ${REF} \
-r ${chrX}:${inv_start}-${inv_end} \
-out ${OUTDIR}chr9_inversion_Group${G} \
-GL 2 \
-doGlf 2 \
-doSNPstat \
-doMaf 1 \
-doCounts 1 \
-doMajorMinor 1 \
-SNP_pval 1e-6 \
-remove_bads 1 \
-only_proper_pairs 1 \
-uniqueOnly 0 \
-minMapQ 30 \
-minQ 30 \
-minmaf 0.05 \
-minInd $MIN_N \
-nThreads 8


#5.3 Run pcangsd to confirm previous results
pcangsd -b ${OUTDIR}chr9_inversion_Group${G}.beagle.gz -t 8 -o ${OUTDIR}chr9_inversion_Group${G}.pcangsd --maf 0.05 

#5.4 Re-compute heterozygosity from GL 
#for bam in $(cat ${OUTDIR}bam_list_Group${G}.txt); do
#    sample=$(basename $bam)
#    sample="${sample%%_MARKED*}"
#
#    angsd -i $bam \
#  -ref ${REF} \
#  -r ${chrX}:${inv_start}-${inv_end} \
#  -out ${OUTDIR}angsd_het/Group${G}_${sample}_chr9_inversion \
#  -doGlf 2 \
#  -GL 2 \
#  -doMaf 1 \
#  -doCounts 1 \
#  -setMinDepth 3 \
#  -setMaxDepth 30 \
#  -doMajorMinor 1 \
#  -uniqueOnly 1 \
#  -minMapQ 30 \
#  -minQ 30 \
#  -nThreads 8
#  
#  het=$(awk 'NR>1 {
#    het += $5
#    n++
#}
#END {
#    print het/n
#}' ${OUTDIR}/angsd_het/Group${G}_${sample}_chr9_inversion.beagle.gz)
#
#  echo -e "${sample}\t${het}" >> Group${G}_chr9inversion_het.txt
#    
#done

mkdir -p ${OUTDIR}/angsd_het

> ${OUTDIR}/Group${G}_chr9inversion_het.txt

for bam in $(cat ${OUTDIR}/bam_list_Group${G}.txt); do

    sample=$(basename "$bam")
    sample="${sample%%_MARKED*}"

    angsd \
        -i "$bam" \
        -ref ${REF} \
        -anc ${REF} \
        -r ${chrX}:${inv_start}-${inv_end} \
        -GL 2 \
        -doSaf 1 \
        -doCounts 1 \
        -setMinDepth 3 \
        -setMaxDepth 30 \
        -minQ 30 \
        -minMapQ 30 \
        -uniqueOnly 1 \
        -nThreads 8 \
        -out ${OUTDIR}/angsd_het/Group${G}_${sample}_chr9_inversion

    /home/hdenis/Programs/angsd/misc/realSFS \
        -fold 1 \
        -P 8 \
        ${OUTDIR}/angsd_het/Group${G}_${sample}_chr9_inversion.saf.idx \
        > ${OUTDIR}/angsd_het/Group${G}_${sample}_chr9_inversion.ml

    het=$(awk '{print $2/$1}' \
        ${OUTDIR}/angsd_het/Group${G}_${sample}_chr9_inversion.ml)

    printf "%s\t%s\n" "$sample" "$het" \
        >> ${OUTDIR}/Group${G}_chr9inversion_het.txt

done

#5.5 Re-compute LD from GL file 
spack load gsl


#6. Create subset of bam files around the inversion region for representative individuals from each genotype inversion
#Both Group1 and Group2
#From the main clusters + sub clusters in the PCA
REF="/nvme/disk0/lecellier_data/WGS_GBR_data/Ref_genomes/Amil_scaffolds_final_v3.fa"

G=1

chrX="scaffold_9"
inv_start=1156326
inv_end=1273443
DELTA=500000
start=$((inv_start - DELTA))
end=$((inv_end + DELTA))

inv="L6"
cat ${OUTDIR}bam_list_Group${G}.txt

#Pick 3 representative individuals from each genomic cluster and downsample them 
#9 clusters based on PC1, and PC2 separation 
awk '{print $1}' "${OUTDIR}inversion_genotypes_${inv}_Group${G}_PC1_PC2_pcadapt.txt" \
| grep -F -f - "${OUTDIR}bam_list_Group${G}.txt" > "${OUTDIR}bam_files_subset/bam_files_subset_${inv}_Group${G}.filelist.txt"

#Create a subset of original bam files for the region of interest
region="${chrX}:${start}-${end}"

mkdir -p "${OUTDIR}bam_files_subset/${inv}_Group${G}"

while read -r bam; do
    base=$(basename "$bam" .bam)

    samtools view -b "$bam" "$region" \
        -o "${OUTDIR}bam_files_subset/${inv}_Group${G}/${base}_${chrX}_${start}_${end}.bam"

    samtools index "${OUTDIR}bam_files_subset/${inv}_Group${G}/${base}_${chrX}_${start}_${end}.bam"

done < "${OUTDIR}bam_files_subset/bam_files_subset_${inv}_Group${G}.filelist.txt"

#2 individuals missing from bam file list weird. 
