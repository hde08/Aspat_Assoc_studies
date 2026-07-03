#!/bin/bash
#Execute file : sbatch /home/hdenis/Github/Aspat_Assoc_studies/scripts/Pop_structure/Ne_GONE_slurm.sh

##SBATCH --clusters=dell_r740xd

### partition
##SBATCH --nodelist=nea-sms 
#SBATCH --partition=lake

### JOB NAME
#SBATCH -J GONE

### WALLTIME
#SBATCH -t 3-00:00:00

#MEMORY
#SBATCH --mem=30G # RAM per job given in megabytes (M), gigabytes (G), or terabytes (T)


#Output and error directory
#SBATCH -o /home/hdenis/Slurm/gone_%A_%a.o   #Standard output 
#SBATCH -e /home/hdenis/Slurm/gone_%A_%a.e     # standard error

#SBATCH --nodes=1               # use 1 node
#SBATCH --ntasks-per-node=1     # use 1 for single and multi core jobs
#SBATCH --cpus-per-task=5		# number of cores per job

#SBATCH --array=2,3     	# job array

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
########### 1. Compute past Ne using GONE software            ##################
################################################################################

INDIR="/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Assoc_studies_clean_data/Prefilter_data/"
OUTDIR="/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Assoc_studies_clean_data/GONE_data/"

#Change path to use partition lake 
OUTDIR="/nvme/bio/data_hdenis/GONE_data/"

G=${SLURM_ARRAY_TASK_ID}

BASE="aspat_clean"

GQ=20
MISS=20
FILT="_allrelated"

VCF="${INDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss_allrelated_Group${G}"

#FILTERED_VCF="${INDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss_relat0.2_Group${G}_maf0.05_hwe"
FILTERED_VCF="${INDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss_relat0.2_Group${G}_hwe"

GONE_FILE="${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss_relat0.2_Group${G}_hwe"


##1.1 Filtration of related individuals and sites no MAF filter and convert to the correct format 
#KEEP_SAMPLES="${INDIR}${BASE}_filtered_2_relat0.2_Group${G}.filelist.txt"
#
##Convert txt files of samples ID to plink format 
#awk '{for(i=1; i<=NF; i++) $i="0\t"$i}1' "${KEEP_SAMPLES}" > "${KEEP_SAMPLES/filelist/plinkformat.filelist}"
#
##plink --vcf "${VCF}.vcf.gz" --allow-extra-chr --keep "${KEEP_SAMPLES/filelist/plinkformat.filelist}" --maf 0.05 --hwe 1e-6 midp --out "${FILTERED_VCF}" --const-fid --keep-allele-order --make-bed --set-missing-var-ids @:#[Aspat] 
#
#plink --vcf "${VCF}.vcf.gz" --allow-extra-chr --keep "${KEEP_SAMPLES/filelist/plinkformat.filelist}" --hwe 1e-6 midp --out "${FILTERED_VCF}" --const-fid --keep-allele-order --make-bed --set-missing-var-ids @:#[Aspat] 
#
##Make ped and map file 
#plink --bfile "${FILTERED_VCF}" --recode --out "${FILTERED_VCF}" --allow-extra-chr --const-fid --keep-allele-order --set-missing-var-ids @:#[Aspat] 
#
#rm "${FILTERED_VCF}.log"
#rm "${FILTERED_VCF}.nosex"
#
#cp "${FILTERED_VCF}.map" "${OUTDIR}${GONE_FILE}.map"
#cp "${FILTERED_VCF}.ped" "${OUTDIR}${GONE_FILE}.ped"
#
##Re-encode chromosomes in .map file as integer as expected by GONE
#awk '{
#    sub("scaffold_","",$1)
#    print
#}' OFS="\t" \
#"${OUTDIR}${GONE_FILE}.map" \
#> tmp.map && mv tmp.map "${OUTDIR}${GONE_FILE}.map"


#1.2 Launch GONE
#cd "${OUTDIR}Group${G}"
#
##cd "${OUTDIR}"
#
##Space launches of GONE by 5s to give each run a clock-derived seed 
#for run in {1..20}
#do
#  sleep $((run * 5))
#
#
#  /home/hdenis/Programs/GONE_install/GONE/GONE-master/Linux/script_GONE.sh "${GONE_FILE}"
#
#  mv "OUTPUT_${GONE_FILE}" "OUTPUT_${GONE_FILE}_run${run}" 
#  mv "Output_Ne_${GONE_FILE}" "Output_Ne_${GONE_FILE}_run${run}" 
#  mv "Output_d2_${GONE_FILE}" "Output_d2_${GONE_FILE}_run${run}" 
#  
#done


#2.  For comparison of results include a MAF filter MAF>0.01

VCF="${INDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss_allrelated_Group${G}"

FILTERED_VCF="${INDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss_relat0.2_Group${G}_maf0.01_hwe"

GONE_FILE="${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss_relat0.2_Group${G}_maf0.01_hwe"

##1.1 Filtration of related individuals and sites no MAF filter and convert to the correct format 
#KEEP_SAMPLES="${INDIR}${BASE}_filtered_2_relat0.2_Group${G}.filelist.txt"
#
##Convert txt files of samples ID to plink format 
#awk '{for(i=1; i<=NF; i++) $i="0\t"$i}1' "${KEEP_SAMPLES}" > "${KEEP_SAMPLES/filelist/plinkformat.filelist}"
#
#plink --vcf "${VCF}.vcf.gz" --allow-extra-chr --keep "${KEEP_SAMPLES/filelist/plinkformat.filelist}" --maf 0.01 --hwe 1e-6 midp --out "${FILTERED_VCF}" --const-fid --keep-allele-order --make-bed --set-missing-var-ids @:#[Aspat] 
#
#
##Make ped and map file 
#plink --bfile "${FILTERED_VCF}" --recode --out "${FILTERED_VCF}" --allow-extra-chr --const-fid --keep-allele-order --set-missing-var-ids @:#[Aspat] 
#
#rm "${FILTERED_VCF}.log"
#rm "${FILTERED_VCF}.nosex"
#
#cp "${FILTERED_VCF}.map" "${OUTDIR}${GONE_FILE}.map"
#cp "${FILTERED_VCF}.ped" "${OUTDIR}${GONE_FILE}.ped"
#
##Re-encode chromosomes in .map file as integer as expected by GONE
#awk '{
#    sub("scaffold_","",$1)
#    print
#}' OFS="\t" \
#"${OUTDIR}${GONE_FILE}.map" \
#> tmp.map && mv tmp.map "${OUTDIR}${GONE_FILE}.map"

#cd "${OUTDIR}Group${G}_maf0.01"
#
#for run in {1..3}
#do
#  sleep $((run * 5))
#
#
#  /home/hdenis/Programs/GONE_install/GONE/GONE-master/Linux/script_GONE.sh "${GONE_FILE}"
#
#  mv "OUTPUT_${GONE_FILE}" "OUTPUT_${GONE_FILE}_run${run}" 
#  mv "Output_Ne_${GONE_FILE}" "Output_Ne_${GONE_FILE}_run${run}" 
#  mv "Output_d2_${GONE_FILE}" "Output_d2_${GONE_FILE}_run${run}" 
#  
#done

#3. Check whether downsampling individuals changes the results 

FILTERED_VCF="${INDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss_relat0.2_Group${G}_hwe"

GONE_FILE="${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss_relat0.2_Group${G}_hwe_subsampled70"

## Randomly select 70 individuals
#shuf "${FILTERED_VCF}.fam" | head -n 70 | awk '{print $1, $2}' > "${FILTERED_VCF}_random70.txt"
#
## Keep only those individuals and make ped and map file 
#plink \
#  --bfile "${FILTERED_VCF}" \
#  --keep "${FILTERED_VCF}_random70.txt" \
#  --recode \
#  --out "${FILTERED_VCF}_subsampled70" \
#  --allow-extra-chr \
#  --const-fid \
#  --keep-allele-order \
#  --set-missing-var-ids @:#[Aspat]
#
#rm "${FILTERED_VCF}_subsampled70.log"
#rm "${FILTERED_VCF}_subsampled70.nosex"
#
#cp "${FILTERED_VCF}_subsampled70.map" "${OUTDIR}${GONE_FILE}.map"
#cp "${FILTERED_VCF}_subsampled70.ped" "${OUTDIR}${GONE_FILE}.ped"
#
##Re-encode chromosomes in .map file as integer as expected by GONE
#awk '{
#    sub("scaffold_","",$1)
#    print
#}' OFS="\t" \
#"${OUTDIR}${GONE_FILE}.map" \
#> tmp.map && mv tmp.map "${OUTDIR}${GONE_FILE}.map"


#1.2 Launch GONE
#cd "${OUTDIR}Group${G}"

#cd "${OUTDIR}_subsample70"
#
##Space launches of GONE by 5s to give each run a clock-derived seed 
#for run in {1..3}
#do
#  sleep $((run * 5))
#
#
#  /home/hdenis/Programs/GONE_install/GONE/GONE-master/Linux/script_GONE.sh "${GONE_FILE}"
#
#  mv "OUTPUT_${GONE_FILE}" "OUTPUT_${GONE_FILE}_run${run}" 
#  mv "Output_Ne_${GONE_FILE}" "Output_Ne_${GONE_FILE}_run${run}" 
#  mv "Output_d2_${GONE_FILE}" "Output_d2_${GONE_FILE}_run${run}" 
#  
#done

#2.  For comparison test lowering the maxSNP parameter 

VCF="${INDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss_allrelated_Group${G}"

FILTERED_VCF="${INDIR}${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss_relat0.2_Group${G}_maf0.01_hwe"

GONE_FILE="${BASE}_all_chr_SNP_GQ${GQ}_${MISS}mis_imiss_relat0.2_Group${G}_hwe"

cd "${OUTDIR}Group${G}_20k"

for run in {1..5}
do
  sleep $((run * 5))


  /home/hdenis/Programs/GONE_install/GONE/GONE-master/Linux/script_GONE.sh "${GONE_FILE}"

  mv "OUTPUT_${GONE_FILE}" "OUTPUT_${GONE_FILE}_run${run}" 
  mv "Output_Ne_${GONE_FILE}" "Output_Ne_${GONE_FILE}_run${run}" 
  mv "Output_d2_${GONE_FILE}" "Output_d2_${GONE_FILE}_run${run}" 
  
done