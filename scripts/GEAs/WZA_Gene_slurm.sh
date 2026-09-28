#!/bin/bash
#Execute file : sbatch /home/hdenis/Github/Aspat_Assoc_studies/scripts/GEAs/WZA_Gene_slurm.sh

##SBATCH --clusters=dell_r740xd

### partition
##SBATCH --nodelist=pecnea-02
#SBATCH --partition=local

### JOB NAME
#SBATCH -J WZA

### WALLTIME
#SBATCH -t 3-00:00:00

#MEMORY
#SBATCH --mem=10G # RAM per job given in megabytes (M), gigabytes (G), or terabytes (T)


#Output and error directory
#SBATCH -o /home/hdenis/Slurm/wza_%A_%a.o   #Standard output 
#SBATCH -e /home/hdenis/Slurm/wza_%A_%a.e     # standard error

#SBATCH --nodes=1               # use 1 node
#SBATCH --ntasks-per-node=1     # use 1 for single and multi core jobs
#SBATCH --cpus-per-task=1		# number of cores per job

#SBATCH --array=1,3,4        	# job array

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

#PATH
GENO_DIR="/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Assoc_studies_clean_data/Postfilter_data/"

REFDIR="/home/hdenis/Github/Aspat_Assoc_studies/data/Ref_genomes/"
REF="Amil_scaffolds_final_v3"

SIZE="$1"
VCF="$2"
WZA_FILE="$3"
RDA_OUTPUT="$4"
WZA_OUTPUT="$5"
PERMUTATION="$6"
METHOD="$7"


###############################################################################################
########### 1. Create windows BED file                                       ##################
###############################################################################################

#This is done in R script gea_repeatability.Rmd

###############################################################################################
########### 2. Format INPUT Files                                            ##################
###############################################################################################

#Change directories if working with permutted dataset
INDIR="/home/hdenis/Github/Aspat_Assoc_studies/results/geas/"
OUTDIR="/home/hdenis/Github/Aspat_Assoc_studies/results/geas/WZA/"

if [ "$METHOD" == "kendall" ] && [ "$PERMUTATION" == "T" ]; then
    INDIR="/home/hdenis/Github/Aspat_Assoc_studies/results/geas/kendall_thau/permutations/"
    OUTDIR="/home/hdenis/Github/Aspat_Assoc_studies/results/geas/WZA/kendall_thau/permutations/"
elif [ "$METHOD" == "kendall" ]; then
    INDIR="/home/hdenis/Github/Aspat_Assoc_studies/results/geas/kendall_thau/"
    OUTDIR="/home/hdenis/Github/Aspat_Assoc_studies/results/geas/WZA/kendall_thau/"
elif [ "$METHOD" == "RDA" ] && [ "$PERMUTATION" == "T" ]; then
    INDIR="/home/hdenis/Github/Aspat_Assoc_studies/results/geas/permutations/"
    OUTDIR="/home/hdenis/Github/Aspat_Assoc_studies/results/geas/WZA/permutations/"  
fi

echo $PERMUTATION
echo $METHOD
echo $INDIR
echo $OUTDIR

#2.1 Compute Minor allele frequencies for loci used in the GEA analyses. 
#In the WZ score, SNPs are weighted by their expect heterosygosity. This is because SNPs with highest heterosigosity contain more information about ancestry. The expected heterosigosity is computed as Het = 2p*q = 2p*(1-p) where p is the minor allele frequency
#plink --vcf "${GENO_DIR}${VCF}.vcf.gz" --allow-extra-chr --freq --out "${GENO_DIR}${VCF}" --const-fid --set-missing-var-ids @:#[Aspat]

plink --bfile "${GENO_DIR}${VCF}" --allow-extra-chr --freq --out "${GENO_DIR}${VCF}" --const-fid --set-missing-var-ids @:#[Aspat]

#2.2 Create a WZA formatted file including SNP p-values, MAF, and their corresponding window

#Instead of using bed file by genomic window this is a bed file per gene_id in the reference genome 
OUTPUT_BED="${REFDIR}${REF}_gtf_genes.bed"

### For each of the SNPs, assign its window and add it to the csv under the window_names column

#Make sure the file is correctly ordered

#Convert RDA output to bed 
WZA_PREFIX="${WZA_FILE%%_locus*}"

awk 'BEGIN{OFS="\t"}
NR==1 {next}
{
    split($3,a,":")
    scaf=a[1]

    split(a[2],b,"\\[")
    pos=b[1]+0

    print scaf, pos-1, pos, $1, $2, $3
}' "${INDIR}${RDA_OUTPUT}" > "${OUTDIR}/${WZA_PREFIX}_snps.bed"

bedtools intersect \
    -a "${OUTDIR}/${WZA_PREFIX}_snps.bed" \
    -b "$OUTPUT_BED" \
    -wa -wb \
    > "${OUTDIR}${WZA_FILE}"


#Change the header name 
awk 'BEGIN{OFS="\t"} {print $4,$5,$6,$10}' \
    "${OUTDIR}${WZA_FILE}" > "${OUTDIR}${WZA_FILE}.tmp"

mv "${OUTDIR}${WZA_FILE}.tmp" "${OUTDIR}${WZA_FILE}"

sed -i '1i p.values\tq.values\tlocus\twindow_name' "${OUTDIR}${WZA_FILE}"

### Append the MAF column to the file 
awk 'BEGIN{OFS="\t"}
NR==FNR {
    if (NR > 1) maf[$2]=$5
    next
}
NR==1 {
    print $1,$2,$3,$4,"MAF"
    next
}
{
    locus=$3
    sub(/_[ACGT]$/, "", locus)
    print $1,$2,$3,$4,maf[locus]
}' "${GENO_DIR}${VCF}.frq" "${OUTDIR}${WZA_FILE}" \
> "${OUTDIR}${WZA_FILE}.tmp"

mv "${OUTDIR}${WZA_FILE}.tmp" "${OUTDIR}${WZA_FILE}"

sed -i '1s/$/\tMAF/' "${OUTDIR}${WZA_FILE}"

#2.3 To account for variable SNP-density, randomly downsample the top 5% windows with most SNP to the 95th percentile of global distribution
#Again this is now done directly in the WZA script 

#2.3.1 Compute number of SNPs per window
awk '{count[$4]++} END {for (w in count) print w, count[w]}' \
"${OUTDIR}${WZA_FILE}" > "${OUTDIR}${WZA_FILE}.window_counts.txt"

# 2.3.2 Compute 95th percentile
awk '{print $2}' "${OUTDIR}${WZA_FILE}.window_counts.txt" | sort -n | \
awk '{
    a[NR]=$1
}
END {
    q=int(NR*0.95)
    print a[q]
}' > "${OUTDIR}${WZA_FILE}.p95.txt"

p95=$(cat "${OUTDIR}${WZA_FILE}.p95.txt")

rm "${OUTDIR}${WZA_FILE}.window_counts.txt"
rm "${OUTDIR}${WZA_FILE}.p95.txt"
rm "${OUTDIR}${WZA_FILE}.top5_windows.txt"

#Convert to comma separated 
awk 'BEGIN{OFS=","} {$1=$1; print}' \
"${OUTDIR}${WZA_FILE}" > "${OUTDIR}${WZA_FILE}.tmp"

mv "${OUTDIR}${WZA_FILE}.tmp" "${OUTDIR}${WZA_FILE}"

###############################################################################################
########### 2. Apply WZA method                                              ##################
###############################################################################################
module load conda
conda activate WZA

python3 /home/hdenis/Github/Aspat_Assoc_studies/scripts/GEAs/general_WZA_script.py --sample_snps ${p95} --resamples 100 --correlations "${OUTDIR}${WZA_FILE}" --summary_stat p.values --window "window_name" --MAF MAF --output "${OUTDIR}${WZA_OUTPUT}" --sep ","

