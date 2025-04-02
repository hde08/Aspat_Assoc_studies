#!/bin/bash
#Execute file : sbatch /home/hdenis/Coral-Genomics/Scripts/Assoc_studies/WZA_slurm.sh

##SBATCH --clusters=dell_r740xd

### partition
#SBATCH --nodelist=R740xd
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

#PATH
INDIR="/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Vcf_files/GWAS_files/Imputed_files/"
OUTDIR="/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Assoc_studies_outputs/WZA/"

REFDIR="/nvme/disk0/lecellier_data/WGS_GBR_data/Ref_genomes/"
REF="Amil_scaffolds_final_v3"

BASE="aspat_clean"
cd ${OUTDIR}

G=${SLURM_ARRAY_TASK_ID}
GQ=15

# Script to perform the Weighted Z score analyses described in Booker et al 2023
# The WZA: A window- based method for characterizing genotype– environment associations

#1. Partition chromosomes in windows
#To perform the analyses, one must choose an arbitraty window size over which p.values for correlation tests with environmental gradients will be aggregated. 
#Following authors recommandation, we examined LD decay within each of our populations and used a window size (10kb) that is significantly larger than the scope of LD decay (mostly within 2kb) 

SIZE=10000 #Size of the window (in bp)

# Input .dict file
DICT_FILE="${REFDIR}${REF}.dict"
OUTPUT_BED="${OUTDIR}${REF}_windows_${SIZE}bp.bed"

## Extract the first 14 scaffolds and their lengths (chromosomes) 
#grep "@SQ" "$DICT_FILE" | head -n 14 | awk '{split($2,a,":"); split($3,b,":"); print a[2], b[2]}' > temp_scaffolds.txt
#
## Create/overwrite output BED file
#echo -e "#chrom\tstart\tend\twindow_name" > "$OUTPUT_BED"
#
## Loop through scaffolds and split into 10kb windows
#while read -r scaffold length; do
#    window_size=$SIZE  # 10 kb
#    num_windows=$(( (length + window_size - 1) / window_size ))  # Compute number of windows
#
#    for (( i=0; i<num_windows; i++ )); do
#        start=$(( i * window_size ))
#        end=$(( start + window_size ))
#
#        # Ensure the last window doesn't exceed scaffold length
#        if [ "$end" -gt "$length" ]; then
#            end="$length"
#        fi
#
#        # Write to BED file
#        echo -e "$scaffold\t$start\t$end\t${scaffold}_window_$((i+1))" >> "$OUTPUT_BED"
#    done
#done < temp_scaffolds.txt
#
## Cleanup temporary file
#rm temp_scaffolds.txt


#2. Compute Minor allele frequencies for loci used in the GEA analyses. 
#In the WZ score, SNPs are weighted by their expect heterosygosity. This is because SNPs with highest heterosigosity contain more information about ancestry. The expected heterosigosity is computed as Het = 2p*q = 2p*(1-p) where p is the minor allele frequency

#Here we compute the MAF for each of the SNPs for which we have obtained a pvalue through different statistical procedures
plink --vcf "${INDIR}${BASE}_all_chr_SNP_filtered_2_GQ${GQ}_0mis_imputed_maf0.05_maxgeno95_Group${G}_relat0.2.vcf.gz" --allow-extra-chr --freq --out "${INDIR}${BASE}_all_chr_SNP_filtered_2_GQ${GQ}_0mis_imputed_maf0.05_maxgeno95_Group${G}_relat0.2" --const-fid --set-missing-var-ids @:#[Aspat]


#3. pvalues from each loci, SNPs windows and MAF are aggregated to create the input format required to run the WZA
#We repeat the same procedure for the different environmental variables

#COR="Kendall_thau"
#ENV=(SST_AR MMM_5km DHW_avg_5km SSTmean_change)
MAF="${INDIR}${BASE}_all_chr_SNP_filtered_2_GQ${GQ}_0mis_imputed_maf0.05_maxgeno95_Group${G}_relat0.2.frq"
#
#STATDIR="/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Assoc_studies_outputs/Univariate/"
#
#
#for V in ${ENV[@]};
#  do
#  STATFILE="${STATDIR}${COR}_correlation_${V}_Group${G}_GQ${GQ}.csv"
#  OUTFILE="${STATDIR}${COR}_correlation_${V}_Group${G}_GQ${GQ}_WZA_format.csv"
#  
#  ### For each of the SNPs, assign its window and add it to the csv under the window_names column
#  
#  # Read the BED file and store window info in the array
#  awk -F'\t' 'NR==FNR {
#    win[$1][NR] = $2","$3","$4  # Store windows indexed by scaffold
#    next
#} 
#{
#    split($1, a, ":"); split(a[2], b, "["); scaffold=a[1]; pos=b[1];
#    
#    # Ensure scaffold exists in our window index
#    if (scaffold in win) {
#        for (i in win[scaffold]) {
#            split(win[scaffold][i], w, ",");
#            if (pos >= w[1] && pos < w[2]) {  # If SNP falls within the window range
#                print $0","w[3];  # Append window name
#                next;  # Stop checking further windows for this SNP (optimization)
#            }
#        }
#    }
#    print $0",NA";  # If no window found, append NA
#}' "$OUTPUT_BED" "$STATFILE" > "$OUTFILE"
#
#  #Change the header name 
#  sed -i '1s/NA/window_names/' "$OUTFILE"
#
#  ### Append the MAF column to the file 
#  paste -d ',' "$OUTFILE" <(awk '{print $5}' "$MAF") > tmp.csv
#  mv tmp.csv "$OUTFILE"
#
#done


#4. Perform the WZA analyses
#source activate base
#conda activate WZA
#
#for V in ${ENV[@]};
#  do
#  INFILE="${STATDIR}${COR}_correlation_${V}_Group${G}_GQ${GQ}_WZA_format.csv"
#  
#  #python3 /home/hdenis/Coral-Genomics/Scripts/Assoc_studies/general_WZA_script.py --help
#  
#  python3 /home/hdenis/Coral-Genomics/Scripts/Assoc_studies/general_WZA_script.py --correlations ${INFILE} --summary_stat pVal --window "window_names" --MAF MAF --output "${OUTDIR}${COR}_${V}_Group${G}_GQ${GQ}_WZA.csv" --sep ","
#  
#done


##5. Apply WZA to output of RDA method 
#INDIR="/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Assoc_studies_outputs/RDA/"
#INFILE="${INDIR}RDA_reducedmodel_adaptvalues_nocorrec_Group${G}_GQ${GQ}.txt"
#
##Format the RDA output to apply the WZA method
#OUTPUT_BED="${OUTDIR}${REF}_windows_${SIZE}bp.bed"
#
#OUTFILE="${INDIR}RDA_reducedmodel_adaptvalues_nocorrec_Group${G}_GQ${GQ}_WZA_format.csv"
#
#### For each of the SNPs, assign its window and add it to the csv under the window_names column
#
## Read the BED file and store window info in the array
#awk -F'\t' 'NR==FNR {
#    # Store window data indexed by scaffold
#    win[$1][NR] = $2 "," $3 "," $4;  # Scaffold -> [start, end, window_name]
#    next
#} 
#BEGIN { FS=" " }  # Set field separator to space for INFILE
#{
#    # Split the locus column to get scaffold and position
#    split($3, a, ":");
#    split(a[2], b, "[");
#    scaffold = a[1];
#    pos = b[1];
#
#    # If the scaffold exists in the win array, process its windows
#    if (scaffold in win) {
#        for (i in win[scaffold]) {
#            split(win[scaffold][i], w, ",");  # Split window into [start, end, window_name]
#            if (pos >= w[1] && pos < w[2]) {  # If SNP falls within the window range
#                print $1 "," $2 "," $3 "," w[3];  # Append window name to the SNP record
#                next;  # Stop checking further windows for this SNP (optimization)
#            }
#        }
#    }
#    # If no window is found, append "NA" 
#    #print $0 ",NA";  
#}' "$OUTPUT_BED" "$INFILE" > "$OUTFILE"
#
##Change the header name 
#sed -i '1i p.values,q.values,locus,window_name' "$OUTFILE"
#
#### Append the MAF column to the file 
#paste -d ',' "$OUTFILE" <(awk '{print $5}' "$MAF") > tmp.csv
#mv tmp.csv "$OUTFILE"
#
#
#source activate WZA
#
##python3 /home/hdenis/Coral-Genomics/Scripts/Assoc_studies/general_WZA_script.py --help
#  
#python3 /home/hdenis/Coral-Genomics/Scripts/Assoc_studies/general_WZA_script.py --correlations ${OUTFILE} --summary_stat p.values --window "window_name" --MAF MAF --output "${INDIR}RDA_reducedmodel_adaptvalues_nocorrec_Group${G}_GQ${GQ}_WZA.csv" --sep ","


#6. Grep specific SNPs and genotypes in specific windows of interest
INDIR="/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Vcf_files/GWAS_files/Imputed_files/"
OUTDIR="/nvme/disk0/lecellier_data/WGS_GBR_NC_data/Assoc_studies_outputs/PicMin/"

G=${SLURM_ARRAY_TASK_ID}


INFILE="${INDIR}aspat_clean_all_chr_SNP_filtered_2_GQ15_0mis_imputed_maf0.05_maxgeno95_Group${G}_relat0.2.vcf.gz"
REGION_FILE="${OUTDIR}PicMin_results_Group134.txt"  
OUTPUT_FILE="${OUTDIR}RDA_PicMin_windows_genotypes_subset_Group${G}.txt"
  
#Create a regions file in bcftools/tabix format (scaffold:start-end)
awk 'NR>1 {print $1 "\t" $9 "\t" $10}' $REGION_FILE > regions.bed
  
tabix $INFILE 
#Extract SNPs in the desired windows using bcftools
bcftools query -R regions.bed -f '[%CHROM\t%POS\t%SAMPLE\t%GT\n]' $INFILE > $OUTPUT_FILE
  
echo "SNPs successfully filtered and saved to $OUTPUT_FILE"






  