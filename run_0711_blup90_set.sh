#!/bin/bash
#$ -cwd                # Run in current directory
#$ -N job_0711_compilations		# Job name
#$ -l h_rt=08:00:00    # Runtime request (adjust as needed)
#$ -l h_vmem=64G        # Memory per core
#$ -pe sharedmem 1     # Number of cores
#$ -o /exports/eddie/scratch/$USER/project/output/0711_compilations/compilations.o      # Standard output
#$ -e /exports/eddie/scratch/$USER/project/output/0711_compilations/compilations.e      # Standard error

# Define output directory
OUTDIR="/exports/eddie/scratch/$USER/project/output/0711_compilations"
mkdir -p "$OUTDIR"

# Change working directory
cd "$OUTDIR"

# Load Intel runtime library
source /etc/profile.d/modules.sh
module load intel/oneAPI_2024.1


# Link symblolic to input files
## raw files
ln -s ../../input/genotype_fixed.txt .
ln -s ../../input/map_fixed.txt .
ln -s ../../input/data_NUE.txt .
ln -s ../../input/data_pedigree.txt .

# Detect processing time
START_TIME=$(date)
SECONDS=0

# 1. Programm renum: Write re-numbering parameter file
echo "# Parameter file for program renf90" > renum_f90.par
echo "# columns of the data file"  >> renum_f90.par
echo "# ID parity lact_week parity_week year_month_record age feed_group feed_group_new NUE "  >> renum_f90.par
echo "DATAFILE"  >> renum_f90.par
echo "data_NUE.txt"  >> renum_f90.par
echo "TRAITS"  >> renum_f90.par
echo "9"  >> renum_f90.par
echo "FIELDS_PASSED TO OUTPUT"  >> renum_f90.par
echo "1  #passing alphanumeric"  >> renum_f90.par
echo "WEIGHT(S)"  >> renum_f90.par
echo ""  >> renum_f90.par
echo "RESIDUAL_VARIANCE"  >> renum_f90.par
echo "0.5"  >> renum_f90.par
echo "EFFECT"  >> renum_f90.par
echo "4 cross alpha  #parity_week"  >> renum_f90.par
echo "EFFECT"  >> renum_f90.par
echo "5 cross alpha  #year_month_record"  >> renum_f90.par
echo "EFFECT"  >> renum_f90.par
echo "6 cross alpha  #age"  >> renum_f90.par
echo "EFFECT"  >> renum_f90.par
echo "8 cross alpha  #feed_group_new"  >> renum_f90.par
echo "EFFECT"  >> renum_f90.par
echo "1 cross alpha # ID_for_pe"  >> renum_f90.par
echo "RANDOM"  >> renum_f90.par
echo "diagonal"  >> renum_f90.par
echo "(CO)VARIANCES"  >> renum_f90.par
echo "0.5"  >> renum_f90.par
echo "EFFECT"  >> renum_f90.par
echo "1 cross alpha  # ID_for_animal"  >> renum_f90.par
echo "RANDOM"  >> renum_f90.par
echo "animal"  >> renum_f90.par
echo "FILE"  >> renum_f90.par
echo "data_pedigree.txt"  >> renum_f90.par
echo "FILE_POS"  >> renum_f90.par
echo "1 2 3 0 0"  >> renum_f90.par
echo "SNP_FILE"  >> renum_f90.par
echo "genotype_fixed.txt"  >> renum_f90.par
echo "PED_DEPTH"  >> renum_f90.par
echo "0"  >> renum_f90.par
echo "INBREEDING"  >> renum_f90.par
echo "pedigree"  >> renum_f90.par
echo "(CO)VARIANCES"  >> renum_f90.par
echo "0.5"  >> renum_f90.par
echo "OPTION missing -999"  >> renum_f90.par

# 1. Program renum: run renumbering program
echo renum_f90.par |  ../../bin/renumf90 | tee renum_f90.log

# 2. Program Renf90: modify renf90.par file to preGSf90 par file
sed '/^OPTION/d' renf90.par > preGS_f90.par
echo "OPTION SNP_file genotype_fixed.txt"  >> preGS_f90.par
echo "OPTION map_file map_fixed.txt"  >> preGS_f90.par
echo "OPTION minfreq 0.05"  >> preGS_f90.par
echo "OPTION callrate 0.90"  >> preGS_f90.par
echo "OPTION callrateAnim 0.90"  >> preGS_f90.par
echo "OPTION sex_chr 30"  >> preGS_f90.par
echo "OPTION saveCleanSNPs"  >> preGS_f90.par
echo "OPTION outcallrate"  >> preGS_f90.par
echo "OPTION plotpca print"  >> preGS_f90.par

#  2. Program Renf90: run pregsf90 program
echo preGS_f90.par |  ../../bin/preGSf90 | tee preGS_f90.log


# 3. Program Aireml: modify renf90.par file to aireml_genomic par file
sed '/^OPTION/d' renf90.par > aireml_genomic.par
echo "OPTION method VCE" >> aireml_genomic.par
echo "OPTION missing -999"  >> aireml_genomic.par
echo "OPTION SNP_file genotype_fixed.txt_clean"  >> aireml_genomic.par
echo "OPTION no_quality_control"  >> aireml_genomic.par
echo "OPTION se_covar_function h2 G_6_6_1_1/(G_5_5_1_1+G_6_6_1_1+R_1_1)"  >> aireml_genomic.par

# 3. Program Aireml: run aireml_genomic program
echo aireml_genomic.par |  ../../bin/blupf90+ | tee aireml_genomic.log

# 4. Program GEBV: modify renf90.par file to blupf90+_BLUP par file
sed '/^OPTION/d' renf90.par > blupf90+_BLUP.par

# get the variance component from blupf90.log
Va=$(awk 'NR==8' blupf90.log)
Vpe=$(awk 'NR==6' blupf90.log)
Ve=$(awk 'NR==10' blupf90.log)

## 4. Program GEBV: assign variance component solutions to blupf90+_BLUP par file
## line 36 have genetic var, line 20 have residual var, line 28 have permanent environment var
sed -i "36s/.*/$Va/" blupf90+_BLUP.par
sed -i "20s/.*/$Ve/" blupf90+_BLUP.par
sed -i "28s/.*/$Vpe/" blupf90+_BLUP.par

## 4. Program GEBV: add more options for gebv (ssgwas with pvalue)
echo "OPTION method BLUP"  >> blupf90+_BLUP.par
echo "OPTION missing -999"  >> blupf90+_BLUP.par
echo "OPTION SNP_file genotype_fixed.txt_clean"  >> blupf90+_BLUP.par
echo "OPTION snp_p_value"  >> blupf90+_BLUP.par
echo "OPTION sol se"  >> blupf90+_BLUP.par
echo "OPTION origID"  >> blupf90+_BLUP.par
echo "OPTION store_accuracy 6 orig"  >> blupf90+_BLUP.par
echo "OPTION acctype 1.0"  >> blupf90+_BLUP.par
echo "OPTION map_file map_fixed.txt_clean"  >> blupf90+_BLUP.par
echo "OPTION no_quality_control"  >> blupf90+_BLUP.par
echo "OPTION sex_chr 30"  >> blupf90+_BLUP.par

## 4. Program GEBV: run blupf90+ for GEBV
echo blupf90+_BLUP.par |  ../../bin/blupf90+ | tee blupf90+_BLUP.log

## 5. Program post GWAS for snp effects: postGSf90 for snp effect, p values
sed '/^OPTION/d' blupf90+_BLUP.par > postGS_f90.par
echo "OPTION SNP_file genotype_fixed.txt_clean"  >> postGS_f90.par
echo "OPTION snp_p_value"  >> postGS_f90.par
echo "OPTION map_file map_fixed.txt_clean"  >> postGS_f90.par
echo "OPTION sex_chr 30"  >> postGS_f90.par
echo "OPTION no_quality_control"  >> postGS_f90.par
echo "OPTION Manhattan_plot_R"  >> postGS_f90.par
echo "OPTION solutions_postGS solutions"  >> postGS_f90.par
echo "OPTION windows_variance 10"  >> postGS_f90.par
echo "OPTION windows_variance_type 1" >> postGS_f90.par

# 5. Program post GWAS for snp effects: run postGSf90
echo postGS_f90.par |  ../../bin/postGSf90 | tee postGS_f90.log

# Done

# Detect running time
END_TIME=$(date)
DURATION=$SECONDS

{
  echo "=== Job Started at : $START_TIME"
  echo "=== Job Ended at   : $END_TIME"
  echo "=== Duration       : $(($DURATION / 60)) minutes and $(($DURATION % 60)) seconds)"
} | tee -a 0709_compilations_running_time.log
