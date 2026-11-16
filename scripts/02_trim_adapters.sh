#!/bin/bash

#SBATCH --job-name=POP_trim
#SBATCH --time=02:30:00
#SBATCH -p msismall
#SBATCH --ntasks=12
#SBATCH --mem=40GB
#SBATCH --mail-type=ALL
#SBATCH --output="%x_%j.o"
#SBATCH --error="%x_%j.e"

#####################################################################
# Anderson Lab GBS Pipeline - Step 2: Adapter Trimming              #
#####################################################################

# This script trims the sequencing adapter (AGATCGGAAGAGC) from the FASTQ
# files generated in the previous demultiplexing step and discards reads
# shorter than read_len (from the config file). It uses `cutadapt` in
# parallel and then validates the output. NOTE: no base-quality trimming or
# quality filtering is performed.

# It is designed to be submitted as a SLURM job.

###########################################
# Configuration and Setup
###########################################

# Bash safety flags: exit on any error, use pipes, and exit on unset variables.
set -o errexit
set -o pipefail
set -o nounset
set -o allexport
set -a # Export all variables for parallel processes. This is crucial for cutadapt.

##############################################################################
# SITE CONFIGURATION
# The only site-specific paths in this script. If you run the pipeline
# somewhere other than MSI, edit these here (PROJECT_ROOT must match in
# every script, 00-05).
##############################################################################
PROJECT_ROOT="/scratch.global/wheatlab"     # projects live at $PROJECT_ROOT/<crop>/<pop>/
PARALLEL_BIN="/common/software/install/migrated/parallel/20210822/bin"        # GNU parallel usable inside compat-start
##############################################################################

# Load required modules.
module load zlib
module load cutadapt
module load htslib
module load compatibility/mesabi-centos7

# Validate SLURM job name.
if [[ -z "${SLURM_JOB_NAME:-}" ]]; then
    echo "ERROR: SLURM_JOB_NAME is not set! Please submit with a valid job name." >&2
    exit 1
fi

# Define the project name from the job name. The '%%' operator removes the
# longest matching suffix, e.g., 'F52020' from 'F52020_trim'.
pop="${SLURM_JOB_NAME%%_trim}"
if [[ -z "$pop" || "$pop" == "POP" ]]; then
    echo "ERROR: The SLURM job name still uses the POP placeholder." >&2
    echo "       Edit '#SBATCH --job-name=POP_trim' to your project (e.g. F62026_trim)," >&2
    echo "       or submit with: sbatch --job-name=F62026_trim 02_trim_adapters.sh" >&2
    exit 1
fi

# ---------------------------------------------------------------------------
# Resolve the project config file.
# Config files live at ${PROJECT_ROOT}/<crop>/<pop>/keyDir/<pop>.cfg,
# but the crop isn't known until the config file itself is read -- so rather
# than assuming any single crop, this searches under ${PROJECT_ROOT}
# for a keyDir/<pop>.cfg file matching this project, wherever it lives.
# ---------------------------------------------------------------------------
config_file=$(find "${PROJECT_ROOT}" -maxdepth 4 -type f \
    -path "*/${pop}/keyDir/${pop}.cfg" 2>/dev/null | head -n 1)
if [[ -z "$config_file" ]]; then
    echo "ERROR: Could not find a config file named ${pop}.cfg for project '${pop}'" >&2
    echo "       anywhere under ${PROJECT_ROOT}/<crop>/${pop}/keyDir/." >&2
    echo "       Confirm the project name matches your SLURM job name, and that" >&2
    echo "       00_pipeline_setup.sh has been run for this project." >&2
    exit 1
fi
echo "Found config file: $config_file"
source "$config_file"

# Validate that the 'read_len' variable was sourced from the config file.
if [[ -z "${read_len:-}" ]]; then
    echo "ERROR: Variable 'read_len' is not set. Check $config_file." >&2
    exit 1
fi

# Enable extended globbing for pattern matching (e.g., @(fa|fna|fasta)).
shopt -s extglob

# Define directory variables based on configuration.
key_dir="${PROJECT_ROOT}/${crop}/${pop}/keyDir"
output_dir="${PROJECT_ROOT}/${crop}/${pop}/${SLURM_JOB_NAME}_${SLURM_JOB_ID}"
log_file="$key_dir/${SLURM_JOB_NAME}_${SLURM_JOB_ID}_runtime.log"

# Check for required directories and exit if they don't exist.
[[ ! -d "$key_dir" ]] && { echo "ERROR: $key_dir does not exist." >&2; exit 1; }
[[ ! -d "$ref_dir" ]] && { echo "ERROR: $ref_dir does not exist." >&2; exit 1; }

# Initialize arrays to check for necessary files.
declare -a ref_array=( "$ref_dir"/*.@(fa|fna|fasta) )
declare -a barc_array=( "$key_dir"/"${pop}"*.txt )
declare -a seq_array=( "$key_dir"/"${pop}"*.fastq.gz )

# Check reference genome file and BWA index.
if (( "${#ref_array[@]}" == 1 )); then
    if [[ ! -r "${ref_array[0]}".bwt ]]; then
        echo "ERROR: Genome is not indexed. Index the reference genome with BWA before running." >&2
        exit 1
    else
        export ref_file="${ref_array[0]}"
        echo "Genome assembly used by pipeline: $ref_file"
    fi
elif (( "${#ref_array[@]}" == 0 )); then
    echo "ERROR: No FASTA file found in $ref_dir" >&2
    exit 1
else
    echo "ERROR: Multiple FASTA files found in $ref_dir" >&2
    exit 1
fi

# Start logging to both a file and the console.
exec > >(tee -a "$log_file") 2>&1

echo "### START: Adapter Trimming Job on $(date) ###"
echo "Project Name: $pop"
echo "Crop: $crop"
echo "SLURM Job ID: $SLURM_JOB_ID"
echo "Working Directory: $(pwd)"
echo "Configuration parameters:"
echo "  Project Pop: $pop"
echo "  Read Length: $read_len"
echo "  Reference File: $ref_file"
echo ""

# Tool versions used by each step are appended to this file (and copied into
# the Step 5 provenance record).
versions_file="$key_dir/${pop}.tool_versions.txt"
echo "## Step 2 (trim) -- SLURM job ${SLURM_JOB_ID} -- $(date)" >> "$versions_file"

###########################################
# Step 1. Prepare Environment & Files
###########################################

# Find the most recently created demux_concat directory from Step 1.
step1_dir=$(ls -td "${PROJECT_ROOT}"/"$crop"/"$pop"/"$pop"_demux_concat_* 2>/dev/null | head -n 1)
if [[ -z "$step1_dir" || ! -d "$step1_dir" ]]; then
    echo "ERROR: No valid Step 1 directory found!" >&2
    exit 1
fi

# Navigate to the Step 1 output directory to find the input files.
cd "$step1_dir" || { echo "ERROR: Failed to navigate to Step 1 directory: $step1_dir" >&2; exit 1; }

# Create output directory for this step.
mkdir -p "$output_dir" || { echo "ERROR: Could not create $output_dir"; exit 1; }

# Check for input FASTQ files.
if ! ls *.fastq 1> /dev/null 2>&1; then
    echo "ERROR: No FASTQ files found for trimming! Check the directory: $step1_dir" >&2
    exit 1
fi

###########################################
# Step 2. Adapter Trimming and Length Filtering
###########################################

echo "Step 2: Trimming adapters and removing short reads at $(date)"

# Clean up old log files to ensure a clean run.
rm -f failed_trimming.log trimming_success.log

# Grab the directory where cutadapt is located before entering compat-start
CUTADAPT_DIR=$(dirname $(which cutadapt))

# Use compat-start to safely enter the legacy CentOS 7 environment
compat-start << EOF
    # Export cutadapt and parallel paths into the container environment
    export PATH=${CUTADAPT_DIR}:${PARALLEL_BIN}:\$PATH

    # Ensure GNU parallel is available inside the container.
    if ! command -v parallel &> /dev/null; then
        echo "ERROR: GNU parallel is not installed or not in PATH." >&2
        exit 1
    fi

    # Ensure cutadapt is available inside the container.
    if ! command -v cutadapt &> /dev/null; then
        echo "ERROR: cutadapt is not installed or not in PATH." >&2
        exit 1
    fi

    echo "cutadapt  \$(cutadapt --version 2>/dev/null)" >> "${versions_file}"
    echo "parallel  \$(parallel --version 2>/dev/null | head -n 1)" >> "${versions_file}"

    echo '  Running cutadapt in parallel...'
    ls *.fastq | parallel --jobs 12 '
        cutadapt -a AGATCGGAAGAGC -m '$read_len' -o {.}.trimmed.fastq {} \
        && echo "Successfully trimmed: {}" >> trimming_success.log \
        || echo "FAILED: {}" >> failed_trimming.log
    '
EOF

###########################################
# Step 3. Verification & Finalization
###########################################

echo "Step 3: Verifying trimmed files and cleaning up at $(date)"

# Check if any trimmed files were created.
if ! ls *.trimmed.fastq 1> /dev/null 2>&1; then
    echo "ERROR: No trimmed files were created." >&2
    exit 1
fi

# Move trimmed files to the output directory.
mv *.trimmed.fastq "$output_dir/"

# Move temporary logs to the key_dir.
if [[ -f trimming_success.log ]]; then mv trimming_success.log "$key_dir/"; fi
if [[ -f failed_trimming.log ]]; then
    mv failed_trimming.log "$key_dir/"
    echo "WARNING: cutadapt failed for $(wc -l < "$key_dir/failed_trimming.log") file(s). See $key_dir/failed_trimming.log" >&2
fi

echo "Trimmed files moved to $output_dir"
echo "Log files moved to $key_dir"

echo "### END: Pipeline Step 2 completed successfully on $(date) ###"
