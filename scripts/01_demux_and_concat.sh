#!/bin/bash

#SBATCH --job-name=POP_demux_concat
#SBATCH --time=16:00:00
#SBATCH -p msibigmem
#SBATCH --ntasks=12
#SBATCH --mem=160GB
#SBATCH --mail-type=ALL
#SBATCH --output="%x_%j.o"
#SBATCH --error="%x_%j.e"

######################################################################
# Anderson Lab GBS Pipeline - Step 1: Demultiplexing & Concatenation #
######################################################################

# This script performs demultiplexing using sabre, validates the integrity
# of the resulting FASTQ files, and then concatenates FASTQ files for
# each sample, including all technical replicates. It also generates a
# report on reads per barcode and logs the final exit code.

# It is designed to be submitted as a SLURM job.

##########################################
# Configuration and Setup
##########################################

# Bash safety flags: exit on any error, use pipes, and exit on unset variables.
set -o errexit
set -o pipefail
set -o nounset
set -o allexport

##############################################################################
# SITE CONFIGURATION
# The only site-specific paths in this script. If you run the pipeline
# somewhere other than MSI, edit these here (PROJECT_ROOT must match in
# every script, 00-05).
##############################################################################
PROJECT_ROOT="/scratch.global/wheatlab"     # projects live at $PROJECT_ROOT/<crop>/<pop>/
CONDA_ACTIVATE="/common/software/install/migrated/anaconda/python3-2020.07-mamba/bin/activate"
SABRE_ENV="/projects/standard/janderso/shared/conda_envs/sabre"   # conda env providing sabre (built from environment.yml)
PARALLEL_BIN="/common/software/install/migrated/parallel/20210822/bin"        # GNU parallel usable inside compat-start
##############################################################################

# Load required modules. Ensure these are available on your system.
module load zlib
module load htslib
export PATH="${PARALLEL_BIN}:$PATH"
module load compatibility/mesabi-centos7
module load conda/python3

# Validate SLURM job name. The job name must be <pop>_demux_concat (e.g., F62026_demux_concat).
if [[ -z "${SLURM_JOB_NAME:-}" ]]; then
    echo "ERROR: SLURM_JOB_NAME is not set! Please submit with a valid job name." >&2
    exit 1
fi

# Define the project name from the job name.
# The '%%' operator removes the matching suffix, allowing for dynamic
# naming of job scripts while still sourcing the correct config file.
pop="${SLURM_JOB_NAME%%_demux_concat}"
if [[ -z "$pop" || "$pop" == "POP" ]]; then
    echo "ERROR: The SLURM job name still uses the POP placeholder." >&2
    echo "       Edit '#SBATCH --job-name=POP_demux_concat' to your project (e.g. F62026_demux_concat)," >&2
    echo "       or submit with: sbatch --job-name=F62026_demux_concat 01_demux_and_concat.sh" >&2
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

# Validate that the 'npools' variable was sourced from the config file.
if [[ -z "${npools:-}" ]]; then
    echo "ERROR: The 'npools' variable is not set in the configuration file!" >&2
    exit 1
fi

# Define directory variables based on configuration
key_dir="${PROJECT_ROOT}/$crop/$pop/keyDir"
output_dir="${PROJECT_ROOT}/$crop/$pop/${SLURM_JOB_NAME}_${SLURM_JOB_ID}"
log_file="$key_dir/${SLURM_JOB_NAME}_${SLURM_JOB_ID}_step1_runtime.log"

# Create the output directory and move into it
mkdir -p "$output_dir" || { echo "ERROR: Could not create $output_dir"; exit 1; }
cd "$output_dir" || { echo "ERROR: Failed to cd into $output_dir"; exit 1; }

# Start logging to both a file and the console
exec > >(tee -a "$log_file") 2>&1

echo "### START: Demultiplexing and Concatenation Job on $(date) ###"
echo "Project Name: $pop"
echo "Crop: $crop"
echo "SLURM Job ID: $SLURM_JOB_ID"
echo "Working Directory: $(pwd)"
echo "Configuration parameters:"
echo "  Project Pop: $pop"
echo "  Number of Pools: $npools"
echo "  Key Directory: $key_dir"
echo "  Output Directory: $output_dir"
echo ""

# Tool versions used by each step are appended to this file (and copied into
# the Step 5 provenance record).
versions_file="$key_dir/${pop}.tool_versions.txt"
echo "## Step 1 (demux_concat) -- SLURM job ${SLURM_JOB_ID} -- $(date)" >> "$versions_file"

##########################################
# Step 1. Demultiplexing with sabre
##########################################
echo "Step 1: Demultiplexing started at $(date)"

# Run sabre inside the compat-start legacy layer. The block exits non-zero if
# the environment can't be activated or any sabre job fails, and the 'if !'
# below catches that. (Previously a sabre failure inside the block was not
# detected, because the block's status was that of its last command.)
if ! compat-start << EOF
    echo '  Activating sabre conda environment...'
    source "${CONDA_ACTIVATE}" "${SABRE_ENV}" || { echo 'ERROR: could not activate ${SABRE_ENV}' >&2; exit 1; }

    echo '  Re-exporting parallel path for the container shell...'
    export PATH="${PARALLEL_BIN}":\$PATH

    echo "sabre     \$(conda list sabre 2>/dev/null | awk '\$1=="sabre"{print \$2}') (\$(command -v sabre))" >> "${versions_file}"
    echo "parallel  \$(parallel --version 2>/dev/null | head -n 1)" >> "${versions_file}"

    echo '  Running sabre in parallel...'
    seq "$npools" | parallel sabre se -f "$key_dir/${pop}_pool{}.fastq.gz" -b "$key_dir/${pop}_pool{}.txt" -u "${pop}_pool{}_unk.fastq" \
        || { echo 'ERROR: one or more sabre jobs failed.' >&2; exit 1; }

    echo '  Cleaning up unknown FASTQ files...'
    rm -f *_unk.fastq

    echo '  Deactivating conda environment...'
    conda deactivate
    exit 0
EOF
then
    echo "ERROR: Demultiplexing failed! Check the log file for details." >&2
    exit 1
fi

echo "Step 1: Demultiplexing completed successfully at $(date)"
echo ""

#####################################################################
# Step 2. Report Reads per Barcode
#####################################################################
echo "Step 2: Generating reads per barcode report at $(date)"
# Use grep to find the lines with read counts and awk to format the output.
# The output is saved to a tab-delimited file in the key directory.
grep "FastQ records for barcode" "$log_file" | \
awk '{
    barcode = $5;
    gsub(/:/, "", barcode);
    reads = $6;
    gsub(/,/, "", reads);
    print barcode "\t" reads;
}' > "$key_dir/fastq_records_per_barcode.txt"

echo "Reads per barcode report saved to $key_dir/fastq_records_per_barcode.txt"
echo ""

#################################################################
# Step 3. FASTQ Integrity Check
#################################################################
echo "Step 3: Starting FASTQ integrity check at $(date)"

fail_list="${key_dir}/fastq_failed_files_${SLURM_JOB_ID}.txt"
fail_dir="${key_dir}/corrupt_fastq_files"
mkdir -p "$fail_dir"
> "$fail_list"

# Define the function to check FASTQ file integrity using awk for speed.
check_fastq_integrity() {
    local file="$1"
    local bad=$(awk '
        BEGIN { err=0 }
        {
            if (NR % 4 == 1 && substr($0, 1, 1) != "@") { err=1; exit }
            if (NR % 4 == 2) { seq_len = length($0) }
            if (NR % 4 == 3 && substr($0, 1, 1) != "+") { err=1; exit }
            if (NR % 4 == 0 && length($0) != seq_len) { err=1; exit }
        }
        END { 
            if (NR % 4 != 0) { err=1 }
            print err
        }
    ' "$file")
    
    # Report the file status.
    if [[ "$bad" -eq 1 ]]; then
        echo "Error: Corrupt file detected: $file" >&2
        echo "$file" >> "$fail_list"
    fi
}
export -f check_fastq_integrity
export fail_list
export fail_dir

# Use parallel to run the check on all demultiplexed FASTQ files.
# The `-j` flag limits the number of jobs to prevent overloading the system.
echo "  Running integrity check in parallel..."
find . -maxdepth 1 -name "*.fastq" | parallel -j${SLURM_NTASKS} check_fastq_integrity {}

# If any files failed the check, move them to the quarantine directory.
if [[ -s "$fail_list" ]]; then
    echo "  Found corrupt files. Moving to quarantine directory: $fail_dir"
    while read -r f; do
        mv "$f" "$fail_dir/"
    done < "$fail_list"
    echo "  Corrupt files moved. See $fail_list for list."
fi

echo "Step 3: FASTQ integrity check completed at $(date)"
echo ""

##########################################
# Step 4. Concatenation
##########################################
echo "Step 4: Concatenation started at $(date)"

# Define the function to concatenate FASTQ files for each sample.
fqcat() {
    local id="$1"
    echo "  Concatenating files for ID: $id"
    # Check if there are any files to concatenate.
    local files_to_concat
    files_to_concat=$(echo "${id}"_*.fastq)
    
    # If the wildcard expansion results in the literal pattern, no files were found.
    if [[ "$files_to_concat" == "${id}_*.fastq" ]]; then
        echo "  Skipping: No files found for ID: $id" >&2
        return
    fi

    # Concatenate the existing files.
    cat $files_to_concat > "${id}.fastq"
}
export -f fqcat

# Define the file containing the list of corrupt files.
fail_list="${key_dir}/fastq_failed_files_${SLURM_JOB_ID}.txt"

# Get the list of all sample IDs from the barcode files.
txt_files=($key_dir/${pop}_pool*.txt)
if [[ ${#txt_files[@]} -eq 0 ]]; then
    echo "ERROR: No matching files for ${pop}_pool*.txt in $key_dir"
    exit 1
fi
echo "  Found matching barcode files. Parsing sample IDs..."

# Get a list of IDs to skip (those with corrupt files).
if [[ -s "$fail_list" ]]; then
    skip_ids=$(awk -F'/' '{print $NF}' "$fail_list" | sed 's/_[A-Z]\.fastq//' | sort -u)
else
    skip_ids=""
fi

# Parse the sample IDs and filter out the skipped IDs.
echo "  Filtering out IDs with corrupt files..."
# Create a new list of valid IDs by filtering out the skipped IDs.
valid_ids=$(awk 'NF>0 { print $2 }' "${txt_files[@]}" | \
    awk -F_ '{ print $1"_"$2 }' | \
    sort -u | \
    while read id; do
        if ! echo "$skip_ids" | grep -q "^$id$"; then
            echo "$id"
        else
            echo "  Skipping ID due to corrupt file: $id" >&2
        fi
    done)

# Now pass the clean list of valid IDs to parallel.
echo "$valid_ids" | parallel --will-cite fqcat {}

# Cleanup intermediate demultiplexed FASTQ files with single-letter suffixes (e.g., '_A').
echo "  Cleaning up intermediate files..."
rm *_[A-Z].fastq

echo "Step 4: Concatenation completed at $(date)"
echo ""
echo "### END: Pipeline Step 1 completed successfully on $(date) ###"
