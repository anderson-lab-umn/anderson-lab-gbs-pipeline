#!/bin/bash

#SBATCH --job-name=POP_align_verify
#SBATCH --partition=msibigmem
#SBATCH --time=28:00:00
#SBATCH --ntasks=12
#SBATCH --cpus-per-task=4
#SBATCH --mem=640G
#SBATCH --mail-type=ALL
#SBATCH --output="%x_%j.o"
#SBATCH --error="%x_%j.e"

#####################################################################
# Anderson Lab GBS Pipeline - Step 3: Alignment & Verification      #
#####################################################################

set -o errexit
set -o pipefail
set -o nounset

##############################################################################
# SITE CONFIGURATION
# The only site-specific path in this script. If you run the pipeline
# somewhere other than MSI, edit it here (PROJECT_ROOT must match in every
# script, 00-05).
##############################################################################
PROJECT_ROOT="/scratch.global/wheatlab"     # projects live at $PROJECT_ROOT/<crop>/<pop>/
##############################################################################

# Load native Rocky 8 modules
module load bwa/0.7.17
module load samtools/1.21
module load parallel/20210822

# Export all variables for parallel processes
set -a

# Validate SLURM job name
if [[ -z "${SLURM_JOB_NAME:-}" ]]; then
    echo "ERROR: SLURM_JOB_NAME is not set!" >&2
    exit 1
fi

pop="${SLURM_JOB_NAME%%_align_verify}"
if [[ -z "$pop" || "$pop" == "POP" ]]; then
    echo "ERROR: The SLURM job name still uses the POP placeholder." >&2
    echo "       Edit '#SBATCH --job-name=POP_align_verify' to your project (e.g. F62026_align_verify)," >&2
    echo "       or submit with: sbatch --job-name=F62026_align_verify 03_align_and_verify.sh" >&2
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

# align_q is optional in older config files -- default to 30 (the pipeline's
# long-standing default) if it isn't set, but say so clearly.
if [[ -z "${align_q:-}" ]]; then
    echo "WARNING: 'align_q' not set in $config_file -- defaulting to 30."
    align_q=30
fi
if ! [[ "$align_q" =~ ^[0-9]+$ ]]; then
    echo "ERROR: align_q must be a whole number (got '$align_q'). Check $config_file." >&2
    exit 1
fi

shopt -s extglob

key_dir="${PROJECT_ROOT}/${crop}/${pop}/keyDir"
output_dir="${PROJECT_ROOT}/${crop}/${pop}/${SLURM_JOB_NAME}_${SLURM_JOB_ID}"
log_file="$key_dir/${SLURM_JOB_NAME}_${SLURM_JOB_ID}_runtime.log"

quarantine_dir="${PROJECT_ROOT}/${crop}/${pop}/quarantine_blanks"
bam_list="$output_dir/bam.list.txt"
summary_results="$key_dir/flagstat_summary.txt"

[[ ! -d "$key_dir" ]] && { echo "ERROR: $key_dir does not exist." >&2; exit 1; }
[[ ! -d "$ref_dir" ]] && { echo "ERROR: $ref_dir does not exist." >&2; exit 1; }

# Locate reference genome FASTA
declare -a ref_array=( "$ref_dir"/*.@(fa|fna|fasta) )
if (( "${#ref_array[@]}" == 1 )); then
    if [[ ! -r "${ref_array[0]}".bwt ]]; then
        echo "ERROR: Genome is not indexed. Index reference genome with BWA before running." >&2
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

# Tee stdout/stderr to runtime log
exec > >(tee -a "$log_file") 2>&1

echo "### START: Alignment and Verification Job on $(date) ###"
echo "Project Name: $pop"
echo "Crop: $crop"
echo "SLURM Job ID: $SLURM_JOB_ID"
echo "Working Directory: $(pwd)"
echo "Configuration parameters:"
echo "  Project Pop: $pop"
echo "  Reference File: $ref_file"
echo "  Minimum alignment quality (align_q): $align_q"
echo ""

# Record tool versions (also copied into the Step 5 provenance record).
versions_file="$key_dir/${pop}.tool_versions.txt"
{
    echo "## Step 3 (align_verify) -- SLURM job ${SLURM_JOB_ID} -- $(date)"
    echo "bwa       $( (bwa 2>&1 || true) | awk '/^Version/{print $2; exit}' )"
    echo "samtools  $(samtools --version 2>/dev/null | head -n 1 || true)"
    echo "parallel  $(parallel --version 2>/dev/null | head -n 1 || true)"
} | tee -a "$versions_file"
echo ""

###########################################
# Step 1. Prepare Environment & Files
###########################################

echo "Step 1: Preparing environment and locating input files at $(date)"

step2_dir=$(ls -td "${PROJECT_ROOT}"/"$crop"/"$pop"/"$pop"_trim_* 2>/dev/null | head -n 1)
if [[ -z "$step2_dir" || ! -d "$step2_dir" ]]; then
    echo "ERROR: No valid Step 2 (trimming) directory found!" >&2
    exit 1
fi

mkdir -p "$output_dir" || { echo "ERROR: Could not create $output_dir"; exit 1; }
cd "$step2_dir" || { echo "ERROR: Failed to navigate to Step 2 directory: $step2_dir" >&2; exit 1; }

if ! ls *.trimmed.fastq 1> /dev/null 2>&1; then
    echo "ERROR: No trimmed FASTQ files found in $step2_dir" >&2
    exit 1
fi

###########################################
# Step 2. Alignment & Sorting
###########################################

echo "Step 2: Performing alignment and sorting at $(date)"

process_fastq() {
    local fq="$1"
    local base="$(basename "$fq" .trimmed.fastq)"
    local bam="${output_dir}/${base}.fs.bam"
    local log="${output_dir}/${base}.log"

    echo "[$(date)] Starting alignment for $fq"

    bwa mem -t 4 "$ref_file" "$fq" 2>>"$log" \
      | samtools view -bF 2308 -q "$align_q" - 2>>"$log" \
      | samtools sort -@ 4 -o "$bam" - 2>>"$log"

    local pipe_status=${PIPESTATUS[0]}
    if [[ $pipe_status -ne 0 ]]; then
        echo "[$(date)] ERROR: BWA alignment failed for $fq with status $pipe_status" >&2
        return 1
    fi

    if ! samtools index -c "$bam" 2>>"$log"; then
        echo "[$(date)] ERROR: Indexing failed for $bam" >&2
        return 1
    fi

    echo "[$(date)] Finished alignment for $fq"
    return 0
}
export -f process_fastq

# Run alignments in parallel using SLURM allocated tasks
find . -maxdepth 1 -name "*.trimmed.fastq" | sort | parallel --jobs ${SLURM_NTASKS} process_fastq {}

###########################################
# Step 3. Quarantine & Verification
###########################################

echo "Step 3: Starting quarantine and verification at $(date)"

cd "$output_dir" || { echo "ERROR: Failed to navigate to $output_dir"; exit 1; }

# Two kinds of samples are set aside here, before the zero-read check below:
#   - blanks/negative controls: 'blank' anywhere in the name (case-insensitive)
#   - x...x placeholders for lines that did not germinate, e.g. F62026_x0018x
#     or F62026_x0897x_rep2 (the LineID is wrapped in x's)
# Both are expected to have few or no reads, so they would otherwise stop
# the run at the zero-read check.
echo "Step 3.1: Quarantining blanks ('blank' in the name) and x...x placeholders (e.g. ${pop}_x0018x)..."
mkdir -p "$quarantine_dir"
shopt -s nocaseglob nullglob
blank_files=( *blank* )
shopt -u nocaseglob
for f in *; do
    if [[ "$f" =~ _x[^_.]+x(_|\.) && "${f,,}" != *blank* ]]; then
        blank_files+=( "$f" )
    fi
done
shopt -u nullglob

if (( ${#blank_files[@]} > 0 )); then
    mv "${blank_files[@]}" "$quarantine_dir/"
    echo "Quarantined ${#blank_files[@]} file(s) to: $quarantine_dir"
else
    echo "No blanks or x...x placeholders found -- nothing quarantined this run."
fi

###########################################
# Step 3.1b. Report on this run's quarantined blanks/placeholders
###########################################
# Gives an at-a-glance way to confirm these are genuinely near-zero (true
# negative controls, or intentional non-germination placeholders -- see the
# protocol's naming conventions section) rather than having to inspect each
# one by hand. Only reports on files quarantined in THIS run (captured in
# blank_files above), not whatever else may already be sitting in
# quarantine_blanks/ from a previous Step 3 attempt for this project.
blank_summary="$key_dir/quarantine_blanks_summary.txt"
if (( ${#blank_files[@]} > 0 )); then
    echo "Building quarantined-sample summary (mapped read count + file size)..."
    printf "%-40s\t%12s\t%10s\n" "Sample" "MappedReads" "FileSize" > "$blank_summary"
    for f in "${blank_files[@]}"; do
        case "$f" in
            *.fs.bam)
                sample="$(basename "$f" .fs.bam)"
                bam_path="$quarantine_dir/$f"
                reads=$(samtools flagstat "$bam_path" 2>/dev/null | head -n 1 | awk '{print $1}')
                size_human=$(du -h "$bam_path" 2>/dev/null | cut -f1)
                printf "%-40s\t%12s\t%10s\n" "$sample" "${reads:-NA}" "${size_human:-NA}" >> "$blank_summary"
                ;;
        esac
    done
    echo "Quarantined-sample summary written to: $blank_summary"
    echo "--- Preview ---"
    cat "$blank_summary"
else
    echo "No blanks/placeholders were quarantined this run -- skipping summary report."
fi

echo "Step 3.2: Verifying alignments at $(date)"
find . -maxdepth 1 -name "*.fs.bam" | sort > "$bam_list"
num_bams=$(wc -l < "$bam_list")

if [[ $num_bams -eq 0 ]]; then
    echo "ERROR: No BAM files (.fs.bam) were generated during Step 2!" >&2
    exit 1
fi

echo "Generated $bam_list with $num_bams files for verification."

verify_bam() {
    local bam_file="$1"
    local tmp_file=$(mktemp)
    local output=""

    if ! output=$(samtools flagstat "$bam_file" 2>"$tmp_file" | head -n 1); then
        echo "ERROR: samtools flagstat failed for file '$bam_file'" >&2
        cat "$tmp_file" >&2
        rm -f "$tmp_file"
        echo -e "0\t$bam_file"
        return 0
    fi

    rm -f "$tmp_file"
    local total_reads=$(echo "$output" | awk '{print $1}')

    if [[ -z "$total_reads" || ! "$total_reads" =~ ^[0-9]+$ ]]; then
        echo "WARNING: Could not parse read count for '$bam_file'" >&2
        echo -e "0\t$bam_file"
        return 0
    fi

    echo -e "$total_reads\t$bam_file"
    return 0
}
export -f verify_bam

echo "Running samtools flagstat in parallel..."
parallel --will-cite -j${SLURM_NTASKS} "verify_bam {}" < "$bam_list" > "$summary_results"

###########################################
# Step 4. Final Verification
###########################################

echo "Checking for potential alignment issues..."
if grep -q "^0[[:space:]]" "$summary_results"; then
    echo "ERROR: The following file(s) had zero reads or failed flagstat verification:" >&2
    grep "^0[[:space:]]" "$summary_results" >&2
    exit 1
fi

echo "Step 3.2: BAM integrity check completed successfully at $(date)"
echo ""
echo "### END: Pipeline Step 3 completed successfully on $(date) ###"
