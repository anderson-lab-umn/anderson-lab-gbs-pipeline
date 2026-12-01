#!/bin/bash

#SBATCH --job-name=POP_varcall
#SBATCH --time=30:00:00
#SBATCH --partition=msibigmem
#SBATCH --ntasks=24
#SBATCH --mem=300G
#SBATCH --mail-type=ALL
#SBATCH --output="%x_%j.o"
#SBATCH --error="%x_%j.e"

#####################################################################
# Anderson Lab GBS Pipeline - Step 4: Variant Calling               #
#####################################################################

set -o errexit
set -o pipefail
set -o nounset
set -a

##############################################################################
# SITE CONFIGURATION
# The only site-specific path in this script. If you run the pipeline
# somewhere other than MSI, edit it here (PROJECT_ROOT must match in every
# script, 00-05).
##############################################################################
PROJECT_ROOT="/scratch.global/wheatlab"     # projects live at $PROJECT_ROOT/<crop>/<pop>/
##############################################################################

# Load native Rocky 8 modules
module load samtools/1.21
module load bcftools/1.23.1   # bundles htslib 1.23.1; replaces MSI's mislabeled bcftools/1.16-gcc-8.2.0-5d4xg4y (actually 1.6)
module load parallel/20210822

# Parse population name
pop="${SLURM_JOB_NAME%%_varcall}"
echo "[INFO] SLURM job started at $(date)"
echo "[INFO] Parsed population name: $pop"
if [[ -z "$pop" || "$pop" == "POP" ]]; then
    echo "ERROR: The SLURM job name still uses the POP placeholder." >&2
    echo "       Edit '#SBATCH --job-name=POP_varcall' to your project (e.g. F62026_varcall)," >&2
    echo "       or submit with: sbatch --job-name=F62026_varcall 04_variant_calling.sh" >&2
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
    -path "*/${pop}/keyDir/${pop}.cfg" 2>/dev/null | head -n 1 || true)
if [[ -z "$config_file" ]]; then
    echo "[ERROR] Could not find a config file named ${pop}.cfg for project '${pop}'" >&2
    echo "        anywhere under ${PROJECT_ROOT}/<crop>/${pop}/keyDir/." >&2
    echo "        Confirm the project name matches your SLURM job name, and that" >&2
    echo "        00_pipeline_setup.sh has been run for this project." >&2
    exit 1
fi
echo "[INFO] Found config file: $config_file"
source "$config_file"
echo "[INFO] Scratch directory label (crop): ${crop:-unset}"
echo "[INFO] Genome family (genome_crop): ${genome_crop:-$crop} (used for chromosome-naming pattern, see Section 7.3/7.7 in the protocol)"

# Resolve and validate reference genome
if [[ -z "${ref_dir:-}" ]]; then
    echo "[ERROR] ref_dir is not defined in the config file!" >&2
    exit 1
fi

# ref_file_name was added to the config file in the Aug 2026 pipeline update.
# Config files created before that update won't have it.
if [[ -z "${ref_file_name:-}" ]]; then
    echo "[ERROR] ref_file_name is not defined in the config file ($config_file)." >&2
    echo "        This variable was added in the Aug 2026 pipeline update. If this" >&2
    echo "        is an older config file, either re-run 00_pipeline_setup.sh to" >&2
    echo "        regenerate it, or add a line to it by hand, e.g.:" >&2
    echo "            ref_file_name=iwgsc_refseqv2.1_assembly.fa" >&2
    exit 1
fi

export ref_file="${ref_dir}/${ref_file_name}"
echo "[INFO] Using reference genome: $ref_file"

if [[ ! -e "$ref_file" ]]; then
    echo "[ERROR] Reference genome file does not exist: $ref_file" >&2
    echo "        Check ref_dir and ref_file_name in $config_file." >&2
    exit 1
fi

# Check for FASTA index (.fai) required by bcftools mpileup
if [[ ! -e "${ref_file}.fai" ]]; then
    echo "[ERROR] Reference genome FASTA index (.fai) not found for $ref_file" >&2
    echo "[INFO] Generate it with: samtools faidx $ref_file" >&2
    exit 1
fi

# ---------------------------------------------------------------------------
# BAQ (Base Alignment Quality) and variant caller algorithm.
# These come from the config file (set during 00_pipeline_setup.sh) and are
# validated and applied below -- rather than the fixed BAQ-off/consensus-
# caller behavior used in earlier versions of this script.
# ---------------------------------------------------------------------------
baq="${baq:-false}"
if [[ "$baq" != "true" && "$baq" != "false" ]]; then
    echo "[ERROR] 'baq' in $config_file must be 'true' or 'false' (got '$baq')." >&2
    exit 1
fi

caller="${caller:-c}"
if [[ "$caller" != "c" && "$caller" != "m" ]]; then
    echo "[ERROR] 'caller' in $config_file must be 'c' (consensus) or 'm' (multiallelic) (got '$caller')." >&2
    exit 1
fi

# bcftools mpileup's -B flag DISABLES BAQ, so it is only added when baq=false.
# NOTE: this is a plain string, not an array -- GNU parallel runs
# process_chromosome() in new subshells that only inherit exported
# scalar variables and exported functions, not bash arrays.
mpileup_baq_flag=""
if [[ "$baq" == "false" ]]; then
    mpileup_baq_flag="-B"
fi

echo "[INFO] BAQ enabled: $baq"
echo "[INFO] Variant caller algorithm: $caller  (c = consensus, m = multiallelic)"

# Resolve Step 3 (Alignment) directory
align_dir=$(ls -td "${PROJECT_ROOT}/${crop}/${pop}/${pop}_align_verify_"* 2>/dev/null | head -n 1 || true)
echo "[INFO] Found alignment directory: $align_dir"
if [[ -z "$align_dir" || ! -d "$align_dir" ]]; then
    echo "[ERROR] Failed to resolve alignment directory for $pop. Ensure Step 3 ran successfully." >&2
    exit 1
fi

# Create a dedicated output directory for Variant Calling
output_dir="${PROJECT_ROOT}/${crop}/${pop}/${SLURM_JOB_NAME}_${SLURM_JOB_ID}"
mkdir -p "$output_dir"
cd "$output_dir" || { echo "[ERROR] Could not cd into $output_dir" >&2; exit 1; }

# Initialize log file inside keyDir
log_file="${PROJECT_ROOT}/${crop}/${pop}/keyDir/${SLURM_JOB_NAME}_${SLURM_JOB_ID}_runtime.log"
echo "[INFO] Logging to: $log_file"
exec > >(tee -a "$log_file") 2>&1

echo "[INFO] Starting Variant Calling Pipeline for $pop at $(date)"

# Record tool versions (also copied into the Step 5 provenance record).
versions_file="${PROJECT_ROOT}/${crop}/${pop}/keyDir/${pop}.tool_versions.txt"
{
    echo "## Step 4 (varcall) -- SLURM job ${SLURM_JOB_ID} -- $(date)"
    echo "bcftools  $(bcftools --version 2>/dev/null | head -n 2 | paste -sd ' ' - || true)"
    echo "samtools  $(samtools --version 2>/dev/null | head -n 1 || true)"
    echo "parallel  $(parallel --version 2>/dev/null | head -n 1 || true)"
} | tee -a "$versions_file"

# Generate bam list using absolute paths so bcftools can locate them
if [[ ! -f bam.list.txt ]]; then
    echo "[INFO] Generating bam.list.txt"
    find "$align_dir" -maxdepth 1 -name "*.fs.bam" | sort > bam.list.txt
fi

if [[ ! -s bam.list.txt ]]; then
    echo "[ERROR] No BAM files found in $align_dir." >&2
    exit 1
fi

# -----------------------------------------------------------------------
# Determine which sequences in the reference to call variants on.
#
# Wheat's reference headers use a predictable 1A-7D subgenome naming
# scheme, so a chromosome-name pattern is used to grab just the 21 main
# chromosomes and skip unplaced scaffolds. Other crops' references don't
# follow that scheme, so their patterns differ (or are unknown) -- see the
# case statement below.
#
# OVERRIDE: set chr_regex directly in the project .cfg file to bypass all of
# the logic below entirely (including include_unplaced), e.g.:
#     chr_regex=^(chr)?[1-7]R$
# Check your reference's actual sequence names first with:
#     grep "^>" $ref_file | head
# -----------------------------------------------------------------------
if [[ -z "${chr_regex:-}" ]]; then
    # genome_crop identifies which genome family this reference belongs to
    # (wheat/kernza/pennycress/rye) for the purpose of picking a chromosome-
    # naming pattern below. This is independent of $crop, which is just the
    # scratch directory label and can be anything the lab uses in practice
    # -- e.g. kernza projects use scratch label "IWG" and rye projects use
    # "PCRye", even though their genome_crop is "kernza"/"rye" (see Section
    # 7.7 in the protocol). Config files written before this variable
    # existed fall back to $crop, which is correct for any project where
    # the scratch label and genome family happen to be the same (e.g. most
    # wheat and pennycress projects).
    genome_crop="${genome_crop:-$crop}"

    # chr_regex_main matches only the main, chromosome-scale sequences.
    # chr_regex_unplaced (where known) matches the reference's "leftover"
    # bucket of short scaffolds that couldn't be confidently anchored to a
    # chromosome during assembly. include_unplaced (set in the project .cfg
    # file by 00_pipeline_setup.sh) decides whether that bucket is included.
    case "$genome_crop" in
        wheat)
            # Main hexaploid wheat chromosomes: 1A-7D (21 total)
            chr_regex_main="^(chr)?[1-7][ABD]$"
            # IWGSC RefSeq assemblies conventionally label unanchored
            # scaffolds "chrUn" -- verify against your reference if in doubt.
            chr_regex_unplaced="^(chr)?un$"
            ;;
        kernza)
            # Kernza has TWO reference assemblies in active use (v2.1 and
            # v3.1) that use genuinely different chromosome-naming
            # conventions, confirmed directly against both real references
            # by Emily Conley (Aug 2026):
            #   v3.1 (Tintermedium_770_v3.0.fa): 21 main chromosomes across
            #     three subgenomes, named V01-V07/J01-J07/S01-S07. Unplaced:
            #     4 scaffolds named scaffold_<N>.
            #   v2.1 (Tintermedium_503_v2.0.fa): the SAME 21 chromosomes,
            #     but named sequentially Chr01-Chr21 instead -- no
            #     subgenome letter at all. Unplaced: one "ChrUN" sequence
            #     plus 1977 scaffold_<N> sequences (1999 total sequences in
            #     this assembly).
            # chr_regex applies per crop, not per assembly version, so both
            # conventions are matched at once via alternation below --
            # every alternative was checked against real headers from both
            # assemblies to confirm no cross-matching (e.g. v2.1's
            # "scaffold_23" never matches the chromosome pattern, and
            # neither assembly's real chromosome names ever match the
            # unplaced pattern).
            chr_regex_main="^(Chr(0[1-9]|1[0-9]|2[01])|[VJS]0[1-7])$"
            chr_regex_unplaced="^(scaffold_[0-9]+|ChrUN)$"
            ;;
        rye)
            # Rye's 7 chromosomes: 1R-7R. Confirmed against a real rye VCF/
            # TASSEL output by Emily Conley (Aug 2026) -- TASSEL displays
            # site names as S1R_<pos> through S7R_<pos>, where the leading
            # "S" is TASSEL's own site-name prefix, not part of the actual
            # chromosome name, so this confirms the underlying reference
            # chromosomes are named exactly "1R" through "7R". The same
            # reference's unplaced/unknown sequence appears in TASSEL as
            # "SUN...", confirming it is named "UN".
            chr_regex_main="^(chr)?[1-7]R$"
            chr_regex_unplaced="^(chr)?UN$"
            ;;
        pennycress)
            # Pennycress (T_arvense_v2 / MN106-Ref, GCA_911865555.2) is a
            # GenBank (not RefSeq) assembly, so its sequence identifiers are
            # opaque accessions, not friendly labels like wheat's "1A" or
            # kernza's "V01" -- the "chromosome: 1" text in the header is
            # only a description; grep "^>" ref.fa | head shows the actual
            # first-field identifier this pipeline extracts and matches
            # against, e.g. ">OU466857.2 ... chromosome: 1". Confirmed
            # against the lab's real reference by Emily Conley (Aug 2026):
            # the 7 main chromosomes all use "OU" accessions (OU466857
            # through OU466863), while every unplaced scaffold uses a
            # completely different "CAJVSB" whole-genome-shotgun accession
            # prefix -- a different accession FORMAT, not just a different
            # number range, so this distinction is robust.
            chr_regex_main="^OU[0-9]+\.[0-9]+$"
            chr_regex_unplaced="^CAJVSB[0-9]+\.[0-9]+$"
            ;;
        camelina)
            # Camelina sativa is allohexaploid (2n=6x=40, three subgenomes),
            # confirmed against real reference headers by Emily Conley
            # (Aug 2026) to use 20 sequentially-numbered chromosomes
            # (Chr01-Chr20) with NO subgenome-letter distinction in the
            # header (unlike wheat's 1A/1B/1D) -- both real references
            # in use (CsJoelle_USDA, DH55_v3) share this identical
            # convention, so one pattern covers both. DH55_v3 additionally
            # has 343 unplaced scaffolds named "Scaffolds<N>" (capital S,
            # no underscore); CsJoelle_USDA has none (20/20 sequences are
            # named chromosomes, confirmed by exact count).
            chr_regex_main="^Chr(0[1-9]|1[0-9]|20)$"
            chr_regex_unplaced="^Scaffolds[0-9]+$"
            ;;
        *)
            # No naming pattern is known for this crop yet -- fall back to
            # using every sequence header in the reference FASTA as its own
            # variant-calling unit (this already includes any unplaced
            # sequences, so include_unplaced has no effect here). Add a
            # case above once a new crop's reference has been inspected.
            chr_regex_main=""
            chr_regex_unplaced=""
            ;;
    esac

    if [[ "${include_unplaced:-false}" == "true" && -n "$chr_regex_main" ]]; then
        if [[ -n "$chr_regex_unplaced" ]]; then
            chr_regex="(${chr_regex_main})|(${chr_regex_unplaced})"
        else
            echo "[WARNING] include_unplaced=true, but no unplaced-sequence naming pattern is" >&2
            echo "[WARNING] known yet for genome_crop '$genome_crop'. Using main chromosomes only." >&2
            echo "[WARNING] Check your reference (grep \"^>\" $ref_file | head) and set chr_regex" >&2
            echo "[WARNING] manually in the .cfg file if you want unplaced sequences included." >&2
            chr_regex="$chr_regex_main"
        fi
    else
        chr_regex="$chr_regex_main"
    fi
fi


echo "[INFO] Parsing chromosome/sequence names from reference..."
if [[ -n "$chr_regex" ]]; then
    echo "[INFO] Using chr_regex: $chr_regex"
    chrNames=( $(grep "^>" "$ref_file" | awk '{print $1}' | sed 's/>//g' | grep -i -E "$chr_regex" || true) )
else
    echo "[INFO] No chr_regex set or known for genome_crop '$genome_crop' -- using every sequence in the reference."
    chrNames=( $(grep "^>" "$ref_file" | awk '{print $1}' | sed 's/>//g') )
fi

if [[ ${#chrNames[@]} -eq 0 ]]; then
    echo "[ERROR] No sequences matched in $ref_file!" >&2
    if [[ -n "$chr_regex" ]]; then
        echo "        chr_regex was: $chr_regex -- check it against your reference's actual" >&2
        echo "        sequence names with: grep \"^>\" $ref_file | head" >&2
    fi
    exit 1
fi
echo "[INFO] Found ${#chrNames[@]} sequence(s) to process."

if [[ ${#chrNames[@]} -gt 100 ]]; then
    echo "[WARNING] ${#chrNames[@]} sequences were selected for variant calling -- that's a lot" >&2
    echo "[WARNING] for a chromosome-scale reference. If this reference has many small unplaced" >&2
    echo "[WARNING] scaffolds, consider setting chr_regex in the config file to restrict calling" >&2
    echo "[WARNING] to just the main chromosomes/pseudomolecules for a much faster run." >&2
fi

#######################################################################
# Step 2. Parallel Variant Calling
#######################################################################

process_chromosome() {
    set -o pipefail
    local chr="$1"
    echo "[$(date)] Starting variant calling for chromosome: $chr"

    bcftools mpileup -Ou -I ${mpileup_baq_flag} -a DP,AD -f "${ref_file}" -b bam.list.txt -r "$chr" | \
    bcftools call -A${caller}v -Ov -a GQ -o "${pop}.${chr}.vcf"

    local status=$?
    if [[ $status -ne 0 ]]; then
        echo "[$(date)] ERROR: Variant calling failed for chromosome $chr" >&2
        return $status
    fi
    echo "[$(date)] SUCCESS: Variant calling completed for $chr"
    return 0
}
export -f process_chromosome

echo "[INFO] Running parallel variant calling..."
parallel --jobs ${SLURM_NTASKS} process_chromosome ::: "${chrNames[@]}" || {
    echo "[ERROR] One or more chromosomes failed during variant calling." >&2
    exit 1
}

# Concatenate VCF files in sequential order
echo "[INFO] Concatenating chromosome VCFs into a master VCF..."
find . -name "${pop}.*.vcf" | sort -V > vcf.list

bcftools concat -f vcf.list -o "${pop}.vcf" || {
    echo "[ERROR] Failed to concatenate VCFs." >&2
    exit 1
}

echo "[INFO] Master VCF created successfully: ${pop}.vcf"

#######################################################################
# Step 2b. Rename sample columns from BAM paths to short LineIDs
#
# bwa mem (in 03_align_and_verify.sh) does not set a @RG SM tag on the
# BAMs, so bcftools mpileup/call fall back to using each BAM's full file
# path as its sample name (e.g.
# "<PROJECT_ROOT>/wheat/F62026/F62026_align_verify_<jobid>/F62026_0001.fs.bam")
# instead of just "F62026_0001". That's what shows up as the taxa name in
# downstream tools like TASSEL.
#
# This is fixed here with bcftools reheader, applied POSITIONALLY: bcftools
# mpileup -b bam.list.txt assigns sample columns in exactly the order BAMs
# are listed in that file, so a plain list of "clean" names in the same
# order (one per line, no matching by the old name needed) reliably lines
# up with the right column. This avoids needing to re-run Step 3 (an
# expensive, long-running job) just to add read groups.
#######################################################################
echo "[INFO] Renaming sample columns from BAM paths to short LineIDs..."
sample_names_file="${pop}.sample_names.txt"
while IFS= read -r bampath; do
    basename "$bampath" .fs.bam
done < bam.list.txt > "$sample_names_file"

n_bam_names=$(wc -l < "$sample_names_file")
n_vcf_samples=$(bcftools query -l "${pop}.vcf" | wc -l)
if [[ "$n_bam_names" -ne "$n_vcf_samples" ]]; then
    echo "[ERROR] Sample count mismatch: bam.list.txt has $n_bam_names entries but" >&2
    echo "        ${pop}.vcf has $n_vcf_samples sample columns. Skipping the rename to" >&2
    echo "        avoid mislabeling samples -- ${pop}.vcf still has its original," >&2
    echo "        full-path sample names. Investigate before using this VCF." >&2
else
    mv "${pop}.vcf" "${pop}.rawnames.vcf"
    bcftools reheader -s "$sample_names_file" -o "${pop}.vcf" "${pop}.rawnames.vcf"
    rm -f "${pop}.rawnames.vcf"
    echo "[INFO] Sample names in ${pop}.vcf now match LineIDs, e.g.:"
    bcftools query -l "${pop}.vcf" | awk 'NR<=3'
fi

#######################################################################
# Step 3. Verification & Cleanup
#######################################################################

if [[ -f "${pop}.vcf" && -s "${pop}.vcf" ]]; then
    echo "[INFO] Variant Calling Pipeline completed successfully at $(date)!"
    date > "${output_dir}/${pop}.varcall_complete"   # Step 5 checks for this file
else
    echo "[ERROR] Pipeline finished, but master VCF (${pop}.vcf) is missing or empty." >&2
    exit 1
fi
