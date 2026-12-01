#!/bin/bash

#SBATCH --job-name=filterPOP
#SBATCH --time=8:00:00
#SBATCH --partition=agsmall
#SBATCH --ntasks=8
#SBATCH --mem=20GB
#SBATCH --mail-type=ALL
#SBATCH --output="%x_%j.o"
#SBATCH --error="%x_%j.e"

#####################################################################
# Anderson Lab GBS Pipeline - Step 5: VCF Filtering                 #
#####################################################################
#
# UNLIKE STEPS 1-4, THIS SCRIPT IS MEANT TO BE EDITED EVERY TIME
# ---------------------------------------------------------------
# The right filtering thresholds depend on:
#   1) Your crop's mating system (self-pollinated/inbred vs. open-
#      pollinated/outcrossing), and
#   2) What you intend to do with the data (biparental/multi-parent
#      mapping, GWAS/diversity panel, genomic prediction).
# Edit the "USER-EDITABLE FILTERING PARAMETERS" block below before
# submitting. Presets for common scenarios are provided as comments
# just above that block -- copy the one that fits and adjust as needed.
#
# JOB NAME FORMAT: filter<pop>  e.g. filterF62026
# (Note: this is a PREFIX, unlike Steps 1-4 which use a <pop>_stepname
# SUFFIX. Get this wrong and the script cannot find your project.)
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

# Load native Rocky 8 modules. Step 5 runs entirely in the native
# environment -- no compat-start / conda layer is needed here.
module load bcftools/1.23.1   # bundles htslib 1.23.1; replaces MSI's mislabeled bcftools/1.16-gcc-8.2.0-5d4xg4y (actually 1.6)
command -v bgzip >/dev/null || { echo "[ERROR] bgzip not found after loading bcftools/1.23.1" >&2; exit 1; }

# Parse population name (strips the 'filter' prefix from the job name)
pop="${SLURM_JOB_NAME#filter}"
echo "[INFO] SLURM job started at $(date)"
echo "[INFO] Parsed population name: $pop"
if [[ -z "$pop" || "$pop" == "POP" ]]; then
    echo "ERROR: The SLURM job name still uses the POP placeholder." >&2
    echo "       Edit '#SBATCH --job-name=filterPOP' to your project (e.g. filterF62026)," >&2
    echo "       or submit with: sbatch --job-name=filterF62026 05_filter_variants.sh" >&2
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
echo "[INFO] Config file found: $config_file"
set -a
source "$config_file"
set +a

##############################################################################
# QUICK-START PRESETS
# Copy the block that matches your project into the "USER-EDITABLE FILTERING
# PARAMETERS" section below, then adjust further if you know your data
# warrants it (e.g., unusually low sequencing depth, a very small marker
# panel, etc). These are reasonable starting points, not hard rules.
#
# WHEAT -- GWAS (diversity panel)
#   (favor consistent, well-supported calls; MAF set higher to remove rare-
#   allele noise that inflates false-positive associations)
#     MQ=40  DP=5  GQ=20  MISS_LENIENT=90  IMISS=85  MISS_STRICT=20  MAF=0.05
#     REQUIRE_HOM_ALT=true  APPLY_HET_FILTER=true  HET_MAX=5-10
#
# CAMELINA -- GWAS (diversity panel)
#   (allohexaploid, predominantly self-pollinated -- same treatment as
#   wheat; see the REQUIRE_HOM_ALT note below)
#     MQ=40  DP=5  GQ=20  MISS_LENIENT=90  IMISS=85  MISS_STRICT=20  MAF=0.05
#     REQUIRE_HOM_ALT=true  APPLY_HET_FILTER=true  HET_MAX=5-10
#
# PENNYCRESS -- GWAS (diversity panel)
#     MQ=40  DP=5  GQ=20  MISS_LENIENT=90  IMISS=85  MISS_STRICT=20  MAF=0.05
#     REQUIRE_HOM_ALT=false  APPLY_HET_FILTER=false (optional -- see note below)
#
# WHEAT -- Genomic prediction (diversity panel)
#   (favor consistent, well-supported calls; MAF set lower than GWAS since
#   rare alleles can still carry real predictive signal for a model, even
#   though they'd be noise-prone for association testing)
#     MQ=40  DP=5  GQ=20  MISS_LENIENT=90  IMISS=85  MISS_STRICT=20  MAF=0.01
#     REQUIRE_HOM_ALT=true  APPLY_HET_FILTER=true  HET_MAX=5-10
#
# CAMELINA -- Genomic prediction (diversity panel)
#     MQ=40  DP=5  GQ=20  MISS_LENIENT=90  IMISS=85  MISS_STRICT=20  MAF=0.01
#     REQUIRE_HOM_ALT=true  APPLY_HET_FILTER=true  HET_MAX=5-10
#
# PENNYCRESS -- Genomic prediction (diversity panel)
#     MQ=40  DP=5  GQ=20  MISS_LENIENT=90  IMISS=85  MISS_STRICT=20  MAF=0.01
#     REQUIRE_HOM_ALT=false  APPLY_HET_FILTER=false (optional -- see note below)
#
# WHEAT -- biparental / multi-parent MAPPING population (RILs or DH lines)
#   (maximize marker density for building a genetic map)
#     MQ=40  DP=3  GQ=0  MISS_LENIENT=95  IMISS=95  MISS_STRICT=50  MAF=0
#     REQUIRE_HOM_ALT=true  APPLY_HET_FILTER=true  HET_MAX=10
#
# CAMELINA -- biparental / multi-parent MAPPING population (RILs or DH lines)
#     MQ=40  DP=3  GQ=0  MISS_LENIENT=95  IMISS=95  MISS_STRICT=50  MAF=0
#     REQUIRE_HOM_ALT=true  APPLY_HET_FILTER=true  HET_MAX=10
#
# PENNYCRESS -- biparental / multi-parent MAPPING population
#   (maximize marker density for building a genetic map)
#     MQ=40  DP=3  GQ=0  MISS_LENIENT=95  IMISS=95  MISS_STRICT=50  MAF=0
#     REQUIRE_HOM_ALT=false  APPLY_HET_FILTER=false (optional -- see note below)
#
# KERNZA -- any use case (near-obligate outcrosser)
#     MQ=40  DP=3  GQ=0  MISS_LENIENT=95  IMISS=95  MISS_STRICT=50  MAF=0
#     REQUIRE_HOM_ALT=false  APPLY_HET_FILTER=false   <-- ALWAYS false/false for kernza
#
# IMPORTANT -- APPLY_HET_FILTER is only appropriate for predominantly-
# homozygous material (RILs, DH lines, established inbred diversity panels).
# NEVER enable it for true F2/segregating populations -- see the note below
# before turning this on for a new project.
#
# NOTE ON MAF -- every MAF value above is a starting point, not a
# requirement. Consider setting MAF=0 (skip this filter entirely) if you're
# not yet sure how the data will ultimately be used, or expect to use it for
# more than one purpose -- a less-filtered VCF can always be filtered
# further later (e.g. by minor allele frequency in TASSEL), but a site
# removed here is gone for good. Keeping MAF=0 out of this pipeline and
# deciding the MAF threshold downstream, per analysis, is often the more
# flexible choice.
##############################################################################

##############################################################################
# USER-EDITABLE FILTERING PARAMETERS
# ---------------------------------------------------------------------------
# NOTE: these values are set explicitly here and are NOT read from the
# project .cfg file, on purpose -- filtering needs to be re-decided for
# each project/analysis, not inherited from setup-time defaults.
# ---------------------------------------------------------------------------
#
# MQ  -- Step 0. Minimum mapping quality. 40 is a reasonable default
#        regardless of crop.
#
# DP  -- Step 1. Minimum per-genotype read depth to trust a call.
#        Low-coverage GBS (~1-5x average): 2-3
#        Higher-coverage GBS (>10x average): 5-8
#
# GQ  -- Step 1. Minimum per-genotype quality (Phred-scaled). Set to 0 to
#        skip GQ filtering entirely -- common for low-coverage GBS, where
#        GQ is often uninformative because so few reads support each call.
#        20 is a reasonable floor if you do have higher coverage.
#
# MISS_LENIENT -- Step 2. Site-level % missing allowed, applied BEFORE bad
#        individuals are removed. Keep this permissive (90-95%) so that
#        genuinely bad *individuals* can be identified and dropped in
#        Step 3, without prematurely throwing away sites just because a
#        handful of samples failed to sequence well.
#
# IMISS -- Step 3. % missing data allowed per individual/sample. Samples
#        exceeding this are dropped entirely.
#        Mapping populations: 90-95% (keep as many progeny as possible)
#        Diversity/GWAS/genomic prediction panels: 80-90% (it's usually
#        worth being stricter and dropping poorly-sequenced accessions,
#        since panel quality matters more than raw sample count)
#
# MISS_STRICT -- Step 4. Final site-level % missing allowed.
#        Mapping populations: 50% is typical -- maximizing marker density
#        matters more than every marker being complete, since missing
#        genotypes can often be inferred from linked markers later.
#        Diversity/GWAS/genomic prediction panels: stricter, e.g. 20%,
#        since consistent marker calls across the whole panel matter more
#        than raw marker count, and imputation quality depends on it.
#
# MAF -- Step 4. Minor allele frequency filter (fraction, e.g. 0.05 = 5%).
#        Mapping populations (biparental/small): leave at 0. Rare alleles
#        are still informative for linkage mapping.
#        GWAS (diversity panel): 0.05 is a common starting point, to remove
#        singleton/near-singleton genotyping errors that inflate false-
#        positive association signals.
#        Genomic prediction (diversity panel): 0.01 is a common starting
#        point -- generally set lower than GWAS, since a rare allele can
#        still carry real predictive signal for a model even though it
#        would be too noise-prone to trust for association testing.
#        Whatever your use case: consider leaving MAF=0 here (skip this
#        filter entirely) if you're not yet sure how the data will
#        ultimately be used, or expect more than one downstream use. A
#        less-filtered VCF can always be filtered further later -- e.g. by
#        minor allele frequency in TASSEL -- but a site removed here is
#        gone for good.
#
# REQUIRE_HOM_ALT -- Step 4. "true" or "false". Requires at least one
#        homozygous-ALT genotype call (across all samples) for a site to
#        be kept.
#        WHEAT AND CAMELINA. This targets homoeologous mismapping: both
#        crops are allohexaploid with three highly similar subgenomes
#        (wheat: A/B/D; camelina: three subgenomes, confirmed in the
#        literature to be "highly undifferentiated," with most genes
#        carrying three homoeologous copies -- Kagale et al. 2014).
#        Reads from a true multi-copy homoeologous locus can pile up on
#        one subgenome's coordinate and masquerade as a single, uniquely-
#        mapped SNP that is heterozygous in every sample. Real segregating
#        SNPs in a self-pollinated species are expected to produce
#        homozygous-alt individuals somewhere in the population (both
#        wheat and camelina are predominantly self-pollinated -- camelina
#        confirmed at ~0.1-0.3% outcrossing, explicitly compared to wheat
#        in the literature); sites that never do are suspect. Requiring
#        >=1 homozygous-alt call is a simple, effective filter for many of
#        these artifacts.
#        DO NOT enable this for Kernza. Kernza is a near-obligate
#        outcrosser, so a large fraction of REAL, biologically valid
#        sites are heterozygous in most or all individuals. Applying this
#        filter to Kernza will incorrectly discard true polymorphic sites.
#        Leave "false" for Pennycress unless you have crop-specific
#        evidence that a paralog-driven analog of this artifact is a
#        problem (Pennycress is diploid, so homoeologous mismapping in
#        the wheat sense is not expected).
#
# APPLY_HET_FILTER / HET_MAX -- Step 4 (optional). Additionally excludes
#        sites where more than HET_MAX% of samples are heterozygous.
#        COMPLEMENTARY to REQUIRE_HOM_ALT, not redundant with it:
#        REQUIRE_HOM_ALT only catches the most extreme case, a site with
#        NOT ONE homozygous-alt call anywhere in the population. A site
#        can clear that bar easily (just one hom-alt sample) while still
#        being mostly-heterozygous population-wide -- e.g. from partial
#        homoeologous collapse, occasional gene conversion between
#        subgenome copies, or ordinary genotyping noise. HET_MAX catches
#        those. Use both together for wheat; REQUIRE_HOM_ALT alone is a
#        much looser filter than it might look.
#        ONLY appropriate for material that is expected to be
#        predominantly homozygous already -- RILs, doubled-haploid (DH)
#        lines, or an established inbred diversity panel. DO NOT use this
#        on true F2 (segregating, not-yet-inbred) material: a real
#        segregating marker in an F2 is EXPECTED to show ~50%
#        heterozygous calls under normal Mendelian inheritance -- a het
#        ceiling would wrongly discard your real markers, not artifacts.
#        Reasonable starting thresholds (HET_MAX, as a percent):
#          RILs, F6+ (well-inbred): 5-10
#          RILs, F3-F5 (more residual heterozygosity expected): 15-20
#          Doubled-haploid (DH) lines: 5 (any real heterozygosity here is
#            inherently suspect, not just unlikely)
#          Diversity panel of established inbred cultivars: 5-10
#        Same crop restrictions as REQUIRE_HOM_ALT: leave
#        APPLY_HET_FILTER=false for Kernza (heterozygosity is the
#        expected norm there, not an artifact). For Pennycress this is a
#        more general genotyping-QC filter (paralogs, contamination,
#        noise) rather than the wheat-specific subgenome-collapse
#        mechanism -- optional, not required.
#
# APPLY_SEG_TEST / SEG_POP_TYPE / SEG_SIGNIFICANCE / SEG_MIN_N -- Step 4c
#        (optional). FOR TRUE BIPARENTAL (SINGLE-CROSS) POPULATIONS ONLY --
#        see the note below before using this for a multi-parent
#        population (NAM, MAGIC, diverse multi-founder RIL panel).
#
#        Why this exists instead of just using MAF: in a true single-cross
#        biparental population (F2, or RILs/DH lines derived from one F1),
#        a real segregating locus is expected to sit at ~50% allele
#        frequency, not some arbitrary "common enough" threshold -- each
#        line is homozygous for one parental allele or the other (or
#        heterozygous, in F2), and absent selection roughly half should
#        carry each. A naive MAF floor can't tell a genuinely rare-but-real
#        allele (there isn't one, in a clean 2-parent cross) apart from a
#        genotyping/mapping error -- and worse, it can't distinguish an
#        error from real segregation distortion, a genuine biological
#        phenomenon (e.g. near self-incompatibility loci, hybrid necrosis
#        genes, or other genetic incompatibilities) that a QTL mapper may
#        specifically want to keep and study, not discard. A formal
#        segregation-ratio test targets the actual question -- "does this
#        site deviate significantly from the ratio Mendelian inheritance
#        predicts" -- rather than using population frequency as an
#        imperfect proxy for it.
#
#        SEG_POP_TYPE -- "RIL_DH" or "F2". Determines the expected ratio:
#          RIL_DH: tests homozygous-called individuals only (1:1 AA:aa
#            expected; heterozygous calls are excluded from this specific
#            test, not tested against any ratio here -- if you also want a
#            general heterozygosity QC check, that's what APPLY_HET_FILTER
#            above is for).
#          F2: tests all called individuals (1:2:1 AA:Aa:aa expected).
#        Using the wrong SEG_POP_TYPE for your actual population structure
#        will give meaningless results -- if in doubt, this is worth
#        double-checking before enabling this filter.
#
#        SEG_SIGNIFICANCE -- one of 0.05, 0.01, 0.001, 0.0001, 0.00001.
#        The site's chi-square statistic is compared against the critical
#        value for this significance level (and SEG_POP_TYPE's degrees of
#        freedom); a site exceeding it is dropped. With thousands of GBS
#        markers tested at once, a loose threshold like 0.05 will flag many
#        genuinely normal markers by chance alone -- 0.0001 (the default)
#        is a conservative choice that only catches severe distortion.
#        Loosen it (e.g. to 0.01) if you want a more sensitive test and are
#        comfortable with more false positives among the flagged sites.
#
#        SEG_MIN_N -- minimum number of testable genotype calls (called,
#        non-missing, and — for RIL_DH — homozygous) required to run the
#        test at a site. Sites with fewer are always kept (not tested,
#        since the test has no real power with very few observations).
#
#        A full per-site report (genotype counts, chi-square value, and
#        keep/drop decision for every site) is written to
#        <pop>.segregation_test_report.txt for inspection -- this filter
#        does not just silently drop sites; you can see exactly why.
#
#        NOT appropriate for multi-parent populations (NAM, MAGIC, diverse
#        multi-founder RIL panels): the expected segregation ratio there
#        depends on the specific mating design and founder structure, not
#        a simple 1:1 or 1:2:1 rule, so this test does not apply. Leave
#        APPLY_SEG_TEST=false for those -- MAF=0 (unchanged) is still the
#        right call there, since founder-private alleles are genuinely
#        informative even at low population-wide frequency.
##############################################################################

MQ=CHANGE_ME
DP=CHANGE_ME
GQ=CHANGE_ME
MISS_LENIENT=CHANGE_ME
IMISS=CHANGE_ME
MISS_STRICT=CHANGE_ME
MAF=CHANGE_ME
REQUIRE_HOM_ALT=CHANGE_ME   # wheat/camelina: true  |  kernza/pennycress: false  (see note above)
APPLY_HET_FILTER=CHANGE_ME  # see note above before enabling
HET_MAX=CHANGE_ME           # max % of samples allowed to be heterozygous at a site, if APPLY_HET_FILTER=true
APPLY_SEG_TEST=false   # TRUE BIPARENTAL populations only, see note above
SEG_POP_TYPE=NA        # RIL_DH or F2 -- only used if APPLY_SEG_TEST=true
SEG_SIGNIFICANCE=NA    # 0.05, 0.01, 0.001, 0.0001 or 0.00001 -- only used if APPLY_SEG_TEST=true
SEG_MIN_N=NA           # minimum testable genotype calls -- only used if APPLY_SEG_TEST=true

# Optional sample handling -- leave as "" to skip:
EXCLUDE_SAMPLE_REGEX=""   # samples whose names match this (grep -E) are removed BEFORE any filtering, e.g. "empty|blank"
STRIP_PREFIX=""           # removed from the start of every sample name in the FINAL VCF only, e.g. "URN2026_"

##############################################################################
# This is a shared TEMPLATE. Every value above must be set for your specific
# project before this will run -- copy the QUICK-START PRESET above that
# matches your crop and analysis goal, then adjust further if your data
# warrants it. The script refuses to run with any placeholder left in place,
# rather than silently inheriting whoever last edited this file's choices.
##############################################################################
for _param_name in MQ DP GQ MISS_LENIENT IMISS MISS_STRICT MAF REQUIRE_HOM_ALT APPLY_HET_FILTER HET_MAX APPLY_SEG_TEST SEG_POP_TYPE SEG_SIGNIFICANCE SEG_MIN_N; do
    if [[ -z "${!_param_name:-}" || "${!_param_name:-}" == "CHANGE_ME" ]]; then
        echo "[ERROR] $_param_name is unset, empty, or still set to the placeholder value CHANGE_ME." >&2
        echo "        Edit the USER-EDITABLE FILTERING PARAMETERS block near the top" >&2
        echo "        of this script before submitting -- copy the QUICK-START PRESET" >&2
        echo "        above that matches your crop and analysis goal, then adjust as" >&2
        echo "        needed. See Section 6 of the protocol for full guidance by" >&2
        echo "        scenario." >&2
        exit 1
    fi
done
unset _param_name

##############################################################################

# Resolve Step 4 (Variant Calling) directory
varcall_dir=$(ls -td "${PROJECT_ROOT}/${crop}/${pop}/${pop}_varcall_"* 2>/dev/null | head -n 1 || true)
echo "[INFO] Found variant calling directory: $varcall_dir"
if [[ -z "$varcall_dir" || ! -d "$varcall_dir" ]]; then
    echo "[ERROR] Failed to resolve variant calling directory for $pop. Ensure Step 4 succeeded." >&2
    exit 1
fi

# Verify master VCF exists
MASTER_VCF="${varcall_dir}/${pop}.vcf"
if [[ ! -f "$MASTER_VCF" ]]; then
    echo "[ERROR] Master VCF ($MASTER_VCF) not found!" >&2
    exit 1
fi
# Step 4 writes <pop>.varcall_complete only after it finishes successfully.
if [[ ! -f "${varcall_dir}/${pop}.varcall_complete" ]]; then
    echo "[ERROR] No ${pop}.varcall_complete in $varcall_dir -- Step 4 may not have finished." >&2
    echo "        Check that run's log. If it DID finish (runs from before this check" >&2
    echo "        was added don't write the marker), create it by hand and resubmit:" >&2
    echo "            date > ${varcall_dir}/${pop}.varcall_complete" >&2
    exit 1
fi

# Create output directory for Filtering
output_dir="${PROJECT_ROOT}/${crop}/${pop}/${SLURM_JOB_NAME}_${SLURM_JOB_ID}"
mkdir -p "$output_dir"
cd "$output_dir" || { echo "[ERROR] Could not cd into $output_dir" >&2; exit 1; }

# Initialize log file
log_file="${PROJECT_ROOT}/${crop}/${pop}/keyDir/${SLURM_JOB_NAME}_${SLURM_JOB_ID}_runtime.log"
echo "[INFO] Logging to: $log_file"
exec > >(tee -a "$log_file") 2>&1

# Symlink master VCF
ln -s "$MASTER_VCF" "${pop}.vcf"

echo "[INFO] Starting VCF Filtering Pipeline for $pop at $(date)"

# Calculate floating-point missingness fractions safely
MISS_LENIENT_DEC=$(awk -v m="$MISS_LENIENT" 'BEGIN {print m/100}')
MISS_STRICT_DEC=$(awk -v m="$MISS_STRICT" 'BEGIN {print m/100}')

echo "[INFO] Filtering Parameters:"
echo "   Min MQ: $MQ"
echo "   Min DP: $DP"
echo "   Min GQ: $GQ"
echo "   Individual Missingness: >$IMISS%"
echo "   Site Missingness (Strict): >$MISS_STRICT% ($MISS_STRICT_DEC)"
echo "   Site Missingness (Lenient): >$MISS_LENIENT% ($MISS_LENIENT_DEC)"
echo "   Minor Allele Frequency: $MAF"
echo "   Require >=1 homozygous-ALT call: $REQUIRE_HOM_ALT"
echo "   Heterozygosity ceiling filter: $APPLY_HET_FILTER (max ${HET_MAX}% het if enabled)"
echo "   Segregation ratio test: $APPLY_SEG_TEST (pop type=$SEG_POP_TYPE, significance=$SEG_SIGNIFICANCE if enabled)"
echo "   Samples excluded before filtering: names matching '${EXCLUDE_SAMPLE_REGEX:-<none>}'"
echo "   Prefix stripped from final sample names: '${STRIP_PREFIX:-<none>}'"

INPUT_VCF="${pop}.vcf"

# Steps 0-2 run as ONE streamed pipeline (-Ou passes uncompressed BCF between
# commands), so the full-size Step 0 and Step 1 intermediate VCFs are never
# written to disk. Results are identical to running the steps separately.
#   Step 0: remove samples matching EXCLUDE_SAMPLE_REGEX (if set), so they don't
#           affect missingness or allele frequencies; then the MQ filter
#   Step 1: set low-depth / low-GQ genotypes to missing; keep biallelic SNPs
#   Step 2: lenient site-level missingness filter
EXCLUDED_SAMPLES="${pop}.ExcludedBeforeFiltering.txt"
n_input_samples=$(bcftools query -l "$INPUT_VCF" | wc -l)
if [[ -n "$EXCLUDE_SAMPLE_REGEX" ]]; then
    bcftools query -l "$INPUT_VCF" | { grep -E "$EXCLUDE_SAMPLE_REGEX" || true; } > "$EXCLUDED_SAMPLES"
else
    > "$EXCLUDED_SAMPLES"
fi
n_excluded=$(wc -l < "$EXCLUDED_SAMPLES")
if [[ "$n_excluded" -ge "$n_input_samples" ]]; then
    echo "[ERROR] EXCLUDE_SAMPLE_REGEX='$EXCLUDE_SAMPLE_REGEX' matches all $n_input_samples samples." >&2
    exit 1
fi
SAMPLE_ARGS=()
if [[ "$n_excluded" -gt 0 ]]; then
    echo "[INFO] Step 0: Removing $n_excluded of $n_input_samples samples matching '$EXCLUDE_SAMPLE_REGEX' (listed in $EXCLUDED_SAMPLES)"
    SAMPLE_ARGS=(-S "^${EXCLUDED_SAMPLES}")
else
    echo "[INFO] Step 0: No samples excluded before filtering ($n_input_samples samples)"
fi
echo "[INFO] Step 0: Filtering by Mapping Quality (MQ >= $MQ)"
echo "[INFO] Step 1: Hard Filtering (DP >= $DP, GQ >= $GQ) and keeping biallelic SNPs"
echo "[INFO] Step 2: Lenient site-level filter (>${MISS_LENIENT}% missing)"
VCF_STEP2="${pop}.mq${MQ}.dp${DP}.gq${GQ}.biallelic.site_miss${MISS_LENIENT}.vcf"
bcftools view ${SAMPLE_ARGS[@]+"${SAMPLE_ARGS[@]}"} -Ou "$INPUT_VCF" | \
bcftools filter -i "MQ>=${MQ}" -Ou | \
bcftools filter -S . -e "FMT/DP<${DP} | FMT/GQ<${GQ}" -Ou | \
bcftools view -m2 -M2 -v snps -Ou | \
bcftools view -e "F_MISSING > ${MISS_LENIENT_DEC}" -o "$VCF_STEP2"
echo "[INFO] Steps 0-2 complete: $((n_input_samples - n_excluded)) samples written to $VCF_STEP2"

# Step 3: Remove Individuals with High Missingness
echo "[INFO] Step 3: Removing individuals with >${IMISS}% missing data"
TOTAL_SITES=$(bcftools view -H "$VCF_STEP2" | wc -l) || true
VCF_STEP3="${pop}.mq${MQ}.dp${DP}.gq${GQ}.biallelic.site_miss${MISS_LENIENT}.indv_miss${IMISS}.vcf"

if [[ "$TOTAL_SITES" -eq 0 ]]; then
    echo "[WARNING] VCF has 0 sites after Step 2. Skipping individual missingness filter."
    cp "$VCF_STEP2" "$VCF_STEP3"
else
    MISSING_THRESHOLD=$(awk -v t="$TOTAL_SITES" -v m="$IMISS" 'BEGIN {print t * m / 100}')
    echo "[INFO] Total sites: $TOTAL_SITES | Max missing sites allowed per sample: $MISSING_THRESHOLD"

    SAMPLES_TO_KEEP="${pop}.SamplesToKeep.txt"
    SAMPLES_TO_DROP="${pop}.SamplesToDrop.txt"
    > "$SAMPLES_TO_KEEP"
    > "$SAMPLES_TO_DROP"

    awk '
    BEGIN { FS="\t"; OFS="\t" }
    /^#CHROM/ {
        for (i=10; i<=NF; i++) samples[i-9] = $i
        next
    }
    /^#/{next}
    {
        for (i=10; i<=NF; i++) {
            if ($i ~ /^\.([\/|]\.)?(:|$)/) missing_counts[samples[i-9]]++
        }
    }
    END {
        for (i=1; i<=length(samples); i++) {
            if (!(samples[i] in missing_counts)) missing_counts[samples[i]] = 0
            print samples[i], missing_counts[samples[i]]
        }
    }' "$VCF_STEP2" | while read -r sample_id missing_count; do
        if (( $(awk -v mc="$missing_count" -v mt="$MISSING_THRESHOLD" 'BEGIN {print (mc > mt)}') )); then
            echo "$sample_id" >> "$SAMPLES_TO_DROP"
        else
            echo "$sample_id" >> "$SAMPLES_TO_KEEP"
        fi
    done

    echo "[INFO] Dropping $(wc -l < "$SAMPLES_TO_DROP") individuals. Keeping $(wc -l < "$SAMPLES_TO_KEEP")."
    bcftools view -S "$SAMPLES_TO_KEEP" -o "$VCF_STEP3" "$VCF_STEP2"
fi

# Step 4: Strict site-level missingness, MAF, and (optionally) Homozygous
# Alternate filter. REQUIRE_HOM_ALT controls whether the 'GT="AA"' condition
# (>=1 homozygous-ALT genotype call in the population) is applied -- see the
# parameter notes above. Leave this OFF for Kernza.
#
# NOTE: the missingness and hom-alt conditions are combined into a SINGLE
# -i expression (using &&), not separate -e/-i flags on the same command.
# bcftools does not allow -i and -e in one call ("Only one of -i or -e can
# be given."), so this combined -i form is used regardless of which
# bcftools version is loaded.
#
# NOTE: --min-ac 1:minor is always applied, independent of MAF. This
# excludes sites that are monomorphic across the whole population but
# differ from the reference genome -- e.g. every sample carries the same
# allele, which happens to not match whatever base the reference happens
# to have at that position. These sites get called as "variants" (there
# IS a difference from the reference), but carry zero information within
# the population being studied, since nothing actually segregates. Raised
# from real prior experience with reference-based wheat GBS calling (Aug
# 2026). MAF=0 alone does not catch this: a minor allele frequency of
# exactly 0 (i.e. completely absent) still satisfies "frequency >= 0".
# --min-ac 1:minor instead requires at least one copy of the minor allele
# to actually exist -- distinguishing "rare but real" from "completely
# absent" -- so it protects real rare segregating variants (the reason
# MAF=0 exists for mapping populations) while still requiring genuine
# within-population polymorphism. This is intentionally NOT a user-
# editable parameter: it is a correctness floor that should always apply,
# regardless of crop or scenario.
if [[ "$REQUIRE_HOM_ALT" == "true" ]]; then
    echo "[INFO] Step 4: Removing sites with >${MISS_STRICT}% missing data, MAF < ${MAF}, requiring >=1 homozygous-ALT call and >=1 copy of the minor allele"
    VCF_STEP4="${pop}.mq${MQ}.dp${DP}.gq${GQ}.biallelic.site_miss${MISS_STRICT}.indv_miss${IMISS}.maf${MAF}.homalt.vcf"
    bcftools view --threads ${SLURM_NTASKS} --min-af "${MAF}:minor" --min-ac 1:minor -i "F_MISSING<=${MISS_STRICT_DEC} && GT=\"AA\"" -o "$VCF_STEP4" "$VCF_STEP3"
else
    echo "[INFO] Step 4: Removing sites with >${MISS_STRICT}% missing data, MAF < ${MAF} (homozygous-ALT filter disabled), requiring >=1 copy of the minor allele"
    VCF_STEP4="${pop}.mq${MQ}.dp${DP}.gq${GQ}.biallelic.site_miss${MISS_STRICT}.indv_miss${IMISS}.maf${MAF}.vcf"
    bcftools view --threads ${SLURM_NTASKS} --min-af "${MAF}:minor" --min-ac 1:minor -e "F_MISSING > ${MISS_STRICT_DEC}" -o "$VCF_STEP4" "$VCF_STEP3"
fi

# Step 4b (optional): Heterozygosity ceiling filter. Complementary to
# REQUIRE_HOM_ALT, not redundant with it -- see the parameter notes above
# for why.
#
# NOTE: the heterozygous fraction is computed directly with awk rather than
# with bcftools' F_PASS() expression, which some bcftools builds do not
# support (they report 'the tag "INFO/F_PASS" is not defined in the VCF
# header'). This keeps the filter independent of bcftools version. The
# denominator is
# CALLED (non-missing) samples only, matching Step 4c's convention, not
# all samples -- a site with only a few called genotypes and a high
# heterozygous fraction among them is excluded even if most samples at
# that site are missing.
if [[ "$APPLY_HET_FILTER" == "true" ]]; then
    HET_MAX_DEC=$(awk -v h="$HET_MAX" 'BEGIN {print h/100}')
    echo "[INFO] Step 4b: Removing sites where >${HET_MAX}% of called samples are heterozygous"

    HET_REPORT="${pop}.heterozygosity_filter_report.txt"
    VCF_STEP4B="${VCF_STEP4%.vcf}.het${HET_MAX}.vcf"

    awk -v het_max_dec="$HET_MAX_DEC" -v report_file="$HET_REPORT" -v out_vcf="$VCF_STEP4B" '
    BEGIN {
        FS="\t"; OFS="\t"
        print "CHROM","POS","N_Het","N_Called","HetFraction","Result" > report_file
        n_before = 0; n_after = 0
    }
    /^#/ { print $0 > out_vcf; next }
    {
        n_before++
        chrom=$1; pos=$2
        n_het=0; n_called=0
        for (i=10; i<=NF; i++) {
            split($i, a, ":")
            gt = a[1]
            gsub(/\|/, "/", gt)
            if (gt == "./." || gt == ".") continue
            n_called++
            if (gt == "0/1" || gt == "1/0") n_het++
        }
        if (n_called == 0) {
            print chrom, pos, n_het, n_called, "NA", "KEEP(no_calls)" >> report_file
            print $0 > out_vcf
            n_after++
            next
        }
        het_frac = n_het / n_called
        if (het_frac > het_max_dec) {
            print chrom, pos, n_het, n_called, het_frac, "DROP" >> report_file
        } else {
            print chrom, pos, n_het, n_called, het_frac, "KEEP" >> report_file
            print $0 > out_vcf
            n_after++
        }
    }
    END {
        removed = n_before - n_after
        printf "[INFO] Heterozygosity ceiling filter: %d sites in, %d sites out (%d removed)\n", n_before, n_after, removed
    }' "$VCF_STEP4"

    echo "[INFO] Full per-site results written to: $HET_REPORT"

    VCF_STEP4="$VCF_STEP4B"
fi

# Step 4c (optional): Segregation ratio test, for TRUE BIPARENTAL (single-
# cross) populations only -- see the parameter notes above. Computes a
# chi-square statistic per site against the expected Mendelian ratio for
# SEG_POP_TYPE, writes a full per-site report for inspection, and writes
# only the sites that don't significantly deviate directly to the output
# VCF in the same awk pass.
#
# NOTE: this step and Step 4b compute their statistic AND write qualifying
# VCF lines directly in one awk pass, rather than building a sites list and
# subsetting with bcftools view -R (which requires bgzip-compressed input).
# No bcftools is involved in the filtering itself, and the file is read once.
if [[ "$APPLY_SEG_TEST" == "true" ]]; then
    case "${SEG_POP_TYPE}_${SEG_SIGNIFICANCE}" in
        RIL_DH_0.05)    SEG_CHISQ_MAX=3.84 ;;
        RIL_DH_0.01)    SEG_CHISQ_MAX=6.63 ;;
        RIL_DH_0.001)   SEG_CHISQ_MAX=10.83 ;;
        RIL_DH_0.0001)  SEG_CHISQ_MAX=15.13 ;;
        RIL_DH_0.00001) SEG_CHISQ_MAX=19.51 ;;
        F2_0.05)        SEG_CHISQ_MAX=5.99 ;;
        F2_0.01)        SEG_CHISQ_MAX=9.21 ;;
        F2_0.001)       SEG_CHISQ_MAX=13.82 ;;
        F2_0.0001)      SEG_CHISQ_MAX=18.42 ;;
        F2_0.00001)     SEG_CHISQ_MAX=23.03 ;;
        *)
            echo "[ERROR] Unrecognized SEG_POP_TYPE/SEG_SIGNIFICANCE combination: ${SEG_POP_TYPE}/${SEG_SIGNIFICANCE}" >&2
            echo "        SEG_POP_TYPE must be RIL_DH or F2; SEG_SIGNIFICANCE must be one of 0.05, 0.01, 0.001, 0.0001, 0.00001" >&2
            exit 1
            ;;
    esac
    echo "[INFO] Step 4c: Testing sites against expected $SEG_POP_TYPE segregation ratio"
    echo "[INFO]   Significance: $SEG_SIGNIFICANCE (chi-square critical value: $SEG_CHISQ_MAX)"

    SEG_REPORT="${pop}.segregation_test_report.txt"
    VCF_STEP4C="${VCF_STEP4%.vcf}.segtest.vcf"

    awk -v pop_type="$SEG_POP_TYPE" -v min_n="$SEG_MIN_N" -v chisq_max="$SEG_CHISQ_MAX" \
        -v report_file="$SEG_REPORT" -v out_vcf="$VCF_STEP4C" '
    BEGIN {
        FS="\t"; OFS="\t"
        print "CHROM","POS","N_AA","N_Het","N_aa","N_tested","ChiSq","Result" > report_file
        n_before = 0; n_after = 0
    }
    /^#/ { print $0 > out_vcf; next }
    {
        n_before++
        chrom=$1; pos=$2
        n_AA=0; n_Aa=0; n_aa=0
        for (i=10; i<=NF; i++) {
            split($i, a, ":")
            gt = a[1]
            gsub(/\|/, "/", gt)
            if (gt=="0/0") n_AA++
            else if (gt=="0/1" || gt=="1/0") n_Aa++
            else if (gt=="1/1") n_aa++
        }
        if (pop_type == "F2") {
            n_tested = n_AA + n_Aa + n_aa
            if (n_tested < min_n) {
                print chrom, pos, n_AA, n_Aa, n_aa, n_tested, "NA", "KEEP(low_N)" >> report_file
                print $0 > out_vcf
                n_after++
                next
            }
            e_AA = n_tested * 0.25; e_Aa = n_tested * 0.5; e_aa = n_tested * 0.25
            chisq = (n_AA-e_AA)^2/e_AA + (n_Aa-e_Aa)^2/e_Aa + (n_aa-e_aa)^2/e_aa
        } else {
            n_tested = n_AA + n_aa
            if (n_tested < min_n) {
                print chrom, pos, n_AA, n_Aa, n_aa, n_tested, "NA", "KEEP(low_N)" >> report_file
                print $0 > out_vcf
                n_after++
                next
            }
            e = n_tested / 2
            chisq = (n_AA-e)^2/e + (n_aa-e)^2/e
        }
        if (chisq > chisq_max) {
            print chrom, pos, n_AA, n_Aa, n_aa, n_tested, chisq, "DROP" >> report_file
        } else {
            print chrom, pos, n_AA, n_Aa, n_aa, n_tested, chisq, "KEEP" >> report_file
            print $0 > out_vcf
            n_after++
        }
    }
    END {
        removed = n_before - n_after
        printf "[INFO] Segregation ratio test: %d sites in, %d sites out (%d removed)\n", n_before, n_after, removed
    }' "$VCF_STEP4"

    echo "[INFO] Full per-site results written to: $SEG_REPORT"

    VCF_STEP4="$VCF_STEP4C"
fi

# Step 5: Compress and Index
echo "[INFO] Step 5: Compressing and Indexing Final VCF"
FINAL_GZ="${pop}.filtered.vcf.gz"
if [[ -n "$STRIP_PREFIX" ]]; then
    # Positional rename list, built from this same file's own sample order.
    RENAME_FILE="${pop}.final_sample_names.txt"
    bcftools query -l "$VCF_STEP4" | sed "s/^${STRIP_PREFIX}//" > "$RENAME_FILE"
    n_dup=$(sort "$RENAME_FILE" | uniq -d | wc -l)
    if [[ "$n_dup" -gt 0 ]]; then
        echo "[ERROR] Stripping '$STRIP_PREFIX' would create $n_dup duplicate sample name(s):" >&2
        sort "$RENAME_FILE" | uniq -d >&2
        exit 1
    fi
    echo "[INFO] Stripping '$STRIP_PREFIX' from final sample names"
    bcftools reheader -s "$RENAME_FILE" "$VCF_STEP4" | bgzip -c > "$FINAL_GZ"
else
    bgzip -c "$VCF_STEP4" > "$FINAL_GZ"
fi
bcftools index --csi "$FINAL_GZ"
echo "[INFO] Final sample names, e.g.:"
bcftools query -l "$FINAL_GZ" | awk 'NR<=3'

#######################################################################
# Verification
#######################################################################

if [[ ! -f "$FINAL_GZ" || ! -s "$FINAL_GZ" ]]; then
    echo "[ERROR] Pipeline finished, but final VCF ($FINAL_GZ) is missing or empty." >&2
    exit 1
fi

#######################################################################
# Step 6: Write run provenance record
#######################################################################
# This pipeline runs entirely in $PROJECT_ROOT (scratch), which is purged
# periodically, and intermediate files (VCF_STEP0-4c above) are not
# typically kept long-term once a project moves to permanent storage. This
# file is the durable record of exactly how the final VCF was produced --
# copy it out alongside the final VCF every time (see the reminder below).
echo "[INFO] Step 6: Writing run provenance record"
PROVENANCE_FILE="${pop}.run_provenance.txt"
FINAL_SITES=$(bcftools view -H "$FINAL_GZ" | wc -l)
FINAL_SAMPLES=$(bcftools query -l "$FINAL_GZ" | wc -l)

cat > "$PROVENANCE_FILE" << EOF
Anderson Lab GBS Pipeline -- Run Provenance Record
===================================================
Project (pop):               $pop
Scratch directory label (crop): ${crop:-NA}
Genome family (genome_crop): ${genome_crop:-$crop}
SLURM job:                   $SLURM_JOB_NAME ($SLURM_JOB_ID)
Date:                        $(date)

Reference genome
-----------------
ref_dir:            ${ref_dir:-NA}
ref_file_name:       ${ref_file_name:-NA}

Upstream pipeline settings (from ${pop}.cfg)
---------------------------------------------
npools:              ${npools:-NA}
read_len:            ${read_len:-NA}
align_q:             ${align_q:-NA}
baq:                 ${baq:-NA}
caller:              ${caller:-NA}

Step 5 filtering parameters
----------------------------
MQ:                  $MQ
DP:                  $DP
GQ:                  $GQ
MISS_LENIENT:        $MISS_LENIENT
IMISS:               $IMISS
MISS_STRICT:         $MISS_STRICT
MAF:                 $MAF
REQUIRE_HOM_ALT:     $REQUIRE_HOM_ALT
APPLY_HET_FILTER:    $APPLY_HET_FILTER
HET_MAX:             $HET_MAX
APPLY_SEG_TEST:      $APPLY_SEG_TEST
SEG_POP_TYPE:        $SEG_POP_TYPE
SEG_SIGNIFICANCE:    $SEG_SIGNIFICANCE
SEG_MIN_N:           $SEG_MIN_N
EXCLUDE_SAMPLE_REGEX: ${EXCLUDE_SAMPLE_REGEX:-none} ($n_excluded of $n_input_samples samples removed before filtering)
STRIP_PREFIX:        ${STRIP_PREFIX:-none}

Final output
------------
File:                $FINAL_GZ
Sites:                $FINAL_SITES
Samples:              $FINAL_SAMPLES

Tool versions
-------------
Step 5 bcftools:     $(bcftools --version 2>/dev/null | head -n 2 | paste -sd ' ' - || true)
Master VCF header:   $(grep -m1 '^##bcftools_callVersion' "$MASTER_VCF" || echo NA)
EOF

# Append the per-step tool versions recorded by Steps 1-4.
versions_file="${PROJECT_ROOT}/${crop}/${pop}/keyDir/${pop}.tool_versions.txt"
if [[ -s "$versions_file" ]]; then
    {
        echo ""
        echo "Steps 1-4 (from keyDir/${pop}.tool_versions.txt)"
        echo "-------------------------------------------------"
        cat "$versions_file"
    } >> "$PROVENANCE_FILE"
else
    echo "" >> "$PROVENANCE_FILE"
    echo "Steps 1-4 tool versions: not recorded (no ${pop}.tool_versions.txt in keyDir)" >> "$PROVENANCE_FILE"
fi

echo "[INFO] Provenance record written to: $PROVENANCE_FILE"
echo ""
echo "[INFO] Filtering Pipeline completed successfully at $(date)!"
echo "[INFO] Final output:       ${output_dir}/${FINAL_GZ}"
echo "[INFO] Provenance record:  ${output_dir}/${PROVENANCE_FILE}"
echo "[INFO] ------------------------------------------------------------------"
echo "[INFO] REMINDER: this ran in ${PROJECT_ROOT}, which is purged periodically."
echo "[INFO] Copy BOTH files to permanent storage together -- the provenance"
echo "[INFO] file is the only durable record of how this VCF was filtered once"
echo "[INFO] scratch is cleaned up, since intermediate files are not typically"
echo "[INFO] kept."
echo "[INFO] ------------------------------------------------------------------"
