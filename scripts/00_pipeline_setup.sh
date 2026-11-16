#!/bin/bash

######################################################
# Anderson Lab GBS Pipeline Setup                    #
# Emily Conley (econley@umn.edu)                     #
# Updated 11/2026 (v1.0.0)                          #
#                                                     #
# This script creates a config file that is required #
# to run the Anderson Lab SNP calling pipeline.      #
#                                                     #
# CHANGE LOG (08/20/2026):                            #
#  - Added Rye as a supported crop.                   #
#  - Refreshed genome assembly lists for Wheat        #
#    (added CSv2.1) and Kernza (added v3.1).          #
#  - The reference FASTA filename is now auto-        #
#    detected and written to the config file as       #
#    'ref_file_name'. This is REQUIRED by the Step 4  #
#    (Variant Calling) script -- older config files    #
#    generated before this update do not have it and  #
#    will need to be re-created or have this line      #
#    added manually.                                   #
#  - The script now checks whether the selected        #
#    genome has a BWA index (.bwt) and a samtools      #
#    index (.fai), and warns you immediately if it     #
#    does not, instead of letting Step 3 or Step 4     #
#    fail hours into a run.                            #
######################################################

##############################################################################
# SITE CONFIGURATION
# The only site-specific paths in this script. If you run the pipeline
# somewhere other than MSI, edit these here (PROJECT_ROOT must match in
# every script, 00-05).
##############################################################################
PROJECT_ROOT="/scratch.global/wheatlab"                    # projects live at $PROJECT_ROOT/<crop>/<pop>/
GENOME_ROOT="/projects/standard/janderso/shared/genomes"   # references at $GENOME_ROOT/<crop>/<assembly>/
##############################################################################

printf '\n%s\n' "Anderson Lab Variant Calling Pipeline Setup"
printf '\n%s\n' "Complete the following prompts to construct a config file for your project"
printf '%s\n\n' "--------------------------------------------------------------------------"

echo -n "Enter email for notifications to be sent to by the scheduler: "
read email

echo -n "Enter the name of your population or project: "
read pop

###############################################################################

#######################################
# READ PROCESSING & ALIGNMENT OPTIONS #
#######################################

printf '\n%s\n' "Select and set variables for read processing and alignment"
printf '%s\n\n' "--------------------------------------------"

shopt -s nullglob
shopt -s extglob

all_genomes="$GENOME_ROOT"

wheat_genomes=("$all_genomes"/wheat/*/)
wheat_genomes=("${wheat_genomes[@]%/}")
wheat_genomes=("${wheat_genomes[@]##*/}")

kernza_genomes=("$all_genomes"/kernza/*/)
kernza_genomes=("${kernza_genomes[@]%/}")
kernza_genomes=("${kernza_genomes[@]##*/}")

pennycress_genomes=("$all_genomes"/pennycress/*/)
pennycress_genomes=("${pennycress_genomes[@]%/}")
pennycress_genomes=("${pennycress_genomes[@]##*/}")

rye_genomes=("$all_genomes"/rye/*/)
rye_genomes=("${rye_genomes[@]%/}")
rye_genomes=("${rye_genomes[@]##*/}")

camelina_genomes=("$all_genomes"/camelina/*/)
camelina_genomes=("${camelina_genomes[@]%/}")
camelina_genomes=("${camelina_genomes[@]##*/}")

shopt -u nullglob
shopt -u extglob

options=("Wheat" "Kernza" "Pennycress" "Rye" "Camelina")
prompt="Select your crop: "
subprompt="Select a genome assembly for alignment: "

PS3="$prompt"
select opt in "${options[@]}" "Quit"
do
    case "$opt" in
        "Wheat")
            if [[ ${#wheat_genomes[@]} = 0 ]]; then
                echo "There are currently no wheat genome assemblies in the Anderson Lab shared folder."
                exit
            else
                genome_crop=wheat
                printf '\n%s\n' "You have selected wheat as your crop."
                PS3="$subprompt"
                select assembly in "${wheat_genomes[@]}"; do
                    case "$assembly" in
                        "") echo "Invalid option $REPLY" ;;
                        *) printf '\n%s\n\n' "You have selected $assembly as your reference sequence."; break ;;
                    esac
                done
            fi ;;
        "Kernza")
            if [[ ${#kernza_genomes[@]} = 0 ]]; then
                echo "There are currently no kernza genome assemblies in the Anderson Lab shared folder."
                exit
            else
                genome_crop=kernza
                printf '\n%s\n' "You have selected kernza as your crop."
                PS3="$subprompt"
                select assembly in "${kernza_genomes[@]}"; do
                    case "$assembly" in
                        "") echo "Invalid option $REPLY" ;;
                        *) printf '\n%s\n\n' "You have selected $assembly as your reference sequence."; break ;;
                    esac
                done
            fi ;;
        "Pennycress")
            if [[ ${#pennycress_genomes[@]} = 0 ]]; then
                echo "There are currently no pennycress genome assemblies in the Anderson Lab shared folder."
                echo "You will need to download and index (bwa index + samtools faidx) a reference genome"
                echo "under $all_genomes/pennycress/<assembly_name>/ before this pipeline can be used for pennycress."
                exit
            else
                genome_crop=pennycress
                printf '\n%s\n' "You have selected pennycress as your crop."
                PS3="$subprompt"
                select assembly in "${pennycress_genomes[@]}"; do
                    case "$assembly" in
                        "") echo "Invalid option $REPLY" ;;
                        *) printf '\n%s\n\n' "You have selected $assembly as your reference sequence."; break ;;
                    esac
                done
            fi ;;
        "Rye")
            if [[ ${#rye_genomes[@]} = 0 ]]; then
                echo "There are currently no rye genome assemblies in the Anderson Lab shared folder."
                exit
            else
                genome_crop=rye
                printf '\n%s\n' "You have selected rye as your crop."
                PS3="$subprompt"
                select assembly in "${rye_genomes[@]}"; do
                    case "$assembly" in
                        "") echo "Invalid option $REPLY" ;;
                        *) printf '\n%s\n\n' "You have selected $assembly as your reference sequence."; break ;;
                    esac
                done
            fi ;;
        "Camelina")
            if [[ ${#camelina_genomes[@]} = 0 ]]; then
                echo "There are currently no camelina genome assemblies in the Anderson Lab shared folder."
                echo "You will need to download and index (bwa index + samtools faidx) a reference genome"
                echo "under $all_genomes/camelina/<assembly_name>/ before this pipeline can be used for camelina."
                exit
            else
                genome_crop=camelina
                printf '\n%s\n' "You have selected camelina as your crop."
                PS3="$subprompt"
                select assembly in "${camelina_genomes[@]}"; do
                    case "$assembly" in
                        "") echo "Invalid option $REPLY" ;;
                        *) printf '\n%s\n\n' "You have selected $assembly as your reference sequence."; break ;;
                    esac
                done
            fi ;;
        "Quit")
            echo "Exiting setup script"
            exit ;;
        *)
            echo "Invalid option $REPLY" ;;
    esac
break
done

ref_dir="$all_genomes/$genome_crop/$assembly"

# ---------------------------------------------------------------------------
# The scratch directory label doesn't have to match the genome folder name
# above. The lab already has an established convention of using different
# short names for some crops' scratch directories than their genome folder
# names -- e.g. kernza (Thinopyrum intermedium) projects use "IWG"
# (Intermediate WheatGrass) and rye projects use "PCRye" (Perennial Cereal
# Rye), even though their reference genomes live under
# genomes/kernza/ and genomes/rye/ respectively. Confirm or override the
# scratch label below; the default reflects that existing convention.
# ---------------------------------------------------------------------------
case "$genome_crop" in
    kernza) default_scratch_crop="IWG" ;;
    rye)    default_scratch_crop="PCRye" ;;
    *)      default_scratch_crop="$genome_crop" ;;
esac

printf '\n%s\n' "Genome folder: $all_genomes/$genome_crop/$assembly"
printf '%s\n' "This is a short label only -- just the single folder name that goes"
printf '%s\n' "directly under ${PROJECT_ROOT}/, NOT a full path and NOT specific"
printf '%s\n' "to this project. Your project's own folder is created automatically one"
printf '%s\n\n' "level inside it, e.g. ${PROJECT_ROOT}/$default_scratch_crop/<pop>/keyDir"
while true; do
    echo -n "Enter the scratch directory label to use for this project (press Enter for \"$default_scratch_crop\"): "
    read crop
    if [[ -z "$crop" ]]; then
        crop="$default_scratch_crop"
        break
    fi
    if [[ "$crop" == *"/"* ]]; then
        printf '%s\n' "ERROR: This should be a single folder name, not a path (it can't contain \"/\"). Try again."
        continue
    fi
    break
done
printf '\n%s\n\n' "Scratch directory label: $crop  (projects will live under ${PROJECT_ROOT}/$crop/)"

# ---------------------------------------------------------------------------
# Auto-detect the reference FASTA inside the chosen assembly folder and
# confirm it is indexed. This mirrors the check the pipeline scripts perform
# at runtime, but does it now, at setup time, so problems are caught before
# a SLURM job burns hours of compute finding out the hard way.
# ---------------------------------------------------------------------------
shopt -s nullglob extglob
declare -a ref_fastas=( "$ref_dir"/*.@(fa|fna|fasta) )
shopt -u nullglob extglob

if (( ${#ref_fastas[@]} == 0 )); then
    echo "ERROR: No FASTA (.fa/.fna/.fasta) file found directly in $ref_dir" >&2
    echo "Ask your genome curator to confirm the reference file is present and uncompressed." >&2
    exit 1
elif (( ${#ref_fastas[@]} > 1 )); then
    echo "ERROR: Multiple FASTA files found in $ref_dir -- the pipeline requires exactly one." >&2
    printf '  %s\n' "${ref_fastas[@]}" >&2
    echo "Ask your genome curator to remove or relocate the extra file(s) before continuing." >&2
    exit 1
fi

ref_file_name="$(basename "${ref_fastas[0]}")"
echo "Found reference FASTA: $ref_file_name"

if [[ ! -r "${ref_fastas[0]}.bwt" ]]; then
    echo "WARNING: No BWA index found (${ref_file_name}.bwt is missing)."
    echo "  Step 3 (Alignment) will fail until someone runs:"
    echo "  bwa index ${ref_fastas[0]}"
fi

if [[ ! -r "${ref_fastas[0]}.fai" ]]; then
    echo "WARNING: No samtools index found (${ref_file_name}.fai is missing)."
    echo "  Step 4 (Variant Calling) will fail until someone runs:"
    echo "  samtools faidx ${ref_fastas[0]}"
fi

touch "$pop".cfg
echo pop="$pop" >> "$pop".cfg
echo ref_dir="$ref_dir" >> "$pop".cfg
echo ref_file_name="$ref_file_name" >> "$pop".cfg
echo crop="$crop" >> "$pop".cfg
echo genome_crop="$genome_crop" >> "$pop".cfg

echo -n "Enter the number of GBS library pools in your project: "
read npools; echo npools="$npools" >> "$pop".cfg

echo -n "Enter minimum read length allowed after trimming (Recommendation: >=60): "
read read_len; echo read_len="$read_len" >> "$pop".cfg

echo -n "Enter minimum alignment quality (Recommendation: 30): "
read align_q; echo align_q="$align_q" >> "$pop".cfg

###########################
# VARIANT CALLING OPTIONS #
###########################

printf '\n%s\n' "Select and set variables for variant calling"
printf '%s\n\n' "--------------------------------------------"

printf '\n%s\n' "Base alignment quality (BAQ) algorithm is enabled by default in BCFtools"
printf '%s\n\n' "BAQ is NOT recommended for low coverage data"

PS3="Disable BAQ (Recommended for low coverage data)? "
select opt in "Yes (Disable)" "No (Enable)" "Quit"
do
    case "$opt" in
        "Yes (Disable)")
            printf '\n%s\n\n' "BAQ is disabled"
            echo baq=false >> "$pop".cfg
            break ;;
        "No (Enable)")
            printf '\n%s\n\n' "BAQ is enabled"
            echo baq=true >> "$pop".cfg
            break ;;
        "Quit")
            echo "Exiting setup script"
            exit ;;
    *)
        echo "Invalid option $REPLY" ;;
    esac
done

PS3="Select a caller algorithm: "
select opt in "Consensus (Recommended for low coverage SNPs)" "Multiallelic" "Quit"
do
    case "$opt" in
        "Consensus (Recommended for low coverage SNPs)")
            printf '\n%s\n\n' "Consensus caller selected"
            echo caller=c >> "$pop".cfg
            break ;;
        "Multiallelic")
            printf '\n%s\n\n' "Multiallelic caller selected"
            echo caller=m >> "$pop".cfg
            break ;;
        "Quit")
            echo "Exiting startup script"
            exit ;;
        *)
            echo "Invalid option $REPLY" ;;
    esac
done

printf '\n%s\n' "Most reference genomes include a bucket of short, unplaced or unassigned"
printf '%s\n' "scaffolds/contigs that couldn't be confidently anchored to a chromosome"
printf '%s\n' "during assembly (for example, wheat's \"chrUn\" or rye's \"UN\")."
printf '\n%s\n' "  Exclude them (recommended default): faster variant calling, and avoids"
printf '%s\n' "  the lower-confidence, often repetitive or duplicated regions typical of"
printf '%s\n' "  unplaced sequence. This is standard practice for GBS-based SNP calling,"
printf '%s\n' "  where markers are most useful when they can be anchored to a known"
printf '%s\n' "  chromosome position (e.g. for genetic mapping)."
printf '\n%s\n' "  Include them: may recover additional SNPs, which could be worth it for"
printf '%s\n' "  diversity panels or GWAS where marker count matters more than a precise"
printf '%s\n' "  chromosome position -- at the cost of extra runtime and potentially"
printf '%s\n' "  noisier calls from those lower-confidence regions."
printf '\n%s\n\n' "(Applies to wheat, kernza, rye, pennycress, and camelina projects, which all"
printf '%s\n\n' " have confirmed chromosome-naming patterns built into 04_variant_calling.sh.)"

PS3="Include unplaced/unknown reference sequences in variant calling? "
select opt in "No (exclude - recommended)" "Yes (include)" "Quit"
do
    case "$opt" in
        "No (exclude - recommended)")
            printf '\n%s\n\n' "Unplaced/unknown sequences will be excluded from variant calling."
            echo include_unplaced=false >> "$pop".cfg
            break ;;
        "Yes (include)")
            printf '\n%s\n\n' "Unplaced/unknown sequences will be included in variant calling (where a pattern for them is known)."
            echo include_unplaced=true >> "$pop".cfg
            break ;;
        "Quit")
            echo "Exiting startup script"
            exit ;;
        *)
            echo "Invalid option $REPLY" ;;
    esac
done

printf '\n%s\n' "NOTE: align_q, baq, and caller are now read directly from this config file"
printf '%s\n' "by 03_align_and_verify.sh and 04_variant_calling.sh (align_q controls the"
printf '%s\n' "samtools view -q filter; baq controls whether bcftools mpileup applies Base"
printf '%s\n\n' "Alignment Quality; caller selects bcftools call's -c or -m algorithm)."

#############################
# VARIANT FILTERING OPTIONS #
#############################

printf '\n%s\n' "Variant filtering (Step 5) is NOT configured here."
printf '%s\n' "Filtering thresholds depend on your crop's mating system and your intended"
printf '%s\n' "use of the data (mapping, GWAS, genomic prediction, diversity), so they are"
printf '%s\n' "set directly at the top of the Step 5 filtering script for each project."
printf '%s\n\n' "See the 'USER-EDITABLE FILTERING PARAMETERS' block in that script, and the"
printf '%s\n\n' "filtering guidance table in the pipeline protocol document."

echo ""

printf '\n%s\n' "Config file setup complete."

PS3="Would you like a copy of the config file sent to your email? "
select opt in "Yes" "No" "Quit"
do
    case "$opt" in
        "Yes")
            mail -s "Variant Calling Config File for $pop" -a "$pop".cfg "$email" <<< "Attached is your configuration file."
            printf '\n%s\n' "Config file sent to "$email""
            break ;;
        "No")
            echo "No email sent. Config file is located in ${PROJECT_ROOT}/$crop/$pop/keyDir"
            break ;;
        "Quit")
            echo "Exiting startup script"
            exit ;;
        *)
            echo "Invalid option $REPLY" ;;
    esac
done

mkdir -p "${PROJECT_ROOT}"/"$crop"/"$pop"/keyDir
mv "$pop".cfg "${PROJECT_ROOT}"/"$crop"/"$pop"/keyDir

printf '%s\n' "Config file is located in ${PROJECT_ROOT}/"$crop"/"$pop"/keyDir"
printf '\n%s\n' "Next Step: Copy all sequence and barcode files to ${PROJECT_ROOT}/"$crop"/"$pop"/keyDir"
printf '%s\n' "Required sequence and barcode file name format:"
printf '\n%s\n' "[Population Name]_pool[Pool Number].fastq.gz (e.g. "$pop"_pool1.fastq.gz)"
printf '%s\n\n' "[Population Name]_pool[Pool Number].txt (e.g. "$pop"_pool1.txt)"

