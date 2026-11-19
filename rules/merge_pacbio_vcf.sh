#!/bin/bash
#SBATCH -c20
#SBATCH --mem=16g
#SBATCH --gres=lscratch:100
#SBATCH --time=4:0:0

set -euo pipefail

analysis_batch_name=$1

module load samtools parallel

LWORK_DIR=/lscratch/$SLURM_JOB_ID
input_dir="deepvariant/vcf"
filtered_dir="$LWORK_DIR/filteredvcf"

mkdir -p prioritization "$filtered_dir"

ref_genome="/data/OGL/resources/genomes/NCBI/GRCh38Decoy/genome.fa"
regions=$(printf "chr%s," {1..22} X Y)
regions=${regions%,}

###############################################################################
# Filter and normalize each VCF
# Run up to 8 VCFs simultaneously
###############################################################################

process_vcf() {
    input_vcf=$1

    filename=$(basename "$input_vcf")
    output_vcf="$filtered_dir/$filename"

    echo "Processing: $input_vcf"

    bcftools filter \
        --include 'FILTER="PASS" & FORMAT/AD[0:1]>1' \
        --regions "$regions" --output-type u \
        "$input_vcf" \
    | bcftools norm \
        --multiallelics -any \
        --output-type u \
        - \
    | bcftools norm \
        --check-ref s \
        --fasta-ref "$ref_genome" \
        --output-type u \
        - \
    | bcftools norm \
        -d exact \
        --output-type z \
        --output "$output_vcf"

    tabix -f -p vcf "$output_vcf"
}

export -f process_vcf
export filtered_dir
export ref_genome
export regions

find "$input_dir" \
    -maxdepth 1 \
    -type f \
    -name '*.GRCh38.deepvariant.phased.vcf.gz' \
    -print0 \
| parallel \
    -0 \
    -j 8 \
    --halt soon,fail=1 \
    process_vcf {}

###############################################################################
# Merge all filtered/normalized VCFs
###############################################################################

echo "Merging VCFs..."

bcftools merge \
    --merge none \
    --missing-to-ref \
    --output-type u \
    --threads 8 \
    "$filtered_dir"/*.GRCh38.deepvariant.phased.vcf.gz \
| bcftools annotate \
    --threads 8 \
    --set-id 'hifi_%CHROM\:%POS%REF\>%ALT' \
    --no-version \
    - \
    -Ou \
| bcftools +fill-tags \
    - \
    -Ov \
    -- \
    -t AC,AC_Hom,AC_Het,AN,AF \
| sed 's#0/0:\.:\.:\.#0/0:10:10:10,0#g' \
| bgzip -f \
> "prioritization/$analysis_batch_name.hifi.vcf.gz"

tabix \
    -@ 8 \
    -f \
    -p vcf \
    "prioritization/$analysis_batch_name.hifi.vcf.gz"

echo "Done."


# analysis_batch_name=$1

# set -e
# module load samtools parallel
# LWORK_DIR=/lscratch/$SLURM_JOB_ID
# mkdir -p prioritization $LWORK_DIR/filteredvcf
# regions=$(printf "chr%s " {1..22} X Y)
# ref_genome="/data/OGL/resources/genomes/NCBI/GRCh38Decoy/genome.fa"
# bcftools filter --include 'FILTER="PASS" & FORMAT/AD[0:1]>1' --output-type u deepvariant/vcf/*.GRCh38.deepvariant.phased.vcf.gz \
	# | bcftools norm --multiallelics -any --output-type u - \
	# | bcftools norm --check-ref s --fasta-ref $ref_genome --output-type u - \
	# | bcftools norm -d exact --output-type z --output $LWORK_DIR/filteredvcf/
# tabix -f -p vcf {output.filteredvcf}

# bcftools merge --merge none --missing-to-ref --output-type u --threads 8 $LWORK_DIR/filteredvcf/*.GRCh38.deepvariant.phased.vcf.gz \
	# | bcftools annotate --threads 8 --set-id 'hifi_%CHROM\:%POS%REF\>%ALT' --no-version - -Ou \
	# | bcftools +fill-tags - -Ov -- -t AC,AC_Hom,AC_Het,AN,AF \
	# | sed 's#0/0:\.:\.:\.#0/0:10:10:10,0#g' - \
	# | bgzip -f > prioritization/$analysis_batch_name.hifi.vcf.gz
# tabix -@8 -f -p vcf prioritization/$analysis_batch_name.hifi.vcf.gz
