################################################################################################
############################ Yeast_functional_annotation #######################################
################################################################################################


#!/bin/bash
#SBATCH --job-name=yeast_func
#SBATCH --output=logs/yeast_func_%j.log
#SBATCH --error=logs/yeast_func_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=24:00:00
#SBATCH --account=[Enter account code]
#SBATCH --export=NONE

set -euo pipefail
mkdir -p logs work func_out summary

log(){ echo "[$(date '+%F %T')] $*"; }


log "Loading modules..."
set +e
module purge
module load funannotate/1.8.17
module load emboss/6.6.0
set -e


log "Tool paths inside job:"
which funannotate || true
which bedtools || true
which transeq || true
which interproscan.sh || true
which emapper.py || true
which eggnog-mapper.py || true

command -v bedtools >/dev/null 2>&1 || { echo "ERROR: bedtools not found in PATH"; exit 1; }
command -v transeq  >/dev/null 2>&1 || { echo "ERROR: transeq not found in PATH (did emboss/6.6.0 load?)"; exit 1; }
command -v interproscan.sh >/dev/null 2>&1 || { echo "ERROR: interproscan.sh not found in PATH"; exit 1; }
if ! command -v emapper.py >/dev/null 2>&1 && ! command -v eggnog-mapper.py >/dev/null 2>&1; then
  echo "ERROR: emapper.py or eggnog-mapper.py not found in PATH" >&2
  exit 1
fi


SAMPLE="PFDHYK_1_FRR5246"
GENOME="${SAMPLE}_1_polished-reference.fasta"
GFF_IN="${SAMPLE}_1_polished-reference.gff"

CLEAN_FA="work/${SAMPLE}.clean.fa"
GFF_FIXED="work/${SAMPLE}.fixed.gff3"
CDS_BED="work/${SAMPLE}.cds.bed"
CDS_FA="work/${SAMPLE}.cds.fa"
PROT_FA="work/${SAMPLE}.proteins.fa"

EGG_PREFIX="func_out/${SAMPLE}_eggnog"
IPR_TSV="func_out/${SAMPLE}_interpro.tsv"

[ -s "$GENOME" ] || { echo "ERROR: Missing genome FASTA: $GENOME" >&2; exit 1; }
[ -s "$GFF_IN" ] || { echo "ERROR: Missing GFF: $GFF_IN" >&2; exit 1; }

log "Inputs:"
log "  GENOME=$GENOME"
log "  GFF=$GFF_IN"


log "1) funannotate clean..."
funannotate clean -i "$GENOME" -o "$CLEAN_FA"



log "2) Fixing GFF3 gene IDs (if missing)..."
awk -F'\t' -v OFS='\t' '
BEGIN { geneN=0; current_gene="" }
/^#/ { next }
NF<9 { next }
{
  type=$3; attr=$9
  if (type=="transcript") {
    if (match(attr, /Parent=([^;]+)/, m)) current_gene=m[1]
  }
  if (type=="gene") {
    if (attr=="" || attr=="." ) {
      if (current_gene!="") { $9="ID=" current_gene }
      else { geneN++; $9="ID=gene_" geneN }
    }
  }
  print
}' "$GFF_IN" > "$GFF_FIXED"


log "3) Creating CDS BED..."
awk -F'\t' -v OFS='\t' '
$0 ~ /^#/ {next}
$3=="CDS"{
  chr=$1
  start=$4-1
  end=$5
  strand=$7
  attr=$9

  id=""
  if (match(attr, /Parent=([^;]+)/, m)) id=m[1]
  else if (match(attr, /ID=([^;]+)/, m)) id=m[1]
  else id="CDS_" NR

  print chr, start, end, id, 0, strand
}' "$GFF_FIXED" > "$CDS_BED"

[ -s "$CDS_BED" ] || { echo "ERROR: CDS_BED is empty - no CDS features found"; exit 1; }


log "4) Extracting CDS fasta..."
bedtools getfasta -fi "$CLEAN_FA" -bed "$CDS_BED" -s -name > "$CDS_FA"
[ -s "$CDS_FA" ] || { echo "ERROR: CDS fasta not created: $CDS_FA"; exit 1; }

log "5) Translating CDS -> proteins (transeq)..."
transeq -sequence "$CDS_FA" -outseq "$PROT_FA" -clean Y -frame 1 -table 0
[ -s "$PROT_FA" ] || { echo "ERROR: Protein FASTA not created: $PROT_FA" >&2; exit 1; }

log "Protein count: $(grep -c '^>' "$PROT_FA")"




log "6) EggNOG-mapper..."
if command -v emapper.py >/dev/null 2>&1; then
  emapper.py -i "$PROT_FA" --itype proteins -m diamond --cpu 16 -o "$EGG_PREFIX"
else
  eggnog-mapper.py -i "$PROT_FA" --itype proteins -m diamond --cpu 16 -o "$EGG_PREFIX"
fi




log "7) InterProScan..."
interproscan.sh -i "$PROT_FA" -cpu 16 -f tsv -dp -goterms -o "$IPR_TSV"




log "8) Collect outputs..."
EGG_ANN="${EGG_PREFIX}.emapper.annotations"
if [ -s "$EGG_ANN" ]; then
  cp "$EGG_ANN" "summary/${SAMPLE}_eggnog.annotations.tsv"
fi
cp "$IPR_TSV" "summary/${SAMPLE}_interpro.tsv"

log "Done. See summary/"


################################################################################################
## By: Ulduz Vaf