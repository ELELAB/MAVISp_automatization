#!/usr/bin/env bash
set -e

export UNIPROT_SNAPSHOT_DIR="${UNIPROT_SNAPSHOT_DIR:-/data/databases/uniprot-human/}"

python filter_protein_evidence.py \
  --snapshot-dir "$UNIPROT_SNAPSHOT_DIR" \
  --proteins unique_proteins.csv \
  --accepted proteins_pe1.csv \
  --excluded proteins_pe_excluded.csv

match_status=0
python run_find_match_batch.py \
  --proteins proteins_pe1.csv \
  --command-template "python find_match.py -u {accession} -o {output}" \
  --output refseq_matches.csv || match_status=$?

python prepare_mavisp_input.py \
  --proteins proteins_pe1.csv \
  --refseq MANE.GRCh38.v1.5.summary.txt \
  --matches refseq_matches.csv \
  --output mavisp_input.csv \
  --report mavisp_input_review.csv \
  --pdb-dir .

exit "$match_status"
