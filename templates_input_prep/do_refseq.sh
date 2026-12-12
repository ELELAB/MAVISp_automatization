#!/usr/bin/env bash
set -e

export UNIPROT_SNAPSHOT_DIR="${UNIPROT_SNAPSHOT_DIR:-/data/databases/uniprot-human/}"
accession="${1:?Supply a UniProt accession}"
module load python

python filter_protein_evidence.py --snapshot-dir "$UNIPROT_SNAPSHOT_DIR" --accession "$accession"
python find_match.py -u "$accession" -o "${accession}_refseq.csv"
