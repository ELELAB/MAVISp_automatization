# 1. Activate the Cancermuts environment
. /usr/local/envs/cancermuts/bin/activate

# 2. Run pancancer.py
python pancancer.py \
    -p MAP1LC3B \
    -i MLP3B_HUMAN \
    -a Q9GZQ8

# Optional arguments:
# -r / --refseq: RefSeq protein ID for ClinVar retrieval.
#                If omitted, ClinVar retrieval is skipped.
# -t / --enst_id: Ensembl transcript ID for COSMIC and local REVEL filtering.
#                The selected ID is also used by the pipeline's
#                AlphaMissense fallback.
#                If omitted, Cancermuts selects it from UniProt and
#                warns when multiple distinct IDs are found.
# -f / --isoform: UniProt isoform accession to retrieve a specific isoform.
# -e / --external_mutations: One or more external mutation CSV files,
#                           separated by spaces.

# Example with RefSeq and Ensembl identifiers:
python pancancer.py \
    -p MAP1LC3B \
    -i MLP3B_HUMAN \
    -a Q9GZQ8 \
    --refseq NP_073729 \
    --enst_id ENST00000650688

# Optional: convert an external mutation list into CSV.
# Run separately for each list and rename input.csv after each conversion.
python input_csv.py MAP1LC3B_mutation_list.txt
mv input.csv MAP1LC3B_external.csv

# Include external mutations using -e:
python pancancer.py \
    -p MAP1LC3B \
    -i MLP3B_HUMAN \
    -a Q9GZQ8 \
    --refseq NP_073729 \
    -e MAP1LC3B_external.csv

# Outputs:
# metatable_pancancer_<protein>.csv
# plot_metatable_pancancer_<protein>.pdf
# aliases.yaml: aliases used, including ENST and RefSeq when available.
# transcript_id_<protein>.txt: selected ENST, when available,
#                             used by the AlphaMissense fallback.

# If no Entrez ID can be assigned, cBioPortal retrieval is skipped.