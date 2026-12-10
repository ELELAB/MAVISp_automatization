python run_find_match_batch.py \
  --proteins unique_proteins.csv \
  --command-template "python find_match.py -u {accession} -o {output}" \
  --output refseq_matches.csv


python prepare_mavisp_input.py \
  --proteins unique_proteins.csv \
  --refseq MANE.GRCh38.v1.5.summary.txt \
  --matches refseq_matches.csv \
  --output mavisp_input.csv \
  --report mavisp_input_review.csv \
  --pdb-dir .
