Set the DSSP executable, pLDDT cutoff, and model entries in
config_alphafolddb.yaml, then run:

    bash do.sh

A key under uniprot_ids names the input PDB and the per-residue CSV.
For a single model, use the accession as the key. For separate models of
the same protein, use <AC>_<range> as the key, set uniprot_id to the
shared accession, and set residue_range to the range for that model.
dir_name identifies the directory that holds the PDB and receives the
per-residue CSV.
