#follow procedure as available in MAVISp gitbook website
#to check from the input review and act accordingly
grep 'af'  mavisp_input_review.csv
grep ',no_100_percent_match' mavisp_input_review.csv
grep 'no_sequence_comparison' mavisp_input_review.csv
grep 'ambiguous_100_percent_matches' mavisp_input_review.csv

UniProt protein-level evidence check

Build the index once per UniProtKB release. The release directory must contain
human-uniprotkb.xml.gz and human-uniprotkb.xml.gz.headers from the human
UniProtKB export.

    export UNIPROT_SNAPSHOT_DIR=/data/databases/uniprot-human/
    python3 uniprot_snapshot.py "$UNIPROT_SNAPSHOT_DIR"
    bash do.sh

The batch reads unique_proteins.csv and sends only proteins_pe1.csv to RefSeq
matching and MAVISp input generation. The original CSV is kept. Review
proteins_pe_excluded.csv for missing, secondary, and below-PE-1 accessions. An
explicit isoform uses its base entry's PE status. The report records the local
UniProtKB release. The evidence check also runs before bash do_refseq.sh ACCESSION.

An existing uniprot.sqlite built from the same release can be reused. This
check uses local data. RefSeq matching still uses its existing UniProt and NCBI
requests for the accepted accessions.

Both shell scripts default to /data/databases/uniprot-human/. Set
UNIPROT_SNAPSHOT_DIR only when using a different snapshot directory.

Review the workflow input fields in mavisp_input.csv before running Snakemake.
The preparation script fills enst_id when the selected RefSeq protein has a
unique Ensembl transcript in the MANE summary. It leaves enst_id blank when
there is no unique match. The review CSV also shows the selected transcript.
For non-MANE entries, verify the transcript manually if you want to supply one.

Generated rows set linker_design to false. For an intentionally designed
linker, set linker_design to true, use structure_source Mod, and supply the
edited PDB and the appropriate model and trimmed ranges.
