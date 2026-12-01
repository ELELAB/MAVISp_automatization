import argparse
from cancermuts.datasources import ManualAnnotation
from cancermuts.datasources import UniProt
from cancermuts.datasources import cBioPortal, COSMIC, ClinVar
from cancermuts.datasources import RevelDatabase
from cancermuts.datasources import gnomAD
from cancermuts.datasources import PhosphoSite, MobiDB, dbPTM, GlyGen, NetPhos
from cancermuts.datasources import ggetELMPredictions
from cancermuts.exceptions import *
from cancermuts.table import Table
import pandas as pd
import yaml

parser=argparse.ArgumentParser(description='Pancancer: run Cancermuts"\
                               "software')
parser.add_argument("-p", "--prt", dest="prt", help="hugo name of your protein")
parser.add_argument("-i", "--uniprotID", dest="uniprotID", help="uniprot_id of your protein (the one ending with _HUMAN)")
parser.add_argument("-a", "--uniprotAC", dest="uniprotAC", default= None, help="uniprot_ac of your protein")
parser.add_argument("-r", "--refseq", dest="refseq", required=False, help="RefSeq isoform ID required for ClinVar mapping")
parser.add_argument("-e", "--external_mutations", dest="external_mutations", nargs='+', default= None, help="csv file containing the external mutations to study")
parser.add_argument("-f", "--isoform", dest="isoform", default=None, help="UniProt isoform accession (e.g. Q86Y26-4)")
parser.add_argument("-t", "--enst_id", default=None, help="Ensembl transcript ID (e.g. ENST00000284776)")

args=parser.parse_args()
# create the corresponding uniprot object
up = UniProt()

# get the sequence for the protein
if args.isoform:
    seq = up.get_sequence(args.prt, upid=args.uniprotID, upac=args.isoform.rsplit("-", 1)[0], isoform=args.isoform, enst_id=args.enst_id)
    # confirm non-canonical status
    print("Is the sequence canonical?", seq.is_canonical)
else:
    seq = up.get_sequence(args.prt, upid=args.uniprotID, upac=args.uniprotAC, enst_id=args.enst_id)

if args.refseq:
    seq.aliases["refseq"] = args.refseq

with open("aliases.yaml", "w") as handle:
    yaml.safe_dump(dict(seq.aliases), handle, sort_keys=False)

print(seq.sequence)

# save Ensembl transcript ID
transcript_id = seq.aliases.get('ensembl_transcript_id')
if transcript_id:
    with open(f"transcript_id_{args.prt}.txt", "w") as fh:
        fh.write(transcript_id + "\n")
else:
    print(f"WARNING: no Ensembl transcript ID found for: {args.prt}")

# add mutations from cBioPortal
try:
    cb = cBioPortal()
    cb.add_mutations(seq, metadata=['cancer_type', 'cancer_study', 'genomic_mutations'])
except TypeError:
    print("WARNING: Skipping cBioPortal due to missing Entrez ID.")
except UnexpectedIsoformError:
    print("cBioPortal mutations will not be added, as a non-canonical isoform has been provided")


# add mutations from COSMIC
cosmic = COSMIC(targeted_database_file='/data/databases/cosmic-v104/Cosmic_CompleteTargetedScreensMutant_v104_GRCh38.tsv',
				screen_mutant_database_file='/data/databases/cosmic-v104/Cosmic_GenomeScreensMutant_v104_GRCh38.tsv',
                classification_database_file='/data/databases/cosmic-v104/Cosmic_Classification_v104_GRCh38.tsv',
                lazy_load_db=True,
                )
try:
    cosmic.add_mutations(seq, genome_assembly_version='GRCh38', metadata=['genomic_coordinates', 'genomic_mutations',
                                                'cancer_site', 'cancer_histology'])
except ValueError as e:
    if "is not present in the database files" in str(e):
        print(f"WARNING: Skipping COSMIC for {args.prt}: gene not found in COSMIC.")
    elif "ensembl_transcript_id is required" in str(e):
        print(f"WARNING: Skipping COSMIC for {args.prt}: no Ensembl transcript ID available through UniProt.")
    else:
        raise

#add mutations from ClinVar:
if args.refseq:
    clinvar = ClinVar()
    clinvar_output = clinvar.add_mutations(seq, metadata=['clinvar_germline_classification', 'clinvar_germline_condition', 
        'clinvar_germline_review_status', 'genomic_mutations', 'clinvar_variant_id', 'genomic_coordinates', 
        'clinvar_oncogenicity_condition', 'clinvar_oncogenicity_classification', 'clinvar_oncogenicity_review_status', 
        'clinvar_clinical_impact_condition', 'clinvar_clinical_impact_review_status', 'clinvar_clinical_impact_classification'])
    entry_not_found = clinvar_output['entry_not_found']
    variants_to_check = clinvar_output['variants_to_check']
    inconsistency_annotations = clinvar_output['inconsistency_annotations']
    
    if not entry_not_found.empty:
        entry_not_found.to_csv('entry_not_found.csv', index=False)
    if not variants_to_check.empty:
        variants_to_check.to_csv('variants_to_check.csv', index=False)
    if not inconsistency_annotations.empty:
        inconsistency_annotations.to_csv('inconsistency_annotations.csv', index=False)

if args.external_mutations:
    for external_list in args.external_mutations:
        ma = ManualAnnotation(external_list)

        # add mutations to the seq object
        ma.add_mutations(seq)

        # add annotations to the sequence object
        ma.add_sequence_properties(seq)


# add annotations from REVEL:
revel = RevelDatabase(revel_file="/data/databases/REVEL/revel_with_transcript_ids")
try:
    revel.add_metadata(seq)
except KeyError as e:
    if "ensembl_transcript_id" in str(e):
        print(f"WARNING: Skipping REVEL for {args.prt}: no Ensembl transcript ID available through UniProt.")
    else:
        raise

# add annotations from gnomAD
gnomad = gnomAD(version='2.1', reference_genome_fasta="/data/databases/genome_annotation/hg19.fa")

try:
    gnomad.add_metadata(seq, md_type=['gnomad_exome_allele_frequency',
    	                            'gnomad_genome_allele_frequency'])
except RuntimeError as e:
    if "Gene not found" in str(e):
        print(f"WARNING: Skipping gnomAD for {args.prt}: gene not found in gnomAD v2.1.")
    else:
        raise

# add annotations from PhosphoSite
ps = PhosphoSite('/data/databases/phosphosite/')
try:
    ps.add_sequence_properties(seq)
except UnexpectedIsoformError:
    print("PhosphoSite annotations will not be added, as a non-canonical isoform has been provided")

# add annotations from dbPTM
dp = dbPTM('/data/databases/dbPTM/')
try:
    dp.add_sequence_properties(seq)
except UnexpectedIsoformError:
    print("dbPTM annotations will not be added, as a non-canonical isoform has been provided")

# add annotations from GlyGen
gg = GlyGen('/data/databases/GlyGen/', database_file='human_proteoform_glycosylation_sites_uniprotkb_filtered.csv')
try:
    gg.add_sequence_properties(seq)
except UnexpectedIsoformError:
    print("GlyGen annotations will not be added, as a non-canonical isoform has been provided")

# add annotations from NetPhos
np = NetPhos('/data/databases/netphos_human_proteome/netphos_human_isoforms/raw/')
np.add_sequence_properties(seq)


# add annotations from MobiDB
#mdb = MobiDB()
# try:
#     mdb.add_sequence_properties(seq)
# except UnexpectedIsoformError:
#     print("MobiDB annotations will not be added, as a non-canonical isoform has been provided")

# add annotations from ELM
elm = ggetELMPredictions()
elm.add_sequence_properties(seq,
			    exclude_elm_classes="MOD_.")


# save table
tbl = Table()
df = tbl.to_dataframe(seq)
df.to_csv("metatable_pancancer_"+args.prt+".csv")
tbl.plot_metatable(df, fname="plot_metatable_pancancer_"+args.prt+".pdf", section_size=50)
