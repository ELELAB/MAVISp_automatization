# Mavisp automatization pipeline

Cancer Structural Biology, Danish Cancer Society Research Center, 2100, Copenhagen, Denmark

Cancer Systems Biology, Health and Technology Department, Section for Bioinformatics, 2800, Lyngby, Denmark

## Introduction

MAVISp_automatization is a Snakemake pipeline that has been designed to automate the various steps involved in the mavisp framework. With this pipeline, users are able to perform the following tasks automatically: 
- generation of metadata relative to each protein and the curator,
- mutations aggregation, 
- retrieval and trimming of PDB models from AplphaFold ,
- retrieval information of all available PDBs in the Protein Data Bank, 
- filtering of mutation lists for further calculations,
- retrieval and aggregation of interaction information through two different databases,  
- protein phosphorylation prediction,
- RaSP calculation,
- ThermoMPNN calculation,
- classification of mutations occurring in protein sequence through different approaches,
- identification of denovo phosphorylation sites upon mutation
- early folding regions prediction
- relevant data collection to be used by mavisp.py

it also contains an alternative target rule (`idps`) that generate targets for
intrisically disordered proteins, therefore skipping expensive calculations on
the structure that wouldn't be appropriate for such cases. The pipeline also supports both canonical proteins and UniProt isoforms within the same workflow. Isoform status is automatically determined from the UniProt accession and, when required, isoform-specific identifiers are propagated to the downstream modules.

## Requirements

### Required software

The pipeline uses the following Python packages:

- pandas
- os
- re
- shutil
- glob
- datetime

The pipeline requires the following programs:
- cancermuts
- pdbminer
- rasp
- ThermoMPNN
- netphos
- demask
- RosettaDDGprediction
- efoldmine
- procheck
- NACCESS (required for `all` and `essentials`)

The pipeline requires the following databases:
- mentha
- AlphaFold2
- hpc-atlas
- Alphamissense
- AF_Huri

For `all` (the full workflow) and `essentials`, supply a PDB in `input_pdb` for each protein when running without FoldX. Omit `modules.mutations_aggregation.mutatex` from `config.yaml` to use this mode. The workflow collects ThermoMPNN and RaSP results and skips the MutateX-backed phosphorylation outputs. NACCESS calculates solvent accessibility from the trimmed input PDB and collects it in `simple_mode/sas/sasa.rsa`. With FoldX enabled, NACCESS continues to use the FoldX-prepared PDB. To include FoldX outputs, configure the MutateX repository and provide a complete scan for every residue range.

Each per-range `sas/<structure_source>_<range>/naccess/<uniprot_ac>.readme.txt` records the input PDB used for NACCESS. SASA values can differ between runs that use FoldX-prepared structures and runs that use the trimmed `input_pdb`. The new per-range output path causes NACCESS to run again for results generated only under the old phosphorylation path.

Before running the pipeline, please ensure that all the requirements are met.

### Input structure

The pipeline necessitates a CSV input file, a folder containing the scripts essential for the MAVISP framework (mavisp_templates), and a config.yaml file specifying the locations of the scripts essential for the pipeline. The input file, 'input.csv,' and the scripts directory should reside in the same directory as the Snakefile (an example is provided in the repository). The CSV file should encompass the subsequent comma-separated columns:

|protein|uniprot_ac|uniprot_id|trimmed|ref_seq|enst_id|research_field|binding_state|input_pdb|structure_source|model|curator_name|affiliation|linker_design|
|-------|----------|----------|-------|-------|---|--------------|-------------|---------|----------------|-----|------------|-----------|-------------|
|GPR42|O15529|GPR42_HUMAN|13-324_400-534|NP_001335124||elegant|free||AFDB|v3|Pablo Sanchez-Izquierdo|"DTU, Denmark; DCI, Denmark"|false|
|PSG9|Q00887|PSG9_HUMAN|31-418|NP_002775||elegant|free||AFDB|v3|Pablo Sanchez-Izquierdo|"DTU, Denmark; DCI, Denmark"|false|

where:
"protein" is the hugo name of the protein
"uniprot_id" is the uniprot id of the protein
"uniprot_ac" is the uniprot accession number of the protein. For isoforms, the full isoform accession needs to be provided (i.e Q86Y26-4). The pipeline automatically determines whether the accession corresponds to a canonical or non-canonical isoform.
"trimmed" represents the residues range of your trimmed model (in case of multiple models specify the ranges "_" separeted)
- `ref_seq` is the RefSeq protein accession corresponding to the canonical UniProt isoform. Prefer the MANE entry when multiple matching RefSeq accessions are available. Use the `NP_` accession without its version suffix.
- `enst_id` is an optional Ensembl transcript ID used for COSMIC and local REVEL filtering in Cancermuts and for the AlphaMissense fallback when no predictions are found using the UniProt accession. If absent or empty, Cancermuts selects the transcript from UniProt and warns if multiple distinct IDs are found.
- `research_field` is the protein project folder listed in the associated GitHub issue.
- `binding_state` is required and case-sensitive. Use `free` or one or more supported lowercase cofactors in alphabetical order, separated by underscores and ending in `_bound` (e.g. `zn_bound`, `atp_zn_bound`). Supported cofactors: `adp`, `atp`, `ca`, `fad`, `fadh`, `fe2`, `fe3`, `gdp`, `gtp`, `mg`, `mn`, `nad`, `nadh`, `zn`. This follows the [MutateX pipeline](https://github.com/ELELAB/mutatex_pipelines/blob/main/custom_collect_scan/Snakefile). The state replaces the previously hard-coded `free` directory in MutateX, RaSP, ThermoMPNN and Rosetta paths. Local protein folders and the MAVISp `simple_mode` layout remain unchanged. Set `free` explicitly when migrating previous inputs.
- The generated `metadata.yaml` includes `cofactors_in_structure`, a list using the names accepted by MAVISp (e.g. `[ATP, Zn2+]` for `atp_zn_bound`). Repeated cofactors are preserved; `free` produces an empty list.
- `input_pdb` accepts one custom PDB path for all trimmed ranges, or a semicolon-separated list with one path per range in the same order as `trimmed`. For example, `trimmed=4-62_173-537` and `input_pdb=znf257_nterm.pdb;znf257_cterm.pdb` pair the first file with `4-62` and the second with `173-537`. Each PDB should use the residue numbering of its assigned range. Use semicolons because PDB filenames can contain underscores. Relative paths are resolved from the workflow working directory. `input_pdb` is required when running without a MutateX repository and for `idps` targets. Otherwise, leave it blank to use the configured MutateX structures.
- `structure_source` and `model` are case-sensitive and are used in workflow paths. They match `database` and `version` in the [MutateX pipeline](https://github.com/ELELAB/mutatex_pipelines/pull/51).

| `structure_source` | Structure source | Required `model` |
|---|---|---|
| `AFDB` | AlphaFold Protein Structure Database | `v3`, `v4`, `v5`, or `v6`, matching the release used |
| `AF2` | Locally generated AlphaFold 2 model | `AF2` |
| `AF3` | AlphaFold 3 webserver model | `AF3` |
| `PDB` | Experimental Protein Data Bank structure | An uppercase four-character PDB ID, such as `3PTB` |
| `Mod` | Homology or edited template-based model | The experimental template’s uppercase PDB ID, or `AFDB`, `AF2`, or `AF3` for a predicted template |
| `AlphaFill` | Cofactor-bound model prepared with AlphaFill | `v4` for an AlphaFill-provided model, `v6` for a supplied AFDB v6 model, or `AF3` or `AF2` for a supplied AlphaFold model |

- `linker_design` is optional and defaults to `false`. Set it to `true` only for `Mod` entries with an intentionally designed linker. This relaxes the missing-position check across the entire entry. Mutation-list generation reports all missing PDB positions within the requested ranges and omits their mutations. A wild-type mismatch at a present position still causes an error. The value is written as a boolean in `metadata.yaml`. See the [linker-design example](example/linker_design/) to test both settings.

PDB IDs are validated for format and must use uppercase letters. When updating a legacy entry, confirm the correct source and model before changing the CSV and the corresponding repository paths.

The workflow generates a saturation mutation list for each protein and uses it as the mutation-list input to CancerMuts. Results are archived under `pancancer_saturation`. Custom mutation lists are no longer supported. Legacy configs with `modules.mutations_aggregation.cancermuts.saturation: true` still work, and the setting can be removed. Remove the setting if it is set to `false` so the workflow can run in saturation mode.

"curator_name" is the names of the curators that have worked in the curation of the protein (in case of multiple curators specify the names "_" separated).
"affiliation" is the organitation/s where the curator is affiliated to (in case of multiple curators specify the affiliations "_" separated in the same order as where introduced the curators). Put this whole field between comas ("affiliation1_affiliation2") to avoid parsing issues.

For one custom PDB, structure selection saves the untrimmed model as
`structure_selection/original_model/<gene>/<AC>.pdb`. With several custom PDBs,
it saves one untrimmed model per range as `<gene>/<AC>_<range>.pdb` under the same
directory. For AlphaFold-derived structures, the per-residue CSV uses the same
basename as the untrimmed PDB. With several PDBs, `regions_pLDDT.csv` contains one
row per model and includes a `residue_range` column. Trimmed models retain their
usual `original_model/<AC>_<range>.pdb` paths.

### Preparing the input CSV

The [input preparation templates](templates_input_prep/) include a RefSeq
matching workflow, AlphaFold structure retrieval, and optional transmembrane
and QC helpers. Run the scripts from the template directory or a working copy
of it with Python and the `pandas`, `requests`, and `biopython` packages.

1. Supply `unique_proteins.csv` with `PROTEIN,UNIPROT` columns.
2. Run `bash do.sh` to generate `refseq_matches.csv`, `mavisp_input.csv`,
   `mavisp_input_review.csv`, and the structure files. The batch template
   uses the bundled [MANE GRCh38 v1.5 summary](https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/release_1.5/).
3. Review the report and confirm the RefSeq selections, residue ranges,
   project, curator, and affiliation before using the CSV as pipeline input.
   The project and curator defaults are editable via
   `prepare_mavisp_input.py --help`. Keep the referenced PDB files accessible
   from the pipeline working directory.
4. Optionally run `python check_tm_v3.py unique_proteins.csv` to flag
   transmembrane proteins or `python prepare_mavisp_qc.py --input mavisp_input.csv`
   to generate the QC command.

### Configfile.yaml
The pipeline supports a configuration file in the yaml format allowing customization of the script location and the environment settings required by the various software utilized in the pipeline. Below is an example of a configuration file:

```
input:
    path: input.csv
modules:
    interactome:
        mentha2pdb:
            database_date: 2025-04-28
            database_path: /data/databases/mentha-20250428
            AF_Huri_path:  /data/databases/AF_Huri_HuMAP/summary/huri_upac.csv
            AF_HuMAP_path: /data/databases/AF_Huri_HuMAP/summary/humap_upac.csv
            AF_Huri_HuMAP_path: /data/databases/AF_Huri_HuMAP
        hpc_atlas:
            database_path: /data/databases/hpc_atlas/HPC-Atlas_gene.txt
    structure_selection:
        alphafold:
            dssp_exec: /usr/local/dssp-3.0.10/bin/mkdssp
        pdbminer:
            pdbminer_env: . /usr/local/envs/PDBminer/bin/activate
        procheck:
            procheck_env: export prodir=/usr/local/procheck && export PATH=$PATH:$prodir
    mutations_classifier:
        demask:
            source: /usr/local/envs/demask/demask_env/bin/activate 
            database_path: /data/databases/uniref90demask/uniref90demask
            blastp_path: /usr/local/blast_plus-2.13.0/bin/blastp
        alphamissense:
            database_path: /data/databases/alphamissense/AlphaMissense_aa_substitutions.tsv.gz 
    mutations_aggregation:
        cancermuts:
            source: /usr/local/envs/cancermuts/bin/activate
            Cosmic_database_path: /data/databases/cosmic-v96/CosmicMutantExport.tsv
            template_path: /data/raw_data/computational_data/cancermuts_testing/mavisp_templates_final/pancancer.py
            ELM_connections_per_run: 1
            folder_name: /data/raw_data/computational_data/cancermuts_testing/
        mutlist:
            source: . /usr/local/envs/cancermuts/bin/activate
    rasp: 
        conda_activation: /usr/local/miniconda3/bin/activate
        rasp_conda_env: /usr/local/envs/RaSP_workflow
        output_path_folder: /data/raw_data/computational_data/rasp_data/
        folder_name: rasp
    thermompnn:
        conda_activation: /usr/local/miniconda3/bin/activate
        thermompnn_conda_env: /usr/local/envs/thermompnn
        output_path_folder: /data/raw_data/computational_data/thermoMPNN_data/
        template_folder: mavisp_templates/GENE_NAME/thermompnn
        thermompnn_install_dir: /data/raw_data/computational_data/thermoMPNN_data/templates/
        folder_name: thermompnn
    rosetta_relax:
        rosetta_env: /usr/local/envs/rosettaddgprediction/bin/activate
        rosetta_module: /usr/local/rosetta-2022.11/
        rosetta_folder:  /data/raw_data/computational_data/rosetta_testing/
        rosetta_template: /data/raw_data/computational_data/rosetta_data/mavisp_templates/stability/ref2015_cartesian2020
    efoldmine:
        environment: set +eu && . /usr/local/envs/efoldmine/bin/activate && set -eu
```

The ThermoMPNN `thermompnn_install_dir` contains the shared helper scripts and model weights.

Before running the pipeline, please ensure that you customize the configuration file by providing the correct paths for the environment, databases and the location of the cancermuts script template.
N.B the field ELM_connections_per_run specifiy the number of cancermuts run that can be run in parallell. It's essential to query ELM database once at time, for this reason the parameter needs to be set 1. 
N.B The template files for the RasP calculations are collected in the following path: 

```
/data/raw_data/computational_data/rasp_data/mavisp_templates/free/AF2_XX-YY/model_vX/
```

## Workflow

The pipeline automates the following steps for each entry in the input CSV file, collecting the corresponding readouts and organizing them into specific folders based on the HUGO name of each entry (refer to the example folder):

- **Retrieving and trimming AlphaFold models**: The workflow uses the PDB supplied in `input_pdb` when provided. If `input_pdb` is omitted, it retrieves the structure from the configured MutateX repository. Without a MutateX repository, `input_pdb` is required for each protein. Each trimmed model is stored in the "structure_selection/original_model/" path (see example folder). Only regions with high pLDDT scores are retained. The residue range is used in subsequent steps to filter the mutation list for calculations. 
For proteins using experimental PDB or any other custom structure, the specified PDB file is copied from working directory and trimmed as needed.
Notice that when using the `idps` target rule, the PDB file always needs to be specified manually, as the MutateX run will not be available.

- **Retrieving available PDB information through PDB miner**: Information about all possible experimental structures available in the Protein Data Bank (PDB), such as resolution, 
  experimental method, and missing residues, is collected for each entry in the input file. The readouts are stored in the "structure_selection/pdbminer/" path.
    
- **Filtering PDB miner results**: Complexes extracted by PDB miner are filtered based on a 10 Å interaction distance. Only complexes meeting this criterion are retained, and their binding interface residues are extracted. If available, the PDB structures of these complexes are downloaded. The readouts are stored in the "structure_selection/pdbminer_complexes/" folder. 

- **Running Procheck for Structure Quality Assessment**: The Procheck tool is used to assess the quality of the trimmed AlphaFold models. This analysis generates summary files that provide detailed information about the stereochemical quality of the trimmed models generated in the previous step, including Ramachandran plot statistics. The readouts are stored in the "structure_selection/procheck/" folder.

- **Cancermuts step**: The pipeline aggregates cancer mutations from cBioPortal, COSMIC, and ClinVar databases, along with structural information (SLiMs, secondary structure, Post Translational Modification sites PTMs) of the protein. In case multiple entrez IDs are found for one protein, no gene ID will be assigned and mutation retrieval from cBioPortal will be skipped. The output is stored in a path specified in the config.yaml file.

- **Creation of MutateX, Rosetta, and CabsFlex compatible mutation lists**: Using the "metatable.csv" file from the cancermuts output and the residue range from the trimmed model, 
  mutation lists are created in the appropriate format for the following calculations: protein stability through the FoldX energy function (MutateX), protein stability through the Rosetta energy function Ref2015, and conformational structural ensemble generation of mutants and WT through CabsFlex (used with the ensemble mode). Additionally, a mutation list with potential phospho residues for the MutateX calculation is created. Also, mutation lists containing mutations occurring at positions annotated as glycosylated in the cancermuts metatable (O-, N-, C-, and S-linked) are generated. Finally, a mutation list with mutations expressed in one-letter code is created for other annotation steps. The files are stored in the "cancermuts" folder.

- **Domain annotations based on the mutation list**: The mutation list obtained in the previous step is used to retrieve information about the domains in the protein under investigation. 
  The readouts are stored in the "structure_selection/domain_annotations/" path.

- **Retrieving interactors from the Mentha database**: Information about experimentally validated interactors collected in the Mentha and database is retrieved and organized in a CSV file, 
  along with information about possible PDB IDs and associated PMID references. Each interactor is assigned a score indicating the certainty of the interaction. The output is stored in the "interactome/mentha2pdb" path.

- **Retrieving interactors from the STRING database**: Interactors are extracted from the physical subnetwork of STRING, keeping only those with a score > 0.15 and supported by either curated database annotations or experimental data. Available PDBs of the retrieved complexes are included. Output is stored in "interactome/string2pdb".

- **Retrieving interactors from the hpc-atlas database**: Interactor information collected in the hpc-atlas database is retrieved and organized into a txt file. The file is stored in the 
  "interactome/hpc_atlas" path.

- **Aggregating retrieved interaction data**: Interactors that have been extracted from STRING or Mentha, along with the structures of their complexes with the target protein obtained from PDBminer or PDBMiner_coplexes tools are aggregated in a single csv file. Output is stored in "interactome/aggregate".

- **Mutation classification using the Demask approach**: The uniprot fasta file, automatically retrieved by the pipeline, is provided to the Demask software to obtain a classification for 
  every possible mutation at each sequence position. The output is stored in the "demask" folder.

- **Mutation classification using the Alphamissense approach**: The uniprot_ac is used to retrieve Alphamissense predictions for the protein. If no predictions are found using the UniProt accession, the pipeline uses the associated Ensembl transcript ID to query the isoform-specific Alphamissense database. The output is stored in the "alphamissense" folder.

- **Rasp calculation on trimmed models**: The trimmed models obtained in the previous step are provided to the Rasp workflow to obtain stability effect predictions for every possible 
  mutation at each sequence position. The output is stored in the same folder as the "rasp_data" Snakefile.

- **ThermoMPNN calculation on trimmed models**: The `all` and `essentials` workflows run ThermoMPNN on each trimmed model. The current inference script requires an NVIDIA GPU with CUDA and has no CPU fallback. Raw and postprocessed CSVs are stored under `modules.thermompnn.output_path_folder`; `collect_outputs` also collects the postprocessed predictions in one CSV under `simple_mode/stability/.../thermompnn/`.

- **Protein phosphorylation predictions using NetPhos**: The NetPhos software is used to predict phosphorylatable residues in the protein sequence, along with the corresponding kinases 
  responsible for the phosphorylation and their associated confidence scores. The output is stored in the "netphos" folder.

- **RosettaDDGprediction relax step**: The Cartesian2020 protocol and the ref2015 energy function from the Rosetta suite are exploited to perform the relax step required by the software using the trimmed structure obtained in the step above. The output is stored in a path specified in the config.yaml file.

- **identification of denovo phosphorylation sites**: netphos is used on wild-type or mutant sequences to identify cases in which mutations cause significant changes in the propensity of a certain site to be phosphorylated

- **Prediction of early folding sites**: EFoldMine is employed in order to predict regions with early folding propensity from the target protein's primary sequence, so that it can be subsequently identified whether the mutation sites of the investigated variants fall within the predicted early folding regions. The EFoldMine output is stored in the "efoldmine/" folder.

- **Metadata generation step**: All the relevant information of the curation of each protein for each run is stored in "metadata" folder. The pipeline omits `allosigma_distance_cutoff` and `allosigma_distance_mode` from generated metadata. Add both fields manually when adding AlloSigMA results under `simple_mode/long_range/`.

- **Output collection**: The most relevant outputs from all the steps are collected in one single folder that will be further used to automatically generate the mavisp.csv. The output is stored in the "simple_mode" folder.  

## Output structure

A folder is created for each entry, named after the entry's HUGO name, and it collects all the data associated with that protein. The CancerMuts data, the Rosetta relax step output and the RaSP data are stored separately in a location specified in the configuration file.

The output structure is based on the first entry from the input file, but it follows a similar pattern for each entry. It's important to note that the folders containing the CancerMuts data, the relax step from Rosetta and the RaSP data are located outside the BLM folder, as mentioned earlier.
```
BLM
├── alphamissense
│   ├── AlphaMissense_aa_substitutions.tsv.gz
│   ├── am.tsv.gz
│   ├── am_decompressed.tsv
│   ├── am_head.tsv
│   ├── do.sh
│   └── readme.txt
│
├── cancermuts
│   ├── P54132_368-1290.pdb
│   ├── get_mutlists.py
│   ├── mutlist_08092023.txt
│   ├── mutlist_ELM_08092023.txt
│   ├── mutlist_Gly_C_08092023.txt
│   ├── mutlist_Gly_N_08092023.txt
│   ├── mutlist_Gly_O_08092023.txt
│   ├── mutlist_Gly_S_08092023.txt
│   ├── mutlist_hgvs_08092023.txt
│   ├── mutlist_mutatex_08092023.txt
│   ├── mutlist_mutatex_P_08092023.txt
│   ├── mutlist_rosetta_08092023.txt
│   ├── readme.txt
│   ├── metatable_pancancer_BLM.csv  
│   ├── inconsistency_annotations.csv
│   ├── aliases.yaml
│   └── .snakemake_timestamp
│
├── demask
│   ├── P54132.blast.json
│   ├── P54132.fasta
│   ├── config.ini
│   ├── myquery_homologs.a2m
│   ├── myquery_predictions.txt
│   └── readme.txt
│
├── interactome
│   ├── hpc_atlas
│   │   ├── BLM.out
│   │   ├── HPC-Atlas_gene.txt → /data/databases/hpc_atlas/HPC-Atlas_gene.txt
│   │   └── readme.txt
│   ├── mentha2pdb
│   │   ├── 2025-04-28 → /data/databases/mentha-20250428/2025-04-28
│   │   ├── P54132.csv
│   │   ├── inputs_afmulti
│   │   │   └── BLM
│   │   │       ├── AIPL1
│   │   │       │   └── input.fasta
│   │   │       ├── APBB1
│   │   │       │   └── input.fasta
│   │   │       └── … (etc.)
│   │   ├── mentha2pdb.py
│   │   ├── readme.txt
│   │   └── target_uniprot_ac.txt
│   ├── string2pdb
│   │   ├── P54132_string_interactors.csv      
│   │   ├── readme.txt
│   └── aggregate
│       ├── P54132_aggregated.csv
│       ├── readme.txt
│       └── aggregate
├── netphos
│   ├── P54132.fasta
│   ├── netphos.out
│   └── readme.txt
│
├── structure_selection
│   ├── original_model
│   │   ├── BLM
│   │   │   ├── P54132.csv
│   │   │   └── P54132.pdb
│   │   ├── P54132_368-1290.pdb
│   │   ├── config_alphafolddb.yaml
│   │   ├── get_alphafolddb_data.py
│   │   ├── readme.txt
│   │   ├── readme_alphafold.txt
│   │   └── regions_pLDDT.csv
│   ├── domain_annotations
│   │   ├── domains_mutlist.csv
│   │   ├── get_domains.py
│   │   ├── mutlist.txt → ../../cancermuts/mutlist_08092023.txt
│   │   ├── ted_api.py
│   │   ├── results.csv
│   │   ├── readme.md
│   │   └── summary.csv
│   ├── efoldmine
│   │   ├── readme.md
│   │   ├── P54132.fasta
│   │   └── P54132.tabular
│   ├── pdbminer
│   │   ├── input_file.csv
│   │   ├── log.txt
│   │   ├── readme.txt
│   │   └── results
│   │       └── P54132
│   │           └── P54132_all.csv
│   ├── pdbminer_complexes
│   │   ├── readme.txt
│   │   ├── find_PDBminer_complexes.py
│   │   ├── P54132_filtered.csv
│   │   └── P54132_pdb_complexes
│   │      ├── 7XUW.pdb
│   │      └── 7XV0.pdb
│   └── procheck
│       ├── P54132_368-1290.pdb
│       ├── anglen.log
│       ├── P54132_368-1290_*.ps
│       ├── P54132_368-1290.new
│       ├── P54132_368-1290.rin
│       ├── pplot.log
│       ├── bplot.log
│       ├── P54132_368-1290.out
│       ├── P54132_368-1290.sco
│       ├── clean.log
│       ├── P54132_368-1290.lan
│       ├── P54132_368-1290.sdh
│       ├── secstr.log
│       ├── nb.log
│       ├── P54132_368-1290.nb
│       ├── P54132_368-1290.pln
│       ├── P54132_368-1290.sum
│       ├── tplot.log
│       └── readme.txt
│
├── metadata
│   ├── metadata.yaml
│   └── importing.yaml
│
└── simple_mode
    ├── clinvar
    │   └── variants_output.csv
    │
    ├── phosphorylation
    │   ├── summary_stability.txt
    │   ├── sasa.rsa
    │   └── metatable.csv
    │
    ├── sas
    │   └── sasa.rsa
    │
    ├── demask
    │   └── myquery_predictions.txt
    │
    ├── alphamissense
    │   └── am.tsv.gz
    │
    ├── cancermuts
    │   └── metatable_pancancer_BLM.csv
    │
    ├── efoldmine
    │   └── P54132.tabular
    │
    ├── metadata.yaml
    │
    ├── pfam
    │   └── summary.csv
    │
    ├── alphafold
    │   └── P54132.csv
    │
    ├── stability
    │   └── AF2_36-104
    │   │   └── AF2
    │   │       └── model_v3
    │   │           ├── rasp
    │   │           │   └── post_processed.csv
    │   │           └── foldx5
    │   │               └── energies.csv
    │   └── AF2_105-200
    │       └── AF2
    │           └── model_v3
    │               ├── rasp
    │               │   └── post_processed.csv
    │               └── foldx5
    │                   └── energies.csv
    │
    └── mutation_list
        └── mutations_pmid_22052025.txt

```
## Usage
Run the commands below from the relevant example folder on bioinfo01 using Snakemake 7.32.4. The SLURM profile submits RaSP and ThermoMPNN to a GPU node; the other rules run locally.

In order to run the pipeline (see example folder):

```bash
conda deactivate

module load python/3.10

mkdir -p slurm_logs

snakemake --snakefile ../../Snakefile --profile ../../profiles/slurm all
```

to use the target rule for IDPs, instead:

```bash
conda deactivate

module load python/3.10

snakemake --snakefile ../../Snakefile --profile ../../profiles/slurm idps
```

notice that in this case the `input.csv` file must specify a custom PDB file per row.

to use the mode to run only essential data:

```bash
conda deactivate

module load python/3.10

mkdir -p slurm_logs

snakemake --snakefile ../../Snakefile --profile ../../profiles/slurm essentials
```

to use the mode to run only idps essential data:

```bash
conda deactivate

module load python/3.10

snakemake --snakefile ../../Snakefile --profile ../../profiles/slurm essentials_idps
```

SLURM job logs are written to `slurm_logs/`.

To queue a Snakemake command with Task Spooler, prefix it with `tsp -N 1` and keep the `--snakefile` and `--profile` options.
