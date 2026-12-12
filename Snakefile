import pandas as pd
import os
import re
import shutil
import configparser
import yaml
import urllib
import urllib.request
import json
from Bio.Data import IUPACData
import glob
from datetime import datetime
from pathlib import Path
from hashlib import sha256
from tempfile import TemporaryDirectory
from types import SimpleNamespace
from functools import lru_cache
from snakemake.utils import min_version

min_version("8.7")

PDB_ID_PATTERN = r"[1-9][A-Z0-9]{3}"

COFACTOR_METADATA_MAP = {
    "zn": "Zn2+",
    "mg": "Mg2+",
    "adp": "ADP",
    "atp": "ATP",
    "gdp": "GDP",
    "gtp": "GTP",
    "nadh": "NADH",
    "nad": "NAD+",
    "fadh": "FADH",
    "fad": "FAD+",
    "ca": "Ca2+",
    "mn": "Mn2+",
    "fe2": "Fe2+",
    "fe3": "Fe3+",
}
ALLOWED_BINDING_STATES = {"free"}
SUPPORTED_COFACTORS = set(COFACTOR_METADATA_MAP)
COFACTOR_PATTERN = "(?:" + "|".join(sorted(SUPPORTED_COFACTORS)) + ")"
BINDING_STATE_PATTERN = (
    "(?:" + "|".join(sorted(ALLOWED_BINDING_STATES))
    + rf"|{COFACTOR_PATTERN}(?:_{COFACTOR_PATTERN})*_bound)"
)
STRUCTURE_MODEL_RULES = {
    "AFDB": (r"v[3-6]", "v3, v4, v5, or v6"),
    "AF2": (r"AF2", "AF2"),
    "AF3": (r"AF3", "AF3"),
    "PDB": (PDB_ID_PATTERN, "an uppercase four-character PDB ID such as 3PTB"),
    "Mod": (rf"{PDB_ID_PATTERN}|AFDB|AF2|AF3", "an uppercase template PDB ID, AFDB, AF2, or AF3"),
    "AlphaFill": (r"v4|v6|AF3|AF2", "v4, v6, AF3, or AF2"),
}


def mutation_converter(x):
    return f"p.{IUPACData.protein_letters_1to3.get(x[0])}{x[1:-1]}\
                        {IUPACData.protein_letters_1to3.get(x[-1])}"

def split_isoform_suffix(identifier):
    """Parses the identifier and separates it into Identifier and Isoform number."""

    if pd.isna(identifier):
        return None, None

    identifier = str(identifier).strip()

    if "-" in identifier:
        base, isoform_number = identifier.rsplit("-", 1)
        if isoform_number.isdigit():
            return base, isoform_number

    return identifier, None

def isoform_parser(row):
    """Parse isoform information using the UniProt accession as authority."""

    entry_id = str(row["protein"]).strip()
    uniprot_ac = str(row["uniprot_ac"]).strip()

    base_ac, isoform_number = split_isoform_suffix(uniprot_ac)
    base_id = entry_id

    # Keep the protein value exactly as supplied for folder/output naming.
    # If the user also encoded the UniProt isoform suffix in the protein name,
    # strip that suffix only for the base gene ID used by tools such as
    # CancerMuts. Do not require the suffix to be present.
    if isoform_number is not None:
        suffix = f"-{isoform_number}"
        if entry_id.endswith(suffix):
            base_id = entry_id[:-len(suffix)]

    return (entry_id, base_id, base_ac, isoform_number)

@lru_cache(maxsize=None)
def get_canonical_isoform_ids(base_ac):
    """Return the UniProt isoform ID(s) marked as the displayed/canonical sequence."""

    url = f"https://rest.uniprot.org/uniprotkb/{base_ac}.json"
    try:
        with urllib.request.urlopen(url, timeout=30) as response:
            record = json.load(response)
    except Exception as exc:
        raise RuntimeError(
            f"Could not retrieve UniProt JSON for {base_ac}: {exc}"
        ) from exc

    alternative_products_found = False
    canonical_ids = []

    for comment in record.get("comments", []):
        if comment.get("commentType") != "ALTERNATIVE PRODUCTS":
            continue

        alternative_products_found = True
        for isoform in comment.get("isoforms", []):
            if isoform.get("isoformSequenceStatus") == "Displayed":
                canonical_ids.extend(isoform.get("isoformIds", []))

    if canonical_ids:
        return frozenset(canonical_ids)

    raise RuntimeError(
        f"Could not identify the displayed/canonical isoform for {base_ac} "
        "from the UniProt JSON record."
    )

def structure_pdb_inputs(w):
    """Declare the custom PDB or the legacy MutateX structure inputs."""
    row = df.loc[df['protein'].str.upper() == w.hugo_name]
    if row.empty:
        raise ValueError(f"No row in df for {w.hugo_name}")
    row = row.iloc[0]

    if not pd.isna(row['input_pdb']):
        return [row['input_pdb']]
    if not mutatex_path:
        raise ValueError(f"Set input_pdb for {w.hugo_name} in the input CSV when no MutateX repository is configured.")

    gene_lc     = w.hugo_name.lower()
    rf          = row['research_field']
    ss          = row['structure_source']
    model       = row['model']
    uniprot_ac  = str(row['uniprot_ac']).upper()

    trimmed = row['trimmed']
    resranges = trimmed if isinstance(trimmed, (list, tuple)) else [trimmed]

    return [
        f"{mutatex_path}/{rf}/{gene_lc}/{row['binding_state']}/stability/mutatex_input_preparation/"
        f"{ss}_{res}/model_{model}/saturation/{uniprot_ac}_trimmed.pdb"
        for res in resranges
    ]

def fetch_foldx_version(df, gene):
    if not mutatex_path:
        return None

    row = df.loc[df['protein'] == gene].iloc[0]
    versions= set()
    for resrange in row['trimmed']:
        log_path = (f"{mutatex_path}/"
                    f"{row['research_field']}/{gene.lower()}/{row['binding_state']}/stability/mutatex_runs/"
                    f"{row['structure_source']}_{resrange}/model_{row['model']}/saturation/"
                    f"{row['uniprot_ac']}_scan/repair/repair_{row['uniprot_ac']}_trimmed_model0_checked/FoldXrun.log")
        log_path = Path(log_path)
        if not log_path.exists():
            return None
        with open(log_path) as f:
            lines = f.readlines()
        m = re.search(r"FoldX[^0-9]*([0-9]+(?:\.[0-9]+)?)", lines[2])
        if not m:
            raise ValueError(f"Unexpected FoldX log format for file {log_path}")
        version = "foldx"+ m.group(1)
        if version not in {"foldx5", "foldx5.1"}:
            raise ValueError(f"Unexpected FoldX version in {log_path}: {version}")
        versions.add(version)
        if len(versions) > 1:
            raise ValueError(f"Inconsistent FoldX versions for {gene}: {sorted(versions)}")
    return versions.pop()

def validate_entries(rows, csv_path):
    for col in ['protein', 'uniprot_ac', 'uniprot_id', 'ref_seq']:
        if rows[col].dropna().duplicated().any():
            raise ValueError(f"{csv_path}: duplicated values in column {col}")

def validate_structure_models(rows, csv_path):
    required = {"protein", "structure_source", "model"}
    missing_columns = required.difference(rows.columns)
    if missing_columns:
        raise ValueError(f"{csv_path}: missing columns {', '.join(sorted(missing_columns))}")

    errors = []
    for row_number, row in enumerate(rows.itertuples(index=False), start=2):
        context = f"{csv_path} row {row_number} ({row.protein})"
        if row.structure_source not in STRUCTURE_MODEL_RULES:
            errors.append(
                f"{context}: invalid structure_source {row.structure_source!r}. "
                f"Expected one of {', '.join(STRUCTURE_MODEL_RULES)}."
            )
            continue

        pattern, expected = STRUCTURE_MODEL_RULES[row.structure_source]
        if re.fullmatch(pattern, str(row.model)) is None:
            errors.append(
                f"{context}: invalid model {row.model!r} for {row.structure_source}. "
                f"Expected {expected}."
            )

    if errors:
        raise ValueError("\n".join(errors))


def validate_binding_states(rows, csv_path):
    """Use the MutateX binding state conventions."""
    errors = []

    if "binding_state" not in rows.columns:
        raise ValueError(f"{csv_path}: missing column binding_state")

    for row_number, row in enumerate(rows.itertuples(index=False), start=2):
        context = f"{csv_path} row {row_number} ({row.protein})"
        state = row.binding_state

        if pd.isna(state):
            errors.append(f"{context}: missing binding_state.")
            continue
        if state in ALLOWED_BINDING_STATES:
            continue
        if not (isinstance(state, str) and state.endswith("_bound")):
            errors.append(
                f"{context}: invalid binding_state {state!r}. Expected "
                "'free' or alphabetically sorted cofactors separated by '_' "
                "and ending in '_bound' (e.g. atp_zn_bound)."
            )
            continue

        cofactors = state[:-6].split("_")
        invalid_cofactors = [c for c in cofactors if c not in SUPPORTED_COFACTORS]
        if invalid_cofactors:
            errors.append(
                f"{context}: unsupported cofactor(s) {', '.join(repr(c) for c in invalid_cofactors)} "
                f"in {state!r}. Supported cofactors: {', '.join(sorted(SUPPORTED_COFACTORS))}."
            )
            continue
        if cofactors != sorted(cofactors):
            sorted_state = "_".join(sorted(cofactors)) + "_bound"
            errors.append(
                f"{context}: cofactors must be in alphabetical order; "
                f"did you mean {sorted_state!r}?"
            )

    if errors:
        raise ValueError("\n".join(errors))

def binding_state_to_cofactors(binding_state):
    if binding_state == "free":
        return []
    return [COFACTOR_METADATA_MAP[c] for c in binding_state.removesuffix("_bound").split("_")]


def binding_state_for(gene):
    return df.loc[df["protein"].str.upper() == gene.upper(), "binding_state"].iloc[0]


def structure_model_for_state(wcs):
    expected = binding_state_for(wcs.hugo_name)
    if wcs.binding_state != expected:
        raise ValueError(
            f"{wcs.hugo_name}: requested binding_state {wcs.binding_state!r}, expected {expected!r}"
        )
    return f"{wcs.hugo_name.upper()}/structure_selection/original_model/"



def stability_refresh_input(wcs, method):
    """Schedule an existing calculation whose saved inputs no longer match."""
    selected = Path(structure_model_for_state(wcs))
    name = f"{wcs.uniprot_ac}_{wcs.resrange}"
    selected = selected / f"{name}.pdb"
    if not selected.is_file():
        # The structure-selection dependency will schedule a first run.
        return []

    base = Path(wcs.path)
    if method == "thermompnn":
        base = Path(f"{wcs.path}thermoMPNN_data")
    run_dir = (base / wcs.research_field / wcs.hugo_name / wcs.binding_state
               / f"{wcs.structure_source}_{wcs.resrange}" / f"{wcs.model}_model")
    if method == "rosetta":
        run_dir = run_dir / "ref2015_cartesian2020"
        results = [run_dir / "relax" / f"relax_{name}_0001.pdb"]
    elif method == "rasp":
        results = [run_dir / "output" / "predictions" / f"post_processed_{name}_processed_A.csv"]
    else:
        results = [run_dir / f"ThermoMPNN_inference_{name}{suffix}.csv"
                   for suffix in ("", "_postprocessed")]

    saved = run_dir / selected.name
    pending = saved.with_suffix(".pdb.mavisp-incomplete")
    if (not pending.exists() and saved.is_file()
            and all(result.is_file() and result.stat().st_size for result in results)
            and selected.read_bytes() == saved.read_bytes()):
        return []

    # A new marker is needed after a calculation or an interrupted retry.
    signature = sha256(selected.read_bytes())
    for path in [saved, pending, *results]:
        signature.update(str(path.stat().st_mtime_ns if path.is_file() else None).encode())
    return [(
        f".mavisp/stability-refresh/{method}/{wcs.research_field}/{wcs.hugo_name}/"
        f"{wcs.binding_state}/{wcs.structure_source}_{wcs.resrange}/"
        f"{wcs.model}/{wcs.uniprot_ac}-{signature.hexdigest()}.ready"
    )]


def stability_refresh_targets(include_rosetta=False):
    """Request refresh markers as targets even for outputs from older runs."""
    # MutateX/FoldX runs are owned by mutatex_pipelines. Collection and
    # phosphorylation use their files without this workflow scheduling a refresh.
    refresh = []
    roots = {"rasp": rasp_path, "thermompnn": thermompnn_path.removesuffix("/").removesuffix("thermoMPNN_data")}
    if include_rosetta:
        roots["rosetta"] = rosetta_path
    for row in df_exploded.itertuples(index=False):
        for method, path in roots.items():
            wcs = SimpleNamespace(
                path=path, research_field=row.research_field,
                hugo_name=row.protein if method == "rosetta" else row.protein.lower(),
                binding_state=row.binding_state, structure_source=row.structure_source,
                resrange=row.trimmed, model=row.model, uniprot_ac=row.uniprot_ac.upper(),
            )
            refresh.extend(stability_refresh_input(wcs, method))
    return refresh


# A job can also be scheduled because an upstream rule ran. Recheck the
# final PDB after structure selection and before changing any existing files.
stability_reuse_guard = r"""
    prepare_stability_run() {
        local selected="$1" saved="$2" result
        shift 2
        stability_pending="$saved.mavisp-incomplete"
        local reusable=true
        for result in "$@"; do
            if [ ! -s "$result" ]; then reusable=false; fi
        done
        if "$reusable" && [ ! -e "$stability_pending" ] && cmp -s "$selected" "$saved"; then
            echo "Reusing stability results for unchanged PDB: $saved"
            exit 0
        fi

        test -s "$selected"
        mkdir -p "$(dirname "$saved")"
        touch "$stability_pending"
        # Remove results from the previous PDB. A failed run leaves the marker
        # so the next attempt recomputes instead of reusing those results.
        rm -f -- "$@"
        cp -- "$selected" "$saved"
    }

    finish_stability_run() {
        local result
        for result in "$@"; do test -s "$result"; done
        rm -- "$stability_pending"
    }
"""


configfile: "config.yaml"

######################### Script and readme paths ###########################


modules = config['modules']

# the script and the readme files for each module are added in the config
# dictionary

#------------------------------ Interactome --------------------------------#

mentha_script = f"mavisp_templates/GENE_NAME/interactome/"\
                f"mentha2pdb/mentha2pdb.py"
mentha_readme = f"mavisp_templates/GENE_NAME/interactome/"\
                f"mentha2pdb/readme.txt"
mentha_bash =   f"mavisp_templates/GENE_NAME/interactome/"\
                f"mentha2pdb/do.sh"
hpc_atlas_readme = f"mavisp_templates/GENE_NAME/interactome/"\
                   f"hpc_atlas/readme.txt"

modules['interactome']['mentha2pdb'].update({"script":mentha_script,
                                             "readme":mentha_readme,
                                             "bash":mentha_bash})
modules['interactome']['hpc_atlas'].update({"readme":hpc_atlas_readme})

string_script = f"mavisp_templates/GENE_NAME/interactome/"\
                f"string2pdb/string2pdb"
string_readme=  f"mavisp_templates/GENE_NAME/interactome/"\
                f"string2pdb/readme.txt"

modules['interactome'].update({"string2pdb":\
                                {"script":string_script,
                                "readme":string_readme}})

aggregate_script = f"mavisp_templates/GENE_NAME/interactome/"\
                   f"aggregate/aggregate"
aggregate_readme=  f"mavisp_templates/GENE_NAME/interactome/"\
                   f"aggregate/readme.txt"

modules['interactome'].update({"aggregate":\
                                {"script":aggregate_script,
                                "readme":aggregate_readme}})

isoform_coverage_script = f"mavisp_templates/GENE_NAME/interactome/"\
                          f"isoform_coverage/annotate_isoforms_digger.py"
isoform_coverage_readme = f"mavisp_templates/GENE_NAME/interactome/"\
                          f"isoform_coverage/readme.txt"

modules['interactome'].update({"isoform_coverage":\
                                {"script":isoform_coverage_script,
                                "readme":isoform_coverage_readme}})

#--------------------------- Structure Selection ---------------------------#

alphafold_script = f"mavisp_templates/GENE_NAME/"\
                   f"structure_selection/alphafold_db/get_alphafolddb_data.py"
alphafold_readme = f"mavisp_templates/GENE_NAME/"\
                   f"structure_selection/alphafold_db/readme.txt"

filter_pdb_script = f"mavisp_templates/GENE_NAME/"\
                    f"structure_selection/trimmed_models/filter_pdb.py"
filter_pdb_readme = f"mavisp_templates/GENE_NAME/"\
                    f"structure_selection/trimmed_models/readme.txt"

pdbminer_readme = f"/mavisp_templates/GENE_NAME/"\
                  f"structure_selection/pdbminer/readme.txt"

pdbminer_complexes_readme = f"mavisp_templates/GENE_NAME/"\
                            f"structure_selection/pdbminer_complexes/readme.txt"
pdbminer_complexes_script = f"mavisp_templates/GENE_NAME/"\
                            f"structure_selection/pdbminer_complexes/"\
                            f"find_PDBminer_complexes.py"

procheck_readme = f"/mavisp_templates/GENE_NAME/"\
                  f"structure_selection/procheck/readme.txt"


modules['structure_selection']["alphafold"].update({"script":alphafold_script,
                                                   "readme":alphafold_readme})

modules['structure_selection'].update({"trimmed_models":\
                                      {"script":filter_pdb_script,
                                       "readme":filter_pdb_readme}})

modules['structure_selection']['pdbminer'].update({"readme":pdbminer_readme})

modules['structure_selection'].update({"pdbminer_complexes":\
                                      {"script": pdbminer_complexes_script,
                                       "readme": pdbminer_complexes_readme}})

modules['structure_selection']['procheck'].update({"readme":procheck_readme})


#---------------------------- Aggregation step -----------------------------#


cancermuts_readme = "mavisp_templates/GENE_NAME/cancermuts_metatable/readme.txt"

cancermuts_input_script = "mavisp_templates/GENE_NAME/cancermuts_metatable/input_csv.py"

cancermuts_pancancer_script = "mavisp_templates/GENE_NAME/cancermuts_metatable/pancancer.py"

cancermuts_plot_script = "mavisp_templates/GENE_NAME/cancermuts_metatable/plot.py"


modules['mutations_aggregation']['cancermuts'].update({"readme" : cancermuts_readme,
                                                       "script_inputs" : cancermuts_input_script,
                                                       "script_pancancer" : cancermuts_pancancer_script,
                                                       "script_plot" : cancermuts_plot_script})

#------------------------------- Mutlist -----------------------------------#

mutlist_script = f"mavisp_templates/GENE_NAME/"\
                 f"cancermuts/get_mutlists.py"
mutlist_readme = f"mavisp_templates/GENE_NAME/"\
                 f"cancermuts/readme.txt"

modules.update({"mutlist_generation":{"script":mutlist_script,
                                      "readme":mutlist_readme}})

saturation_mutlist_sh = "mavisp_templates/GENE_NAME/"\
                        "saturation_list/saturation_mutlist.py"
saturation_mutlist_readme = "mavisp_templates/GENE_NAME/"\
                            "saturation_list/readme.txt"
saturation_mutlist_py = "mavisp_templates/GENE_NAME/"\
                        "saturation_list/do.sh"

modules.update({"saturation_mutlist_generation":{"py":saturation_mutlist_py,
                                                 "sh":saturation_mutlist_sh,
                                                 "readme":mutlist_readme}})


#--------------------------- Protein annotations ---------------------------#

domains_script     = f"mavisp_templates/GENE_NAME/"\
                     f"structure_selection/domain_annotations/get_domains.py"
domains_script_ted = f"mavisp_templates/GENE_NAME/"\
                     f"structure_selection/domain_annotations/ted_api.py"
domains_readme = f"mavisp_templates/GENE_NAME/"\
                 f"structure_selection/domain_annotations/readme.txt"

modules.update({"domain_annotations":{"script":domains_script,
                                      "script_ted":domains_script_ted,
                                      "readme":domains_readme}})

netphos_readme = f"mavisp_templates/GENE_NAME/"\
                 f"netphos/readme.txt"

modules.update({"netphos":netphos_readme})

phosphorylation_mutatex_script  = "mavisp_templates/GENE_NAME/phosphorylation/mutatex/run_ddgs.sh"
phosphorylation_mutatex_readme  = "mavisp_templates/GENE_NAME/phosphorylation/mutatex/readme.txt"
phosphorylation_mutatex_mutlist = "mavisp_templates/GENE_NAME/phosphorylation/mutatex/mutation_list.txt"
phosphorylation_naccess_readme  = "mavisp_templates/GENE_NAME/phosphorylation/naccess/readme.txt"

modules['mutations_aggregation']['phosphorylation'] = { 'mutatex' : { 'script'  : phosphorylation_mutatex_script,
                                                                      'readme'  : phosphorylation_mutatex_readme,
                                                                      'mutlist' : phosphorylation_mutatex_mutlist },
                                                        'naccess' : { 'readme'  : phosphorylation_naccess_readme } }

#--------------------------- Mutations Classifiers -------------------------#

demask_readme = f"mavisp_templates/GENE_NAME/demask/readme.txt"
demask_script = f"mavisp_templates/GENE_NAME/demask/do.sh"


modules['mutations_classifier']["demask"].update({"readme":demask_readme,
                                                  "script":demask_script})


alphamissense_script = f"mavisp_templates/GENE_NAME/alphamissense/do.sh"
alphamissense_readme = f"mavisp_templates/GENE_NAME/alphamissense/readme.txt"

modules['mutations_classifier']\
       ["alphamissense"].update({"readme":alphamissense_readme,
                                  "script":alphamissense_script})

#------------------------------ Calculations -------------------------------#

rasp_script = f"/data/raw_data/computational_data/rasp_data/"\
              f"mavisp_templates/saturation/AF2_XX-YY/model_X/run_analysis.sh"

rasp_readme = f"/data/raw_data/computational_data/rasp_data/"\
              f"mavisp_templates/saturation/AF2_XX-YY/model_X/readme.txt"

modules["rasp"].update({"script":rasp_script,
                        "readme":rasp_readme})

rosetta_relax_path = f"/data/raw_data/computational_data/rosetta_data/"\
                     f"mavisp_templates/stability/ref2015_cartesian2020/"\

rosetta_relax_yaml = f"{rosetta_relax_path}relax2020_ref2015.yaml"
rosetta_relax_cartesian_yaml = f"{rosetta_relax_path}\
                                 cartesian2020_ref2015.yaml"
rosetta_relax_cartdgg_yaml = f"{rosetta_relax_path}cartddg2020_ref2015.yaml"
rosettampi_yaml = f"{rosetta_relax_path}rosettampi.yaml"
rosetta_relax_bash_script = f"{rosetta_relax_path}aggregate2mutatex.sh"
rosetta_relax_aggregate_yaml = f"{rosetta_relax_path}aggregate.yaml"
rosetta_relax_readme = f"{rosetta_relax_path}readme.txt"

modules['rosetta_relax'].update({"relax_yaml":rosetta_relax_yaml,
                                 "cart_yaml":rosetta_relax_cartesian_yaml,
                                 "cartdgg_yaml":rosetta_relax_cartdgg_yaml,
                                 "script":rosetta_relax_bash_script,
                                 "agg_yaml":rosetta_relax_aggregate_yaml,
                                 "rosettampi_yaml":rosettampi_yaml,
                                 "readme":rosetta_relax_readme})


#--------------------------------- Allosigma -------------------------------#

allosigma_aminoacid = f"mavisp_templates/GENE_NAME/long_range/"\
                      f"allosigma2/2.allosigma_classify/aminoacids.dat"
allosigma1_readme   = f"/mavisp_templates/GENE_NAME/long_range/"\
                      f"allosigma2/1.allosteric_signalling_map/readme.txt"

allosigma_classify  = f"mavisp_templates/GENE_NAME/long_range/"\
                      f"allosigma2/2.allosigma_classify/allosigma-classify"
allosigma2_readme   = f"mavisp_templates/GENE_NAME/long_range/"\
                      f"allosigma2/2.allosigma_classify/readme.txt"

allosigma_heatmap   = f"mavisp_templates/GENE_NAME/long_range/"\
                      f"allosigma2/3.allosigma_heatmap/all/allosigma-heatmap"
allosigma3_readme   = f"mavisp_templates/GENE_NAME/long_range/"\
                      f"allosigma2/3.allosigma_heatmap/all/readme.txt"

allosigma_filtering = f"mavisp_templates/GENE_NAME/long_range/"\
                      f"allosigma2/4.allosigma.filtering/allosigma-filtering"
allosigma4_readme   = f"mavisp_templates/GENE_NAME/long_range/"\
                      f"allosigma2/4.allosigma.filtering/readme.txt"

modules.update({"allosigma":{"allosigma1":{"aminoacids":allosigma_aminoacid,
                                           "readme":allosigma1_readme},
                             "allosigma2":{"script":allosigma_classify,
                                           "readme":allosigma2_readme},
                             "allosigma3":{"script":allosigma_heatmap,
                                           "readme":allosigma3_readme},
                             "allosigma4":{"script":allosigma_filtering,
                                           "readme":allosigma4_readme}}})

df = pd.read_csv(config['input']['path'], dtype={'binding_state': 'string'})

validate_entries(df, config['input']['path'])

validate_structure_models(df, config['input']['path'])

validate_binding_states(df, config['input']['path'])


#--------------------------------- Isoform handling -------------------------------#


df["requested_uniprot_ac"] = df["uniprot_ac"].astype(str).str.strip()

df[["entry_id", "base_id", "base_ac", "isoform_number"]] = df.apply(
    isoform_parser, axis=1, result_type="expand"
)

df["explicit_isoform"] = df["isoform_number"].notna()

# No UniProt canonicality lookup is needed for the ordinary legacy case.
# Query UniProt JSON only for accessions where the user explicitly supplied
# an isoform suffix (e.g. P12345-2).
df["is_canonical"] = True
if df["explicit_isoform"].any():
    df.loc[df["explicit_isoform"], "is_canonical"] = (df.loc[df["explicit_isoform"]].apply(
            lambda row: row["requested_uniprot_ac"] in get_canonical_isoform_ids(row["base_ac"]),
            axis=1))

df["run_as_isoform"] = df["explicit_isoform"] & ~df["is_canonical"]

# If an explicit numbered accession is canonical, run the ordinary MAVISp
# workflow with the base identifiers. CancerMuts still receives the exact
# requested accession through requested_uniprot_ac.
canonical_explicit = df["explicit_isoform"] & df["is_canonical"]
df.loc[canonical_explicit, "uniprot_ac"] = df.loc[canonical_explicit, "base_ac"]

# Genuine non-canonical isoforms only.
isoform_df = df[df["run_as_isoform"]].copy()
standard_df = df[~df["run_as_isoform"]].copy()

# Rasp
rasp_path=modules['rasp']['output_path_folder'].rstrip("/")
df['output_path_folder'] = rasp_path

# ThermoMPNN
thermompnn_path=modules['thermompnn']['output_path_folder']
df['output_thermompnn_folder'] = thermompnn_path

# Mutatex
mutatex_path = (modules['mutations_aggregation'].get('mutatex') or {}).get('repository')

# Rosetta
rosetta_path=modules['rosetta_relax']['rosetta_folder'].rstrip("/")
df['output_rosetta_folder'] = rosetta_path
df["trimmed"] = df["trimmed"].str.split("_")
df_exploded = df.explode("trimmed")
isoform_df_exploded = df_exploded[
    df_exploded["run_as_isoform"]].copy()

#-------------------------------- Denovo phospho ------------------------------#


snakefile = "mavisp_templates/GENE_NAME/denovo_phospho/snakefile"
readme = "mavisp_templates/GENE_NAME/denovo_phospho/readme.txt"

modules.update({"denovo_phospho":{"snakefile":snakefile,
                                  "readme":readme}})

#---------------------------------- Efoldmine ---------------------------------#

efoldmine_readme = f"mavisp_templates/GENE_NAME/efoldmine/readme.md"
modules['efoldmine'].update({"readme": efoldmine_readme})


##############################################################################

                                   #Snakefile#

##############################################################################


wildcard_constraints:
    binding_state = BINDING_STATE_PATTERN


rule all:
    localrule: True
    input:
        lambda wcs: stability_refresh_targets(include_rosetta=True),
        expand("{hugo_name}/structure_selection/"\
                "original_model/",
                zip,
                hugo_name = df['protein'].str.upper(),
                structure_source = df['structure_source']),


        expand("{hugo_name}/structure_selection/"\
               "domain_annotations/"\
               "domains_mutlist.csv",
                zip,
                hugo_name = standard_df['protein'].str.upper(),
                structure_source = standard_df['structure_source']),

        expand("{hugo_name}/structure_selection/"\
               "domain_annotations/"\
               "results.csv",
                zip,
                hugo_name = standard_df['protein'].str.upper(),
                structure_source = standard_df['structure_source']),

        expand("{hugo_name}/netphos/"\
               "netphos.out",
              hugo_name = df['protein'].str.upper()),

        expand("{hugo_name}/interactome/"\
               "hpc_atlas/{hugo_name}.out",
              hugo_name = standard_df['protein'].str.upper()),

        expand("{hugo_name}/demask/"\
               "myquery_predictions.txt",
               hugo_name = df['protein'].str.upper()),

        expand("{hugo_name}/alphamissense/"\
               "am.tsv.gz",
               hugo_name = df['protein'].str.upper()),

        expand(
            "{path}/{research_field}/"
            "{hugo_name}/{binding_state}/{structure_source}_{resrange}/{model}_model/"
            "output/predictions/post_processed_{uniprot_ac}_{resrange}_processed_A.csv",
            zip,
            resrange = df_exploded['trimmed'],
            hugo_name = df_exploded['protein'].str.lower(),
            binding_state = df_exploded['binding_state'],
            path = df_exploded['output_path_folder'],
            uniprot_ac = df_exploded['uniprot_ac'].str.upper(),
            research_field = df_exploded['research_field'],
            structure_source = df_exploded['structure_source'],
            model = df_exploded['model']),

        expand([
               "{path}/{research_field}/"
               "{hugo_name}/{binding_state}/{structure_source}_{resrange}/{model}_model/"
               "ThermoMPNN_inference_{uniprot_ac}_{resrange}.csv",
               "{path}/{research_field}/"
               "{hugo_name}/{binding_state}/{structure_source}_{resrange}/{model}_model/"
               "ThermoMPNN_inference_{uniprot_ac}_{resrange}_postprocessed.csv"
               ],
               zip,
               resrange = df_exploded['trimmed'],
               hugo_name = df_exploded['protein'].str.lower(),
               path = df_exploded['output_thermompnn_folder'],
               research_field = df_exploded['research_field'],
               binding_state = df_exploded['binding_state'],
               structure_source = df_exploded['structure_source'],
               model = df_exploded['model'],
               uniprot_ac = df_exploded['uniprot_ac'].str.upper()),

        expand("{path}/"\
               "{research_field}/"\
               "{hugo_name}/{binding_state}/"\
               "{structure_source}_{resrange}/"\
               "{model}_model/ref2015_cartesian2020/relax/relax_{uniprot_ac}_{resrange}_0001.pdb",
               zip,
               uniprot_ac = df_exploded['uniprot_ac'].str.upper(),
               hugo_name = df_exploded['protein'],
               path = df_exploded['output_rosetta_folder'],
               resrange = df_exploded['trimmed'],
               research_field = df_exploded['research_field'],
               binding_state = df_exploded['binding_state'],
               structure_source = df_exploded['structure_source'],
               model = df_exploded['model']),

        (expand("{hugo_name}/phosphorylation/{structure_source}_{resrange}/mutatex/summary_stability.txt",
            zip,
            hugo_name = df_exploded['protein'],
            resrange = df_exploded['trimmed'],
            structure_source = df_exploded['structure_source']) if mutatex_path else []),

        expand("{hugo_name}/sas/{structure_source}_{resrange}/naccess/{uniprot_ac}.rsa",
            zip,
            hugo_name = df_exploded['protein'],
            resrange = df_exploded['trimmed'],
            uniprot_ac = df_exploded['uniprot_ac'].str.upper(),
            structure_source = df_exploded['structure_source']),

        expand("{hugo_name}/efoldmine/{uniprot_ac}.tabular",
            zip,
            hugo_name=df['protein'].str.upper(),
            uniprot_ac=df['uniprot_ac'].str.upper()),

        expand("{hugo_name}/structure_selection/procheck/",
               zip,
               hugo_name=standard_df['protein'].str.upper()),

        expand(["{hugo_name}/metadata/metadata.yaml",
                "{hugo_name}/metadata/importing.yaml"],
                hugo_name= df_exploded['protein'].str.upper()),

        expand("{hugo_name}/simple_mode/collection__{research_field}__{binding_state}__{structure_source}__{resrange}__{uniprot_ac}__{model}.done",
                zip,
                hugo_name = df_exploded['protein'].str.upper(),
                research_field = df_exploded['research_field'],
                binding_state = df_exploded['binding_state'],
                structure_source = df_exploded['structure_source'],
                resrange = df_exploded['trimmed'],
                uniprot_ac = df_exploded['uniprot_ac'].str.upper(),
                model = df_exploded['model']),

        expand("{hugo_name}/interactome/"\
               "aggregate/"\
               "{uniprot_ac}_aggregated.csv",
               zip,
               hugo_name = standard_df['protein'].str.upper(),
               uniprot_ac = standard_df['uniprot_ac'].str.upper()),

        expand("{hugo_name}/interactome/isoform_coverage/"\
               "{uniprot_ac}_aggregated_isoform.csv",
               zip,
               hugo_name = isoform_df['protein'].str.upper(),
               uniprot_ac = isoform_df['uniprot_ac'].str.upper())


###################### Target rule for IDP processing #######################

rule idps:
    localrule: True
    input:
        expand("{hugo_name}/structure_selection/"\
               "domain_annotations/"\
               "domains_mutlist.csv",
                zip,
                hugo_name = standard_df['protein'].str.upper(),
                structure_source = standard_df['structure_source']),

        expand("{hugo_name}/structure_selection/"\
               "domain_annotations/"\
               "results.csv",
                zip,
                hugo_name = standard_df['protein'].str.upper(),
                structure_source = standard_df['structure_source']),

        expand("{hugo_name}/netphos/"\
               "netphos.out",
              hugo_name = df['protein'].str.upper()),

        expand("{hugo_name}/interactome/"\
               "hpc_atlas/{hugo_name}.out",
              hugo_name = standard_df['protein'].str.upper()),

        expand("{hugo_name}/demask/"\
               "myquery_predictions.txt",
               hugo_name = df['protein'].str.upper()),

        expand("{hugo_name}/alphamissense/"\
               "am.tsv.gz",
               hugo_name = df['protein'].str.upper()),

        expand("{hugo_name}/efoldmine/{uniprot_ac}.tabular",
           zip,
           hugo_name=df['protein'].str.upper(),
           uniprot_ac=df['uniprot_ac'].str.upper()),

        expand(["{hugo_name}/metadata/metadata.yaml",
                "{hugo_name}/metadata/importing.yaml"],
                hugo_name= df_exploded['protein'].str.upper()),

        expand("{hugo_name}/simple_mode/collection__{research_field}__{binding_state}__{structure_source}__{resrange}__{uniprot_ac}__{model}.idp.done",
                zip,
                hugo_name = df_exploded['protein'].str.upper(),
                research_field = df_exploded['research_field'],
                binding_state = df_exploded['binding_state'],
                structure_source = df_exploded['structure_source'],
                resrange = df_exploded['trimmed'],
                uniprot_ac = df_exploded['uniprot_ac'].str.upper(),
                model = df_exploded['model']),

        expand("{hugo_name}/interactome/"\
               "aggregate/"\
               "{uniprot_ac}_aggregated.csv",
               zip,
               hugo_name = standard_df['protein'].str.upper(),
               uniprot_ac = standard_df['uniprot_ac'].str.upper()),

        expand("{hugo_name}/interactome/isoform_coverage/"\
               "{uniprot_ac}_aggregated_isoform.csv",
               zip,
               hugo_name = isoform_df['protein'].str.upper(),
               uniprot_ac = isoform_df['uniprot_ac'].str.upper())

###################### Target rule for simple_mode processing #######################

rule essentials:
    localrule: True
    input:
        lambda wcs: stability_refresh_targets(),
        expand("{hugo_name}/simple_mode/collection__{research_field}__{binding_state}__{structure_source}__{resrange}__{uniprot_ac}__{model}.done",
                zip,
                hugo_name = df_exploded['protein'].str.upper(),
                research_field = df_exploded['research_field'],
                binding_state = df_exploded['binding_state'],
                structure_source = df_exploded['structure_source'],
                resrange = df_exploded['trimmed'],
                uniprot_ac = df_exploded['uniprot_ac'].str.upper(),
                model = df_exploded['model'])
    
###################### Target rule for simple_mode_idps processing #######################

rule essentials_idps:
    localrule: True
    input:
        expand(
            "{hugo_name}/simple_mode/"
            "collection__{research_field}__{binding_state}__{structure_source}__{resrange}__{uniprot_ac}__{model}.idp.done",
            zip,
            hugo_name=df_exploded['protein'].str.upper(),
            research_field=df_exploded['research_field'],
            binding_state=df_exploded['binding_state'],
            structure_source=df_exploded['structure_source'],
            resrange=df_exploded['trimmed'],
            uniprot_ac=df_exploded['uniprot_ac'].str.upper(),
            model=df_exploded['model']
        )

###################### Structure selection and trimming ######################

rule structure_selection:
    localrule: True
    input:
        pdbs = structure_pdb_inputs
    output:
        directory("{hugo_name}/structure_selection/original_model")
    params:
        binding_state = lambda w: binding_state_for(w.hugo_name)
    run:

        # ---------------- Validation ---------------- #
        gene_uc = wildcards.hugo_name
        m = df[df["protein"].str.upper() == gene_uc]
        if m.empty:
            raise ValueError(f"No row in df for gene {gene_uc}")

        # ---------------- Basic vars ---------------- #
        gene_lc     = gene_uc.lower()
        uniprot_ac  = str(m["uniprot_ac"].iloc[0]).upper()
        rf          = m["research_field"].iloc[0]
        ss          = m["structure_source"].iloc[0]
        binding_state = params.binding_state
        model       = m["model"].iloc[0]
        trimmed_col = m["trimmed"].iloc[0]
        trimmed_list= trimmed_col if isinstance(trimmed_col, (list, tuple)) else [trimmed_col]

        dssp_exec   = modules['structure_selection']['alphafold']['dssp_exec']
        script      = modules['structure_selection']['alphafold']['script']        
        readme      = modules['structure_selection']['alphafold']['readme']
        script_trim = modules['structure_selection']['trimmed_models']['script']   
        readme_trim = modules['structure_selection']['trimmed_models']['readme']

        pdb_custom = m["input_pdb"].iloc[0]  

        # ---------------- Layout ---------------- #
        root_dir = str(output)                           
        gene_dir = os.path.join(root_dir, gene_lc)       
        os.makedirs(root_dir, exist_ok=True)
        os.makedirs(gene_dir, exist_ok=True)

        # drop helper scripts/readmes 
        shell("cd {root_dir} && cp -f ../../../{readme} . && cp -f ../../../{script} .")
        shell("cp -f {script_trim} {root_dir}/filter_pdb.py && cp -f {readme_trim} {root_dir}/readme.txt")

        # ---------------- ORIGINAL model (in {gene_lc}/) ---------------- #
        if pd.isna(pdb_custom):
            # AF/MutateX: original model from the first resrange folder
            first_res = str(trimmed_list[0])
            mutatex_base_first = (
                f"{mutatex_path}/"
                f"{rf}/{gene_lc}/{binding_state}/stability/mutatex_input_preparation/"
                f"{ss}_{first_res}/model_{model}/saturation/"
            )
            src_orig = os.path.join(mutatex_base_first, f"{uniprot_ac}.pdb")
            if not os.path.exists(src_orig):
                raise FileNotFoundError(f"Missing MutateX original PDB: {src_orig}")
            shell("cp {src_orig} {gene_dir}/{uniprot_ac}.pdb")
        else:
            # Custom PDB → copy once as {gene_lc}/{UNIPROT}.pdb
            shell("cp {pdb_custom:q} {gene_dir}/{uniprot_ac}.pdb")

        # ---------------- TRIMMED per-resrange PDBs (in root_dir/) ---------------- #
        for resrange in trimmed_list:
            out_pdb = os.path.join(root_dir, f"{uniprot_ac}_{resrange}.pdb")
            if pd.isna(pdb_custom):
                # AF/MutateX: copy pre-trimmed
                mutatex_trimmed = (
                    f"{mutatex_path}/"
                    f"{rf}/{gene_lc}/{binding_state}/stability/mutatex_input_preparation/"
                    f"{ss}_{resrange}/model_{model}/saturation/{uniprot_ac}_trimmed.pdb"
                )
                if not os.path.exists(mutatex_trimmed):
                    raise FileNotFoundError(f"Missing MutateX trimmed PDB for {gene_uc} {resrange}: {mutatex_trimmed}")
                shell("cp {mutatex_trimmed} {out_pdb}")
            else:
                start, end = str(resrange).split("-")
                shell("python {script_trim} {gene_dir}/{uniprot_ac}.pdb A {start} {end} {out_pdb}")

        # ---------------- Run AF scoring script ONLY for AF/MutateX ---------------- #
        af_sources = {"AFDB", "AF2", "AF3"}
        if ss in af_sources:
            cfg = {
                "dssp_exec": dssp_exec,
                "plddt_cutoff": 70,
                "uniprot_ids": {
                    uniprot_ac: {"dir_name": gene_lc}
                }
            }
            cfg_path = os.path.join(root_dir, "config_alphafolddb.yaml")
            with open(cfg_path, "w") as f:
                yaml.safe_dump(cfg, f)

            shell("cd {root_dir} && python get_alphafolddb_data.py -c config_alphafolddb.yaml -d .")

rule pdbminer:
    localrule: True
    output:
        "{hugo_name}/structure_selection/pdbminer/results/"\
        "{uniprot_ac}/{uniprot_ac}_all.csv"
    params:
        gene = lambda wcs: df.loc[df["protein"].str.upper() == wcs.hugo_name.upper(), "base_id"].iloc[0],
        uniprot = lambda wcs: df.loc[df["protein"].str.upper() == wcs.hugo_name.upper(), "base_ac"].iloc[0],
        isoform_flag = lambda wcs: (
            f"-s {df.loc[df['protein'].str.upper() == wcs.hugo_name.upper(), 'isoform_number'].iloc[0]}"
            if (
                df.loc[df["protein"].str.upper() == wcs.hugo_name.upper(), "run_as_isoform"].iloc[0]
                and wcs.uniprot_ac.upper()
                == str(df.loc[df["protein"].str.upper() == wcs.hugo_name.upper(), "uniprot_ac"].iloc[0]).upper()
            )
            else ""
        )
    shell:
        '''
        readme={modules[structure_selection][pdbminer][readme]}
        set +eu; {config[modules][structure_selection][pdbminer][pdbminer_env]}; set -eu
        mkdir -p {wildcards.hugo_name}/structure_selection/pdbminer/
        cd {wildcards.hugo_name}/structure_selection/pdbminer/
        cp ../../../$readme .
        PDBminer -g {params.gene} -u {params.uniprot} {params.isoform_flag} -f csv
        '''

rule pdbminer_complexes:
    localrule: True
    input:
        "{hugo_name}/structure_selection/pdbminer/results/{uniprot_ac}/{uniprot_ac}_all.csv"
    output:
        "{hugo_name}/structure_selection/pdbminer_complexes/{uniprot_ac}_filtered.csv",
    shell:
        '''
        mkdir -p "{wildcards.hugo_name}/structure_selection/pdbminer_complexes/"
        cd {wildcards.hugo_name}/structure_selection/pdbminer_complexes/
        readme={modules[structure_selection][pdbminer_complexes][readme]}
        script={modules[structure_selection][pdbminer_complexes][script]}
        cp  ../../../${{readme}} .
        cp  ../../../${{script}} .
        python find_PDBminer_complexes.py\
               -i ../pdbminer/results/{wildcards.uniprot_ac}/{wildcards.uniprot_ac}_all.csv\
               -o {wildcards.uniprot_ac}_filtered.csv\
               --binding_interface -d 10
        if ls *.pdb 1> /dev/null 2>&1; then
            mkdir -p {wildcards.uniprot_ac}_pdb_complexes/
            mv *.pdb {wildcards.uniprot_ac}_pdb_complexes/
        fi
        '''

rule procheck:
    localrule: True
    input:
        trimmed_pdb_dir="{hugo_name}/structure_selection/original_model/"  # The directory containing the PDB files
    output:
        directory("{hugo_name}/structure_selection/procheck/")  # The directory for the output .sum files
    params:
        chain="A",
        resolution="2.0",
    run:
        # Get path to the directory containing PDB files
        trimmed_pdb_dir = os.path.abspath(input.trimmed_pdb_dir)
        procheck_env=modules['structure_selection']['procheck']
        # List all PDB files in the trimmed_model directory
        pdb_files = [f for f in os.listdir(trimmed_pdb_dir) if f.endswith(".pdb")]

        # Ensure output directory exists
        output_dir = os.path.abspath(output[0])
        os.makedirs(output_dir, exist_ok=True)
        # Iterate over each PDB file
        for pdb_file in pdb_files:
            pdb_input_path = os.path.join(trimmed_pdb_dir, pdb_file)
            pdb_filename = os.path.splitext(pdb_file)[0]  # Remove the .pdb extension to construct the output file name

            # Output .sum file path
            sum_output_path = os.path.join(output_dir, f"{pdb_filename}.sum")

            # Run PROCHECK for each PDB file
            shell(
        """
                set +eu; {config[modules][structure_selection][procheck][procheck_env]}; set -eu
                readme={modules[structure_selection][procheck][readme]}
                cd {output_dir}
                cp ../../../$readme .
                procheck.scr {pdb_input_path} {params.chain} {params.resolution}
            """)

            # Ensure the .sum file is generated (assuming the procheck.scr command generates the .sum file in the current directory)
            if not os.path.exists(sum_output_path):
                raise FileNotFoundError(f"PROCHECK failed to generate {sum_output_path}.")

############################### Interactome #################################

rule mentha2pdb:
    localrule: True
    output:
        "{hugo_name}/interactome/mentha2pdb/{uniprot_ac}.csv"
    shell:
       '''
       mkdir -p {wildcards.hugo_name}/interactome/mentha2pdb/
       readme={modules[interactome][mentha2pdb][readme]}
       script={modules[interactome][mentha2pdb][script]}
       bash_script={modules[interactome][mentha2pdb][bash]}
       Huri={modules[interactome][mentha2pdb][AF_Huri_path]}
       Humap={modules[interactome][mentha2pdb][AF_HuMAP_path]}
       Huri_Humap={modules[interactome][mentha2pdb][AF_Huri_HuMAP_path]}
       cd {wildcards.hugo_name}/interactome/mentha2pdb/
       cp  ../../../${{readme}} .
       cp  ../../../${{script}} .
       cp  ../../../${{bash_script}} .
       ln -snf {modules[interactome][mentha2pdb][database_path]}/{modules[interactome][mentha2pdb][database_date]}
       echo {wildcards.uniprot_ac} > target_uniprot_ac.txt
       python mentha2pdb.py\
              -i {modules[interactome][mentha2pdb][database_date]}\
              -t target_uniprot_ac.txt\
              -s 0.2\
              -o {wildcards.uniprot_ac}.csv\
              -p\
              -a\
              -extra ${{Huri}} ${{Humap}}\
              -af ${{Huri_Humap}}\
              -ec 0.2
       '''

rule string2pdb:
    localrule: True
    output:
        "{hugo_name}/interactome/string2pdb/{uniprot_ac}_string_interactors.csv"
    shell:
        '''
        mkdir -p {wildcards.hugo_name}/interactome/string2pdb/
        readme={modules[interactome][string2pdb][readme]}
        script={modules[interactome][string2pdb][script]}
        cd {wildcards.hugo_name}/interactome/string2pdb/
        cp  ../../../${{readme}} .
        cp  ../../../${{script}} .
        ./string2pdb -a {wildcards.uniprot_ac}
        '''

rule aggregate:
    localrule: True
    input:
        pdbminer_output="{hugo_name}/structure_selection/pdbminer/results/{uniprot_ac}/{uniprot_ac}_all.csv",
        pdbminer_complexes_output="{hugo_name}/structure_selection/pdbminer_complexes/{uniprot_ac}_filtered.csv",
        string2pdb_output="{hugo_name}/interactome/string2pdb/{uniprot_ac}_string_interactors.csv",
        mentha2pdb_output="{hugo_name}/interactome/mentha2pdb/{uniprot_ac}.csv"
    output:
        "{hugo_name}/interactome/aggregate/{uniprot_ac}_aggregated.csv"
    shell:
        '''
        mkdir -p {wildcards.hugo_name}/interactome/aggregate/
        readme={modules[interactome][aggregate][readme]}
        script={modules[interactome][aggregate][script]}
        cd {wildcards.hugo_name}/interactome/aggregate/
        cp  ../../../${{readme}} .
        cp  ../../../${{script}} .
        ./aggregate \
        -m ../../../{input.mentha2pdb_output} \
        -s ../../../{input.string2pdb_output} \
        -p ../../../{input.pdbminer_output} \
        -c ../../../{input.pdbminer_complexes_output}
        '''

rule isoform_coverage:
    localrule: True
    input:
        aggregated=lambda wcs: (f"{wcs.hugo_name}/interactome/aggregate/" f"{df.loc[df['protein'].str.upper() == wcs.hugo_name.upper(), 'base_ac'].iloc[0]}_aggregated.csv")
    output:
        "{hugo_name}/interactome/isoform_coverage/"\
        "{uniprot_ac}_aggregated_isoform.csv"
    shell:
        '''
        mkdir -p {wildcards.hugo_name}/interactome/isoform_coverage/
        readme={modules[interactome][isoform_coverage][readme]}
        script={modules[interactome][isoform_coverage][script]}
        cd {wildcards.hugo_name}/interactome/isoform_coverage/
        cp ../../../${{readme}} .
        cp ../../../${{script}} .
        python annotate_isoforms_digger.py \
        ../../../{input.aggregated} \
        {wildcards.uniprot_ac} \
        {wildcards.uniprot_ac}_aggregated_isoform.csv
        '''

rule hpc_atlas:
    localrule: True
    output:
        "{hugo_name}/interactome/hpc_atlas/{hugo_name}.out"
    shell:
        '''
        mkdir -p "{wildcards.hugo_name}/interactome/hpc_atlas"
        cd "{wildcards.hugo_name}/interactome/hpc_atlas"
        cp ../../../{modules[interactome][hpc_atlas][readme]} .
        ln -snf {modules[interactome][hpc_atlas][database_path]}
        grep -w "{wildcards.hugo_name}" HPC-Atlas_gene.txt > \
                "{wildcards.hugo_name}.out" ||
        echo "No entries in hpc_atlas database for "\
             "{wildcards.hugo_name} entry" > myoutput
        '''


###############################Efoldmine####################################

rule efoldmine:
    localrule: True
    output:
        "{hugo_name}/efoldmine/{uniprot_ac}.tabular"
    shell:
        '''
        mkdir -p "{wildcards.hugo_name}/efoldmine/"
        readme={modules[efoldmine][readme]}
        cd "{wildcards.hugo_name}/efoldmine/"
        cp ../../${{readme}} .
        wget https://rest.uniprot.org/uniprotkb/{wildcards.uniprot_ac}.fasta
        {modules[efoldmine][environment]} &&
        b2bTools -i {wildcards.uniprot_ac}.fasta -t $(basename {output}) -o $(basename {output}) --efoldmine
        '''


################## mutations retrieval and aggregation ######################

rule saturation_list:
    localrule: True
    output:
        "{hugo_name}/saturation_mutlist/saturation_mutlist.txt"
    params:
        ranges=lambda wcs: df.loc[df['protein'] == wcs.hugo_name, 'trimmed'].tolist(),
        uniprot_ac=lambda wcs: df.loc[df['protein'] == wcs.hugo_name, 'uniprot_ac'].tolist()[0]
    run:
        module_dir = os.path.join(wildcards.hugo_name, 'saturation_mutlist')

        shutil.copy(modules['saturation_mutlist_generation']['py'], module_dir)
        shutil.copy(modules['saturation_mutlist_generation']['sh'], module_dir)
        shutil.copy(modules['saturation_mutlist_generation']['readme'], module_dir)
        ranges = params.ranges[0]
        for r in ranges:
            shell(f"cd {module_dir} && "
                  f"bash do.sh {params.uniprot_ac} {r}")
        shell(f"cd {module_dir} && "
              f"cat saturation_mutlist_* > saturation_mutlist.txt")

rule cancermuts:
    localrule: True
    input:
        saturation_mutlist=lambda wcs: f"{wcs.hugo_name}/saturation_mutlist/saturation_mutlist.txt" if modules['mutations_aggregation']['cancermuts']['saturation'] else [],
    output:
        f"{modules['mutations_aggregation']['cancermuts']['folder_name']}"+
        "{hugo_name}/metatable_pancancer_{hugo_name}.csv"
    resources:
        elm_connections=modules['mutations_aggregation']\
                            ['cancermuts']\
                            ['ELM_connections_per_run']
    retries:
        3
    run:
        input_files=[]

    # check the presence of external mutation lists and
    # copy them inside the protein folder

        for f in os.listdir('.'):
            filepath = os.path.join(".", f)
            if os.path.isfile(filepath):
                if (f.startswith(wildcards.hugo_name) or\
                   f.startswith(wildcards.hugo_name.lower())) and\
                   f.endswith(".txt"):
                    shell("mkdir -p {wildcards.hugo_name}/"\
                                    "external_mutation_lists/")
                    shutil.copy(f,f'{wildcards.hugo_name}/'\
                                  f'external_mutation_lists/{f}')
                    input_files.append(f)

        path=modules['mutations_aggregation']['cancermuts']['folder_name']+\
                    str(wildcards.hugo_name)

        if input.saturation_mutlist:
            shutil.copy(input.saturation_mutlist, path)


         ################ mutation list from external sources ###############

        # write the cancermuts input file in which the mutations
        # have been converted in one letter code
        # check for external mutation lists
        if input_files:
            for i in input_files:
                df_external = pd.read_csv(i, header=None)
                df_external['mutations'] = df_external[0].apply(lambda x: \
                f"p.{IUPACData.protein_letters_1to3.get(x[0])}"\
                f"{x[1:-1]}{IUPACData.protein_letters_1to3.get(x[-1])}")
                df_external=df_external.rename(columns={"mutations":"site",
                                                        0:"name"})
                df_external["type"]="mutation"
                df_external["function"]=""
                df_external["reference"]=""
                output_file=i.split(".")[0]
                df_external.to_csv(f'{path}/{output_file}_input.csv',
                                   sep=";",
                                   index=False)


        # copy the metatable plotting script in the folder

        shell("cp mavisp_templates/GENE_NAME/cancermuts_metatable/plot.py {path}/")

        #### run cancermuts depending on the input files availability ###
        env = modules["mutations_aggregation"]["cancermuts"]["source"]
        hgvs_config = modules["mutations_aggregation"]["cancermuts"].get("local_uta_seqrepo", {})
        if hgvs_config.get("enabled", False):
            hgvs_env = (f'export SEQREPO_VERSION="{hgvs_config["seqrepo_version"]}" && '
                        f'export HGVS_SEQREPO_DIR="{hgvs_config["hgvs_seqrepo_dir"]}" && '
                        f'export UTA_VERSION="{hgvs_config["uta_version"]}" && '
                        f'export UTA_PORT="{hgvs_config["uta_port"]}" && '
                        f'export UTA_DB_URL="{hgvs_config["uta_db_url"]}" && ')
        else:
            hgvs_env = ""

        row = df.loc[df["protein"].str.upper() == wildcards.hugo_name.upper()].iloc[0]
        uniprot_id = row["uniprot_id"]
        uniprot_ac = row["requested_uniprot_ac"] if row["explicit_isoform"] else row["uniprot_ac"]
        base_id = row["base_id"]
        explicit_isoform = row["explicit_isoform"]
        ref_seq = row["ref_seq"]
        enst_id = row.get("enst_id", None)
        if pd.isna(enst_id):
            enst_option = ""
        else:
            enst_option = f"--enst_id {enst_id}"
        
        if explicit_isoform:
            protein_id = base_id
            isoform_option = f"--isoform {uniprot_ac}"
        else:
            protein_id = wildcards.hugo_name
            isoform_option = ""

        if pd.isna(ref_seq) or ref_seq == '':
            clinvar_option = ''
        else:
            clinvar_option = f'-r {ref_seq}'

        script = os.path.abspath(modules["mutations_aggregation"]\
                                        ["cancermuts"]\
                                        ["script_pancancer"])

        cancermuts_readme = modules["mutations_aggregation"]\
                                 ["cancermuts"]\
                                 ["readme"]

        cancermuts_input_script = modules["mutations_aggregation"]\
                                         ["cancermuts"]\
                                         ["script_inputs"]

        shell("cp {script}\
                  {cancermuts_readme}\
                  {cancermuts_input_script} {path}")

        if input.saturation_mutlist:
            saturation_csv = os.path.splitext(os.path.basename(input.saturation_mutlist))[0] + ".csv"


            shell("cd {path}/ &&"\
                  "python input_csv.py $(basename {input.saturation_mutlist}) && "\
                  "set +eu && . {env} && set -eu && "\
                  "mv input.csv {saturation_csv} && "\
                  "{hgvs_env}"\
                  "python {script} -p {protein_id}\
                                               -i {uniprot_id} \
                                               -a {uniprot_ac} \
                                                  {isoform_option} \
                                                  {clinvar_option} \
                                                  {enst_option} \
                                               -e {saturation_csv}")
        else:
            # pancancer_others
            if input_files:
                external_mutation_list=[]
                for mutlist in input_files:
                    final_mutlist=mutlist.split(".")[0]+"_input.csv"
                    external_mutation_list.append(final_mutlist)
                external_mutation_list=" ".join(external_mutation_list)
                shell("cd {path} &&"\
                      " set +eu && . {env} &&"\
                      "{hgvs_env}"\
                      " set -eu && python {script} -p {protein_id}\
                                                   -i {uniprot_id} \
                                                   -a {uniprot_ac} \
                                                      {isoform_option} \
                                                      {clinvar_option} \
                                                      {enst_option} \
                                                   -e {external_mutation_list}")
            # pancancer
            else:
                shell("cd {path} &&"\
                      " set +eu && . {env} &&"\
                      "{hgvs_env}"\
                      " set -eu && python {script} -p {protein_id} \
                                                   -i {uniprot_id} \
                                                      {isoform_option} \
                                                      {clinvar_option} \
                                                      {enst_option} \
                                                   -a {uniprot_ac}")
    #

        # rename explicit-isoform outputs to match Snakemake hugo_name
        if explicit_isoform:

            generated_metatable = f"{path}/metatable_pancancer_{base_id}.csv"
            expected_metatable = f"{path}/metatable_pancancer_{wildcards.hugo_name}.csv"

            if os.path.exists(generated_metatable):
                os.rename(generated_metatable, expected_metatable)

            generated_plot = f"{path}/plot_metatable_pancancer_{base_id}.pdf"
            expected_plot = f"{path}/plot_metatable_pancancer_{wildcards.hugo_name}.pdf"

            if os.path.exists(generated_plot):
                os.rename(generated_plot, expected_plot)

################ Mutlists generation and protein annotations ################

rule mutlist:
    localrule: True
    input:
        "{hugo_name}/structure_selection/original_model/",
        f"{modules['mutations_aggregation']['cancermuts']['folder_name']}"+
        "{hugo_name}"+"/metatable_pancancer_{hugo_name}.csv"
    output:
        folder=directory("{hugo_name}/cancermuts"),
        current="{hugo_name}/cancermuts_current_mutlist.txt"
    run:
        # list with the ranges of the trimmed models to
        # obtain from the AF model
        resrange = df.loc[df['protein'] == wildcards.hugo_name,\
                                            'trimmed'].iloc[0]
        uniprot_ac = df.loc[df['protein'] == wildcards.hugo_name,\
                                        'uniprot_ac'].iloc[0]

        # list with the ranges expressed like start:end
        col_resrange=[ re.sub('-', ':', i) for i in resrange ]

        # create a list with as many uniprot_ac as
        # many trimmed models we have
        uniprot_list=[]
        for i in col_resrange:
            uniprot_list.append(uniprot_ac)

        # create a list with the trimmed models expressed as
        # uniprot_ac_start-end.pdb
        protein_list = []
        for i,l in zip(uniprot_list,resrange):
            protein_list.append(i+"_"+l+".pdb")

        pdbs = " ".join(protein_list) # put all the models in one
                                        # string separeted with a space

        ren  = " ".join(col_resrange) # put all the ranges in one
                                        # string separeted with a space

        # path with the trimmed models
        trimmed_pdb_path = f"../structure_selection/"\
                            f"original_model/"
        script = modules['mutlist_generation']['script']
        readme = modules['mutlist_generation']['readme']
        metatable = os.path.abspath(input[1])
        date = datetime.fromtimestamp(os.path.getmtime(metatable)).strftime("%d%m%Y")
        shell("set +u && "\
                "{config[modules][mutations_aggregation][mutlist][source]} && "\
                "set -u && "\
                "mkdir -p {output.folder} &&"\
                " cd {output.folder} &&"\
                " cp ../../{input[0]}/*.pdb . &&"\
                " cp ../../{script} . &&"\
                " cp ../../{readme} . &&"\
                " python get_mutlists.py -m {metatable}"\
                                " -d {ren} -D {date}"\
                                " -M"\
                                " -R"\
                                " -H"\
                                " -p {pdbs}")

        ######### move the cancermuts file in the correct path ###########

        path = modules['mutations_aggregation']['cancermuts']['folder_name']


        external_mutlist = f"{wildcards.hugo_name}/"\
                            f"external_mutation_lists"

        research_field  = df.loc[df['protein'] == wildcards.hugo_name,\
                                                'research_field'].iloc[0]

        if os.path.exists(external_mutlist):
            cancermode="pancancer_others"
        else:
            cancermode="pancancer_saturation"

        final_path = f"{path}/{research_field}/{wildcards.hugo_name.lower()}/"\
                        f"{cancermode}/{date}"

        acc_files = 'variants_to_check.csv entry_not_found.csv inconsistency_annotations.csv aliases.yaml'

        shell("mkdir -p {final_path} &&"\
                " mv {path}/{wildcards.hugo_name}/* {final_path} &&"\
                " rm -r {path}/{wildcards.hugo_name} &&"\
                " cp "\
                "{final_path}/metatable_pancancer_{wildcards.hugo_name}.csv\
                {wildcards.hugo_name}/cancermuts ; "\
                f" for f in {acc_files} ; do"\
                " if [ -f {final_path}/$f ] ; then"\
                " cp "\
                f"{final_path}/$f "\
                "{wildcards.hugo_name}/cancermuts ;"\
                " fi ; "\
                " done ")
                
        current_list = Path(output.folder) / f"mutlist_{date}.txt"
        if not current_list.is_file():
            raise FileNotFoundError(f"get_mutlists.py did not create {current_list}")
        Path(output.current).write_text(current_list.name + "\n")


rule domains:
    localrule: True
    input:
        "{hugo_name}/cancermuts/"
    output:
        "{hugo_name}/structure_selection/domain_annotations/"
        "domains_mutlist.csv",
        "{hugo_name}/structure_selection/domain_annotations/"
        "summary.csv",
        "{hugo_name}/structure_selection/domain_annotations/"
        "results.csv"
    run:
        uniprot_ac = df.loc[df['protein'] == wildcards.hugo_name,\
                                                'uniprot_ac'].iloc[0]

        # save in mutlist string the mutation_list with the cancermuts
        # date obtained in the mutlist rule
        mutlist = ""
        pattern = "mutlist_\d{8}\.txt"
        script      = modules['domain_annotations']['script']
        script_ted  = modules['domain_annotations']['script_ted']
        readme      = modules['domain_annotations']['readme']
        for filename in os.listdir(str(input)):
            if re.match(pattern,filename):
                mutlist = filename

        # run the domain module (canonical workflow only)

        shell("""mkdir -p {wildcards.hugo_name}/structure_selection/domain_annotations/ 
                cd {wildcards.hugo_name}/structure_selection/domain_annotations/
                cp ../../../{script} .
                cp ../../../{script_ted} .
                cp ../../../{readme} .
                ln -snf ../../cancermuts/{mutlist} mutlist.txt
                python ../../../{script} -u {uniprot_ac} -m mutlist.txt
                python ../../../{script_ted} -id {uniprot_ac}""")

rule netphos:
     localrule: True
     output:
         "{hugo_name}/netphos/netphos.out"
     run:
        uniprot_ac = df.loc[df['protein'] == wildcards.hugo_name,\
                                             'uniprot_ac'].iloc[0]
        path=f"{wildcards.hugo_name}/netphos"
        readme=modules['netphos']
        shell("mkdir -p {path} && cd {path} &&"\
              " cp ../../{readme} . &&"\
              " wget https://rest.uniprot.org/uniprotkb/"\
              "{uniprot_ac}.fasta &&"\
              " netphos {uniprot_ac}.fasta > netphos.out")

rule denovo_phospho:
    localrule: True
    input:
        cancermuts_dir="{hugo_name}/cancermuts/"
    output:
        "{hugo_name}/denovo_phospho/results/aggregated_filtered_output.csv",
    threads:
        workflow.cores
    params:
        uniprot_ac = lambda wcs: df.loc[df['protein'] == wcs.hugo_name,
                                           'uniprot_ac'].iloc[0]

    run:

        # save in the mutlist string the mutation_list with the cancermuts
        # date
        pattern = "mutlist_\d{8}\.txt"
        outdir = os.path.dirname(os.path.dirname(output[0]))

        fnames = [f for f in os.listdir(input.cancermuts_dir) if re.match(pattern, f)]
        assert len(fnames) == 1
        mutation_fname = fnames[0]

        shutil.copy(f"{input.cancermuts_dir}/{mutation_fname}", outdir)
        shutil.copy(modules['denovo_phospho']['snakefile'], outdir)
        shutil.copy(modules['denovo_phospho']['readme'], outdir)
        urllib.request.urlretrieve(f"https://rest.uniprot.org/uniprotkb/{params.uniprot_ac}.fasta",
                                   f"{outdir}/{params.uniprot_ac}.fasta")

        dnp_config = {'mutlist'    : os.path.basename(mutation_fname),
                     'fasta_file' : f"{params.uniprot_ac}.fasta",
                     'output_directory' : 'results'}

        with open(f"{outdir}/config.yaml", 'w') as fh:
            yaml.dump(dnp_config, fh, default_flow_style=False)

        shell("cd {outdir} && snakemake -c {threads} --rerun-incomplete")

rule phosphorylation_stability:
    localrule: True
    input:
        data=lambda wcs: f"{mutatex_path}/" +\
                         f"{df.loc[df['protein'] == wcs.hugo_name, 'research_field'].iloc[0]}/{wcs.hugo_name.lower()}/" +\
                         f"{binding_state_for(wcs.hugo_name)}/stability/mutatex_runs/{wcs.structure_source}_" +\
                         f"{wcs.resrange}/model_" +\
                         f"{df.loc[df['protein'] == wcs.hugo_name, 'model'].iloc[0]}/saturation/" +\
                         f"{df.loc[df['protein'] == wcs.hugo_name, 'uniprot_ac'].iloc[0]}_scan/results/mutation_ddgs/final_averages/",
        pdb=lambda wcs: f"{mutatex_path}/" +\
                        f"{df.loc[df['protein'] == wcs.hugo_name, 'research_field'].iloc[0]}/{wcs.hugo_name.lower()}/" +\
                        f"{binding_state_for(wcs.hugo_name)}/stability/mutatex_runs/{wcs.structure_source}_" +\
                        f"{wcs.resrange}/model_" +\
                        f"{df.loc[df['protein'] == wcs.hugo_name, 'model'].iloc[0]}/saturation/" +\
                        f"{df.loc[df['protein'] == wcs.hugo_name, 'uniprot_ac'].iloc[0]}_scan/" +\
                        f"{df.loc[df['protein'] == wcs.hugo_name, 'uniprot_ac'].iloc[0]}_trimmed_model0_checked.pdb",
        mutlist_dir="{hugo_name}/cancermuts/"
    output:
        summary="{hugo_name}/phosphorylation/{structure_source}_{resrange}/mutatex/summary_stability.txt",
    run:
        mutlist = ""
        pattern = "mutlist_mutatex_P_\d{8}\.txt"
        for filename in os.listdir(input.mutlist_dir):
            if re.match(pattern,filename):
                mutlist = filename

        outdir = os.path.dirname(output.summary)
        shutil.copy(f"{input.mutlist_dir}/{mutlist}", f"{outdir}")
        shutil.copy(modules['mutations_aggregation']['phosphorylation']['mutatex']['readme'], outdir)
        shutil.copy(modules['mutations_aggregation']['phosphorylation']['mutatex']['script'], outdir)
        shutil.copy(modules['mutations_aggregation']['phosphorylation']['mutatex']['mutlist'], outdir)
        if os.path.islink(f"{outdir}/final_averages") or os.path.exists(f"{outdir}/final_averages"):
            os.remove(f"{outdir}/final_averages")
        os.symlink(os.path.abspath(input.data), f"{outdir}/final_averages")
        if os.path.islink(f"{outdir}/{os.path.basename(input.pdb)}") or os.path.exists(f"{outdir}/{os.path.basename(input.pdb)}"):
            os.remove(f"{outdir}/{os.path.basename(input.pdb)}")
        os.symlink(os.path.abspath(input.pdb),  f"{outdir}/{os.path.basename(input.pdb)}")

        shell(f"""cd {outdir} &&\
                  bash run_ddgs.sh {os.path.basename(input.pdb)} {mutlist}
               """)

rule naccess_sas:
    localrule: True
    output:
        rsa="{hugo_name}/sas/{structure_source}_{resrange}/naccess/{uniprot_ac}.rsa",
        readme="{hugo_name}/sas/{structure_source}_{resrange}/naccess/{uniprot_ac}.readme.txt"
    params:
        binding_state = lambda w: binding_state_for(w.hugo_name)
    input:
        readme_template=modules["mutations_aggregation"]["phosphorylation"]["naccess"]["readme"],
        models=lambda wcs: [] if mutatex_path else [f"{wcs.hugo_name}/structure_selection/original_model"],
        foldx_pdb=lambda wcs: [] if not mutatex_path else [f"{mutatex_path}/" +\
                        f"{df.loc[df['protein'] == wcs.hugo_name, 'research_field'].iloc[0]}/{wcs.hugo_name.lower()}/" +\
                        f"{binding_state_for(wcs.hugo_name)}/stability/mutatex_runs/{wcs.structure_source}_{wcs.resrange}/model_" +\
                        f"{df.loc[df['protein'] == wcs.hugo_name, 'model'].iloc[0]}/saturation/" +\
                        f"{df.loc[df['protein'] == wcs.hugo_name, 'uniprot_ac'].iloc[0]}_scan/" +\
                        f"{df.loc[df['protein'] == wcs.hugo_name, 'uniprot_ac'].iloc[0]}_trimmed_model0_checked.pdb"]
    run:
        if input.foldx_pdb:
            pdb = Path(input.foldx_pdb[0])
            source = "FoldX-prepared PDB from the MutateX repository"
        else:
            pdb = Path(input.models[0]) / f"{wildcards.uniprot_ac}_{wildcards.resrange}.pdb"
            source = "Trimmed input_pdb"
        rsa = Path(output.rsa)
        outdir = rsa.parent
        outdir.mkdir(parents=True, exist_ok=True)
        pdb_name = rsa.with_suffix(".pdb").name
        shutil.copy(pdb, outdir / pdb_name)
        shell("cd {outdir:q} && naccess {pdb_name:q}")
        template = Path(input.readme_template).read_text().rstrip()
        Path(output.readme).write_text(
            f"{template}\n\n"
            f"Structure source: {source}\n"
            f"Input PDB: {pdb}\n"
            f"NACCESS input file: {pdb_name}\n"
        )



######################### Mutations classifiers #############################

rule demask_config:
    localrule: True
    output:
        "{hugo_name}/demask/config.ini"
    run:
        # Demask: Create the cofig.ini file
        uniprot_ac = df.loc[df['protein'] == wildcards.hugo_name,\
                                             'uniprot_ac'].iloc[0]
        readme = modules['mutations_classifier']['demask']['readme']
        script = modules['mutations_classifier']['demask']['script']
        config = configparser.ConfigParser()
        config.add_section('demask')
        config.set('demask', 'blastp', modules['mutations_classifier']\
                                              ['demask']\
                                              ['blastp_path'])
        config.set('demask', 'db', modules['mutations_classifier']\
                                          ['demask']\
                                          ['database_path'])
        if not os.path.exists(f"{wildcards.hugo_name}/demask"):
            os.mkdir(f"{wildcards.hugo_name}/demask")
        shell("cp {readme} {wildcards.hugo_name}/demask && "\
              "cp {script} {wildcards.hugo_name}/demask")

        with open(os.path.join(wildcards.hugo_name, "demask",
                                              "config.ini"), "w") as f:
            config.write(f)

rule demask_homologs:
    localrule: True
    input:
        "{hugo_name}/demask/config.ini"
    output:
        "{hugo_name}/demask/myquery_homologs.a2m"
    params:
        n_threads = 4,
        uniprot_ac = lambda wcs: df.loc[df['protein'] == wcs.hugo_name,
                                           'uniprot_ac'].iloc[0]

    shell:
        """
        cd {wildcards.hugo_name}/demask
        wget https://rest.uniprot.org/uniprotkb/{params.uniprot_ac}.fasta
        set +eu
        source {config[modules][mutations_classifier][demask][source]}
        python3 -m demask.homologs \
        -s {params.uniprot_ac}.fasta \
        -o myquery_homologs.a2m \
        -c config.ini \
        -t {params.n_threads}\
        """

rule demask_prediction:
    localrule: True
    input:
        "{hugo_name}/demask/myquery_homologs.a2m"
    output:
        "{hugo_name}/demask/myquery_predictions.txt"
    params:
        n_threads = 4,
        uniprot_ac = lambda wcs: df.loc[df['protein'] == wcs.hugo_name,
                                           'uniprot_ac'].iloc[0]

    shell:
        """
        cd {wildcards.hugo_name}/demask
        wget https://rest.uniprot.org/uniprotkb/{params.uniprot_ac}.fasta
        set +eu
        source {config[modules][mutations_classifier][demask][source]}
        python3 -m demask.predict \
        -i myquery_homologs.a2m \
        -o myquery_predictions.txt
        """

rule alphamissense:
    localrule: True
    input:
        cancermuts = "{hugo_name}/cancermuts"
    output:
        "{hugo_name}/alphamissense/am.tsv.gz"
    params:
        uniprot_ac = lambda wcs: df.loc[df['protein'] == wcs.hugo_name,
                                           'uniprot_ac'].iloc[0]
    run:
        aliases_path = os.path.join(input.cancermuts, "aliases.yaml")
        with open(aliases_path) as fh:
            aliases = yaml.safe_load(fh)
        enst = aliases.get("ensembl_transcript_id", "")

        shell("""
            cd $(dirname {output:q})
            cp ../../{config[modules][mutations_classifier][alphamissense][readme]} .
            cp ../../{config[modules][mutations_classifier][alphamissense][script]} .
            bash do.sh {params.uniprot_ac:q} {enst:q}
        """)


############################## Calculations #################################
rule stability_refresh:
    localrule: True
    output:
        temp(".mavisp/stability-refresh/{method,rasp|thermompnn|rosetta}/{research_field}/"
             "{hugo_name}/{binding_state}/{structure_source}_{resrange}/{model}/{uniprot_ac}-{signature}.ready")
    shell:
        "touch {output:q}"


rule rasp_workflow:
    input:
        models=structure_model_for_state,
        refresh=lambda wcs: stability_refresh_input(wcs, "rasp"),
    output:
        postprocessed=update(
            "{path}/{research_field}/{hugo_name}/{binding_state}/"
            "{structure_source}_{resrange}/{model}_model/"
            "output/predictions/post_processed_{uniprot_ac}_{resrange}_processed_A.csv"
        ),
    params:
        workflow_dir=lambda wcs: os.getcwd()
    threads: 4
    shell:
        """
        output_dir=$(dirname -- "$(dirname -- "$(dirname -- {output.postprocessed:q})")")
        pdb_name="{wildcards.uniprot_ac}_{wildcards.resrange}.pdb"
        {stability_reuse_guard}
        prepare_stability_run {input.models:q}/"$pdb_name" "$output_dir/$pdb_name" {output.postprocessed:q}
        cp {config[modules][rasp][readme]} "$output_dir/"
        processed_pdb=$(echo "$pdb_name" | sed 's/\.pdb$/_processed.pdb/')

        cd "$output_dir"

        # Step 1: Add chain if missing
        add_chain() {{
            awk -v chain="A" '{{
                if ($0 ~ /^ATOM/ || $0 ~ /^HETATM/) {{
                    if (substr($0, 22, 1) == " ") {{
                        print substr($0, 1, 21) chain substr($0, 23);
                    }} else {{
                        print $0;
                    }}
                }} else {{
                    print $0;
                }}
            }}' "$pdb_name" > tmp_chain.pdb
        }}

        # Step 2: Remove solvent and hydrogen
        remove_solvent_and_hydrogen() {{
            pdb_element tmp_chain.pdb | pdb_delelem -H > tmp_noH.pdb
        }}

        # Step 3: Fix amino acid names
        fix_amino_acid_names() {{
            sed -E 's/HIE/HIS/g; s/HID/HIS/g; s/HIP/HIS/g; s/LYN/LYS/g; s/ASH/ASP/g; s/GLH/GLU/g; s/CYX/CYS/g' tmp_noH.pdb > tmp_fixed_names.pdb
        }}

        # Step 4: Remove ending lines
        remove_end_lines() {{
            awk '/^(ATOM|HETATM)/' tmp_fixed_names.pdb > tmp_no_end_lines.pdb
        }}

        # Step 5: Pad the file
        pad_file() {{
            sed -E 's/.{{1,79}}$/&                                                                            /' tmp_no_end_lines.pdb | cut -c1-80 > "$processed_pdb"
        }}

        # Execute workflow
        add_chain "$pdb_name"
        remove_solvent_and_hydrogen
        fix_amino_acid_names
        remove_end_lines
        pad_file "$processed_pdb"

        # Clean up
        rm tmp_chain.pdb tmp_noH.pdb tmp_fixed_names.pdb tmp_no_end_lines.pdb

        # Activate conda environment
        set +u; source {config[modules][rasp][conda_activation]}
        conda activate {config[modules][rasp][rasp_conda_env]}; set -u
        export PATH="{config[modules][rasp][rasp_conda_env]}/bin:$PATH"

        # Run RaSP workflow
        RaSP_workflow -i $processed_pdb \
                      -r cuda \
                      -p /usr/local/envs/RaSP_workflow/RaSP_workflow/src/ \
                      -o . \
                      -n {threads} \
                      -c A
        RaSP_postprocess -i "output/predictions/cavity_pred_{wildcards.uniprot_ac}_{wildcards.resrange}_processed_A.csv"
        cd {params.workflow_dir:q}
        finish_stability_run {output.postprocessed:q}
        """

rule thermompnn:
    input:
        models=structure_model_for_state,
        refresh=lambda wcs: stability_refresh_input(wcs, "thermompnn"),
    output:
        raw=update(
            "{path,.*}thermoMPNN_data/{research_field}/{hugo_name}/{binding_state}/"
            "{structure_source}_{resrange}/{model}_model/"
            "ThermoMPNN_inference_{uniprot_ac}_{resrange}.csv"
        ),
        postprocessed=update(
            "{path,.*}thermoMPNN_data/{research_field}/{hugo_name}/{binding_state}/"
            "{structure_source}_{resrange}/{model}_model/"
            "ThermoMPNN_inference_{uniprot_ac}_{resrange}_postprocessed.csv"
        ),
    params:
        workflow_dir=lambda wcs: os.getcwd()
    shell:
        """
        output_dir=$(dirname "{output.raw}")

        pdb_name="{wildcards.uniprot_ac}_{wildcards.resrange}.pdb"
        {stability_reuse_guard}
        prepare_stability_run {input.models:q}/"$pdb_name" "$output_dir/$pdb_name" {output.raw:q} {output.postprocessed:q}
        cp {config[modules][thermompnn][template_folder]}/readme.txt "$output_dir/"
        cp {config[modules][thermompnn][template_folder]}/custom_inference_standalone.py "$output_dir/"


        cd "$output_dir"

        offset=$(echo "{wildcards.resrange}" | cut -d'-' -f1)

        set +u; source {config[modules][thermompnn][conda_activation]}
        conda activate {config[modules][thermompnn][thermompnn_conda_env]}; set -u

        "{config[modules][thermompnn][thermompnn_conda_env]}/bin/python" custom_inference_standalone.py --pdb "$pdb_name" \
                                            --chain A \
                                            --thermompnn-dir {config[modules][thermompnn][thermompnn_install_dir]} \
                                            --offset "$offset" \
                                            --output "$(basename "{output.raw}")" \
                                            --postprocess-output "$(basename "{output.postprocessed}")"
        cd {params.workflow_dir:q}
        finish_stability_run {output.raw:q} {output.postprocessed:q}
        """


rule rosetta_relax:
    localrule: True
    input:
        models=structure_model_for_state,
        refresh=lambda wcs: stability_refresh_input(wcs, "rosetta"),
    output:
        relaxed=update("{path}/{research_field}/{hugo_name}/{binding_state}/{structure_source}_{resrange}/{model}_model/"\
        "ref2015_cartesian2020/relax/relax_{uniprot_ac}_{resrange}_0001.pdb")
    params:
        workflow_dir=lambda wcs: os.getcwd(),
        rosetta_module = modules['rosetta_relax']['rosetta_module'],
        mpi = modules['rosetta_relax']['rosettampi_yaml'],
        readme = modules['rosetta_relax']['readme'],
        yaml = modules['rosetta_relax']['relax_yaml']
    shell:
        """
        output_dir=$(dirname -- "$(dirname -- {output.relaxed:q})")
        pdb_name="{wildcards.uniprot_ac}_{wildcards.resrange}.pdb"
        {stability_reuse_guard}
        prepare_stability_run {input.models:q}/"$pdb_name" "$output_dir/$pdb_name" {output.relaxed:q}

        set +u; source {config[modules][rosetta_relax][rosetta_env]}; set -u
        cd "$output_dir"
        cp {params.mpi} . && \
        cp {params.readme} . && \
        cp {params.yaml} . && \
        rosetta_ddg_run -p {wildcards.uniprot_ac}_{wildcards.resrange}.pdb \
                        -cr {params.yaml} \
                        -n 1 \
                        -r {params.rosetta_module}\
                        -cs {params.mpi}
        cd {params.workflow_dir:q}
        finish_stability_run {output.relaxed:q}
        """

'''
        expand("{hugo_name}/long_range/"\
               "allosigma2/"\
               "{uniprot_ac}_{resrange}/"\
               "4.allosigma_filtering/"\
               "cmpsn_all.csv",
               zip, hugo_name = df_exploded['protein'],
                                            uniprot_ac = \
                                            df_exploded['uniprot_ac'],
                                            resrange = \
                                            df_exploded['trimmed']),

rule allosigma_1:
    output:
        directory("{hugo_name}/long_range/allosigma2/"\
                  "{uniprot_ac}_{resrange}/1.allosteric_signalling_map/")
    run:
        # 1.allosigma_signalling_map

        allosigma_file=df.loc[df['protein']==wildcards.hugo_name,\
                                             'allosigma_file'].iloc[0]

        # prepare the allosigma runs

        readme = modules["allosigma"]["allosigma1"]["readme"]

        shell("mkdir -p {output}/ && \
              cp {readme} {output} && \
              cp {allosigma_file} {output}")

rule allosigma_2_3:
    input:
        directory("{hugo_name}/cancermuts"),
        directory("{hugo_name}/long_range/allosigma2/"\
                  "{uniprot_ac}_{resrange}/1.allosteric_signalling_map/"),


    output:
        "{hugo_name}/long_range/allosigma2/{uniprot_ac}_{resrange}/"\
        "2.allosigma_classify/allosigma_mut.txt",
        "{hugo_name}/long_range/allosigma2/{uniprot_ac}_{resrange}/"\
        "3.allosigma_heatmap/all/up_mutations.tsv",
        "{hugo_name}/long_range/allosigma2/{uniprot_ac}_{resrange}/"\
        "3.allosigma_heatmap/all/down_mutations.tsv",
    run:

        output_dest="/".join(input[1].split("/")[:-1])+\
                    "/2.allosigma_classify"

        readme_2 = modules["allosigma"]["allosigma2"]["readme"]
        readme_3 = modules["allosigma"]["allosigma3"]["readme"]

        output_dest2="/".join(input[1].split("/")[:-1])+\
                     "/3.allosigma_heatmap/all"
        allosigma_file=df.loc[df['protein']==wildcards.hugo_name,\
                                 'allosigma_file'].iloc[0]

        date=""
        directory=os.getcwd()
        for filename in os.listdir(input[0]):
            match=re.search(r'(_\d{8}\.)',filename)
            if match!= None:
                date=match.group()[1:-1]

        classify=modules['allosigma']['allosigma2']['script']
        aminoacids=modules['allosigma']['allosigma1']['aminoacids']
        heatmap=modules['allosigma']['allosigma3']['script']

        shell("mkdir -p {output_dest} && \
               mkdir -p {output_dest2} && \
               cp {heatmap} {output_dest2} && \
               cp {readme_2} {output_dest} && \
               cp {readme_3} {output_dest2} && \
               cp {input[0]}/mutlist_{date}.txt {output_dest}/muts.dat && \
               cp {classify} {output_dest} && cp {aminoacids} {output_dest}")

        shell("cd {output_dest} &&  \
              ./allosigma-classify \
              -o {directory}/{output[0]} \
              -c 5 muts.dat aminoacids.dat &&"\
              " cd ../../../../../{output_dest2} && "\
              "./allosigma-heatmap -x 10 \
                                   -y 40  \
                                   -f 6  \
                                   ../../1.allosteric_signalling_map/"\
                                 "{allosigma_file}  {directory}/{output[0]}")
        # to add a checking step for the presence of the heatmaps-->
        # no heatmaps if the ziop file is thre wrong one

rule allosigma4:
    input:
        directory("{hugo_name}/structure_selection/original_model/"),
        "{hugo_name}/long_range/allosigma2/{uniprot_ac}_{resrange}/"\
        "3.allosigma_heatmap/all/up_mutations.tsv",
        "{hugo_name}/long_range/allosigma2/{uniprot_ac}_{resrange}/"\
        "3.allosigma_heatmap/all/down_mutations.tsv",

    output:
        "{hugo_name}/long_range/allosigma2/{uniprot_ac}_{resrange}/"\
        "4.allosigma_filtering/cmpsn_all.csv"
    run:
        output_dest4 = "/".join(str(output).split("/")[:-1])
        directory = os.getcwd()
        filtering = modules['allosigma']['allosigma4']['script']
        readme = modules['allosigma']['allosigma4']['readme']

        # 4.allosigma.filtering
        shell("mkdir -p {output_dest4} && \
               cp {filtering} {output_dest4} &&\
               cp {readme} {output_dest4} && \
               cp {input[0]}/{wildcards.uniprot_ac}_{wildcards.resrange}.pdb\
                {output_dest4} && cd {output_dest4} && "\
              "cp {directory}/{input[1]} {directory}/{input[2]} . && "\
              "touch {directory}/{output} && "\
              "./allosigma-filtering -s "\
              "{wildcards.uniprot_ac}_{wildcards.resrange}.pdb \
              -i up_mutations.tsv -t 2 -d 8 -a 20 && "\
              "./allosigma-filtering -s "\
              "{wildcards.uniprot_ac}_{wildcards.resrange}.pdb \
              -i down_mutations.tsv -t 2 -d 8 -a 20")
'''

def metadata_pdb_id(row):
    if row.structure_source == "AlphaFill" and row.model in {"v4", "v6"}:
        return "AFDB"
    if row.structure_source in {"PDB", "Mod", "AlphaFill"}:
        return row.model
    return ""


rule metadata:
    localrule: True
    input:
        directory("{hugo_name}/cancermuts")
    output:
        metadata  = "{hugo_name}/metadata/metadata.yaml",
        importing = "{hugo_name}/metadata/importing.yaml"
    params:
        # Track repository changes so the recorded FoldX version is refreshed.
        mutatex_repository = mutatex_path or "",
        pdb_id = lambda w: metadata_pdb_id(df.loc[df['protein'] == w.hugo_name].iloc[0]),
        binding_state = lambda w: binding_state_for(w.hugo_name)
    run:
        gene    = wildcards.hugo_name
        meta_dir = os.path.dirname(output.metadata)
        os.makedirs(meta_dir, exist_ok=True)

        # ---- write metadata.yaml ----

        uniprot_ac       = df.loc[df['protein'] == gene, 'uniprot_ac'].iloc[0]
        refseq_id        = df.loc[df['protein'] == gene, 'ref_seq'].fillna('').iloc[0]
        structure_source = df.loc[df['protein'] == gene, 'structure_source'].iloc[0]
        raw_names        = df.loc[df['protein'] == gene, 'curator_name'].iloc[0]
        raw_affils       = df.loc[df['protein'] == gene, 'affiliation'].iloc[0]

        names_list  = [n.strip() for n in raw_names.split("_")  if n.strip()]
        affils_list = [a.strip() for a in raw_affils.split("_") if a.strip()]

        if len(names_list) != len(affils_list):
            raise ValueError(f"Number of curator_name entries ({len(names_list)}) "
                             f"does not match number of affiliation entries ({len(affils_list)}).")
        curators_dict = {}
        for name, raw_a in zip(names_list, affils_list):
            person_affils = [x.strip() for x in raw_a.split(";") if x.strip()]
            curators_dict[name] = {"affiliation": person_affils}

        aliases_path = os.path.join(gene, "cancermuts", "aliases.yaml")
        with open(aliases_path) as fh:
            aliases = yaml.safe_load(fh) or {}
        ensembl_transcript_id = aliases.get("ensembl_transcript_id", "")

        metadata_dict = {
            'curators': curators_dict,
            'uniprot_ac': uniprot_ac,
            'refseq_id': refseq_id,
            'ensembl_transcript_id': ensembl_transcript_id,
            'allosigma_distance_cutoff': [5.5],
	    'allosigma_distance_mode': ['atomic_contacts'],
            'review_status': 0,
            'structure_source': structure_source,
            'linker_design': False,
            'pdb_id': params.pdb_id,
            'cofactors_in_structure': binding_state_to_cofactors(params.binding_state),
            'stability_foldx_version': fetch_foldx_version(df, gene)
        }
        with open(output.metadata, 'w') as fh:
            yaml.safe_dump(metadata_dict, fh, sort_keys=False)

        # ---- write importing.yaml ----
        project  = df.loc[df['protein'] == gene, 'research_field'].iloc[0]
        trimmed_list  = df.loc[df['protein'] == gene, 'trimmed'].iloc[0]
        starting_list = [f"{structure_source}_{part}" for part in trimmed_list]
        cancermuts_path = config["modules"]["mutations_aggregation"]["cancermuts"]["folder_name"]
        base_dir = os.path.join(cancermuts_path, project, gene.lower(), "pancancer_saturation")
        candidates = []
        for name in os.listdir(base_dir):
            path = os.path.join(base_dir, name)
            if os.path.isdir(path):
                try:
                    dt = datetime.strptime(name, "%d%m%Y")
                    candidates.append((dt, name))
                except ValueError:
                    pass
        if not candidates:
            raise ValueError(f"No valid date folders in {base_dir}")
        date = max(candidates, key=lambda x: x[0])[1]

        importing_dict = {
            'gene': gene,
            'project': project,
            'date': date,
            'cancermuts': 'pancancer',
        }
        for idx, st in enumerate(starting_list, 1):
            importing_dict[f'starting_structure{idx}'] = st

        with open(output.importing, 'w') as fh:
            yaml.safe_dump(importing_dict, fh, sort_keys=False)

def export_mutation_list(source_dir, current_list, output_dir):
    name = Path(current_list).read_text().strip()
    match = re.fullmatch(r"mutlist_([0-9]{8})\.txt", name)
    if match is None:
        raise ValueError(f"Invalid current mutation list in {current_list}: {name!r}")

    source = Path(source_dir) / name
    output_dir.mkdir(parents=True, exist_ok=True)
    destination = output_dir / f"mutations_pmid_{match[1]}.txt"

    with TemporaryDirectory(dir=output_dir.parent) as staging_dir:
        temporary = Path(staging_dir) / destination.name
        with source.open() as mutations, temporary.open("w") as staged:
            staged.write("mutation\tPMID\n")
            for line in mutations:
                staged.write(f"{line.rstrip()}\thttps://doi.org/10.1101/2022.10.22.513328\n")
        temporary.replace(destination)

    for previous in output_dir.glob("mutations_pmid_*.txt"):
        if previous != destination and re.fullmatch(r"mutations_pmid_[0-9]{8}\.txt", previous.name):
            previous.unlink(missing_ok=True)


rule collect_outputs:
    localrule: True
    input:
        phosphorylation_stability = lambda wcs: [
            f"{wcs.hugo_name}/phosphorylation/{wcs.structure_source}_{resrange}/mutatex/summary_stability.txt"
            for resrange in df.loc[df['protein'] == wcs.hugo_name, 'trimmed'].iloc[0]] if mutatex_path else [],
        sas = lambda wcs: [
            f"{wcs.hugo_name}/sas/{wcs.structure_source}_{resrange}/naccess/{wcs.uniprot_ac}.rsa"
            for resrange in df.loc[df['protein'] == wcs.hugo_name, 'trimmed'].iloc[0]],
        # Require per-range provenance to be generated. Keep these files in the
        # NACCESS output directories because MAVISp expects exactly one file in simple_mode/sas/.
        sas_readmes=lambda wcs: [
            f"{wcs.hugo_name}/sas/{wcs.structure_source}_{resrange}/naccess/{wcs.uniprot_ac}.readme.txt"
            for resrange in df.loc[df['protein'] == wcs.hugo_name, 'trimmed'].iloc[0]],
        demask=lambda wcs: f"{wcs.hugo_name}/demask/myquery_predictions.txt",
        alphamissense=lambda wcs: f"{wcs.hugo_name}/alphamissense/am.tsv.gz",
        cancermuts=lambda wcs: f"{wcs.hugo_name}/cancermuts/",
        current_mutlist=rules.mutlist.output.current,
        efoldmine=lambda wcs: f"{wcs.hugo_name}/efoldmine/{wcs.uniprot_ac}.tabular",
        structure_rasp=lambda wcs: [
            f"{rasp_path}/{wcs.research_field}/{wcs.hugo_name.lower()}/{wcs.binding_state}/"
            f"{wcs.structure_source}_{resrange}/{wcs.model}_model/"
            f"output/predictions/post_processed_{wcs.uniprot_ac}_{resrange}_processed_A.csv"
            for resrange in df.loc[df['protein']==wcs.hugo_name,'trimmed'].iloc[0]],
        structure_thermompnn=lambda wcs: [
            f"{thermompnn_path}/{wcs.research_field}/{wcs.hugo_name.lower()}/{wcs.binding_state}/"
            f"{wcs.structure_source}_{resrange}/{wcs.model}_model/"
            f"ThermoMPNN_inference_{wcs.uniprot_ac}_{resrange}_postprocessed.csv"
            for resrange in df.loc[df['protein']==wcs.hugo_name,'trimmed'].iloc[0]],
        structure_foldx5=lambda wcs: [
            f"{mutatex_path}/{wcs.research_field}/{wcs.hugo_name.lower()}/{wcs.binding_state}/stability/"
            f"mutatex_runs/{wcs.structure_source}_{resrange}/model_{wcs.model}/"
            f"saturation/{wcs.uniprot_ac}_table/energies.csv"
            for resrange in df.loc[df['protein']==wcs.hugo_name,'trimmed'].iloc[0]] if mutatex_path else [],
        structure_foldx5_std=lambda wcs: [
            f"{mutatex_path}/{wcs.research_field}/{wcs.hugo_name.lower()}/{wcs.binding_state}/stability/"
            f"mutatex_runs/{wcs.structure_source}_{resrange}/model_{wcs.model}/"
            f"saturation/{wcs.uniprot_ac}_table/energies_std.csv"
            for resrange in df.loc[df['protein']==wcs.hugo_name,'trimmed'].iloc[0]] if mutatex_path else [],
        pfam=lambda wcs: (
            [] if df.loc[df['protein'] == wcs.hugo_name, 'run_as_isoform'].iloc[0]
            else f"{wcs.hugo_name}/structure_selection/domain_annotations/summary.csv"
        ),
        ted=lambda wcs: (
            [] if df.loc[df['protein'] == wcs.hugo_name, 'run_as_isoform'].iloc[0]
            else f"{wcs.hugo_name}/structure_selection/domain_annotations/results.csv"
        ),
        alphafold=structure_model_for_state,
        metadata = lambda wcs: f"{wcs.hugo_name}/metadata/metadata.yaml"
    output:
        temp("{hugo_name}/simple_mode/collection__{research_field}__{binding_state}__{structure_source}__{resrange}__{uniprot_ac}__{model}.done")
    run:
        hn   = wildcards.hugo_name
        out  = Path(hn) / "simple_mode"
        out.mkdir(parents=True, exist_ok=True)

        meta_src = Path(input.cancermuts) / f"metatable_pancancer_{hn}.csv"
        sas_dir = out / "sas"
        sas_dir.mkdir(parents=True, exist_ok=True)
        rsa_files = sorted(input.sas,
        key=lambda p: int(Path(p).parent.parent.name.split("_", 1)[1].split("-", 1)[1]))
        first, last = rsa_files[0], rsa_files[-1]
        sasa_out = sas_dir / "sasa.rsa"
        with open(first) as fh_first:
            header = [next(fh_first) for _ in range(4)]
        res_lines = []
        for rsa in rsa_files:
            with open(rsa) as fh:
                for line in fh:
                    if line.startswith("RES "):
                        res_lines.append(line)
        res_lines.sort(key=lambda l: int(l[9:13].strip()))
        with open(last) as fh_last:
            tail = fh_last.readlines()[-4:]
        with open(sasa_out, "w") as fout:
            fout.writelines(header)
            fout.writelines(res_lines)
            fout.writelines(tail)

        phosphorylation_dir = out / "phosphorylation"
        summary_path = phosphorylation_dir / "summary_stability.txt"
        if input.phosphorylation_stability:
            phosphorylation_dir.mkdir(parents=True, exist_ok=True)
            stability_contents = []
            for fn in input.phosphorylation_stability:
                if Path(fn).stat().st_size > 0:
                    stability_contents.append(Path(fn).read_text())

            if stability_contents:
                with open(summary_path, "w") as fw:
                    fw.writelines(stability_contents)
            else:
                summary_path.unlink(missing_ok=True)
            shutil.copy(meta_src, phosphorylation_dir / "metatable.csv")
            shutil.copy(sasa_out, phosphorylation_dir / "sasa.rsa")
        else:
            for filename in ("summary_stability.txt", "sasa.rsa", "metatable.csv"):
                (phosphorylation_dir / filename).unlink(missing_ok=True)
            if phosphorylation_dir.is_dir() and not any(phosphorylation_dir.iterdir()):
                phosphorylation_dir.rmdir()

        # demask
        dem_dir = out / "demask"
        dem_dir.mkdir(parents=True, exist_ok=True)
        shutil.copy(input.demask, dem_dir / "myquery_predictions.txt")

        # alphamissense
        am_dir = out / "alphamissense"
        am_dir.mkdir(parents=True, exist_ok=True)
        shutil.copy(input.alphamissense, am_dir / "am.tsv.gz")

        # cancermuts
        cm_dir = out / "cancermuts"
        cm_dir.mkdir(parents=True, exist_ok=True)
        shutil.copy(meta_src, cm_dir / meta_src.name)

        # efoldmine
        ef_dir = out / "efoldmine"
        ef_dir.mkdir(parents=True, exist_ok=True)
        shutil.copy(input.efoldmine, ef_dir / Path(input.efoldmine).name)

        # metadata.yaml
        shutil.copy(Path(hn) / "metadata" / "metadata.yaml", out / "metadata.yaml")

        # domain annotations (not available for non-canonical isoforms)
        if input.pfam:
            pf_dir = out / "pfam"
            pf_dir.mkdir(parents=True, exist_ok=True)
            shutil.copy(input.pfam, pf_dir / "summary.csv")

        if input.ted:
            ted_dir = out / "ted"
            ted_dir.mkdir(parents=True, exist_ok=True)
            shutil.copy(input.ted, ted_dir / "results.csv")

        # alphafold
        af_dir_path = Path(input.alphafold)
        af_csv = af_dir_path / f"{wildcards.hugo_name.lower()}/{wildcards.uniprot_ac}.csv"

        if af_csv.is_file():
            af_dir = out / "alphafold"
            af_dir.mkdir(parents=True, exist_ok=True)
            shutil.copy(af_csv, af_dir / af_csv.name)

        # merge stability
        ranges = sorted(
            df.loc[df['protein'] == wildcards.hugo_name, 'trimmed'].iloc[0],
            key=lambda x: int(x.split('-', 1)[0]))
        merged_range = "_".join(ranges)
        base = out / "stability" / f"{wildcards.structure_source}_{merged_range}" / wildcards.structure_source / f"model_{wildcards.model}"

        # rasp predictions
        rasp_out = base / "rasp" / "post_processed.csv"
        (rasp_out.parent).mkdir(parents=True, exist_ok=True)
        rasp_files = sorted(Path(r) for r in input.structure_rasp)
        with open(rasp_out, "w") as fout:
            header_written = False
            for fp in rasp_files:
                lines = fp.read_text().splitlines(keepends=True)
                if not header_written:
                    fout.write(lines[0])
                    header_written = True
                fout.writelines(lines[1:])
       
        # ThermoMPNN predictions
        thermompnn_out = base / "thermompnn" / (
            f"ThermoMPNN_inference_{wildcards.uniprot_ac}_{merged_range}_postprocessed.csv")
        thermompnn_out.parent.mkdir(parents=True, exist_ok=True)

        with open(thermompnn_out, "w") as fout:
            header_written = False
            for fp in input.structure_thermompnn:
                lines = Path(fp).read_text().splitlines(keepends=True)
                if not header_written:
                    fout.write(lines[0])
                    header_written = True
                fout.writelines(lines[1:])

        # foldx5 energies
        fx_dir = base / "foldx5"

        def merge_foldx_csv(files, out_file):
            fx_files = sorted(Path(f) for f in files)

            fx_lines = []
            header = None
            for fx in fx_files:
                lines = fx.read_text().splitlines(keepends=True)
                if header is None:
                    header = lines[0]
                fx_lines.extend(lines[1:])  # drop each file's header

            fx_lines.sort(key=lambda l: int(l.split(",")[2]))

            with open(out_file, "w") as fout:
                fout.write(header)
                fout.writelines(fx_lines)

        if input.structure_foldx5:
            fx_dir.mkdir(parents=True, exist_ok=True)
            merge_foldx_csv(input.structure_foldx5, fx_dir / "energies.csv")
            merge_foldx_csv(input.structure_foldx5_std, fx_dir / "energies_std.csv")
        else:
            (fx_dir / "energies.csv").unlink(missing_ok=True)
            (fx_dir / "energies_std.csv").unlink(missing_ok=True)
            if fx_dir.is_dir() and not any(fx_dir.iterdir()):
                fx_dir.rmdir()

        # mutation_list
        export_mutation_list(input.cancermuts, input.current_mutlist, out / "mutation_list")

        # touch the done‐file
        Path(output[0]).touch()

rule collect_outputs_idps:
    localrule: True
    input:
        demask=lambda wcs: f"{wcs.hugo_name}/demask/myquery_predictions.txt",
        alphamissense=lambda wcs: f"{wcs.hugo_name}/alphamissense/am.tsv.gz",
        cancermuts=lambda wcs: f"{wcs.hugo_name}/cancermuts/",
        current_mutlist=rules.mutlist.output.current,
        efoldmine=lambda wcs: f"{wcs.hugo_name}/efoldmine/{wcs.uniprot_ac}.tabular",
        pfam=lambda wcs: (
            [] if df.loc[df['protein'] == wcs.hugo_name, 'run_as_isoform'].iloc[0]
            else f"{wcs.hugo_name}/structure_selection/domain_annotations/summary.csv"
        ),
        ted=lambda wcs: (
            [] if df.loc[df['protein'] == wcs.hugo_name, 'run_as_isoform'].iloc[0]
            else f"{wcs.hugo_name}/structure_selection/domain_annotations/results.csv"
        ),
        alphafold=structure_model_for_state,
        metadata = lambda wcs: f"{wcs.hugo_name}/metadata/metadata.yaml"
    output:
        temp("{hugo_name}/simple_mode/collection__{research_field}__{binding_state}__{structure_source}__{resrange}__{uniprot_ac}__{model}.idp.done")
    run:
        hn   = wildcards.hugo_name
        out  = Path(hn) / "simple_mode"
        out.mkdir(parents=True, exist_ok=True)

        # 6) demask
        dem_dir = out / "demask"
        dem_dir.mkdir(parents=True, exist_ok=True)
        shutil.copy(input.demask, dem_dir / "myquery_predictions.txt")

        # 7) alphamissense
        am_dir = out / "alphamissense"
        am_dir.mkdir(parents=True, exist_ok=True)
        shutil.copy(input.alphamissense, am_dir / "am.tsv.gz")

        # 8) cancermuts
        meta_src = Path(input.cancermuts) / f"metatable_pancancer_{hn}.csv"
        cm_dir = out / "cancermuts"
        cm_dir.mkdir(parents=True, exist_ok=True)
        shutil.copy(meta_src, cm_dir / meta_src.name)

        # 9) efoldmine
        ef_dir = out / "efoldmine"
        ef_dir.mkdir(parents=True, exist_ok=True)
        shutil.copy(input.efoldmine, ef_dir / Path(input.efoldmine).name)

        # 10) metadata.yaml
        shutil.copy(Path(hn) / "metadata" / "metadata.yaml", out / "metadata.yaml")

        # 11) domain annotations (not available for non-canonical isoforms)
        if input.pfam:
            pf_dir = out / "pfam"
            pf_dir.mkdir(parents=True, exist_ok=True)
            shutil.copy(input.pfam, pf_dir / "summary.csv")

        if input.ted:
            ted_dir = out / "ted"
            ted_dir.mkdir(parents=True, exist_ok=True)
            shutil.copy(input.ted, ted_dir / "results.csv")

        # 13) alphafold
        af_dir_path = Path(input.alphafold)
        af_csv = af_dir_path / f"{wildcards.hugo_name.lower()}/{wildcards.uniprot_ac}.csv"

        if af_csv.is_file():
            af_dir = out / "alphafold"
            af_dir.mkdir(parents=True, exist_ok=True)
            shutil.copy(af_csv, af_dir / af_csv.name)

        # 14) mutation_list
        export_mutation_list(input.cancermuts, input.current_mutlist, out / "mutation_list")

        # 15) touch the done‐file
        Path(output[0]).touch()
