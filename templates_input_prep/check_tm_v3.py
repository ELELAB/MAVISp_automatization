"""
Check which proteins are transmembrane (TM) proteins, using UniProt.
Optionally, also check whether mutations fall inside a TM region.

Usage:
    python check_tm.py proteins.csv
    python check_tm.py proteins.csv mutations.csv

proteins.csv  must have the columns "PROTEIN" and "UNIPROT".
mutations.csv (optional) must have the columns "protein" and "mutation"
              (e.g. PRSS2, p.Ala11Gly). The protein names must match the
              "PROTEIN" column of proteins.csv.

Output files:
    proteins_tm_check.csv   -> your proteins + tm_helices, tm_regions, is_TM, reviewed
    mutations_tm_check.csv  -> your mutations + position, in_TM_region, TM_region_hit
"""

import csv
import re
import sys
import time

import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

# ---------------------------------------------------------------
# Settings for being gentle with the UniProt server
# ---------------------------------------------------------------
DELAY_BETWEEN_REQUESTS = 1.0  # seconds to wait between two proteins
REQUEST_TIMEOUT = 30          # give up on one request after this many seconds
MAX_RETRIES = 5               # how many times to retry a failed request


def make_session():
    """Create a connection to UniProt that retries automatically.

    If UniProt answers 429 ("too many requests") or a temporary server
    error (500, 502, 503, 504), the script waits and tries again,
    waiting longer each time (2, 4, 8, 16... seconds). If UniProt says
    how long to wait (the "Retry-After" header), that time is used.
    """
    retry = Retry(
        total=MAX_RETRIES,
        backoff_factor=2,
        status_forcelist=[429, 500, 502, 503, 504],
        allowed_methods=["GET"],
        respect_retry_after_header=True,
    )
    session = requests.Session()
    session.mount("https://", HTTPAdapter(max_retries=retry))
    return session


SESSION = make_session()
CACHE = {}  # accession -> result, so the same protein is never asked twice


def get_tm_info(accession):
    """Ask UniProt about one protein.
    Returns (list of TM regions as (start, end) pairs, reviewed True/False)."""
    if accession in CACHE:
        return CACHE[accession]

    url = f"https://rest.uniprot.org/uniprotkb/{accession}.json"
    response = SESSION.get(url, timeout=REQUEST_TIMEOUT)
    response.raise_for_status()  # stops here if the ID doesn't exist
    data = response.json()
    time.sleep(DELAY_BETWEEN_REQUESTS)  # pause only after a real request

    tm_regions = []
    for feature in data.get("features", []):
        if feature["type"] == "Transmembrane":
            start = feature["location"]["start"]["value"]
            end = feature["location"]["end"]["value"]
            tm_regions.append((start, end))

    # Swiss-Prot entries are manually reviewed, so their annotation is more reliable
    reviewed = "Swiss-Prot" in data.get("entryType", "")

    CACHE[accession] = (tm_regions, reviewed)
    return tm_regions, reviewed


def regions_to_text(regions):
    """Turn [(7, 29), (45, 67)] into '7-29;45-67'."""
    return ";".join(f"{start}-{end}" for start, end in regions)


def get_position(mutation):
    """Take the residue number from a mutation like p.Ala11Gly -> 11."""
    match = re.search(r"\d+", mutation)
    return int(match.group()) if match else None


def check_proteins(protein_file):
    """Check every protein in the first file. Returns a dictionary
    protein_name -> list of TM regions (or None if UniProt failed)."""
    output_file = protein_file.replace(".csv", "_tm_check.csv")

    with open(protein_file, newline="") as f:
        reader = csv.DictReader(f)
        rows = list(reader)
        columns = reader.fieldnames + ["tm_helices", "tm_regions", "is_TM", "reviewed"]

    tm_by_protein = {}

    for row in rows:
        acc = row["UNIPROT"].strip()
        name = row["PROTEIN"].strip()
        try:
            regions, reviewed = get_tm_info(acc)
            row["tm_helices"] = len(regions)
            row["tm_regions"] = regions_to_text(regions)
            row["is_TM"] = "YES" if regions else "NO"
            row["reviewed"] = "YES" if reviewed else "NO"
            tm_by_protein[name] = regions
        except Exception as error:
            row["tm_helices"] = ""
            row["tm_regions"] = ""
            row["is_TM"] = "ERROR"
            row["reviewed"] = ""
            tm_by_protein[name] = None
            print(f"  problem with {acc}: {error}")

        print(f"{name}\t{acc}\tTM helices: {row['tm_helices']}\t-> {row['is_TM']}")

    with open(output_file, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=columns)
        writer.writeheader()
        writer.writerows(rows)

    tm = [r["PROTEIN"] for r in rows if r["is_TM"] == "YES"]
    errors = [r["UNIPROT"] for r in rows if r["is_TM"] == "ERROR"]
    print(f"\n{len(tm)} TM proteins out of {len(rows)}:")
    print(", ".join(tm) if tm else "none")
    if errors:
        print(f"Could not check: {', '.join(errors)}")
    print(f"Results saved to {output_file}\n")

    return tm_by_protein


def check_mutations(mutation_file, tm_by_protein):
    """For each mutation, check whether its position is inside a TM region."""
    output_file = mutation_file.replace(".csv", "_tm_check.csv")

    with open(mutation_file, newline="") as f:
        reader = csv.DictReader(f)
        rows = list(reader)
        columns = reader.fieldnames + ["position", "in_TM_region", "TM_region_hit"]

    for row in rows:
        protein = row["protein"].strip()
        position = get_position(row["mutation"])
        row["position"] = position if position is not None else ""
        row["TM_region_hit"] = ""

        if protein not in tm_by_protein:
            row["in_TM_region"] = "protein_not_in_list"
        elif tm_by_protein[protein] is None:
            row["in_TM_region"] = "ERROR"
        elif position is None:
            row["in_TM_region"] = "cannot_read_position"
        else:
            row["in_TM_region"] = "NO"
            for start, end in tm_by_protein[protein]:
                if start <= position <= end:
                    row["in_TM_region"] = "YES"
                    row["TM_region_hit"] = f"{start}-{end}"
                    break

    with open(output_file, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=columns)
        writer.writeheader()
        writer.writerows(rows)

    # Short summary
    in_tm = [f"{r['protein']} {r['mutation']}" for r in rows if r["in_TM_region"] == "YES"]
    missing = sorted({r["protein"] for r in rows if r["in_TM_region"] == "protein_not_in_list"})
    print(f"{len(in_tm)} mutations out of {len(rows)} are inside a TM region:")
    for m in in_tm:
        print(f"  {m}")
    if missing:
        print(f"Proteins in the mutation file but not in the protein file: {', '.join(missing)}")
    print(f"Results saved to {output_file}")


def main():
    if len(sys.argv) < 2:
        print("Usage: python check_tm.py proteins.csv [mutations.csv]")
        sys.exit(1)

    tm_by_protein = check_proteins(sys.argv[1])

    # The mutation file is optional
    if len(sys.argv) >= 3:
        check_mutations(sys.argv[2], tm_by_protein)


if __name__ == "__main__":
    main()
