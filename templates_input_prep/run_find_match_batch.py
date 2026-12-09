#!/usr/bin/env python3
"""Run a single-protein find_match.py for each accession and combine CSV results.

Supply find_match.py's actual CLI using --command-template. Supported placeholders:
{accession}, {protein}, {output}. Run without a shell, so quote arguments normally.
"""
import argparse
import csv
import shlex
import subprocess
import sys
from pathlib import Path

COLUMNS = [
    "Gene", "UniProt_AC", "UniProt_ID", "RefSeq_ID",
    "Sequence_Identity(%)", "UniProt_seq_length", "RefSeq_seq_length"
]
REQUIRED = set(COLUMNS[1:])


def read_csv(path):
    with open(path, newline="", encoding="utf-8-sig") as handle:
        return list(csv.DictReader(handle))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--proteins", required=True, help="CSV with PROTEIN,UNIPROT")
    parser.add_argument("--command-template", required=True,
                        help='Example ONLY: "python3 find_match.py -u {accession} -o {output}"')
    parser.add_argument("--mode", choices=("file", "stdout"), default="file",
                        help="file: find_match.py saves to {output}; stdout: prints CSV to stdout")
    parser.add_argument("--output", default="refseq_matches.csv")
    parser.add_argument("--per-protein-dir", default="refseq_match_runs")
    parser.add_argument("--failures", default="find_match_failures.csv")
    args = parser.parse_args()

    proteins = read_csv(args.proteins)
    if proteins and not {"PROTEIN", "UNIPROT"}.issubset(proteins[0]):
        parser.error("--proteins needs PROTEIN and UNIPROT headers")
    directory = Path(args.per_protein_dir)
    directory.mkdir(parents=True, exist_ok=True)

    combined = []
    failures = []
    seen = set()
    for row in proteins:
        protein = (row.get("PROTEIN") or "").strip()
        accession = (row.get("UNIPROT") or "").strip()
        if not protein or not accession or (protein, accession) in seen:
            continue
        seen.add((protein, accession))
        safe_name = f"{protein}_{accession}"
        if not all(c.isalnum() or c in "_-" for c in safe_name):
            failures.append({"PROTEIN": protein, "UNIPROT": accession,
                             "error": "Unsafe protein/accession characters"})
            continue
        result_path = (directory / f"{safe_name}.csv").resolve()
        log_path = (directory / f"{safe_name}.stderr.log").resolve()
        try:
            command = args.command_template.format(
                accession=accession, protein=protein, output=str(result_path))
            argv = shlex.split(command)
            if args.mode == "file" and "{output}" not in args.command_template:
                raise ValueError("File mode requires {output} in --command-template")
            print(f"Running {protein} ({accession})...", flush=True)
            proc = subprocess.run(argv, capture_output=True, text=True, check=False)
            log_path.write_text(proc.stderr, encoding="utf-8")
            if proc.returncode != 0:
                raise RuntimeError(f"exit code {proc.returncode}; see {log_path}")
            if args.mode == "stdout":
                result_path.write_text(proc.stdout, encoding="utf-8")
            if not result_path.exists() or result_path.stat().st_size == 0:
                raise ValueError("No output CSV generated")
            matches = read_csv(result_path)
            with result_path.open(newline="", encoding="utf-8-sig") as handle:
                headers = (csv.DictReader(handle).fieldnames or [])
            missing = REQUIRED - set(headers)
            if missing:
                raise ValueError(f"Output missing expected columns: {sorted(missing)}")
            for item in matches:
                if (item.get("UniProt_AC") or "").strip() != accession:
                    raise ValueError("Output contains accession differing from requested protein")
            combined.extend({name: item.get(name, "") for name in COLUMNS}
                            for item in matches)
            print(f"  {len(matches)} RefSeq candidate(s)")
        except (OSError, ValueError, RuntimeError, KeyError, IndexError) as exc:
            print(f"  FAILED: {exc}", file=sys.stderr)
            failures.append({"PROTEIN": protein, "UNIPROT": accession, "error": str(exc)})

    for filename, fieldnames, records in [
        (args.output, COLUMNS, combined),
        (args.failures, ["PROTEIN", "UNIPROT", "error"], failures),
    ]:
        with open(filename, "w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=fieldnames)
            writer.writeheader()
            writer.writerows(records)
    print(f"Combined {len(combined)} records in {args.output}; {len(failures)} failed proteins in {args.failures}")
    if failures:
        sys.exit(1)


if __name__ == "__main__":
    main()
