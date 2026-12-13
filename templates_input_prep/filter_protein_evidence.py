#!/usr/bin/env python3
"""Select accessions with PE 1 using a local UniProtKB snapshot."""
import argparse
import csv
import re

from uniprot_snapshot import UniProtSnapshot


def check_accession(snapshot, accession):
    if not accession:
        return None, "Missing UniProt accession"
    base = re.sub(r"-[0-9]+$", "", accession.upper())
    level, replacements, _ = snapshot.lookup(base)
    if replacements:
        return None, f"Secondary accession. Review primary accession(s): {', '.join(replacements)}"
    if level is None:
        return None, f"Accession absent from UniProtKB release {snapshot.release}"
    if level != 1:
        return level, "PE 1 is required"
    return level, ""


def write_csv(path, columns, rows):
    with open(path, "w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns)
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--snapshot-dir", required=True)
    inputs = parser.add_mutually_exclusive_group(required=True)
    inputs.add_argument("--proteins", help="CSV with PROTEIN and UNIPROT columns")
    inputs.add_argument("--accession", help="Check a single accession")
    parser.add_argument("--accepted", default="proteins_pe1.csv")
    parser.add_argument("--excluded", default="proteins_pe_excluded.csv")
    args = parser.parse_args()
    try:
        snapshot = UniProtSnapshot(args.snapshot_dir)
        print(f"Using UniProtKB release {snapshot.release} from {snapshot.path}")
        if args.accession is not None:
            _, reason = check_accession(snapshot, args.accession.strip())
            if reason:
                parser.exit(1, f"{args.accession}: {reason}\n")
            return

        accepted, excluded = [], []
        with open(args.proteins, encoding="utf-8-sig", newline="") as handle:
            reader = csv.DictReader(handle)
            columns = reader.fieldnames or []
            if not {"PROTEIN", "UNIPROT"}.issubset(columns):
                parser.error("--proteins needs PROTEIN and UNIPROT headers")
            for row in reader:
                protein = (row["PROTEIN"] or "").strip()
                accession = (row["UNIPROT"] or "").strip()
                level, reason = check_accession(snapshot, accession)
                if reason:
                    excluded.append(dict(row, PE=level, reason=reason,
                                         uniprot_release=snapshot.release))
                else:
                    accepted.append(dict(row, PROTEIN=protein, UNIPROT=accession.upper()))

        write_csv(args.accepted, columns, accepted)
        report_columns = list(dict.fromkeys([*columns, "PE", "reason", "uniprot_release"]))
        write_csv(args.excluded, report_columns, excluded)
        print(f"Accepted {len(accepted)} row(s) in {args.accepted}. "
              f"Excluded {len(excluded)} row(s) in {args.excluded}.")
        if not accepted:
            parser.exit(1, "No PE 1 entries to send to RefSeq matching.\n")
    except (OSError, ValueError, csv.Error) as exc:
        parser.exit(1, f"Could not check protein evidence: {exc}\n")


if __name__ == "__main__":
    main()
