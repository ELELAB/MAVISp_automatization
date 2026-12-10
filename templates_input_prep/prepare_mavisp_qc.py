import argparse
import csv
import shlex
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(
        description="Generate MAVISp QC command from input CSV."
    )

    parser.add_argument(
        "--input",
        required=True,
        help="MAVISp automatization input CSV"
    )

    parser.add_argument(
        "--data-dir",
        default=".",
        help="MAVISp data directory (default: .)"
    )

    parser.add_argument(
        "--output",
        default="test_output",
        help="MAVISp output directory"
    )

    parser.add_argument(
        "--save",
        default="mavisp_qc.sh",
        help="File to save the generated QC command"
    )

    args = parser.parse_args()

    proteins = []
    seen = set()

    with open(args.input, newline="", encoding="utf-8-sig") as file:
        reader = csv.DictReader(file)

        if not reader.fieldnames or "protein" not in [
            h.strip() for h in reader.fieldnames
        ]:
            raise ValueError(
                "Input CSV must contain a 'protein' column."
            )

        for row in reader:
            protein = (row.get("protein") or "").strip()

            if not protein or protein in seen:
                continue

            proteins.append(protein)
            seen.add(protein)

    if not proteins:
        raise ValueError("No proteins found in input CSV.")

    protein_list = ",".join(proteins)

    command = (
        f"mavisp -d {shlex.quote(args.data_dir)} "
        f"-o {shlex.quote(args.output)} "
        f"-f -p {shlex.quote(protein_list)}"
    )

    # Save executable bash script
    output_file = Path(args.save)

    output_file.write_text(
        "#!/usr/bin/env bash\n"
        "set -euo pipefail\n\n"
        + command + "\n"
    )

    output_file.chmod(0o755)

    print("\n========== MAVISp QC ==========")
    print(f"Proteins found: {len(proteins)}")
    print(f"\n{command}")
    print(f"\nCommand saved to: {output_file}")
    print("===============================\n")


if __name__ == "__main__":
    main()
