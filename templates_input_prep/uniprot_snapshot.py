"""Build and query the local UniProtKB annotation index."""

import argparse
from contextlib import closing
import gzip
from pathlib import Path
import re
import sqlite3
from tempfile import TemporaryDirectory
import xml.etree.ElementTree as ET


NAMESPACE = {"u": "http://uniprot.org/uniprot"}
PE_LEVELS = {
    "evidence at protein level": 1,
    "evidence at transcript level": 2,
    "inferred from homology": 3,
    "predicted": 4,
    "uncertain": 5,
}


def build_index(snapshot_dir):
    xml_path = snapshot_dir / "human-uniprotkb.xml.gz"
    headers = xml_path.with_name(xml_path.name + ".headers")
    releases = re.findall(r"^x-uniprot-release:[ \t]*(\d{4}_\d+)[ \t]*$",
                          headers.read_text(), re.IGNORECASE | re.MULTILINE)
    if len(set(releases)) != 1:
        raise ValueError(f"Expected one UniProt release in {headers}")

    index_path = snapshot_dir / "uniprot.sqlite"
    with TemporaryDirectory(dir=snapshot_dir) as temporary_dir:
        temporary_index = Path(temporary_dir) / index_path.name
        with closing(sqlite3.connect(temporary_index)) as db, gzip.open(xml_path, "rb") as source:
            db.executescript("""
                CREATE TABLE metadata (release TEXT NOT NULL);
                CREATE TABLE entries (accession TEXT PRIMARY KEY, pe INTEGER NOT NULL);
                CREATE TABLE aliases (
                    accession TEXT NOT NULL, primary_accession TEXT NOT NULL,
                    PRIMARY KEY (accession, primary_accession)
                );
                CREATE TABLE displayed_isoforms (
                    accession TEXT NOT NULL, isoform TEXT NOT NULL,
                    PRIMARY KEY (accession, isoform)
                );
            """)
            db.execute("INSERT INTO metadata VALUES (?)", (releases[0],))
            events = ET.iterparse(source, events=("start", "end"))
            _, root = next(events)
            if root.tag != f"{{{NAMESPACE['u']}}}uniprot":
                raise ValueError(f"Expected a UniProtKB XML document in {xml_path}")

            count = 0
            for event, entry in events:
                if event != "end" or entry.tag != f"{{{NAMESPACE['u']}}}entry":
                    continue
                accessions = [item.text for item in entry.findall("u:accession", NAMESPACE)]
                primary, *aliases = accessions
                evidence = entry.find("u:proteinExistence", NAMESPACE)
                level = PE_LEVELS.get(evidence.get("type")) if evidence is not None else None
                if level is None:
                    raise ValueError(f"Unknown protein existence level for {primary} in {xml_path}")
                db.execute("INSERT INTO entries VALUES (?, ?)", (primary, level))
                db.executemany("INSERT OR IGNORE INTO aliases VALUES (?, ?)",
                               ((alias, primary) for alias in aliases))
                for isoform in entry.findall("u:comment[@type='alternative products']/u:isoform",
                                             NAMESPACE):
                    if isoform.find("u:sequence[@type='displayed']", NAMESPACE) is not None:
                        db.executemany("INSERT OR IGNORE INTO displayed_isoforms VALUES (?, ?)",
                                       ((primary, item.text)
                                        for item in isoform.findall("u:id", NAMESPACE)))
                root.remove(entry)
                count += 1
            if count == 0:
                raise ValueError(f"No UniProtKB entries found in {xml_path}")
            db.commit()
        temporary_index.replace(index_path)
    return index_path, releases[0], count


class UniProtSnapshot:
    """Read PE levels and displayed isoform IDs from one release."""

    def __init__(self, snapshot_dir):
        if not isinstance(snapshot_dir, str) or not snapshot_dir.strip():
            raise ValueError("Set resources.uniprot.snapshot_dir to a local UniProtKB release directory.")
        self.path = Path(snapshot_dir).expanduser().resolve() / "uniprot.sqlite"
        self.uri = self.path.as_uri() + "?mode=ro"
        try:
            with closing(sqlite3.connect(self.uri, uri=True)) as db:
                row = db.execute("SELECT release FROM metadata").fetchone()
                if not row or not row[0]:
                    raise ValueError("missing release metadata")
                self.release = row[0]
        except (sqlite3.Error, ValueError) as exc:
            raise ValueError(f"Cannot open UniProtKB index {self.path}: {exc}") from exc

    def lookup(self, accession):
        """Return the PE level, replacements and displayed IDs for an accession."""
        try:
            with closing(sqlite3.connect(self.uri, uri=True)) as db:
                entry = db.execute("SELECT pe FROM entries WHERE accession = ?", (accession,)).fetchone()
                if entry is None:
                    aliases = db.execute(
                        "SELECT primary_accession FROM aliases WHERE accession = ? ORDER BY primary_accession",
                        (accession,),
                    )
                    return None, tuple(primary for primary, in aliases), frozenset()
                isoforms = db.execute(
                    "SELECT isoform FROM displayed_isoforms WHERE accession = ?", (accession,)
                )
                return entry[0], (), frozenset(isoform for isoform, in isoforms)
        except sqlite3.Error as exc:
            raise ValueError(f"Cannot query UniProtKB index {self.path}: {exc}") from exc


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("snapshot_dir", type=Path)
    args = parser.parse_args()
    try:
        index, release, count = build_index(args.snapshot_dir)
    except (OSError, ValueError, sqlite3.Error, ET.ParseError) as exc:
        parser.exit(1, f"Could not build the UniProtKB index: {exc}\n")
    print(f"Indexed {count:,} UniProtKB entries from release {release} in {index}")
