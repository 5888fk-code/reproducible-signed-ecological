from pathlib import Path
from hashlib import file_digest
import argparse
import csv

parser = argparse.ArgumentParser(description="Compare authorized copies of GLASS inputs against the frozen Paper 2 snapshot.")
parser.add_argument("--expression", required=True, type=Path, help="Compressed Kallisto transcript count matrix")
parser.add_argument("--clinical-dir", required=True, type=Path, help="Directory of the three named archived CSV exports")
parser.add_argument("--mapping", required=True, type=Path, help="Archived BioMart transcript-to-symbol RDS")
args = parser.parse_args()
manifest = Path(__file__).with_name("GLASS_INPUT_PROVENANCE.tsv")
failed = False
with manifest.open(encoding="utf-8", newline="") as stream:
    for read in csv.DictReader(stream, delimiter="	"):
        name = read["input"]
        if name.endswith(".gz"):
            file = args.expression
        elif name.endswith(".rds"):
            file = args.mapping
        else:
            file = args.clinical_dir / name
        if not file.is_file():
            print(f"MISSING {name}")
            failed = True
            continue
        with file.open("rb") as handle:
            sha = file_digest(handle, "sha256").hexdigest()
        matches = file.stat().st_size == int(read["bytes"]) and sha == read["sha256"]
        print(("MATCH " if matches else "DIFFERS ") + name)
        failed |= not matches
raise SystemExit(int(failed))
