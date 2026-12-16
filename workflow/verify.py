"""Verify the release or replay the submitted numerical checks in isolation."""
import argparse
import csv
import hashlib
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import zipfile

ROOT = Path(__file__).resolve().parents[1]
ARCHIVE = "68f5de04b58a90d7ae972910054c35f22824bf0d226d9a7704272b8334d9a359"


def digest(file):
    with file.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def require(condition, reason):
    if not condition:
        raise SystemExit(reason)


def audit():
    with (ROOT / "docs/RELEASE_MANIFEST.tsv").open(encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    for row in rows:
        f = ROOT / row["relative_path"]
        require(f.is_file() and f.resolve().is_relative_to(ROOT), "Missing release file")
        require(digest(f) == row["sha256"], f"Hash mismatch: {f.name}")
        if f.suffix == ".py":
            compile(f.read_bytes(), f.name, "exec")
    print(f"Release check passed for {len(rows)} files. This does not test the study results.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, help="Authorized reviewer ZIP")
    parser.add_argument("--rscript", default="Rscript")
    parser.add_argument("--report", type=Path)
    args = parser.parse_args()
    require(__debug__ and not sys.flags.optimize, "Run without Python optimization")
    audit()
    if not args.archive:
        require(args.report is None, "Provide --archive to run numerical checks")
        return
    require(args.report is not None and not args.report.exists(), "Select a new report path")
    require(not args.report.resolve().is_relative_to(ROOT), "Choose a report path outside the repository")
    require(digest(args.archive) == ARCHIVE, "Expected the exact submitted reviewer ZIP")
    with tempfile.TemporaryDirectory(prefix="geometry_") as d:
        work = Path(d)
        with zipfile.ZipFile(args.archive) as z:
            for name in z.namelist():
                require((work / name).resolve().is_relative_to(work), "Invalid ZIP path")
            z.extractall(work)
        for f in (ROOT / "checks").rglob("*"):
            if f.is_file() and f.suffix in (".py", ".R"):
                dest = work / f.relative_to(ROOT / "checks")
                require(dest.is_file() and f.read_bytes() == dest.read_bytes(), "Check script differs")
                shutil.copyfile(f, dest)
        cmd = [sys.executable, "-E", "-B"]
        subprocess.run(cmd + ["GLASS_Histology_Sensitivity/verify_glass_subgroups.py"], cwd=work, check=True)
        subprocess.run(cmd + ["verify_reproduction.py", "--rscript", args.rscript, "--report",
                              str(args.report.resolve())], cwd=work, check=True)


if __name__ == "__main__":
    main()
