"""Fetch the six source files, authenticate their snapshot hashes and extract the portal tables."""
import csv
import hashlib
import os
import shutil
import tarfile
import time
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

root = Path(os.environ.get("BRCA_DATA_DIR", "data/raw"))
root.mkdir(parents=True, exist_ok=True)
manifest = list(csv.DictReader(Path("config/inputs.tsv").open(), delimiter="\t"))


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def fetch(row):
    filename = root / row["file"]
    if filename.exists() and sha(filename) == row["sha256"]:
        return
    temporary = filename.with_suffix(filename.suffix + ".part")
    for attempt in range(3):
        try:
            with urllib.request.urlopen(row["url"], timeout=180) as src, temporary.open("wb") as out:
                shutil.copyfileobj(src, out, length=2**20)
            break
        except OSError:
            if attempt == 2:
                raise
            time.sleep(2**attempt)
    if sha(temporary) != row["sha256"]:
        raise ValueError(f"{filename.name} differs from the analysed snapshot. See README.")
    temporary.replace(filename)


def extract(study, expression):
    folder = root / study
    folder.mkdir(exist_ok=True)
    names = {"data_clinical_sample.txt","data_clinical_patient.txt","data_cna.txt",expression,
             expression.replace("data_", "meta_", 1)}
    with tarfile.open(root / f"{study}.tar.gz", "r|gz") as archive:
        for member in archive:
            name = Path(member.name).name
            if name in names and member.isfile():
                target = folder / name
                temporary = target.with_suffix(".part")
                with archive.extractfile(member) as src, temporary.open("wb") as out:
                    shutil.copyfileobj(src, out)
                temporary.replace(target)
                names.remove(name)
    if names:
        raise ValueError(f"Missing members in {study}: {sorted(names)}")


if __name__ == "__main__":
    with ThreadPoolExecutor(max_workers=3) as pool:
        list(pool.map(fetch, manifest))
    extract("tcga", "data_mrna_seq_v2_rsem.txt")
    extract("metabric", "data_mrna_illumina_microarray.txt")
