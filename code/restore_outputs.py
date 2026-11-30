"""Restore the individual raw solver files under results/ and verify their SHA-256."""
import csv
import hashlib
import shutil
import tempfile
from collections import defaultdict
from pathlib import Path
from zipfile import ZipFile
ROOT = Path(__file__).resolve().parents[1]

def digest(path):
    with path.open('rb') as src:
        return hashlib.file_digest(src,'sha256').hexdigest()

def main():
    archives = defaultdict(dict)
    with (ROOT/'data/Manifest.csv').open() as stream:
        for row in csv.DictReader(stream):
            archives[row['archive']][row['relative_path']] = row['sha256']
    for name, members in archives.items():
        with ZipFile(ROOT/'data'/name) as zipfile:
            if set(zipfile.namelist()) != set(members):
                raise ValueError(f'Unexpected members in {name}')
            for relative, expected in members.items():
                target = (ROOT/relative).resolve()
                if not target.is_relative_to(ROOT/'results'):
                    raise ValueError(relative)
                if target.exists():
                    if digest(target) != expected:
                        raise ValueError(f'Existing file has different contents: {relative}')
                    continue
                target.parent.mkdir(exist_ok=True, parents=True)
                with tempfile.NamedTemporaryFile(dir=target.parent,delete=False) as tmp:
                    staging=Path(tmp.name)
                try:
                    with zipfile.open(relative) as src, staging.open('wb') as out:
                        shutil.copyfileobj(src,out)
                    if digest(staging) != expected:
                        raise ValueError(f'Invalid digest for {relative}')
                    staging.replace(target)
                finally:
                    staging.unlink(missing_ok=True)
    print(f'Verified {sum(map(len,archives.values()))} restored raw solver files.')
if __name__=='__main__':
    main()
