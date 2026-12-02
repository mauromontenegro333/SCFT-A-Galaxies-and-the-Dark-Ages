"""Build the complete research ZIP from the two pinned public data releases."""
import argparse
import hashlib
import os
from pathlib import Path, PurePosixPath
import subprocess
import zipfile

ROOT = Path(__file__).resolve().parents[1]
PREFIX = 'SCFT_A_Unified_Research/'
SCFT_SHA = '80649676b82ab30b12f0c56d532bdd348749c27bc926f02cacb792a9e32ea6d8'
CLOCK_SHA = 'fc6e44a11cf6e620dc459f40210eda43cb3e4d3101f1ed587355c7109f303351'


def check_archive(path, expected):
    with path.open('rb') as stream:
        digest = hashlib.file_digest(stream, 'sha256').hexdigest()
    if digest != expected:
        raise ValueError(f'Unexpected input file digest for {path.name}')


def index_inputs(archive, folder, prefix=''):
    members = {}
    for entry in archive.infolist():
        if entry.is_dir():
            continue
        path = PurePosixPath(entry.filename)
        if path.parts[0] != folder or '..' in path.parts or len(path.parts) < 2:
            raise ValueError(f'Unexpected release path {path}')
        relative = prefix + '/'.join(path.parts[1:])
        if relative in members:
            raise ValueError(f'Duplicate input path {relative}')
        members[relative] = (archive, entry)
    return members


def write_package(scft_path, clock_path, output):
    check_archive(scft_path, SCFT_SHA)
    check_archive(clock_path, CLOCK_SHA)
    tracked = subprocess.check_output(['git', 'ls-files', '-z'], cwd=ROOT).decode().split('\0')
    hashes = {}
    temporary = output.with_suffix('.partial')
    with zipfile.ZipFile(scft_path) as scft, zipfile.ZipFile(clock_path) as clock:
        files = index_inputs(scft, 'SCFT-A-Galaxies-and-the-Dark-Ages')
        files.update(index_inputs(clock, 'Gravitational_Clock_Research', 'gravitational-clock/'))
        files.update({name: ROOT / name for name in tracked if name})
        files.pop('SHA256SUMS', None)
        with zipfile.ZipFile(temporary, 'w', compression=zipfile.ZIP_DEFLATED, compresslevel=6) as result:
            for name, source in sorted(files.items()):
                if isinstance(source, Path):
                    stream = source.open('rb')
                    mode = source.stat().st_mode & 0o777
                else:
                    archive, entry = source
                    stream = archive.open(entry)
                    mode = (entry.external_attr >> 16) & 0o777 or 0o644
                info = zipfile.ZipInfo(PREFIX + name, (2026, 12, 2, 0, 0, 0))
                info.create_system = 3
                info.external_attr = (0o100000 | mode) << 16
                info.compress_type = zipfile.ZIP_DEFLATED
                digest = hashlib.sha256()
                with stream, result.open(info, 'w') as dest:
                    while chunk := stream.read(1024 * 1024):
                        dest.write(chunk)
                        digest.update(chunk)
                hashes[name] = digest.hexdigest()
            manifest = ''.join(f'{value}  {name}\n' for name, value in sorted(hashes.items()))
            info = zipfile.ZipInfo(PREFIX+'SHA256SUMS', (2026,12,2,0,0,0))
            info.create_system = 3
            info.external_attr = 0o100644 << 16
            info.compress_type = zipfile.ZIP_DEFLATED
            result.writestr(info, manifest)
    os.replace(temporary, output)
    print(f'{len(hashes)} files with SHA-256 digests in {output.name}')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('scft', type=Path)
    parser.add_argument('clock', type=Path)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    write_package(args.scft, args.clock, args.output)
