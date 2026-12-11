#!/usr/bin/env python3
"""Download and verify the published eccDNA calls used by insilico/03-06.

Inputs (listed in data_sources.tsv; Hong et al. 2024, Sci Data, figshare 10.6084/m9.figshare.24086121, CC BY 4.0):
  figshare_eccDNA_calls/mm39.eccDNA.bed.gz   all eccDNA calls lifted to mm39 (21.8 MB)
  figshare_eccDNA_calls/Annotation.tar.gz    per-sample mm10 annotation tables (81.3 MB),
                                             extracted to figshare_eccDNA_calls/Annotation/ (423 files)

Every file is checked against the md5 published by figshare and the sha256 recorded here; every
extracted archive member is checked against data_sources_members.tsv.

  python fetch_data.py                  download what is missing, verify, extract
  python fetch_data.py --check          verify only, download nothing
  python fetch_data.py --force          re-download everything
  python fetch_data.py --from-local DIR copy the two files from DIR instead of downloading

The raw Circle-seq reads (SRA, BioProject PRJNA1012841) are needed only to redo the alignments;
see REPRODUCIBILITY.md. They are not fetched here.
"""
import argparse
import csv
import hashlib
import os
import shutil
import sys
import tarfile
import time
import urllib.request

ROOT = os.path.dirname(os.path.abspath(__file__))
SOURCES = os.path.join(ROOT, 'data_sources.tsv')
MEMBERS = os.path.join(ROOT, 'data_sources_members.tsv')
UA = {'User-Agent': 'Mozilla/5.0 (fetch_data.py; rdna-eccdna-mouse-brain)'}


def digest(path, algo):
    h = hashlib.new(algo)
    with open(path, 'rb') as f:
        for chunk in iter(lambda: f.read(1 << 20), b''):
            h.update(chunk)
    return h.hexdigest()


def verify(path, row):
    if not os.path.exists(path):
        return 'MISSING'
    if os.path.getsize(path) != int(row['bytes']):
        return f'WRONG SIZE ({os.path.getsize(path)} != {row["bytes"]})'
    if digest(path, 'md5') != row['md5']:
        return 'WRONG MD5'
    if digest(path, 'sha256') != row['sha256']:
        return 'WRONG SHA256'
    return 'OK'


def download(url, dest):
    tmp = dest + '.part'
    for attempt in range(1, 4):
        try:
            req = urllib.request.Request(url, headers=UA)
            with urllib.request.urlopen(req, timeout=120) as r, open(tmp, 'wb') as f:
                shutil.copyfileobj(r, f, 1 << 20)
            os.replace(tmp, dest)
            return True
        except Exception as e:  # network errors: retry, then report
            print(f'   attempt {attempt} failed: {e}')
            time.sleep(5 * attempt)
    if os.path.exists(tmp):
        os.remove(tmp)
    return False


def check_members(archive):
    """Extract (if needed) and verify every member listed for this archive."""
    rel = os.path.relpath(archive, ROOT).replace(os.sep, '/')
    want = [r for r in csv.DictReader(open(MEMBERS), delimiter='\t') if r['archive'] == rel]
    out = os.path.dirname(archive)
    if not all(os.path.exists(os.path.join(out, r['member'])) for r in want):
        with tarfile.open(archive) as t:
            names = {r['member'] for r in want}
            members = [m for m in t.getmembers() if m.isfile() and m.name in names]
            t.extractall(out, members=members, filter='data')
    bad = [r['member'] for r in want
           if not os.path.exists(os.path.join(out, r['member']))
           or os.path.getsize(os.path.join(out, r['member'])) != int(r['bytes'])
           or digest(os.path.join(out, r['member']), 'sha256') != r['sha256']]
    return len(want), bad


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--check', action='store_true', help='verify only')
    ap.add_argument('--force', action='store_true', help='re-download even if present and valid')
    ap.add_argument('--from-local', metavar='DIR', help='copy inputs from DIR (matched by file name)')
    a = ap.parse_args()

    rows = list(csv.DictReader(open(SOURCES), delimiter='\t'))
    failed = 0
    for row in rows:
        dest = os.path.join(ROOT, row['path'])
        os.makedirs(os.path.dirname(dest), exist_ok=True)
        status = verify(dest, row)
        if not a.check and (a.force or status != 'OK'):
            if a.from_local:
                src = os.path.join(a.from_local, os.path.basename(row['path']))
                print(f'copy   {row["path"]}  <- {src}')
                shutil.copyfile(src, dest)
            else:
                print(f'fetch  {row["path"]}  <- {row["url"]}')
                if not download(row['url'], dest):
                    print('   download failed; get it by hand from https://doi.org/10.6084/m9.figshare.24086121')
            status = verify(dest, row)
        print(f'{status:<8} {row["path"]}')
        if status != 'OK':
            failed += 1
            continue
        if dest.endswith('.tar.gz'):
            if a.check and not os.path.isdir(dest[:-len('.tar.gz')]):
                print('MISSING  extracted folder', dest[:-len('.tar.gz')])
                failed += 1
                continue
            n, bad = check_members(dest)
            print(f'{"OK" if not bad else "BAD":<8} {n - len(bad)}/{n} archive members verified')
            failed += bool(bad)
    print('\nall inputs verified' if not failed else f'\n{failed} problem(s); see above')
    sys.exit(1 if failed else 0)


if __name__ == '__main__':
    main()
