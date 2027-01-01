#!/usr/bin/env python3
"""Download and verify the public input files listed in config/downloads.csv.

    python3 code/download.py                    # everything (9.6 GB)
    python3 code/download.py published genome   # only these groups
    python3 code/download.py --check            # verify files that are already present

Groups: published, genome, census, rna, coronary, arteries.
Large files are fetched in 64-MB ranges, each checked for length, and every file is checked by MD5.
"""
import csv, hashlib, os, sys, time, urllib.request
from concurrent.futures import ThreadPoolExecutor
from lib import config, raw

CHUNK = 64 << 20


def fetch(url, start, end, path):
    for attempt in range(8):
        try:
            q = urllib.request.Request(url, headers={'Range': f'bytes={start}-{end}', 'User-Agent': 'Mozilla/5.0'})
            with urllib.request.urlopen(q, timeout=120) as r:
                partial = r.status == 206
                data = r.read()
            if not partial: data = data[start:end + 1]          # server ignored the range
            if len(data) == end - start + 1:
                with open(path, 'r+b') as f: f.seek(start); f.write(data)
                return
        except OSError as e: print(f'  retry {os.path.basename(path)}: {e}', flush=True)
        time.sleep(3 * (attempt + 1))
    sys.exit(f'failed: {url} bytes {start}-{end}')


def md5(path):
    h = hashlib.md5()
    with open(path, 'rb') as f:
        for b in iter(lambda: f.read(1 << 22), b''): h.update(b)
    return h.hexdigest()


def size_of(url):
    q = urllib.request.Request(url, method='HEAD', headers={'User-Agent': 'Mozilla/5.0'})
    with urllib.request.urlopen(q, timeout=120) as r: return int(r.headers['Content-Length'])


def one(r, check):
    path, size = raw(r['group'], r['file']), int(r['bytes'])
    name = f"{r['group']}/{r['file']}"
    if os.path.exists(path) and md5(path) == r['md5']: return f'ok       {name}'
    if check and os.path.exists(path) and r['group'] == 'census': return f'UPDATED  {name}  (not the December 2026 version; counts will differ)'
    if check: return f"{'DIFFERS ' if os.path.exists(path) else 'MISSING '} {name}"
    updated = False
    if r['group'] == 'census':                                  # ChIP-Atlas updates this file regularly
        now = size_of(r['url']); updated, size = now != size, now
    os.makedirs(os.path.dirname(path), exist_ok=True)
    tmp = path + '.part'
    with open(tmp, 'wb') as f: f.truncate(size)
    with ThreadPoolExecutor(4) as ex:
        list(ex.map(lambda s: fetch(r['url'], s, min(s + CHUNK, size) - 1, tmp), range(0, size, CHUNK)))
    same = md5(tmp) == r['md5']
    if not same and r['group'] != 'census': return f'BAD MD5  {name} (left as {tmp})'
    os.replace(tmp, path)
    return f"{'ok      ' if same else 'UPDATED '} {name}" + ('' if same else '  (source changed since December 2026; counts will differ)')


if __name__ == '__main__':
    args = sys.argv[1:]
    check = '--check' in args
    want = [a for a in args if a != '--check']
    rows = [r for r in csv.DictReader(open(config('downloads.csv'))) if not want or r['group'] in want]
    if not rows: sys.exit(__doc__)
    bad = 0
    with ThreadPoolExecutor(8 if check else 2) as ex:
        for m in ex.map(lambda r: one(r, check), rows):
            print(m, flush=True); bad += m.startswith(('BAD', 'MISSING', 'DIFFERS'))
    sys.exit(bool(bad))
