"""Fetch AFDB v6 inputs into a new directory."""

from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from urllib.request import Request, urlopen
from urllib.error import HTTPError
import re, sys, gzip, hashlib, time, csv, threading

stop = threading.Event()
from Bio import SeqIO

root = Path(__file__).resolve().parents[1]
if len(sys.argv) != 2:
    raise SystemExit("Usage: python scripts/fetch_afdb.py NEW_DIRECTORY")
cache = Path(sys.argv[1]).resolve()
if cache.is_relative_to(root):
    raise SystemExit("Choose a directory outside the bundle.")
cache.mkdir(exist_ok=True, parents=True)
accs = [r.id.split("_")[-1] for r in SeqIO.parse(root / "data/tgfbi_linsi.fasta", "fasta")]
assert len(accs) == len(set(accs)) == 126 and all(re.fullmatch("[A-Z0-9]{6,10}", a) for a in accs)


def fetch(name):
    path = cache / (name + ".gz")
    if path.exists():
        return gzip.decompress(path.read_bytes())
    if stop.is_set():
        raise ValueError("retry later")
    url = "https://alphafold.ebi.ac.uk/files/" + name
    for attempt in range(3):
        try:
            with urlopen(
                Request(
                    url,
                    headers={
                        "Accept-Encoding": "gzip",
                        "User-Agent": "TGFBI-comparative-structure/1.0",
                    },
                ),
                timeout=25,
            ) as r:
                data = r.read()
                if r.headers.get("Content-Encoding") == "gzip":
                    data = gzip.decompress(data)
            if (name.endswith(".pdb") and b"ATOM   " not in data) or (
                name.endswith(".json") and b"predicted_aligned_error" not in data
            ):
                raise ValueError("invalid response")
            path.write_bytes(gzip.compress(data, compresslevel=3, mtime=0))
            return data
        except HTTPError as e:
            if e.code == 429:
                stop.set()
                print(
                    "Server requests a pause. Retry-After:",
                    e.headers.get("Retry-After", "unknown"),
                    flush=True,
                )
                raise
            if e.code in (400, 404, 410) or attempt == 2:
                raise
        except OSError:
            if attempt == 2:
                raise
        time.sleep((attempt + 1) * 2)


def job(a):
    row = [a]
    for kind in ("model_v6.pdb", "predicted_aligned_error_v6.json"):
        name = "AF-" + a + "-F1-" + kind
        try:
            cached = (cache / (name + ".gz")).exists()
            raw = fetch(name)
            row.append(hashlib.sha256(raw).hexdigest())
        except Exception as e:
            row.append(str(e)[:160])
            if kind.endswith("pdb"):
                row.append("")
                break
        if not cached:
            time.sleep(0.55)
    print(a, *(x[:10] if len(x) == 64 else x for x in row[1:]), flush=True)
    return row


if __name__ == "__main__":
    with ThreadPoolExecutor(max_workers=2) as ex:
        jobs = list(ex.map(job, accs))
    if len(jobs) == len(accs) and not stop.is_set():
        with (cache / "sources.csv").open("w", newline="") as stream:
            w = csv.writer(stream)
            w.writerow(
                ["accession", "model_v6_pdb_sha256_or_status", "pae_v6_json_sha256_or_status"]
            )
            w.writerows(jobs)

    elif stop.is_set():
        raise SystemExit("Rate limit reached. Retry later with the same directory.")
