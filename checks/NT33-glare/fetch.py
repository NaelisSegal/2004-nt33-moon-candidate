"""Fetch full FITS products with MAST's public download service."""

from pathlib import Path
import csv, requests, sys, concurrent.futures


def get(path):
    path = Path(path)
    if path.exists():
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    with requests.get(
        "https://mast.stsci.edu/api/v0.1/Download/file",
        params={"uri": "mast:JWST/product/" + path.name},
        stream=True,
        timeout=120,
    ) as r:
        r.raise_for_status()
        tmp = path.with_suffix(".fits.part")
        with tmp.open("wb") as f:
            for block in r.iter_content(512 * 1024):
                f.write(block)
        with tmp.open("rb") as f:
            assert f.read(6) == b"SIMPLE"
        assert tmp.stat().st_size % 2880 == 0
        tmp.replace(path)
        print(path, flush=True)


if __name__ == "__main__":
    names = [x.strip() for x in open("products.txt") if x.strip()]
    if "--detector" not in sys.argv:
        names = [s for s in names if "cal.fits" not in s]
    with concurrent.futures.ThreadPoolExecutor(4) as pool:
        list(pool.map(get, names))
