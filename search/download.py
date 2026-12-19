"""Download the public Webb files listed in files.txt into data/ (several GB)."""
import concurrent.futures, pathlib, requests
D = pathlib.Path(__file__).parent / "data"; D.mkdir(exist_ok=True)
def get(n):
    p = D / n
    if p.exists(): return
    t = p.with_suffix(".part")
    with requests.get("https://mast.stsci.edu/api/v0.1/Download/file", params={"uri": "mast:JWST/product/" + n}, stream=True, timeout=500) as r:
        r.raise_for_status()
        with t.open("wb") as f:
            for b in r.iter_content(1 << 19): f.write(b)
    t.replace(p); print(n, flush=True)
if __name__ == "__main__":
    names = (pathlib.Path(__file__).parent / "files.txt").read_text().split()
    with concurrent.futures.ThreadPoolExecutor(4) as x: list(x.map(get, names))
