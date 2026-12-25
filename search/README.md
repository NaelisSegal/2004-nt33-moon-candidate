# The first moon search: 81 objects

Part of [Looking for moons and gas around distant icy worlds](../README.md). Its strongest find was the spot beside 2004 NT33. The same search was later run on [23 more objects](../checks/23-more-objects/README.md).

This looked for anything sitting next to each of 81 distant objects in public Webb NIRSpec IFU prism images, from programmes 1191, 1272, 1273, 2418 and 4665. It fits and removes the main object's own light, then looks for a second point of light.

- `PLAN2.md`: the rules, fixed before looking at the results for the new objects. One bug was fixed after that first look (objects visited twice had been treated as one visit). The thresholds did not change.
- `download.py`: gets the Webb files listed in `files.txt` (several GB).
- `v2run.py`: the search, including fake companions added to see what it could miss. `report.py` prints what it found.
- `nt33b.py`: the separate check on the November 2024 images (programme 4627).
- `pic.py`: each image minus itself turned by 180 degrees, with no model of the glare.

To run it, from this folder:

```sh
python3 -m pip install numpy scipy astropy matplotlib requests
mkdir -p cache cache_g out
python3 download.py
NOINJ=1 python3 v2run.py
python3 report.py
python3 nt33b.py
```

Leave out `NOINJ=1` to run the fake-companion tests as well, which takes much longer.

**What it misses:** it did not find the known moons of Gonggong or Quaoar, which are too faint or too close in for it. Further out from the objects it gives quite a few false alarms, so a spot it flags needs its own checks. Beside 2004 NT33 it also flags a dark spot about half as strong as the candidate (7.8 sigma against 17.2), 0.25 arcsec from the object on the same side. That is probably left over from removing the glare, but this has not been tested. The fits in `checks/` and `nt33b.py` remove the glare in a different way, and the candidate shows up in those too. The results for the other objects are not included here.
