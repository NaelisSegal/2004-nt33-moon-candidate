"""Position and distance of each object as seen from Webb at the middle of each visit (JPL Horizons). Writes eph.json."""
import collections, json, re, subprocess, urllib.parse
import numpy as np

NUMBER = {"SALACIA": 120347, "2007UK126": 229762, "2001QY297": 275809, "MORS-SOMNUS": 341520, "TYPHON": 42355,
          "2002UX25": 55637, "1999RZ253": 66652, "2003MW12": 174567, "QUAOAR": 50000, "2007OR10": 225088,
          "1999TC36": 47171, "2004NT33": 444030, "HUYA": 38628, "SILA-NUMAN": 79360, "2005EF298": 469705}
visits = collections.defaultdict(list)
for target, program, fn, exptime, mjd in json.load(open("../../search/manifest.json")):
    visits[(target, fn[:13])].append(mjd + exptime / 86400 / 2)
out = {}
for (target, visit), mjds in sorted(visits.items()):
    if target not in NUMBER:
        continue
    jd = np.mean(mjds) + 2400000.5
    q = dict(format="text", COMMAND=f"'{NUMBER[target]};'", OBJ_DATA="NO", MAKE_EPHEM="YES", EPHEM_TYPE="OBSERVER",
             CENTER="'500@-170'", TLIST=f"'{jd:.5f}'", QUANTITIES="'1,20'", ANG_FORMAT="DEG", CSV_FORMAT="YES")
    text = subprocess.run(["curl", "-s", "-m", "60", "https://ssd.jpl.nasa.gov/api/horizons.api?" + urllib.parse.urlencode(q)],
                          capture_output=True, text=True).stdout
    c = [x.strip() for x in re.search(r"\$\$SOE\n(.*?)\n\$\$EOE", text, re.S).group(1).split(",")]
    out[f"{target}|{visit}"] = dict(jd=jd, ra=float(c[3]), dec=float(c[4]), delta=float(c[5]), n=len(mjds))
    print(target, visit, c[0], "RA", c[3], "Dec", c[4], "dist", c[5])
json.dump(out, open("eph.json", "w"), indent=1)
