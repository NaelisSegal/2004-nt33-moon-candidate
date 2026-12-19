from astroquery.jplhorizons import Horizons
from readcube import *

t = [fits.getheader(f, 1)["MJD-AVG"] + 2400000.5 for f in sorted(glob.glob("jw*.fits"))]
o = Horizons(id="444030", id_type="smallbody", location="@-170", epochs=sorted(t))
ep = o.ephemerides(quantities="1,3,20")
ep.write("horizons.ecsv", overwrite=True)
print(ep["datetime_str", "RA", "DEC", "RA_rate", "DEC_rate", "delta"])
