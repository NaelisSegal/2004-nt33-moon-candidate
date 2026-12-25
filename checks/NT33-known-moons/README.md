# Testing the method on known moons

Part of [Looking for moons and gas around distant icy worlds](../../README.md). The fit was first made to test [the spot beside 2004 NT33](../NT33-summary/README.md); here it is run on known moons.

21 December 2026. A specialist who looked at the candidate suggested checking the method on objects that are known to have bright moons. This folder does that. The work was done by an AI (Claude) and has not been checked by anyone else.

The question: does the pair fit that shows a second source beside 2004 NT33 also show known moons where their published orbits put them, and does it stay quiet on objects with no moon?

## Result

Pair fit from ../NT33-review/fitting.py, unchanged, with the separation window used for NT33 (0.195–0.335″), run on each exposure separately at 0.85–2.45 µm. PA runs from north through east. The fit is not told where a moon should be.

| Object | Moon from its orbit, on the Webb date | Fit, each exposure |
| --- | --- | --- |
| Lempo | 0.32″, PA 113°, 13% as bright | 0.33–0.34″, PA 110°, 110°, 110°, 110°, 10–12% |
| 2002 UX25 | 0.15″, PA 147°, 10% | PA 145°, 158°, 156°, 155° |
| Salacia | 0.15″, PA 40°, 11% | PA 47°, 35° (two exposures only) |
| Borasisi | 0.20″, PA 98°, 66% | 0.20–0.24″, PA 99°, 99°, 277°, 111° |
| 2005 EF298 (ǂKá̦gára) | 0.22″, PA 302°, 58% | 0.20–0.25″, PA 170°, 307°, 295°, 309° |
| Varda | 0.13–0.14″, PA 235–245°, 26% | PA 222°, 265°, 133°, 272° |
| 2007 UK126 | 0.19″, PA 240°, 3% | PA 58°, 246°, 262°, 249°, at the brightness of objects with no moon |
| 2004 NT33 | (the candidate) | 0.24–0.28″, PA 180°, 178°, 184°, 183°, 5–11% |

Borasisi and 2005 EF298 each match in three exposures of four. Borasisi's 277° is the same line with the two nearly equal bodies swapped. 2005 EF298's 170° is a miss: the fit stopped at the inner edge of the window on a faint false source. The wider window gives 294° in that exposure.

Objects with no known moon: 50 visits with four exposures. The fit still returns a second source for every one (flux ratio mostly 2–12%, median 4%), at the inner edge of the window in 177 of 196 exposures, and its direction changes between exposures by about 100° (middle half 80–150°).

Direction rule: all four exposures within 10° of their mean direction. Strict version: also no exposure within 0.03″ of the window's inner edge.

* Plain rule: 2 of 50 no-moon visits pass. One is 2003 FY128 (±9.5°, at the inner edge in 3 of 4 exposures, 1–6%). The cause is not known: it could be pixel effects that happened to line up, a defect of that visit, or a faint close companion. Split into three wavelength bands, 8 of its 12 fits keep that direction, against 12 of 12 for 2004 NT33 and 11 of 12 for 2002 UX25. The other is the January 2023 visit of 2005 QU182, where a bright stripe crosses the image and the fit locks onto the stripe; the July 2023 repeat is clean and does not pass.
* Strict rule: only that stripe image passes. Setting it aside, 0 of 49.
* 2004 NT33 and Lempo pass the strict rule. 2002 UX25 passes the plain rule. Borasisi and 2005 EF298 fail both, because of their one odd exposure, so the rule can miss a real companion.

The 81-object search (../../search) agrees where it can reach: Mors–Somnus is found at 1.12″, PA 80° (orbit: 1.09″, PA 78°), and 2001 QY297 at 0.41″, PA 76° (orbit: 0.38″, PA 256°, the same line with the other member taken as the main body). The spot it lists beside 2002 UX25 (0.25″, PA 143°) lies in the direction of the known moon (PA 147°), further out and fainter than the moon; the search ignores anything inside 0.25″, so this is probably the moon's outer edge.

## Limits

* The direction rule was noticed after the first 17 objects had been run. It was written down before the other objects were run. The stripe in the 2005 QU182 image was identified by eye after it passed.
* Below about 0.2″ the fit gives a direction but no usable separation or brightness. With a wider window (0.10–0.50″, columns `wide_*` in fits.csv) every object, with or without a moon, gets a close-in second source at 0.10–0.16″ with a large flux ratio. Two of NT33's four exposures do this too. Undersampling of the core at 0.1″ per pixel is the likely cause.
* Per exposure, NT33's flux ratio (5–11%) is inside the no-moon range (mostly 2–12%), so brightness alone does not separate them. In the combined cube it was 9% against at most 3% for the comparison objects (../NT33-review).
* With two exposures the direction rule says little: 1999 KR16 has no known moon and its two exposures agree to 3°. Salacia counts only because the direction matches the orbit.
* 2007 UK126's moon (3% as bright) is not recovered. Varda's (0.13–0.14″) matches loosely. 2001 QY297 and Mors–Somnus are too wide and too equal for this fit; only the search finds them.
* Correction, 22 December 2026: 2005 EF298 and 2002 MS4 were first counted as having no known moon. Both are in Johnston's archive under their names (ǂKá̦gára and ǃHãunu; Máni, whose companion was announced in May 2026). The counts above are corrected. 2002 MS4 has two exposures and was never in them.
* Typhon (0.08″), Huya and Sila–Nunam are too close to test. Quaoar's and Gonggong's moons are too faint, and their pages give no single orbit.
* "No known moon" means not listed in Johnston's archive of asteroids with satellites (linked in ../NT33-review) in its 13 December 2026 version. 2002 TC302, one of the nine comparison objects of the earlier checks, is listed there for a suspected close companion that has not been imaged; summarize.py counts it with the known multiples, and the picture leaves it out.
* Lempo is a triple. The prediction integrates three point masses from the best fit of [Ragozzine et al. 2024](https://arxiv.org/abs/2403.12785) with the outer moon's six elements refitted to the nine Hubble positions of [Benecchi et al. 2010](https://arxiv.org/abs/0912.2074) (χ² 7.6 for 12 degrees of freedom; refitted elements inside the 2024 paper's ranges). Masses and the inner orbit are fixed as printed, and no J2 is included. The mean longitude printed in the 2010 paper's Table 4 does not reproduce that paper's own positions with this code; the 2024 mean anomaly does.
* The fit, the comparison images and the candidate all come from the same instrument mode, so a fault of the mode that only shows for some objects is not excluded.

## How it was done

1. orbits.json: published orbits from [Grundy's binary pages](https://web.archive.org/web/2025/http://www2.lowell.edu/users/grundy/tnbs/status.html) (archived copies; the live site was down) and, for Varda, [Grundy et al. 2015](https://arxiv.org/abs/1505.00510). The Hubble positions listed on those pages are included.
2. orbit.py: sky offset of the moon on a given date, with light time. It reproduces the pages' Hubble positions to 0.001–0.02″ (median per object). Phase drift since each orbit's epoch moves the predictions by at most 0.02″.
3. eph.py: position and distance of each object from Webb at mid-visit ([JPL Horizons](https://ssd.jpl.nasa.gov/horizons/)), saved in eph.json.
4. fits.py: the pair fit on all 300 PRISM exposures, both windows. Output fits.csv.
5. lempo.py: the three-body prediction. Output lempo_prediction.json.
6. summarize.py: one row per visit in ../../measurements/known-moons-test.csv, and the rule counts.
7. plot.py: ../../images/nt33-known-moons-test.png. The no-moon objects shown are eight of the nine comparison objects of ../NT33-review, chosen before this test, 2010 VZ98 and 2003 FY128. 2010 VZ98 replaced 2002 TC302 on 22 December 2026: it is the next no-moon object with four exposures in visit order.
8. search_compare.py: the comparison with the search output.
9. slice_axis.py: for each exposure, the angle between the fitted direction and the IFU slices, and the direction in which the single-source fit is widest. Output slice_axis.csv, used in ../NT33-glare.

## Reproduction

Download the cubes first (`python3 download.py` in ../../search), then here:

```sh
python3 -m pip install -r requirements.txt
python3 orbit.py
python3 fits.py
python3 lempo.py
python3 summarize.py
python3 plot.py
python3 slice_axis.py
```

eph.py needs network access and is only needed to rebuild eph.json. search_compare.py needs the search to have been run.
