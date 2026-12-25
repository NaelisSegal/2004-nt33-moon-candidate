# The spot's brightness and distance, step by step in wavelength

Part of [Looking for moons and gas around distant icy worlds](../../README.md). This page tests one candidate, [the spot beside 2004 NT33](../NT33-summary/README.md).

22 December 2026. A re-measurement from the exposure cubes with code written separately from the other checks. It was done by an AI (Claude), on the same Webb exposures, so it is not outside confirmation.

Two questions. Does the spot dim along with 2004 NT33 where water ice absorbs light, as a reflection of NT33 would? And does its distance grow with wavelength, as a diffraction pattern would?

![The spot's brightness and distance against wavelength](../../images/nt33-ice-band.png)

## Result

| Band (µm) | Spot / NT33, 2022 | Spot / NT33, 2024 |
| --- | --- | --- |
| 2.9–3.0 (ice band) | 22 ± 2% | 28 ± 1% |
| 3.0–3.1 (ice band) | 18 ± 2% | 19 ± 1% |
| 3.1–3.2 | 10 ± 1% | 17 ± 1% |
| 3.4–3.7 | 10.1 ± 0.4% | 11.7 ± 0.1% |

* The ratio more than doubles in the ice band in both visits, which used different gratings (PRISM in 2022, G395M in 2024). This is the pattern ../NT33-review found in two bands, now in finer steps. A plain reflection of NT33 would keep a constant ratio.
* The distance stays at 0.22–0.28″ from 0.8 to 5.2 µm in 2022 and 0.22–0.23″ from 2.9 to 5.2 µm in 2024. A diffraction pattern would grow about sixfold between 0.8 and 5.2 µm.
* At the same place beside 46 objects with no known moon, measured the same way in 2022's mode, 90% of the leftovers lie between −4% and +9% in every step, and between −2% and +2% below 2.9 µm.

## Limits

* The errors are the scatter of the four exposures only. They leave out errors in the glare subtraction, so the two years can differ by more than the errors, as they do at 3.1–3.2 µm.
* For 2024 only two comparison objects were available, so no range is given.
* The brightness is measured at the positions found in ../NT33-review, and the distance is fitted close to them. This is not a new search.
* Four visits were set aside by eye because a star or a bright stripe crosses the image: 2005 QU182 (January 2023), 2007 OC10, 2010 KR59 and 2003 UR292.
* This does not show that the spot is bound to NT33, and it gives no composition.

## Reproduction

Download the cubes first (`python3 download.py` in ../../search), then here:

```sh
python3 -m pip install -r requirements.txt
python3 spectrum.py
python3 plot.py
```

All values are in spectrum.csv.
