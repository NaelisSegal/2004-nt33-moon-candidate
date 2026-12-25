# The same search on 23 more objects

Part of [Looking for moons and gas around distant icy worlds](../../README.md). It follows the [first search of 81 objects](../../search/README.md).

**No new moon turned up.** After 2004 NT33, I had Claude run the same search, unchanged, on 23 more distant objects with public Webb images. The rules were written before any of the images were opened ([HYPOTHESIS.md](HYPOTHESIS.md)).

A spot had to be at least 0.25″ from the object, 5 times the noise, and present in at least 3 of 4 exposures. It was only followed up if it then held the same direction in all four exposures, as the spot beside 2004 NT33 does.

## Known moons first

Five of the 23 have a companion already on record. One of those, 2011 JY31, is far too close a pair to see here, so it tests nothing. The other four:

| Object | Expected | Found by the search |
|---|---|---|
| Orcus (its moon Vanth) | 0.22″, direction 142° | 0.25″, 143° |
| 2001 XR254 | about 0.30″, direction 303° or 123° | 0.32″, 309° |
| 2016 BP81 | direction not predictable | 0.47″, 212° |
| 2003 HG57 | direction not predictable | **missed**: the object is barely visible in these images |

The search doesn't look closer than 0.25″, so it picked Vanth up right at that edge.

## Nothing seen beside these 15

1992 QB1, 2002 WL21, 2006 QE181, 2006 RJ103, 2007 VL305, 2008 LC18, 2010 TS191, 2011 SO277, 2011 UG412, 2011 WG157, 2013 GD138, 2013 UB18, 2013 VX30, 2015 GM58, 2015 VE169

Going by the noise in the images, a moon 0.3″ away should have shown up if it was at least 0.7% to 1.9% as bright as the object, depending on the object ([limits.csv](limits.csv)).

## Images that can't answer the question

- **2011 HM102:** image faults in both visits.
- **2013 KY18:** a crowded field of stars.
- **2011 JY31:** barely visible. Its two flagged spots are 2.6″ away at the image edge, next to a stronger dark spot, so they are image faults.
- **Varuna:** only two exposures, and they aren't clean.

## Limits

- The brightness limits come from the noise alone. No fake moons were planted in these images to check them, so the real limits may be worse.
- The follow-up direction test is much less sensitive than the search. With fake moons planted beside 7 objects from the first search, it passed 5 of 7 at 5% of the object's brightness, and none at 1% or 2%. A faint moon could have been flagged and then dropped.
- Moons closer than 0.25″ (about 5,000 to 8,700 km, depending on the object) would be missed.
- Each object was seen at only one or two times. A moon that was in front of, behind, or very close to its object then would not show.
- A weaker third spot beside 2016 BP81 (1.74″, 5.5 times the noise) was listed and not followed up. The search gives a fair number of false alarms that far out.

## Files

- `results/search_report.txt`: everything the search flagged. It also lists objects from the first search, which were rerun because the search compares objects with each other.
- `results/strong_new.csv`: the direction test, exposure by exposure
- `results/predicted_positions.txt`: where known moons should have been
- `limits.csv`: the noise limits for the 15 objects
- `src/`: the scripts. They expect a copy of this repository in a folder called `repo` beside `src`, and the Webb files from `files_new.txt` in `data`. `get.py` downloads them, `run_search.py` runs the search, and `strong.py` then `judge.py` run the direction test.

## Data

James Webb Space Telescope, NIRSpec, through the public [MAST archive](https://mast.stsci.edu/): programmes 1231 (PI Aurélie Guilbert-Lepoutre), 1254 (PI Alex Parker), 2550 (PI Larissa Markwardt), 3991 (PI Will Grundy) and 5940 (PI Ian Wong).
