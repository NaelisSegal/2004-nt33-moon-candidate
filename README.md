# Searching public Webb images for hidden moons

I used Claude to scan public James Webb images of 81 distant icy objects, out past Neptune, for a faint second point of light beside each one: a moon or a partner nobody has reported. This repo is about how that scan works, what it found, and how the strongest result was checked.

The strongest result was a faint spot beside 2004 NT33. Someone else had already reported the same candidate on [Skydex](https://github.com/macrogrants/skydex/pull/2007) on 17 December 2026, before this repo was published, so this is not a claim to have discovered it first. Nothing here is confirmed.

## How the scan works

1. Take every public Webb NIRSpec prism image of a distant object (programmes 1191, 1272, 1273, 2418 and 4665).
2. Model the main object's own light, including the glare around it, and take it away.
3. Look for a second point of light that stays put in every exposure, is point-like, and shows up in both the bluer and redder halves of the spectrum.
4. Add fake companions at known spots, to see what the scan can and can't pick up.

The rules and thresholds were written down before the results for most objects were looked at. [The scan in detail](search/README.md), with the frozen rules in [PLAN2.md](search/PLAN2.md).

It finds known pairs such as Mors–Somnus and 2001 QY297 where their orbits put them. It misses the moons of Gonggong and Quaoar, which are too faint or too close in. Further out from each object it gives quite a few false alarms, so anything it flags needs its own checks.

## What it found

**2004 NT33**, an object about 420 km wide. Images from December 2022 and November 2024 both show a faint spot right beside it, about 12% as bright in the same infrared band.

![2004 NT33 in 2022 and 2024, with a different object for comparison](images/nt33-simple.png)

| | 6 December 2022 | 7 November 2024 |
|---|---|---|
| Distance from 2004 NT33 on the sky | 0.25″ | 0.22″ |
| Same, in kilometres | about 7,200 km | about 6,400 km |
| Direction, from north through east | 186° | 20° |
| Brightness compared with 2004 NT33 (3.35–4.35 µm) | 11.5% | 11.7% |
| Exposures it shows up in | 4 of 4 | 4 of 4 |

**2005 TB190.** A weaker spot also came up beside 2005 TB190. It hasn't had the checks below, and the scan's numbers for it aren't in this repo yet.

## Checks on the 2004 NT33 spot

**Not just a reflection.** In the colours that water ice absorbs, NT33 dims much more than the spot does, in both years. A reflection of NT33 would dim along with it. The spot also stays at about the same distance in every colour, while glare would spread out. [Details and limits](checks/NT33-ice-band/README.md).

![The spot's brightness and distance against wavelength](images/nt33-ice-band.png)

**Test on known moons.** The same fit was run on objects whose moons are already known. It finds the moons of Lempo, 2002 UX25, Salacia and Borasisi in the directions their published orbits give. On 49 objects with no known moon it finds nothing that holds steady from one exposure to the next the way the spot beside 2004 NT33 does. [Details and limits](checks/NT33-known-moons/README.md).

![The direction found in each exposure, for known moons, 2004 NT33 and objects with no known moon](images/nt33-known-moons-test.png)

**Glare from other objects.** Taking away the glare measured around other objects still leaves the spot, at 11.5% in 2022 and 11.7% in 2024, while the same test on those objects leaves at most 3.2%. This argues against ordinary glare but can't rule out a flaw found only in NT33's own exposures. [Details and limits](checks/NT33-glare/README.md).

## Pictures

- [All 8 exposures of 2004 NT33](images/nt33-all-8-exposures.png)
- [Taking away the glare measured from other objects](images/nt33-glare-test.png)
- [Fitting one source or two](images/nt33-one-or-two-sources.png)
- [Testing the method on known moons](images/nt33-known-moons-test.png)

## What's here

- `search/`: the scan of 81 objects, with code
- `checks/`: the checks on the 2004 NT33 spot, with code and [technical notes](checks/NT33-review/README.md)
- `measurements/`: the spot's position in each exposure, the glare test numbers, and the known-moon test numbers
- `images/`: the pictures

## Data

The images come from the James Webb Space Telescope through the public [MAST archive](https://mast.stsci.edu/). The scan used programmes 1191, 1272, 1273, 2418 and 4665. The November 2024 images of 2004 NT33 are from programme 4627 (PI Michael E. Brown). Programme 2418 is led by Noemí Pinilla-Alonso.
