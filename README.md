# Looking for moons and gas around distant icy worlds

The James Webb Space Telescope has looked at many small, icy worlds out around Neptune and beyond, and the images are public. I used Claude to search them for two things: hidden moons, and gas leaking into space.

| Search | Objects | Result |
|---|---|---|
| [Moons, first search](search/README.md) | 81 | One strong candidate, beside [2004 NT33](#the-strongest-find-2004-nt33) |
| [Moons, second search](checks/23-more-objects/README.md) | 23 more | No new moon |
| [Gas](checks/gas-search/README.md) | about 100 | No new leak. Gas found on objects already known to have it |

The analysis was done by an AI (Claude), and has not been confirmed by a professional astronomer.

## The strongest find: 2004 NT33

2004 NT33 is an icy object about 420 km wide, out past Neptune. Public James Webb images from December 2022 and November 2024 show a faint spot right beside it, about 12% as bright in the same infrared band. It may be a moon.

Krishiv Thakuria reported the same candidate first ([Skydex, 17 December 2026](https://skydex.org/2004-nt33-companion)). I found it separately and learned of their work afterwards.

![2004 NT33 in 2022 and 2024, with a different object for comparison](images/nt33-simple.png)

### Measurements

| | 6 December 2022 | 7 November 2024 |
|---|---|---|
| Distance from 2004 NT33 on the sky | 0.25″ | 0.22″ |
| Same, in kilometres | about 7,200 km | about 6,400 km |
| Direction, from north through east | 186° | 20° |
| Brightness compared with 2004 NT33 (3.35–4.35 µm) | 11.5% | 11.7% |
| Exposures it shows up in | 4 of 4 | 4 of 4 |

### Not just a reflection

In the colours that water ice absorbs, NT33 dims much more than the spot does, in both years. A reflection of NT33 would dim along with it. The spot also stays at about the same distance in every colour, while glare would spread out. [Details and limits](checks/NT33-ice-band/README.md).

![The spot's brightness and distance against wavelength](images/nt33-ice-band.png)

### Test on known moons

The same method was run on objects whose moons are already known. It finds the moons of Lempo, 2002 UX25, Salacia and Borasisi in the directions their published orbits give. On 49 objects with no known moon it finds nothing that holds steady from one exposure to the next the way the spot beside 2004 NT33 does. [Details and limits](checks/NT33-known-moons/README.md).

![The direction found in each exposure, for known moons, 2004 NT33 and objects with no known moon](images/nt33-known-moons-test.png)

### More pictures

- [All 8 exposures](images/nt33-all-8-exposures.png)
- [Taking away the glare measured from other objects](images/nt33-glare-test.png)
- [Fitting one source or two](images/nt33-one-or-two-sources.png)
- [Testing the method on known moons](images/nt33-known-moons-test.png)

### Older pictures

Gemini images from 2009 show a [hint of the same thing](checks/NT33-gemini/README.md), but not proof.

## What's here

- `search/`: the first moon search, 81 objects
- `checks/23-more-objects/`: the same moon search on 23 more
- `checks/gas-search/`: the gas search
- `checks/NT33-*/`: tests of the spot beside 2004 NT33, with code: [technical notes](checks/NT33-review/README.md), [glare](checks/NT33-glare/README.md), [known moons](checks/NT33-known-moons/README.md), [ice band](checks/NT33-ice-band/README.md) and [Gemini](checks/NT33-gemini/README.md)
- `measurements/` and `images/`: numbers and pictures for 2004 NT33

## Data

James Webb Space Telescope, through the public [MAST archive](https://mast.stsci.edu/). The 2004 NT33 images come from programmes 2418 (PI Noemí Pinilla-Alonso) and 4627 (PI Michael E. Brown). The other programmes are listed with each search.
