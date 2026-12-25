# Looking for moons and gas around distant icy worlds

The James Webb Space Telescope has looked at many small, icy worlds out around Neptune and beyond, and the images are public. I used Claude to search them for two things: bright moons, and gas leaking into space.

The analysis was done by an AI (Claude), and has not been confirmed by a professional astronomer.

## Finding bright moons

A moon close to one of these objects is hidden in its glare. The search takes away the object's own light, then looks for a second point of light beside it. The point has to show up in at least three of four exposures and stay with the object as it moves.

It was run on 104 objects: [81 first](search/README.md), then [23 more](checks/23-more-objects/README.md) with the same method.

### It finds moons we already know about

| Object | What it found |
|---|---|
| Orcus | Its moon Vanth, 1° from the expected direction |
| 2001 XR254 | Its partner, 6° from the expected direction |
| 2016 BP81 | Its partner. The direction couldn't be predicted |
| Lempo, 2002 UX25, Salacia, Borasisi | Their moons, in about the right directions, using the closer follow-up test |

![The direction found in each exposure, for known moons, 2004 NT33 and objects with no known moon](images/nt33-known-moons-test.png)

It misses faint or very close moons, like those of Gonggong and Quaoar, and it missed the partner of 2003 HG57, which is barely visible in the images. So finding nothing means no *bright* moon, not no moon. [More on the known-moon test](checks/NT33-known-moons/README.md).

### What it found

| Object | What's there | How sure |
|---|---|---|
| [2004 NT33](checks/NT33-summary/README.md) | A spot about 12% as bright, seen in 2022 and 2024 | Strong candidate, not confirmed. Krishiv Thakuria [reported it first](https://skydex.org/2004-nt33-companion); I found it separately |
| [2005 TB190](checks/TB190-faint-spot/README.md) | A spot about 1% as bright, seen on one date | A maybe. It could still be leftover glare, and Hubble images from 2010 show nothing there, though they would often miss something this faint |

![2004 NT33 (top) and 2005 TB190 (bottom), each exposure and the average](checks/TB190-faint-spot/look.png)

No new moon turned up among the 23 later objects.

## Looking for gas

The [gas search](checks/gas-search/README.md) looked for a faint glow of carbon dioxide, methane or carbon monoxide around about 100 objects, mostly the same ones.

It finds the gas around bodies already known to leak it, such as Chiron and comet 450P/LONEOS, in about the published amounts. It found no new leak. For objects closer than 25 au that is a useful limit. Farther out it is a weak one.

![CO2 glow around comet 450P/LONEOS in four exposures](checks/gas-search/results/map_LONEOS_PRISM_CO2.png)

## What's here

- `search/`: the moon search, with code
- `checks/23-more-objects/`: the same search on 23 more objects
- `checks/gas-search/`: the gas search
- `checks/NT33-summary/`: the 2004 NT33 candidate. The other `checks/NT33-*` folders, `images/` and `measurements/` are its detailed tests
- `checks/TB190-faint-spot/`: the 2005 TB190 spot

## Data

James Webb Space Telescope, through the public [MAST archive](https://mast.stsci.edu/). The programmes are listed with each search.
