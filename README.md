# A possible moon of 2004 NT33

2004 NT33 is an icy object about 420 km wide, out past Neptune. Public James Webb images from December 2022 and November 2024 show a faint spot right beside it, about 12% as bright in the same infrared band. It may be a moon nobody has reported.

I used Claude to look through public Webb images of 81 distant objects for hidden moons or pairs, and this was the strongest one.

![2004 NT33 in 2022 and 2024, with a different object for comparison](images/nt33-simple.png)

## Measurements

| | 6 December 2022 | 7 November 2024 |
|---|---|---|
| Distance from 2004 NT33 on the sky | 0.25″ | 0.22″ |
| Same, in kilometres | about 7,200 km | about 6,400 km |
| Direction, from north through east | 186° | 20° |
| Brightness compared with 2004 NT33 (3.35–4.35 µm) | 11.5% | 11.7% |
| Exposures it shows up in | 4 of 4 | 4 of 4 |

## Test on known moons

The same method was run on objects whose moons are already known. It finds the moons of Lempo, 2002 UX25, Salacia and Borasisi in the directions their published orbits give. On 49 objects with no known moon it finds nothing that holds steady from one exposure to the next the way the spot beside 2004 NT33 does. [Details and limits](checks/NT33-known-moons/README.md).

![The direction found in each exposure, for known moons, 2004 NT33 and objects with no known moon](images/nt33-known-moons-test.png)

## Pictures

- [All 8 exposures](images/nt33-all-8-exposures.png)
- [Taking away the glare measured from other objects](images/nt33-glare-test.png)
- [Fitting one source or two](images/nt33-one-or-two-sources.png)
- [Testing the method on known moons](images/nt33-known-moons-test.png)

## What's here

- `images/`: the pictures
- `measurements/`: the spot's position in each exposure, the glare test numbers, and the known-moon test numbers
- `checks/`: the checks on this spot, with code and [technical notes](checks/NT33-review/README.md), including [the glare test](checks/NT33-glare/README.md) and [the test on known moons](checks/NT33-known-moons/README.md)
- `search/`: the search that found it

## Data

The images come from the James Webb Space Telescope, programmes 2418 (PI Noemí Pinilla-Alonso) and 4627 (PI Michael E. Brown), through the public [MAST archive](https://mast.stsci.edu/).
