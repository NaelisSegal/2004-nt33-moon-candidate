# Looking for gas around small icy worlds

Part of [Looking for moons and gas around distant icy worlds](../../README.md).

**No new gas leak found.** I had Claude look for a faint glow of gas beside about 100 distant objects in public James Webb data: carbon dioxide (CO2), methane (CH4) and carbon monoxide (CO). The rules were written before the search ([HYPOTHESIS.md](HYPOTHESIS.md)), and every later change is listed there. One correction was made after seeing the search results.

## It finds gas where gas is known

| Object | Distance from the Sun | Gas | Found here, molecules per second | Published |
|---|---|---|---|---|
| Chiron, 2024 | 18.7 au | methane | 1.7 × 10²⁷ | 1.55 × 10²⁷ |
| 450P/LONEOS | 7.2 au | CO2 | 6.9 × 10²⁴ | 7.0 × 10²⁴ |
| 39P/Oterma | 5.8 au | CO2 | 8 × 10²³ | 6.0 × 10²³ |

It also found gas around 29P, 423P, C/2014 UN271 and C/2014 OG392. It missed Chiron's CO2 in the 2024 data, and saw nothing beside Makemake, whose gas is probably held too close to the surface for this method.

![CO2 glow around comet 450P/LONEOS in four exposures](results/map_LONEOS_PRISM_CO2.png)

## What the search says

- **Closer than 25 au:** a useful limit. For CO2, a leak bigger than about 10²⁵ to 10²⁶ molecules per second would probably have been seen.
- **Farther out:** a weak limit. It rules out large patches of bare methane or CO ice, tens to hundreds of square kilometres, but a slow leak from inside a small body would be missed.
- **Two spots were looked at more closely**, 2012 VP113 (CO) and 2010 VZ98 (methane). Neither is convincing.

Limits for every object are in [results/limits.csv](results/limits.csv).

## Limits of the method

- It sees gas escaping around an object, not a thin atmosphere held close to the surface. Nitrogen and argon can't be seen here.
- Adding many objects together was meant to reach fainter gas, but showed a fault: the total came out clearly negative, which gas can't be. A correction fixed only part of it, so a real, faint CO glow could be hidden.
- It does not answer whether distant small bodies have run out of CO and methane.
- An earlier, quicker try on six objects also found nothing, but failed one of its own tests (Makemake's methane). This search replaces it.
- The work was done by an AI (Claude) and has not been checked by a professional astronomer.

## Files

- `src/`: the scripts. They were run from a working folder with the downloaded Webb files, so paths may need changing.
- `results/`: known objects (`known_*`), the search (`search_*`, `grating_*`), planted test signals (`plant_*`), false alarms and limits. `v1` is before the later correction, `v3` after it.

## Data

James Webb Space Telescope, NIRSpec, through the public [MAST archive](https://mast.stsci.edu/): programmes 1191, 1231, 1254, 1272, 1273, 2416, 2418, 2550, 2747, 3991, 4621, 4627, 4665, 5940, 9453 and 9481.

## Related work

2002 XV93 ([arXiv 2605.29206](https://arxiv.org/abs/2605.29206)), Chiron ([2605.23038](https://arxiv.org/abs/2605.23038)), 450P ([2605.24260](https://arxiv.org/abs/2605.24260)), 39P ([2309.11486](https://arxiv.org/abs/2309.11486)), Makemake ([2509.06772](https://arxiv.org/abs/2509.06772)).
