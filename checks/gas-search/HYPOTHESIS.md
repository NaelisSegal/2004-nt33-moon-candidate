# Gas glow beside small icy worlds (second try). Written 24 Dec 2026, about 11:25, before measuring any search object.
What had been seen: the results of the first try (icy-air, light on top of six of the objects); cube headers; no image or halo of any object.
The temperature section was added at the coordinator's request, also before any search object was opened.

**Idea:** some icy bodies far from the Sun, thought to be inactive, are quietly leaking gas. The gas would spread out and glow beside
the object at that gas's wavelength, in public Webb cubes nobody has checked this way.
Gases: carbon dioxide (CO2, 4.26 um), methane (CH4, 3.31 um), carbon monoxide (CO, 4.67 um).

## Which gas to expect, by temperature (src/sublime.py, results/sublimation.txt)
Rate at which bare ice evaporates from a dark 100 km body, whole sunlit face covered (the most generous case), molecules/s:

| au | noon temperature | CO2 | CH4 | CO |
|---|---|---|---|---|
| 10 | 127 K | 1e30 | 6e30 | 8e30 |
| 15 | 104 K | 2e29 | 3e30 | 3e30 |
| 20 | 90 K | 2e28 | 1.5e30 | 2e30 |
| 25 | 80 K | 4e26 | 9e29 | 1e30 |
| 30 | 73 K | 7e24 | 6e29 | 8e29 |
| 40 | 63 K | 7e21 | 3e29 | 4e29 |

So CO2 dies off steeply between 20 and 30 au. (Subsolar CO2 evaporation is also how the Chiron paper explains CO2 at 18.7 au.) The cut is
farther out than the 10-15 au first suggested, because a dark surface at noon is much warmer than the body's average. Fixed groups:
- **Group a, nearer: under 25 au when observed. CO2 is the first target**; CH4 and CO also tried. Sub-groups under 15 au, 15-25 au.
- **Group b, distant: 25 au and beyond. CH4 and CO are the targets. CO2 should be absent and is the built-in check:** a CO2 "glow" there
  points to an ice or glare fault first. (Neptune Trojans near 30 au fall in b.)

**What a null in b could bear on:** whether small distant bodies have run out of CO and methane while Oort cloud comets have not. Models disagree:
bare hypervolatile ice gone in 10-100 million years (Steckloff et al. 2021; Lisse et al., https://arxiv.org/abs/2009.02277, https://arxiv.org/abs/2203.08888), or kept
inside for billions of years (Birch & Umurhan, https://arxiv.org/abs/2309.08862; Kral et al.); Parhi & Prialnik https://arxiv.org/abs/2304.04482 have CO gone, methane left at depth.
Yardsticks, written in advance: a 100 km body leaking 1% of its mass as CO steadily over 4.5 billion years gives about 8e23 molecules/s;
a 500 km body about 1e26. One square km of bare CO or CH4 ice at 40 au gives about 5e25. So limits near 1e26-1e27 can exclude a few to tens of km2 of bare ice
but not a slow leak from inside a small body. We will say plainly which side the limits land.

## Prior work (checked 24 Dec 2026)
- 39P/Oterma, 5.82 au: CO2 about 6e23/s (https://arxiv.org/abs/2309.11486); they saw no gas outside the object's own disc of light.
- 450P/LONEOS: CO2 7.0e24/s, spread evenly; CO at most 5.2e24 (https://arxiv.org/abs/2605.24260).
- Chiron, 18.7 au, Jan 2024: CH4 1.55e27/s, CO2 1.0e26/s, both mapped as extended (https://arxiv.org/abs/2605.23038).
- 2002 XV93: no CH4 or CO on the object, and its brightness profile over 3.25-3.40 um shows no CH4 halo (https://arxiv.org/abs/2605.29206).
  The closest thing to this search: one object, one gas, no leak rate for the halo.
- Makemake: CH4 gas; bound or escaping both fit; no map (https://arxiv.org/abs/2509.06772).
- Active centaurs of programme 2416 (39P, 450P, 423P, 29P, LD2, C/2014 OG392): several known only from abstracts.
- Radio CO limits: centaurs 1.2-2.1e27/s (Drahus et al. 2017); KBOs 1-5e28 (Bockelee-Morvan et al. 2001); also Jewitt et al. 2008.
- Licandro et al. 2024 (five inactive centaurs): spectra "uncontaminated" by activity; the preprint gives no gas limits.
- DiSCo papers (e.g. https://doi.org/10.1038/s41550-024-02276-x): ices. No gas limits or gas stack found.
- skydex.org index: nothing on this (its SPHEREx comet and asteroid spectra are different data).
Open, as far as I can find: the halo search on the ~90 "inactive" objects, singly and stacked, with leak rates. Not found is not proof of not done.

## Data
On disk: about 98 objects in PRISM (moons-23/data), 9 in G395M (icy-air/data). Downloads: known gas emitters only (2416, 2747, 4621, maybe Makemake 9453).

## Method (settle on known objects, then freeze)
Each exposure on its own. At each wavelength: image = (object's light profile) x brightness + flat background + halo.
The profile comes from the same exposure at wavelengths on BOTH sides, with a gap, and may change linearly with wavelength.
Brightness is free at every wavelength, so an ice band dimming the object cannot by itself make a halo.
Halo shape: 1/distance blurred by the exposure's own profile. Pixels weighted by their noise at other wavelengths (this turns down the rippling core).
Result: a "halo spectrum", halo brightness against wavelength. Gas is a bump at its wavelength.
Early check: is PRISM sharp enough for CH4 and CO, or only CO2?

## If gas is there
A bump at the gas wavelength with the instrument's width, in each exposure, on several sides of the object.
## If not
The halo spectrum there is no different from wrong wavelengths.
## Ordinary look-alikes
- Profile widening with wavelength: both-sided profile; leaks would show at wrong wavelengths too.
- Core ripples: differ between exposures and wavelengths.
- Ice band edges: light off-centre in a slit is shifted slightly in wavelength, so a sharp ice edge can leave one side up, the other down.
  Tests: opposite sides both positive; does strength follow ice depth; CO2 in group b.
- Background star or galaxy: moves against the object, one-sided, light at all wavelengths.
- Cosmic rays, bad pixels: one exposure.
- Sky: flat, in the background term. Known companions: in the object's own profile.

## Rules
1. Strength = bump / scatter of the same measurement at wrong wavelengths, same object.
2. CANDIDATE: 5 or more; positive in at least 3 of 4 exposures (both if 2); strongest within one resolution step of the gas wavelength;
   positive in at least 3 of 4 quadrants; no background source on it. "Look closer": 3.5 to 5, rest true. CO2 in group b is a fault until proven otherwise.
3. Known emitters must show it (39P, 450P, Chiron; other active bodies as reported). XV93 must show nothing in CH4 and CO.
   Makemake: escape speed about 700-800 m/s against roughly 230 m/s for methane at 40 K, so a bound layer far smaller than a pixel is likely; not required to show.
4. Planted halos in at least 20 ordinary objects give the smallest leak found. A null counts only down to that.
5. Stacks fixed now: all of a; a under 15 au; a 15-25 au; all of b; b in thirds of CO2 ice depth measured on the object. Three gases each.
   Noise-weighted average in molecules/s, each object once. Need 4 or more; must survive dropping any one object. (The stack over a+b is only reported, not judged.)
6. Leak rate from the 1/distance law, gas speed 580 m/s / sqrt(au) as in the Chiron paper; no optical depth correction.
Active bodies never go into the stacks.

## Log of changes
- 11:25 Temperature groups added before any object was measured (coordinator). The earlier draft, never saved, had cuts at 20 and 35 au.
- 11:28 Tuning on known objects only (six active bodies of 2416, C/2014 UN271, 2002 XV93 in PRISM). Seen: 450P's CO2 halo at once, right place, about 7.9e24/s (published 7.0e24).
  The halo reading is a little above zero at ALL wavelengths (noise in the profile leaves some object light over), so the median of nearby wrong wavelengths is now subtracted.
  Exposures are weighted by their own scatter at wrong wavelengths. No search object opened.
- 11:44 Several faint objects had been centred wrongly (39P on a galaxy and on a glowing shutter stripe). Centres now come from the predicted sky position,
  one common offset per object, and a test for round spots (src/centers.py). This needed a look at plain 1-2.4 um pictures of ALL objects, search objects too, but no gas wavelength.
  Left out from here on, for reasons seen in those pictures: 2011 JY31 and 2003 HG57 (barely visible), 2013 KY18 (crowded star field), 2010 KR59 (bright star beside it), LD2 (at the edge of the field; an active body anyway).
  The published 39P paper saw no gas outside the object, and at its published rate our noise makes it about a 2 sigma case, so 39P is a "should be weak" check, not a must.
- 11:50 Settings chosen on known objects (results/tune.txt): no ripple shapes removed (it did not help); the innermost 0.15" ignored for CH4 and CO, not for CO2
  (cuts the CH4 noise on XV93 about 8 times, keeps the CO2 signals of 39P and 423P). Allowed wavelength offsets, from the known emitters: CO2 0.02, CH4 0.03, CO 0.05 um.
  Seen by then: 450P CO2 6.9e24/s (published 7.0e24); 39P CO2 8e23 (published 6e23); C/2014 UN271 CO2 and CO, 29P all three, C/2014 OG392 CO, 423P CO2 found; XV93 nothing.
  39P also gave a false -3.4 to -3.8 at CH4 with galaxies in the field, so readings near 3.5 happen by chance when the field is not clean.
- 12:04 Grating check on known objects: Chiron CH4 1.7e27/s (published 1.55e27) at 8.5, CO2 1.4e26 (published 1.0e26) at 5.6, both exposures; XV93 nothing; Makemake nothing beside the object.
  FROZEN: src/halo.py, series.py, comb.py, stack.py, centers.json (results/frozen.sha1). Group b CO2 ice depth thirds are computed by stack.py from on-object light. Search starts now.
- 12:22 FIRST SEARCH RUN SEEN (results/search_v1.txt). No object passes. But the readings at CO2 and CO are too NEGATIVE, more so the deeper the object's CO2 ice band
  (group b CO2 stack -5.0, deepest-ice third -5.9; CO -8.0). Negative gas is impossible, so this is a fault in the method, and the built-in check caught it.
  Reason: the small positive leftover at all wavelengths is object light, so it should shrink where ice makes the object dark; I subtracted a constant level instead.
  CHANGE (comb.py v2): the level taken off is a fixed fraction of the object's own brightness at that wavelength, the fraction measured at the same wrong wavelengths.
  This is a change made AFTER seeing search objects. It is judged by: known emitters still right, and CO2 in group b going to zero.
- 12:32 v2 FAILED on known emitters (450P CO2 fell to 3.0e24 because the gas's own light raised the brightness it was scaled by). v3: the same correction, but it may only lower the level, never raise it.
  v3 gives the known emitters back (450P 6.8e24, 39P 7.9e23, Chiron 1.7e27 and 1.4e26). CO2 in group b improves (-5.0 to -3.0) but is not zero; CO stays too negative with deep-ice objects.
  v3 also gives XV93 a false CH4 reading of 3.6 in PRISM (8e26/s), where the sharper grating shows nothing down to 1.9e26 (1 sigma). So neither version is clean.
  RULE ADDED: a candidate must pass in BOTH v1 (constant level) and v3 (scaled level); limits use whichever is worse. Stacks are judged the same way,
  and a stack is worth no more than the size of the false negative seen for the same group. Seen when writing this: all PRISM results in search_v1 to v3.
- 13:06 Closing notes. The quadrant and background checks were made only on the strongest readings. A "bend of the spectrum" explanation for the false negatives was tried once and gave nothing (src/curv.py).
  Planting used one size (6 x noise) in 35 PRISM and 6 grating objects; other sizes are scaled from it. The stacks were not separately planted.
  After the search comb.py was changed (v1/v3 switch); halo.py, series.py, stack.py and centers.json are as frozen. comb.py as frozen: results/comb_v1_frozen.py.
