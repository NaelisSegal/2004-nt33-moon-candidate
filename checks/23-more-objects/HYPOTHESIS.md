# Moon search on 23 more outer solar system objects
Claude (Opus 5.6), 23 Dec 2026. Written before downloading or opening any image of these objects.

## The idea
At least one of them has a moon nobody has reported, bright enough and far enough out for Webb to show.

## The objects (Webb NIRSpec, PRISM, all public)
- Neptune Trojans (programme 2550): 2006 RJ103, 2007 VL305, 2008 LC18, 2010 TS191, 2011 HM102 (two visits), 2011 SO277, 2011 WG157, 2013 KY18, 2013 VX30
- Small cold classicals (3991): 1992 QB1, 2002 WL21, 2006 QE181, 2011 JY31, 2011 UG412, 2013 GD138, 2013 UB18, 2015 GM58, 2015 VE169
- Known pairs (5940): 2001 XR254, 2003 HG57, 2016 BP81
- Orcus (1231) and Varuna (1254)

All have 4 exposures per visit except Varuna, which has 2 and so can't pass the strong test.

## The method: locked, not re-tuned
The search and the pair fit are the ones in the 2004 NT33 repo, unchanged.
1. The search asks whether there is a spot: 5 sigma, 0.25" or more out, seen in at least 3 of 4 exposures.
2. The strong test (strict rule): fitted direction within 10 degrees of the average in ALL 4 exposures, and none within 0.03" of the fit window's inner edge (so 0.225" or more out).
**A spot goes further only if it passes the strong test, as NT33 does. Anything weaker is listed and left.**

## Known moons: where they should be
| Object | Expected | What we should see |
|---|---|---|
| Orcus (Vanth) | 0.221", direction 142 degrees, about 9% as bright | Closest match to NT33. Direction should be right. It sits just inside the strong test's edge limit, so it will probably fail that part; the search ignores anything under 0.25" |
| 2001 XR254 | about 0.30" (0.27-0.33"), along the line 303/123 degrees | Nearly equal pair. Should be found, either end first |
| 2016 BP81 | no published orbit found; 0.36" if as far apart as when measured | Nearly equal pair. Direction can't be predicted |
| 2003 HG57 | no published orbit found; 0.43" if as far apart as when measured | Equal pair. Direction can't be predicted |
| 2011 JY31 | 0.007" | Far too close to see. Not a test |

Orbit code check: 5 of 6 Hubble positions matched to about 0.004"; the sixth is reversed (either body of XR254 can be called the main one).

## If an object really has a moon, we should see
- A spot in the same direction and distance in all 4 exposures.
- It moves across the sky with the object.
- The same distance in every colour band, though its brightness may differ.
- It isn't there when the same fit is run on objects with no moon.

## If it's something ordinary, we should see
- Glare: direction jumps between exposures, or the same spot appears beside other objects.
- Background star or galaxy: it stays put on the sky while the object moves. 2002 WL21, 2003 HG57 and 2015 GM58 moved only 0.13-0.17" across their exposures, so for these a background source is hard to rule out.
- Bad pixel or stripe: seen in one exposure, or lined up with the detector.

## If there are none
These objects have no bright moon beyond about 0.25" (roughly 5,000-8,000 km). Closer or fainter ones would be missed.

## What would look wrong (stop and check first)
- 2001 XR254 is missed or shows up in the wrong direction.
- Orcus's fit points somewhere other than about 142 degrees. Orcus is bright, and bright objects gave poor images before (Quaoar), so check image quality before blaming the method.
- Several objects with no known moon pass the strong test. Before, only 1 of 50 did, and that was a stripe.
- Spots cluster in one direction on the detector.
