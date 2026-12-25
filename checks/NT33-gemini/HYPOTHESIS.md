# Is NT33 stretched in Gemini pictures? Written 24 Dec 2026, before opening any picture
**Data:** Gemini North, NIRI f/6 (about 0.117 arcsec a pixel, no adaptive optics), 24 Jun 2009 (51 pictures), 6 Aug 2009 (51), 16 Aug 2011 (35). Programmes GN-2009A-Q-6, GN-2009B-Q-30 (Trujillo), GN-2011B-Q-47 (Emery).
**Idea:** Webb shows a spot about 12% as bright, 0.22-0.25 arcsec away, in Dec 2022 and Nov 2024. Unresolved here, it would widen NT33 along one direction.
**Size of the effect:** extra variance f/(1+f)^2 x d^2 = 0.0957 x d^2. For d = 0.25: 0.0060 arcsec^2. In 0.40 arcsec seeing that is about 20% in variance, 10% in width, along one line only.
**If true:** NT33 wider than the stars of the same picture along one direction, the same direction in every filter and both halves of a night. The direction may differ between nights.
**If not seen:** no disproof. The moon may have been close in (small projected distance) that night. We can only state which distances are ruled out for a 12% spot.
**Look-alikes:** NT33's own motion during an exposure (compute it, stretch along the motion); tracking on the object, which trails the STARS instead (then stars look stretched, and NT33 rounder: must be corrected); focus or guiding stretch varying over the field; a faint background source under NT33; galaxies used as stars; bad pixels; adding pictures misaligned.
**Rules**
1. Sky from the other dithered pictures. Only stars: compact, unsaturated, within the field, brighter than NT33 where possible.
2. Shape by fitting the same smooth profile to NT33 and to each star (and by weighted moments as a second method). Per picture: NT33 minus the mean of the stars, after removing the trailing computed from the known motion.
3. Average per night, all filters, then per filter and per half.
4. Real only if the difference is 4 sigma or more, the errors taken from the scatter between pictures and between stars; same direction (within 25 degrees) in both halves; and no star treated the same way gives as large a value.
5. Test with planted moons: stars dimmed to NT33's brightness, with a copy at 12% and 0.15, 0.20, 0.25, 0.30 arcsec added. Say what would have been caught.
6. 24 June 2009 (sharpest) is the main test, the other nights support.
## Change 1, 24 Dec 2026, after a first look at the 2009 shapes
First look: no clear stretch; differences of 1-2 sigma in mixed directions; but the stars' shape varies across the field, so the comparison was not fair yet.
Now: star shape fitted as a smooth function of place (all stars of a filter) and evaluated at NT33. Errors taken from fake NT33s: other stars dimmed to its brightness on real blank sky, each judged with itself left out.
Planted moons as in rule 5, eight directions. The 4 sigma rule stays. The 2011 pictures (5-12 s) are left out unless 2009 shows something: too shallow.
## Orbit test, 24 Dec 2026, written before running
**Question:** can one orbit give Webb's two positions, the June 2009 stretch AND the August 2009 roundness, with a sensible mass?
**Setup:** random orbits: any orientation, separation 4,000-20,000 km, density 0.4-2.5 g/cm3, size 423 +-80 km (published thermal size), round orbits and stretched ones (e up to 0.6). True viewing geometry at each date. Webb position error 0.02 arcsec per axis. Moon 9-14% as bright.
**Caution:** the period is weeks and the gaps are years, so the timing is nearly free. "An orbit exists" proves little.
**What would count:** for orbits that match Webb, how well they explain the measured Gemini shapes, averaged, compared with no moon at all. Above 1 = supports the moon, below 1 = against. Same sum with the June and August shapes turned by every angle, to see whether the real direction is special.
**Against the moon:** no orbit fits, or the ratio is below 1.
