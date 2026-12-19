# Second version of the partner search (written 17 Dec 2026)

Development set (already seen): the 7 distant objects, Lempo, Mors-Somnus, 2001 QY297, Gonggong.
Held-out set: every other object in programmes 2418, 1191, 1272, 1273. Nobody looks at those images or results until the method and thresholds below are frozen. Glare-model building reads them automatically.
Known pairs among the held-out objects are the test. Each will be scored found / missed, with its expected separation where an orbit is published.

Fixes
1. Centring: use the header's predicted object position so that all frames share one object position; lock onto what stays with the object, not on detector stripes.
2. Six wavelength bands with a separate glare model each, from many more objects.
3. Partner and main object fitted together, so a bright partner no longer spoils the main fit.
4. Point-like filter with local background removed, so diffuse glow does not count.
Gonggong's moon: predicted before the new search at pixel-frame x -0.24, y -0.20 arcsec (0.31 arcsec), from a fit to the 6 published Hubble positions (both orbit solutions agree).

Changes:
- 17 Dec 2026, after development runs on the 11 already-seen objects only. Tried: phase-dependent glare (worse, dropped); subtracting what repeats between objects (kept); 0, 6, 15, 30 glare-variation terms (30 kept: deepest close in and all three findable dev pairs still found).
FROZEN RULES: combined signal >=5 sigma; 0.25 arcsec or more from the object; covered by every frame; >=2 sigma in at least 3 of 4 frames (all frames if fewer than 4); steady brightness chi2/dof < 3; point-like; >2 sigma in both the bluer and redder halves. Anything within 0.35 arcsec of a brighter find is treated as its leftover.
Gonggong's moon was NOT recovered in development (2.5 sigma near the spot). Not tuned further.
- After first look at held-out results: bug fix only. Objects visited twice (2005 QU182, 2004 UX10, 2003 FY128) were treated as one visit; now each visit is separate. Thresholds unchanged.
