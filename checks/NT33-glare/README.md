# Testing asymmetric glare at (444030) 2004 NT33

Part of [Looking for moons and gas around distant icy worlds](../../README.md). This page tests one candidate, [the spot beside 2004 NT33](../NT33-summary/README.md).

Follow-up to the NT33-review analysis, 19 December 2026.

The original fit allowed an elliptical but centrosymmetric light pattern. This follow-up lets the primary be asymmetric. The two tests use the same JWST exposures, so their results are correlated. Neither is a formal significance calculation.

## Prediction on the individual detector exposures

Within each visit and wavelength band, fit three exposures at a time and predict the fourth. Repeat for each possible holdout. Shape parameters are shared across training exposures, while each has a separate position, amplitude and background. The test exposure supplies only registration, amplitude and sky, using samples inside 0.15″ or outside 0.35″. The score uses the excluded annulus from 0.15″ to 0.35″ about the starting position. The starting centers, normalization and approximate search radius come from the earlier analysis. The test assesses generalization within a visit. It is not a blind search.

The primary is a tilted elliptical Moffat profile with a smoothly varying width on each axis. Its two skew parameters can vary by up to 40% in either direction. Compare this primary alone to the same primary plus a displaced component. The offset direction is free, searched from eight starting angles. The separation can range from 0.005″ to 0.40″. The compact model uses the same shape and width as the primary. Three other fits allow an offset halo with a minimum width of 1.25, 1.5 or 2 times the primary width. In the free model the width multiplier can range from 0.45 to 5. The halo inherits the primary's orientation and skew. These are tests of particular shapes, and the width thresholds are modeling choices.

In glare_summary.csv, RMSE denotes the arithmetic mean over four held-out exposures of the root mean squared error in the annulus. Intensities are scaled by a per-exposure high percentile. The reduction is one minus the ratio of mean errors. Individual scores and fitted parameters appear in predictions/*.csv. Model selection and scores are descriptive because the samples are correlated and the candidate was identified from these exposures.

| Band (µm) | Visit | Reduction vs skew alone | Reduction vs halo at least 1.5 times as wide |
| --- | --- | --- | --- |
| 0.85–2.45 | 2022 | 63% | 9% |
| 3.35–4.35 | 2022 | 36% | 6% |
| 3.35–4.35 | 2024 | 52% | 9% |
| 2.90–3.05 | 2022 | 46% | −10% |
| 2.90–3.05 | 2024 | 55% | 11% |

The compact component beats the skewed primary alone on all eight holdouts in the common 3.35–4.35 µm band. Over that band the free width fit gives 0.94–1.01 of the primary width. At a minimum width of 1.25 the difference in average predictive error is only 1–2%. A halo does better in the 2022 absorption trough. Thus the distinction between a compact optical lobe and a point source cannot be settled by shape alone.

## Subtracting empirical reference images

Use the nine other PRISM cubes and two other G395M cubes from the original comparison sample. Each reference retains its actual asymmetries. Rotate it into the target instrument orientation using PA_APER and refine translation and amplitude on the central 0.15″ after an initial Moffat centering. Subtract each separately and take the pixelwise median of residuals. The expected offsets were taken from the previous broadband fits. Measure the residual light in a 0.095″ radius aperture divided by the same aperture on the original primary. This is an aperture contrast, with no correction for different fractions of enclosed light.

In the common band the excess was positive with every template, spanning 10.5–12.1% in 2022 and 11.66–11.72% in 2024. Median residual images give 11.5% and 11.7%. Repeat on each control, excluding the control itself and NT33, and scan all angles in 5° steps at the same radius. The largest absolute comparison residuals were 3.2% and 1.7%. The 2024 control sample is particularly small. The comparison images do not exactly reproduce the target's subpixel placement, optical state or spectrum. The empirical test disfavors common asymmetric glare and cannot exclude a compact artifact peculiar to NT33's exposures.

## Slice direction

The Webb instrument cuts the view into thin strips called slices. NT33's spot lies 19–25° from the slice direction in 2022 and about 25° from it in 2024, at opposite ends. The single-source fit is also wider along that direction in every NT33 exposure (../NT33-known-moons/slice_axis.csv).

Among the 49 objects with no known moon in ../NT33-known-moons, the false second source that the pair fit returns points across the slices more often than along them. Only two, 2003 FY128 and 2005 CC79, keep a steady direction close to the slices, on one end, in all four exposures. So an instrument effect along the slices could produce a steady false direction.

suspects.py runs the subtraction above on those two, at the spot the pair fit found (0.195″, at about 262°), with the nine PRISM controls as templates. Neither leaves more than 4.4% at any angle at that distance, inside the 5.6% the controls leave. At NT33's distance they leave at most 2.9%. NT33, run the same way, keeps 9.9%, 11.5% and 27.0% in the three 2022 bands. The pair fit put both spots at the inner edge of its window, so anything closer in than about 0.2″ is not tested.

| Band (µm) | NT33 | 2003 FY128 | 2005 CC79 | Controls, largest at any angle |
| --- | --- | --- | --- | --- |
| 0.85–2.45 | 9.9% | 0.0% | −0.5% | 3.2% |
| 3.35–4.35 | 11.5% | 0.1% | −1.7% | 3.8% |
| 2.90–3.05 | 27.0% | −3.1% | −0.2% | 5.6% |

Each object at its own spot; median over templates. Controls at 0.195″. All values in suspects.csv.

## Reproduction

This folder contains the reduced detector samples in binned/ and the measured 17 × 17 cutouts and aperture angles for all bands in images.npz. The cutouts for 2003 FY128 and 2005 CC79 are in suspects.npz. No downloads are needed to reproduce the tests. Use Python 3.13 with the libraries in requirements.txt and run from inside the folder.

```sh
python3 glare.py
python3 summarize.py
python3 empirical.py
python3 plot.py
python3 suspects.py
```

For the upstream reduction see NT33-review. To rebuild images.npz, place NT33-review alongside this directory, download the reference FITS files with fetch.py, and call empirical.archive() from Python here. suspects.archive() rebuilds suspects.npz from the two cubes fetch.py puts in ref/suspects. The input files are JWST programs 2418 and 4627 at [MAST](https://mast.stsci.edu/). The original cube checksums are provided. The folder contains no official discovery report or orbital solution.
