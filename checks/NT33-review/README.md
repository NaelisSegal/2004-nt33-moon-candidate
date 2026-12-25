# A candidate satellite of (444030) 2004 NT33

Part of [Looking for moons and gas around distant icy worlds](../../README.md). This page tests one candidate, [the spot beside 2004 NT33](../NT33-summary/README.md).

Analysis of public JWST data on 18 December 2026. The evidence favors a second co-moving source. Gravitational binding and an orbit remain open. Krishiv Thakuria reported the candidate first ([Skydex, 17 December 2026](https://skydex.org/2004-nt33-companion)); this analysis was made separately. No observation request or official discovery report has been submitted.

## Results

The position angle (PA) increases from north through east. The table shows fits to the combined cubes. The last column gives medians from separate fits to the four calibrated detector exposures.

| UTC | JWST program / observation | Band in µm | Separation | PA | Flux ratio | Detector separation and PA |
| --- | --- | --- | --- | --- | --- | --- |
| 6 Dec 2022 | [2418 / 124](https://www.stsci.edu/jwst/phase2-public/2418.pdf#page=74) | 0.85–2.45 | 0.254″ | 184° | 0.092 | 0.251″ at 186° |
| 7 Nov 2024 | [4627 / 002](https://www.stsci.edu/jwst/phase2-public/4627.pdf) | 3.35–4.35 | 0.224″ | 21° | 0.140 | 0.224″ at 20° |

The detector medians correspond to projected separations of about 7,200 and 6,400 km using [JPL Horizons](https://ssd.jpl.nasa.gov/horizons/) distances of 39.72 and 39.50 au from JWST. These are instantaneous projections. The 2022 cube alone gives 0.259″ at 185° over the same 3.35–4.35 µm range used for 2024. Rounding reflects the exploratory nature of the fit. Extra digits in the tables allow comparisons between methods.

* The JWST pointing metadata place the target 0.99″ and 13.52″ from its respective starting position between the first and last exposure midpoints. Over those intervals the fitted relative offset changes by only 0.012″ and 0.015″ on the detector. This disfavors a sky-fixed source. Small within-visit changes are sensitive to sampling and are insufficient to claim orbital motion.
* The telescope aperture PA changed from 202.96° to 225.78°. The excess changed direction on the sky by about 164°. In instrument coordinates it was on nearly opposite sides. Thus a fixed one-sided ghost fails this test. Both visits place it fairly close to the same undirected axis, the direction the IFU slices run along (see the slice direction section in ../NT33-glare), so this check alone cannot rule out an asymmetric instrumental response.
* The candidate-side excess divided by the primary aperture is about 0.28 in the 2.90–3.05 µm absorption trough in both visits, versus 0.12 and 0.13 at 3.35–4.35 µm. It increases in the trough in each of the eight exposures. The primary has a prominent [water-ice band](https://iopscience.iop.org/article/10.3847/PSJ/ad2fc3). The contrast pattern supports different spectra. The primary fades more strongly there. No quantitative composition or color difference between the two epochs is inferred.
* A comparison sample of nine PRISM and two G395M cubes gave secondary fits of at most 0.032 and 0.028, respectively. The sample includes both other G395M targets, also represented among the nine PRISM targets. These convenience controls need not be single and are too few to estimate a false-alarm rate.

## How the measurements were made

1. The [MAST archive](https://mast.stsci.edu/) supplied the two combined cubes, individual cubes and calibrated NRS1 exposures. The NT33 cube headers give calibration version 3.0.0. The science array was masked for DO_NOT_USE, sky-subtracted by the spatial median in each plane and averaged over the indicated intervals after clipping 5 robust standard deviations in wavelength. The cube WCS gives 0.10″ pixels with north up and east left. The analysis uses the wavelength table for PRISM.
2. Fit a single elliptical Moffat profile plus constant, then a pair sharing the shape with free separation, direction and flux ratio. For both models fit the center, amplitude, widths, tilt, wing index and background. Search all directions from eight starting angles at separations 0.195–0.335″ in the cubes and 0.18–0.33″ in the detector data. The search is conditioned on the reported approximate separation. Cost columns give the robust soft-L1 objective. They cannot be interpreted as chi-square statistics.
3. Cross-check before cube resampling using the calibrated science samples and the stored WCS for each IFU slice. For this run HTTP ranges retrieved the header, science and ASDF information needed for this step. Only finite values entered the reduction. No detector DQ or variance weighting was applied. The detector code estimates sky in an annulus, normalizes by a binned local spectrum, and takes medians in 0.016″ bins along each slice. The starting centers were estimated from the location of the primary. No secondary direction is prescribed. The detector plot shows the slice nearest the secondary from the multi-slice fit. These data and the cubes share the same photons. See [STScI on IFU sampling](https://jwst-docs.stsci.edu/known-issues/resampling-artifacts).
4. Subtract the aperture opposite the companion at the same distance from the primary. Divide by the central aperture signal and take the median of channel ratios in each band. The aperture test uses fixed broadband positions. The two sky-subtracted side apertures sample different parts of the PSF, so residual contamination is possible. Varying the radius from 0.075″ to 0.115″ gives 0.266–0.288 in the trough and 0.110–0.134 at 3.35–4.35 µm across the combined cubes. The three flux columns in contrast.csv are separate medians of summed pixel intensities in MJy/sr. Their ratio can differ from the median channel ratio.
5. In aperture_checks.csv the same test uses collapsed band images, with the NT33 offset rotated to the aperture orientation of each control and a scan in 5° increments. The strongest asymmetry anywhere at the test radius in the controls was 0.081 in the trough and 0.050 at 3.35–4.35 µm.
6. Inject copies of each comparison source shifted in the collapsed images with cubic interpolation at eight angles, at 0.254″ for PRISM and 0.224″ for G395M. Recovering these 88 artificial 10% companions gave absolute PA errors below 5°, separation errors up to 0.034″ and fitted ratios of 0.072–0.138. The test checks sensitivity and approximate biases. It does not simulate native detector sampling, all PSF variations or the search over many targets. Treat astrometry at the scale of a few degrees and a few hundredths of an arcsecond as approximate. A calibrated empirical PSF library and another epoch with an imager would strengthen the case.

## Public status

I found no listing for this object in [JPL's small-body satellite table](https://ssd.jpl.nasa.gov/sb/sats.html), [Johnston's satellite list](https://johnstonsarchive.net/astro/asteroidmoonslist3.html) or its [additional reports](https://johnstonsarchive.net/astro/asteroidmoonsq.html). A [2023 DiSCo-TNOs presentation abstract](https://baas.aas.org/pub/2023n8i219p07/release/1) discussed partially resolved systems without naming this object. [HST SNAP 18010](https://www.stsci.edu/hst-program-info/download/hst/pdf/18010/#page=19) includes 2004NT33. Its [visit status](https://www.stsci.edu/hst-program-info/visits/?program=18010) was Flight Ready for visit 07 when checked. The archive query for that program yielded no NT33 data. Catalogs can lag observations and unpublished work.

## Files and reproduction

Start with ../../images/nt33-one-or-two-sources.png, ../../images/nt33-all-8-exposures.png and NT33-positions.csv. The reduced native samples under binned/ are included. The two combined FITS cubes are too large to keep here; `python3 fetch.py` downloads them. Each binned file stores cross-slice and along-slice coordinates u and v in units of 0.1″, wavelength w in µm, normalized intensity s, slice l, aperture PA a in radians and approximate center i and j. The initial arrays are saved before the final median binning step. The file products.txt names all 29 MAST products. Checksums apply to the 21 cubes used here. Archive reprocessing may change the files. The FITS data are from JWST programs 2418 (PI Noemí Pinilla-Alonso) and 4627 (PI Michael E. Brown).

Run inside the extracted directory using Python 3.13. The following downloads the cubes and regenerates both figures.

```sh
python3 -m pip install -r requirements.txt
python3 fetch.py
python3 figure.py
python3 traces.py
```

For the full rerun, the commands below download the remaining cubes and full detector products from MAST, including the unused extensions. Allow several GB of temporary space. Run on a fresh copy since analysis scripts replace output tables. The bundled Horizons query result can be used in place of running ephem.py again.

```sh
python3 -m pip install jwst==3.0.0
python3 fetch.py --detector
shasum -a 256 -c cube_checksums.txt
python3 fitting.py
python3 contrast.py
python3 comparison.py
python3 inject.py
python3 native.py
python3 detfit.py
python3 ephem.py
python3 summary.py
python3 figure.py
python3 traces.py
```
