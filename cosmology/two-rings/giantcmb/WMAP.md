# Check on the numerical nine-year WMAP map

On the fixed Giant Ring ellipse, the temperature differs from the mean of two neighbouring bands by −8.16 μK. At random positions on the same sky, deviations of this size in either direction occur in 9.70% of cases. If all three tested shapes are taken into account, such a fluctuation or a stronger one in at least one of them occurs in 26.05% of cases. There are no signs of a rare coincidence.

| Tested shape | Observed contrast, μK | Spread of the controls, μK | Fraction of controls at least as extreme | Gaussian model, two-sided |
| --- | ---: | ---: | ---: | ---: |
| Elliptical rim | −8.156 | 4.935 | 450 / 4641 = 9.70% | 7.88% |
| Circular rim | −1.966 | 8.293 | 3713 / 4641 = 80.00% | 80.44% |
| Disc | −1.038 | 16.849 | 4354 / 4641 = 93.82% | 95.51% |

The values are measured in the numerical pixels of the FITS file. All three mean temperatures on the bands of the ellipse are positive. The inner band gives +18.353 μK, the target band +4.400 μK, the outer band +6.760 μK. The minus sign refers to the difference between the bands. A shift of the centre by 1° in some directions changes the sign of this difference.

## Limitations

The [WMAP documentation](https://lambda.gsfc.nasa.gov/product/wmap/dr5/ilc_map_info.html) gives a resolution of 1° and describes the estimate of the signal as reliable on scales larger than about 10°. The radius of the structure is about 10°, but the thickness of the band is about 0.82°. This is therefore a preliminary check of the shape. It can be affected by the instrument beam, residual contamination and inaccuracy of the projection. There is no full model here of the choice of the candidate, noise, galactic emission or the signal over redshifts. This calculation cannot establish that a primordial anomaly is present or rule out a weak signal. The WMAP and Planck data relate to one sky.

The Gaussian check below makes it possible to measure which angular scales matter for each filter. The range ℓ ≤ 18, which roughly corresponds to scales ≥10°, contains only 0.27% of the variance of the elliptical filter, 1.61% of the circular one and 83.8% of the disc one. Half of the variance is accumulated by ℓ = 124, 60 and 13 respectively. The disc test corresponds better than the others to the large-scale range for which the WMAP team recommends the ILC map. More details are in variance_by_ell.csv.

## How to repeat

Python 3, NumPy and Pillow are needed. The input files of the program are in this folder. The original FITS file is available in the [NASA LAMBDA archive](https://lambda.gsfc.nasa.gov/product/wmap/dr5/ilc_map_get.html). If the file is already in this folder, the first command is not needed.

```sh
curl -fL https://lambda.gsfc.nasa.gov/data/map/dr5/dfp/ilc/wmap_ilc_9yr_v5.fits -o wmap_ilc_9yr_v5.fits
python3 cmb_wmap.py wmap_ilc_9yr_v5.fits
python3 cmb_gaussian.py
```

The scripts also use cmb_apertures.py, cmb_orientation.py and wmap9_Dell.csv. Our runs took 8.39 and 1.18 seconds. The numerical results are in report_wmap. The main variant in statistics.csv is called b20clouds. The values for separate regions and shifted positions are in geometry.csv. The values for the Gaussian field are in gaussian.csv.

## Data checks

The source of the map is NASA / WMAP Science Team, Internal Linear Combination DR5 (2012), wmap_ilc_9yr_v5.fits, 25,174,080 bytes. The SHA-256 of the processed copy is 4501090f824f9140e916339f9e8e490333f6ffe4257a6ee6a02526c8640099a9. This is a fingerprint of the local copy, for reproducibility. It was not compared with an independent checksum from NASA.

The checks cover the header and the sizes of the table, NESTED ordering, NSIDE 512, galactic coordinates, 3,145,728 finite temperatures and the constant N_OBS = 1. Thermodynamic temperatures in mK were taken from the first column and multiplied by 1000. The pixel centres are computed directly from the face number and the decoding of the nested HEALPix numbering. The moments of the unit vectors were checked, as was the agreement of the accelerated pixel selection with a full enumeration for three position templates. The mean over a 5° disc in the direction of the [known cold spot](https://arxiv.org/abs/0901.1986) is −107.20 μK. With a mirror reflection in longitude it is +27.53 μK. The similarity of the quadrupole to the published [Planck SMICA coefficients](https://academic.oup.com/view-large/92016157), by the normalized scalar product, is 0.986, and with the reflection −0.038.

## Filters and control positions

Following [López and Clowes, Section 5.1](https://arxiv.org/html/2604.17534v1), the predicted GA+NA ellipse was used, with semi-axes of 588 and 442 Mpc, an angle of 0.278 radians and its centre at (5.12, 52.2) Mpc. The normal to the plane was approximately reconstructed from Figures 4 and 9: right ascension 214.57383°, declination +46.06251°, rotation 6.3935°. At a distance of 2837.05 Mpc, the centre of the ellipse has coordinates (214.55°, +47.12°). The precision of the written parameters is needed to repeat the calculation. The position and the orientation were not fitted to the WMAP temperature.

For the ellipse, −60, −20, +20 and +60 Mpc are added to both semi-axes. This gives three bands that do not overlap. The mean in the central band is taken, minus half the sum of the means of the two neighbouring bands. For the circular rim, the limits are R−3°, R−1°, R+1°, R+3° at R = 10.352°. The disc of radius R is compared with a rim of equal area out to 14.660°. Equal-area pixels are counted by whether their centre falls in the corresponding region.

From uniform orientations and positions on the sphere, 5000 circles of radius 15.719° around the normal to the plane were selected, entirely outside |b| < 20°. The surroundings of the Large and Small Magellanic Clouds, with radii of 8° and 5°, were also excluded. 4641 positions remained. A control with a cut at 30° gives 309/3248 = 9.51% for the ellipse and 809/3248 = 24.91% for the maximum of the three. The controls may overlap. These are fractions on the observed sky. The maximum absolute value of the standard deviation over the three filters at the target is compared with the same maximum at each position. Only three fixed shapes are taken into account. The shifts of the centre and the rotations in geometry.csv serve for the sensitivity analysis and were not selected for the final statistic.

## Gaussian check

The [published WMAP9 TT spectrum](https://lambda.gsfc.nasa.gov/data/map/dr5/dcp/spectra/wmap_tt_spectrum_9yr_v5.txt) was used as a fixed estimate of the power of an isotropic Gaussian field. Columns 1 and 2 for ℓ = 2…600 are saved in wmap9_Dell.csv. The conversion to Cℓ uses the factor 2π/[ℓ(ℓ+1)]. A Gaussian beam with FWHM 1° is assumed. The smoothing of the power exp[−ℓ(ℓ+1)σ²] is included, where σ = FWHM/√(8 ln 2) in radians. No separate model of the pixel window, the noise or the uncertainty of the spectrum was introduced. The spectrum was obtained by the same mission, so the check is not independent of the observations.

The three filters are linear. For a Gaussian field, it is enough to compute their joint covariance. By the addition theorem for spherical harmonics, the contribution of each mode is (2ℓ+1) Cℓ / (4π) after smoothing, multiplied by the weighted sum of the Legendre polynomial Pℓ over the cosines of the angles between pixels. For the ellipse, all pairs of pixels of the three bands were used. For the circular regions, integrals on the continuous sphere were taken. Doubling the step for grouping the pairs changes the standard deviation of the ellipse by 0.000006 μK. Cutting off the spectrum at ℓ = 400 changes it by less than 0.000001 μK.

In this model, the standard deviation for the ellipse is 4.641 μK, z = −1.758. The two-sided Gaussian probability of 7.883% was computed analytically. A million joint triples of filter values were generated with the computed covariance, seed 20261230. In 21.63% of the triples, at least one absolute value of the standardized contrast is not smaller than the observed maximum. Full maps were not synthesized.

## Check of an alternative registration

The second variant of the registration of the plane uses right ascension 214.55686°, declination +46.09830°, an angle from east to north of 5.34558° and a distance of 2837.05 Mpc. The sizes and the rotation of the ellipse itself were not changed. The centre shifts by 0.03673° to (214.56383°, +47.15762°).

At the same 4641 control positions, the contrast of the ellipse is −8.771 μK. The two-sided fraction is 343/4641 = 7.39%, and for the maximum of the three shapes 953/4641 = 20.53%. The circular rim gives −2.114 μK (78.47%), and the disc −1.033 μK (93.82%). The final conclusion stays the same. This is a check of the sensitivity to the registration. The correction for three shapes applies to each registration separately. The more favourable of the two must not be chosen by the measured temperature. The Gaussian check above applies only to the original registration.

After the main program has been run, the comparison is reproduced by the command `python3 cmb_registration.py wmap_ilc_9yr_v5.fits`. The script uses the control values saved in report_wmap/controls.npz and writes report_wmap/registration.csv.
