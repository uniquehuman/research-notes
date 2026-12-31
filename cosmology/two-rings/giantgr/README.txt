Giant Ring registration and SDSS check

Reference
A. M. Lopez and R. G. Clowes, Evidence for a Giant Ring Enveloping the
Big Ring, arXiv:2604.17534v2, https://arxiv.org/html/2604.17534v2,
sections 2.3, 3.1 and 5.1. The sky rotations below are reconstructed
estimates. The authors report the ellipse in projected coordinates.

Run in this directory with Python, NumPy and Pillow

    python register.py
    python gr_fit.py
    python gr_sdss.py

The third command requires ../rings/cat_io.py and the public Anand et al.
(2021) SDSS DR16 quasar-based Mg II catalogue. Set the DATA environment
variable to the folder containing the FITS file. The default is ~/Downloads.
Name SDSS_DR16_QSO_based_MgII_Absorber_Catalog.fits
SHA256 c833156aadfd7566a4122d1d9f5ec975fd1f41711c8ecddd380e6963dbfb49eb

Optional source rasters for repeating the pixel measurement

f4.png (1000 x 700)
https://arxiv.org/html/2604.17534v2/Rplot_abs_proj_newplane_axes.png
SHA256 c58b28c221273d823ee18181a03e693b48445aaac178b5fd5ddc61ac9d9ebdbb
f9.png (1000 x 865)
https://arxiv.org/html/2604.17534v2/GR_FilFinder_GA2.png
SHA256 d2548d7a3f00959d2c2fbe5731183b6e2c47041253482efe0cc07199528f136c

Place the two PNG files beside register.py to repeat the peak extraction.
In their absence the scripts use fig4_uv.csv and fig9_sky.csv (centroids)
and sdss_marks.csv (per-row darkness and marker coverage measurements).
The saved centroids are rounded, so final decimal places may differ.
The coordinates come from axis tick calibrations and local maxima of blurred
marker masks. In Fig. 9 we exclude the legend when extracting peaks. In
Fig. 4 letters, blending and smoothing can generate false peaks. Different
fields of view, overlapping symbols, color overlays and the legend can hide
real peaks. The 851 and 1071 peaks cannot be used as physical object counts.

Initial sky frame, determined from Figs. 9 and 4

For an absorber at distance D, take the three direction cosines east, north
and toward the fitted line of sight. Rotate the first two axes by angle alpha
from east toward north to get u0 and v0 in Mpc and denote the radial component
by w. Before any extra roll, the tilted coordinates are u=u0 and
v=(v0-0.1*(w-mu))/sqrt(1.01). We use mu=2690 Mpc as an estimate of the
distance to the field centroid. For the adopted flat cosmology (Omega_m=0.27,
H0=70 km/s/Mpc, from Lopez et al. 2024, section 1.1), z=0.722 to 0.862
gives D=2606 to 3003 Mpc. We approximate this as a uniform interval
2806 +/- 198 Mpc. The transverse spread in Fig. 4 implies a leading
geometric correction of mean(u^2+v^2)/(2D) of about 117 Mpc.

Each Fig. 9 direction sweeps a short segment in Fig. 4 when D varies.
tilt.py scores nearby peaks within 165 Mpc of its initial midpoint using a
Gaussian cross-section and a smooth approximation to the ends of the segment.
It adds log(1 + summed kernel density / 0.00035) over sky points. The constant
is a tuning scale in inverse square Mpc. Coordinate optimization uses smoothing
widths 12, 8 and 5 Mpc. This objective is a registration score without statistical
calibration. Several sky positions may share a peak.

The initial origin is RA 214.57 deg, Dec 46.06 deg, roll +6.39 deg. This
roll includes any extra in-plane rotation introduced by the tilt. The first
estimate sets the extra rotation to zero. gr_predicted_sky.csv records
the corresponding inner, central and outer RA and Dec of the GA+NA ellipse
at D=2837.05 Mpc, corresponding to z=0.802. For any other distance use
the functions in gr_fit.py. gr_fit.txt records sensitivity checks.

Refinement using the SDSS catalogue

gr_sdss.py uses the earlier solution to initialize an iterative registration.
A broad window (160 to 270 deg, 10 to 72 deg, 0.722 to 0.862) yields 6821
input rows. The fit alternates nearest projected rows and an affine fit
from 3D positions to the tilted Fig. 4 peaks. Assignment distances tighten
from 8 to 3.8 Mpc. After alignment 727 of 1071 peaks match within 4 Mpc,
versus 45 to 59 after displacing the map by 100 Mpc in eight directions.
Leaving out each of eight angular sectors when fitting the affine map gives
732 matches within 4 Mpc in total. The initial solution, raster calibration
and reference point were shared across sectors. This is a geometric check.
Both plots are based on the same survey. Map registration cannot establish
the statistical significance of the ring.

To estimate the original field axes we invert the affine fit at the origin,
subject to the assumed centroid distance mu. The reference source that falls
on the east-directed axis of Fig. 4 is plausibly FITS row 6443 (1-based),
at RA 249.95995, Dec 42.77295, z=0.767242. We take its projection as the
original positive u0 axis. Identification of that source is an assumption.
At mu=2690 this gives RA=214.55686 deg, Dec=46.09830 deg, roll=5.34558 deg.
The extra roll after tilting is about +1.04 deg. The ellipse center at z=0.802
is near (214.56,47.16) deg. The reported digits allow reruns and do not
establish absolute accuracy. For mu from 2670 to 2710 Mpc we found
RA=214.550 to 214.564 deg, Dec=46.055 to 46.141 deg and roll=5.26 to
5.43 deg. These ranges are conditional on the adopted reference and do not
give confidence limits. The natural primary test retains the earlier frame
if it was specified before examining the independent survey.

Reconstructing candidate systems

For the approximate field (180 to 250 deg, 30 to 60 deg), the 3908 FITS
rows become 2998 after merging repeats within 2 arcsec and |delta z|<0.001,
retaining the spectrum with the greater median SNR for each matched pair.
The shell is bounded by the two ellipses with centers (5.12,52.2), angle
0.278 radians and semiaxes (588 +/- 20,442 +/- 20) Mpc. The 147 surviving
SDSS rows inside the refined shell are in gr_annulus_sdss.csv. The FITS
values are original catalogue measurements and the u,v,w and indicators
are derived. The file does not establish membership in the authors' sample.

For the Fig. 4 image we use mean darkness (255 minus grayscale) over the
projected pixel and its four direct neighbors. For Fig. 9 a pixel counts
as marked if at least one RGB channel is below 190. The coverage is the
marked fraction inside a 5-pixel disk. The dual_filter flag uses darkness
at least 130 and coverage at least 0.95. This exploratory setting retains
90 systems. The 45 settings with radii 4,5,6, coverage 0.90,0.95,0.98
and darkness 120,125,130,135,140 retain 90 to 97 systems, including 94.
These thresholds were examined with the published 94 already known.
The range measures sensitivity to image-reading choices. It is not a
sampling confidence interval. Overlap, repeated lines of sight, black
overlays, clipping and small projection errors prevent exact recovery.
Only the annular area is of interest for the two-map selection because
Fig. 9 covers a smaller area than Fig. 4.

Anand_snr_6_3 refers only to the public Anand doublet SNR columns. Catalog
SNR_QSO_MEDIAN is a global measure. It cannot replace the local continuum
cut or the authors' independent detection algorithm. We count 53 of the
147 rows after applying the two public SNR thresholds. Only 45 pass both
the public SNR test and our image filter. Reconstructing the precise list
and significance requires the unpublished high-confidence selection.

Optional early comparison with the smaller Big Ring

    python compare_br.py ../giantbr/inner.csv

This step uses relative digitized positions of the 51 Big Ring systems
in Lopez et al. 2024, arXiv:2402.07591, before the FITS cross-match.
br_in_gr.csv gives the original and tilted Giant Ring coordinates in Mpc,
the radius rho normalized to the central GA+NA ellipse and the distance
to the nearest Fig. 4 peak. No one-to-one matching was imposed. Use the
separate matched Big Ring table for individual spectroscopic measurements.

Conditional depth tests

    python outer_depth.py

This uses gr_annulus_sdss.csv and ../giantbr/inner_matched.csv. Results are
recorded in outer_depth.txt. For each of the 90- and 147-system selections
it permutes the observed depth coordinate w between fixed projected positions.
Systems on a shared background quasar are transferred as an ordered block to
another position block of equal size, allowing self-assignment. Each proposed
assignment must obey the original absorber redshift range and z_abs < z_QSO.
The proposal first places depths constrained by the radial slice independently
among their allowed slots and rejects collisions. Other singletons are placed
by uniform permutation. Pairs are permuted separately. A final rejection
discards any bound violation. Every admissible permutation therefore has
equal proposal probability. The method conditions on u and v, so individual
sky directions change. It assumes exchangeability within those constraints
and does not simulate full survey targeting or structure formation.

For each of 19999 draws per sample it refits three statistics. Smaller
residuals are favorable.

1. Minimum orthogonal RMS about a plane through the sample centroid.
2. Minimum RMS in depth after regressing w on an unwrapped angle around
   the published GA+NA ellipse. All phase cuts between adjacent points
   and either sign of slope are allowed. The fitted step is in Mpc/turn.
3. Minimum radial RMS for a sphere centered on the published projected
   ellipse center. The depth of the center is searched in 5 Mpc steps
   through the slice and the radius is the mean distance to the center.

The Monte Carlo p value is (1 + number of simulated residuals at or below
the observed value) / 20000. Holm correction covers three models and two
overlapping selections. A raw residual for one model cannot be compared
directly with the residual for another because their definitions differ.
These tests measure depth ordering at fixed projected shape. They do not
measure whether the projected shape itself is unusual. A null result does
not exclude all 3D models. Inner Big Ring offsets are descriptive only.
