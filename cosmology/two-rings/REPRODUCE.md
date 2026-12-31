# Two rings. Check of 30 December 2026

This is a working replication and a robustness check. It does not establish a primordial origin of the structures, does not reproduce the closed list of the outer sample, and does not give a global probability of the discovery of the GR. Before the DESI counts, a local plan was written in rings/design.md. The analysis was not registered publicly. The digitization of SDSS and a trial check of the Planck image came before this plan. Secondary checks and modelling parameters were chosen in the course of the work.

## Repeat without downloading the source catalogues

Python 3.12, NumPy 2.3.5 and Pillow 13.0.0 were used. Run it in a separate copy of this folder. The script updates the tables and logs in it.

```sh
python3 -m pip install -r requirements.txt
python3 run.py
```

The command python3 run.py --quick uses saved results of the heavy simulations and of two permutation tests of depth. A full run without the --raw flag recomputes the statistics from the saved DESI field, the tables of individual SDSS systems and the saved WMAP data. For the map, this mode recomputes the Gaussian check. The observed values and the random positions are already saved. The random numbers are deterministic for a given version of the libraries. Small numerical differences on other platforms are possible.

To build the report you need XeLaTeX or Tectonic, Times New Roman and Arial. From the rings directory, run tectonic giant_ring.tex. The tables in the text correspond to the saved run. If the method is changed, the numbers in the text do not update by themselves. figures.py builds the figures and the local interactive projection rings_3d.html.

## Full check of the sources

Download four files into one folder. By default, the Downloads folder of the current user is used. If needed, the environment variable DATA points to another folder.

- [MgII-Absorbers-DR1.fits](https://data.desi.lbl.gov/public/dr1/vac/dr1/mgii-absorber/v1.0/MgII-Absorbers-DR1.fits) from DESI. SHA-256 38c2e6281ce983a2b34b5810fdf0e3021cebaad3848cfc1cca974f185901bddf.
- [SDSS_DR16_QSO_based_MgII_Absorber_Catalog.fits](https://wwwmpa.mpa-garching.mpg.de/SDSS/MgII/fits_files/SDSS_DR16_QSO_based_MgII_Absorber_Catalog.fits) from Anand and co-authors. SHA-256 c833156aadfd7566a4122d1d9f5ec975fd1f41711c8ecddd380e6963dbfb49eb.
- [wmap_ilc_9yr_v5.fits](https://lambda.gsfc.nasa.gov/data/map/dr5/dfp/ilc/wmap_ilc_9yr_v5.fits) from NASA LAMBDA. SHA-256 4501090f824f9140e916339f9e8e490333f6ffe4257a6ee6a02526c8640099a9.
- dr16subset.csv from [Astro Data Lab, NSF NOIRLab](https://datalab.noirlab.edu/data-explorer?showTable=sdss_dr16.dr16q). A CSV export with the header ra,dec,z. Our file had SHA-256 604da20937e86bf6a0810aebb92e39373afa0b2b5ca29c9b352548bd505d98d2. The order of the rows may change. What matters is the set of positions, the number of rows and the limits.

```sql
SELECT ra, dec, z FROM sdss_dr16.dr16q
WHERE ra BETWEEN 180 AND 249 AND dec BETWEEN 25 AND 67
```

```sql
SELECT COUNT(*) AS nrows, MIN(ra) AS minra, MAX(ra) AS maxra, MIN(dec) AS mindec, MAX(dec) AS maxdec
FROM sdss_dr16.dr16q WHERE ra BETWEEN 180 AND 249 AND dec BETWEEN 25 AND 67
```

Before the export, the interface showed 135101. A direct COUNT and the CSV itself gave the same number, 175484. The extrema from the independent query are checked in audit.py. All directions of the selected DESI field are inside these limits with a margin. All quasars are used, even if they have no Mg II. The union of masks also includes all directions of the Mg II catalogue. Four rows of the extended DESI sample with matches in Mg II had no DR16Q matches within 2 arcseconds and are also excluded. None of them is a hit on the rim.

```sh
python3 run.py --raw
```

The command rebuilds the samples from the catalogues, checks the registration against the saved numerical measurements of two figures, and recomputes WMAP from the FITS file. The original materials of the observatories and the full catalogues are not repackaged. To repeat the digitization of the GR figures, see giantgr/README.txt. The BR method is given in giantbr/inner_notes.md.

## Map of the results

- rings/field.csv contains 2492 DESI rows before the main quality threshold. row1 is counted from one. sdss_mg and sdss_qso are equal to one when there is a match within 2 arcseconds. rings/paired.csv compares all 30 systems of the base band, before the exclusion of SDSS, with previous measurements. The velocity tolerance is 300 km/s. The number of matches does not change at 100 km/s.
- rings/counts.csv, counts.log and points.csv contain the test of the fixed region, alternative models, thresholds and the check of the registration. The base p is one-sided, for an excess. The column maxT_p applies only to the candidates of the corresponding family and is not used as a correction to the results of the publication. The neighbouring control bands are not included in the family. The block variant changes distances in blocks between sightlines of the same multiplicity. The ordinary permutation keeps the number of observed absorbers in the field. It does not reconstruct the selection function of all spectra.
- rings/coverage.log and coverage.csv contain the exact expected number over all allowed assignments of redshifts within the groups and a sensitivity analysis. The angle is counted in the plane of the normalized ellipse from the semi-major axis. The number 14 refers to systems of the given wide pool. It is not the number of all observed quasars. In the power analysis, each individual probability q is replaced by f q/(1−q+f q). The distribution of the independent sum is computed by convolution. This models a change in the odds of a hit with the directions kept, without modelling the formation of a ring.
- giantgr/gr_annulus_sdss.csv contains 147 candidates, of which 90 have dual_filter=1. The figures of the paper by [Lopez and Clowes](https://arxiv.org/html/2604.17534v2) were used. giantgr/outer_depth.txt and giantbr/inner_depth.json contain the depth checks. They are conditional on the observed projection and the selection. giantbr/inner_matched.csv contains the reconstructed coordinates of 51 systems from the [Big Ring](https://arxiv.org/pdf/2402.07591).
- rings/centers.log gives the transverse and spatial estimates. In the brackets, each model has the estimate from the data, then the 2.5th, 50th and 97.5th percentiles. The fixed transverse centre of the GR, unlike the free centre of the BR, is set by the original hypothesis. The depth of the GR centre is chosen on a grid with a step of 5 Mpc. The use of spheres is a sensitivity check. Common clouds, epoch and cause are not established.
- rings/mock_counts.npz stores the results of 1024 pairs of simulations and 49 shifts. rings/mock.log contains auxiliary maxima of the standardized count. Because the numbers are small, the report gives priority to the discrete ranks at the end of coverage.log. For each position, the upper tails are computed over the combined 1025 realizations, including the observation. For each field, the smallest such tail is chosen. The final fraction of fields with a minimum not above the observed one takes tied ranks into account. The comparison is limited to this family of shifts. These are approximate conditional fields, not a reproduction of FLAMINGO.
- giantcmb/WMAP.md and giantcmb/report_wmap contain the main numerical temperature test and an assessment of its reliability. [WMAP TT](https://lambda.gsfc.nasa.gov/data/map/dr5/dcp/spectra/wmap_tt_spectrum_9yr_v5.txt) and [ILC DR5](https://lambda.gsfc.nasa.gov/product/wmap/dr5/ilc_map_info.html) were used. The WMAP and Planck data relate to one sky.
- The secondary colour check in giantcmb/report_planck and report_planck4 uses illustrations. It must not be interpreted as a temperature measurement. To repeat it separately, three pictures from Planck 2018 I and IV are needed in giantcmb. [pI6.jpeg](https://arxiv.org/html/1807.06205v2/moll_temp_v2.jpg), [planck215.png](https://arxiv.org/html/1807.06208v2/compsep_unionmask_T_v4.png), [planck219.png](https://arxiv.org/html/1807.06208v2/mask_inpainting_n512.png). The sizes and the digitization of the illustrations may differ.

```sh
cd giantcmb
python3 cmb_official.py --ra 214.57383 --dec 46.06251 --roll 6.3935 --distance 2837.0478276 --step 2 --n 5000 --output report_planck
python3 cmb_official.py --ra 214.57383 --dec 46.06251 --roll 6.3935 --distance 2837.0478276 --step 4 --n 5000 --output report_planck4
```

To publish the results, correct attribution of the original surveys and a check of their current requirements are needed. Acknowledgments to the research groups of DESI, SDSS, Astro Data Lab at NSF NOIRLab, NASA LAMBDA, the WMAP Science Team and the ESA Planck Collaboration.
