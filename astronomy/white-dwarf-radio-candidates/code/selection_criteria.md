# Frozen selection, written before any radio match (2026-12-31 UTC)
Input: Gaia DR3 (1.81e9 sources, STScI public S3).
A. Astrometry: parallax/error >= 5; ruwe < 1.6; BP and RP present; |C*| < 4 sigma (Riello+2021 corrected flux excess).
B. HR position ("bridge"): 0.8 < BP-RP < 3.5; M_G at least 1.2 mag fainter than the main-sequence locus;
   M_G < 2.7*(BP-RP) + 10.7 (excludes single white dwarfs).
C. Tangential velocity < 200 km/s (removes most halo subdwarfs).
Positive controls: ILT J1101+5521, AR Sco, J1912-4410 must pass. GLEAM-X J0704-37 (G=20.8, parallax -0.2+-1.0) is expected to FAIL:
   the parallax route cannot see systems that faint.
Radio match: position moved to survey epoch, radius 2.5 arcsec (VLASS), 2.5 arcsec (LoTSS), 3 arcsec (ASKAP/SRSC).
Control: same match with the star list shifted by 8 offsets of 60-120 arcsec.
Claim rule: an excess over the control is needed; each surviving match is checked for a background galaxy/AGN before being called a candidate.

## Amendment 1 (before matching the sample to VLASS/LoTSS, after seeing the SRSC radio-star table)
AR Sco fails |C*|<4 (it has 5.5) because strong variability inflates the flux excess. A positive control must pass, so:
|C*| < 4, OR (C* < 10 AND Gaia G fractional scatter sqrt(N)*err/flux > 0.1). Nothing else changed.

## Amendment 2 (written before any VLASS match was computed)
The Gaia cut alone keeps ~1M stars per 15% of partitions, mostly ordinary faint M dwarfs whose BP flux is biased high. Gaia photometry cannot separate them at G~20
(ILT J1101 itself sits on the main sequence in M_G vs G-RP). So every radio match north of dec -30 is tested in Pan-STARRS:
 "blue excess" = (g-r) at least 0.15 mag AND 2 sigma bluer than the dwarf locus at its r-i. ILT J1101: r-i=1.60, g-r=0.98 vs 1.22 -> passes (2.4 sigma).
The same PS1 test is applied to the control (shifted) matches, so the expected number of chance survivors is measured, not assumed.

## Second pass: ZTF periods (written before looking at any bulk period result)
Targets: PS1 blue excess at 3 sigma, dgr>-2, plx/err>7, pm/err>8, PS1 g<20.7, PS1 detections>15, plus all real VLASS matches within 1.5".
Accept as periodic: 2.15-36 cycles/day, >0.045 c/d away from integers, lunar-phase trend removed, log10(FAP)<-8, signal seen separately in g and r (each lf<-3).
Added before any bulk result: the colour cut misses AR Sco and MQ Dra (non-simultaneous bands, cyclotron light), so a second class is searched too:
Gaia G scatter >2x and >4 sigma above the median for its magnitude, plx/err>7 (6,649 more stars). AR Sco and MQ Dra are in it.

## Third class (post hoc, defined after J1435-1747 stood out in the period pass)
"Prototype-like": SED fit with M3-M6 dwarf + white dwarf of 0.0125 Rsun gives T_WD 4500-8000 K (ILT J1101 gives 6000 K, M4.4 with the same code). 1,206 stars. Period search run on them next,
variable ones first. Because this class was defined after seeing J1435-1747, its members are a target list, not a statistical sample.
