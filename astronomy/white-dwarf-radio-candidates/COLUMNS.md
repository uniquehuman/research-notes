# Columns of the tables

Names not listed here explain themselves.

- `*_ep2016`: Gaia DR3 position, epoch 2016.0, degrees.
- `twd_k_if_radius_0p0125_rsun`, `twd_k_if_radius_0p009_rsun`: white dwarf temperature from photometry, for two assumed radii. Rough.
- `period_h`: adopted orbital period. The three main targets have refined values.
- `period_choice_basis`: why this period and not half or double.
  - `light_curve`: the two halves of the orbit look different.
  - `half_too_short_for_M_dwarf`: at half the period the M dwarf would not fit inside its Roche lobe.
  - `unconfirmed_could_be_half`: not decided. Two such systems are wrong by a factor of 2 (J0542+0518, J1239+7041; see `published_period_h`).
  - `single_signal_could_be_double`: one maximum per cycle adopted as the orbit.
- `alias_unambiguous`: no competing alias, see Section 2 of the preprint.
- `signal_amplitude_*`: half-amplitude at the strongest signal, which is half the adopted period for most systems.
- `status`: comparison with VSX and the literature. `not_found_in_checked_sources` is not proof of novelty.
- `published_period_h` can be the VSX period, which is not always orbital.
- `hmjd`: heliocentric modified Julian date, as given by ZTF.
- `gaia_g_scatter_ratio`: Gaia G-band scatter relative to the median star of that magnitude.
