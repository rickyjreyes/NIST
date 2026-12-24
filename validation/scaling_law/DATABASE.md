# Atomic scaling database

`atomic_scaling_database.csv`: one row for each of the 255 eligible NIST spectra. Empty = not defined or not available, never zero.
The 13 spectra with fewer than 200 usable lines are listed but left out of every test. The p-values are separate tests and must not be merged.

| Column | Filled | Meaning |
|---|---|---|
| `spectrum` | 255 | element and stage, I = neutral atom |
| `element` | 255 | chemical symbol |
| `Z` | 255 | nuclear charge |
| `charge` | 255 | charge of the ion |
| `electrons` | 255 | number of electrons; the isoelectronic sequence |
| `period` | 255 | row of the periodic table |
| `group` | 225 | column of the periodic table; empty for lanthanides and actinides |
| `block` | 255 | s, p, d or f |
| `configuration` | 255 | ground configuration (NIST) |
| `S` | 248 | spin of the ground term |
| `L` | 248 | orbital angular momentum of the ground term |
| `J` | 254 | total angular momentum of the ground level |
| `valence_electrons` | 255 | electrons in the open and outermost shells |
| `ionization_energy_eV` | 255 | NIST |
| `ionization_energy_HF_eV` | 255 | difference of two Hartree-Fock calculations |
| `correlation_eV` | 255 | NIST minus Hartree-Fock: what electron correlation adds to the binding |
| `Zeff_energy` | 255 | n sqrt(2 e), e = Hartree-Fock energy of the outermost electron |
| `Zeff_radius` | 255 | charge of the hydrogen-like orbital with the same mean radius |
| `Zeff_Slater` | 255 | Z minus Slater's screening constant |
| `screening_Slater` | 255 | Slater's screening constant for the outermost electron |
| `radius_outer_a0` | 255 | mean radius of the least bound shell, Hartree-Fock, in Bohr radii |
| `radius_ion_a0` | 255 | mean radius of the largest shell |
| `radius_core_a0` | 243 | mean radius of the largest inner shell |
| `radius_peak_a0` | 255 | radius of maximum density of the largest shell |
| `radius_rms_a0` | 255 | root mean square radius of all electrons |
| `ionic_radius_Shannon_pm` | 42 | tabulated crystal value, six neighbours where available (mendeleev) |
| `atomic_radius_pm` | 64 | empirical, neutral atoms only (mendeleev) |
| `polarizability_au` | 66 | neutral atoms only (mendeleev) |
| `spin_orbit_cm` | 194 | largest spin-orbit constant of an open shell, Hartree-Fock |
| `repulsion_F2_cm` | 172 | largest Slater integral F2 of an open shell, Hartree-Fock |
| `coupling_ratio` | 172 | spin-orbit / F2: small = LS, large = jj coupling |
| `fine_structure_cm` | 224 | median measured splitting of a term |
| `lines` | 255 | usable lines |
| `measured_share` | 255 | share of the usable lines with an observed wavelength; the others are calculated from energy levels |
| `decades` | 255 | range of the list in powers of ten |
| `lowest_cm` | 255 | smallest wavenumber of the usable lines |
| `highest_cm` | 255 | largest wavenumber of the usable lines |
| `sources` | 255 | literature sources in the list |
| `listed_share` | 226 | share of the allowed pairs of known levels that are listed |
| `labelled_share` | 255 | lines with two usable configurations |
| `forbidden_share` | 255 | lines marked as forbidden (not electric dipole) in the list |
| `spin_change_share` | 171 | lines that change the spin (LS-labelled lines only) |
| `same_shell_share` | 207 | lines with no change of n (labelled lines) |
| `sp_share` | 207 | lines in which an electron goes between s and p (labelled lines) |
| `pd_share` | 207 | between p and d |
| `df_share` | 207 | between d and f |
| `fg_share` | 207 | between f and g |
| `arrays` | 212 | number of transition arrays |
| `arrays_effective` | 212 | 1 / sum of squared shares |
| `array_1` | 212 | largest array |
| `array_1_lines` | 212 | number of its lines |
| `array_1_cm` | 212 | geometric mean energy |
| `array_2` | 210 | second largest array |
| `array_2_lines` | 210 | number of its lines |
| `array_2_cm` | 210 | geometric mean energy |
| `two_array_share` | 210 | share of the labelled lines in these two |
| `two_array_ratio` | 210 | higher / lower mean energy |
| `k_first_order` | 208 | 2 pi / ln(ratio) |
| `k` | 255 | best frequency in ln E (survey scan, at least 3 cycles) |
| `k_low` | 255 | 68% interval, lower end |
| `k_high` | 255 | 68% interval, upper end |
| `recurrence_ratio` | 255 | lambda = exp(2 pi / k) |
| `amplitude` | 255 | relative amplitude A of the fitted wave |
| `phase` | 255 | phase in ln(E / 1 per cm) |
| `cycles` | 255 | cycles inside the range |
| `stable` | 255 | same k with three bin sizes |
| `p_poisson` | 255 | against a smooth list without clumps |
| `p_cox` | 255 | against clumped lists without a wave (primary) |
| `p_cox_holm` | 242 | the same, corrected for 242 spectra |
| `p_holdout` | 255 | k, phase and amplitude learned on 3 of 4 regions, tested on the 4th |
| `p_levels` | 208 | against shifted terms |
| `p_sources` | 255 | against source-by-source coverage |
| `p_resmooth` | 255 | Poisson, background and bin size refitted |
| `verdict` | 255 | survey rule |
| `k_theory` | 198 | best frequency of the Hartree-Fock line list |
| `theory_match` | 198 | correlation of the observed with the theoretical curve |
| `theory_match_measured` | 178 | the same with lines of observed wavelength only |
| `p_height_theory` | 198 | share of ordinary theoretical lists with a peak at least as high |
