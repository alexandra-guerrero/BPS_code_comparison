# BPS_code_comparison

git repo for project comparing three population synthesis codes, the rapid BPS code COSMIC, the hybrid code COSMIC-METISSE, and the detailed code POSYDON.

## Summary of scripts

Scripts to run COSMIC and COSMIC-METISSE populations:

`run_cosmic_evolve.py`

`run_cosmic_evolve_no-kicks.py`

`run_metisse_evolve.py`

`run_metisse_evolve_no-kicks.py`



Scripts to parse raw COSMIC and COSMIC-METISSE populations for (merging) BBHs:

`run_cosmic_parse.py`

`run_cosmic_parse_no-kicks.py` -- most up-to-date and allows for both kicks and no kicks

Scripts to pre-calculate maximum radii and remnant masses for COSMIC and COSMIC-METISSE populations:

`run_cosmic_fine-timestep_rmax.py`

`extract_remnant_mass.py`



Scripts to run and parse POSYDON data:

`create_pos_ZAMS_large_number.py` -- creates the ZAMS DataFrame from POSYDON run to use as InitialBinaries in COSMIC and METISSE

`create_PsyGrid_radii_data.py` -- finds the maximum radii on the HMS-HMS MESA grid for all points. Use for interpolation with real populations.

`POS_HR_tracks.py` -- saves the necessary data to create HR diagram tracks with POSYDON MESA points.

`POS_rerun_binary_pop_fine-timestep.py` -- finds SMT mass transfer Cases before 1st SN using nearest neighbor interpolation

`POS_rerun_binary_pop.py` -- re-runs a single binary with fine timestep nearest neighbor interpolation

## Citation

If you use any of the material provided here, please cite: 

1. The paper: https://ui.adsabs.harvard.edu/abs/2026arXiv260821609G/abstract
2. The Zenodo entry for this repo: (TBD)
3. The Zenodo entry for the data release: (TBD) 

