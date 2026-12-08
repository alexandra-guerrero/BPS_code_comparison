# BPS_code_comparison

git repo for project comparing three population synthesis codes, the rapid BPS code COSMIC, the hybrid code COSMIC-METISSE, and the detailed code POSYDON.

## Workflow:

1.) Create single-metallicity initial binary populations with POSYDON using the `.ini` files in `./config` and run with POSYDONv2 OR download population files from the Zenodo data release below.

2.) Run `create_pos_ZAMS_large_number.py` (Only needed if you re-run POSYDON. Otherwise, can download these files from the Zenodo data release below.)
  - a.) creates the ZAMS DataFrame from POSYDON run to use as InitialBinaries in COSMIC and METISSE

3.) Run `run_cos-met_evolve.py` to evolve the InitialBinaries population with COSMIC and METISSE, for kicks and no kicks using the appropriate `argparse` flags

4.) Parse POSYDON population to retrieve BBH merger population and associated data for radii, HR, and remnant masses
  - a.) Run `create_PsyGrid_radii_data.py`: finds the maximum radii on the HMS-HMS MESA grid for all points. The resulting DataFrame is used for interpolation with real populations (in paper_figures.ipynb -- TODO: CHECK).
  - b.) Run `POS_HR_tracks.py`: saves the necessary data to create HR diagram tracks with POSYDON MESA points. The resulting DataFrame is used to create figures in paper_figures.ipynb (-- TODO: CHECK).
  - c.) ???

5.) Run `run_cosmic_parse_no-kicks.py` (TODO: rename for all functionality - make 1 script for COS/MET and kicks/no-kicks) to parse resulting COSMIC and METISSE population to extract all DCO mergers (BBH, BNS, and NSBH). 

6.) Pre-calculate maximum radii and remnant masses for COSMIC and COSMIC-METISSE populations. The resulting DataFrames are used to create figures in paper_figures.ipynb (-- TODO: CHECK).
  - a.) Run `run_cosmic_fine-timestep_rmax.py`
  - b.) Run `extract_remnant_mass.py`

## Summary of scripts

Scripts to run and parse POSYDON data:


`POS_rerun_binary_pop_fine-timestep.py` -- finds SMT mass transfer Cases before 1st SN using nearest neighbor interpolation

`POS_rerun_binary_pop.py` -- re-runs a single binary with fine timestep nearest neighbor interpolation

## Citation

If you use any of the material provided here, please cite: 

1. The paper: https://ui.adsabs.harvard.edu/abs/2026arXiv260821609G/abstract
2. The Zenodo entry for this repo: (TBD)
3. The Zenodo entry for the data release: (TBD) 

