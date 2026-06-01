# Robust Path Following Simulation Code for an Underwater Snake Robot

This repository contains MATLAB simulation code associated with the underwater snake robot path-following study in `sci03.pdf`.

## Contents

- `run_sci03_no_plot.m`  
  Non-graphical MATLAB script. It runs the numerical simulations and saves `sci03_no_plot_results.mat`.
- `image*.png`  
  Existing figure/image assets kept with the release package.
- `CITATION.cff`  
  Citation metadata for GitHub/Zenodo.
- `.zenodo.json`  
  Zenodo metadata template.
- `LICENSE`  
  MIT license for the released code.

## Requirements

- MATLAB R2021b or newer is recommended.
- No external MATLAB toolbox is required by `run_sci03_no_plot.m`.

## Usage

From MATLAB:

```matlab
cd('path/to/11')
run('run_sci03_no_plot.m')
```

The script prints summary metrics and saves:

```text
sci03_no_plot_results.mat
```

## DOI Release Workflow

A DOI cannot be generated from a local folder alone. To obtain a DOI:

1. Create a public GitHub repository with the contents of this folder.
2. Connect the repository to Zenodo at <https://zenodo.org/account/settings/github/>.
3. Create a GitHub release, for example `v1.0.0`.
4. Zenodo will archive the release and mint a DOI.
5. Replace the placeholder DOI in `CITATION.cff` and `.zenodo.json` with the minted DOI.

After release, the DOI URL will look like:

```text
https://doi.org/10.5281/zenodo.XXXXXXX
```

## Citation

Please cite the archived Zenodo DOI after it is minted.
