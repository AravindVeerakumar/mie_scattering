# Mie Scattering Analysis

This folder contains the final Mie scattering comparison workflow built only from the two local Zemax detector irradiance text files in this project.

The script reads the raw detector exports, computes encircled energy from the raw pixel data, generates the final comparison plots, and writes a `final_verify.log` summary with the key EE values for both cases.

Lens A was used only as the formatting reference for the final verification style. No Lens A raw detector data is used anywhere in this folder.

## Purpose

This project compares two detector cases:

- `Without Mie Model`
- `With Mie Model`

For each case, the code:

- parses the Zemax detector irradiance grid
- computes cumulative encircled energy from the raw detector pixels
- calculates EE radii such as `EE50`, `EE70`, `EE75`, `EE80`, `EE90`, `EE95`, and `EE99`
- computes wing energy outside `2 mm`
- plots the EE comparison curve
- plots the spatial irradiance cross-section
- writes a final verification log

## Folder Contents

### Main files

- `mie_scattering_analysis.py`
  This is the main Python script for the whole project.
  It does all of the following:
  - loads the two raw detector text files
  - parses the `1024 x 1024` irradiance grid from each file
  - builds the detector radius map for EE analysis
  - computes encircled energy directly from the raw data
  - calculates the EE threshold radii
  - generates the output plots
  - writes `final_verify.log`

- `README.md`
  This documentation file.
  It explains what each file is for, how the workflow operates, what the outputs mean, and how to run the analysis again.

- `final_verify.log`
  This is the generated verification summary.
  It contains:
  - the project path
  - the command used to run the analysis
  - the source raw file name for each case
  - peak irradiance
  - wing energy outside `2 mm`
  - `EE50`
  - `EE70`
  - `EE75`
  - `EE80`
  - `EE90`
  - `EE95`
  - `EE99`
  - generated output file names
  - the SHA-256 hash of the EE comparison image
  - output image dimensions

### Raw input files

- `irradiance data for without mie model.txt`
  Raw Zemax detector export for the baseline case without the Mie model.

- `Irradiance data for wit mie model.txt`
  Raw Zemax detector export for the case with the Mie model.

These two text files are the source of truth for the calculations in this folder.

### Output folder

- `output/`
  This folder is generated and updated by the script.
  It contains the final output plots only.

Current output files:

- `output/encircled_energy_comparison.png`
  The main EE comparison figure.
  It contains:
  - a linear encircled energy plot on the left
  - a logarithmic `1 - EE` wing-energy plot on the right
  - a text summary block at the bottom with exact EE radii

- `output/spatial_profile_comparison.png`
  The detector center-row irradiance cross-section comparison.
  This shows how the spatial irradiance profile differs between the two detector cases on a logarithmic y-axis.

### Auto-generated cache folder

- `__pycache__/`
  Standard Python bytecode cache folder.
  It is not part of the analysis logic and can be ignored.

## Detector and Analysis Setup

- Detector size: `140 mm x 140 mm`
- Detector sampling: `1024 x 1024` pixels
- Analysis type: encircled energy from raw irradiance grid
- Wing energy limit: energy outside `2 mm`

## What The Script Computes

### 1. Detector grid loading

The script reads each Zemax detector listing file and reconstructs the full `1024 x 1024` irradiance matrix.

### 2. Radius map

Each detector pixel is assigned a radial distance from the detector center.
That radius is used to compute cumulative energy as a function of distance from the center.

### 3. Encircled energy

The EE calculation is based on the raw detector data:

1. convert irradiance to pixel power using detector pixel area
2. assign every pixel a radius from the detector center
3. sort pixels by radius
4. cumulatively sum pixel power
5. normalize by total power
6. find the radius where EE crosses each requested threshold

### 4. EE threshold radii

The workflow reports the radius where the encircled energy reaches:

- `EE50`
- `EE70`
- `EE75`
- `EE80`
- `EE90`
- `EE95`
- `EE99`

### 5. Wing energy

Wing energy is reported as the fraction of energy lying outside a radius of `2 mm`.

### 6. Spatial profile

The code also extracts the center row of the detector grid and plots the irradiance cross-section for visual comparison between the two cases.

## Output Explanation

### `final_verify.log`

This is the easiest file to read if you want the final numerical summary.

For each case it reports:

- the raw source file name
- peak irradiance
- wing energy outside `2 mm`
- `EE50`
- `EE70`
- `EE75`
- `EE80`
- `EE90`
- `EE95`
- `EE99`

This file is useful when:

- you want the exact reported radii without opening the figure
- you want a text-based verification record
- you want to compare later reruns against the same data

### `output/encircled_energy_comparison.png`

This figure has two panels.

Left panel:

- shows encircled energy versus radius
- x-axis is in millimeters
- y-axis goes from `0` to `1`
- both detector cases are shown together
- a summary box lists exact EE radii

Right panel:

- shows `1 - EE` on a logarithmic y-axis
- this emphasizes small differences in the scattering wings
- lower values mean less remaining energy outside the selected radius

### `output/spatial_profile_comparison.png`

This figure shows the center-row irradiance profile from the detector grid.

It is useful for seeing:

- the beam core shape
- differences in profile width
- differences in low-level wings on the log scale

## How To Run

Open a terminal in this folder:

```powershell
cd "c:\Users\arthi\OneDrive\Desktop\Codes\Aravind_Code\mie scattering"
```

Install the required Python packages if needed:

```powershell
pip install numpy matplotlib
```

Run the full workflow:

```powershell
python mie_scattering_analysis.py
```

## What Happens When You Run It

When the script runs, it will:

1. read the two raw irradiance text files
2. parse the detector matrices
3. compute the EE curve from raw pixel data
4. calculate all reported EE radii
5. compute wing energy outside `2 mm`
6. regenerate both output plots
7. rewrite `final_verify.log`

## Expected Generated Files

After a successful run, you should have:

- `final_verify.log`
- `output/encircled_energy_comparison.png`
- `output/spatial_profile_comparison.png`

## Typical Command Sequence

```powershell
cd "c:\Users\arthi\OneDrive\Desktop\Codes\Aravind_Code\mie scattering"
pip install numpy matplotlib
python mie_scattering_analysis.py
```

## Notes

- The EE values come from the raw Mie detector data in this folder only.
- The plotted curve may be displayed smoothly for readability, but the reported EE radii are computed from the raw detector data.
- If you rerun the script, the output images and `final_verify.log` will be overwritten with fresh results from the current raw files.
