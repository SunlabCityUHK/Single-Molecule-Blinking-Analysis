# Single-Molecule-Blinking-Analysis

MATLAB code for single-molecule fluorescence movies: spot detection, 2D Gaussian localization, intensity-to-photon conversion, threshold-based ON/OFF segmentation, blinking counts, ON/OFF durations, photon statistics, and duty cycles. HMM and kinetic model fitting are not included.

## Input

- A Nikon `.nd2` movie, a single TIFF stack, or a folder of single-frame `.tif` / `.tiff` images.
- **Bleach Curve Analysis Only** requires existing `localization_results*.mat` files from a previous run. Choose **Full analysis** to start with raw images.
- Optional: a bright-field image for drawing regions of interest.

## System requirements

The scripts were tested using MATLAB R2024a on Windows 11 (64-bit).
Image Processing Toolbox, Optimization Toolbox and Statistics and
Machine Learning Toolbox are required. Parallel Computing Toolbox
is optional for parallel processing. Bio-Formats 8.1.1 is included
for reading Nikon ND2 files.Keep the bundled `bfmatlab/` reader and 
its Java package for ND2 input.

## Run and parameters

Open and run `Dye_Analysis_Main.m`. It adds the function folders automatically and prompts for analysis mode, input data, frames, and ROI. Batch dataset selection is available for blinking analysis.

Edit these parameters in the main script for your experiment:

| Parameters | Purpose |
| --- | --- |
| `defaultStartDir` | Initial data browser folder; replace the example local path |
| `camera.gain`, `camera.QE` | Camera conversion to photons |
| `camera.exposure_time`, `camera.frame_interval` | Exposure and frame interval in seconds |
| `IM_info`, `EM_wave_FP` | Pixel size `[x, y]` in nm and emission wavelength in nm |
| `threshold`, `mask_sz`, `peakFilter`, `pkfndBgMethod` | Spot detection and background filtering |
| `localizationFilters`, `threshold_distance`, `closePointsHandling` | Quality filtering and nearby-spot handling |
| `halfsquare`, `signalChange`, `maxBridgeFrames` | Trace ROI half-width, ON threshold, internal OFF-gap bridging |
| `backgroundMethod`, `blinkingFrameRangeOption` | Background method and analyzed frames |
| `validationMode`, `enablePhotonTraceVis` | Validation and trace plots |
| `debugMode`, `debugFrames`, `speedMode` | Diagnostics and parallel processing; debug mode disables speed mode |

`localizationFilters` has rows `[enable; minimum; maximum]` and columns `[sigmaX_nm, sigmaY_nm, ellipticity, errX_nm, errY_nm, integrated intensity, sigmaXY product, amplitude]`.

## Results and structure

Outputs include localization/blinking MAT files, molecule and summary CSV/Excel tables, diagnostic plots, photon traces, and duty-cycle plots. Single-dataset outputs go to `Analysis_Results/` beside the input dataset; batch blinking runs use the selected master output folder. Run folders include timestamps.

```text
Dye_Analysis_Main.m          Main entry point and parameters
functions/localization/     Spot detection, Gaussian fitting, quality filtering
functions/blinking/         Threshold segmentation and blinking statistics
functions/photometry/       Intensity-to-photon conversion
functions/io/               Input selection, image reading, saving, workflow helpers
functions/visualization/    Plot helpers used by the analysis
bfmatlab/                   Third-party Bio-Formats reader
useless/                    Unused tools and older scripts (off the runtime path)
Presentations/              Existing comparison slides and images (excluded from Git)
```


## Author contributions

Xiaoming Zhu and Bing Fu developed the MATLAB scripts for 
single-molecule localization and blinking analysis.

City University of Hong Kong, Hong Kong SAR, China
