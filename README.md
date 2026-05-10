# Stellar Constellation Detection

A MATLAB pipeline for detecting stars in night sky images and verifying constellation geometry against astronomical catalog data. Developed as a final project for the Digital Signal Processing course at Wrocław University of Science and Technology.


## Pipeline

### 1. Sky Masking
Local variance is computed for each pixel using a square averaging window. Low-variance regions correspond to smooth sky background. The largest connected low-variance component is selected as the sky ROI and holes are filled.

<div align="center">
<img src="output/sky_mask_smooth.png" width="30%"/>
<img src="output/sky_roi.png" width="30%"/>
<img src="output/roi_border.png" width="30%"/>
</div>

*Smooth region mask → largest connected component → final sky ROI with boundary*


### 2. Background Subtraction & Star Detection
A large averaging filter estimates the slow-varying background (light pollution, sky glow). Subtracting it produces a residual image where stars appear as sharp peaks.

Detection uses a **MAD-based robust threshold**:

```
T = median(R) + k × 1.4826 × MAD(R)
```

where `k` is tuned per image. Nearby peaks are consolidated into blobs; each blob yields one star coordinate.

<div align="center">
<img src="output/local_variance_map.png" width="45%"/>
</div>

*Local variance map used for sky masking*

<div align="center">
<img src="output/peak_noisy.png" width="30%"/>
<img src="output/stars_kept_noisy.png" width="30%"/>
<img src="output/final_const_noisy.png" width="30%"/>
</div>

*Peak candidates → after blob consolidation → final detections (noisy JPEG)*

<div align="center">
<img src="output/peak_png.png" width="30%"/>
<img src="output/stars_kept_png.png" width="30%"/>
<img src="output/final_const_png.png" width="30%"/>
</div>

*Same stages on the high-resolution PNG*


### 3. Geometric Verification
All pairwise Euclidean distances between detected stars are computed and normalized to the Dubhe–Merak baseline to remove dependency on image scale. Normalized ratios are compared against catalog angular separations from the [SIMBAD database](https://simbad.u-strasbg.fr/).

<div align="center">
<img src="output/stars_dipper.png" width="30%"/>
<img src="output/const_dipper.png" width="30%"/>
<img src="output/final_dipper.png" width="30%"/>
</div>

*Detected stars → constellation edges → final labeled Big Dipper*


## Results

```
MAE  = 0.0215
RMSE = 0.0258
```

The detected geometry closely matches the reference despite unknown image scale and centroid localization error.


## Configuration

All parameters are set in the `CFG` struct at the top of `star_detection.m`. Each entry corresponds to one input image:

| Parameter | Description |
|-----------|-------------|
| `ds` | Downsampling factor — set higher for large images to reduce runtime |
| `wVar` | Local variance window size for sky masking — larger = smoother boundary |
| `TvPercent` | Percentile threshold for low-variance regions — lower = more sky included |
| `wbg_full` | Background averaging kernel size — must be larger than apparent star size |
| `k` | Detection strictness — higher k = fewer detections; tune by inspecting residual histogram |
| `Nkeep` | Maximum number of star blobs to keep (largest area first) |

To process only specific images, set `processIdx`:
```matlab
processIdx = [1, 3]; % process noisy JPEG and Big Dipper only
```


## Project Structure

```
star-detection/
├── star_detection.m          # Main pipeline
├── big_dipper_reference.m    # Catalog reference geometry (SIMBAD J2000)
├── assets/
│   ├── noisy_sky.JPG         # Noisy JPEG — tests detection under noise
│   ├── sky.png               # High-res PNG — tests dense star fields
│   └── big_dipper.jpg        # Used for geometric verification
├── output/                   # Pipeline output figures
└── docs/
    └── report.pdf            # Full technical report with methodology and references
```

Full methodology, equations, and references are in [`docs/report.pdf`](docs/report.pdf).


## Requirements

- MATLAB with Image Processing Toolbox
- No external dependencies