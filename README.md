# Sensor Characterization in ISETCam: Testing the EMVA 1288 Protocol Against Known Ground Truth

Psych 221 (Image Systems Engineering), Stanford, Fall 2026 — course project.

**Question.** EMVA 1288 is the industry standard for measuring image-sensor parameters
(gain, read noise, dark current, saturation, DSNU/PRNU, QE) from flat-field images, but for a
real sensor the true values are unknown, so its accuracy has never been checked.
Here a sensor with *known* parameters is simulated in ISETCam, the EMVA 1288 Release 4.0
protocol is run on the simulated frames, and the recovered values are compared with the truth.
Two published Baumer data sheets (Sony IMX487 and IMX541) are reproduced as an external check.

Full write-up: see `report/EMVA1288_wiki_report.wiki` (also on the course wiki).

## Requirements

- MATLAB (tested with R2025b)
- [ISETCam](https://github.com/ISET/isetcam) on the MATLAB path (`which ieInit` must resolve)
- No other toolboxes

## How to run

```matlab
addpath(genpath('<path to isetcam>'));
addpath('<path to this repository>');
s_emvaRun      % validation ladder, full-chain comparison, Figures 1-3   (~3 min)
s_emvaSweep    % data-budget sweeps: levels, frame pairs, averaged frames (~6 min)
s_emvaBaumer   % two Baumer data sheets, six operation points, Figures 5-8 (~4 min)
```

Each script prints its result tables and writes figures and `.mat` files to `local/emva/`
(created automatically, ignored by git).

## Files

| File | Purpose |
|---|---|
| `emvaSensorCreate.m` | ISETCam monochrome sensor and uniform bright/dark optical images from a ground-truth struct |
| `emvaFPNCreate.m` | PRNU gain map and DSNU offset map, drawn once so they are fixed across frames |
| `emvaCapture.m` | One raw frame: ISETCam mean electrons → shot, dark, FPN, read noise, well clip, black level, ADC |
| `emvaPairStats.m` | Mean and temporal variance from a frame pair, σ² = var(A−B)/2 |
| `emvaPhotons.m` | Photons per pixel from the optical image (for QE) |
| `emvaAcquire.m` | Bright and dark frame pairs at every exposure level, plus the clipped-pixel fraction used for saturation |
| `emvaAverage.m` | L-frame average for DSNU/PRNU |
| `emvaAnalyze.m` | All EMVA 1288 Release 4.0 estimators: K, σ_d, dark current, μ_e.sat, μ_e.min, SNR_max, DR, DSNU1288, PRNU1288, QE, LE |
| `s_emvaRun.m`, `s_emvaSweep.m`, `s_emvaBaumer.m` | Entry scripts (see above) |

## Notes

- The simulator uses ISETCam only for the scene, optics and the noise-free mean electron
  image. The noise chain is applied explicitly because ISETCam's `noiseFPN` redraws the
  DSNU/PRNU maps on every `sensorCompute` call, which would defeat the frame-averaging
  measurements EMVA requires.
- Saturation follows Release 4.0 §6.6 (exposure at which 0.1–0.2 % of pixels reach the maximum
  digital value). The resulting saturation capacity is by design a few percent below the
  physical full well (§2.7).
- References: EMVA 1288 Release 4.0 Linear, https://www.emva.org/standards-technology/emva-1288/ ;
  Baumer VLXT-83UV.I and VCXG-204M EMVA data sheets (links in the write-up).


