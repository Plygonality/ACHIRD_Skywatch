# GW150914: the recording and the merger, in sync

On 14 September 2015 LIGO recorded a gravitational wave for the first time. This project recovers it from
the public Hanford recording, simulates the two black holes that made it, and shows both on one clock.

**Data:** [Gravitational Wave Open Science Center](https://gwosc.org) (LIGO/Virgo/KAGRA),
[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The recording was cleaned here.

## Run it

```bash
cd gw150914
python -m pip install -r requirements.txt    # the video also needs ffmpeg
python make_figures.py                       # phases 1-3 and the mass scan, about 20 s
python window.py                             # sliders; needs a screen and tkinter or PySide6
python make_video.py --height 360            # quick video
python make_video.py                         # 1080p, about 35 minutes on 4 cores
python -m pytest tests                       # tests on real data are skipped if gwosc.org is unreachable
```

The 1.4 MB of data is downloaded into `data/` on first use.

## What is not real

- **The discs and the stars are invented.** The real pair probably had no bright discs: it would have looked
  like two black patches that distort the sky behind them. The camera angle is invented too.
- **The bending of light is an approximation.** The bending of one hole is exact for a hole without spin.
  For two holes the two effects are added, and gravity does not simply add. The holes also stand still while
  each ray crosses the picture.
- **The final plunge is a fitted curve**, not a solution of Einstein's equations. The exact answer needs
  numerical relativity. The curve starts at x = 0.26, less than 1 ms before the merger.
- **After the merger** the drawn holes slide into one within 4 ms. That movement is invented.
- **"Separation" is Kepler's formula**, r = (GM/w²)^(1/3), applied to the orbital speed w in the frame of the
  source. Close to the merger distance has no unique meaning, so read it as an indication.

## Results

DERIVED from the recording by `make_figures.py`; all numbers are in `results/numbers.json`.

| Check | Result | Target |
|---|---|---|
| Cleaned strain against LIGO's published trace, no shift | 0.959 | above 0.95 |
| LIGO's prediction through this filter, against the cleaned strain | 0.853 | above 0.8 |
| **This simulation against the cleaned strain** (35.6 and 30.6 solar masses) | **0.802** | none set |
| Best match of any pair of masses in the scan | 0.848 | |
| Merger time | GPS 1126259462.420 | |
| Signal-to-noise ratio, found by searching all 32 s | 17.8 | |
| Separation from the first frame to the merger | 960 to 351 km | 700-1200 to below 400 |
| Final hole | 63.0 solar masses, spin 0.68 | |

A match is a normalised correlation over the 0.21 s around the merger. It cannot reach 1, because the
recording still contains noise: LIGO's own prediction reaches 0.853.

![Before and after cleaning](results/1_before_after.png)
![Simulation on the recording](results/2_match.png)

### The masses are a ridge, not a point

![Mass scan](results/3_mass_scan.png)

Along the line of constant chirp mass through the best point the match changes by 0.01 for mass ratios from
0.6 to 1. A chirp mass 20-25% off that line costs about 0.1. So this fit measures one combination of the
masses well, and hardly says how the total is divided.

The best point (44 and 20 solar masses, chirp mass 25.4) is **not a measurement of the masses**. LIGO's
values have chirp mass 28.7 and score 0.05 lower here. The match has no error model, and this simple wave is
least accurate in the last cycles, where the signal is strongest.

## How it works

| File | Phase |
|---|---|
| `strain.py` | 1. Welch noise level (4 s segments, median), whitening, zero-phase 35-350 Hz bandpass |
| `waveform.py` | 2. Inspiral, plunge, ringdown, redshift |
| `matching.py` | 3. The same cleaning for the simulated wave, then the best time and phase |
| `window.py` | 4. Interactive window |
| `scene.py`, `make_video.py` | 5. Ray tracer (numba) and video |
| `validation.py` | Comparison with LIGO's traces, which are used nowhere else |

- **Distance hardly changes the match.** The match ignores size. Distance sets the size of the red curve,
  and stretches the wave a little through the redshift.
- **Size of the wave.** The simulation gives the wave of a face-on pair straight above the detector. The
  recorded wave is 0.53 times that, a plausible value for a tilted orbit elsewhere in the sky. The
  window uses this one factor for all settings.
- **Merger time.** Zero is the moment the simulated wave is strongest. Cleaning favours high frequencies, so
  the envelope of the red curve peaks 1.5 ms later, while the drawn holes become one.
- **Playback** runs 48 times slower than reality at the start and 217 times at the end. The plot covers
  0.228 s of real time.

## Sources of the formulas

| Used for | Source |
|---|---|
| Energy loss up to second post-Newtonian order (TaylorT4) | Buonanno et al. 2009, [arXiv:0907.0700](https://arxiv.org/abs/0907.0700) |
| Plunge: Backwards-One-Body curve | McWilliams 2019, [arXiv:1810.00040](https://arxiv.org/abs/1810.00040); "news" form: Kankani & McWilliams 2025, [arXiv:2510.25012](https://arxiv.org/abs/2510.25012) |
| Final spin | Barausse & Rezzolla 2009, [arXiv:0904.2577](https://arxiv.org/abs/0904.2577) |
| Final mass | Barausse, Morozova & Rezzolla 2012, [arXiv:1206.3803](https://arxiv.org/abs/1206.3803) |
| Frequency and damping of the ringdown | Berti, Cardoso & Will 2006, [arXiv:gr-qc/0512160](https://arxiv.org/abs/gr-qc/0512160), Table VIII |
| Redshift from distance | Planck 2015, [arXiv:1502.01589](https://arxiv.org/abs/1502.01589) |
| Default masses (source frame) | GWTC-1 catalogue 2019, [arXiv:1811.12907](https://arxiv.org/abs/1811.12907) |
| LIGO's published traces | Abbott et al. 2016, [arXiv:1602.03837](https://arxiv.org/abs/1602.03837) |

This code was written with an AI tool.
