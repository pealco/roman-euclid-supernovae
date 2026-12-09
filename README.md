# Extragalactic Supernovae Discovered by Cross-Matching ESA Euclid DR1 and NASA Roman First Light (`AT 2026amtf` & `AT 2026amqv`)

![Animated Before and After Blink](figures/fig3_blink_euclid_to_roman_SN1_SN2.gif)

Within hours of NASA's December 7, 2026 release of first-light observations from the **Nancy Grace Roman Space Telescope**, we cross-matched more than **1.9 million sources** between the **European Space Agency (ESA) Euclid Data Release 1** archive (2024–2025) and **NASA Roman Wide Field Instrument (WFI)** catalogs (October 2026). After eliminating commissioning Level-3 hot-pixel leaks and Euclid catalog deblending misses through direct pixel cutouts and raw Level-2 exposure audits, **two extragalactic Type Ia supernova candidates** (`SN-1` and `SN-2`) survived every check:

- **`SN-1` → [`AT 2026amtf`](https://www.wis-tns.org/object/2026amtf) (New IAU Discovery):** Registered on the IAU Transient Name Server (TNS) as a new discovery in Abell 3128 (`PID 1061`, a single-epoch commissioning field not searched by the Roman RAPID difference-imaging pipeline).
- **`SN-2` → [`AT 2026amqv`](https://www.wis-tns.org/object/2026amqv) (Independent Recovery of Caltech/IPAC RAPID Transient):** Upon submitting to TNS on December 9, 2026, we confirmed that `SN-2` in Euclid Deep Field South (`PID 1062`) had been reported hours earlier (December 8, 2026, 18:04 UTC) by Caltech/IPAC's official NASA Roman **RAPID** team (Kasliwal et al., [TNS AstroNote 2026-359](https://www.wis-tns.org/astronotes/astronote/2026-359), `2026TNSAN.359....1K`) as one of 14 vetted commissioning ground-truth transients. Our six-band photometry and Euclid Deep upper limits are now attached to `AT 2026amqv` on TNS, providing an independent blind validation of our Euclid × Roman pipeline.

> **Full Technical Paper:** Read the complete astrophysics manuscript — including full methodology, all rejected commissioning false positives, the `romancal` v1.0.2 vs. v1.2.0 Level-3 bad-pixel proof, SED modeling, and a dedicated critical-referee discussion — in **[`paper/manuscript.md`](paper/manuscript.md)**.

![Hero Discovery Showcase](figures/fig1_roman_euclid_supernovae_hero.png)

---

## 1. Executive Summary of Discoveries

| Property | `SN-1` (`AT 2026amtf`) | `SN-2` (`AT 2026amqv`) |
|---|---|---|
| **IAU TNS Designation** | **[`AT 2026amtf`](https://www.wis-tns.org/object/2026amtf)** (New discovery; Reporter: Pedro Alcocer) | **[`AT 2026amqv`](https://www.wis-tns.org/object/2026amqv)** (Prior discovery: Caltech/IPAC RAPID, [AstroNote 2026-359](https://www.wis-tns.org/astronotes/astronote/2026-359); independent recovery + 6-band photometry attached) |
| **Field / MAST Program** | Abell 3128 (`PID 1061`, PI: J. Schlieder) | Euclid Deep Field South (`PID 1062`, PI: R. Hounsell) |
| **Roman Skycell** | `054m53x62y38` | `057m50x52y61` |
| **Coordinates (ICRS J2000)** | `52.537442°, −52.521847°` (`03:30:08.986, −52:31:18.65`) | `58.505440°, −49.397472°` (`03:54:01.306, −49:23:50.90`) |
| **Galactic Coordinates** | `l = 264.68°, b = −51.14°` | `l = 258.11°, b = −48.69°` |
| **Pre-Explosion Epoch (Euclid DR1)** | Jul 14–15, 2024 (Wide survey) | Aug 14, 2024 – Jan 22, 2025 (Deep survey) |
| **Pre-Explosion State** | Quiet resolved host galaxy (`VIS = 25.80`, `0.35"` ap) | **Empty sky** (`VIS > 28.15`, `Y > 27.50`, `J > 27.54`, `H > 27.39`, `5σ`) |
| **Post-Explosion Epoch (Roman)** | Oct 26 21:01 – Oct 27 03:50 UTC, 2026 (6h 49m) | Oct 11 17:12 – 23:11 UTC, 2026 (6h 00m) |
| **Optical Brightening** | **`17.1×` (`+3.08 mag`)** in `F062` (clean 4-det L2) | **`> 75×` (`> 4.69 mag`)** over Euclid Deep `VIS` `5σ` floor |
| **Host Association** | `0.185"` (`1.15 kpc`) off-nuclear from `EUCLID_DR1_-525373119525218207` (`z_phot = 0.490`) | Hostless to `VIS > 28.15` (`M_V > −14.5`); `4.97"` (`34 kpc`) N of `z_phot = 0.590` galaxy |
| **Redshift & Lookback Time** | `z = 0.490` (~5.1 Gyr, Planck18) | `z = 0.575` (`SALT3-NIR` blind fit; ~5.7 Gyr) |
| **Best Model (`SALT3-NIR`, official WFI curves)** | Peak Type Ia (`phase = 0d`, `M_B = −19.13`), favored over `SN II` (`χ² = 79`) and `SN Ibc` (`χ² = 200`) | **Peak Type Ia (`phase = 0d`, `M_B = −18.93`, `χ² = 1.25` / 6 bands, all residuals `≤ 0.03 mag`)** |
| **Raw Level-2 Verification (`romancal 1.2.0`)** | 20/20 clean exposures (`DQ = 0x0`) across **4 independent detectors** (`WFI11, WFI02, WFI12, WFI03`) | 18/18 clean exposures (`DQ = 0x0`) shifted **764 px** on `WFI02` across all 6 filters |
| **Flux & Astrometric Stability (6h)** | `1.0%` (`0.011 mag`) in `F062`; `< 6 mas` motion | `0.7%–3.8%` across 4 bands; `< 14 mas` motion |
| **Euclid–Roman WCS Tie** | `22 mas` on surrounding field galaxies | `14.7 mas` (`r_corr = 0.955`) on surrounding galaxies |
| **External Catalogs (NED / Gaia / SkyBoT)** | 0 hits (TNS: [`AT 2026amtf`](https://www.wis-tns.org/object/2026amtf)) | 0 hits (TNS: [`AT 2026amqv`](https://www.wis-tns.org/object/2026amqv), RAPID) |

---

## 2. Methodology & Why Commissioning Roman Data Requires Raw Level-2 Audits

### 2.1 Multi-Survey Cross-Match
We cross-matched untruncated ESA Euclid DR1 TAP catalogs (`dr1.mer_catalogue_wide_survey` and `dr1.mer_catalogue_deep_survey`, automatically subdividing RA/Dec strips whenever ESA's 50,000-row TAP cap was approached) against NASA Roman First-Light Level-3 catalogs across three overlapping footprints:
- **Abell 3128 (`PID 1061`):** 236,223 Euclid DR1 Wide sources vs. 5-band Roman (`F062, F106, F146, F158, F213`)
- **Fornax A (`PID 1060`):** ~600,000 Euclid DR1 Wide sources vs. Roman catalogs
- **Euclid Deep Field South (`PID 1062`):** 1,027,335 Euclid DR1 Deep sources (`VIS ~ 27.5–28.1`) vs. 6-band Roman (`F062, F087, F106, F129, F158, F184`)

### 2.2 Two Major Commissioning False-Positive Traps We Caught
1. **`romancal` Level-3 Commissioning Hot-Pixel Leaks:** In shallow 2-visit or multi-filter observations where multiple filters share identical dither pointings, single flagged bad pixels (`DQ = 0x800`, `0x40000801`, `0x40180805`) can leak into the Level-3 drizzle stack and resample into smooth `~2.2 px` multi-band point sources. We rejected dozens of convincing catalog candidates (including two separate `PID 1062` candidates that landed on the exact same `DQ = 0x800` hot pixel at `WFI09 (3029.0, 4059.8)`) by requiring every candidate to appear with `DQ_pk = 0x0` across large detector-pixel dither shifts in raw Level-2 `_cal.asdf` frames.
2. **Euclid Catalog Deblending Misses:** A third raw-L2-verified candidate (`A3128_OFF1` at `52.583079°, −52.286176°`) had no Euclid DR1 catalog entry, but pulling direct ESA Euclid `VIS/Y/J/H` mosaic cutouts via `astroquery.esa.euclid.Euclid.get_cutout()` revealed it was already present in July 2024 at `VIS = 24.43` (`55σ`), simply blended into a bright spiral galaxy `2.13"` north. We therefore required direct ESA Euclid `VIS/Y/J/H` pixel cutout verification for every candidate.

### 2.3 Catching and Fixing a `romancal 1.0.2` Level-3 Coadd Bias on `SN-1` Itself
During our adversarial audit of `SN-1`, we compared raw `romancal 1.2.0` Level-2 exposures (reprocessed `2026-12-04`) against the `romancal 1.0.2` Level-3 coadds (processed `2026-10-27`) across **191 bright sources** in skycell `054m53x62y38`:
- **190/191 sources** agreed cleanly (median `L3 − L2 = −0.134 mag`, matching the `−0.11 mag` `conversion_megajanskys` update between `1.0.2` and `1.2.0`).
- **Only `SN-1`** was a `15σ` outlier (`L3 − L2 = −1.018 mag` in `F106` and `−0.728 mag` in `F062`), even though all **17/17 contributing `F106` Level-2 exposures** across four detectors measured `AB(0.60") = 23.02 ± 0.04` (`pk = 1.35–2.27 MJy/sr`) while the Oct 27 `L3` coadd had a `2×2`-pixel (`0.11"×0.11"`, one native detector pixel) plateau of `11.13 MJy/sr` (`AB = 22.08`).
- Inspecting all dither positions traced the spike to a single bad pixel at **`WFI02 (3103, 933)` (`DQ = 0x800`)**, which fell on `SN-1` during exposures `0013–0014` (`F062`) and `0007–0008` (`F106`) and leaked into the `romancal 1.0.2` `F062`/`F106` coadds (whereas `F146` and `F158` excluded it).
- Re-measuring `SN-1` exclusively from **20 clean `DQ = 0x0` `romancal 1.2.0` Level-2 exposures across four separate physical detectors (`WFI11, WFI02, WFI12, WFI03`)** removed the `0.7–1.0 mag` bias, eliminated an apparent `F146` anomaly, and brought `SN-1`'s luminosity straight onto the normal Type Ia standard candle (`M_B = −19.13` at `z = 0.490`).
- Performing the identical `L2 vs. L3` audit on **`SN-2`** confirmed zero discrepancy across all six bands (`L3 − L2 = +0.029 mag` in `F062`, `−0.023 mag` in `F087`, `−0.084 mag` in `F106`).

---

## 3. Detailed Photometry, SED Fits & Contaminant Rejection

![SALT3-NIR SED Fits and Verification](figures/fig2_salt3_sed_and_l2_proof.png)

### 3.1 `SN-1` (`52.537442°, −52.521847°`, Abell 3128 `PID 1061`)

#### Matched-Aperture Space-to-Space Brightening (`0.35"` aperture) & Host-Subtracted Total SN Photometry
Roman fluxes are means across 4 independent clean (`DQ = 0x0`) detectors (`WFI11, WFI02, WFI12, WFI03`) from `romancal 1.2.0` Level-2 exposures; Euclid fluxes are measured directly on ESA Euclid DR1 MER mosaics (`2024-07-14..15`). Empirical PSF encircled energy corrections (`EE(0.35")`) are measured from isolated `SN-2`.

| Roman Band (`λ_eff`) | Euclid Pre-Explosion (`0.35"`) | Roman Clean 4-Det L2 (`0.35"`) | Brightening Factor (`Δm`) | Host-Subtracted Total SN (AB) |
|---|---|---|---|---|
| `F062` (`0.634 µm`) | `VIS = 25.80 ± 0.06` (`0.174 µJy`) | `22.716 ± 0.017` (`2.976 µJy`) | **`17.1×` (`−3.08 mag`)** | **`22.69 ± 0.05`** |
| `F106` (`1.060 µm`) | `Y = 25.89 ± 0.10` (`0.159 µJy`) | `23.203 ± 0.037` (`1.900 µJy`) | **`11.9×` (`−2.69 mag`)** | **`23.16 ± 0.05`** |
| `F146` (`1.472 µm`) | `J = 25.55 ± 0.07` (`0.218 µJy`) | `23.448 ± 0.035` (`1.517 µJy`) | **`7.0×` (`−2.11 mag`)** | **`23.50 ± 0.05`** |
| `F158` (`1.579 µm`) | `H = 25.62 ± 0.07` (`0.206 µJy`) | `23.635 ± 0.034` (`1.277 µJy`) | **`6.2×` (`−1.98 mag`)** | **`23.73 ± 0.07`** |
| `F213` (`2.126 µm`) | `H_est = 25.62` (`0.206 µJy`) | `23.953 ± 0.152` (`0.952 µJy`) | **`4.6×` (`−1.66 mag`)** | **`23.84 ± 0.15`** |

- **4-Detector Clean L2 Consistency (`F062`, `0.60"` ap):** `WFI11 = 22.608`, `WFI02 = 22.629`, `WFI12 = 22.624`, `WFI03 = 22.606` (`σ = 0.010 mag`, `1%` over 2.4 hours).
- **Relative Astrometry over 6.0 hours (`21:20` – `03:17 UTC`):** `< 6 mas` (`< 1 mas/hr`) relative to on-chip reference stars.
- **Host Offset:** `0.185"` (`1.15 kpc` at `z = 0.490`) WCS-corrected off-nuclear offset (Euclid–Roman WCS tie `22 mas` on surrounding galaxies), ruling out a central AGN.
- **Model Comparison (`z = 0.490`, official built-in `sncosmo` Roman WFI curves):**
  - `SALT3-NIR` Type Ia (`phase = 0d`, `x1 = +1.5`, `c = +0.10`, `M_B = −19.13`): **`χ² = 41.2`** (primarily from `F213`; `F062–F158` match within `0.08–0.15 mag`).
  - `nugent-sn2p` (Type II): `χ² = 79.0`.
  - `nugent-sn1bc` (Type Ib/c): `χ² = 199.9`.

---

### 3.2 `SN-2` (`58.505440°, −49.397472°`, Euclid Deep Field South `PID 1062`)

#### Pre-Explosion ESA Euclid Deep Limits vs. 6-Band NASA Roman Photometry
Euclid Deep Field South (`2024-08-14 .. 2025-01-22`) shows zero detection across all four bands (`VIS +1.2σ`, `Y +1.7σ`, `J +0.3σ`, `H +0.2σ`). Roman photometry is consistent between Level-2 (`romancal 1.2.0`) and Level-3 coadds.

| Roman Band (`λ_eff`) | Euclid Deep `5σ` Upper Limit | Roman Total AB (`0.8"`) | Raw L2 Check (`0.6"`) | Peak S/N (L3) | Brightening Factor |
|---|---|---|---|---|---|
| `F062` (`0.634 µm`) | `VIS > 28.15` | **`23.46 ± 0.05`** | `23.43` | `272σ` | **`> 75×` (`> 4.69 mag`)** |
| `F087` (`0.872 µm`) | — | **`23.22 ± 0.05`** | `23.24` | `218σ` | — |
| `F106` (`1.060 µm`) | `Y > 27.50` | **`23.43 ± 0.05`** | `23.52` | `178σ` | **`> 42×` (`> 4.07 mag`)** |
| `F129` (`1.294 µm`) | `J > 27.54` | **`23.70 ± 0.05`** | `23.88` | `102σ` | **`> 34×` (`> 3.84 mag`)** |
| `F158` (`1.579 µm`) | `H > 27.39` | **`24.19 ± 0.06`** | `24.34` | `60σ` | **`> 19×` (`> 3.20 mag`)** |
| `F184` (`1.842 µm`) | — | **`24.45 ± 0.07`** | `24.25` | `35σ` | — |

#### 6-Band Model & Contaminant Rejection (`SN-2`)
| Model | Best-Fit Parameters | `χ²` (6 bands) | Verdict |
|---|---|---|---|
| **`SALT3-NIR` Type Ia (standard candle prior)** | **`z = 0.575`, `phase = 0d`, `x1 = −1.5`, `c = +0.10`, `M_B = −18.93`** | **`1.25`** | **Exact match (`≤ 0.03 mag` all 6 bands)** |
| `SALT3-NIR` Type Ia (unconstrained) | `z = 0.475`, `phase = −2d`, `M_B = −18.45` | `0.54` | Exact match |
| Arbitrary Reddened Blackbody (`A_V ≤ 3.0`) | `T = 30,000 K`, `A_V = 1.75` | `41.78` | Ruled out (`> 6.3σ`) |
| Unreddened Blackbody (M-dwarf flare / TDE) | `T = 7,750 K` | `43.85` | Ruled out (`> 6.5σ`) |
| Core-Collapse `SN II` (`nugent-sn2p`) | `z = 0.425`, `phase = +5d` | `46.94` | Ruled out (`> 6.5σ`) |
| Synchrotron / Blazar / AGN Power-Law | `F_ν ∝ ν^{+0.86}` | `107.96` | Ruled out (`> 10σ`) |
| Galactic Cataclysmic Variable Outburst Disk | `F_ν ∝ ν^{+1/3}` | `187.51` | Ruled out (`> 13σ`) |

- **6.0-Hour Stability & Astrometry (`17:12` – `23:11 UTC`, 18/18 raw L2 exposures `DQ = 0x0`, shifted `764 px` on `WFI02`):**
  - Relative flux `SN/ref0` Visit 1 vs. Visit 2 (3.4 hours apart): `F062: 0.0992 → 0.0999` (`0.7%`), `F106: 0.0292 → 0.0297` (`1.7%`), `F158: 0.0135 → 0.0131` (`3.0%`), `F087: 0.0503 → 0.0484` (`3.8%`).
  - Relative sky drift over 6.0 hours: `< 14 mas` (`< 2.3 mas/hr`).
- **Host Environment:** Completely hostless down to `VIS > 28.15` (`M_V > −14.5` at `z = 0.58`), located `4.97"` (`34 kpc` projected) north of a massive galaxy (`EUCLID_DR1_-585046869493987622`, `VIS = 21.0`, `H = 19.2`) with official Euclid DR1 photometric redshift `z = 0.590` (`70% CI: [0.580, 0.590]`) — closely matching `SN-2`'s blind `SALT3-NIR` redshift `z = 0.575`.

---

## 4. Caveats
- Both Type Ia classifications are **photometric** from single-epoch multi-band SEDs; spectroscopic follow-up is required for definitive classification.
- `SN-1`'s Euclid DR1 host photo-z (`z_median = 0.490`) has a secondary mode (`z_mode2 = 0.289`) in Euclid's wide-survey posterior, though `z = 0.49` naturally places `SN-1` at `M_B = −19.13`.

---

## 5. Repository Layout & Reproduction

```text
roman-euclid-supernovae/
├── pyproject.toml                       # uv-managed Python dependencies
├── paper/
│   └── manuscript.md                    # Full technical astrophysics paper
├── data/
│   ├── final_sncosmo_results.json       # Final photometry, astrometry & SALT3-NIR spectra
│   └── sn2_edfs_phot.json               # 6-band aperture photometry for SN-2
├── figures/
│   ├── fig1_roman_euclid_supernovae_hero.png
│   ├── fig2_salt3_sed_and_l2_proof.png
│   └── fig3_blink_euclid_to_roman_SN1_SN2.gif
├── tns_submission/
│   ├── tns_at_report_payload.json       # Official TNS JSON API payload (live IDs)
│   ├── tns_bulk_AT_report.tsv           # Official TNS Bulk TSV
│   └── TNS_SUBMISSION_GUIDE.md          # Step-by-step web-form & API guide
└── scripts/
    ├── 01_crossmatch_abell3128_fornaxa.py
    ├── 02_crossmatch_edfs_pid1062.py
    ├── 03_audit_sn1_l2_lightcurve.py
    ├── 04_audit_sn2_l2_and_contaminants.py
    ├── 05_stack_sn1_4det_and_salt3.py
    ├── 06_salt3_calibration_both.py
    └── 07_generate_figures_and_tns.py
```

### Quickstart (with [`uv`](https://docs.astral.sh/uv/))
```bash
uv sync
# Example: inspect the verified photometry and SALT3-NIR results
uv run python -c "import json; d=json.load(open('data/final_sncosmo_results.json')); print(d['EXP1']['ab_tot'], d['1062_OFF11']['ab_tot'])"
```

---

## 6. Acknowledgments & Data Credits
- **NASA Nancy Grace Roman Space Telescope:** Public first-light commissioning data retrieved via MAST (`PID 1061`, PI: J. Schlieder; `PID 1062`, PI: R. Hounsell).
- **ESA Euclid Mission:** Public Data Release 1 catalogs and MER mosaics retrieved via the ESA Euclid Science Archive TAP & cutout services.
- **Supernova Modeling:** `sncosmo` with `SALT3-NIR` (Pierel et al. 2022) and official Roman WFI filter transmission curves.
- **Prior Discovery Credit (`AT 2026amqv`):** Caltech/IPAC **RAPID** PIT team (Kasliwal et al. 2026, [TNS AstroNote 2026-359](https://www.wis-tns.org/astronotes/astronote/2026-359), `2026TNSAN.359....1K`), who reported `AT 2026amqv` (`SN-2`) in EDF-S (`PID 1062`) on December 8, 2026 via Roman-to-Roman difference imaging.
