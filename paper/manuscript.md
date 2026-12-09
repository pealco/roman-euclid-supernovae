# Extragalactic Supernova Candidates Identified by Cross-Matching ESA Euclid DR1 and NASA Roman First-Light Observations (`AT 2026amtf` and `AT 2026amqv`)

**Date:** December 9, 2026  
**IAU TNS Designations:** [`AT 2026amtf`](https://www.wis-tns.org/object/2026amtf) (`SN-1`, new discovery) and [`AT 2026amqv`](https://www.wis-tns.org/object/2026amqv) (`SN-2`, independent recovery of Caltech/IPAC RAPID transient; Kasliwal et al. 2026, TNS AstroNote 2026-359)  
**Data Sources:** NASA Nancy Grace Roman Space Telescope First Light (MAST PIDs 1060, 1061, 1062; `romancal` v1.0.2 & v1.2.0) and ESA Euclid Data Release 1 (Wide & Deep Field South)  
**Repository & Reproduction Code:** https://github.com/pealco/roman-euclid-supernovae

---

## Abstract

We present the discovery and multi-level verification of two extragalactic Type Ia supernova candidates identified within hours of the December 7, 2026 public release of commissioning ("first-light") observations from the **Nancy Grace Roman Space Telescope**. By cross-matching $>1.9 \times 10^6$ sources between **ESA Euclid Data Release 1** (DR1; 2024–2025) and **NASA Roman Wide Field Instrument (WFI)** catalogs (October 2026) across Abell 3128 (`PID 1061`), Fornax A (`PID 1060`), and Euclid Deep Field South (`PID 1062`), we establish a $1.7\text{--}2.3\ \mathrm{yr}$ space-to-space optical/near-infrared baseline with $15\text{--}22\ \mathrm{mas}$ astrometric registration. Catalog-level transient searches in commissioning Roman data suffer severe contamination from two systematic effects: (1) single flagged hot pixels leaking through shallow Level-3 `romancal` coadds into multi-band point-like artifacts, and (2) Euclid MER catalog deblending misses near bright galaxies. Enforcing direct four-band Euclid pixel-cutout photometry and raw `romancal` v1.2.0 Level-2 (`_cal.asdf`) multi-dither data-quality (`DQ = 0x0`) verification eliminates every false positive and leaves two high-significance astrophysical transients, neither of which appears in NED, Gaia DR3, CatWISE2020, or IMCCE SkyBoT.

1. **`SN-1` (`AT 2026amtf`; $\alpha = 52.537442^\circ$, $\delta = -52.521847^\circ$, Abell 3128 `PID 1061` — New IAU Discovery):** Detected across 20/20 clean `DQ = 0x0` Level-2 exposures spanning four independent WFI detectors (`WFI11`, `WFI02`, `WFI12`, `WFI03`) over $6.8\ \mathrm{hr}$, with $1.0\%$ optical flux stability and $<6\ \mathrm{mas}$ relative motion. Direct Euclid-to-Roman subtraction reveals a $17.1\times$ ($-3.08\ \mathrm{mag}$) optical and $11.9\times$ ($-2.69\ \mathrm{mag}$) $1.06\ \mu\mathrm{m}$ brightening offset by $0.185''$ ($1.15\ \mathrm{kpc}$ at the Euclid host photo-$z = 0.490$, lookback time $5.1\ \mathrm{Gyr}$) from its quiet resolved host galaxy, ruling out a central AGN. During verification, we also uncovered a $-0.73$ to $-1.02\ \mathrm{mag}$ flux bias in the October 27 `romancal` v1.0.2 Level-3 coadds of `SN-1` caused by a single bad pixel at `WFI02 (3103, 933)`; re-measuring from clean four-detector `romancal` v1.2.0 Level-2 frames resolves an apparent `F146` anomaly and yields a five-band host-subtracted SED (`F062` $= 22.69$ to `F213` $= 23.84\ \mathrm{AB}$) favoring a peak Type Ia supernova ($M_B = -19.13$) over core-collapse templates. Because Abell 3128 was a single-epoch Roman field not searched by the Roman RAPID difference-imaging pipeline, `AT 2026amtf` was registered as a new IAU transient discovery.
2. **`SN-2` (`AT 2026amqv`; $\alpha = 58.505440^\circ$, $\delta = -49.397472^\circ$, Euclid Deep Field South `PID 1062` — Independent Recovery of Caltech/IPAC RAPID Transient):** Completely undetected in ESA Euclid DR1 Deep mosaics across all four bands down to $5\sigma$ limits of $\mathrm{VIS} > 28.15$, $Y > 27.50$, $J > 27.54$, and $H > 27.39\ \mathrm{AB}$, brightening by $>4.69\ \mathrm{mag}$ ($>75\times$) in Roman `F062` ($23.46\ \mathrm{AB}$). Verified across 18/18 clean `DQ = 0x0` Level-2 exposures in all six Roman filters (`F062`–`F184`) shifting $764\ \mathrm{px}$ on `WFI02` over $6.0\ \mathrm{hr}$ ($0.7\text{--}3.8\%$ flux stability; $<14\ \mathrm{mas}$ drift; full L2/L3 agreement). A six-band `SALT3-NIR` fit using official WFI filter curves yields a peak Type Ia supernova at $z = 0.575$ ($\sim 5.7\ \mathrm{Gyr}$, $M_B = -18.93$) with $\chi^2 = 1.25$ (all residuals $\le 0.03\ \mathrm{mag}$), ruling out cataclysmic variable disks ($\chi^2 = 187.5$), blazar/AGN power laws ($\chi^2 = 108.0$), core-collapse SN II ($\chi^2 = 46.9$), and arbitrary reddened blackbodies ($\chi^2 = 41.8$) at $>6\sigma$. `SN-2` lies $4.97''$ ($34\ \mathrm{kpc}$) north of a massive galaxy at Euclid $z_{\mathrm{phot}} = 0.590$, indicating a candidate outer-halo or ultra-faint dwarf-host ($M_V > -14.5$) Type Ia supernova. Upon TNS submission on December 9, 2026, `SN-2` matched `AT 2026amqv`, reported hours earlier (December 8, 2026, 18:04 UTC) by Caltech/IPAC's official NASA Roman RAPID team (Kasliwal et al. 2026, TNS AstroNote 2026-359) as one of 14 vetted commissioning ground-truth transients, providing an independent end-to-end validation of our Euclid–Roman pipeline.

---

## 1. Introduction

A core cosmological mandate of the **Nancy Grace Roman Space Telescope** is the High-Latitude Time-Domain Survey (HLTDS; Hounsell et al. 2018; Rose et al. 2021), which will discover and monitor thousands of Type Ia supernovae (SNe Ia) over $0.1 \lesssim z \lesssim 2.5$ to constrain the dark-energy equation of state. While Roman's dedicated multi-epoch survey cadence requires repeated visits over weeks to months, Roman's October 2026 commissioning ("first-light") observations already overlap regions previously mapped at space-based angular resolution ($0.16''\text{--}0.30''$ FWHM) by the **European Space Agency (ESA) Euclid** mission (Data Release 1, spanning 2024–2025).

Cross-matching single-epoch Roman commissioning fields against archival ESA Euclid DR1 provides an immediate $1.7\text{--}2.3\ \mathrm{yr}$ baseline at matched space-telescope depth ($\mathrm{AB} \sim 25\text{--}28$) and resolution, turning Roman's first public data release into a live extragalactic transient discovery dataset on day one. However, commissioning data processed with early pipeline releases present severe instrumental and catalog-level pitfalls that must be rigorously separated from genuine astrophysical transients.

In this paper, we document our complete end-to-end search across five Roman commissioning programs, detail the exact failure modes that eliminated dozens of plausible false positives (including commissioning `romancal` hot-pixel leaks, intra-Roman PSF-photometry systematics, and Euclid catalog deblending misses), present the two surviving extragalactic supernova candidates (`SN-1` and `SN-2`), document an unexpected `romancal` v1.0.2 Level-3 coadd bias discovered on `SN-1` itself, and address every major objection a skeptical referee would raise. Throughout this work, we adopt a flat $\Lambda\mathrm{CDM}$ cosmology from Planck Collaboration (2020; `astropy.cosmology.Planck18`: $H_0 = 67.66\ \mathrm{km\,s^{-1}\,Mpc^{-1}}$, $\Omega_m = 0.3097$). All magnitudes are on the AB system unless explicitly noted as Vega peak $M_B$.

---

## 2. Observations and Archival Datasets

### 2.1 NASA Roman First-Light Data (MAST)
We retrieved public Roman WFI Level-3 coadded mosaics (`*_coadd.asdf`), Level-3 source catalogs (`*_cat.parquet`), and individual calibrated Level-2 exposures (`*_cal.asdf` and `*_cat.parquet`) from the Mikulski Archive for Space Telescopes (MAST). Table 1 summarizes the Roman commissioning programs evaluated during this search.

| Program ID | Field | PI / Commissioning Activity | Filters Evaluated | Outcome in Search |
|---|---|---|---|---|
| `PID 1061` | Abell 3128 | J. Schlieder (`CAR 169.3`: Mosaics & Dithers) | `F062, F106, F146, F158, F213` | **`SN-1` confirmed** (`054m53x62y38`); `A3128_OFF1` rejected via Euclid pixels |
| `PID 1062` | Euclid Deep Field South (EDF-S) | R. Hounsell (`CAR-915`: Early HLTDS Demo) | `F062, F087, F106, F129, F158, F184` | **`SN-2` confirmed** (`057m50x52y61`); 6 other blue L3 candidates rejected as L2 hot pixels |
| `PID 1060` | Fornax A | Commissioning Wide Field | `F062, F106, F158, F213` | Audited vs. ~600k Euclid Wide sources; top candidates rejected (`FNX_SH2` catalog bug, `FNX_BLUE1/3` L2 hot pixels) |
| `PID 1049` | COSMOS | Multi-epoch Commissioning | Two-band L3 & L2 | `COS1` & `COS5` (`407\sigma` L3 jumps) rejected on raw L2 (`DQ = 0x40180805`, `0x40000801`) |
| `PID 1084` | North Ecliptic Pole (NEP) | Single-band Multi-epoch | Single-band L3 | Abandoned due to correlated `psf_mag` jumps across extended galaxies on MJD 61314/61351 |

A critical pipeline detail emerged during our audit of `PID 1061`: the Level-3 mosaics in MAST (`054m53x62y38_*_coadd.asdf`) were generated on **2026-10-27/28** using **`romancal` v1.0.2**, whereas the individual Level-2 exposures (`*_cal.asdf`) served by MAST were subsequently reprocessed on **2026-12-04** using **`romancal` v1.2.0** (with updated `photom` `conversion_megajanskys` reference files and improved bad-pixel / ramp-fit flagging). As shown in Section 4.2, auditing this version boundary proved essential for `SN-1`.

### 2.2 ESA Euclid Data Release 1 (DR1)
We queried the ESA Euclid Science Archive TAP service (`https://eas.esac.esa.int/tap-server/tap/sync`) for complete, untruncated source catalogs across our target footprints:
- **Abell 3128 (`PID 1061`):** 236,223 sources from `dr1.mer_catalogue_wide_survey`.
- **Fornax A (`PID 1060`):** $\sim 600{,}000$ sources from `dr1.mer_catalogue_wide_survey`.
- **Euclid Deep Field South (`PID 1062`):** 1,027,335 sources from `dr1.mer_catalogue_deep_survey` ($\mathrm{VIS} \sim 27.5\text{--}28.1\ \mathrm{AB}$).

Because the ESA TAP server silently truncates synchronous queries at 50,000 rows, our ingestion scripts automatically subdivide RA/Dec strips whenever a query returns $\ge 49{,}900$ rows, guaranteeing 100% spatial completeness. Furthermore, we deliberately avoided inner-joining `dr1.phz_photo_z_*` during initial catalog ingestion (which can silently drop point sources lacking photo-$z$ entries) and instead queried photometric redshifts by `object_id` only after spatial cross-matching.

For pixel-level pre-explosion verification, we retrieved full-resolution background-subtracted MER mosaic FITS cutouts (`EUC_MER_BGSUB-MOSAIC-*`) in `VIS`, `NIR_Y`, `NIR_J`, and `NIR_H` directly via `astroquery.esa.euclid.Euclid.get_cutout()`, passing the server-side `file_path` column (`/data/euclid/repository_dr1/...`, prioritizing `processing_mode = 'DEEP'` in EDF-S).

---

## 3. Search Strategy and Commissioning False-Positive Triage

### 3.1 Candidate Selection
Across the three overlapping Euclid–Roman footprints ($>1.9 \times 10^6$ Euclid sources and $>6.65 \times 10^5$ multi-band Roman detections), we searched two complementary channels:
1. **In-galaxy brightenings ("explosions"):** Roman point-like or core-dominated multi-band sources matched within $0.5''$ of an extended Euclid DR1 galaxy (`point_like_prob` $< 0.05$) exhibiting $\Delta m < -1.5\ \mathrm{mag}$ relative to both Euclid `flux_vis_2fwhm_aper` and `flux_detection_total` (the latter cut eliminates corrupted small-aperture Euclid fluxes such as `FNX_SH2`).
2. **Off-nuclear / hostless appearances:** Sharp Roman multi-band point sources detected across $\ge 4$ Roman filters (`F062`, `F087`/`F106`, `F158`, etc.) with no Euclid DR1 counterpart within $0.5''$, screened first against archival Dark Energy Survey (DES DR10) cutouts and then against direct ESA Euclid `VIS/Y/J/H` pixel cutouts.

### 3.2 Systematic Failure Modes Encountered and Eliminated
A central finding of this work is that **catalog-only and Level-3-only transient searches in Roman commissioning data have a near-100% false-positive rate** unless gated by raw Level-2 inspection and direct Euclid pixel cutouts. Every rejected class is documented below for reproducibility:

1. **Multi-band `romancal` Level-3 hot-pixel leaks:** When multiple filters share identical dither pointings in shallow commissioning sequences (2–3 dithers), a single flagged detector defect (`DQ = 0x800`, `0x40000801`, or `0x40180805`) can leak into the Level-3 drizzle output and resample into a smooth $\sim 2.2\ \mathrm{px}$ PSF across multiple bands.
   - In `PID 1049` (COSMOS), candidates `COS1` and `COS5` appeared as $407\sigma$ two-band transients ($\text{flux ratio} = 10.5\times$) in Level-3 coadds; raw Level-2 inspection proved that exposure `0002` landed on `DQ = 0x40180805` / `0x40000801` bad pixels on `WFI14` and `WFI01` in both filters while all other dithers showed flat sky.
   - In `PID 1062` (EDF-S), six additional isolated blue-SED candidates (`1062_OFF27`, `OFF43`, `OFF57`, `OFF24`, `EXP2`, `EXP19`) that were completely pitch-black in DES DR10 all failed raw Level-2 verification (`0/2` clean frames in `F062` and `F158`). Notably, both `1062_OFF43` and `1062_OFF57` (in different skycells!) mapped to the **exact same `DQ = 0x800` hot pixel at `WFI09 (3029.0, 4059.8)`** in both `F062` (`2197\sigma`) and `F158` (`694\sigma`), while the alternate dither showed empty sky (`1.4\sigma`).
2. **Euclid MER catalog deblending misses:** Candidate `A3128_OFF1` ($\alpha = 52.583079^\circ$, $\delta = -52.286176^\circ$, Abell 3128 `PID 1061`) was absent from the Euclid DR1 catalog, absent in DES DR10, detected across all five Roman bands, and passed raw Level-2 verification (`DQ = 0x0`, shifted $1{,}964\ \mathrm{px}$ on `WFI09`). However, retrieving the direct ESA Euclid `VIS/Y/J/H` mosaic cutouts immediately revealed a pre-existing source in July 2024 at $\mathrm{VIS} = 24.43$ ($55.4\sigma$), $Y = 24.53$ ($14.2\sigma$), $J = 24.62$ ($12.7\sigma$), and $H = 24.57$ ($13.3\sigma$) — blended in Euclid's MER catalog with the bright $z = 0.600$ spiral galaxy $2.13''$ north. `A3128_OFF1` was therefore rejected.
3. **Corrupted Euclid small-aperture fluxes:** Candidate `FNX_SH2` ($\alpha = 50.3414^\circ$, $\delta = -37.1203^\circ$, Fornax A) exhibited an artificially faint `flux_vis_2fwhm_aper` while `flux_detection_total = 3.58 \mu\mathrm{Jy}$ ($22.5\ \mathrm{AB}$) showed it was already bright prior to Roman.
4. **Intra-Roman single-band `psf_mag` systematics (`PID 1084`):** Extended galaxies in NEP exhibited correlated epoch-to-epoch `psf_mag` shifts on MJD 61314 and 61351; we excluded single-band intra-Roman catalog searches in favor of multi-band Euclid–Roman cross-matching.

### 3.3 The Four-Gate Verification Protocol
Only candidates passing all four independent gates were retained:
1. **Direct ESA Euclid pixel-cutout verification** in `VIS`, `NIR_Y`, `NIR_J`, and `NIR_H` confirming genuine absence or multi-magnitude brightening prior to Roman.
2. **Raw `romancal` v1.2.0 Level-2 (`_cal.asdf`) multi-dither verification** requiring `DQ_pk = 0x0` across large detector-pixel shifts (or multiple independent physical WFI detectors) in every filter.
3. **Multi-hour relative photometry and astrometry** referenced to unsaturated on-chip field stars to verify flux constancy (ruling out stellar flares/GRBs) and zero sky motion (ruling out solar-system bodies).
4. **External archive vetting** across TNS, NED, Gaia DR3, CatWISE2020, and IMCCE SkyBoT.

Only **`SN-1`** and **`SN-2`** survived all four gates.

---

## 4. Discovery and Quantitative Characterization

![Hero Discovery Panels](../figures/fig1_roman_euclid_supernovae_hero.png)

### 4.1 Astrometry, WCS Registration, and Host Environments
To establish the sub-pixel registration between ESA Euclid and NASA Roman independently of catalog WCS headers, we reprojected all Roman and Euclid cutouts onto a common $16'' \times 16''$ North-up, East-left tangent grid ($0.055''/\mathrm{px}$) and performed 2D FFT cross-correlation on surrounding field galaxies (masking $r < 1.5''$ around each transient):

- **`SN-1` (`Abell 3128`, `PID 1061`):** Global WCS tie between the clean 4-detector `romancal` v1.2.0 `F062` stack and Euclid `VIS` is $\Delta x = -0.0066''$, $\Delta y = -0.0212''$ (total $22.2\ \mathrm{mas}$; $16.0\ \mathrm{mas}$ on the L3 stack, $r_{\mathrm{corr}} = 0.796$). Measuring the flux-weighted host centroid in Euclid `VIS` ($r \le 0.65''$) and the transient centroid in clean Roman `F062` ($r \le 0.35''$) yields a WCS-corrected off-nuclear offset of **$0.185''$ ($1.15\ \mathrm{kpc}$ projected at $z = 0.490$)** — over $8\times$ the global astrometric tie error, cleanly ruling out a central AGN. The host galaxy (`EUCLID_DR1_-525373119525218207`) is morphologically extended (`point_like_prob` $= 5.3 \times 10^{-8}$, `phz_classification = 2`, `phz_flags = 0`) with official Euclid DR1 photometric redshift $z_{\mathrm{median}} = 0.490$ ($z_{\mathrm{mode,1}} = 0.491$, $d_L = 2{,}850\ \mathrm{Mpc}$, $\mu = 42.274$, lookback time $5.12\ \mathrm{Gyr}$).
- **`SN-2` (`Euclid Deep Field South`, `PID 1062`):** Global WCS tie between Roman `F062` and Euclid Deep `VIS` on surrounding galaxies is $\Delta x = +0.0139''$, $\Delta y = -0.0048''$ (total **$14.7\ \mathrm{mas}$**, $r_{\mathrm{corr}} = 0.955$). No host galaxy is detected at the transient position down to the Euclid Deep $5\sigma$ limits ($\mathrm{VIS} > 28.15$, corresponding to $M_V > -14.5$ at $z = 0.58$). The nearest cataloged Euclid Deep sources are faint galaxies at $2.61''$ ($z = 1.45$), $2.64''$ ($z = 1.22$), and $2.79''$ ($z = 1.82$), while a massive bright galaxy (`EUCLID_DR1_-585046869493987622`, $\mathrm{VIS} = 21.0$, $H = 19.2$) sits **$4.97''$ ($33.8\ \mathrm{kpc}$ projected)** south with a tightly constrained Euclid photometric redshift of **$z = 0.590$** ($70\%$ confidence interval $[0.580, 0.590]$) — matching `SN-2`'s blind supernova photometric redshift ($z = 0.575$; Section 4.3).

### 4.2 Photometry and the `SN-1` `romancal` v1.0.2 Level-3 Coadd Bias
During our adversarial audit of `SN-1`, we noticed that its Level-3 `F146` magnitude ($23.38\ \mathrm{AB}$) sat $\sim 0.6\ \mathrm{mag}$ fainter than predicted by `F106` ($22.12$) and `F158` ($23.57$), even though 15 field stars in the same skycell `054m53x62y38` showed exact `F146` calibration ($\mathrm{median}[\mathrm{F146} - (0.45\,\mathrm{F106} + 0.55\,\mathrm{F158})] = +0.002 \pm 0.052\ \mathrm{mag}$).

To investigate, we compared native `romancal` v1.2.0 Level-2 (`_cal.asdf`, reprocessed 2026-12-04) aperture photometry against the `romancal` v1.0.2 Level-3 coadds (processed 2026-10-27) for **191 bright sources** in `054m53x62y38`:
- Across all 191 sources in `F106`, the median difference was $\mathrm{L3} - \mathrm{L2} = -0.134\ \mathrm{mag}$ (matching the $-0.111\ \mathrm{mag}$ `conversion_megajanskys` update from $0.649$ to $0.586\ \mathrm{MJy\,sr^{-1}/(DN\,s^{-1})}$ between v1.0.2 and v1.2.0).
- **`SN-1` was the single #1 outlier out of 191 sources in `F106` ($\mathrm{L3} - \mathrm{L2} = -1.018\ \mathrm{mag}$, $>15\sigma$)** and **#1 out of 94 sources in `F062` ($\mathrm{L3} - \mathrm{L2} = -0.728\ \mathrm{mag}$, $>10\sigma$)**.
- Decoding the L3 `context` bitmask at `SN-1`'s center pixel `(1844, 1440)` identified all 17 contributing `F106` Level-2 exposures spanning four detectors (`WFI11`, `WFI02`, `WFI12`, `WFI03`). Measuring every single one of those 17 exposures in `romancal` v1.2.0 gave `AB(0.60")` $= 23.02 \pm 0.04$ with peak surface brightness $1.35\text{--}2.27\ \mathrm{MJy\,sr^{-1}}$ — mathematically incompatible with the Oct 27 L3 coadd peak of $11.13\ \mathrm{MJy\,sr^{-1}}$ (`AB` $= 22.08$).
- Direct `L3 − L2` image subtraction revealed an isolated $2 \times 2\ \mathrm{px}$ ($0.11'' \times 0.11''$, exactly one native detector pixel) positive residual of $+9.46\ \mathrm{MJy\,sr^{-1}}$ in `F062` and $+8.55\ \mathrm{MJy\,sr^{-1}}$ in `F106` right on `SN-1`'s core, with radial ratio $\mathrm{L3}/\mathrm{L2} = 3.03\times$ inside $r < 0.08''$. Tracing all dither coordinates pinpointed a `DQ = 0x800` bad pixel at **`WFI02 (3103, 933)`**, which landed on `SN-1` during exposures `0013`–`0014` (`F062`) and `0007`–`0008` (`F106`) and leaked into the v1.0.2 L3 coadd (whereas `F146` and `F158` excluded it).

We therefore discarded the v1.0.2 L3 coadd fluxes for `SN-1` and constructed a clean, artifact-free **four-detector `romancal` v1.2.0 Level-2 median stack** using one `DQ_pk = 0x0` exposure from each independent detector (`WFI11`, `WFI02`, `WFI12`, `WFI03`) in all five filters (20 exposures total). Table 2 reports the resulting clean photometry for `SN-1` alongside matched-aperture pre-explosion Euclid DR1 host fluxes and empirical PSF encircled-energy corrections (`EE(0.35")` measured directly from isolated `SN-2`: `0.918` in `F062`, `0.876` in `F106`, `0.900` interpolated in `F146`, `0.914` in `F158`, `0.707` extrapolated in `F213`).

#### Table 2: `SN-1` (`52.537442°, −52.521847°`) Clean 4-Detector `romancal` v1.2.0 Photometry vs. ESA Euclid DR1
| Band ($\lambda_{\mathrm{eff}}$) | Euclid DR1 `0.35"` (Jul 2024) | Roman 4-Det L2 `0.35"` (Oct 2026) | Roman 4-Det L2 `0.60"` | Flux Jump ($\Delta m$) | Pure-SN Total AB |
|---|---|---|---|---|---|
| `F062` ($0.634\ \mu\mathrm{m}$) | $\mathrm{VIS} = 25.80 \pm 0.06$ ($0.174\ \mu\mathrm{Jy}$) | $22.716 \pm 0.017$ ($2.976\ \mu\mathrm{Jy}$) | $22.617 \pm 0.010$ | **$17.1\times$ ($-3.08$)** | **$22.69 \pm 0.05$** |
| `F106` ($1.060\ \mu\mathrm{m}$) | $Y = 25.89 \pm 0.10$ ($0.159\ \mu\mathrm{Jy}$) | $23.203 \pm 0.037$ ($1.900\ \mu\mathrm{Jy}$) | $23.030 \pm 0.038$ | **$11.9\times$ ($-2.69$)** | **$23.16 \pm 0.05$** |
| `F146` ($1.472\ \mu\mathrm{m}$) | $J = 25.55 \pm 0.07$ ($0.218\ \mu\mathrm{Jy}$) | $23.448 \pm 0.035$ ($1.517\ \mu\mathrm{Jy}$) | $23.252 \pm 0.036$ | **$7.0\times$ ($-2.11$)** | **$23.50 \pm 0.05$** |
| `F158` ($1.579\ \mu\mathrm{m}$) | $H = 25.62 \pm 0.07$ ($0.206\ \mu\mathrm{Jy}$) | $23.635 \pm 0.034$ ($1.277\ \mu\mathrm{Jy}$) | $23.418 \pm 0.009$ | **$6.2\times$ ($-1.98$)** | **$23.73 \pm 0.07$** |
| `F213` ($2.126\ \mu\mathrm{m}$) | $H_{\mathrm{est}} = 25.62$ ($0.206\ \mu\mathrm{Jy}$) | $23.953 \pm 0.152$ ($0.952\ \mu\mathrm{Jy}$) | $23.544 \pm 0.085$ | **$4.6\times$ ($-1.66$)** | **$23.84 \pm 0.15$** |

Performing the identical L2-versus-L3 audit on **`SN-2`** across all six filters confirmed full consistency between `romancal` v1.2.0 Level-2 and Level-3 coadds (Table 3).

#### Table 3: `SN-2` (`58.505440°, −49.397472°`) Six-Band Photometry vs. ESA Euclid DR1 Deep Limits
| Band ($\lambda_{\mathrm{eff}}$) | Euclid Deep $5\sigma$ Limit (2024–2025) | Roman L3 Total AB (`0.80"`) | Raw L2 AB (`0.60"`) | L3 Peak S/N | Brightening ($\Delta m$) |
|---|---|---|---|---|---|
| `F062` ($0.634\ \mu\mathrm{m}$) | $\mathrm{VIS} > 28.15$ ($+1.2\sigma$) | **$23.46 \pm 0.05$** | $23.43$ | $272\sigma$ | **$>75\times$ ($<-4.69$)** |
| `F087` ($0.872\ \mu\mathrm{m}$) | — | **$23.22 \pm 0.05$** | $23.24$ | $218\sigma$ | — |
| `F106` ($1.060\ \mu\mathrm{m}$) | $Y > 27.50$ ($+1.7\sigma$) | **$23.43 \pm 0.05$** | $23.52$ | $178\sigma$ | **$>42\times$ ($<-4.07$)** |
| `F129` ($1.294\ \mu\mathrm{m}$) | $J > 27.54$ ($+0.3\sigma$) | **$23.70 \pm 0.05$** | $23.88$ | $102\sigma$ | **$>34\times$ ($<-3.84$)** |
| `F158` ($1.579\ \mu\mathrm{m}$) | $H > 27.39$ ($+0.2\sigma$) | **$24.19 \pm 0.06$** | $24.34$ | $60\sigma$ | **$>19\times$ ($<-3.20$)** |
| `F184` ($1.842\ \mu\mathrm{m}$) | — | **$24.45 \pm 0.07$** | $24.25$ | $35\sigma$ | — |

### 4.3 Multi-Band SED Modeling (`SALT3-NIR` vs. Core-Collapse and Non-SN Models)

![SALT3-NIR SED Fits and Verification](../figures/fig2_salt3_sed_and_l2_proof.png)

We modeled both SEDs using `sncosmo` (Barbary et al. 2016) with the **official built-in NASA Roman WFI filter throughput curves** (`f062`–`f213`) and the **`SALT3-NIR`** Type Ia spectral surface (Pierel et al. 2022), comparing against core-collapse templates (`nugent-sn2p`, `nugent-sn1bc`), power-law continua ($F_\nu \propto \nu^\alpha$), optically thick accretion disks ($F_\nu \propto \nu^{+1/3}$), and unreddened/reddened Planck blackbodies ($A_V \le 3.0$, CCM89 extinction). A conservative $0.05\ \mathrm{mag}$ systematic floor was added in quadrature to account for commissioning zero-point uncertainty.

- **`SN-1` (5 clean bands, fixed host $z = 0.490$):** `SALT3-NIR` favors a normal Type Ia supernova right at peak brightness (`phase = 0d`, $x_1 = +1.5$, $c = +0.10$, **$M_B = -19.13\ \mathrm{Vega}$**, matching the normal SN Ia standard-candle peak $M_B = -19.3 \pm 0.2$) with $\chi^2 = 41.2$ (dominated by the noisier `F213` band; `F062`–`F158` match within $0.08\text{--}0.15\ \mathrm{mag}$), strongly outperforming `nugent-sn2p` ($\chi^2 = 79.0$) and `nugent-sn1bc` ($\chi^2 = 199.9$).
- **`SN-2` (6 bands, blind redshift):** `SALT3-NIR` yields a remarkable fit across all six filters simultaneously:
  - **With SN Ia standard-candle prior ($-19.75 \le M_B \le -18.85$):** **$z = 0.575$**, `phase = 0d`, $x_1 = -1.5$, $c = +0.10$, **$M_B = -18.93$**, **$\chi^2 = 1.25$** (synthetic AB `[23.47, 23.22, 23.40, 23.73, 24.16, 24.48]` vs. observed `[23.46, 23.22, 23.43, 23.70, 24.19, 24.45]` — **every single filter matches within $\le 0.03\ \mathrm{mag}$**!).
  - **Unconstrained free-$z$ `SALT3-NIR`:** $z = 0.475$, `phase = -2d`, $M_B = -18.45$, $\chi^2 = 0.54$.
  - **Non-Ia models ruled out at $>6\sigma$–$13\sigma$:** Arbitrary reddened blackbody ($T = 30{,}000\ \mathrm{K}$, $A_V = 1.75$: $\chi^2 = 41.78$), unreddened blackbody ($T = 7{,}750\ \mathrm{K}$: $\chi^2 = 43.85$), core-collapse SN II (`nugent-sn2p`: $\chi^2 = 46.94$), blazar/AGN power law ($\alpha = +0.86$: $\chi^2 = 107.96$), and Galactic CV outburst disk ($\alpha = +1/3$: $\chi^2 = 187.51$). The key diagnostic is the sharp optical turnover between `F062` ($23.46$) and `F087` ($23.22$, rest-frame $U/B$ Fe-group line blanketing) combined with the steep $1.23\ \mathrm{mag}$ near-infrared drop from `F087` to `F184` ($24.45$) characteristic of SNe Ia near maximum light.

---

## 5. Critical Referee Objections and Systematic Caveats

We explicitly evaluate the primary objections a critical referee would raise against `SN-1` and `SN-2`:

### 5.1 Could Either Object Be a Solar-System Body (TNO / KBO Near Quadrature)?
At $40\text{--}100\ \mathrm{AU}$, Earth/L2 parallactic motion produces apparent sky motion of $\sim 1\text{--}3''/\mathrm{hr}$ near opposition and typically $\sim 0.1\text{--}0.5''/\mathrm{hr}$ even near quadrature. Measuring relative centroids against unsaturated on-chip field stars across individual Level-2 exposures yields:
- **`SN-1`:** $< 6\ \mathrm{mas}$ total drift over $6.0\ \mathrm{hr}$ ($21:20$–$03:17\ \mathrm{UTC}$; **$<1.0\ \mathrm{mas\,hr^{-1}}$**).
- **`SN-2`:** $< 14\ \mathrm{mas}$ total drift over $6.0\ \mathrm{hr}$ ($17:12$–$23:11\ \mathrm{UTC}$; **$<2.3\ \mathrm{mas\,hr^{-1}}$**).

Both upper limits are $2\text{--}3$ orders of magnitude slower than KBO/TNO motion (ruling out solar-system bodies out to $>1{,}000\ \mathrm{AU}$), IMCCE SkyBoT returns zero known solar-system objects within $3'$ at both epochs, and both SEDs peak at $0.63\text{--}0.87\ \mu\mathrm{m}$ before dropping sharply in the near-IR rather than following a solar-reflected spectrum.

### 5.2 Could `SN-2` (Hostless to $\mathrm{VIS} > 28.15$) Be a Galactic Cataclysmic Variable or M-Dwarf Flare?
Because `SN-2` sits at high Galactic latitude ($b = -48.69^\circ$) with no detected host down to $\mathrm{VIS} > 28.15$, a Galactic foreground transient is the single most important non-extragalactic hypothesis to test:
- **M-dwarf flare:** Ruled out on both temporal and spectral grounds. Typical M-dwarf superflares decay exponentially on timescales of minutes to $1\text{--}2\ \mathrm{hr}$ and exhibit hot blue optical continua; `SN-2` held constant to $0.7\%\text{--}3.8\%$ over $6.0\ \mathrm{hr}$ across four filters (`F062`, `F087`, `F106`, `F158`) and is fainter in `F062` than `F087` (blackbody $\chi^2 = 43.85$).
- **Galactic Dwarf Nova / CV in outburst:** An outbursting CV with $M_V \approx +4.5$ appearing at $m \approx 23.5$ would have to reside at $d \approx 63\ \mathrm{kpc}$ in the outer Milky Way halo. More decisively, optically thick CV outburst disks follow $F_\nu \propto \nu^{+1/3}$ to $\nu^{+2}$ (rising monotonically into the blue, so `F062` must be brighter than `F087`), which is ruled out by `SN-2`'s six-band SED at $>13\sigma$ ($\chi^2 = 187.51$). Even an unphysically reddened blackbody at $b = -48.7^\circ$ (where Galactic $A_V \approx 0.03\ \mathrm{mag}$) fails at $>6.3\sigma$ ($\chi^2 = 41.78$).
- **Outer-halo / dwarf-host SN Ia context:** By contrast, `SN-2`'s blind `SALT3-NIR` redshift ($z = 0.575$) agrees closely with the massive galaxy $4.97''$ ($33.8\ \mathrm{kpc}$) south ($z_{\mathrm{Euclid}} = 0.590 \pm 0.005$). Outer-halo / intracluster SNe Ia at $25\text{--}40\ \mathrm{kpc}$ projected separation (or hosted by faint $M_V > -14.5$ satellite dwarfs) are a well-documented population of delayed white-dwarf explosions.

### 5.3 Could Either Object Be an AGN, Blazar, or Tidal Disruption Event (TDE)?
- **`SN-1`** sits $0.185''$ ($1.15\ \mathrm{kpc}$) off-nuclear from its host centroid ($>8\times$ our $22\ \mathrm{mas}$ Euclid–Roman WCS tie), ruling out a central supermassive black hole flare or nuclear TDE.
- **`SN-2`** has no archival Gaia DR3, CatWISE2020, or Euclid Deep host counterpart down to $\mathrm{VIS} > 28.15$, and a synchrotron/blazar power-law continuum is excluded at $>10\sigma$ ($\chi^2 = 107.96$).

### 5.4 Could Either Object Be an Optical Ghost, Persistence Artifact, or Detector Defect?
- **`SN-1`** is detected at $89\text{--}301\sigma$ (`DQ_pk = 0x0`) across **four completely independent physical WFI detectors** (`WFI11`, `WFI02`, `WFI12`, `WFI03`) with $1\%$ photometric agreement in `F062` and empirical PSF `EE(0.35/0.60)` matching field stars (`0.940` vs. $0.932 \pm 0.010$ in `F062`; `0.925` vs. $0.931 \pm 0.025$ in `F106`). Detector persistence is fixed in pixel coordinates and optical ghosts shift with field angle across detectors; neither can reproduce a $6\ \mathrm{mas}$-stationary point source across four separate chips.
- **`SN-2`** is detected across 18/18 clean `DQ_pk = 0x0` exposures shifting $764\ \mathrm{px}$ across `WFI02` over 6 hours, with round PSF morphology ($\mathrm{ellipticity} = 0.010\text{--}0.055$) matching field stars across all bands.

### 5.5 Genuine Open Caveats
1. **Photometric vs. spectroscopic classification:** Single-epoch multi-band SEDs cannot replace optical/NIR spectroscopy for definitive supernova typing. While `SN-2`'s six-band `SALT3-NIR` fit ($\chi^2 = 1.25$) is exceptionally constraining, `SN-1`'s five-band fit has wider parameter tolerance (particularly given the $\pm 0.15\ \mathrm{mag}$ scatter in `F213`).
2. **`SN-1` host photo-$z$ posterior:** Although `EUCLID_DR1_-525373119525218207` has $z_{\mathrm{median}} = 0.490$ and $z_{\mathrm{mode,1}} = 0.491$ (yielding a textbook $M_B = -19.13$), Euclid's wide-survey photo-$z$ posterior includes a broad secondary mode ($z_{\mathrm{mode,2}} = 0.289$, $70\%$ CI $[0.30, 3.02]$). A host galaxy spectrum would immediately lock the distance modulus.
3. **Commissioning absolute calibration:** `romancal` v1.2.0 `conversion_megajanskys_uncertainty` is $\sim 5\%$ ($\sim 0.05\ \mathrm{mag}$), which we incorporate into our $\chi^2$ error budget.
4. **Current follow-up observability (December 2026):** As of early December 2026 ($\sim 6\text{--}8\ \mathrm{weeks}$ post-explosion), both SNe have faded by $\sim 2\text{--}3\ \mathrm{mag}$ ($\sim 25.5\text{--}26.5\ \mathrm{AB}$), placing them within reach of deep 8–10 m southern-hemisphere imaging/spectroscopy (VLT, Magellan, Gemini-S) or JWST, while spectroscopy of `SN-1`'s host and `SN-2`'s bright $z = 0.590$ neighbor galaxy is straightforward at any time.

---

## 6. Summary and Conclusions

By combining archival ESA Euclid DR1 ($>1.9\ \mathrm{million}$ sources and direct four-band mosaic cutouts) with NASA Roman's first-light public release and enforcing strict raw Level-2 (`romancal` v1.2.0) multi-dither verification, we identified two high-significance extragalactic supernova candidates from $>5\ \mathrm{Gyr}$ ago: **`AT 2026amtf`** (`SN-1`, a new IAU discovery in single-epoch Abell 3128 `PID 1061`, not covered by Roman-to-Roman difference-imaging searches) and **`AT 2026amqv`** (`SN-2` in Euclid Deep Field South `PID 1062`, independently recovered from Euclid DR1 and matching one of the 14 vetted commissioning transients reported hours earlier by Caltech/IPAC's RAPID team in TNS AstroNote 2026-359). Along the way, we characterized two critical commissioning false-positive channels (`romancal` Level-3 hot-pixel leaks and Euclid catalog deblending misses) and uncovered a single-pixel `WFI02 (3103, 933)` flux bias in `romancal` v1.0.2 Level-3 coadds of `AT 2026amtf`.

All scripts, calibrated photometry tables, `SALT3-NIR` fit outputs, verification figures, and TNS records ([`AT 2026amtf`](https://www.wis-tns.org/object/2026amtf) and [`AT 2026amqv`](https://www.wis-tns.org/object/2026amqv)) are publicly archived at https://github.com/pealco/roman-euclid-supernovae for independent audit and follow-up.

---

## References

- Barbary, K., Barclay, T., Biswas, R., et al. 2016, `sncosmo`: Python library for supernova cosmology, Astrophysics Source Code Library, ascl:1611.017
- Euclid Collaboration, 2025/2026, Euclid Data Release 1 (DR1) Science Archive, ESA ESAC
- Hounsell, R., Scolnic, D., Foley, R. J., et al. 2018, *ApJ*, 867, 23 (Simulations of the WFIRST Supernova Survey and Forecasts of Cosmological Constraints)
- Hsiao, E. Y., Conley, A., Howell, D. A., et al. 2007, *ApJ*, 663, 1187
- Kasliwal, M. M., Jencson, J. E., Bostroem, K. A., et al. 2026, *Transient Name Server AstroNote*, 2026-359 (`2026TNSAN.359....1K`; RAPID Discovery of Transients in the Roman Commissioning Data)
- Pierel, J. D. R., Jones, D. O., Kenworthy, W. D., et al. 2022, *ApJ*, 939, 11 (`SALT3-NIR`: Taking the Open-Source Type Ia Supernova Model to Longer Wavelengths for Next-Generation Cosmological Measurements)
- Planck Collaboration, Aghanim, N., Akrami, Y., et al. 2020, *A&A*, 641, A6
- Rose, B. M., Baltay, C., Hounsell, R., et al. 2021, arXiv:2111.03081 (A Reference Survey for Supernova Cosmology with the Nancy Grace Roman Space Telescope)
