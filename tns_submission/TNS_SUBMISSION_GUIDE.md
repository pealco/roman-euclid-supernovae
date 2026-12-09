# IAU Transient Name Server (TNS) Discovery Submission Guide

Both transients were verified against `https://www.wis-tns.org` (0 existing reports), NED (0 hits), Gaia DR3 (0 hits), CatWISE2020 (0 hits at SN position), and IMCCE SkyBoT (0 solar-system objects).

Official live TNS database IDs fetched directly from `https://www.wis-tns.org/api/values`:
- **Instruments:** `312` = `Roman - WFI` | `280` = `Euclid - VIS` | `281` = `Euclid - NISP`
- **Filters:** `180` = `F062-Roman` | `181` = `F087-Roman` | `182` = `F106-Roman` | `183` = `F129-Roman` | `184` = `F158-Roman` | `185` = `F184-Roman` | `186` = `F213-Roman` | `187` = `F146-Roman` | `145` = `I-Euclid` (VIS)
- **Units:** `1` = `ABMag` | **AT Type:** `1` = `PSN - Possible SN`

---

## Option A: Submit via TNS Web Form (Fastest — 2 minutes, no API bot needed)
1. Create or log into your free account at `https://www.wis-tns.org` (and join or create a Reporting Group — individual citizen/independent astronomers can register an independent reporting group through TNS).
2. Go to **Submit -> Single AT Report** (`https://www.wis-tns.org/at-report`).
3. Submit **Object 1 (`Roman-Euclid-2026-SN1`)** and **Object 2 (`Roman-Euclid-2026-SN2`)** using the exact copy-paste tables below.

### Object 1: `Roman-Euclid-2026-SN1` (Abell 3128, MAST PID 1061)
- **RA (J2000):** `03:30:08.987` (`52.537445°`, error `0.03"`)
- **Dec (J2000):** `-52:31:18.65` (`-52.521848°`, error `0.03"`)
- **Discovery Date (UTC):** `2026-10-26 22:10:15`
- **AT Type:** `PSN - Possible SN` (`1`)
- **Host Name:** `EUCLID_DR1_-525373119525218207` | **Host Redshift (photo-z):** `0.490`
- **Last Non-Detection / Pre-Explosion Baseline:** `2024-07-15 00:00:00` | Instrument: `Euclid - VIS` (`280`) | Filter: `I-Euclid` (`145`) | Limiting Mag: `25.80` `ABMag` (quiet host 0.35" ap; sky 5σ limit `27.32`)
- **Discovery Photometry (Instrument: `Roman - WFI` [`312`], Units: `ABMag` [`1`], host-subtracted clean 4-detector `romancal 1.2.0` L2):**
  - `2026-10-26 22:10:15` | `F062-Roman` (`180`) | `22.69 ± 0.05`
  - `2026-10-27 00:39:44` | `F106-Roman` (`182`) | `23.16 ± 0.05`
  - `2026-10-27 02:56:01` | `F146-Roman` (`187`) | `23.50 ± 0.05`
  - `2026-10-27 01:48:05` | `F158-Roman` (`184`) | `23.73 ± 0.07`
  - `2026-10-26 21:20:20` | `F213-Roman` (`186`) | `23.84 ± 0.15`

### Object 2: `Roman-Euclid-2026-SN2` (Euclid Deep Field South, MAST PID 1062)
- **RA (J2000):** `03:54:01.306` (`58.505440°`, error `0.02"`)
- **Dec (J2000):** `-49:23:50.90` (`-49.397472°`, error `0.02"`)
- **Discovery Date (UTC):** `2026-10-11 17:12:49`
- **AT Type:** `PSN - Possible SN` (`1`)
- **Host Name:** *(leave blank — hostless to `VIS > 28.15`; mention nearby `z = 0.590` galaxy `4.97"` south in Remarks)*
- **Last Non-Detection:** `2025-01-22 00:00:00` | Instrument: `Euclid - VIS` (`280`) | Filter: `I-Euclid` (`145`) | Limiting Mag: `28.15` `ABMag` (`5σ` sky floor on Euclid Deep VIS; also undetected in `Y > 27.50`, `J > 27.54`, `H > 27.39`)
- **Discovery Photometry (Instrument: `Roman - WFI` [`312`], Units: `ABMag` [`1`]):**
  - `2026-10-11 17:12:49` | `F062-Roman` (`180`) | `23.46 ± 0.05`
  - `2026-10-11 19:47:38` | `F087-Roman` (`181`) | `23.22 ± 0.05`
  - `2026-10-11 17:47:07` | `F106-Roman` (`182`) | `23.43 ± 0.05`
  - `2026-10-11 17:58:00` | `F129-Roman` (`183`) | `23.70 ± 0.05`
  - `2026-10-11 18:54:54` | `F158-Roman` (`184`) | `24.19 ± 0.06`
  - `2026-10-11 19:32:00` | `F184-Roman` (`185`) | `24.45 ± 0.07`

---

## Option B: Submit Programmatically via TNS API Bot
1. Replace `<YOUR_TNS_GROUP_ID>` and `<YOUR_NAME_AND_AFFILIATION>` in `tns_at_report_payload.json`.
2. Test first on the TNS Sandbox (`https://sandbox.wis-tns.org/api/set/bulk-report`), then submit to production (`https://www.wis-tns.org/api/set/bulk-report`) using your registered TNS bot API key and `User-Agent: tns_marker{"tns_id":<BOT_ID>,"type":"bot","name":"<BOT_NAME>"}`.
3. Once accepted, TNS immediately assigns official IAU designations (`AT 2026xxx`) crediting you as the discoverer!
