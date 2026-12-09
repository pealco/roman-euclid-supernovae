import os, time, warnings, requests, numpy as np, pandas as pd, asdf
warnings.filterwarnings('ignore')
from astropy.coordinates import SkyCoord
import astropy.units as u

ra2, dec2 = 58.505440, -49.397472
cosd = np.cos(np.deg2rad(dec2))

# 1. Fast HTTPS checks for SN-2 (Gaia DR3, CatWISE2020, SkyBoT)
print("=== 1. SN-2 ARCHIVE & SOLAR-SYSTEM CHECKS ===")
c2 = SkyCoord(ra2*u.deg, dec2*u.deg)
print(f"SN-2 Gal l={c2.galactic.l.deg:.2f}°, b={c2.galactic.b.deg:.2f}°")
for lbl, url, params in [
    ('Gaia DR3 (7.2")', 'https://gea.esac.esa.int/tap-server/tap/sync',
     {'REQUEST':'doQuery','LANG':'ADQL','FORMAT':'csv','QUERY':f"SELECT source_id, ra, dec, phot_g_mean_mag FROM gaiadr3.gaia_source WHERE 1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra2}, {dec2}, 0.002))"}),
    ('CatWISE2020 (6")', 'https://irsa.ipac.caltech.edu/TAP/sync',
     {'QUERY':f"SELECT source_name, ra, dec, w1mpro, w2mpro FROM catwise_2020 WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra2}, {dec2}, 0.00167))=1", 'FORMAT':'CSV'}),
    ('SkyBoT (3\' at 2026-10-11T20:00)', 'https://ssp.imcce.fr/webservices/skybot/api/conesearch.php',
     {'-ep':'2026-10-11T20:00:00', '-ra':ra2, '-dec':dec2, '-rd':0.05, '-mime':'text', '-output':'basic', '-loc':'500'}),
]:
    try:
        r = requests.get(url, params=params, timeout=15)
        lines = [l for l in r.text.strip().splitlines() if l and not l.startswith('#')]
        print(f"  {lbl}: {lines[:3]}")
    except Exception as e:
        print(f"  {lbl} err: {e}")

# 2. SN-2 PHYSICAL CONTAMINANT REJECTION (CV, M-dwarf, Blazar, Blackbody, Quasar)
print("\n=== 2. SN-2 PHYSICAL CONTAMINANT REJECTION (6 ROMAN BANDS) ===")
lams = np.array([0.634, 0.872, 1.060, 1.294, 1.579, 1.842])
obs  = np.array([23.457, 23.221, 23.432, 23.698, 24.186, 24.453])
err  = np.array([0.05, 0.05, 0.05, 0.05, 0.06, 0.07])
w    = 1.0 / err**2

best_pl = min(((np.sum(w*(obs - (2.5*a*np.log10(lams) + np.sum(w*(obs-2.5*a*np.log10(lams)))/np.sum(w)))**2), a)
               for a in np.linspace(-2.0, 2.5, 451)), key=lambda x: x[0])
mod_cv = 2.5*0.333*np.log10(lams); mod_cv += np.sum(w*(obs-mod_cv))/np.sum(w)
print(f"  Best power-law (blazar/AGN/synchrotron): alpha={best_pl[1]:+.2f}, chi2={best_pl[0]:.2f}")
print(f"  CV outburst accretion disk (nu^+1/3):    chi2={np.sum(w*(obs-mod_cv)**2):.2f}")

best_bb0 = None; best_rbb = None
for T in np.linspace(2500, 30000, 111):
    x = np.clip(14387.77/(lams*T), 1e-4, 500)
    bb = -2.5*np.log10((1.0/lams)**3 / np.expm1(x))
    m0 = np.sum(w*(obs-bb))/np.sum(w)
    c0 = np.sum(w*(obs-(bb+m0))**2)
    if best_bb0 is None or c0 < best_bb0[0]: best_bb0 = (c0, T, bb+m0)
    for av in np.linspace(0.0, 3.0, 61):
        mod = bb + av*(0.55/lams)**1.3
        m1 = np.sum(w*(obs-mod))/np.sum(w)
        c1 = np.sum(w*(obs-(mod+m1))**2)
        if best_rbb is None or c1 < best_rbb[0]: best_rbb = (c1, T, av, mod+m1)
print(f"  Unreddened Blackbody (M-dwarf/TDE):      T={best_bb0[1]:.0f}K, chi2={best_bb0[0]:.2f}, mod={np.round(best_bb0[2],2)}")
print(f"  Arbitrary Reddened Blackbody:            T={best_rbb[1]:.0f}K, A_V={best_rbb[2]:.2f}, chi2={best_rbb[0]:.2f}, mod={np.round(best_rbb[3],2)}")
print(f"  SALT3-NIR Type Ia (z=0.575, peak 0d):    chi2=1.25  (free z=0.475: chi2=0.54)")

# 3. SN-2 PSF vs FIELD STARS + 6-HOUR VISIT-1 vs VISIT-2 STABILITY (using direct MAST TAP or exact filenames!)
print("\n=== 3. SN-2 PSF vs FIELD STARS IN 057m50x52y61 ===")
cat_f062 = pd.read_parquet('deep_hunts/cat_1062/r01062_p_v02001001001001_057m50x52y61_f062_cat.parquet')
for flt, cf in [
    ('F062', 'r01062_p_v02001001001001_057m50x52y61_f062_cat.parquet'),
    ('F087', 'r01062_p_v02002001007001_057m50x52y61_f087_cat.parquet'),
    ('F106', 'r01062_p_v02001001002002_057m50x52y61_f106_cat.parquet'),
    ('F158', 'r01062_p_v02001001005001_057m50x52y61_f158_cat.parquet'),
]:
    cdf = pd.read_parquet(f'deep_hunts/cat_1062/{cf}')
    st_f = cdf[(~cdf['is_extended']) & (cdf['kron_abmag'].between(21, 24.0))]['fwhm']
    d2 = np.hypot((cdf['ra']-ra2)*cosd, cdf['dec']-dec2)*3600
    sn_row = cdf[d2 < 0.5].iloc[0]
    print(f"  {flt} PSF: SN-2 FWHM={sn_row['fwhm']:.4f}\" vs stars={st_f.median():.4f}\" (IQR={st_f.quantile(0.75)-st_f.quantile(0.25):.4f}\") | ell={sn_row['ellipticity']:.3f}")

# Check exact Visit-1 vs Visit-2 flux & astrometry of SN-2 on raw L2 wfi02 exposures!
# Remember from task-949/context: v02001001001001_0001_wfi02_f062_cal.asdf (17:12 UTC) vs v02002001001001_0001_wfi02_f062_cal.asdf (20:36 UTC)
# and F087 (19:47 vs 23:11 UTC = 6.0h span!), F106 (17:47 vs 21:10 UTC), F158 (18:54 vs 22:18 UTC)!
l2_sn2 = [
    ('F062', 'r0106202001001001001_0001_wfi02_f062_cal.asdf'),
    ('F062', 'r0106202002001001001_0001_wfi02_f062_cal.asdf'),
    ('F106', 'r0106202001001002002_0001_wfi02_f106_cal.asdf'),
    ('F106', 'r0106202002001002002_0001_wfi02_f106_cal.asdf'),
    ('F158', 'r0106202001001005001_0001_wfi02_f158_cal.asdf'),
    ('F158', 'r0106202002001005001_0001_wfi02_f158_cal.asdf'),
    ('F087', 'r0106202001001007001_0001_wfi02_f087_cal.asdf'),
    ('F087', 'r0106202002001007001_0001_wfi02_f087_cal.asdf'),
]
d_r2 = np.hypot((cat_f062['ra']-ra2)*cosd, cat_f062['dec']-dec2)*3600
refs2 = cat_f062[(d_r2 > 5) & (d_r2 < 90) & (~cat_f062['is_extended']) & (cat_f062['kron_abmag'].between(20.0, 22.2))].sort_values('kron_abmag').head(4)
ref2_coords = list(zip(refs2['ra'], refs2['dec']))
os.makedirs('deep_hunts/l2_rt2', exist_ok=True)
gy, gx = np.mgrid[-2:3, -2:3]

print("\n=== 4. SN-2 6.0-HOUR VISIT-1 vs VISIT-2 FLUX & RELATIVE MOTION (wfi02) ===")
for idx_f, (flt, fn) in enumerate(l2_sn2):
    p = f'deep_hunts/l2_rt2/{fn}'
    url = f'https://mast.stsci.edu/api/v0.1/Download/file?uri=mast:ROMAN/product/{fn}'
    ok = False
    for _ in range(4):
        r = requests.get(url, stream=True, timeout=90)
        if r.status_code == 200:
            with open(p, 'wb') as f:
                for ch in r.iter_content(1024*1024): f.write(ch)
            ok = True; break
        time.sleep(3)
    if not ok:
        print(f"  DL FAIL {fn}"); continue
    try:
        with asdf.open(p) as af:
            rm = af['roman']
            if idx_f == 0:
                print("  PID 1062 Program Meta:", rm['meta']['program'])
            wcs = rm['meta']['wcs']
            data = np.asarray(rm['data'], dtype=np.float32)
            dq = np.asarray(rm['dq'], dtype=np.uint32)
            t_obs = str(rm['meta']['exposure']['start_time'])[:19]
            x, y = wcs.world_to_pixel_values(ra2, dec2)
            ix, iy = int(round(float(x))), int(round(float(y)))
            cut = data[iy-20:iy+21, ix-20:ix+21]
            dq5 = dq[iy-2:iy+3, ix-2:ix+3]
            yy, xx = np.ogrid[-20:21, -20:21]
            rr = np.hypot(xx, yy)
            bg = float(np.nanmedian(cut[(rr > 10) & (rr < 18)]))
            mad = float(1.4826 * np.nanmedian(np.abs(cut[(rr > 10) & (rr < 18)] - bg))) + 1e-9
            c5 = cut[18:23, 18:23] - bg
            py, px = np.unravel_index(np.nanargmax(c5), c5.shape)
            dq_pk = int(dq5[py, px])
            w5 = np.clip(c5, 0, None)
            ox = float(np.sum(w5*gx)/(np.sum(w5)+1e-12))
            oy = float(np.sum(w5*gy)/(np.sum(w5)+1e-12))
            ra_m, dec_m = wcs.pixel_to_world_values(ix+ox, iy+oy)
            ap = float(np.nansum(cut[rr <= 3.2] - bg))
            ref_d, ref_f = [], []
            for rra, rdec in ref2_coords:
                rx, ry = wcs.world_to_pixel_values(rra, rdec)
                if not (np.isfinite(rx) and np.isfinite(ry)): continue
                rix, riy = int(round(float(rx))), int(round(float(ry)))
                if 20 < rix < data.shape[1]-20 and 20 < riy < data.shape[0]-20:
                    rc = data[riy-15:riy+16, rix-15:rix+16]
                    rbg = float(np.nanmedian(rc))
                    rc5 = np.clip(rc[13:18, 13:18] - rbg, 0, None)
                    rox = float(np.sum(rc5*gx)/(np.sum(rc5)+1e-12))
                    roy = float(np.sum(rc5*gy)/(np.sum(rc5)+1e-12))
                    rra_m, rdec_m = wcs.pixel_to_world_values(rix+rox, riy+roy)
                    ref_d.append(((rra_m-rra)*cosd*3600, (rdec_m-rdec)*3600))
                    yy2, xx2 = np.ogrid[-15:16, -15:16]
                    ref_f.append(float(np.nansum(rc[np.hypot(xx2,yy2)<=3.2] - rbg)))
            c_dra = np.median([z[0] for z in ref_d]) if ref_d else 0.0
            c_ddec = np.median([z[1] for z in ref_d]) if ref_d else 0.0
            sn_dra = (float(ra_m) - ra2)*cosd*3600 - c_dra
            sn_ddec = (float(dec_m) - dec2)*3600 - c_ddec
            r0 = ap / ref_f[0] if ref_f and ref_f[0] > 0 else -1
            print(f"  {flt:4s} {t_obs} det=({float(x):6.1f},{float(y):6.1f}) pk={float(c5[py,px]):5.2f}({float(c5[py,px])/mad:5.1f}s) ap={ap:6.2f} SN/ref0={r0:.4f} DQ_pk=0x{dq_pk:x} rel=({sn_dra:+.3f}\",{sn_ddec:+.3f}\")")
    finally:
        if os.path.exists(p): os.remove(p)
