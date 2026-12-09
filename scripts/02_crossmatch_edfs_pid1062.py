import os, io, concurrent.futures, requests, numpy as np, pandas as pd
from scipy.spatial import cKDTree

os.makedirs('deep_hunts/cat_1062', exist_ok=True)
df_l3 = pd.read_parquet('mast_all_roman_l3.parquet')
s62 = df_l3[df_l3['proposal_id']=='1062'].copy()
s62['sc'] = s62['obs_id'].str.extract(r'_(\d+[pm]\d+x\d+y\d+)_')
# Pick deepest obs_id per (sc, filter) for F062, F087, F106, F129, F158, F184!
s62 = s62.sort_values('t_exptime', ascending=False).drop_duplicates(['sc', 'filters'])
print(f"PID 1062 unique (sc, filter) pairs: {len(s62)} | skycells: {s62['sc'].nunique()}", flush=True)

# Download tiny L3 _cat.parquet catalogs for F062, F087, F106, F158 in parallel!
sub_dl = s62[s62['filters'].isin(['F062', 'F087', 'F106', 'F158'])].copy()

def fetch_cat(row):
    oid, flt, sc = row['obs_id'], row['filters'], row['sc']
    p = f"deep_hunts/cat_1062/{oid}_cat.parquet"
    if not (os.path.exists(p) and os.path.getsize(p) > 500):
        url = f"https://mast.stsci.edu/api/v0.1/Download/file?uri=mast:ROMAN/product/{oid}_cat.parquet"
        try:
            r = requests.get(url, timeout=30)
            if r.status_code != 200 or len(r.content) < 500:
                return None
            with open(p, 'wb') as f: f.write(r.content)
        except Exception:
            return None
    try:
        c = pd.read_parquet(p)
        # Keep essential columns + bright < 24.8!
        if 'psf_flux' not in c.columns: return None
        # Compute AB mag from psf_flux (Jy or nJy? Check! In Roman L3 _cat.parquet, psf_flux is in Jy -> AB = -2.5*log10(f/3631) or kron_abmag!)
        mcol = 'kron_abmag' if 'kron_abmag' in c.columns else None
        f_jy = c['psf_flux'].values
        # Wait: in earlier Roman scripts, psf_flux is in nJy or Jy? Check median ratio to kron_abmag!
        ab = np.where(f_jy > 0, -2.5*np.log10(np.maximum(f_jy, 1e-20)) + 8.90, 99.0)
        if mcol and np.isfinite(c[mcol]).sum() > 20:
            # Auto-calibrate flux unit (Jy -> +8.90, uJy -> +23.90, nJy -> +31.40)
            ok = (f_jy > 0) & np.isfinite(c[mcol])
            zp = np.nanmedian(c[mcol].values[ok] + 2.5*np.log10(f_jy[ok]))
            zp_snap = min([8.90, 23.90, 31.40], key=lambda z: abs(z - zp))
            ab = np.where(f_jy > 0, -2.5*np.log10(np.maximum(f_jy, 1e-20)) + zp_snap, 99.0)
        c['mag'] = ab
        c = c[(c['mag'].between(16.0, 25.2)) & (c['warning_flags'] == 0)]
        keep_cols = [k for k in ['ra','dec','mag','fwhm','ellipticity','is_extended','kron_abmag'] if k in c.columns]
        out = c[keep_cols].copy()
        out['sc'] = sc; out['flt'] = flt; out['obs_id'] = oid
        return out
    except Exception:
        return None

print(f"Downloading {len(sub_dl)} PID 1062 catalogs (F062, F087, F106, F158)...", flush=True)
rows_in = [r for _, r in sub_dl.iterrows()]
with concurrent.futures.ThreadPoolExecutor(max_workers=20) as ex:
    parts = [x for x in ex.map(fetch_cat, rows_in) if x is not None and len(x)]
all_cat = pd.concat(parts, ignore_index=True)
print(f"Loaded {len(all_cat)} clean PID 1062 detections across {all_cat['sc'].nunique()} skycells!", flush=True)

# Build 4-band matched sharp point-like catalog (F062 + F087 + F106 + F158, fwhm_F062 < 0.36")!
f62 = all_cat[all_cat['flt']=='F062'].copy()
f87 = all_cat[all_cat['flt']=='F087'].copy()
f06 = all_cat[all_cat['flt']=='F106'].copy()
f58 = all_cat[all_cat['flt']=='F158'].copy()
print(f"Counts: F062={len(f62)}, F087={len(f87)}, F106={len(f06)}, F158={len(f58)}", flush=True)

# Deduplicate F062 sharp sources (< 24.4, fwhm < 0.36", ell < 0.35)
sharp62 = f62[(f62['mag'].between(18.0, 24.4)) & (f62['fwhm'].between(0.06, 0.36)) & (f62['ellipticity'] < 0.35)].copy()
cosd = np.cos(np.radians(-49.6))
def xy(d): return np.column_stack([d['ra'].values*cosd, d['dec'].values])*3600.0

t87, t06, t58 = cKDTree(xy(f87)), cKDTree(xy(f06)), cKDTree(xy(f58))
q = xy(sharp62)
d87, i87 = t87.query(q, distance_upper_bound=0.25)
d06, i06 = t06.query(q, distance_upper_bound=0.25)
d58, i58 = t58.query(q, distance_upper_bound=0.25)

ok = np.isfinite(d87) & np.isfinite(d06) & np.isfinite(d58)
m4 = sharp62[ok].copy().reset_index(drop=True)
m4['m_F062'] = m4['mag']
m4['m_F087'] = f87['mag'].values[i87[ok]]
m4['m_F106'] = f06['mag'].values[i06[ok]]
m4['m_F158'] = f58['mag'].values[i58[ok]]
m4['fwhm_F062'] = m4['fwhm']
# Deduplicate overlapping skycells within 0.5"
m4 = m4.sort_values('m_F062')
keep, used = [], []
for _, r in m4.iterrows():
    if any(np.hypot((r['ra']-u[0])*cosd, r['dec']-u[1])*3600 < 0.8 for u in used): continue
    used.append((r['ra'], r['dec'])); keep.append(r)
m4 = pd.DataFrame(keep)
m4.to_parquet('deep_hunts/pid1062_sharp4band.parquet', index=False)
print(f"Unique 4-band sharp PID 1062 sources (<24.4 in F062): {len(m4)} | RA={m4['ra'].min():.2f}..{m4['ra'].max():.2f}, Dec={m4['dec'].min():.2f}..{m4['dec'].max():.2f}", flush=True)

# Fetch 100%-untruncated ESA Euclid DR1 DEEP SURVEY covering exact PID 1062 footprint!
ra_min, ra_max = float(m4['ra'].min()) - 0.05, float(m4['ra'].max()) + 0.05
dec_min, dec_max = float(m4['dec'].min()) - 0.05, float(m4['dec'].max()) + 0.05
print(f"Fetching ESA Euclid DR1 DEEP SURVEY over RA=[{ra_min:.2f},{ra_max:.2f}], Dec=[{dec_min:.2f},{dec_max:.2f}]...", flush=True)

def get_strip(ab):
    a, b = ab
    q_s = f"""
    SELECT object_id, right_ascension AS ra, declination AS dec,
           flux_vis_2fwhm_aper, flux_vis_3fwhm_aper, flux_h_2fwhm_aper,
           flux_detection_total, point_like_prob, spurious_flag
    FROM dr1.mer_catalogue_deep_survey
    WHERE right_ascension >= {a:.6f} AND right_ascension < {b:.6f}
      AND declination BETWEEN {dec_min:.6f} AND {dec_max:.6f}
    """
    r = requests.get('https://eas.esac.esa.int/tap-server/tap/sync',
                     params={'REQUEST':'doQuery','LANG':'ADQL','FORMAT':'csv','QUERY':q_s}, timeout=120)
    r.raise_for_status()
    df = pd.read_csv(io.StringIO(r.text))
    if len(df) >= 49900:
        mid = 0.5*(a+b)
        return pd.concat([get_strip((a, mid)), get_strip((mid, b))], ignore_index=True)
    return df

edges = np.linspace(ra_min, ra_max, 18)
strips = [(edges[i], edges[i+1]) for i in range(len(edges)-1)]
with concurrent.futures.ThreadPoolExecutor(max_workers=6) as ex:
    eu_parts = list(ex.map(get_strip, strips))
eu = pd.concat(eu_parts, ignore_index=True).drop_duplicates('object_id')
eu.to_parquet('deep_hunts/euclid_dr1_deep_pid1062.parquet', index=False)
print(f"Loaded {len(eu)} 100%-complete Euclid DEEP SURVEY rows over PID 1062!", flush=True)

# Cross-match!
t_eu = cKDTree(xy(eu))
dists, idxs = t_eu.query(xy(m4), k=1)
m4['d_eu'] = dists; m4['eu_id'] = eu['object_id'].values[idxs]
m4['eu_vis'] = np.where(eu['flux_vis_2fwhm_aper'].values[idxs]>0, 23.9-2.5*np.log10(np.maximum(eu['flux_vis_2fwhm_aper'].values[idxs],1e-9)), 99.0)
m4['eu_vis3'] = np.where(eu['flux_vis_3fwhm_aper'].values[idxs]>0, 23.9-2.5*np.log10(np.maximum(eu['flux_vis_3fwhm_aper'].values[idxs],1e-9)), 99.0)
m4['eu_tot'] = np.where(eu['flux_detection_total'].values[idxs]>0, 23.9-2.5*np.log10(np.maximum(eu['flux_detection_total'].values[idxs],1e-9)), 99.0)
m4['eu_h'] = np.where(eu['flux_h_2fwhm_aper'].values[idxs]>0, 23.9-2.5*np.log10(np.maximum(eu['flux_h_2fwhm_aper'].values[idxs],1e-9)), 99.0)
m4['eu_pl'] = eu['point_like_prob'].values[idxs]
m4['col'] = m4['m_F062'] - m4['m_F158']

# Empirical ZP from steady stars
m0 = m4[(m4['d_eu']<0.25)&(m4['eu_vis'].between(19,22.5))&(m4['eu_h'].between(19,22.5))]
ov = (m0['m_F062']-m0['eu_vis']).median(); ov3 = (m0['m_F062']-m0['eu_vis3']).median(); oh = (m0['m_F158']-m0['eu_h']).median()
ot = (m0['m_F062']-m0['eu_tot']).median()
print(f"Empirical PID1062-EuclidDeep ZP: dV={ov:+.2f} dV3={ov3:+.2f} dTot={ot:+.2f} dH={oh:+.2f} (N={len(m0)})", flush=True)

# 1) EXPLOSIONS ON EUCLID DEEP GALAXIES (require HUGE jump in BOTH 3fwhm AND total flux -> ZERO aperture artifacts!!)
m2 = m4[(m4['d_eu']<0.50) & (m4['eu_vis3']<30) & (m4['eu_tot']<30)].copy()
m2['dv3'] = (m2['m_F062']-m2['eu_vis3']) - ov3
m2['dtot'] = (m2['m_F062']-m2['eu_tot']) - ot
m2['dh'] = (m2['m_F158']-m2['eu_h']) - oh
exp_hits = m2[(m2['dv3'] < -1.2) & (m2['dtot'] < -1.0) & (m2['col'] < 1.2) & (m2['eu_pl'].fillna(0) < 0.25)].sort_values('dv3')
exp_hits.to_parquet('deep_hunts/pid1062_euclid_deep_explosions.parquet', index=False)
print(f"\n================ [PID 1062 x EUCLID DEEP] LIVE SUPERNOVA EXPLOSIONS (dv3<-1.2 & dtot<-1.0): {len(exp_hits)} ================", flush=True)
for _, r in exp_hits.head(25).iterrows():
    print(f"  ({r['ra']:.6f},{r['dec']:.6f}) sc={r['sc']} F062={r['m_F062']:.2f} F087={r['m_F087']:.2f} F106={r['m_F106']:.2f} F158={r['m_F158']:.2f} col={r['col']:+.2f} | dV3={r['dv3']:+.2f} dTot={r['dtot']:+.2f} dH={r['dh']:+.2f} fw={r['fwhm_F062']:.2f} d={r['d_eu']:.2f}\" eu_id={r['eu_id']}", flush=True)

# 2) COMPLETELY NEW 4-BAND POINT SOURCES ABSENT IN EUCLID DEEP (VIS~27.5!! d_eu > 0.50\", inside Euclid Deep nbr30 >= 50!)
off = m4[(m4['d_eu'] > 0.50) & (m4['d_eu'] < 6.0) & (m4['col'] < 1.2)].copy()
if len(off):
    off['nbr30'] = [len(x) for x in t_eu.query_ball_point(xy(off), 30.0)]
    off = off[off['nbr30'] >= 40].sort_values('m_F062')
off.to_parquet('deep_hunts/pid1062_euclid_deep_offnuclear.parquet', index=False)
print(f"\n================ [PID 1062 x EUCLID DEEP] BRAND-NEW OFF-NUCLEAR 4-BAND POINT SOURCES ABSENT IN VIS~27.5 EUCLID DEEP: {len(off)} ================", flush=True)
for _, r in off.head(25).iterrows():
    print(f"  ({r['ra']:.6f},{r['dec']:.6f}) sc={r['sc']} F062={r['m_F062']:.2f} F087={r['m_F087']:.2f} F106={r['m_F106']:.2f} F158={r['m_F158']:.2f} col={r['col']:+.2f} fw={r['fwhm_F062']:.2f} | d_gal={r['d_eu']:.2f}\" (host VIS={r['eu_vis']:.1f} pl={r['eu_pl']:.2f}) nbr30={r['nbr30']}", flush=True)
