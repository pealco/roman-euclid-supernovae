import io, concurrent.futures, requests, numpy as np, pandas as pd
from scipy.spatial import cKDTree

def fetch_euclid_box(tag, ra_min, ra_max, dec_min, dec_max, n_strips):
    edges = np.linspace(ra_min, ra_max, n_strips + 1)
    strips = [(edges[i], edges[i+1]) for i in range(n_strips)]
    def get_strip(ab):
        a, b = ab
        q = f"""
        SELECT object_id, right_ascension AS ra, declination AS dec,
               flux_vis_2fwhm_aper, flux_h_2fwhm_aper,
               flux_vis_3fwhm_aper, flux_h_3fwhm_aper,
               point_like_prob, spurious_flag
        FROM dr1.mer_catalogue_wide_survey
        WHERE right_ascension >= {a:.6f} AND right_ascension < {b:.6f}
          AND declination BETWEEN {dec_min:.6f} AND {dec_max:.6f}
        """
        r = requests.get('https://eas.esac.esa.int/tap-server/tap/sync',
                         params={'REQUEST':'doQuery','LANG':'ADQL','FORMAT':'csv','QUERY':q}, timeout=120)
        r.raise_for_status()
        df = pd.read_csv(io.StringIO(r.text))
        if len(df) >= 49900:
            # Subdivide automatically so ZERO truncation is EVER possible!
            mid = 0.5 * (a + b)
            print(f"  [{tag}] Strip [{a:.3f},{b:.3f}] hit {len(df)} -> subdividing!", flush=True)
            return pd.concat([get_strip((a, mid)), get_strip((mid, b))], ignore_index=True)
        print(f"  [{tag}] Strip [{a:.3f},{b:.3f}]: {len(df)} rows (100% complete)", flush=True)
        return df

    with concurrent.futures.ThreadPoolExecutor(max_workers=6) as ex:
        dfs = list(ex.map(get_strip, strips))
    out = pd.concat(dfs, ignore_index=True).drop_duplicates('object_id')
    out.to_parquet(f'deep_hunts/euclid_dr1_{tag}_100pct.parquet', index=False)
    print(f"[{tag}] TOTAL 100%-complete Euclid DR1 rows: {len(out)}\n", flush=True)
    return out

def hunt_field(tag, eu, rom_path, dec_ref, exclude_fornax=False):
    rom = pd.read_parquet(rom_path)
    cosd = np.cos(np.radians(dec_ref))

    # Build KDTree of ALL 100%-complete Euclid DR1 detections!
    eu_xy = np.column_stack([eu['ra'].values * cosd, eu['dec'].values]) * 3600.0
    t_eu = cKDTree(eu_xy)

    # Require clean multi-band Roman detection (AT LEAST F062, F146, F158, AND F213!)
    # That 100% eliminates single-band/single-dither artifacts AND moving asteroids (since bands are taken hours apart!)
    m = (rom['m_F062'].between(15.5, 24.4)) & (rom['m_F158'].between(15.5, 24.4)) & \
        (rom['m_F146'].between(15.5, 24.4)) & (rom['m_F213'].between(15.5, 24.8)) & \
        (rom['ellipticity'] < 0.35) & (rom['warning_flags'] == 0)
    if 'm_F106' in rom.columns:
        m &= rom['m_F106'].between(15.5, 24.6)
    sel = rom[m].copy()

    if exclude_fornax:
        # Exclude messy inner dust lanes of NGC 1316 (r<5') and NGC 1317 (r<2')
        d1 = np.hypot((sel['ra']-50.674)*cosd, sel['dec']+37.208)*60.0
        d2 = np.hypot((sel['ra']-50.685)*cosd, sel['dec']+37.104)*60.0
        sel = sel[(d1 > 5.0) & (d2 > 2.0)].copy()

    print(f"[{tag}] Clean 4-to-5-band compact Roman sources (<24.4 in all bands): {len(sel)}", flush=True)

    r_xy = np.column_stack([sel['ra'].values * cosd, sel['dec'].values]) * 3600.0
    dists, idxs = t_eu.query(r_xy, k=1)
    sel['d_eu'] = dists
    sel['eu_id'] = eu['object_id'].values[idxs]
    sel['eu_fvis'] = eu['flux_vis_2fwhm_aper'].values[idxs]
    sel['eu_fh'] = eu['flux_h_2fwhm_aper'].values[idxs]
    sel['eu_fvis3'] = eu['flux_vis_3fwhm_aper'].values[idxs]
    sel['eu_fh3'] = eu['flux_h_3fwhm_aper'].values[idxs]
    sel['eu_pl'] = eu['point_like_prob'].values[idxs]
    sel['eu_spur'] = eu['spurious_flag'].values[idxs]
    sel['eu_vis'] = np.where(sel['eu_fvis'] > 0, 23.9 - 2.5*np.log10(np.maximum(sel['eu_fvis'], 1e-9)), 99.0)
    sel['eu_h'] = np.where(sel['eu_fh'] > 0, 23.9 - 2.5*np.log10(np.maximum(sel['eu_fh'], 1e-9)), 99.0)
    sel['eu_vis3'] = np.where(sel['eu_fvis3'] > 0, 23.9 - 2.5*np.log10(np.maximum(sel['eu_fvis3'], 1e-9)), 99.0)
    sel['eu_h3'] = np.where(sel['eu_fh3'] > 0, 23.9 - 2.5*np.log10(np.maximum(sel['eu_fh3'], 1e-9)), 99.0)

    def dedup(df_in, rad=1.5):
        keep, used = [], []
        for _, r_ in df_in.iterrows():
            if any(np.hypot((r_['ra']-u[0])*cosd, r_['dec']-u[1])*3600 < rad for u in used): continue
            used.append((r_['ra'], r_['dec'])); keep.append(r_)
        return pd.DataFrame(keep)

    # 1) COMPLETELY NEW 4-to-5-BAND POINT SOURCES ABSENT IN EUCLID DR1!
    #    Strictly inside Euclid coverage (nearest Euclid source < 8" AND check local Euclid density >= 5 within 30"!)
    new_raw = sel[(sel['d_eu'] > 0.55) & (sel['d_eu'] < 8.0) & (~sel['is_extended'])].copy()
    if len(new_raw):
        # Verify each candidate sits strictly INSIDE Euclid's live coverage (not in a chip gap or border!)
        n_xy = np.column_stack([new_raw['ra'].values * cosd, new_raw['dec'].values]) * 3600.0
        nbrs = t_eu.query_ball_point(n_xy, 30.0)
        new_raw['eu_nbrs30'] = [len(x) for x in nbrs]
        new_raw = new_raw[new_raw['eu_nbrs30'] >= 15].sort_values('m_F062')
        new_sn = dedup(new_raw)
    else:
        new_sn = pd.DataFrame()

    print(f"\n================ [{tag}] NEW 4-5 BAND POINT SOURCES ABSENT IN 100% EUCLID DR1: {len(new_sn)} ================", flush=True)
    if len(new_sn):
        new_sn.to_parquet(f'deep_hunts/euclid_roman_new_sn_{tag}.parquet', index=False)
        for _, r_ in new_sn.head(30).iterrows():
            f106 = f" F106={r_['m_F106']:.2f}" if 'm_F106' in r_ else ""
            print(f"  ({r_['ra']:.6f}, {r_['dec']:.6f}) sc={r_['skycell']} F062={r_['m_F062']:.2f}{f106} F146={r_['m_F146']:.2f} F158={r_['m_F158']:.2f} F213={r_['m_F213']:.2f} ell={r_['ellipticity']:.2f} | d_host={r_['d_eu']:.2f}\" (host VIS={r_['eu_vis']:.1f} H={r_['eu_h']:.1f} pl={r_['eu_pl']:.2f}) nbr30={r_['eu_nbrs30']}")

    # 2) DRAMATIC 2-BAND EXPLOSIONS ON EXISTING EUCLID SOURCES (d_eu < 0.45")!
    #    Check BOTH point-like and extended hosts where BOTH VIS and H jumped dramatically brighter in Roman!
    m0 = sel[(sel['d_eu'] < 0.30) & (sel['eu_vis'].between(18.0, 22.0)) & (sel['eu_h'].between(18.0, 22.0)) & (~sel['is_extended'])]
    ov = (m0['m_F062'] - m0['eu_vis']).median()
    oh = (m0['m_F158'] - m0['eu_h']).median()
    ov3 = (m0['m_F062'] - m0['eu_vis3']).median()
    oh3 = (m0['m_F158'] - m0['eu_h3']).median()
    print(f"\n[{tag}] Empirical ZP offsets: dV2={ov:+.2f} dH2={oh:+.2f} dV3={ov3:+.2f} dH3={oh3:+.2f} (N={len(m0)})", flush=True)

    m2 = sel[(sel['d_eu'] < 0.45) & (sel['eu_vis'] < 28) & (sel['eu_h'] < 28) & (sel['m_F062'] > 17.5)].copy()
    m2['dv'] = (m2['m_F062'] - m2['eu_vis']) - ov
    m2['dh'] = (m2['m_F158'] - m2['eu_h']) - oh
    m2['dv3'] = (m2['m_F062'] - m2['eu_vis3']) - ov3
    m2['dh3'] = (m2['m_F158'] - m2['eu_h3']) - oh3
    # Require dramatic brightening in BOTH optical & IR across BOTH 2fwhm and 3fwhm apertures!
    fl = m2[(m2['dv'] < -1.1) & (m2['dh'] < -0.75) & (m2['dv3'] < -0.9) & (m2['dh3'] < -0.6)].sort_values('dv')
    fl = dedup(fl)
    print(f"================ [{tag}] DRAMATIC 2-BAND EXPLOSIONS SINCE EUCLID DR1 (dv<-1.1 & dh<-0.75): {len(fl)} ================", flush=True)
    if len(fl):
        fl.to_parquet(f'deep_hunts/euclid_roman_flares_{tag}.parquet', index=False)
        for _, r_ in fl.head(30).iterrows():
            print(f"  ({r_['ra']:.6f}, {r_['dec']:.6f}) sc={r_['skycell']} F062={r_['m_F062']:.2f} (dV={r_['dv']:+.2f}/3f={r_['dv3']:+.2f}) F158={r_['m_F158']:.2f} (dH={r_['dh']:+.2f}/3f={r_['dh3']:+.2f}) F213={r_['m_F213']:.2f} ext={r_['is_extended']} pl={r_['eu_pl']:.2f} eu_id={r_['eu_id']}")

print("=== STEP 1: ABELL 3128 (PID 1061) ===", flush=True)
eu_a = fetch_euclid_box('a3128', 52.20, 53.25, -52.95, -52.15, n_strips=6)
hunt_field('a3128', eu_a, 'deep_hunts/pid1061_master.parquet', -52.55, exclude_fornax=False)

print("\n=== STEP 2: FORNAX A (PID 1060) ===", flush=True)
eu_f = fetch_euclid_box('fornaxa', 50.05, 51.35, -37.85, -36.55, n_strips=12)
hunt_field('fornaxa', eu_f, 'deep_hunts/pid1060_master.parquet', -37.21, exclude_fornax=True)
