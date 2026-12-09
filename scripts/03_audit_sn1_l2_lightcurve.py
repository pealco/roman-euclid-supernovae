import os, glob, time, warnings, requests, numpy as np, pandas as pd, asdf
warnings.filterwarnings('ignore')

ra1, dec1 = 52.537438, -52.521848
cosd = np.cos(np.deg2rad(dec1))

m = pd.read_parquet('deep_hunts/pid1061_master.parquet')
sc = m[m['skycell'] == '054m53x62y38']
d_ref = np.hypot((sc['ra']-ra1)*cosd, sc['dec']-dec1)*3600
refs = sc[(d_ref > 5) & (d_ref < 90) & (~sc['is_extended']) & (sc['m_F062'].between(18.5, 22.0))].sort_values('m_F062').head(4)
ref_coords = list(zip(refs['ra'], refs['dec']))

# Extract exact wfi02 member filenames for each filter from our cached 054m53x62y38 ASDFs
l2_wfi02 = {}
for fn in sorted(glob.glob('deep_hunts/asdf_1061/*054m53x62y38*.asdf')):
    with asdf.open(fn) as af:
        rm = af['roman']
        flt = rm['meta']['instrument']['optical_element']
        mems = sorted([x for x in rm['meta']['resample']['members'] if 'wfi02' in x])
        l2_wfi02[flt] = mems
        print(f"  {flt} wfi02 members ({len(mems)}):", [x.split('_')[1] for x in mems])

# Remember in F146, exposures 0006, 0007, 0008 (dither positions!) hit SN-1 on wfi02!
# Wait: what about in F062 (36 exposures = 2 passes of 18 dithers!)? Let's check 0006, 0007, 0024, 0025 (or 0011..0014)!
# Better yet, test 0006, 0007 in F213, F106, F158, F146, AND 0006, 0007, 0012, 0013, 0024, 0025 in F062!
os.makedirs('deep_hunts/l2_rt1', exist_ok=True)
def dl_l2(fn, out):
    url = f'https://mast.stsci.edu/api/v0.1/Download/file?uri=mast:ROMAN/product/{fn}'
    for _ in range(4):
        try:
            with requests.get(url, stream=True, timeout=90) as r:
                if r.status_code == 200:
                    with open(out, 'wb') as f:
                        for ch in r.iter_content(1024*1024): f.write(ch)
                    return True
        except Exception:
            pass
        time.sleep(3)
    return False

gy, gx = np.mgrid[-2:3, -2:3]
print("\n=== SN-1 RAW LEVEL-2 6.8-HOUR LIGHT CURVE ACROSS ALL 5 FILTERS ===")
want = {
    'F213': ['0006', '0007', '0008'],
    'F062': ['0006', '0007', '0011', '0012', '0013', '0014', '0024', '0025'],
    'F106': ['0006', '0007', '0008'],
    'F158': ['0006', '0007', '0008'],
    'F146': ['0006', '0007', '0008'],
}

for flt in ['F213', 'F062', 'F106', 'F158', 'F146']:
    mems = [x for x in l2_wfi02[flt] if any(f'_{num}_' in x for num in want[flt])]
    for fn in mems:
        path = f'deep_hunts/l2_rt1/{fn}'
        if not dl_l2(fn, path):
            print(f"  DL FAIL {fn}"); continue
        try:
            with asdf.open(path) as af:
                rm = af['roman']
                wcs = rm['meta']['wcs']
                data = np.asarray(rm['data'], dtype=np.float32)
                dq = np.asarray(rm['dq'], dtype=np.uint32)
                t_obs = str(rm['meta']['exposure']['start_time'])[:19]
                det = rm['meta']['instrument']['detector']
                x, y = wcs.world_to_pixel_values(ra1, dec1)
                x, y = float(x), float(y)
                if not (np.isfinite(x) and np.isfinite(y)): continue
                ix, iy = int(round(x)), int(round(y))
                if not (25 < ix < data.shape[1]-25 and 25 < iy < data.shape[0]-25):
                    print(f"  {flt:4s} {t_obs} {fn.split('_')[1]} OOB ({x:.1f},{y:.1f})"); continue
                cut = data[iy-20:iy+21, ix-20:ix+21]
                dq5 = dq[iy-2:iy+3, ix-2:ix+3]
                yy, xx = np.ogrid[-20:21, -20:21]
                rr = np.hypot(xx, yy)
                bg = float(np.nanmedian(cut[(rr > 10) & (rr < 18)]))
                mad = float(1.4826 * np.nanmedian(np.abs(cut[(rr > 10) & (rr < 18)] - bg))) + 1e-9
                c5 = cut[18:23, 18:23] - bg
                py, px = np.unravel_index(np.nanargmax(c5), c5.shape)
                pk = float(c5[py, px])
                dq_pk = int(dq5[py, px])
                w5 = np.clip(c5, 0, None)
                ox = float(np.sum(w5*gx)/(np.sum(w5)+1e-12))
                oy = float(np.sum(w5*gy)/(np.sum(w5)+1e-12))
                ra_m, dec_m = wcs.pixel_to_world_values(ix+ox, iy+oy)
                ap = float(np.nansum(cut[rr <= 3.2] - bg))
                ref_d, ref_f = [], []
                for rra, rdec in ref_coords:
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
                sn_dra = (float(ra_m) - ra1)*cosd*3600 - c_dra
                sn_ddec = (float(dec_m) - dec1)*3600 - c_ddec
                r0 = ap / ref_f[0] if ref_f and ref_f[0] > 0 else -1
                print(f"  {flt:4s} {t_obs} exp={fn.split('_')[1]} det=({x:6.1f},{y:6.1f}) pk={pk:6.2f}({pk/mad:5.1f}s) ap={ap:7.2f} SN/ref0={r0:.4f} DQ_pk=0x{dq_pk:x} rel=({sn_dra:+.3f}\",{sn_ddec:+.3f}\")")
        finally:
            if os.path.exists(path): os.remove(path)
