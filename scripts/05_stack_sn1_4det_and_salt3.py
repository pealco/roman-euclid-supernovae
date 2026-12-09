import os, time, json, warnings, requests, numpy as np, asdf
warnings.filterwarnings('ignore')
from scipy.ndimage import map_coordinates
import sncosmo
from astropy.cosmology import Planck18 as cosmo

ra1, dec1 = 52.537438, -52.521848
npix = 291 # 16"x16" at 0.055"/px North-up East-left
grid_arc = (np.arange(npix) - npix//2) * 0.055
RA_g, DEC_g = np.meshgrid(ra1 - grid_arc/3600.0/np.cos(np.deg2rad(dec1)), dec1 + grid_arc/3600.0)

# 4 clean DQ=0x0 exposures per filter (one from EACH of WFI11, WFI02, WFI12, WFI03 — zero bad pixels!)
clean_l2 = {
    'F062': [
        'r0106101001001004001_0001_wfi11_f062_cal.asdf',
        'r0106101001001004001_0012_wfi02_f062_cal.asdf',
        'r0106101001001004001_0026_wfi12_f062_cal.asdf',
        'r0106101001001004001_0035_wfi03_f062_cal.asdf',
    ],
    'F106': [
        'r0106101001001005001_0001_wfi11_f106_cal.asdf',
        'r0106101001001005001_0006_wfi02_f106_cal.asdf',
        'r0106101001001005001_0013_wfi12_f106_cal.asdf',
        'r0106101001001005001_0017_wfi03_f106_cal.asdf',
    ],
    'F146': [
        'r0106101001001007001_0001_wfi11_f146_cal.asdf',
        'r0106101001001007001_0006_wfi02_f146_cal.asdf',
        'r0106101001001007001_0013_wfi12_f146_cal.asdf',
        'r0106101001001007001_0017_wfi03_f146_cal.asdf',
    ],
    'F158': [
        'r0106101001001006001_0001_wfi11_f158_cal.asdf',
        'r0106101001001006001_0006_wfi02_f158_cal.asdf',
        'r0106101001001006001_0013_wfi12_f158_cal.asdf',
        'r0106101001001006001_0017_wfi03_f158_cal.asdf',
    ],
    'F213': [
        'r0106101001001003001_0001_wfi11_f213_cal.asdf',
        'r0106101001001003001_0006_wfi02_f213_cal.asdf',
        'r0106101001001003001_0013_wfi12_f213_cal.asdf',
        'r0106101001001003001_0017_wfi03_f213_cal.asdf',
    ],
}

os.makedirs('deep_hunts/l2_stack1', exist_ok=True)
def dl(fn, out):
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

clean_phot = {}
for flt, fns in clean_l2.items():
    imgs = []
    m35s, m60s, f35s, f60s, ras, decs = [], [], [], [], [], []
    for fn in fns:
        p = f'deep_hunts/l2_stack1/{fn}'
        if not dl(fn, p): continue
        try:
            with asdf.open(p) as af:
                rm = af['roman']
                wcs = rm['meta']['wcs']
                phot = rm['meta']['photometry']
                conv = float(phot['conversion_megajanskys'])
                pix_sr = float(phot['pixel_area'])
                ujy_per_dns = conv * pix_sr * 1e12
                data = np.asarray(rm['data'], dtype=np.float32)
                dq = np.asarray(rm['dq'], dtype=np.uint32)
                x, y = wcs.world_to_pixel_values(ra1, dec1)
                ix, iy = int(round(float(x))), int(round(float(y)))
                cut = data[iy-20:iy+21, ix-20:ix+21]
                dq5 = dq[iy-2:iy+3, ix-2:ix+3]
                yy, xx = np.ogrid[-20:21, -20:21]
                rr = np.hypot(xx, yy)
                bg = float(np.nanmedian(cut[(rr > 10) & (rr < 18)]))
                c5 = cut[18:23, 18:23] - bg
                py, px = np.unravel_index(np.nanargmax(c5), c5.shape)
                dq_pk = int(dq5[py, px])
                if dq_pk != 0:
                    print(f'  SKIP {fn} DQ_pk=0x{dq_pk:x}'); continue
                w5 = np.clip(c5, 0, None)
                gy, gx = np.mgrid[-2:3, -2:3]
                ox = float(np.sum(w5*gx)/(np.sum(w5)+1e-12))
                oy = float(np.sum(w5*gy)/(np.sum(w5)+1e-12))
                ram, decm = wcs.pixel_to_world_values(ix+ox, iy+oy)
                ras.append(float(ram)); decs.append(float(decm))
                f35 = float(np.nansum(cut[rr <= 3.2] - bg)) * ujy_per_dns
                f60 = float(np.nansum(cut[rr <= 5.5] - bg)) * ujy_per_dns
                f35s.append(f35); f60s.append(f60)
                m35s.append(23.9-2.5*np.log10(f35)); m60s.append(23.9-2.5*np.log10(f60))
                # Reproject calibrated MJy/sr image onto 16"x16" 0.055"/px grid for clean display!
                px_g, py_g = wcs.world_to_pixel_values(RA_g, DEC_g)
                x0, x1 = max(0, int(px_g.min())-5), min(data.shape[1], int(px_g.max())+6)
                y0, y1 = max(0, int(py_g.min())-5), min(data.shape[0], int(py_g.max())+6)
                sub = (data[y0:y1, x0:x1] - bg) * conv
                sub = np.where(np.isfinite(sub), sub, 0.0)
                rep = map_coordinates(sub, [py_g-y0, px_g-x0], order=3, mode='nearest')
                imgs.append(rep)
        finally:
            if os.path.exists(p): os.remove(p)
    stack = np.median(np.stack(imgs, axis=0), axis=0).astype(np.float32)
    np.save(f'deep_hunts/euclid_cutouts/EXP1_roman_CLEANL2_{flt}_16arcsec_nu.npy', stack)
    clean_phot[flt] = {
        'n_det': len(f35s),
        'f35_uJy': float(np.mean(f35s)), 'f35_std': float(np.std(f35s)),
        'f60_uJy': float(np.mean(f60s)), 'f60_std': float(np.std(f60s)),
        'ab35': float(23.9 - 2.5*np.log10(np.mean(f35s))),
        'ab60': float(23.9 - 2.5*np.log10(np.mean(f60s))),
        'ab35_std': float(np.std(m35s)), 'ab60_std': float(np.std(m60s)),
        'ra': float(np.mean(ras)), 'dec': float(np.mean(decs)),
    }
    print(f"CLEAN 4-DET {flt} (N={len(f35s)}): AB(0.35\")={clean_phot[flt]['ab35']:.3f}+/-{clean_phot[flt]['ab35_std']:.3f} ({clean_phot[flt]['f35_uJy']:.3f} uJy) | AB(0.60\")={clean_phot[flt]['ab60']:.3f}+/-{clean_phot[flt]['ab60_std']:.3f} | cen=({clean_phot[flt]['ra']:.6f},{clean_phot[flt]['dec']:.6f})")

# Verify clean off-nuclear offset directly on CLEANL2 F062 vs Euclid VIS!
e_vis = np.load('deep_hunts/euclid_cutouts/EXP1_euclid_VIS_16arcsec_nu.npy')
r_cln = np.load('deep_hunts/euclid_cutouts/EXP1_roman_CLEANL2_F062_16arcsec_nu.npy')
H, W = r_cln.shape; yy, xx = np.mgrid[:H, :W]; r_arc = np.hypot(xx-W//2, yy-H//2)*0.055
m = (r_arc > 1.5) & np.isfinite(r_cln) & np.isfinite(e_vis)
a = np.where(m, np.clip(r_cln - np.median(r_cln[m]), 0, np.percentile(r_cln[m], 99.5)), 0)
b = np.where(m, np.clip(e_vis - np.median(e_vis[m]), 0, np.percentile(e_vis[m], 99.5)), 0)
a -= a.mean(); b -= b.mean()
cc = np.fft.fftshift(np.real(np.fft.ifft2(np.fft.fft2(a)*np.conj(np.fft.fft2(b)))))
win = cc[H//2-15:H//2+16, W//2-15:W//2+16]
wy, wx = np.unravel_index(np.argmax(win), win.shape)
py, px = H//2-15+wy, W//2-15+wx
sub3 = cc[py-1:py+2, px-1:px+2]
dx_wcs = (px + 0.5*(sub3[1,0]-sub3[1,2])/(sub3[1,0]-2*sub3[1,1]+sub3[1,2]+1e-12) - W//2)*0.055
dy_wcs = (py + 0.5*(sub3[0,1]-sub3[2,1])/(sub3[0,1]-2*sub3[1,1]+sub3[2,1]+1e-12) - H//2)*0.055
def cen(img, rmax):
    bg = np.nanmedian(img[(r_arc > 3.5) & (r_arc < 6.5)])
    mm = (r_arc <= rmax); w = np.clip(img[mm]-bg, 0, None)
    return float(np.sum(xx[mm]*w)/np.sum(w)), float(np.sum(yy[mm]*w)/np.sum(w))
sx, sy = cen(r_cln, 0.35); hx, hy = cen(e_vis, 0.65)
off_cor = np.hypot((sx-hx)*0.055 - dx_wcs, (sy-hy)*0.055 - dy_wcs)
kpc_per_arc = cosmo.kpc_proper_per_arcmin(0.490).value / 60.0
print(f"\nCLEANL2 SN-1 WCS tie: dx={dx_wcs:+.4f}\", dy={dy_wcs:+.4f}\" (tot={np.hypot(dx_wcs,dy_wcs):.4f}\") | WCS-corrected host offset = {off_cor:.3f}\" ({off_cor*kpc_per_arc:.2f} kpc)")

# Compute exact host-subtracted 5-band total SN photometry from CLEAN 4-detector L2!
eu_035 = {'F062': 0.1739, 'F106': 0.1594, 'F146': 0.2181, 'F158': 0.2059, 'F213': 0.2059}
ee_035 = {'F062': 0.918,  'F106': 0.876,  'F146': 0.900,  'F158': 0.914,  'F213': 0.707}
sn1_tot = {}
sn1_jump = {}
for b in ['F062', 'F106', 'F146', 'F158', 'F213']:
    fr = clean_phot[b]['f35_uJy']
    fsn = (fr - eu_035[b]) / ee_035[b]
    sn1_tot[b] = float(23.9 - 2.5*np.log10(fsn))
    sn1_jump[b] = float(fr / eu_035[b])
    print(f"  SN-1 {b}: L2(0.35\")={clean_phot[b]['ab35']:.3f} ({fr:.3f} uJy) vs Euclid={eu_035[b]:.3f} uJy -> {sn1_jump[b]:.1f}x ({-2.5*np.log10(sn1_jump[b]):+.2f} mag) | Pure-SN tot AB={sn1_tot[b]:.3f}")

# Run SALT3-NIR + Core-Collapse + Blackbody/Power-law fits on ALL 5 CLEAN L2 BANDS OF SN-1!
bands = ['F062', 'F106', 'F146', 'F158', 'F213']
om = np.array([sn1_tot[b] for b in bands])
oe = np.array([0.05, 0.05, 0.05, 0.07, 0.10])
w = 1.0 / oe**2

# SALT3-NIR at z=0.490 fixed and free z
mod = sncosmo.Model(source='salt3-nir')
b_fix = None; b_free = None
for z in np.linspace(0.25, 0.70, 46):
    for ph in np.arange(-12, 36, 2):
        for x1 in [-1.5, 0.0, 1.5]:
            for c in np.linspace(-0.2, 0.3, 11):
                try:
                    mod.set(z=z, t0=0, x0=1e-5, x1=x1, c=c)
                    syn = np.array([mod.bandmag(b.lower(), 'ab', ph*(1+z)) for b in bands])
                    if not np.all(np.isfinite(syn)): continue
                    dm = float(np.sum(w*(om-syn))/np.sum(w))
                    chi2 = float(np.sum(w*(om-(syn+dm))**2))
                    mod.set(x0=1e-5*10**(-0.4*dm))
                    mb = float(mod.source_peakabsmag('bessellb', 'vega', cosmo=cosmo))
                    rec = {'chi2': chi2, 'z': float(z), 'phase': float(ph), 'x1': float(x1), 'c': float(c), 'x0': float(mod.get('x0')), 'M_B_vega': mb, 'syn': (syn+dm).tolist()}
                    if abs(z-0.49) < 0.006:
                        if b_fix is None or chi2 < b_fix['chi2']: b_fix = rec
                    if b_free is None or chi2 < b_free['chi2']: b_free = rec
                except Exception:
                    pass

# Compare core-collapse SN2P & SN1bc & power-law & blackbody at z=0.490!
for src in ['nugent-sn2p', 'nugent-sn1bc']:
    m2 = sncosmo.Model(source=src)
    bc = None
    for ph in np.arange(-8, 50, 2):
        try:
            m2.set(z=0.490, t0=0, amplitude=1e-16)
            syn = np.array([m2.bandmag(b.lower(), 'ab', ph*1.49) for b in bands])
            if not np.all(np.isfinite(syn)): continue
            dm = float(np.sum(w*(om-syn))/np.sum(w))
            chi2 = float(np.sum(w*(om-(syn+dm))**2))
            if bc is None or chi2 < bc[0]: bc = (chi2, ph, np.round(syn+dm, 2))
        except Exception:
            pass
    print(f"  SN-1 {src} (z=0.490): chi2={bc[0]:.2f}, ph={bc[1]:+d}d, mod={bc[2]}")

print(f"\n  SN-1 SALT3-NIR (z=0.490, ALL 5 BANDS): chi2={b_fix['chi2']:.2f}, ph={b_fix['phase']:+.0f}d, x1={b_fix['x1']:+.1f}, c={b_fix['c']:+.2f}, M_B={b_fix['M_B_vega']:+.2f}, mod={np.round(b_fix['syn'],2)}")
print(f"  SN-1 SALT3-NIR (free z,  ALL 5 BANDS): chi2={b_free['chi2']:.2f}, z={b_free['z']:.2f}, ph={b_free['phase']:+.0f}d, M_B={b_free['M_B_vega']:+.2f}, mod={np.round(b_free['syn'],2)}")
print(f"  SN-1 Observed 5-band clean L2:         {np.round(om, 2)}")

# Update final_sncosmo_results.json with SN-1 clean 4-detector L2 data and continuous SALT3-NIR curve!
with open('deep_hunts/final_sncosmo_results.json') as f:
    out = json.load(f)

mod.set(z=b_fix['z'], t0=0, x0=b_fix['x0'], x1=b_fix['x1'], c=b_fix['c'])
lam_A = np.linspace(4500, 23500, 400)
flam = mod.flux(b_fix['phase']*(1.0+b_fix['z']), lam_A)
fnu = np.clip(flam * (lam_A**2) / 2.99792458e18, 1e-40, None)
spec_ab = (-2.5 * np.log10(fnu) - 48.60).tolist()

out['EXP1'].update({
    'ra': clean_phot['F062']['ra'], 'dec': clean_phot['F062']['dec'],
    'offset_arcsec': float(off_cor), 'offset_kpc': float(off_cor * kpc_per_arc),
    'wcs_tie_mas': float(np.hypot(dx_wcs, dy_wcs)*1000.0),
    'wcs_dx_arcsec': float(dx_wcs), 'wcs_dy_arcsec': float(dy_wcs),
    'l2_4det': clean_phot, 'ab_tot': sn1_tot, 'jumps_035': sn1_jump,
    'salt3_z049': b_fix, 'salt3_free': b_free,
    'spec_um': (lam_A/1e4).tolist(), 'spec_ab': spec_ab,
})
with open('deep_hunts/final_sncosmo_results.json', 'w') as f:
    json.dump(out, f, indent=2)
print("Updated deep_hunts/final_sncosmo_results.json cleanly!")
