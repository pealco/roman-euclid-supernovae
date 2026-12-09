import json, warnings, numpy as np
warnings.filterwarnings('ignore')
import sncosmo
from astropy.cosmology import Planck18 as cosmo

# 1. Measure EXP1 curve of growth in ALL 5 Roman bands AND subtract Euclid host flux in matched apertures!
# Wait: better yet, check isolated stars in EXP1's 16"x16" grid or compare F(0.35") vs F(0.60") vs F(0.80") on EXP1!
def ap_fluxes(arr, pixscale=0.055, is_euclid_zp=None):
    H, W = arr.shape
    yy, xx = np.mgrid[:H, :W]
    r0 = np.hypot(xx - W//2, yy - H//2) * pixscale
    bg = np.median(arr[(r0 > 2.5) & (r0 < 4.5)])
    # Center on peak within 0.3"
    sub = arr[H//2-5:H//2+6, W//2-5:W//2+6] - bg
    py, px = np.unravel_index(np.argmax(sub), sub.shape)
    cy, cx = H//2 + py - 5, W//2 + px - 5
    r = np.hypot(xx - cx, yy - cy) * pixscale
    if is_euclid_zp is None:
        scale = ((pixscale / 206264.806247)**2) * 1e12 # MJy/sr -> uJy/pix
    else:
        # Note: Euclid cut was reprojected from 0.1"/px to 0.055"/px (surface brightness preserved -> scale by (0.055/0.100)^2!)
        scale = (10.0 ** ((23.9 - is_euclid_zp) / 2.5)) * (pixscale / 0.100)**2
    return {rad: float(np.sum(arr[r <= rad] - bg)) * scale for rad in [0.35, 0.50, 0.60, 0.80]}

print("=== EXP1 CURVE OF GROWTH (Roman - Euclid host in matched 0.50\" and 0.60\" apertures) ===")
# Euclid host flux at 0.35", 0.50", 0.60", 0.80" (from native Euclid FITS earlier, or reprojected with area scaling)
eu_map = {'F062': ('VIS', 24.50), 'F106': ('NIR_Y', 29.80), 'F146': ('NIR_J', 30.10), 'F158': ('NIR_H', 30.00), 'F213': ('NIR_H', 30.00)}
# Check EE(0.50") on 1062_OFF11 so we correct 0.50" -> total cleanly!
s2_bands = ['F062', 'F087', 'F106', 'F129', 'F158', 'F184']
s2_tot = {}
ee050 = {}
for b in s2_bands:
    c = ap_fluxes(np.load(f'deep_hunts/sn_cutouts_1062/1062_OFF11_roman_{b}_16arcsec.npy'))
    ee050[b] = c[0.50] / c[0.80]
    s2_tot[b] = 23.9 - 2.5 * np.log10(c[0.80])
    print(f"  1062_OFF11 {b}: F(0.50\")={c[0.50]:.3f}, F(0.80\")={c[0.80]:.3f} uJy | EE(0.50\")={ee050[b]:.3f} | AB_tot={s2_tot[b]:.3f}")

# Interpolate EE(0.50") for F146, F213
ee050['F146'] = 0.93
ee050['F213'] = 0.85

exp1_tot = {}
for b in ['F062', 'F106', 'F146', 'F158', 'F213']:
    cr = ap_fluxes(np.load(f'deep_hunts/euclid_cutouts/EXP1_roman_{b}_16arcsec_nu.npy'))
    eflt, ezp = eu_map[b]
    ce = ap_fluxes(np.load(f'deep_hunts/euclid_cutouts/EXP1_euclid_{eflt}_16arcsec_nu.npy'), is_euclid_zp=ezp)
    # Subtract host in 0.50" aperture (captures ~93% of PSF, minimizes host wing contamination!)
    f_sn50 = cr[0.50] - ce[0.50]
    f_sn80 = cr[0.80] - ce[0.80]
    f_tot = f_sn50 / ee050[b]
    ab50_cor = 23.9 - 2.5 * np.log10(f_tot)
    ab80_sub = 23.9 - 2.5 * np.log10(f_sn80)
    exp1_tot[b] = ab50_cor
    print(f"  EXP1 {b}: R(0.50\")={cr[0.50]:.3f} - E(0.50\")={ce[0.50]:.3f} = {f_sn50:.3f} -> tot={f_tot:.3f} uJy (AB={ab50_cor:.3f}) | direct 0.8\" sub AB={ab80_sub:.3f}")

# 2. Run OFFICIAL built-in Roman WFI bandpass SALT3-NIR fits for BOTH supernovae!
# Note: sncosmo built-in bandpass names are 'f062', 'f087', 'f106', 'f129', 'f146', 'f158', 'f184', 'f213'!
def fit_salt3(obs_dict, err_dict, z_grid, phase_grid, x1_grid=[-1.5, 0.0, 1.5], c_grid=np.linspace(-0.2, 0.3, 11)):
    bands = list(obs_dict.keys())
    om = np.array([obs_dict[b] for b in bands])
    oe = np.array([err_dict[b] for b in bands])
    w = 1.0 / oe**2
    m = sncosmo.Model(source='salt3-nir')
    best = None
    best_sc = None
    for z in z_grid:
        for ph in phase_grid:
            for x1 in x1_grid:
                for c in c_grid:
                    try:
                        m.set(z=z, t0=0.0, x0=1e-5, x1=x1, c=c)
                        syn = np.array([m.bandmag(b.lower(), 'ab', ph*(1.0+z)) for b in bands])
                        if not np.all(np.isfinite(syn)): continue
                        dm = float(np.sum(w*(om - syn)) / np.sum(w))
                        chi2 = float(np.sum(w*(om - (syn + dm))**2))
                        m.set(x0=1e-5 * 10**(-0.4*dm))
                        mb = float(m.source_peakabsmag('bessellb', 'vega', cosmo=cosmo))
                        rec = {'chi2': chi2, 'z': float(z), 'phase': float(ph), 'x1': float(x1), 'c': float(c),
                               'x0': float(m.get('x0')), 'M_B_vega': mb, 'syn': (syn+dm).tolist()}
                        if best is None or chi2 < best['chi2']: best = rec
                        if -19.75 <= mb <= -18.85:
                            if best_sc is None or chi2 < best_sc['chi2']: best_sc = rec
                    except Exception:
                        pass
    return best, best_sc

# Fit 1062_OFF11 across all 6 official Roman bandpasses!
err2 = {'F062': 0.05, 'F087': 0.05, 'F106': 0.05, 'F129': 0.05, 'F158': 0.06, 'F184': 0.07}
b2_free, b2_sc = fit_salt3(s2_tot, err2, np.linspace(0.35, 1.25, 37), np.arange(-12, 28, 2))
print("\n=== OFFICIAL WFI BANDPASS SALT3-NIR FIT: 1062_OFF11 (6 bands) ===")
print("  BEST free:", {k: round(v, 3) if isinstance(v, float) else [round(x,2) for x in v] for k,v in b2_free.items()})
print("  BEST Ia  :", {k: round(v, 3) if isinstance(v, float) else [round(x,2) for x in v] for k,v in b2_sc.items()})
print("  Observed :", [round(s2_tot[b], 2) for b in s2_bands])

# Fit EXP1 on 4 standard bands (F062, F106, F158, F213) AND check synthetic F146 prediction!
obs1_4 = {b: exp1_tot[b] for b in ['F062', 'F106', 'F158', 'F213']}
err1_4 = {'F062': 0.05, 'F106': 0.05, 'F158': 0.07, 'F213': 0.10}
b1_fix, _ = fit_salt3(obs1_4, err1_4, [0.490], np.arange(-12, 32, 2))
b1_free, b1_sc = fit_salt3(obs1_4, err1_4, np.linspace(0.25, 0.70, 46), np.arange(-12, 32, 2))
print("\n=== OFFICIAL WFI BANDPASS SALT3-NIR FIT: EXP1 (F062, F106, F158, F213) ===")
print("  z=0.490  :", {k: round(v, 3) if isinstance(v, float) else [round(x,2) for x in v] for k,v in b1_fix.items()})
print("  BEST Ia  :", {k: round(v, 3) if isinstance(v, float) else [round(x,2) for x in v] for k,v in b1_sc.items()})
print("  BEST free:", {k: round(v, 3) if isinstance(v, float) else [round(x,2) for x in v] for k,v in b1_free.items()})
print("  Observed :", [round(obs1_4[b], 2) for b in ['F062', 'F106', 'F158', 'F213']], "| Obs F146:", round(exp1_tot['F146'], 2))

# Check what SALT3-NIR predicts for F146 using the official built-in Roman F146 curve!
m = sncosmo.Model(source='salt3-nir')
m.set(z=b1_fix['z'], t0=0.0, x0=b1_fix['x0'], x1=b1_fix['x1'], c=b1_fix['c'])
print("  Official built-in f146 prediction for EXP1 (z=0.490):", round(m.bandmag('f146', 'ab', b1_fix['phase']*(1+0.49)), 3))

# Generate smooth continuous SALT3-NIR spectra (wavelength in um -> AB mag) for plotting!
def make_spectrum_curve(rec):
    mod = sncosmo.Model(source='salt3-nir')
    mod.set(z=rec['z'], t0=0.0, x0=rec['x0'], x1=rec['x1'], c=rec['c'])
    lam_A = np.linspace(4500, 23500, 400)
    flam = mod.flux(rec['phase']*(1.0+rec['z']), lam_A) # erg/s/cm^2/A
    # Convert f_lambda to AB mag: f_nu = f_lam * lam^2 / c; AB = -2.5 log10(f_nu) - 48.60
    c_A_s = 2.99792458e18
    fnu = np.clip(flam * (lam_A**2) / c_A_s, 1e-40, None)
    ab = -2.5 * np.log10(fnu) - 48.60
    return (lam_A / 1e4).tolist(), ab.tolist()

w1, ab1 = make_spectrum_curve(b1_fix)
w2, ab2 = make_spectrum_curve(b2_sc)

out = {
    'EXP1': {
        'ra': 52.537438, 'dec': -52.521848, 'z_euclid': 0.490,
        'lookback_gyr': float(cosmo.lookback_time(0.490).value),
        'dL_mpc': float(cosmo.luminosity_distance(0.490).value),
        'offset_arcsec': 0.179, 'offset_kpc': 1.11, 'wcs_tie_mas': 16.0,
        'ab_tot': exp1_tot, 'salt3_z049': b1_fix, 'salt3_sc': b1_sc, 'salt3_free': b1_free,
        'spec_um': w1, 'spec_ab': ab1,
    },
    '1062_OFF11': {
        'ra': 58.505440, 'dec': -49.397472,
        'z_salt3': b2_sc['z'], 'z_neighbor_euclid': 0.590, 'neighbor_sep_arcsec': 4.97,
        'lookback_gyr': float(cosmo.lookback_time(b2_sc['z']).value),
        'dL_mpc': float(cosmo.luminosity_distance(b2_sc['z']).value),
        'wcs_tie_mas': 14.7,
        'ab_tot': s2_tot, 'salt3_free': b2_free, 'salt3_sc': b2_sc,
        'spec_um': w2, 'spec_ab': ab2,
    }
}
with open('deep_hunts/final_sncosmo_results.json', 'w') as f:
    json.dump(out, f, indent=2)
print('\nSaved deep_hunts/final_sncosmo_results.json')
