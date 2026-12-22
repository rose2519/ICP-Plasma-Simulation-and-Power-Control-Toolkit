"""Build TASKBOOK publication figures and paired-field hash manifest for Extend27.
All physics values come from saved CAS/DAT fields via V1Final/post.load;
monitor histories are only used for convergence/failure records.
"""
from pathlib import Path
import csv, hashlib, json, sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
from matplotlib.colors import Normalize, LogNorm, SymLogNorm, TwoSlopeNorm
import matplotlib.tri as mtri

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path[:0] = [str(REPO / 'v1/experiments/V1Final')]
from post import load  # noqa: E402

OUT = HERE / 'REPORT'
FIG = OUT / 'figures'
OUT.mkdir(parents=True, exist_ok=True)
FIG.mkdir(parents=True, exist_ok=True)
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 10,
                     'axes.spines.top': False, 'axes.spines.right': False,
                     'savefig.dpi': 160})

CASES = [
    ('G0AR', REPO / 'v1/experiments/V1Final/G0AR/step5000'),
    ('R0', HERE / 'R0PrescribedDiag/final'),
    ('R1', HERE / 'R1FrozenHeat/final'),
    ('R2Stabilized5000', HERE / 'R2Stabilized5000/final'),
    ('R3LiveCoupled', HERE / 'R3LiveCoupled/final'),
]
_cache = {}
def get(name):
    if name not in _cache:
        stem = dict(CASES)[name]
        _cache[name] = load(stem)
    return _cache[name]

DIRNAME = {'R0': 'R0PrescribedDiag', 'R1': 'R1FrozenHeat'}
def adir(name):
    return HERE / DIRNAME.get(name, name)

def analysis(name):
    if name == 'G0AR':
        p = HERE / 'baseline_G0AR' / 'analysis.json'
    elif name == 'R1FrozenHeat':
        p = HERE / 'R1FrozenHeat' / 'analysis' / 'analysis.json'
    else:
        p = adir(name) / 'analysis' / 'analysis.json'
    return json.loads(p.read_text(encoding='utf8'))

def draw_field(ax, d, values, norm, cmap, title='', zoom=None, cbar=True, fig=None):
    pc = PolyCollection(d['poly'], array=np.asarray(values), cmap=cmap, norm=norm,
                        edgecolors='none', linewidths=0.0)
    ax.add_collection(pc)
    if zoom is None:
        ax.set_xlim(0, 820); ax.set_ylim(0, 380)
    else:
        ax.set_xlim(*zoom[0]); ax.set_ylim(*zoom[1])
    ax.set_aspect('equal')
    ax.set_xlabel('x (mm)'); ax.set_ylabel('r (mm)'); ax.set_title(title, fontsize=10)
    if cbar and fig is not None:
        return fig.colorbar(pc, ax=ax, pad=0.02, fraction=0.045)
    return pc

# 1. same-scale full domain temperature + torch zoom isotherms
fig, axes = plt.subplots(2, 2, figsize=(13, 7.2), constrained_layout=True)
normT = Normalize(300, 12000)
for ax, name in zip(axes.ravel(), ['G0AR', 'R1', 'R2Stabilized5000', 'R3LiveCoupled']):
    d = get(name)
    cb = draw_field(ax, d, d['field']['T'], normT, 'inferno', f'{name}: T (same scale)', fig=fig)
    cb.set_label('T (K)')
fig.suptitle('Extend27 27 kW single-temperature LTE / laminar: temperature fields (same colour scale)', fontsize=12)
fig.savefig(FIG / 'fig1_temperature_full_same_scale.png'); plt.close(fig)

fig, axes = plt.subplots(2, 2, figsize=(12, 7.0), constrained_layout=True)
for ax, name in zip(axes.ravel(), ['G0AR', 'R1', 'R2Stabilized5000', 'R3LiveCoupled']):
    d = get(name)
    cb = draw_field(ax, d, d['field']['T'], normT, 'inferno', f'{name}: torch isotherms', zoom=((40, 180), (0, 75)), fig=fig)
    T = d['field']['T']; xy = d['xy']
    tri = mtri.Triangulation(xy[:, 0], xy[:, 1])
    cs = ax.tricontour(tri, T, levels=[3000, 5000, 7000, 9000, 10000], colors='cyan', linewidths=0.8)
    ax.clabel(cs, inline=True, fontsize=6, fmt='%d')
    cb.set_label('T (K)')
fig.suptitle('Torch-region T with 3000/5000/7000/9000/10000 K isotherms', fontsize=12)
fig.savefig(FIG / 'fig2_torch_zoom_isotherms.png'); plt.close(fig)

# 2. axial near-axis T and radial profiles
fig, axes = plt.subplots(1, 2, figsize=(13, 4.6), constrained_layout=True)
colors = {'G0AR': '#333333', 'R0': '#999999', 'R1': '#126782', 'R2Stabilized5000': '#d46b35', 'R3LiveCoupled': '#4b9563', 'R3RF1': '#7851a9'}
for name in ['G0AR', 'R1', 'R2Stabilized5000', 'R3LiveCoupled', 'R3RF1']:
    if name == 'R3RF1':
        p = HERE / 'R3RF1' / 'analysis' / 'analysis.json'
        if not p.exists():
            continue
    d = get(name) if name != 'R3RF1' else load(HERE / 'R3RF1/final')
    xy = d['xy']; T = d['field']['T']
    m = xy[:, 1] < 4.0
    xbins = np.arange(0, 825, 5)
    xc, ym = [], []
    for lo in xbins[:-1]:
        mm = m & (xy[:, 0] >= lo) & (xy[:, 0] < lo + 5)
        if mm.any():
            xc.append(lo + 2.5); ym.append(T[mm].mean())
    axes[0].plot(xc, ym, label=name, color=colors[name], lw=1.8)
axes[0].axhline(5000, color='k', ls='--', lw=0.8); axes[0].set_xlabel('x (mm)'); axes[0].set_ylabel('near-axis T (K, r<4 mm)')
axes[0].set_title('Axial near-axis temperature'); axes[0].legend(fontsize=8); axes[0].grid(alpha=0.25)

for name in ['G0AR', 'R1', 'R2Stabilized5000', 'R3LiveCoupled', 'R3RF1']:
    if name == 'R3RF1':
        p = HERE / 'R3RF1' / 'analysis' / 'profile_x662mm.csv'
        if not p.exists():
            continue
    else:
        p = (HERE / 'baseline_G0AR' / 'profile_x662mm.csv') if name == 'G0AR' else adir(name) / 'analysis' / 'profile_x662mm.csv'
    rows = list(csv.DictReader(p.open(encoding='utf-8-sig')))
    axes[1].plot([float(r['r_mm']) for r in rows], [float(r['T_K']) for r in rows], label=name, color=colors[name], lw=1.8)
# experimental points
exp = REPO / 'v1/experiments/Paper14/fujita2008_fig11_air_temperature.csv'
if exp.exists():
    er = list(csv.DictReader(exp.open(encoding='utf-8-sig')))
    rr = [float(r['r_mm']) for r in er]; tt = [float(r['temperature_K']) for r in er]
    lo = [float(r['temperature_K']) - float(r['bar_low_K']) for r in er]
    hi = [float(r['bar_high_K']) - float(r['temperature_K']) for r in er]
    axes[1].errorbar(rr, tt, yerr=[lo, hi], fmt='o', color='k', ms=4, capsize=2, label='Fujita 2008 exp')
axes[1].set_xlabel('r (mm)'); axes[1].set_ylabel('T (K) at x = 662 mm'); axes[1].set_title('662 mm radial temperature profile')
axes[1].legend(fontsize=8); axes[1].grid(alpha=0.25)
fig.savefig(FIG / 'fig3_axial_radial_curves.png'); plt.close(fig)

# extra radial stations 249/460/811
fig, axes = plt.subplots(1, 3, figsize=(14, 4.2), constrained_layout=True)
for ax, x in zip(axes, [249, 460, 811]):
    for name in ['G0AR', 'R1', 'R2Stabilized5000', 'R3LiveCoupled']:
        p = (HERE / 'baseline_G0AR' / f'profile_x{x}mm.csv') if name == 'G0AR' else adir(name) / 'analysis' / f'profile_x{x}mm.csv'
        rows = list(csv.DictReader(p.open(encoding='utf-8-sig')))
        ax.plot([float(r['r_mm']) for r in rows], [float(r['T_K']) for r in rows], label=name, color=colors[name], lw=1.6)
    ax.axhline(5000, color='k', ls='--', lw=0.7); ax.set_title(f'x = {x} mm'); ax.set_xlabel('r (mm)'); ax.set_ylabel('T (K)'); ax.grid(alpha=0.25); ax.legend(fontsize=7)
fig.savefig(FIG / 'fig3b_radial_profiles_stations.png'); plt.close(fig)

# 3. segment heat ledger / wall loss
names = ['G0AR', 'R0', 'R1', 'R2Stabilized5000', 'R3LiveCoupled', 'R3RF1']
segs = ['84-110', '110-249', '249-460']
fig, axes = plt.subplots(1, 2, figsize=(12, 4.3), constrained_layout=True)
wall = {n: analysis(n)['wall_loss_by_segment_W'] for n in names}
x = np.arange(len(names)); w = 0.25
for i, s in enumerate(segs):
    axes[0].bar(x + (i - 1) * w, [wall[n].get(s, 0) for n in names], w, label=f'{s} mm')
axes[0].set_xticks(x); axes[0].set_xticklabels(names, rotation=25, ha='right', fontsize=8)
axes[0].set_ylabel('wall heat loss (W)'); axes[0].set_title('Wall loss by axial segment'); axes[0].legend(fontsize=8); axes[0].set_yscale('log'); axes[0].grid(axis='y', alpha=0.25)

for n in names:
    d = analysis(n)
    led = d['segment_energy_ledger']
    adv = [r['adv_out_W'] / 1000.0 for r in led if r['x_from_mm'] >= 110 and r['x_from_mm'] <= 662]
    axes[1].plot([r['x_to_mm'] for r in led if r['x_from_mm'] >= 110 and r['x_from_mm'] <= 662], adv, 'o-', label=n, ms=4)
axes[1].set_xlabel('x at downstream face of segment (mm)'); axes[1].set_ylabel('positive axial enthalpy flow (kW)')
axes[1].set_title('Segmented positive-enthalpy flow'); axes[1].legend(fontsize=8); axes[1].grid(alpha=0.25)
fig.savefig(FIG / 'fig4_segment_heat_ledger.png'); plt.close(fig)

# 4. RF / force UDM maps (R3 live)
d = get('R3LiveCoupled'); U = d['field']['UDM_I']
fig, axes = plt.subplots(2, 3, figsize=(15, 7.4), constrained_layout=True)
specs = [
    ('UDM20 applied Joule heat (W/m3)', U[:, 20], SymLogNorm(linthresh=1e5, vmin=1e4, vmax=1e9), 'inferno'),
    ('UDM7 raw RF Joule heat (W/m3)', U[:, 7], SymLogNorm(linthresh=1e5, vmin=1e4, vmax=1e9), 'inferno'),
    ('UDM0 electrical conductivity (S/m)', U[:, 0], LogNorm(vmin=1, vmax=5000), 'viridis'),
    ('UDM9 applied axial body force (N/m3)', U[:, 9], SymLogNorm(linthresh=10, vmin=-5e3, vmax=5e3), 'coolwarm'),
    ('UDM8 applied radial body force (N/m3)', U[:, 8], SymLogNorm(linthresh=10, vmin=-8e3, vmax=8e3), 'coolwarm'),
    ('UDM21 raw radial force (N/m3)', U[:, 21], SymLogNorm(linthresh=10, vmin=-8e3, vmax=8e3), 'coolwarm'),
]
for ax, (title, val, norm, cmap) in zip(axes.ravel(), specs):
    pc = draw_field(ax, d, val, norm, cmap, title, zoom=((40, 180), (0, 85)), cbar=False, fig=fig)
    cb = fig.colorbar(pc, ax=ax, pad=0.02, fraction=0.045); cb.ax.tick_params(labelsize=7)
fig.suptitle('R3LiveCoupled: applied/raw RF Joule source, sigma(T), Lorentz body-force UDM fields (torch zoom)', fontsize=12)
fig.savefig(FIG / 'fig5_rf_force_udm_maps.png'); plt.close(fig)

# 5. convergence / failure histories
runs = [('R2FrozenForce', '#d62728'), ('R3LiveCoupled', '#126782'), ('R3Omega02', '#7851a9'),
        ('R3FixedI', '#4b9563'), ('R3RF1', '#d09a22')]
fig, axes = plt.subplots(3, 1, figsize=(12, 8.2), sharex=True, constrained_layout=True)
for name, c in runs:
    f = HERE / name / 'c90.csv'
    if not f.exists():
        continue
    h = np.genfromtxt(f, delimiter=',', names=True)
    s = h['step']; m = s > s.max() - 1500
    axes[0].plot(s[m], h['I_A'][m], label=name, color=c, lw=1.0, alpha=0.85)
    axes[1].plot(s[m], h['Umax_ms'][m], color=c, lw=1.0, alpha=0.85)
    axes[2].plot(s[m], h['Hout_pos_W'][m], color=c, lw=1.0, alpha=0.85)
for ax, lab in zip(axes, ['coil current I (A)', 'Umax (m/s)', 'outlet positive enthalpy flow (W)']):
    ax.set_ylabel(lab); ax.grid(alpha=0.25)
axes[0].legend(fontsize=8, ncol=3); axes[2].set_xlabel('steady iteration step (tail 1500 steps)')
fig.suptitle('Convergence and failure record: persistent live-coupling oscillation', fontsize=12)
fig.savefig(FIG / 'fig6_convergence_failures.png'); plt.close(fig)

# 6. quantitative criterion status for last 1000 steps
fig, axes = plt.subplots(1, 2, figsize=(13, 4.5), constrained_layout=True)
rows = []
for name in ['R1FrozenHeat', 'R2Stabilized5000', 'R3LiveCoupled', 'R3RF1']:
    f = HERE / name / 'c90.csv'
    if not f.exists():
        continue
    h = np.genfromtxt(f, delimiter=',', names=True); s = h['step']
    m = s > s.max() - 1000
    def span(v):
        v = v[m]; return 100 * (v.max() - v.min()) / max(abs(v.mean()), 1e-30)
    da = analysis(name if name != 'R1FrozenHeat' else 'R1')
    rows.append(dict(case=name, I_span_pct=span(h['I_A']), Tmax_span_pct=span(h['Tmax_K']),
                     Umax_span_pct=span(h['Umax_ms']), Hout_span_pct=span(h['Hout_pos_W']),
                     native_heat_gap_W=abs(da['native']['native_heat_gap_W']),
                     native_mass_gap_kg_s=abs(da['native']['native_mass_gap_kg_s'])))
cases = [r['case'] for r in rows]; xx = np.arange(len(cases)); w = 0.16
metrics = [('I span / 0.5%', 'I_span_pct', 0.5), ('Tmax span / 0.5%', 'Tmax_span_pct', 0.5),
           ('Umax span / 0.5%', 'Umax_span_pct', 0.5), ('Hout span / 0.5%', 'Hout_span_pct', 0.5)]
for i, (lab, key, thr) in enumerate(metrics):
    axes[0].bar(xx + (i - 1.5) * w, [r[key] / thr for r in rows], w, label=lab.split(' /')[0])
axes[0].axhline(1, color='k', ls='--', lw=0.9); axes[0].set_yscale('log'); axes[0].set_ylabel('value / TASKBOOK threshold')
axes[0].set_xticks(xx); axes[0].set_xticklabels(cases, rotation=20, ha='right', fontsize=8); axes[0].legend(fontsize=7); axes[0].set_title('Last-1000-step relative span (1 = threshold)')
axes[1].bar(xx - 0.18, [r['native_heat_gap_W'] / 135.0 for r in rows], 0.36, label='native heat gap / 135 W')
axes[1].bar(xx + 0.18, [r['native_mass_gap_kg_s'] / 1.8e-7 for r in rows], 0.36, label='native mass gap / 1.8e-7 kg/s')
axes[1].axhline(1, color='k', ls='--', lw=0.9); axes[1].set_yscale('log'); axes[1].set_ylabel('value / TASKBOOK threshold')
axes[1].set_xticks(xx); axes[1].set_xticklabels(cases, rotation=20, ha='right', fontsize=8); axes[1].legend(fontsize=7); axes[1].set_title('Native conservation gap (1 = threshold)')
fig.savefig(FIG / 'fig7_acceptance_status.png'); plt.close(fig)
(OUT / 'criterion_status.json').write_text(json.dumps(rows, indent=2), encoding='utf8')

# 7. paired-field hash manifest
hash_rows = []
def sha(p):
    h = hashlib.sha256()
    with open(p, 'rb') as f:
        for b in iter(lambda: f.read(1 << 20), b''):
            h.update(b)
    return h.hexdigest()
for name, stem in CASES + [('R3RF1', HERE / 'R3RF1/final'), ('R1Restart5000', HERE / 'R1Restart5000/final')]:
    for ext in ('.cas.h5', '.dat.h5'):
        p = Path(str(stem) + ext)
        if p.exists():
            try:
                rel = str(p.relative_to(HERE))
            except ValueError:
                rel = str(p)
            row = dict(case=name, role='paired_final', file=rel, bytes=p.stat().st_size, sha256=sha(p))
            mp = p.parent / 'manifest.json'
            if mp.exists():
                mj = json.loads(mp.read_text(encoding='utf8'))
                row['source_main_udf_sha'] = mj.get('sources', {}).get('main_udf.c', '')
                row['source_air_sha'] = mj.get('sources', {}).get('air_property_0_1atm.c', '')
                row['completed_steps'] = mj.get('completed_steps', '')
            hash_rows.append(row)
with (OUT / 'PAIRED_FIELD_HASHES.csv').open('w', newline='', encoding='utf-8-sig') as f:
    w = csv.DictWriter(f, fieldnames=list(hash_rows[0])); w.writeheader(); w.writerows(hash_rows)
print('DONE figures + hashes', len(hash_rows))
