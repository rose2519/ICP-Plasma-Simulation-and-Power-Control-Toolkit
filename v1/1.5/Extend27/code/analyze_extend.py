"""TASKBOOK downstream audit for Extend27 / G0AR saved fields.

Reads saved CAS/DAT only (never monitor tails for physics).  Outputs one JSON
and radial-section CSVs.  Uses the same 2D axisymmetric cell-cut method as
v1/experiments/V1Final/post.py for stations, plus face-adjacency connectivity
for the T>=5000 K component seeded in x=84-110 mm.
"""
from pathlib import Path
import argparse, csv, json, math, re, sys
import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path[:0] = [str(REPO / 'v1/experiments/V1Final'), str(REPO / 'v1/experiments/C90/deps')]
from post import load, section
import h5py

STATIONS = [249.0, 460.0, 662.0, 811.0]
SEED_X = (84.0, 110.0)
WALL_ZONES = (18, 19)
SEGMENTS = [(84., 110.), (110., 249.), (249., 460.), (460., 662.), (662., 811.), (811., 900.)]


def parse_air_tables():
    text = (HERE / 'code/air_property_0_1atm.c').read_text(encoding='utf8')
    arrays = {}
    for name in ('air_T', 'air_cp', 'air_k'):
        m = re.search(r'static const real ' + name + r'\[AIR_N\]\s*=\s*\{(.*?)\};', text, re.S)
        vals = [float(x) for x in re.findall(r'[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?', m.group(1))]
        arrays[name] = np.array(vals)
    return arrays


AIR = parse_air_tables()


def air_props(T):
    T = np.clip(T, AIR['air_T'][0], AIR['air_T'][-1])
    return np.interp(T, AIR['air_T'], AIR['air_cp']), np.interp(T, AIR['air_T'], AIR['air_k'])


def build_adjacency(cas_path, a, b):
    n = b - a + 1
    with h5py.File(cas_path) as h:
        m = h['meshes/1']
        nfaces = int(m['faces/zoneTopology']['maxId'][:].max())
        def side(name):
            out = np.zeros(nfaces, dtype=np.int64)
            for d in m['faces/' + name].values():
                lo = int(d.attrs['minId'][0]) - 1
                out[lo:lo + len(d)] = d[:]
            return out
        c0, c1 = side('c0'), side('c1')
    mask = (c0 >= a) & (c0 <= b) & (c1 >= a) & (c1 <= b)
    i = (c0[mask] - a).astype(int); j = (c1[mask] - a).astype(int)
    adj = [[] for _ in range(n)]
    for ii, jj in zip(i, j):
        adj[ii].append(jj); adj[jj].append(ii)
    return adj, i, j


def connected_component(adj, mask, seeds):
    n = len(mask)
    seen = np.zeros(n, dtype=bool)
    stack = [int(s) for s in seeds if mask[s]]
    for s in stack:
        seen[s] = True
    while stack:
        i = stack.pop()
        for j in adj[i]:
            if mask[j] and not seen[j]:
                seen[j] = True; stack.append(j)
    return seen


def face_areas_from_poly(poly):
    # polygon vertices are in mm; area in m^2 for axisymmetric shell via Pappus-like integration
    out = []
    for p in poly:
        q = np.roll(p, -1, axis=0)
        # shoelace signed area in mm^2 and centroid r in mm -> volume? Here only fallback
        w = p[:, 0] * q[:, 1] - q[:, 0] * p[:, 1]
        out.append(abs(w.sum()) * 0.5 / 1e6)
    return np.array(out)


def wall_loss_by_segment(data):
    res = {f'{lo:g}-{hi:g}': 0.0 for lo, hi in SEGMENTS}
    for z in WALL_ZONES:
        if z not in data['zones']:
            continue
        sl = data['zones'][z]
        faces = data['faces'][z]  # (nface,2,2) in metres
        xmid = faces[:, :, 0].mean(axis=1) * 1000.0
        hf = data['flux'].get('HEAT_FLUX')
        if hf is None or sl.stop > len(hf):
            continue
        vals = hf[sl]  # W per face (already 2*pi scaled)
        for (lo, hi), key in zip(SEGMENTS, res):
            m = (xmid >= lo) & (xmid < hi)
            res[key] += float(-vals[m].sum())
    return res


def section_profile(data, x, hot_mask=None, h300=0.0):
    sec = section(data, x)
    r = sec['r']
    # exact axisymmetric band area of each cut cell from [lo,hi]
    band = np.pi * (np.maximum(sec['hi'], 0) ** 2 - np.maximum(sec['lo'], 0) ** 2) / 1e6  # m^2
    T = sec['T']; U = sec['U']; H = sec['H']
    rho = sec.get('DENSITY')
    if rho is None:
        rho = sec['P'] / (287.058 * np.maximum(T, 1.0))
    dh = H - h300
    qcell = rho * U * dh  # W/m^2
    adv = qcell * band
    pos = float(adv[U > 0].sum())
    neg = float(adv[U < 0].sum())
    net = float(adv.sum())
    pos_mass = float((rho * U * band)[U > 0].sum())
    pos_enthalpy_w = float((rho * U * H * band)[U > 0].sum())
    pos_weighted_H = pos_enthalpy_w / pos_mass if abs(pos_mass) > 1e-30 else float('nan')
    class_ = sec['ids']
    hot = T >= 5000.0
    if hot_mask is not None:
        hot = hot & hot_mask[class_]
    poshot = hot & (U > 0)
    hot_area = float(band[hot].sum())
    hot_area_pos = float(band[poshot].sum())
    hot_r = r[hot]
    hot_lo = float(sec['lo'][hot].min()) if hot.any() else float('nan')
    hot_hi = float(sec['hi'][hot].max()) if hot.any() else float('nan')
    peak_idx = int(np.argmax(np.where(hot, T, -1.0))) if hot.any() else int(np.argmax(T))
    annular = bool(hot.any() and hot_lo > 2.0 and (r[hot] < 2.0).sum() == 0)
    rc = 25.0
    m25 = (sec['hi'] <= rc + 1e-6)
    return dict(
        x_mm=float(x), area_total_m2=float(band.sum()), n_cut_cells=int(len(r)),
        r_min_mm=float(sec['lo'].min()), r_max_mm=float(sec['hi'].max()),
        signed_enthalpy_flux_W=net, positive_enthalpy_flux_W=pos, negative_enthalpy_flux_W=neg,
        positive_mass_flow_kg_s=pos_mass, positive_mass_weighted_H_J_kg=pos_weighted_H,
        hot5000_area_m2=hot_area, hot5000_area_positive_flow_m2=hot_area_pos,
        hot5000_equiv_radius_mm=float(math.sqrt(hot_area / math.pi) * 1000.0) if hot_area > 0 else 0.0,
        hot5000_inner_mm=hot_lo, hot5000_outer_mm=hot_hi, hot5000_annular=annular,
        hot5000_peak_r_mm=float(r[peak_idx]), hot5000_peak_T_K=float(T[peak_idx]),
        area_r25_m2=float(band[m25].sum()),
        hot5000_area_r25_m2=float(band[m25 & hot].sum()),
        T_near_axis_K=float(T[0]), ux_near_axis_m_s=float(U[0]), H_near_axis_J_kg=float(H[0]),
        profile=dict(r_mm=[float(v) for v in r], lo_mm=[float(v) for v in sec['lo']],
                     hi_mm=[float(v) for v in sec['hi']], T_K=[float(v) for v in T],
                     ux_m_s=[float(v) for v in U], H_J_kg=[float(v) for v in H],
                     rho_kg_m3=[float(v) for v in rho], area_m2=[float(v) for v in band],
                     hot5000=[bool(v) for v in hot], ux_positive=[bool(v) for v in (U > 0)])
    )


def conduction_at_section(data, xy_mm, x, sec_ids, sec_band, adj, temp_grad_x, k_lam):
    # cell-cut integral of -k dT/dx across the plane using cut-cell band weights
    vals = -k_lam[sec_ids] * temp_grad_x[sec_ids] * sec_band
    return float(vals.sum())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--stem', required=True, help='saved stem without .cas.h5/.dat.h5')
    ap.add_argument('--baseline', default=str(REPO / 'v1/FINAL/01_Q01_Prescribed_Stable/Q01_Prescribed_Coarse'))
    ap.add_argument('--out', default=None)
    ap.add_argument('--h300', type=float, default=None)
    args = ap.parse_args()
    stem = Path(args.stem); base_stem = Path(args.baseline)
    outdir = Path(args.out) if args.out else stem.parent / 'analysis'
    outdir.mkdir(parents=True, exist_ok=True)

    d = load(stem, stem.parent.name)
    base = load(base_stem, base_stem.parent.name)
    xy = d['xy']; T = d['field']['T']; f = d['field']; u = f['UDM_I']
    a, b = 3762, 12222
    # baseline h300: mean H of baseline cells at exactly 300 K (Tied to this table/case)
    if args.h300 is not None:
        h300 = args.h300
    else:
        bT = base['field']['T']; bH = base['field']['H']
        m = np.abs(bT - 300.0) < 0.05
        h300 = float(bH[m].mean()) if m.any() else float(bH[np.argmin(np.abs(bT - 300.0))])
    adj, fi, fj = build_adjacency(Path(str(stem) + '.cas.h5'), a, b)

    # connected hot components seeded in 84-110 mm
    seed = (xy[:, 0] >= SEED_X[0]) & (xy[:, 0] <= SEED_X[1])
    hot_comp = {}
    for thr in (4500.0, 5000.0, 5500.0):
        mask = T >= thr
        seeds = np.where(seed & mask)[0]
        seen = connected_component(adj, mask, seeds)
        xs = xy[seen, 0]
        hot_comp[str(int(thr))] = dict(
            threshold_K=thr, cells=int(seen.sum()),
            contains_seed_cells=int(len(seeds)),
            L_mm=float(xs.max()) if len(xs) else 0.0,
            xmin_mm=float(xs.min()) if len(xs) else 0.0,
            reaches_249=bool(len(xs) and xs.max() >= 249.0),
            reaches_460=bool(len(xs) and xs.max() >= 460.0),
            reaches_662=bool(len(xs) and xs.max() >= 662.0),
            reaches_811=bool(len(xs) and xs.max() >= 811.0),
            # report isolated hot cells elsewhere for exclusion transparency
            isolated_cells=int((mask & ~seen).sum()),
            isolated_L_mm=float(xy[mask & ~seen, 0].max()) if (mask & ~seen).any() else 0.0,
        )
    hot5000_mask = connected_component(adj, T >= 5000.0, np.where(seed & (T >= 5000.0))[0])

    # axial temperature gradient via internal fluid faces (least squares per cell)
    num = np.zeros(len(T)); den = np.zeros(len(T))
    dxij = xy[fi, 0] - xy[fj, 0]
    ok = np.abs(dxij) > 1e-9
    for i, j, dx, good in zip(fi, fj, dxij, ok):
        if not good:
            continue
        dT = T[j] - T[i]
        num[i] += dT * (-dx); den[i] += dx * dx
        num[j] += -dT * (dx); den[j] += dx * dx
    gradx = np.divide(num, den, out=np.zeros_like(num), where=den > 0)
    cp, k_lam = air_props(T)

    secs = {}
    profiles = {}
    for x in [84.0, 110.0] + STATIONS:
        s = section_profile(d, x, hot5000_mask, h300)
        sec_ids = section(d, x)['ids']
        # recompute band for conduction from returned profile arrays
        band = np.array(s['profile']['area_m2'])
        secs[f'{x:g}'] = {k: v for k, v in s.items() if k != 'profile'}
        secs[f'{x:g}']['conduction_est_W'] = conduction_at_section(d, xy, x, sec_ids, band, adj, gradx, k_lam)
        secs[f'{x:g}']['turbulent_diffusion_W'] = 0.0  # laminar Q01/G0AR branch
        secs[f'{x:g}']['turbulent_diffusion_note'] = 'zero: laminar closure; laminar conduction estimated separately'
        # write radial profile csv
        p = s['profile']
        with (outdir / f'profile_x{x:g}mm.csv').open('w', newline='', encoding='utf-8-sig') as fh:
            cols = ['r_mm', 'lo_mm', 'hi_mm', 'T_K', 'ux_m_s', 'H_J_kg', 'rho_kg_m3', 'area_m2', 'hot5000', 'ux_positive']
            w = csv.writer(fh); w.writerow(cols)
            for row in zip(*[p[c] for c in cols]):
                w.writerow(row)

    wall = wall_loss_by_segment(d)
    base_wall = wall_loss_by_segment(base)

    # segment energy ledger at downstream sections: upstream anchor x=110, then 249/460/662/811
    anchors = [110.0, 249.0, 460.0, 662.0, 811.0]
    ledger = []
    dv = d['dv']
    for prev, cur in zip(anchors[:-1], anchors[1:]):
        slab = (xy[:, 0] >= prev) & (xy[:, 0] < cur)
        src = float(np.sum(dv[slab] * u[slab, 20]))
        wall_seg = 0.0
        for (lo, hi), val in zip(SEGMENTS, wall.values()):
            # match segment wholly inside [prev,cur)
            if lo >= prev - 1e-6 and hi <= cur + 1e-6:
                wall_seg += val
        adv_prev = secs[f'{prev:g}']['signed_enthalpy_flux_W']
        adv_cur = secs[f'{cur:g}']['signed_enthalpy_flux_W']
        cond_prev = secs[f'{prev:g}']['conduction_est_W']; cond_cur = secs[f'{cur:g}']['conduction_est_W']
        # advective + conductive net flux out of slab; source in; wall loss out
        net_out_change = (adv_cur + cond_cur) - (adv_prev + cond_prev)
        residual = net_out_change + wall_seg - src
        ledger.append(dict(x_from_mm=prev, x_to_mm=cur, source_W=src, wall_loss_W=wall_seg,
                           adv_in_W=adv_prev, adv_out_W=adv_cur,
                           conduction_in_W=cond_prev, conduction_out_W=cond_cur,
                           residual_W=residual,
                           relative_to_source_pct=float(100.0 * residual / src) if abs(src) > 1 else None))

    # TASKBOOK downstream comparison at 662 mm (five experimental radii + error bars)
    ref = np.genfromtxt(REPO / 'v1/experiments/Paper14/fujita2008_fig11_air_temperature.csv',
                        delimiter=',', names=True, encoding='utf-8-sig')
    def five_point(data):
        sec = section(data, 662.0)
        sample = np.interp(ref['r_mm'], sec['r'], sec['T'])
        bias = sample - ref['temperature_K']
        inbar = ((sample >= ref['bar_low_K']) & (sample <= ref['bar_high_K']))
        return dict(radii_mm=[float(v) for v in ref['r_mm']],
                    T_model_K=[float(v) for v in sample],
                    T_exp_K=[float(v) for v in ref['temperature_K']],
                    bar_low_K=[float(v) for v in ref['bar_low_K']],
                    bar_high_K=[float(v) for v in ref['bar_high_K']],
                    bias_K=[float(v) for v in bias],
                    RMSE5_K=float(np.sqrt(np.mean(bias ** 2))),
                    mean_bias5_K=float(bias.mean()), in_bar_count=int(inbar.sum()),
                    T_at_r3mm_K=float(np.interp(3.0, sec['r'], sec['T'])))
    cmp662 = five_point(d); cmp662_base = five_point(base)

    # same-grid G0AR baselines for width/flux/temperature
    base_secs = {}
    for x in [249.0, 460.0, 662.0, 811.0]:
        s = section_profile(base, x, None, h300)
        base_secs[f'{x:g}'] = {k: v for k, v in s.items() if k != 'profile'}
    acceptance = {}
    for x in [249.0, 460.0, 662.0, 811.0]:
        cs = secs[f'{x:g}']; bs = base_secs[f'{x:g}']
        def ret(c, r):
            if abs(r) < 1e-9:
                return dict(ratio=None, rel_change=float(c - r), pass_=bool(c >= 0))
            return dict(ratio=float(c / r), rel_change=float((c - r) / abs(r)),
                        pass_=bool(c >= 0.9 * r if r > 0 else True))
        tnear_base = bs['T_near_axis_K']
        acceptance[f'{x:g}'] = dict(
            hot5000_equiv_radius=ret(cs['hot5000_equiv_radius_mm'], bs['hot5000_equiv_radius_mm']),
            positive_enthalpy_flux=ret(cs['positive_enthalpy_flux_W'], bs['positive_enthalpy_flux_W']),
            T_near_axis_rel_dev_pct=float(100.0 * (cs['T_near_axis_K'] - tnear_base) / tnear_base),
            T_near_axis_pass=bool(abs(cs['T_near_axis_K'] - tnear_base) / tnear_base <= 0.05),
        )

    # RF/source diagnostics from saved UDM fields
    src = dict(
        P7_raw_from_UDM7_W=float(np.sum(dv * u[:, 7])),
        P20_applied_from_UDM20_W=float(np.sum(dv * u[:, 20])),
        raw_heat_max_W_m3=float(u[:, 7].max()), applied_heat_max_W_m3=float(u[:, 20].max()),
        raw_q_centroid_x_mm=float(np.sum(dv * u[:, 7] * xy[:, 0]) / max(np.sum(dv * u[:, 7]), 1e-30)),
        raw_q_centroid_r_mm=float(np.sum(dv * u[:, 7] * xy[:, 1]) / max(np.sum(dv * u[:, 7]), 1e-30)),
        applied_q_centroid_x_mm=float(np.sum(dv * u[:, 20] * xy[:, 0]) / max(np.sum(dv * u[:, 20]), 1e-30)),
        applied_q_centroid_r_mm=float(np.sum(dv * u[:, 20] * xy[:, 1]) / max(np.sum(dv * u[:, 20]), 1e-30)),
        raw_Fx_integral_N=float(np.sum(dv * u[:, 22])) if u.shape[1] > 22 else None,
        raw_Fr_integral_N=float(np.sum(dv * u[:, 21])) if u.shape[1] > 21 else None,
        applied_Fx_integral_N=float(np.sum(dv * u[:, 9])),
        applied_Fr_integral_N=float(np.sum(dv * u[:, 8])),
        raw_Fx_max=float(u[:, 22].max()) if u.shape[1] > 22 else None,
        raw_Fx_min=float(u[:, 22].min()) if u.shape[1] > 22 else None,
        raw_Fr_max=float(u[:, 21].max()) if u.shape[1] > 21 else None,
        raw_Fr_min=float(u[:, 21].min()) if u.shape[1] > 21 else None,
        lorentz_work_W=float(np.sum(dv * (u[:, 9] * f['U'] + u[:, 8] * f['V']))),
        conductivity_max_S_m=float(u[:, 0].max()),
        K_from_field_max_AMP2=None,
    )
    if 'UDM' in u.shape:
        src['K_from_field_max_AMP2'] = float(u[:, 5].max())

    # native pressure/mass/energy report if present
    native = {}
    txt = Path(str(stem) + '.txt')
    if txt.exists():
        text = txt.read_text(encoding='utf8', errors='ignore')
        nets = re.findall(r'^\s*Net\s+(\S+)', text, re.M)
        if len(nets) >= 2:
            native['native_heat_gap_W'] = float(nets[0]); native['native_mass_gap_kg_s'] = float(nets[1])
        for key, pat in [('User Energy Source', r'User Energy Source\s+(\S+)'),
                         ('wall_interface-shadow', r'wall_interface-shadow\s+(\S+)'),
                         ('outlet_heat', r'^\s*outlet\s+(\S+)')]:
            mm = re.search(pat, text, re.M)
            if mm:
                try: native[key] = float(mm.group(1))
                except ValueError: pass

    result = dict(
        stem=str(stem), baseline=str(base_stem), h300_J_kg=h300,
        mesh=dict(fluid_cells=int(len(T)), h5_fluid_global_min=a, h5_fluid_global_max=b),
        hot_connectivity=hot_comp,
        stations=secs, baseline_stations=base_secs,
        wall_loss_by_segment_W=wall, baseline_wall_loss_by_segment_W=base_wall,
        segment_energy_ledger=ledger,
        comparison_662=cmp662, baseline_comparison_662=cmp662_base,
        acceptance_vs_G0AR=acceptance, source_force=src, native=native,
    )
    outp = outdir / 'analysis.json'
    outp.write_text(json.dumps(result, indent=2, ensure_ascii=False), encoding='utf8')
    print(json.dumps({k: result[k] for k in ('hot_connectivity', 'comparison_662', 'acceptance_vs_G0AR', 'source_force', 'native')}, indent=2, ensure_ascii=False))
    print('saved', outp)

if __name__ == '__main__':
    main()