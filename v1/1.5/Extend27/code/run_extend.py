"""Run one Extend27 controlled RF re-entry case from a fingerprinted parent field.
All runs use one Fluent 2024 R2 compute process in a fresh ASCII directory.
"""
from pathlib import Path
import argparse, csv, hashlib, json, math, os, re, shutil, sys, time, traceback
import ansys.fluent.core as pf

DEFAULT_EXE = r'D:\Program Files\ANSYS Inc242\v242_plain\fluent\ntbin\win64\fluent.exe'
ROOT = Path(__file__).resolve().parents[3]
EXPHERE = ROOT / 'v1/experiments/Extend27'

def sha(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for b in iter(lambda: f.read(1 << 20), b''):
            h.update(b)
    return h.hexdigest()

def parse_schedule(text):
    phases = []
    for item in text.split(';'):
        item = item.strip()
        if not item:
            continue
        vals = [float(x) for x in item.split(':')]
        if len(vals) == 4:
            vals.append(5000.0)
        if len(vals) != 5:
            raise ValueError('bad phase ' + item)
        lam, fl, fbh, fbf, steps = vals
        steps = int(round(steps))
        if steps % 20 != 0 or steps <= 0:
            raise ValueError('phase steps must be positive multiples of 20')
        phases.append(dict(lambda_=lam, force_lambda=fl, fb_heat=fbh, fb_force=fbf, steps=steps))
    if not phases:
        raise ValueError('empty schedule')
    return phases

def write_control(work, cfg):
    keys = ['mode', 'lambda', 'force_lambda', 'fb_heat', 'fb_force', 'power',
            'current_set', 'fixed_current', 'diag_rf', 'rf_every', 'load_frozen',
            'save_frozen', 'check_mesh', 'dump_mesh', 'current_warn', 'current_pause',
            'current_hard', 'force_x_scale', 'force_r_scale', 'frozen_file', 'frozen_meta']
    text = ''.join(f'{k} {cfg[k]}\n' for k in keys)
    tmp = work / 'control.tmp'
    tgt = work / 'control.txt'
    tmp.write_text(text, encoding='ascii')
    for i in range(30):
        try:
            os.replace(tmp, tgt)
            return
        except PermissionError:
            time.sleep(0.05)
    tgt.write_text(text, encoding='ascii')

def parse_balance(text):
    nets = re.findall(r'^\s*Net\s+(\S+)', text, re.M)
    ues = re.search(r'User Energy Source\s+(\S+)', text)
    out = {}
    if len(nets) >= 1:
        try:
            out['native_heat_gap_W'] = float(nets[0])
        except ValueError:
            pass
    if len(nets) >= 2:
        try:
            out['native_mass_gap_kg_s'] = float(nets[1])
        except ValueError:
            pass
    if ues:
        try:
            out['user_energy_source_W'] = float(ues.group(1))
        except ValueError:
            pass
    return out

def save_report(solver, work, stem, append=True):
    chunks = []
    for query in ('heat-transfer no inlet wall_0 outlet wall_interface-shadow interior-zone_air-zone_plasma-shadow () no',
                  'mass-flow no inlet wall_0 outlet () no'):
        try:
            r = solver.scheme.exec(('(ti-menu-load-string "/report/fluxes/' + query + '")',))
            chunks.append(str(r))
        except Exception as e:
            chunks.append('\nREPORT_ERROR ' + repr(e) + '\n')
    text = '\n'.join(chunks)
    (work / (stem + '.txt')).write_text(text, encoding='utf8')
    if append:
        rec = dict(timestamp=time.strftime('%Y-%m-%d %H:%M:%S'), stem=stem, **parse_balance(text))
        with (work / 'balances.jsonl').open('a', encoding='utf8') as f:
            f.write(json.dumps(rec, ensure_ascii=False) + '\n')
    return text

def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--label', required=True)
    ap.add_argument('--parent', required=True, help='parent prefix without .cas.h5/.dat.h5')
    ap.add_argument('--source', default=str(EXPHERE / 'code'))
    ap.add_argument('--work-root', default=str(EXPHERE))
    ap.add_argument('--mode', type=int, default=0)
    ap.add_argument('--power', type=float, default=27000.0)
    ap.add_argument('--schedule', default='0:0:0:0:5000',
                    help='semicolon list of lambda:force_lambda:fb_heat:fb_force:steps')
    ap.add_argument('--steps', type=int, default=None, help='only if no schedule override')
    ap.add_argument('--diag-rf', type=int, default=1)
    ap.add_argument('--rf-every', type=int, default=8)
    ap.add_argument('--fixed-current', type=int, default=0)
    ap.add_argument('--current-set', type=float, default=0.0)
    ap.add_argument('--current-warn', type=float, default=700.0)
    ap.add_argument('--current-pause', type=float, default=800.0)
    ap.add_argument('--current-hard', type=float, default=4000.0)
    ap.add_argument('--load-frozen', type=int, default=0)
    ap.add_argument('--frozen-file', default='frozen_rf.csv')
    ap.add_argument('--frozen-meta', default='frozen_meta.txt')
    ap.add_argument('--save-frozen', type=int, default=0)
    ap.add_argument('--check-mesh', type=int, default=1)
    ap.add_argument('--dump-mesh', type=int, default=0)
    ap.add_argument('--mesh-manifest', default=str(EXPHERE / 'mesh_manifest.csv'))
    ap.add_argument('--force-x-scale', type=float, default=1.0)
    ap.add_argument('--force-r-scale', type=float, default=1.0)
    ap.add_argument('--flow-courant', type=float, default=None)
    ap.add_argument('--pv-pressure-urf', type=float, default=None)
    ap.add_argument('--pv-momentum-urf', type=float, default=None)
    ap.add_argument('--temperature-urf', type=float, default=None)
    ap.add_argument('--body-force-urf', type=float, default=None)
    ap.add_argument('--live-omega', type=float, default=1.0)
    ap.add_argument('--report-every', type=int, default=200)
    ap.add_argument('--save-every', type=int, default=1000)
    ap.add_argument('--parent-cas-sha', default=None)
    ap.add_argument('--parent-dat-sha', default=None)
    ap.add_argument('--purpose', default='Extend27 controlled RF re-entry experiment')
    ap.add_argument('--fluent', default=DEFAULT_EXE)
    args = ap.parse_args()
    assert args.label.isascii() and args.label.isalnum(), 'label must be ASCII alnum'
    work = Path(args.work_root).resolve() / args.label
    if work.exists():
        raise FileExistsError(f'work directory already exists: {work}')
    if args.steps is not None and args.steps > 0:
        assert args.steps % 20 == 0
        schedule = parse_schedule(f'0:0:0:0:{args.steps}')
    else:
        schedule = parse_schedule(args.schedule)
    total_steps = sum(p['steps'] for p in schedule)
    parent_prefix = Path(args.parent).resolve()
    for ext in ('.cas.h5', '.dat.h5'):
        p = Path(str(parent_prefix) + ext)
        if not p.is_file():
            raise FileNotFoundError(p)
    if not Path(args.fluent).is_file():
        raise FileNotFoundError(args.fluent)
    src = Path(args.source).resolve()
    for name in ('main_udf.c', 'air_property_0_1atm.c'):
        if not (src / name).is_file():
            raise FileNotFoundError(src / name)
    work.mkdir(parents=True)
    parent_hashes = {}
    for ext in ('.cas.h5', '.dat.h5'):
        p = Path(str(parent_prefix) + ext)
        parent_hashes[ext] = sha(p)
        shutil.copyfile(p, work / ('input' + ext))
    if args.parent_cas_sha and parent_hashes['.cas.h5'] != args.parent_cas_sha:
        raise AssertionError('parent cas hash mismatch')
    if args.parent_dat_sha and parent_hashes['.dat.h5'] != args.parent_dat_sha:
        raise AssertionError('parent dat hash mismatch')
    source_hashes = {}
    for name in ('main_udf.c', 'air_property_0_1atm.c'):
        shutil.copyfile(src / name, work / name)
        source_hashes[name] = sha(work / name)
    if args.check_mesh:
        mm = Path(args.mesh_manifest).resolve()
        if not mm.is_file():
            raise FileNotFoundError('mesh manifest missing: ' + str(mm))
        shutil.copyfile(mm, work / 'mesh_manifest.csv')
    cfg = dict(mode=args.mode, lambda_=schedule[0]['lambda_'], force_lambda=schedule[0]['force_lambda'],
               fb_heat=schedule[0]['fb_heat'], fb_force=schedule[0]['fb_force'], power=args.power,
               current_set=args.current_set, fixed_current=args.fixed_current, diag_rf=args.diag_rf,
               rf_every=args.rf_every, load_frozen=args.load_frozen, save_frozen=args.save_frozen,
               check_mesh=args.check_mesh, dump_mesh=args.dump_mesh, current_warn=args.current_warn,
               current_pause=args.current_pause, current_hard=args.current_hard,
               force_x_scale=args.force_x_scale, force_r_scale=args.force_r_scale,
               live_omega=args.live_omega,
               frozen_file=args.frozen_file, frozen_meta=args.frozen_meta)
    cfg_for_c = dict(cfg)
    cfg_for_c['lambda'] = cfg.pop('lambda_')
    write_control(work, cfg_for_c)
    shutil.copyfile(work / 'control.txt', work / 'control_initial.txt')
    runner_sha = sha(Path(__file__))
    manifest = dict(parent=str(parent_prefix), parent_hash=parent_hashes, sources=source_hashes,
                    runner_sha256=runner_sha, vars=dict(label=args.label, inlet='full', flow=0.0018,
                    power=args.power, model='extend27', mode=args.mode, viscous='laminar',
                    thermo='LTE', steps=total_steps), phases=schedule, purpose=args.purpose,
                    started=time.strftime('%Y-%m-%d %H:%M:%S'))
    (work / 'manifest.json').write_text(json.dumps(manifest, indent=2), encoding='utf8')
    cfg_phase = dict(cfg_for_c)
    def set_phase(phase):
        cfg_phase['lambda'] = phase['lambda_']
        cfg_phase['force_lambda'] = phase['force_lambda']
        cfg_phase['fb_heat'] = phase['fb_heat']
        cfg_phase['fb_force'] = phase['fb_force']
        write_control(work, cfg_phase)

    solver = pf.launch_fluent(fluent_path=args.fluent, precision='double', dimension=2,
                              processor_count=1, cwd=str(work), ui_mode='no_gui',
                              start_transcript=True, start_timeout=120)
    started = time.monotonic()
    phase_log = []
    def rows():
        p = work / 'c90.csv'
        if not p.exists():
            return []
        with p.open(encoding='utf-8-sig') as f:
            return list(csv.DictReader(f))
    def check_state(it, expect_rows):
        if (work / 'STOP.txt').exists():
            raise RuntimeError('UDF STOP: ' + (work / 'STOP.txt').read_text(encoding='utf8', errors='replace'))
        r = rows()
        if len(r) != expect_rows:
            raise RuntimeError(f'CSV row count {len(r)} != expected {expect_rows}; output interrupted')
        row = r[-1]
        for k in ('Tmax_K', 'P20_W', 'P7_W', 'in_kg_s'):
            if not math.isfinite(float(row[k])):
                raise RuntimeError('nonfinite monitor ' + k)
        tmax = float(row['Tmax_K'])
        if not (4550.0 <= tmax <= 16000.0):
            raise RuntimeError(f'Tmax guard {tmax}')
        if abs(float(row['in_kg_s']) - 0.0018) > 1e-8:
            raise RuntimeError('inlet flux guard ' + row['in_kg_s'])
        p20 = float(row['P20_W'])
        if not args.fixed_current and abs(p20 - args.power) > 0.005 * args.power:
            raise RuntimeError(f'P20 normalization guard {p20}')
        if float(row['I_A']) > args.current_pause + 1e-6:
            raise RuntimeError('current pause guard ' + row['I_A'])
        return row
    def save(stem):
        solver.tui.file.write_case(str(work / (stem + '.cas.h5')))
        solver.tui.file.write_data(str(work / (stem + '.dat.h5')))
        save_report(solver, work, stem, append=True)
    try:
        solver.tui.file.read_case(str(work / 'input.cas.h5'))
        solver.tui.file.read_data(str(work / 'input.dat.h5'))
        setup = solver.settings.setup
        solution = solver.settings.solution
        eqs = solution.controls.equations()
        assert not eqs['uds-0'] and not eqs['uds-1'], 'UDS transport must be disabled'
        readback = {name: setup.boundary_conditions.mass_flow_inlet[name].momentum.mass_flow_rate.value()
                    for name in ('inlet', 'wall_0')}
        assert abs(sum(readback.values()) - 0.0018) < 1e-11, readback
        assert abs(setup.boundary_conditions.pressure_outlet['outlet'].momentum.gauge_pressure.value() - 10000) < 1e-8
        assert abs(setup.general.operating_conditions.operating_pressure()) < 1e-8
        for name in solution.monitor.residual.equations.get_object_names():
            solution.monitor.residual.equations[name].check_convergence = False
        animations = solution.calculation_activity.solution_animations
        for name in list(animations.get_object_names()):
            del animations[name]
        num_stab = {}
        if args.flow_courant is not None:
            solution.controls.p_v_controls.flow_courant_number = args.flow_courant
            num_stab['flow_courant'] = args.flow_courant
        if args.pv_pressure_urf is not None:
            solution.controls.p_v_controls.explicit_pressure_under_relaxation = args.pv_pressure_urf
            num_stab['explicit_pressure_urf'] = args.pv_pressure_urf
        if args.pv_momentum_urf is not None:
            solution.controls.p_v_controls.explicit_momentum_under_relaxation = args.pv_momentum_urf
            num_stab['explicit_momentum_urf'] = args.pv_momentum_urf
        if args.temperature_urf is not None:
            solution.controls.under_relaxation.set_state({'temperature': args.temperature_urf})
            num_stab['temperature_urf'] = args.temperature_urf
        if args.body_force_urf is not None:
            solution.controls.under_relaxation.set_state({'body-force': args.body_force_urf})
            num_stab['body_force_urf'] = args.body_force_urf
        if num_stab:
            manifest['numerical_stabilization'] = num_stab
            (work / 'manifest.json').write_text(json.dumps(manifest, indent=2), encoding='utf8')
        (work / 'readback.json').write_text(json.dumps(dict(
            numerical_stabilization=num_stab,
            inlet_mass_flow_kg_s=readback, equations=eqs,
            boundaries=setup.boundary_conditions.get_state(),
            models=setup.models.get_state(), controls=solution.controls.get_state()),
            indent=2, default=str), encoding='utf8')
        global_it = 0
        for pi, phase in enumerate(schedule):
            set_phase(phase)
            pstart = global_it
            ptarget = global_it + phase['steps']
            phase_rec = dict(index=pi, start_step=pstart + 1, end_step=ptarget, **phase)
            while global_it < ptarget:
                remaining = ptarget - global_it
                if global_it < 20:
                    chunk = 1
                else:
                    chunk = min(20, remaining)
                solver.tui.solve.iterate(chunk)
                global_it += chunk
                row = check_state(global_it, global_it)
                if float(row['I_A']) > args.current_warn:
                    if not phase_rec.get('warned'):
                        phase_rec['warned'] = True
                        print('WARN current', global_it, row['I_A'], flush=True)
                if global_it % args.report_every == 0 or global_it == ptarget:
                    save_report(solver, work, f'step{global_it}', append=True)
                if global_it % args.save_every == 0 or global_it == ptarget:
                    save(f'step{global_it}')
                    if global_it != ptarget or pi == len(schedule) - 1:
                        save(f'phase{pi}_step{global_it}')
                if global_it % 200 == 0 or global_it == ptarget:
                    print(f'PHASE {pi} STEP {global_it}/{total_steps} elapsed_s {round(time.monotonic()-started)} '
                          f'Tmax {row["Tmax_K"]} P20 {row["P20_W"]} I {row["I_A"]} lam {row["lambda"]} '
                          f'fl {row["force_lambda"]} fbh {row["fb_heat"]}', flush=True)
            # phase-end report and transition check
            text = save_report(solver, work, f'phase{pi}_end', append=True)
            bal = parse_balance(text)
            phase_rec['native_heat_gap_W'] = bal.get('native_heat_gap_W')
            phase_rec['native_mass_gap_kg_s'] = bal.get('native_mass_gap_kg_s')
            phase_log.append(phase_rec)
            (work / 'phases_log.json').write_text(json.dumps(phase_log, indent=2), encoding='utf8')
            if pi < len(schedule) - 1 and bal.get('native_heat_gap_W') is not None:
                gap = bal['native_heat_gap_W']
                if abs(gap) > 0.10 * args.power:
                    raise RuntimeError(f'transition phase {pi} native heat gap too large: {gap} W')
        save('final')
        manifest['completed_steps'] = total_steps
        manifest['elapsed_s'] = time.monotonic() - started
        manifest['output_hashes'] = {p.name: sha(p) for p in work.glob('step*.h5')}
        manifest['output_hashes_final'] = {p.name: sha(p) for p in work.glob('final*.h5')}
        (work / 'manifest.json').write_text(json.dumps(manifest, indent=2), encoding='utf8')
        print('COMPLETE', total_steps, round(time.monotonic() - started, 1), flush=True)
    except BaseException:
        (work / 'ERROR.txt').write_text(traceback.format_exc(), encoding='utf8')
        try:
            if not (work / 'failure.cas.h5').exists():
                save('failure')
        except Exception:
            pass
        raise
    finally:
        try:
            solver.exit()
        except Exception:
            pass

if __name__ == '__main__':
    main()