"""Reproduce an accepted v1 final hot restart from a fingerprinted local field pair."""
from pathlib import Path
import argparse,csv,hashlib,json,shutil,time,traceback
import ansys.fluent.core as pf
REPO=Path(__file__).resolve().parents[2]
DEFAULT_EXE=r'D:\Program Files\ANSYS Inc242\v242_plain\fluent\ntbin\win64\fluent.exe'
def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('model',choices=('prescribed','em'));ap.add_argument('input_prefix',type=Path);ap.add_argument('label')
    ap.add_argument('--steps',type=int,default=5000);ap.add_argument('--fluent',default=DEFAULT_EXE)
    args=ap.parse_args();assert args.label.isascii() and args.label.isalnum() and args.steps>=5000 and args.steps%20==0
    registry=json.loads((Path(__file__).parent/'manifest.json').read_text(encoding='utf8'))
    recipe=registry['accepted_models'][args.model];prefix=args.input_prefix.resolve()
    missing=[]
    for ext,expected in recipe['input_hashes'].items():
        p=Path(str(prefix)+ext)
        if not p.is_file():missing.append(f'{p}; SHA256={expected}')
    if missing:raise FileNotFoundError('Required input pairs missing:\n'+'\n'.join(missing))
    for ext,expected in recipe['input_hashes'].items():
        p=Path(str(prefix)+ext)
        assert sha(p)==expected,f'Input hash mismatch: {p}; expected {expected}'
    sources=REPO/recipe['source_directory']
    for name,expected in recipe['source_hashes'].items():assert sha(sources/name)==expected,(name,'source hash mismatch')
    if not Path(args.fluent).is_file():raise FileNotFoundError('Fluent 2024 R2 executable missing: '+args.fluent)
    work=REPO/'v1/experiments/V1Final'/args.label;assert str(work).isascii();work.mkdir(parents=True)
    for ext in ('.cas.h5','.dat.h5'):shutil.copyfile(Path(str(prefix)+ext),work/('input'+ext))
    for name in recipe['source_hashes']:shutil.copyfile(sources/name,work/name)
    shutil.copyfile(Path(__file__),work/'reproduce_run.py')
    manifest=dict(model=args.model,parent=str(prefix),recipe=recipe,steps=args.steps,runner_sha256=sha(work/'reproduce_run.py'))
    (work/'reproduce_manifest.json').write_text(json.dumps(manifest,indent=2),encoding='utf8')
    audit_manifest=dict(parent=str(prefix),parent_hash=recipe['input_hashes'],sources=recipe['source_hashes'],
        vars=dict(label=args.label,inlet='full',flow=.0018,power=recipe.get('deposited_power_W',30000. if args.model=='em' else 27000.),model=args.model,viscous='original' if args.model=='em' else 'laminar',steps=args.steps),
        runner_sha256=manifest['runner_sha256'],purpose='Published canonical source and fingerprinted-input hot restart interoperability check')
    (work/'manifest.json').write_text(json.dumps(audit_manifest,indent=2),encoding='utf8')
    solver=pf.launch_fluent(fluent_path=args.fluent,precision='double',dimension=2,processor_count=1,cwd=str(work),ui_mode='no_gui',start_transcript=True,start_timeout=90)
    def save(stem):
        solver.tui.file.write_case(str(work/(stem+'.cas.h5')));solver.tui.file.write_data(str(work/(stem+'.dat.h5')))
        with (work/(stem+'.txt')).open('w',encoding='utf8') as f:
            for query in ('heat-transfer no inlet wall_0 outlet wall_interface-shadow interior-zone_air-zone_plasma-shadow () no','mass-flow no inlet wall_0 outlet () no'):
                f.write(solver.scheme.exec(('(ti-menu-load-string "/report/fluxes/'+query+'")',)))
    try:
        solver.tui.file.read_case(str(work/'input.cas.h5'));solver.tui.file.read_data(str(work/'input.dat.h5'))
        setup=solver.settings.setup;solution=solver.settings.solution
        equations=solution.controls.equations();assert not equations['uds-0'] and not equations['uds-1']
        readback={name:setup.boundary_conditions.mass_flow_inlet[name].momentum.mass_flow_rate.value() for name in ('inlet','wall_0')}
        assert abs(sum(readback.values())-.0018)<1e-11
        assert abs(setup.boundary_conditions.pressure_outlet['outlet'].momentum.gauge_pressure.value()-10000)<1e-8
        assert abs(setup.general.operating_conditions.operating_pressure())<1e-8
        for name in solution.monitor.residual.equations.get_object_names():solution.monitor.residual.equations[name].check_convergence=False
        animations=solution.calculation_activity.solution_animations
        for name in list(animations.get_object_names()):del animations[name]
        (work/'readback.json').write_text(json.dumps(dict(inlet_mass_flow_kg_s=readback,equations=equations,boundaries=setup.boundary_conditions.get_state(),models=setup.models.get_state(),controls=solution.controls.get_state()),indent=2,default=str),encoding='utf8')
        started=time.monotonic()
        for count in range(20,args.steps+1,20):
            solver.tui.solve.iterate(20)
            log=work/'c90.csv';rows=list(csv.DictReader(log.open())) if log.exists() else []
            if len(rows)!=count:save('stopped');raise RuntimeError('STOP or interrupted diagnostic output')
            row=rows[-1]
            if not 4550<float(row['Tmax_K'])<16000 or abs(float(row['in_kg_s'])-.0018)>1e-8:
                save('stopped');raise RuntimeError('Thermal or inlet guard')
            if count%200==0:print('STEP',count,'elapsed_s',round(time.monotonic()-started),'Tmax',row['Tmax_K'],'P20',row['P20_W'],flush=True)
            if count%1000==0 or count==args.steps:save('step'+str(count))
        manifest['completed_steps']=args.steps;manifest['output_hashes']={p.name:sha(p) for p in work.glob('step*.h5')}
        audit_manifest['completed_steps']=args.steps;audit_manifest['output_hashes']=manifest['output_hashes']
        (work/'manifest.json').write_text(json.dumps(audit_manifest,indent=2),encoding='utf8')
        (work/'reproduce_manifest.json').write_text(json.dumps(manifest,indent=2),encoding='utf8')
        print('COMPLETE',args.steps,flush=True)
    except BaseException:
        (work/'ERROR.txt').write_text(traceback.format_exc(),encoding='utf8')
        if not (work/'stopped.cas.h5').exists():
            try:save('failure')
            except Exception:pass
        raise
    finally:solver.exit()
if __name__=='__main__':main()
