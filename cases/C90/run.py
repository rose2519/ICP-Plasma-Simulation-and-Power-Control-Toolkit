"""C90, Fluent 2024 R2, one compute rank. Use a new work directory.
Inputs are never edited. See README.md. Python 3.10, ansys-fluent-core, h5py.
"""
import argparse
import csv
import hashlib
from pathlib import Path
import re
import shutil
import h5py
import ansys.fluent.core as pyfluent

HERE = Path(__file__).resolve().parent
HOT = ("5ea815303b8b170b30e90535a086584d607712583f3fae25499a17e657b3e257",
       "e2fb5b6a4f8c023ed2927632638b465ece5fbe0346dd778e73c0350469380143")
RAMP = [(0.0005, 1200), (0.0008, 500), (0.0012, 500), (0.0015, 500), (0.0018, 3200)]

def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def prepare(args):
    work = args.work.resolve()
    if not str(work).isascii():
        raise ValueError("Use an ASCII path")
    paths = [Path(str(args.stem.resolve()) + ext) for ext in (".cas.h5", ".dat.h5")]
    if not args.restart and tuple(map(digest, paths)) != HOT:
        raise ValueError("Ramp requires the 128 chamber C hot pair. For C90 use --restart.")
    if args.restart and args.restart < 1:
        raise ValueError("Specify a positive step count")
    if args.hold and not args.restart:
        raise ValueError("Use --hold with --restart on a converged 1.8 g/s case")
    work.mkdir(parents=True, exist_ok=False)
    for name in ("main_udf.c", "air_property_0_1atm.c"):
        shutil.copyfile(args.source / name, work / name)
    case = work / 'input.cas.h5'
    shutil.copyfile(paths[0], case)
    shutil.copyfile(paths[1], work / 'input.dat.h5')
    with h5py.File(case, 'r+') as h:
        ds = h['settings/Rampant Variables']
        raw = bytes(ds[0])
        line = b'(udf/compile/files (("libudf" (source "main_udf.c" "air_property_0_1atm.c") (header))))'
        if args.restart:
            if line not in raw or b'(uds/solve? (#f #f))' not in raw:
                raise ValueError("Wrong case or UDS transport left on")
        else:
            raw, n = re.subn(rb'(?m)^\(udf/compile/files .*$', line, raw)
            if n != 1 or len(raw) > ds.dtype.itemsize:
                raise ValueError("Unexpected Fluent file layout")
            ds[0] = raw
    return work

def run(args):
    work = prepare(args)
    s = pyfluent.launch_fluent(precision="double", dimension=2, processor_count=1,
                               cwd=str(work), ui_mode="no_gui", start_transcript=False)
    def save(stem):
        s.tui.file.write_case(str(work / (stem + ".cas.h5")))
        s.tui.file.write_data(str(work / (stem + ".dat.h5")))
        if not (work / (stem + ".dat.h5")).is_file():
            raise IOError("Fluent did not save data")
    try:
        s.tui.file.read_case(str(work / 'input.cas.h5'))
        s.tui.file.read_data(str(work / 'input.dat.h5'))
        setup = s.settings.setup
        sol = s.settings.solution
        flow = setup.boundary_conditions.mass_flow_inlet['inlet'].momentum.mass_flow_rate
        if sol.methods.p_v_coupling.flow_scheme() != "Coupled":
            raise ValueError("Expected Coupled")
        if args.restart:
            eq = sol.controls.equations.get_state()
            if eq['uds-0'] or eq['uds-1'] or abs(flow.value() - .0018) > 1e-10:
                raise ValueError("Expected C90 1.8 g/s")
        else:
            sol.controls.equations.set_state({'uds-0': False, 'uds-1': False})
        for eq in sol.monitor.residual.equations.get_object_names():
            sol.monitor.residual.equations[eq].check_convergence = False
        count = 0
        for mdot, steps in ([(.0018, args.restart)] if args.restart else RAMP):
            if not args.restart:
                flow.set_state({'option': 'value', 'value': mdot})
            if abs(flow.value() - mdot) > 1e-10:
                raise ValueError("Mass flow setting")
            while steps:
                n = min(10 if count == 0 else 200, steps)
                s.tui.solve.iterate(n)
                count += n
                steps -= n
                with (work / "c90.csv").open() as f:
                    rows = list(csv.DictReader(f))
                if len(rows) != count:
                    raise RuntimeError("Missing steps, inspect transcript and hook errors")
                row = rows[-1]
                print(count, row, flush=True)
                if not (4550 < float(row["Tmax_K"]) < 16000 and
                        abs(float(row["in_kg_s"]) - mdot) < 1e-7 and
                        abs(float(row["P7_W"]) - 30000) < 3):
                    raise RuntimeError("Check temperature, inlet and power")
            save("restart" if args.restart else "m%02d" % round(mdot * 10000))
        if args.hold:
            # Fluent parses the argument as a Scheme string. Keep both quotes.
            for name, flag in (("icp_hold_current", "1"), ("icp_resume", "0")):
                journal = work / (name + ".jou")
                journal.write_text('/define/user-defined/execute-on-demand "' +
                                   name + '::libudf"\n', encoding="ascii")
                s.tui.file.read_journal(str(journal))
                s.tui.solve.iterate(8)
                if (work / "c90.csv").read_text().splitlines()[-1].split(",")[-1] != flag:
                    raise RuntimeError("On-demand mode switch failed")
                s.tui.solve.iterate(392)
                count += 400
                with (work / 'c90.csv').open() as f:
                    rows = list(csv.DictReader(f))
                if len(rows) != count or any(r["fixed"] != flag for r in rows[-400:]):
                    raise RuntimeError("Inconsistent fixed-current stage")
                print(name, rows[-1], flush=True)
                save(name)
        with (work / "balance.txt").open("w", encoding="utf-8") as stream:
            for cmd in ("heat-transfer yes no",
                        "heat-transfer no inlet outlet wall_0 wall_interface-shadow interior-zone_air-zone_plasma-shadow () no",
                        "mass-flow no inlet outlet () no"):
                stream.write(s.scheme.exec(('(ti-menu-load-string "/report/fluxes/' + cmd + '")',)))
    finally:
        s.exit()

if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("stem", type=Path, help="case/data path without .cas.h5 or .dat.h5")
    p.add_argument("work", type=Path, help="new work directory")
    p.add_argument("--source", type=Path, default=HERE.parents[1] / "src" / "udf")
    p.add_argument("--restart", type=int, help="continue a C90 1.8 g/s hot result for N steps")
    p.add_argument("--hold", action="store_true", help="append 400 fixed-I steps and 400 in power mode")
    run(p.parse_args())
