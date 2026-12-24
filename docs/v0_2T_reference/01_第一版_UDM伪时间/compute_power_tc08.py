# -*- coding: utf-8 -*-
"""只读取数：用 Fluent 自带 report definition P_udm7_W 计算 TC08 状态功率，核对积分口径。"""
import os, json
os.environ["AWP_ROOT242"] = r"D:\Program Files\ANSYS Inc242\v242_plain"
os.environ["AWP_ROOT"] = r"D:\Program Files\ANSYS Inc242\v242_plain"
os.environ["PYFLUENT_FLUENT_ROOT"] = r"D:\Program Files\ANSYS Inc242\v242_plain\fluent"
import ansys.fluent.core as pyfluent
ROOT = r"D:\Research\01_Fluent_ICP_Project\10_NonLTE_Study"
DS = os.path.join(ROOT, "06_Test_Cases", "TC08_2T_diff_v2")
OUT = os.path.join(ROOT, "10_Validation", "power_tc08_report.json")
s = pyfluent.launch_fluent(precision="double", dimension=2, processor_count=1,
                           mode="solver", ui_mode="no_gui_or_graphics", cwd=DS)
res = {}
try:
    s.file.read_case(file_name=os.path.join(DS, "case_2t_result.cas.h5"))
    s.file.read_data(file_name=os.path.join(DS, "data_2t_result.dat.h5"))
    print("READ_OK")
    rd = s.settings.solution.report_definitions
    for name in ["P_udm7_W", "P_source_W"]:
        for kwargs in [
            {"report_defs": [name]},
            {"report_definitions": [name]},
            {"reports": [name]},
        ]:
            try:
                v = rd.compute(**kwargs)
                res[name] = str(v)
                print("COMPUTE_OK", name, kwargs, v)
                break
            except Exception as e:
                res.setdefault(name, []).append(str(e)[:200])
    with open(OUT, "w", encoding="utf-8") as f:
        json.dump(res, f, ensure_ascii=False, indent=2, default=str)
    print("SAVED", OUT)
finally:
    try:
        s.exit(); print("EXIT_OK")
    except Exception as e:
        print("EXIT_WARN", e)
