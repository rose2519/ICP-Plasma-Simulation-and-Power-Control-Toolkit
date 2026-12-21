"""Save the validated analysis sources and numeric reference data at their original-path mapping."""
from pathlib import Path
import hashlib,json,shutil
REPO=Path(__file__).resolve().parents[2];HERE=Path(__file__).resolve().parent
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
    scripts=['post.py','extra.py','convergence.py','flowfig.py','build_report.py','print_report.py','property_compare.py','frozen_rf.py','physical_figures.py','residuals.py','inlet_effect.py','digitize_more.py','organize_report_assets.py']
    paths=[Path('v1/experiments/V1Final')/n for n in scripts]
    paths += [Path('v1/experiments/Yu14Match/analyze.py')]
    paths += [Path('v1/1.3/C90_18/SHA256SUMS.txt')]
    paths += [Path('v1/experiments/Chamber15')/n for n in ('collect.py','frozen_compare.py','fem.py')]
    paths += [Path('v1/experiments/Paper14')/n for n in ('fujita2008_fig11_air_temperature.csv','yu2014_experimental_temperature.csv','fujita2009_fig4b_air_temperature.csv','fujita2009_fig4b_air_enthalpy.csv')]
    paths += [Path('v1/RESULTS/Chamber15/mpp_reference.csv'),Path('v1/RESULTS/fujita2008_fig11_air_temperature.csv')]
    paths += [Path('v1/RESULTS/Yu14Match')/n for n in ('yu2014_fig12_computed.csv','yu2014_fig13_70_computed.csv')]
    paths += [Path('v1/RESULTS/V1Final')/n for n in ('yu2014_fig13_calculated_90.csv','yu2014_fig14_calculated_70.csv','yu2014_fig14_calculated_90.csv','digitization_metadata.json')]
    records=[]
    for relative in paths:
        source=REPO/relative;destination=HERE/'analysis_snapshot'/relative
        assert source.is_file(),source
        destination.parent.mkdir(parents=True,exist_ok=True)
        if destination.exists():assert sha(source)==sha(destination),f'Existing snapshot differs: {destination}'
        else:shutil.copyfile(source,destination)
        records.append(dict(snapshot=destination.relative_to(HERE).as_posix(),restore=relative.as_posix(),sha256=sha(source)))
    # The analysis reads this validated property data under its historical local name.
    canonical=REPO/'src/udf/q01_prescribed/air_property_0_1atm.c'
    records.append(dict(snapshot='../../src/udf/q01_prescribed/air_property_0_1atm.c',restore='v1/experiments/V1Final/air_property_0_1atm.c',sha256=sha(canonical)))
    old_property=REPO/'src/udf/air_property_0_1atm.c'
    records.append(dict(snapshot='../../src/udf/air_property_0_1atm.c',restore='v1/1.3/C90_18/air_property_0_1atm.c',sha256=sha(old_property)))
    (HERE/'analysis_manifest.json').write_text(json.dumps(dict(files=records,scope='Analysis-only own project code and numeric figure/property data; no experimental C trial, third-party implementation, mesh, field, compiled library or original paper image included'),indent=2),encoding='utf8')
    print('Preserved analysis mappings',len(records))
if __name__=='__main__':main()
