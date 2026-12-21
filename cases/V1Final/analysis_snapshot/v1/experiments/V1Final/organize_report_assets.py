"""Organize this campaign's generated report images; never touch solver evidence."""
from pathlib import Path
import hashlib,json,re
ROOT=Path(__file__).resolve().parent;REPO=ROOT.parents[2];OUT=(REPO/'v1/RESULTS/V1Final').resolve()
def main():
    manifest=json.loads((OUT/'report_manifest.json').read_text(encoding='utf8'));assert not manifest['draft']
    report=OUT/'REPORT.html';html=report.read_text(encoding='utf8')
    used=list(dict.fromkeys(re.findall(r'<img[^>]+src="([^"]+\.png)"',html)))
    assets=OUT/'figures';assets.mkdir(exist_ok=True);assert assets.resolve().is_relative_to(OUT)
    moved=[];removed=[];mapping={}
    for name in used:
        source=(OUT/name).resolve();target=(assets/source.name).resolve()
        assert source.is_relative_to(OUT) and target.is_relative_to(OUT) and source.is_file()
        if source!=target:source.replace(target)
        new=target.relative_to(OUT).as_posix();mapping[name]=new
        html=html.replace('src="'+name+'"','src="'+new+'"').replace('href="'+name+'"','href="'+new+'"')
        moved.append(dict(path=new,sha256=hashlib.sha256(target.read_bytes()).hexdigest()))
    # These filename families were produced by the campaign itself. Unknown files are retained.
    owned=('QWallR_','G0A_','G0AR_','G1_','G1R_','G2_','G2R_','C90Full_','C90FullR_','EM01_','EM02_','EM03_','EFullLTE_','P90M20_','P70M20A_','EMRepro_','PRepro_','profiles_','benchmark_','grid_','budget_','air_','property_','historical_','only_inlet_','geometry_','axial_','frozen_rf_','holdout_','axis_')
    for path in OUT.glob('*.png'):
        assert path.resolve().is_relative_to(OUT)
        if path.name.startswith(owned):
            removed.append(dict(path=path.name,bytes=path.stat().st_size,reason='Superseded generated draft figure; paired raw fields and source retained'))
            path.unlink()
    report.write_text(html,encoding='utf8')
    figures=json.loads((OUT/'figures.json').read_text(encoding='utf8'))
    figures=[[mapping[f[0]],*f[1:]] for f in figures if f[0] in mapping]
    (OUT/'figures.json').write_text(json.dumps(figures,indent=2,ensure_ascii=False),encoding='utf8')
    (OUT/'asset_organization.json').write_text(json.dumps(dict(used_images=moved,removed_generated_draft_images=removed,released_bytes=sum(r['bytes'] for r in removed)),indent=2),encoding='utf8')
    print('Organized',len(moved),'report images; removed',len(removed),'superseded generated draft images',flush=True)
if __name__=='__main__':main()
