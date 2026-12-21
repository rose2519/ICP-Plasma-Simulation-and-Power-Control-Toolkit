"""Additional calculation curves from the original fixed PDF crops, not measurements."""
from pathlib import Path
import hashlib,json
import numpy as np
from PIL import Image
ROOT=Path(__file__).resolve().parent;REPO=ROOT.parents[2];SRC=REPO/'v1/RESULTS/Yu14Match';OUT=REPO/'v1/RESULTS/V1Final'
def extract(mask):
    y,x=np.where(mask);return np.asarray([(v,np.median(y[x==v])) for v in np.unique(x)])
img=np.array(Image.open(SRC/'yu2014_fig14.png').convert('RGB')).astype(int)
assert img.shape[:2]==(572,742)
r,g,b=img.transpose(2,0,1);y,x=np.indices(r.shape)
select=(x>=147)&(x<=705)&(y>=23)&(y<=485)&~((x>=378)&(x<=694)&(y>=45)&(y<=167))
rows=[]
for power,mask in [(90,(g-r>35)&(g-b>20)&(g>70)&(r<120)),(70,(b-r>35)&(b-g>10)&(r<150))]:
    pix=extract(mask&select);xx=(pix[:,0]-146.5)*500/(705.5-146.5);tt=(484.8-pix[:,1])*14000/(484.8-22.5)
    grid=np.arange(0,501,2);T=np.interp(grid,xx,tt)
    assert 11000<T.max()<12500 if power==90 else 9500<T.max()<11000
    np.savetxt(OUT/f'yu2014_fig14_calculated_{power}.csv',np.c_[grid,T],delimiter=',',header='x_mm,Ttr_K_digitized',comments='',fmt='%.6g')
    rows.append(dict(figure='14',power_panel_kW=power,points_selected=len(pix),source_sha256=hashlib.sha256((SRC/'yu2014_fig14.png').read_bytes()).hexdigest(),calibration='x:146.5..705.5 px ->0..500 mm; y:484.8..22.5 px ->0..14000 K',estimated_reading_uncertainty_K=60,estimated_reading_uncertainty_mm=1,meaning='Digitized calculated Ttr line, gaps interpolated; not experimental data'))
img=np.array(Image.open(SRC/'yu2014_fig13.png').convert('RGB')).astype(int)
assert img.shape[:2]==(599,728)
r,g,b=img.transpose(2,0,1);y,x=np.indices(r.shape)
xp=np.array([193,223,255,318,380,443,505,568,630,661]);yp=np.array([98,100,113,146,181,215,251,312,430,477])
band=np.abs(y-np.interp(x,xp,yp))<17
mask=(r<95)&(g<95)&(b<95)&band&(x>=194)&(x<=663)&~((x>396)&(x<413))
pix=extract(mask);xx=(pix[:,0]-191.8)*40/(691.7-191.8);T=(505.7-pix[:,1])*12000/(505.7-29.7)
grid=np.arange(0,37.6,.5);values=np.interp(grid,xx,T)
assert 10000<values[0]<10600 and 7700<values[34]<8500
np.savetxt(OUT/'yu2014_fig13_calculated_90.csv',np.c_[grid,values],delimiter=',',header='r_mm,Ttr_K_digitized',comments='',fmt='%.6g')
rows.append(dict(figure='13',power_panel_kW=90,points_selected=len(pix),source_sha256=hashlib.sha256((SRC/'yu2014_fig13.png').read_bytes()).hexdigest(),calibration='x191.8..691.7 px ->0..40 mm; y505.7..29.7 px ->0..12000 K; black dashed curve, approximate guide-band selection; experimental marker at17mm excluded',estimated_reading_uncertainty_K=100,estimated_reading_uncertainty_mm=.5,meaning='Digitized calculated Ttr line; not measured electron temperature'))
(OUT/'digitization_metadata.json').write_text(json.dumps(rows,indent=2),encoding='utf8')
print('Digitized additional calculation curves',[(v['figure'],v['power_panel_kW']) for v in rows])
