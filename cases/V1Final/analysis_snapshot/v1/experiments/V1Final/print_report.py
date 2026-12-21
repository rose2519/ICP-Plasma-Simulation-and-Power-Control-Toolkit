"""Print the same HTML to PDF with an isolated headless Edge profile and verify CJK."""
from pathlib import Path
import json,re,subprocess,sys
root=Path(__file__).resolve().parent;repo=root.parents[2];out=repo/'v1/RESULTS/V1Final'
html=(out/'REPORT.html').read_text(encoding='utf8')
images=re.findall(r'<img[^>]+src="([^"]+)"',html)
assert all((out/p).is_file() for p in images)
edge=next(p for p in (Path(r'C:\Program Files (x86)\Microsoft\Edge\Application\msedge.exe'),Path(r'C:\Program Files\Microsoft\Edge\Application\msedge.exe')) if p.exists())
profile=root/'pdf-render-profile';pdf=out/'REPORT.pdf'
r=subprocess.run([str(edge),'--headless=new','--disable-gpu','--no-first-run','--no-pdf-header-footer','--user-data-dir='+str(profile),'--print-to-pdf='+str(pdf),(out/'REPORT.html').as_uri()],capture_output=True,timeout=100,creationflags=0x08000000)
(root/'pdf-render.log').write_bytes(r.stdout+r.stderr)
sys.path.insert(0,str(root.parent/'C90/deps'));import pymupdf
doc=pymupdf.open(pdf)
titles=re.findall(r'<h2>([^<]+)</h2>',html);toc=[]
for title in titles:
    normalized=re.sub(r'\s+','',title)
    for i in range(1,len(doc)):
        if normalized in re.sub(r'\s+','',doc[i].get_text()):toc.append([1,title,i+1]);break
doc.set_toc(toc)
for i,p in enumerate(doc):p.insert_text((40,p.rect.height-23),f'ICP v1 research report | 21 Dec 2026 | {i+1} / {len(doc)}',fontname='helv',fontsize=8,color=(.3,.4,.45))
stamped=out/'REPORT.stamped.pdf';doc.save(stamped,garbage=3,deflate=True);doc.close();stamped.replace(pdf)
doc=pymupdf.open(pdf);text='\n'.join(p.get_text() for p in doc)
assert '指定热源' in text and '洛伦兹力' in text and '网格' in text and '文献' in text
assert len(doc)>=30 and len(text)>10000
qa=out/'render';qa.mkdir(exist_ok=True)
for previous in qa.glob('*.png'):
    if re.fullmatch(r'(?:page\d+|check_section\d+|final_check_\d+)\.png',previous.name):
        assert previous.resolve().is_relative_to(qa.resolve());previous.unlink()
for i in range(len(doc)):
    if i<6 or i%7==0 or i>=len(doc)-3:
        doc[i].get_pixmap(matrix=pymupdf.Matrix(1.15,1.15)).save(qa/f'page{i+1:03d}.png')
# All pages checked for text and the PDF image inventory; spot renders cover every section.
pageinfo=[dict(page=i+1,characters=len(p.get_text()),images=len(p.get_images())) for i,p in enumerate(doc)]
assert not any(v['characters']<2 and v['images']==0 for v in pageinfo)
metadata=dict(pages=len(doc),images_in_html=len(images),pdf_bytes=pdf.stat().st_size,characters=len(text),CJK_extraction_passed=True,page_inventory=pageinfo)
outside=[]
for i,page in enumerate(doc):
    for word in page.get_text('words'):
        if word[0]<10 or word[1]<10 or word[2]>page.rect.width-10 or word[3]>page.rect.height-10:outside.append(dict(page=i+1,bounds=word[:4],text=word[4]))
assert not outside,outside[:5]
assert len(doc.get_toc())==14
(out/'pdf_bounds_validation.json').write_text(json.dumps(dict(pages=len(doc),bookmarks=len(doc.get_toc()),out_of_bounds_words=outside),indent=2),encoding='utf8')
(out/'pdf_validation.json').write_text(json.dumps(metadata,indent=2),encoding='utf8')
print('PDF VERIFIED',len(doc),'pages',len(images),'figures',pdf.stat().st_size,'bytes',flush=True)
