from pathlib import Path
import base64, re
import markdown

here = Path(__file__).resolve().parent
md_path = here / 'REPORT.md'
if not md_path.exists():
    md_path = here / 'REPORT' / 'REPORT.md'
root = md_path.parent
text = md_path.read_text(encoding='utf8')

def embed(m):
    alt, src = m.group(1), m.group(2)
    p = root / src
    if p.exists():
        b64 = base64.b64encode(p.read_bytes()).decode('ascii')
        return f'<img alt="{alt}" src="data:image/png;base64,{b64}" />'
    return m.group(0)

text = re.sub(r'!\[([^\]]*)\]\(([^)]+)\)', embed, text)
body = markdown.markdown(text, extensions=['tables', 'fenced_code', 'sane_lists'])
html = f'''<!doctype html>
<html lang="zh-CN"><head><meta charset="utf-8" />
<meta name="viewport" content="width=device-width, initial-scale=1" />
<title>Extend27 27 kW 单温 LTE/层流分步恢复电磁验收报告</title>
<style>
:root {{ --fg:#1f2933; --muted:#52606d; --line:#d9e2ec; --accent:#126782; --bg:#ffffff; }}
* {{ box-sizing: border-box; }}
body {{ margin:0; background:#f5f7fa; color:var(--fg); font-family:-apple-system,BlinkMacSystemFont,"Segoe UI","Microsoft YaHei",Arial,sans-serif; line-height:1.7; }}
main {{ max-width:1180px; margin:28px auto; background:var(--bg); padding:34px 46px 60px; box-shadow:0 2px 16px rgba(16,42,67,.08); border-radius:8px; }}
h1 {{ color:#0b3b4d; border-bottom:3px solid var(--accent); padding-bottom:10px; font-size:1.9rem; }}
h2 {{ color:#0b4f6c; margin-top:2.1rem; border-left:4px solid var(--accent); padding-left:10px; }}
h3 {{ color:#134e5e; }}
p, li {{ font-size:0.96rem; }}
table {{ border-collapse:collapse; width:100%; margin:14px 0 18px; font-size:0.88rem; }}
th {{ background:#e6f2f7; color:#0b3b4d; }}
th,td {{ border:1px solid var(--line); padding:7px 9px; vertical-align:top; }}
tr:nth-child(even) td {{ background:#fbfdff; }}
code {{ background:#eef4f8; padding:1px 5px; border-radius:3px; font-size:0.88em; }}
blockquote {{ margin:14px 0; padding:10px 16px; background:#f0f9fc; border-left:4px solid var(--accent); }}
img {{ max-width:100%; height:auto; display:block; margin:16px auto; border:1px solid var(--line); border-radius:4px; }}
a {{ color:var(--accent); }}
footer {{ max-width:1180px; margin:12px auto 30px; color:var(--muted); font-size:0.82rem; text-align:center; }}
@media (max-width:800px) {{ main {{ padding:20px 16px; margin:0; border-radius:0; }} table {{ font-size:0.78rem; }} }}
</style></head>
<body><main>
{body}
</main><footer>Extend27 · 27 kW single-temperature LTE / laminar · generated from saved paired fields</footer></body></html>'''
out = root / 'REPORT.html'
out.write_text(html, encoding='utf8')
print('wrote', out, out.stat().st_size)