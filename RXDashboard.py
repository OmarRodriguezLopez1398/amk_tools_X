'''Interactive HTML dashboards for the amk_tools_X analysis tools.

The dashboards are built from the files that the tools already write, so they can be
regenerated at any time without recomputing anything:

  screening (RXCompare, amk_compare_levels.py):  stats.csv, pairs.csv, matches.csv, structures.json, report.txt
  audit     (RXAudit,   amk_audit_mlip.py):      ts_audit.csv, dft_candidates.csv, flags.csv, report.txt
  submerged (RXSubmerged, amk_submerged.py):     <label>/channels.csv, <label>/report.txt

Each tool writes <outdir>/dashboard.html; scripts/amk_dashboard.py joins several result folders
(and links to the RXVisualizer network views) into one page. The page is a single self-contained
HTML file (inline CSS, JavaScript and data, no external libraries) that opens offline. Every chart
has SVG/PNG download buttons, and the S-2/S-1 pairs of the screening are shown as interactive 3D
structures (drag to rotate, wheel to zoom).
'''
import csv
import html
import json
import os
import re

TOOLS_VERSION = 'amk_tools_X'


# ── readers ─────────────────────────────────────────────────────────────────
def _csv(path):
	if not os.path.isfile(path):
		return []
	with open(path, newline='') as fh:
		return list(csv.DictReader(fh))


def _head(path, n=12):
	if not os.path.isfile(path):
		return []
	with open(path) as fh:
		return [next(fh, '').rstrip('\n') for _ in range(n)]


def _title_line(lines):
	for ln in lines:
		if ln.strip() and not set(ln.strip()) <= set('=-'):
			return ln.strip()
	return ''


def load_screening(outdir):
	'''Data of an amk_compare_levels.py output folder.'''
	stats = _csv(os.path.join(outdir, 'stats.csv'))
	pairs = _csv(os.path.join(outdir, 'pairs.csv'))
	if not stats and not pairs:
		return None
	mrows = []
	if os.path.isfile(os.path.join(outdir, 'matches.csv')):
		with open(os.path.join(outdir, 'matches.csv'), newline='') as fh:
			mrows = list(csv.reader(fh))
	structs = None
	sp = os.path.join(outdir, 'structures.json')
	if os.path.isfile(sp):
		with open(sp) as fh:
			structs = json.load(fh)
	title = _title_line(_head(os.path.join(outdir, 'report.txt')))
	m = re.search(r'\(ref\. ([^)]+)\)', title)
	levels = []
	for r in stats:
		if r['level'] not in levels:
			levels.append(r['level'])
	ref = m.group(1).strip() if m else (pairs[0]['level_a'] if pairs else '')
	title = re.split(r'\s{2,}', title)[0] if title else 'Multilevel screening'
	return {'title': title, 'ref': ref, 'levels': levels, 'stats': stats, 'pairs': pairs,
			'matches': {'header': mrows[0] if mrows else [], 'rows': mrows[1:]},
			'structures': structs['pairs'] if structs else []}


def load_audit(outdir):
	'''Data of an amk_audit_mlip.py output folder.'''
	ts = _csv(os.path.join(outdir, 'ts_audit.csv'))
	if not ts:
		return None
	head = _head(os.path.join(outdir, 'report.txt'))
	label, against = os.path.basename(os.path.normpath(outdir)), []
	for ln in head:
		m = re.match(r'\s*MLIP hallucination audit:\s+(\S+)', ln)
		if m:
			label = m.group(1)
		m = re.match(r'\s*Compared with:\s*(.*)', ln)
		if m:
			against = [re.sub(r'\s*\(.*', '', x).strip() for x in m.group(1).split('),')]
	structs = None
	sp = os.path.join(outdir, 'structures.json')
	if os.path.isfile(sp):
		with open(sp) as fh:
			structs = json.load(fh)
	return {'label': label, 'against': [a for a in against if a], 'ts': ts,
			'cand': _csv(os.path.join(outdir, 'dft_candidates.csv')),
			'flags': _csv(os.path.join(outdir, 'flags.csv')),
			'structures': structs['ts'] if structs else {}}


def load_submerged(outdir):
	'''Data of an amk_submerged.py output folder (one subfolder per level).'''
	levels, chans, order = [], {}, []
	lv = os.path.join(outdir, 'levels.txt')
	if os.path.isfile(lv):
		for ln in open(lv):
			if ln.strip().startswith('entrance') and 'target' in ln:
				order = ln.split()[2:]
	subs = sorted(d for d in os.listdir(outdir) if os.path.isfile(os.path.join(outdir, d, 'channels.csv')))
	for d in subs:
		label = d
		for ln in _head(os.path.join(outdir, d, 'report.txt')):
			m = re.match(r'\s*Submerged barriers:\s+(\S+)', ln)
			if m:
				label = m.group(1)
		levels.append(label)
		chans[label] = _csv(os.path.join(outdir, d, 'channels.csv'))
	if not levels:
		return None
	if order and set(order) == set(levels):
		levels = order
	return {'levels': levels, 'channels': chans}


# ── writer ──────────────────────────────────────────────────────────────────
def build_html(title, screening=None, audits=(), submerged=None, networks=(), subtitle=''):
	'''Return the dashboard page. screening / audits / submerged are the dicts of the load_*
	functions (or None); networks is a list of (name, relative href) of RXVisualizer pages.'''
	data = {'title': title, 'subtitle': subtitle, 'screening': screening,
			'audits': [a for a in audits if a], 'submerged': submerged,
			'networks': [{'name': n, 'href': h} for n, h in networks]}
	blob = json.dumps(data, ensure_ascii=False, separators=(',', ':')).replace('</', '<\\/')
	return (_PAGE.replace('__TITLE__', html.escape(title))
			.replace('__DATA__', blob).replace('__VERSION__', TOOLS_VERSION))


def write_dashboard(path, title, screening=None, audits=(), submerged=None, networks=(), subtitle=''):
	'''Write the dashboard. screening / audits / submerged can be output folders or loaded dicts.'''
	if isinstance(screening, str):
		screening = load_screening(screening)
	audits = [load_audit(a) if isinstance(a, str) else a for a in audits]
	if isinstance(submerged, str):
		submerged = load_submerged(submerged)
	os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
	with open(path, 'w', encoding='utf-8') as fh:
		fh.write(build_html(title, screening, audits, submerged, networks, subtitle))
	return path


_PAGE = r'''<!doctype html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>__TITLE__</title>
<style>
:root{--bg:#fff;--panel:#f5f7fb;--line:#dfe4ee;--fg:#0f172a;--muted:#5b6478;--accent:#1d4ed8;
 --ok:#15803d;--check:#a16207;--new:#1d4ed8;--sus:#c2410c;--unp:#b91c1c;--warn:#a16207;
 --open:#15803d;--sub:#0f766e;--low:#a16207;--bar:#64748b;
 --c0:#1d4ed8;--c1:#c2410c;--c2:#0f766e;--c3:#7c3aed;--c4:#be185d;
 --s2:#dcfce7;--s2fg:#166534;--s1:#fef3c7;--s1fg:#92400e;--mol:#eef2f8;
 --sans:system-ui,-apple-system,"Segoe UI",Roboto,sans-serif;--mono:ui-monospace,Menlo,Consolas,monospace}
@media (prefers-color-scheme:dark){:root{--bg:#0b1020;--panel:#121a2e;--line:#26314a;--fg:#e6eaf3;--muted:#97a1b8;--accent:#7aa2ff;
 --ok:#4ade80;--check:#facc15;--new:#7aa2ff;--sus:#fb923c;--unp:#f87171;--warn:#facc15;
 --open:#4ade80;--sub:#2dd4bf;--low:#facc15;--bar:#94a3b8;
 --c0:#7aa2ff;--c1:#fb923c;--c2:#2dd4bf;--c3:#c4b5fd;--c4:#f9a8d4;
 --s2:#123524;--s2fg:#86efac;--s1:#3a2c0c;--s1fg:#fcd34d;--mol:#0e1527;color-scheme:dark}}
*{box-sizing:border-box}
body{margin:0;background:var(--bg);color:var(--fg);font-family:var(--sans);font-size:14px;line-height:1.5}
.wrap{max-width:1180px;margin:0 auto;padding:24px 16px 48px;display:flex;flex-direction:column;gap:30px}
header{border-bottom:2px solid var(--accent);padding-bottom:12px}
.brand{font-weight:700;letter-spacing:.06em;text-transform:uppercase;font-size:11px;color:var(--accent)}
h1{margin:4px 0;font-size:26px;line-height:1.2}
h2{margin:0;font-size:20px}
h3{margin:0;font-size:15px}
.muted{color:var(--muted)}
nav{position:sticky;top:0;z-index:5;background:var(--bg);border-bottom:1px solid var(--line);padding:8px 0;display:flex;gap:6px;flex-wrap:wrap}
nav a{font-size:13px;color:var(--fg);text-decoration:none;border:1px solid var(--line);border-radius:999px;padding:3px 12px}
nav a:hover{border-color:var(--accent)}
section.tool{display:flex;flex-direction:column;gap:14px;scroll-margin-top:52px}
.lead{margin:0;color:var(--muted);max-width:90ch}
.cards{display:grid;grid-template-columns:repeat(auto-fit,minmax(200px,1fr));gap:12px}
.card{background:var(--panel);border:1px solid var(--line);border-radius:10px;padding:14px;display:flex;flex-direction:column;gap:6px;min-width:0}
.card .k{font-size:12px;color:var(--muted)}
.card .v{font-size:26px;font-weight:700;font-variant-numeric:tabular-nums;line-height:1.1}
.card .v small{font-size:13px;font-weight:500;color:var(--muted)}
.two{display:grid;grid-template-columns:minmax(0,1.1fr) minmax(0,1fr);gap:16px}
@media (max-width:860px){.two{grid-template-columns:1fr}}
.panel{background:var(--panel);border:1px solid var(--line);border-radius:10px;padding:14px;min-width:0;display:flex;flex-direction:column;gap:8px}
.ph{display:flex;justify-content:space-between;align-items:center;gap:8px;flex-wrap:wrap}
.seg{display:inline-flex;flex-wrap:wrap;border:1px solid var(--line);border-radius:8px;overflow:hidden;align-self:flex-start}
.seg button{font:inherit;font-size:12px;border:0;background:var(--bg);color:var(--fg);padding:5px 11px;cursor:pointer}
.seg button[aria-pressed="true"]{background:var(--accent);color:#fff}
.dl{display:inline-flex;gap:4px}
.dl button,.btn{font:inherit;font-size:11px;border:1px solid var(--line);background:var(--bg);color:var(--fg);border-radius:6px;padding:2px 8px;cursor:pointer}
.dl button:hover,.btn:hover{border-color:var(--accent)}
button:focus-visible{outline:2px solid var(--accent);outline-offset:2px}
select{font:inherit;font-size:13px;padding:4px 8px;border:1px solid var(--line);border-radius:6px;background:var(--bg);color:var(--fg);max-width:100%}
.scroll{overflow:auto;border:1px solid var(--line);border-radius:10px;max-height:520px}
table{border-collapse:collapse;width:100%;font-size:12.5px}
th,td{padding:5px 9px;border-bottom:1px solid var(--line);text-align:left;white-space:nowrap;vertical-align:top}
th{background:var(--panel);font-weight:600;position:sticky;top:0;z-index:1;cursor:pointer;user-select:none}
td.n{font-family:var(--mono);text-align:right;font-variant-numeric:tabular-nums}
td.w{white-space:normal;min-width:260px}
td.s2{background:var(--s2);color:var(--s2fg)}td.s1{background:var(--s1);color:var(--s1fg)}
tr.sel td{background:color-mix(in srgb,var(--accent) 14%,transparent)}
tbody tr:hover td{background:color-mix(in srgb,var(--accent) 8%,transparent)}
.pill{display:inline-block;font-size:11px;font-weight:600;padding:0 7px;border-radius:999px;border:1px solid currentColor}
.legend{display:flex;flex-wrap:wrap;gap:12px;font-size:12px;color:var(--muted)}
.sw{display:inline-block;width:11px;height:11px;border-radius:50%;vertical-align:-1px;margin-right:4px}
svg{display:block;width:100%;height:auto}
#tip{position:fixed;pointer-events:none;background:var(--fg);color:var(--bg);font-size:12px;padding:6px 8px;border-radius:6px;max-width:320px;z-index:20;display:none;white-space:pre-line}
.path{font-family:var(--mono);font-size:12px;white-space:pre-wrap;word-break:break-word}
.mols{display:grid;grid-template-columns:1fr 1fr;gap:10px}
@media(max-width:700px){.mols{grid-template-columns:1fr!important}}
.mols.one{grid-template-columns:1fr}
.molbox{background:var(--mol);border:1px solid var(--line);border-radius:8px;display:flex;flex-direction:column;min-width:0}
.molbox .mh{display:flex;justify-content:space-between;align-items:center;padding:6px 8px;font-size:12px;font-weight:600}
.molbox canvas{width:100%;aspect-ratio:1/1;display:block;cursor:grab;touch-action:none}
.molbox canvas:active{cursor:grabbing}
.netlist{display:grid;grid-template-columns:repeat(auto-fit,minmax(240px,1fr));gap:10px}
.netlist a{display:block;background:var(--panel);border:1px solid var(--line);border-radius:10px;padding:12px;color:var(--fg);text-decoration:none;font-weight:600}
.netlist a:hover{border-color:var(--accent)}
.netlist a span{display:block;font-weight:400;font-size:12px;color:var(--muted)}
footer{font-size:12px;color:var(--muted);border-top:1px solid var(--line);padding-top:12px}
</style></head><body>
<div id="tip"></div>
<div class="wrap" id="app"></div>
<script id="data" type="application/json">__DATA__</script>
<script>
'use strict';
const D = JSON.parse(document.getElementById('data').textContent);
const app = document.getElementById('app');
const tip = document.getElementById('tip');
const css = v => getComputedStyle(document.documentElement).getPropertyValue(v).trim();
const esc = s => String(s == null ? '' : s).replace(/[&<>"]/g, c => ({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;'}[c]));
const num = s => (s === '' || s == null || isNaN(+s)) ? null : +s;
const f1 = v => v == null || v === '' ? '' : (+v).toFixed(1);
const f2 = v => v == null || v === '' ? '' : (+v).toFixed(2);
const slug = s => String(s).replace(/[^A-Za-z0-9]+/g, '_').replace(/^_|_$/g, '');
function el(tag, attrs, html){const e=document.createElement(tag);for(const k in (attrs||{}))e.setAttribute(k,attrs[k]);if(html!=null)e.innerHTML=html;return e;}
function showTip(ev, text){tip.textContent=text;tip.style.display='block';tip.style.left=Math.min(ev.clientX+14,innerWidth-330)+'px';tip.style.top=(ev.clientY+14)+'px';}
function hideTip(){tip.style.display='none';}
const SVGNS='http://www.w3.org/2000/svg';
function sv(tag, attrs){const e=document.createElementNS(SVGNS,tag);for(const k in attrs)e.setAttribute(k,attrs[k]);return e;}
function txt(x, y, s, anchor, extra){const t=sv('text',Object.assign({x,y,'text-anchor':anchor||'start',fill:css('--muted'),'font-size':11,'font-family':'system-ui,sans-serif'},extra||{}));t.textContent=s;return t;}

// ── downloads ──
function save(blob, name){const a=document.createElement('a');a.href=URL.createObjectURL(blob);a.download=name;document.body.appendChild(a);a.click();setTimeout(()=>{URL.revokeObjectURL(a.href);a.remove();},500);}
function svgString(s){const c=s.cloneNode(true);c.setAttribute('xmlns',SVGNS);const vb=s.viewBox.baseVal;c.setAttribute('width',vb.width);c.setAttribute('height',vb.height);return new XMLSerializer().serializeToString(c);}
function svgPng(s, name){const vb=s.viewBox.baseVal,k=3;const img=new Image();const url=URL.createObjectURL(new Blob([svgString(s)],{type:'image/svg+xml'}));
  img.onload=()=>{const c=document.createElement('canvas');c.width=vb.width*k;c.height=vb.height*k;const g=c.getContext('2d');g.drawImage(img,0,0,c.width,c.height);URL.revokeObjectURL(url);c.toBlob(b=>save(b,name+'.png'));};img.src=url;}
// buttons that download whatever getSvg() returns at click time
function dlSvg(getSvg, name){const d=el('div',{class:'dl'});const a=el('button',{type:'button',title:'Download as SVG'},'SVG'),b=el('button',{type:'button',title:'Download as PNG'},'PNG');
  a.onclick=()=>{const s=getSvg();if(s)save(new Blob([svgString(s)],{type:'image/svg+xml'}),name()+'.svg');};
  b.onclick=()=>{const s=getSvg();if(s)svgPng(s,name());};d.append(a,b);return d;}
function dlCanvas(getCanvas, name){const b=el('button',{type:'button',title:'Download as PNG'},'PNG');b.onclick=()=>getCanvas().toBlob(x=>save(x,name()+'.png'));const d=el('div',{class:'dl'});d.append(b);return d;}
function panelHead(title, ...right){const h=el('div',{class:'ph'});h.appendChild(el('h3',{},title));const r=el('div',{style:'display:flex;gap:6px;align-items:center;flex-wrap:wrap'});right.forEach(x=>x&&r.appendChild(x));h.appendChild(r);return h;}

// sortable table: cols = [{k, label, cls, fmt(row), sort(row)}]
function table(cols, rows, opts){
  opts = opts || {};
  const wrap = el('div', {class:'scroll'});
  const t = el('table'); wrap.appendChild(t);
  const thead = el('thead'), tb = el('tbody'); t.append(thead, tb);
  const tr = el('tr'); thead.appendChild(tr);
  let sortK = null, dir = 1; const data = rows.slice();
  cols.forEach(c => {const th = el('th', {}, esc(c.label)); th.onclick = () => {dir = sortK === c.k ? -dir : 1; sortK = c.k;
    data.sort((a, b) => {const x = c.sort ? c.sort(a) : a[c.k], y = c.sort ? c.sort(b) : b[c.k];
      const nx = num(x), ny = num(y); if (nx != null && ny != null) return (nx - ny) * dir;
      return String(x).localeCompare(String(y), 'en', {numeric:true}) * dir;}); draw();}; tr.appendChild(th);});
  function draw(){tb.innerHTML = '';
    data.forEach(r => {const row = el('tr'); if (opts.selected && opts.selected(r)) row.classList.add('sel');
      if (opts.onclick){row.style.cursor='pointer';row.onclick=()=>{tb.querySelectorAll('tr.sel').forEach(x=>x.classList.remove('sel'));row.classList.add('sel');opts.onclick(r);};}
      cols.forEach(c => {const td = el('td', {class: (typeof c.cls === 'function' ? c.cls(r) : c.cls) || ''}); td.innerHTML = c.fmt ? c.fmt(r) : esc(r[c.k]); row.appendChild(td);});
      tb.appendChild(row);});
    if (!data.length){const row = el('tr'); row.appendChild(el('td', {colspan: cols.length, class:'muted'}, 'No rows')); tb.appendChild(row);}}
  draw();
  return wrap;
}
function seg(options, value, onchange){
  const s = el('div', {class:'seg', role:'group'});
  options.forEach(([v, label]) => {const b = el('button', {type:'button','aria-pressed': String(v === value)}, esc(label));
    b.onclick = () => {s.querySelectorAll('button').forEach(x => x.setAttribute('aria-pressed', 'false')); b.setAttribute('aria-pressed', 'true'); onchange(v);}; s.appendChild(b);});
  return s;
}
function card(k, v, sub){return '<div class="card"><div class="k">'+esc(k)+'</div><div class="v">'+v+(sub?' <small>'+esc(sub)+'</small>':'')+'</div></div>';}

// scatter: pts [{x,y,color,hollow,r,tip}]
function scatter(pts, o){
  const W=560,H=400,L=60,R=16,T=o.title?30:14,B=46;
  const s = sv('svg', {viewBox:`0 0 ${W} ${H}`, role:'img', 'aria-label': o.title || 'chart'});
  s.appendChild(sv('rect', {x:0, y:0, width:W, height:H, fill:css('--panel')}));
  if (o.title) s.appendChild(txt(W/2, 18, o.title, 'middle', {fill:css('--fg'), 'font-size':13, 'font-weight':600}));
  const xs = pts.map(p => p.x), ys = pts.map(p => p.y);
  let x0 = Math.min(...xs), x1 = Math.max(...xs), y0 = Math.min(...ys), y1 = Math.max(...ys);
  if (o.square){x0 = y0 = Math.min(x0, y0); x1 = y1 = Math.max(x1, y1);}
  if (!isFinite(x0)){x0=0;x1=1;y0=0;y1=1;}
  const px = (x1-x0)*0.06 || 1, py = (y1-y0)*0.06 || 1; x0-=px; x1+=px; y0-=py; y1+=py;
  const X = v => L + (v-x0)/(x1-x0)*(W-L-R), Y = v => H-B - (v-y0)/(y1-y0)*(H-T-B);
  const ticks = (a, b) => {const st = Math.pow(10, Math.floor(Math.log10((b-a)/5))); const m = [1,2,5,10].find(m => (b-a)/(st*m) <= 6) * st; const out=[]; for (let v = Math.ceil(a/m)*m; v <= b; v += m) out.push(+v.toFixed(6)); return out;};
  const grid = css('--line');
  ticks(x0,x1).forEach(v => {s.appendChild(sv('line',{x1:X(v),x2:X(v),y1:T,y2:H-B,stroke:grid}));s.appendChild(txt(X(v),H-B+16,v,'middle'));});
  ticks(y0,y1).forEach(v => {s.appendChild(sv('line',{x1:L,x2:W-R,y1:Y(v),y2:Y(v),stroke:grid}));s.appendChild(txt(L-6,Y(v)+4,v,'end'));});
  if (o.diag) s.appendChild(sv('line',{x1:X(x0),y1:Y(x0),x2:X(x1),y2:Y(x1),stroke:css('--muted'),'stroke-dasharray':'4 4'}));
  s.appendChild(txt((L+W-R)/2, H-10, o.xlabel||'', 'middle'));
  s.appendChild(txt(14, (T+H-B)/2, o.ylabel||'', 'middle', {transform:`rotate(-90 14 ${(T+H-B)/2})`}));
  pts.forEach(p => {const c = sv('circle',{cx:X(p.x),cy:Y(p.y),r:p.r||5,fill:p.hollow?'none':p.color,stroke:p.color,'stroke-width':p.hollow?2:1,'fill-opacity':.85});
    c.addEventListener('mousemove', e => showTip(e, p.tip)); c.addEventListener('mouseleave', hideTip);
    if (p.onclick){c.style.cursor = 'pointer'; c.addEventListener('click', p.onclick);} s.appendChild(c);});
  if (o.legend){let lx = L + 8; o.legend.forEach(([c, label]) => {s.appendChild(sv('circle', {cx:lx+5, cy:T+12, r:5, fill:c})); const t = txt(lx+14, T+16, label, 'start', {fill:css('--fg')}); s.appendChild(t); lx += 24 + label.length*7;});}
  return s;
}

// ── 3D molecule viewer (canvas, no libraries) ──
const COV = {H:.31,He:.28,Li:1.28,B:.84,C:.76,N:.71,O:.66,F:.57,Na:1.66,Mg:1.41,Al:1.21,Si:1.11,P:1.07,S:1.05,Cl:1.02,K:2.03,Ca:1.76,Fe:1.32,Br:1.2,I:1.39};
const CPK = {H:'#f4f4f4',C:'#7a7a7a',N:'#3050f8',O:'#ff2a2a',F:'#90e050',Si:'#f0c8a0',P:'#ff8000',S:'#e6c619',Cl:'#1ff01f',Br:'#a62929',I:'#940094',B:'#ffb5b5',Na:'#ab5cf2',Mg:'#8aff00',Al:'#bfa6a6',Fe:'#e06633'};
const rad = s => COV[s] || 1.2;
// drawing styles of the 3D viewer
const STYLES = [['ballstick','ball & stick'],['licorice','licorice']];
function bondsOf(sym, xyz){const b=[];for(let i=0;i<sym.length;i++)for(let j=i+1;j<sym.length;j++){const d=Math.hypot(xyz[i][0]-xyz[j][0],xyz[i][1]-xyz[j][1],xyz[i][2]-xyz[j][2]);if(d<1.15*(rad(sym[i])+rad(sym[j])))b.push([i,j]);}return b;}
function shade(hex, f){const n=parseInt(hex.slice(1),16);let r=n>>16,g=(n>>8)&255,b=n&255;const m=x=>Math.max(0,Math.min(255,Math.round(f>1?x+(255-x)*(f-1):x*f)));return `rgb(${m(r)},${m(g)},${m(b)})`;}
const mul = (A, B) => A.map((r, i) => [0,1,2].map(j => r[0]*B[0][j] + r[1]*B[1][j] + r[2]*B[2][j]));
const rotX = a => [[1,0,0],[0,Math.cos(a),-Math.sin(a)],[0,Math.sin(a),Math.cos(a)]];
const rotY = a => [[Math.cos(a),0,Math.sin(a)],[0,1,0],[-Math.sin(a),0,Math.cos(a)]];
// a view group shares rotation and zoom between viewers (side-by-side comparison)
function ViewGroup(){this.R = mul(rotX(-0.35), rotY(0.5)); this.zoom = 1; this.style = 'ballstick'; this.viewers = []; this.redraw = () => this.viewers.forEach(v => v.draw());
  this.vib = 'off'; this.amp = 0.35; this.phase = 0;}
// imaginary-mode display of a view group: 'off', 'anim' (atoms oscillate, as in the network visualizer) or 'arrows'
const VIB = [['off','still'],['anim','animate ν₁'],['arrows','ν₁ arrows']];
const ANIMATED = new Set();
function animLoop(t){ANIMATED.forEach(g => {g.phase = Math.sin(2*Math.PI*t/900); g.redraw();}); if (ANIMATED.size) requestAnimationFrame(animLoop);}
function setVib(g, v){g.vib = v; const was = ANIMATED.size; if (v === 'anim') ANIMATED.add(g); else ANIMATED.delete(g);
  if (v === 'anim' && !was) requestAnimationFrame(animLoop); if (v !== 'anim') g.phase = 0; g.redraw();}
// controls for the imaginary mode (mode selector and amplitude in Angstrom)
function vibControls(g){const box = el('span', {style:'display:inline-flex;gap:6px;align-items:center'});
  const r = el('input', {type:'range', min:'0.1', max:'0.8', step:'0.05', value:String(g.amp), title:'amplitude (Å)', style:'width:90px'});
  r.oninput = () => {g.amp = +r.value; g.redraw();};
  box.append(seg(VIB, g.vib, v => setVib(g, v)), el('span', {class:'muted', style:'font-size:11px'}, 'amplitude'), r); return box;}
function Viewer(canvas, group){
  this.c = canvas; this.g = group; this.mols = []; group.viewers.push(this);
  let drag = null;
  canvas.addEventListener('pointerdown', e => {drag = [e.clientX, e.clientY]; canvas.setPointerCapture(e.pointerId);});
  canvas.addEventListener('pointerup', () => drag = null);
  canvas.addEventListener('pointermove', e => {
    if (drag){const dx = e.clientX - drag[0], dy = e.clientY - drag[1]; drag = [e.clientX, e.clientY];
      group.R = mul(mul(rotY(dx*0.01), rotX(dy*0.01)), group.R); group.redraw(); return;}
    const h = this.hit(e); if (h) showTip(e, h); else hideTip();});
  canvas.addEventListener('pointerleave', hideTip);
  canvas.addEventListener('wheel', e => {e.preventDefault(); group.zoom = Math.max(0.3, Math.min(4, group.zoom * (e.deltaY < 0 ? 1.1 : 1/1.1))); group.redraw();}, {passive:false});
  new ResizeObserver(() => this.draw()).observe(canvas);
}
// mols: [{sym, xyz, color (null = element colors), alpha, label}]
Viewer.prototype.set = function(mols){this.mols = mols.map(m => Object.assign({bonds: bondsOf(m.sym, m.xyz)}, m)); this.draw();};
Viewer.prototype.draw = function(){
  const c = this.c, dpr = window.devicePixelRatio || 1, w = c.clientWidth, h = c.clientHeight; if (!w) return;
  c.width = Math.round(w*dpr); c.height = Math.round(h*dpr);
  const g = c.getContext('2d'); g.setTransform(dpr,0,0,dpr,0,0);
  g.fillStyle = css('--mol'); g.fillRect(0, 0, w, h);
  const pad = 0.8;
  let ext = 1; this.mols.forEach(m => m.xyz.forEach(p => ext = Math.max(ext, Math.hypot(...p) + pad)));
  if (this.ext) ext = this.ext + pad;  // common scale for the viewers of one column
  const sc = this.g.zoom * Math.min(w, h) / (2.2*ext), R = this.g.R, items = [];
  this.proj = [];
  const vib = this.g.vib, arrows = [];
  this.mols.forEach((m, mi) => {
    const X = m.mode && vib === 'anim' ? m.xyz.map((p, i) => p.map((x, k) => x + this.g.amp*this.g.phase*m.mode[i][k])) : m.xyz;
    const prj = p => {const q = [0,1,2].map(i => R[i][0]*p[0] + R[i][1]*p[1] + R[i][2]*p[2]); return [w/2 + q[0]*sc, h/2 - q[1]*sc, q[2]];};
    if (m.mode && vib === 'arrows') m.xyz.forEach((p, i) => {const n = Math.hypot(...m.mode[i]); if (n < 0.08) return;
      arrows.push({m, a: prj(p), b: prj(p.map((x, k) => x + 2.2*this.g.amp*m.mode[i][k]))});});
    const P = X.map(p => {const q = [0,1,2].map(i => R[i][0]*p[0] + R[i][1]*p[1] + R[i][2]*p[2]); return [w/2 + q[0]*sc, h/2 - q[1]*sc, q[2]];});
    const st = this.g.style, ms = m.scale || 1;
    const ar = s => st === 'licorice' ? 0.17 : 0.22 + 0.35*rad(s);
    m.sym.forEach((s, i) => {const r = ar(s) * sc * ms;
      items.push({z: P[i][2], kind: 'a', m, i, P, r});
      this.proj.push({x:P[i][0], y:P[i][1], r: Math.max(r, 6), label: `${m.label}: ${s}${i+1}`});});
    m.bonds.forEach(([i, j]) => items.push({z: (P[i][2] + P[j][2])/2 - 0.01, kind: 'b', m, i, j, P}));
  });
  // the counterpart of an overlay is drawn over the reference so that it never hides behind it
  items.sort((a, b) => (this.mols.indexOf(a.m) - this.mols.indexOf(b.m)) || (a.z - b.z));
  const st = this.g.style;
  const bw = m => (st === 'licorice' ? 0.34*sc : Math.max(2, 0.16*sc)) * (m.scale || 1);
  items.forEach(it => {const m = it.m; g.globalAlpha = m.alpha == null ? 1 : m.alpha;
    if (it.kind === 'b'){const a = it.P[it.i], b = it.P[it.j], mx = (a[0]+b[0])/2, my = (a[1]+b[1])/2;
      g.lineCap = 'round'; g.lineWidth = bw(m);
      [[a, it.i], [b, it.j]].forEach(([p, k]) => {const col = m.color || CPK[m.sym[k]] || '#ff1493';
        g.strokeStyle = shade(col, 0.85); g.beginPath(); g.moveTo(p[0], p[1]); g.lineTo(mx, my); g.stroke();});
    } else {const p = it.P[it.i], col = m.color || CPK[m.sym[it.i]] || '#ff1493';
      const gr = g.createRadialGradient(p[0]-it.r*0.35, p[1]-it.r*0.35, it.r*0.1, p[0], p[1], it.r);
      gr.addColorStop(0, shade(col, 1.45)); gr.addColorStop(1, shade(col, 0.7));
      g.fillStyle = gr; g.beginPath(); g.arc(p[0], p[1], it.r, 0, 2*Math.PI); g.fill();
      if (st !== 'licorice'){g.lineWidth = 0.8; g.strokeStyle = shade(col, 0.45); g.stroke();}}
  });
  g.globalAlpha = 1;
  // imaginary-mode arrows on top of the atoms
  arrows.forEach(({m, a, b}) => {const col = m.color || css('--fg'); g.globalAlpha = m.alpha == null ? 0.95 : m.alpha;
    g.strokeStyle = col; g.fillStyle = col; g.lineWidth = Math.max(1.5, 0.07*sc); g.lineCap = 'round';
    const dx = b[0] - a[0], dy = b[1] - a[1], L = Math.hypot(dx, dy); if (L < 3) return;
    const ux = dx/L, uy = dy/L, hl = Math.min(L*0.4, Math.max(7, 0.22*sc));
    g.beginPath(); g.moveTo(a[0], a[1]); g.lineTo(b[0] - ux*hl*0.8, b[1] - uy*hl*0.8); g.stroke();
    g.beginPath(); g.moveTo(b[0], b[1]); g.lineTo(b[0] - ux*hl - uy*hl*0.45, b[1] - uy*hl + ux*hl*0.45);
    g.lineTo(b[0] - ux*hl + uy*hl*0.45, b[1] - uy*hl - ux*hl*0.45); g.closePath(); g.fill();});
  g.globalAlpha = 1;
};
Viewer.prototype.hit = function(e){const b = this.c.getBoundingClientRect(), x = e.clientX - b.left, y = e.clientY - b.top; let best = null;
  (this.proj||[]).forEach(p => {const d = Math.hypot(p.x - x, p.y - y); if (d < p.r && (!best || d < best.d)) best = {d, label: p.label};}); return best && best.label;};

const LEVCOL = ['--c0','--c1','--c2','--c3','--c4'];
const VERD = {high:['--unp','high risk'], medium:['--check','medium risk'], low:['--new','low risk'], conformer:['--c2','conformer of confirmed'], vdw:['--c3','vdW complex'], confirmed:['--ok','confirmed']};
const CLS = {open:['--open','open'], submerged:['--sub','submerged'], low:['--low','low barrier'], barrier:['--bar','barrier']};
const QN = {DE:'TS energy', de:'TS energy', fwd:'forward barrier', rev:'reverse barrier', rxn:'reaction energy'};
const pill = (map, v) => {const m = map[v] || ['--muted', v]; return `<span class="pill" style="color:var(${m[0]})">${esc(m[1])}</span>`;};
const simCls = v => v === 'S-2' ? 's2' : v === 'S-1' ? 's1' : '';

// ── header / nav ──
const nav = [];
app.appendChild(el('header', {}, `<div class="brand">__VERSION__ · dashboard</div><h1>${esc(D.title)}</h1>` + (D.subtitle ? `<div class="muted">${esc(D.subtitle)}</div>` : '')));
const navEl = el('nav'); app.appendChild(navEl);

// ── 1. screening ──
if (D.screening){
  const S = D.screening, ref = S.ref;
  nav.push(['scr', 'Multilevel screening']);
  const sec = el('section', {class:'tool', id:'scr'}); app.appendChild(sec);
  sec.appendChild(el('h2', {}, 'Multilevel screening'));
  sec.appendChild(el('p', {class:'lead'}, `${esc(S.title)}. Reference: <b>${esc(ref)}</b>. Reactions are matched by TS and path topology (Stage 1) and by path symmRMSD (Stage 2): <b>S-2</b> = RMSD ≤ 0.20 Å, <b>S-1</b> = same topology, larger RMSD. Errors are computed on the S-2 pairs (kcal/mol).`));
  const get = (lv, sub, q) => S.stats.find(r => r.level === lv && r.subset === sub && r.quantity === q);
  const npairs = (lv, m) => S.pairs.filter(p => p.level_a === ref && p.level_b === lv && p.match === m).length;
  let c = '<div class="cards">';
  S.levels.forEach((lv, i) => {const fw = get(lv, 'all', 'fwd'), rv = get(lv, 'all', 'rev'), rx = get(lv, 'all', 'rxn');
    c += `<div class="card"><div class="k"><span class="sw" style="background:var(${LEVCOL[i%5]})"></span>${esc(lv)} vs ${esc(ref)}</div>`+
      `<div class="v">${fw ? f2(fw.MAE) : '–'} <small>MAE forward barrier</small></div>`+
      `<div class="k">reverse barrier MAE ${rv ? f2(rv.MAE) : '–'} · reaction energy MAE ${rx ? f2(rx.MAE) : '–'}<br>${npairs(lv,'S-2')} S-2 pairs · ${npairs(lv,'S-1')} S-1 pairs</div></div>`;});
  sec.insertAdjacentHTML('beforeend', c + '</div>');

  const two = el('div', {class:'two'}); sec.appendChild(two);
  const pp = el('div', {class:'panel'}); two.appendChild(pp);
  const Q = [['DE','TS energy'],['fwd','forward barrier'],['rev','reverse barrier'],['rxn','reaction energy']];
  let q = 'fwd', psvg = null; const box = el('div');
  pp.appendChild(panelHead('Parity vs reference (S-2 pairs)', dlSvg(() => psvg, () => 'parity_' + q + '_' + slug(S.levels.join('_')) + '_vs_' + slug(ref))));
  pp.appendChild(seg(Q, q, v => {q = v; drawP();})); pp.appendChild(box);
  function drawP(){box.innerHTML = '';
    const pts = [];
    S.pairs.filter(p => p.level_a === ref && S.levels.includes(p.level_b) && p.match === 'S-2').forEach(p => {
      const x = num(p[q+'_a']), y = num(p[q+'_b']); if (x == null || y == null) return;
      const i = S.levels.indexOf(p.level_b);
      pts.push({x, y, color: css(LEVCOL[i%5]),
        tip: `${p.level_b} TS${p.TS_b} ↔ ${ref} TS${p.TS_a} (${p.type}, S-2, RMSD ${(+p.rmsd_ts).toFixed(3)} Å)\n${QN[q]}: ${ref} ${f2(x)} · ${p.level_b} ${f2(y)} (Δ ${f2(y-x)})`});});
    psvg = scatter(pts, {square:true, diag:true, title: QN[q] + ', S-2 pairs', xlabel: ref + ' (kcal/mol)', ylabel: S.levels.join(', ') + ' (kcal/mol)',
      legend: S.levels.map((lv, i) => [css(LEVCOL[i%5]), lv])});
    box.appendChild(psvg);}
  drawP();

  const sp = el('div', {class:'panel'}); two.appendChild(sp);
  sp.appendChild(panelHead('Statistics by reaction type (S-2 pairs, kcal/mol)'));
  const SUB = {all:'all', iso:'isomerization', diss:'dissociation', bipr:'bimolecular'};
  sp.appendChild(table([{k:'level',label:'level'},{k:'subset',label:'reactions',fmt:r=>esc(SUB[r.subset]||r.subset)},{k:'quantity',label:'quantity',fmt:r=>esc(QN[r.quantity]||r.quantity)},{k:'n',label:'n',cls:'n'},
    {k:'MAE',label:'MAE',cls:'n'},{k:'MSE',label:'MSE',cls:'n'},{k:'RMSE',label:'RMSE',cls:'n'},{k:'max',label:'max',cls:'n'}], S.stats.filter(r => r.quantity !== 'de')));

  if (S.matches.header.length){
    sec.appendChild(el('h3', {}, 'Matched reactions across levels'));
    const H = S.matches.header, rows = S.matches.rows.map(r => Object.fromEntries(H.map((h, i) => [h, r[i]])));
    const lab = h => h.startsWith('match_') ? h.slice(6).replace('_vs_', ' vs ') : h.endsWith('_TS') ? h.slice(0, -3) + ' TS' : h.endsWith('_DE') ? h.slice(0, -3) + ' ΔE' : h;
    sec.appendChild(table(H.map(h => ({k:h, label:lab(h), cls: r => h.startsWith('match_') ? simCls(r[h]) : (h.endsWith('_DE') ? 'n' : '')})), rows));
  }

  // 3D structures of the S-2 / S-1 pairs
  if (S.structures && S.structures.length){
    const ST = S.structures;
    sec.appendChild(el('h3', {}, 'S-2 and S-1 pairs: 3D structures'));
    sec.appendChild(el('p', {class:'lead', style:'font-size:13px'}, `Pick a pair to compare the TS of ${esc(ref)} and the end points of its reaction (reactant and product, MIN or fragments) with the counterpart. Drag to rotate, wheel to zoom; every view turns together. <i>Overlay</i> draws the counterpart (superimposed by Kabsch, smaller atoms in a single colour) over the reference. The end points are oriented like the reference TS.`));
    const lp = el('div', {class:'panel'}), vp = el('div', {class:'panel', style:'margin-top:12px'}); sec.append(lp, vp);
    let filt = 'all', mode = 'side', cur = ST[0];
    const tbox = el('div');
    lp.appendChild(panelHead('Pairs', seg([['all','all (' + ST.length + ')'], ['S-2','S-2 (' + ST.filter(p => p.match === 'S-2').length + ')'], ['S-1','S-1 (' + ST.filter(p => p.match === 'S-1').length + ')']], filt, v => {filt = v; drawList();})));
    lp.appendChild(tbox);
    function drawList(){tbox.innerHTML = '';
      tbox.appendChild(table([{k:'reaction',label:'reaction'},{k:'ts_ref',label:ref+' TS',cls:'n'},{k:'level',label:'level'},{k:'ts',label:'TS',cls:'n'},
        {k:'match',label:'match',cls:r=>simCls(r.match)},{k:'rmsd_ts',label:'RMSD TS (Å)',cls:'n',fmt:r=>(+r.rmsd_ts).toFixed(4)},{k:'rmsd_max',label:'RMSD path (Å)',cls:'n',fmt:r=>(+r.rmsd_max).toFixed(4)}],
        ST.filter(p => filt === 'all' || p.match === filt), {onclick: p => {cur = p; drawMol();}, selected: p => p === cur}));}
    const info = el('div', {class:'muted', style:'font-size:12px'});
    const grp = new ViewGroup();
    const mols = el('div', {class:'mols'});
    const boxes = [];  // reused canvases + viewers
    const box = k => {if (!boxes[k]){const b = el('div', {class:'molbox'}); const h = el('div', {class:'mh'}); const cv = el('canvas'); b.append(h, cv);
      boxes[k] = {b, h, cv, v: new Viewer(cv, grp)};} return boxes[k];};
    const hasEnds = ST.some(p => p.ends && p.ends.length);
    let path = hasEnds ? 'path' : 'ts';
    const name = p => `${slug(ref)}_TS${p.ts_ref}_${slug(p.level)}_TS${p.ts}`;
    const reset = el('button', {type:'button', class:'btn'}, 'Reset view');
    reset.onclick = () => {const g = new ViewGroup(); grp.R = g.R; grp.zoom = 1; grp.redraw();};
    const ctl = el('div', {style:'display:flex;flex-wrap:wrap;gap:8px;align-items:center'});
    ctl.appendChild(seg([['side','side by side'],['overlay','overlay']], mode, v => {mode = v; drawMol();}));
    if (hasEnds) ctl.appendChild(seg([['path','reactant · TS · product'],['ts','TS only']], path, v => {path = v; drawMol();}));
    ctl.appendChild(seg(STYLES, grp.style, v => {grp.style = v; grp.redraw();}));
    if (ST.some(p => p.mode || p.mode_ref)) ctl.appendChild(vibControls(grp));
    ctl.appendChild(reset);
    vp.appendChild(panelHead('Structures'));
    vp.appendChild(ctl); vp.appendChild(info); vp.appendChild(mols);
    vp.appendChild(el('div', {class:'legend'}, ['C','H','O','N','S','Si'].map(s => `<span><span class="sw" style="background:${CPK[s]};border:1px solid var(--line)"></span>${s}</span>`).join('')));
    function drawMol(){
      const p = cur; if (!p) return;
      const i = S.levels.indexOf(p.level), col = css(LEVCOL[(i < 0 ? 0 : i) % 5]);
      const ends = path === 'path' ? (p.ends || []) : [];
      info.innerHTML = `<b style="color:var(--fg)">${esc(p.reaction)}</b> (${esc(p.type)}) · <span class="pill" style="color:var(${p.match==='S-2'?'--ok':'--check'})">${p.match}</span> · RMSD TS ${(+p.rmsd_ts).toFixed(4)} Å, path ${(+p.rmsd_max).toFixed(4)} Å<br>` +
        `${esc(ref)} TS${p.ts_ref}: ΔE ${f2(p.de_ref)} kcal/mol, ν ${p.nu_ref} cm⁻¹ · ${esc(p.level)} TS${p.ts}: ΔE ${f2(p.de)} kcal/mol, ν ${p.nu} cm⁻¹` +
        ends.map(e => `<br>${e.side === 'left' ? 'reactant' : 'product'}: ${esc(ref)} ${esc(e.id_ref)} ΔE ${f2(e.de_ref)} · ${esc(p.level)} ${esc(e.id)} ΔE ${f2(e.de)} kcal/mol · RMSD ${(+e.rmsd).toFixed(4)} Å`).join('');
      // columns: [left end], TS, [right end]
      const L = ends.find(e => e.side === 'left'), R = ends.find(e => e.side === 'right');
      const cols = [];
      if (L) cols.push({tag: 'reactant', a: [L.symbols_ref, L.xyz_ref, ref + ' ' + L.id_ref], b: [L.symbols, L.xyz, p.level + ' ' + L.id]});
      cols.push({tag: 'TS', a: [p.symbols_ref, p.xyz_ref, ref + ' TS' + p.ts_ref, p.mode_ref], b: [p.symbols, p.xyz, p.level + ' TS' + p.ts, p.mode]});
      if (R) cols.push({tag: 'product', a: [R.symbols_ref, R.xyz_ref, ref + ' ' + R.id_ref], b: [R.symbols, R.xyz, p.level + ' ' + R.id]});
      // same scale for both levels of a column (reactant, TS, product)
      cols.forEach(c => {c.ext = 0; [c.a, c.b].forEach(m => m[1].forEach(q => c.ext = Math.max(c.ext, Math.hypot(...q))));});
      mols.innerHTML = ''; grp.viewers.forEach(v => v.mols = []);
      const head = (bx, html, fname) => {bx.h.innerHTML = `<span>${html}</span>`; bx.h.appendChild(dlCanvas(() => bx.cv, () => fname));};
      let k = 0;
      if (mode === 'side'){
        mols.style.gridTemplateColumns = `repeat(${cols.length}, 1fr)`;
        // first row: reference; second row: the other level
        cols.forEach(c => {const bx = box(k++); head(bx, `${esc(c.a[2])} <span class="muted">(${c.tag})</span>`, name(p) + '_' + c.tag + '_' + slug(ref));
          mols.append(bx.b); bx.v.ext = c.ext; bx.v.set([{sym: c.a[0], xyz: c.a[1], label: c.a[2], mode: c.a[3]}]);});
        cols.forEach(c => {const bx = box(k++); head(bx, `<span style="color:${col}">${esc(c.b[2])}</span> <span class="muted">(${c.tag})</span>`, name(p) + '_' + c.tag + '_' + slug(p.level));
          mols.append(bx.b); bx.v.ext = c.ext; bx.v.set([{sym: c.b[0], xyz: c.b[1], label: c.b[2], mode: c.b[3]}]);});
      } else {
        mols.style.gridTemplateColumns = `repeat(${cols.length}, 1fr)`;
        cols.forEach(c => {const bx = box(k++); head(bx, `${esc(c.a[2])} + <span style="color:${col}">${esc(c.b[2])}</span>`, name(p) + '_' + c.tag + '_overlay');
          mols.append(bx.b); bx.v.ext = c.ext;
          bx.v.set([{sym: c.a[0], xyz: c.a[1], label: c.a[2], mode: c.a[3]}, {sym: c.b[0], xyz: c.b[1], color: col, alpha: 0.75, scale: 0.6, label: c.b[2], mode: c.b[3]}]);});
      }
      grp.redraw();
    }
    drawList(); drawMol();
  }
}

// ── 2. audits ──
D.audits.forEach((A, ai) => {
  const id = 'aud' + ai; nav.push([id, 'MLIP audit ' + A.label]);
  const sec = el('section', {class:'tool', id}); app.appendChild(sec);
  const ref = A.against[0];
  sec.appendChild(el('h2', {}, 'MLIP hallucination audit: ' + esc(A.label)));
  sec.appendChild(el('p', {class:'lead'}, (ref ? `TSs of ${esc(A.label)} compared with <b>${esc(ref)}</b>. <i>Confirmed</i> = S-2 counterpart in ${esc(ref)}: already validated, never a hallucination. <i>Conformer of confirmed</i> = conformer (TSinfo) of a confirmed TS with the same end points: another path through a conformer, not a hallucination. <i>vdW complex</i> = rearrangement of a bimolecular van der Waals complex (same molecules on both sides and in the TS, TS at most 5 kcal/mol above the complex), not a hallucination. ` : '') +
    `Every other TS gets a <b>hallucination score</b>, the sum of its reasons: evidence in the TS itself weighs most (critical flags, radical pair or bare atom in the TS geometry, TS almost identical to one of its minima, imaginary mode that does or does not lead to the end points), flags of its end points weigh little, and an S-2 counterpart in another level subtracts. Being absent from the reference is not scored (the match column shows it). Risk: high ≥ 3, medium ≥ 1, low below.`));
  const RV = ['high','medium','low','vdw','conformer','confirmed'];
  const isRel = r => r.relevant === '1';
  let relOnly = false;
  const top = el('div', {style:'display:flex;gap:10px;align-items:center;flex-wrap:wrap;margin:6px 0 10px'}); sec.appendChild(top);
  top.appendChild(el('span', {class:'muted', style:'font-size:13px'}, 'Show:'));
  const nrel = A.ts.filter(isRel).length;
  top.appendChild(seg([['all','all TSs (' + A.ts.length + ')'], ['rel','RXNet.rel only (' + nrel + ')']], 'all', v => {relOnly = v === 'rel'; drawAll();}));
  const cardsBox = el('div'); sec.appendChild(cardsBox);
  const p2 = el('div', {class:'panel'}); sec.appendChild(p2);
  p2.appendChild(panelHead('Candidates for DFT validation'));
  p2.appendChild(el('div', {class:'muted', style:'font-size:12px'}, 'Every TS that is not confirmed, by hallucination score, then relevant network, KMC flux and energy. ORCA inputs in dft/&lt;level&gt;_TSn/.'));
  const cbox = el('div'); p2.appendChild(cbox);
  sec.appendChild(el('h3', {}, 'Verdict per TS'));
  sec.appendChild(el('p', {class:'muted', style:'font-size:13px;margin:0 0 6px'}, 'Click a TS to see it in 3D below.'));
  let vf = 'all'; const vsegBox = el('div'), tb = el('div'); sec.append(vsegBox, tb);
  const S3 = A.structures || {};
  let cur = A.ts.find(r => r.verdict === 'high') || A.ts[0];
  const v3 = el('div', {class:'panel', style:'margin-top:12px'}); sec.appendChild(v3);
  const rows = () => A.ts.filter(r => !relOnly || isRel(r));
  const reasons = r => r.verdict === 'confirmed' ? esc(r.partners) + (r.flags || r.end_flags ? ` <span class="muted">(flags: ${esc([r.flags, r.end_flags].filter(Boolean).join('; '))})</span>` : '') :
    (r.reasons || '').split('; ').filter(Boolean).map(x => {const m = x.match(/^([+-][\d.]+)\s(.*)$/); return m ? `<b>${m[1]}</b> ${esc(m[2])}` : esc(x);}).join('<br>');
  function drawAll(){
    const R = rows(), cnt = {}; R.forEach(r => cnt[r.verdict] = (cnt[r.verdict]||0) + 1);
    let c = '<div class="cards">' + card(relOnly ? 'TSs in RXNet.rel' : 'audited TSs', R.length);
    RV.forEach(v => {if (cnt[v]) c += card(VERD[v][1], `<span style="color:var(${VERD[v][0]})">${cnt[v]}</span>`);});
    const cand = A.cand.filter(r => !relOnly || isRel(r));
    c += card('DFT candidates', cand.length, 'with ORCA inputs') + '</div>';
    cardsBox.innerHTML = c;
    cbox.innerHTML = '';
    cbox.appendChild(table([{k:'priority',label:'#',cls:'n'},{k:'ts',label:'TS',fmt:r=>'TS'+esc(r.ts)},{k:'reaction',label:'reaction'},{k:'de',label:'ΔE',cls:'n',fmt:r=>f1(r.de)},
      {k:'nu1',label:'ν₁',cls:'n'},{k:'verdict',label:'risk',fmt:r=>pill(VERD,r.verdict)},{k:'score',label:'score',cls:'n'},{k:'kmc_flux',label:'flux',cls:'n',fmt:r=>isRel(r)?esc(r.kmc_flux):''}], cand,
      {onclick: r => {cur = A.ts.find(x => x.ts === r.ts); drawT(); draw3(); v3.scrollIntoView({behavior:'smooth', block:'nearest'});}}));
    vsegBox.innerHTML = '';
    if (vf !== 'all' && !cnt[vf]) vf = 'all';
    vsegBox.appendChild(seg([['all','all']].concat(RV.filter(v => cnt[v]).map(v => [v, VERD[v][1] + ' (' + cnt[v] + ')'])), vf, v => {vf = v; drawT();}));
    drawT();
  }
  function drawT(){tb.innerHTML = '';
    const order = {high:0, medium:1, low:2, vdw:3, conformer:4, confirmed:5};
    const R = rows().filter(r => vf === 'all' || r.verdict === vf).sort((a, b) => (order[a.verdict] - order[b.verdict]) || ((num(b.score)||0) - (num(a.score)||0)) || (num(a.de) - num(b.de)));
    tb.appendChild(table([{k:'ts',label:'TS',cls:'n'},{k:'reaction',label:'reaction'},{k:'de',label:'ΔE',cls:'n',fmt:r=>f1(r.de)},{k:'nu1',label:'ν₁',cls:'n'},
      {k:'kmc_flux',label:'KMC flux',cls:'n',fmt:r=>isRel(r)?esc(r.kmc_flux):''},{k:'status',label:'match',cls:r=>simCls(r.status)},{k:'verdict',label:'verdict',fmt:r=>pill(VERD,r.verdict)},
      {k:'score',label:'score',cls:'n'},{k:'reasons',label:'reasons / counterpart',cls:'w',fmt:reasons}],
      R, {onclick: r => {cur = r; draw3();}, selected: r => r === cur}));}

  // 3D view of the selected TS with its end points (and its counterpart in the reference)
  const grp = new ViewGroup(); const boxes = [];
  const box = k => {if (!boxes[k]){const b = el('div', {class:'molbox'}); const h = el('div', {class:'mh'}); const cv = el('canvas'); b.append(h, cv);
    boxes[k] = {b, h, cv, v: new Viewer(cv, grp)};} return boxes[k];};
  let mode = 'side', path = 'path';
  const info = el('div', {class:'muted', style:'font-size:12px'}), mols = el('div', {class:'mols'}), ctl = el('div', {style:'display:flex;flex-wrap:wrap;gap:8px;align-items:center'});
  const reset = el('button', {type:'button', class:'btn'}, 'Reset view');
  reset.onclick = () => {const g = new ViewGroup(); grp.R = g.R; grp.zoom = 1; grp.redraw();};
  ctl.append(seg([['side','side by side'],['overlay','overlay']], mode, v => {mode = v; draw3();}),
    seg([['path','reactant · TS · product'],['ts','TS only']], path, v => {path = v; draw3();}),
    seg(STYLES, grp.style, v => {grp.style = v; grp.redraw();}));
  if (Object.values(S3).some(t => t.mode || (t.partner && t.partner.mode))) ctl.appendChild(vibControls(grp));
  ctl.appendChild(reset);
  v3.append(panelHead('TS structure'), ctl, info, mols,
    el('div', {class:'legend'}, ['C','H','O','N','S','Si'].map(s => `<span><span class="sw" style="background:${CPK[s]};border:1px solid var(--line)"></span>${s}</span>`).join('')));
  function draw3(){
    const r = cur; if (!r) return; const st = S3[r.ts];
    tb.querySelectorAll('tr').forEach(tr => tr.classList.toggle('sel', tr.firstChild && tr.firstChild.textContent === String(r.ts)));
    const P = st && st.partner, pcol = css('--c0');
    info.innerHTML = `<b style="color:var(--fg)">${esc(A.label)} TS${r.ts}: ${esc(r.reaction)}</b> · ΔE ${f1(r.de)} kcal/mol · ν₁ ${esc(r.nu1)} cm⁻¹ · ${pill(VERD, r.verdict)}${r.score ? ' score <b>' + esc(r.score) + '</b>' : ''}` +
      (P ? ` · ${esc(P.level || ref)} TS${P.ts} (${P.match}): ΔE ${f1(P.de)}, ν₁ ${P.nu1} cm⁻¹` : (ref && mode === 'overlay' ? ` · <i>no counterpart in ${esc(ref)} to overlay</i>` : '')) + `<div style="margin-top:4px">${reasons(r)}</div>`;
    mols.innerHTML = ''; grp.viewers.forEach(v => v.mols = []);
    if (!st){mols.appendChild(el('div', {class:'muted'}, 'No structures (structures.json is missing; rerun amk_audit_mlip.py).')); return;}
    const ends = path === 'path' ? st.ends : [];
    const L = ends.find(e => e.side === 'left'), Rt = ends.find(e => e.side === 'right');
    const cols = [];
    if (L) cols.push({tag:'reactant', m:[L.symbols, L.xyz, A.label + ' ' + L.id], sub: 'ΔE ' + f1(L.de)});
    cols.push({tag:'TS', m:[st.symbols, st.xyz, A.label + ' TS' + r.ts, st.mode], sub: '', over: P && mode === 'overlay' ? [P.symbols, P.xyz, (P.level || ref) + ' TS' + P.ts, P.mode] : null});
    if (Rt) cols.push({tag:'product', m:[Rt.symbols, Rt.xyz, A.label + ' ' + Rt.id], sub: 'ΔE ' + f1(Rt.de)});
    if (P && mode === 'side') cols.push({tag: P.match === 'conformer' ? 'confirmed conformer' : 'reference TS', m:[P.symbols, P.xyz, (P.level || ref) + ' TS' + P.ts, P.mode], sub: P.match === 'conformer' ? '' : P.match, refcol: true});
    const ext = Math.max(...cols.flatMap(c => [c.m].concat(c.over ? [c.over] : []).flatMap(m => m[1].map(q => Math.hypot(...q)))));
    mols.style.gridTemplateColumns = `repeat(${cols.length}, 1fr)`;
    cols.forEach((c, k) => {const bx = box(k);
      bx.h.innerHTML = `<span>${c.refcol ? `<span style="color:${pcol}">${esc(c.m[2])}</span>` : esc(c.m[2])}${c.over ? ` + <span style="color:${pcol}">${esc(c.over[2])}</span>` : ''} <span class="muted">(${c.tag}${c.sub ? ', ' + esc(c.sub) : ''})</span></span>`;
      bx.h.appendChild(dlCanvas(() => bx.cv, () => slug(A.label) + '_TS' + r.ts + '_' + slug(c.tag) + (c.over ? '_overlay' : '')));
      mols.appendChild(bx.b); bx.v.ext = ext;
      bx.v.set([{sym: c.m[0], xyz: c.m[1], label: c.m[2], mode: c.m[3]}].concat(c.over ? [{sym: c.over[0], xyz: c.over[1], color: pcol, alpha: 0.75, scale: 0.6, label: c.over[2], mode: c.over[3]}] : []));});
    grp.redraw();
  }
  drawAll(); draw3();
  if (A.flags.length){
    sec.appendChild(el('h3', {}, 'Flags per species'));
    sec.appendChild(table([{k:'kind',label:'kind'},{k:'id',label:'id',cls:'n'},{k:'flag',label:'flag'},{k:'severity',label:'severity',fmt:r=>`<span class="pill" style="color:var(${r.severity==='critical'?'--unp':'--warn'})">${esc(r.severity)}</span>`},{k:'detail',label:'detail',cls:'w'}], A.flags));
  }
});

// ── 3. submerged ──
if (D.submerged){
  const S = D.submerged, LV = S.levels;
  nav.push(['sub', 'Submerged barriers']);
  const sec = el('section', {class:'tool', id:'sub'}); app.appendChild(sec);
  sec.appendChild(el('h2', {}, 'Submerged barriers'));
  sec.appendChild(el('p', {class:'lead'}, 'Effective barrier = highest TS of the best (minimax) path minus the energy of the entrance asymptote, in kcal/mol. <i>open</i>: barrier below the entrance and exothermic target, accessible at ~10 K. Channels are matched across levels by the bond graph of the entrance and of the target.'));
  const ents = {}; const T = {};
  const tname = r => r.target_name || r.target.replace(/\s*\[.*\]$/, '');
  LV.forEach(lv => (S.channels[lv] || []).forEach(r => {
    const ek = r.entrance_key || r.entrance, tk = r.target_key || tname(r);
    ents[ek] = ents[ek] || {name: r.entrance, E: {}}; ents[ek].E[lv] = num(r.E_entrance);
    const k = ek + '||' + tk; T[k] = T[k] || {ek, tk, name: tname(r), kind: r.kind, lv: {}};
    const old = T[k].lv[lv], b = num(r.barrier) ?? -1e9;
    if (!old || b < (num(old.barrier) ?? -1e9)) T[k].lv[lv] = r;}));
  const bkey = r => num(r.barrier) ?? -1e9;
  const entList = Object.keys(ents).map(k => ({k, ...ents[k], best: Math.min(...Object.values(T).filter(t => t.ek === k).flatMap(t => Object.values(t.lv).map(bkey)))}));
  entList.sort((a, b) => a.best - b.best);
  const ctl = el('div', {style:'display:flex;gap:10px;align-items:center;flex-wrap:wrap'}); sec.appendChild(ctl);
  ctl.appendChild(el('label', {for:'entsel'}, 'Entrance asymptote:'));
  const sel = el('select', {id:'entsel'}); entList.forEach(e => sel.appendChild(el('option', {value:e.k}, esc(e.name) + '  (' + LV.map(l => e.E[l] == null ? '–' : f1(e.E[l])).join(' / ') + ')')));
  ctl.appendChild(sel);
  let show = 'low';
  ctl.appendChild(seg([['open','open only'],['low','open and low barrier'],['all','all']], show, v => {show = v; drawS();}));
  const ecards = el('div'); sec.appendChild(ecards);
  const two = el('div', {class:'two'}); sec.appendChild(two);
  const tp = el('div', {class:'panel'}), pp = el('div', {class:'panel'}); two.append(tp, pp);
  sec.appendChild(el('div', {class:'legend'}, Object.keys(CLS).map(c => `<span><span class="sw" style="background:var(${CLS[c][0]})"></span>${CLS[c][1]}</span>`).join('') + '<span>– = channel not connected at that level</span>'));
  function cell(r){if (!r) return '<span class="muted">–</span>'; const m = CLS[r.class] || ['--muted', r.class];
    return `<span style="color:var(${m[0]});font-weight:600">${r.barrier === '' ? 'no TS' : (num(r.barrier) >= 0 ? '+' : '') + f1(r.barrier)}</span>`;}
  function drawS(){
    const ek = sel.value, e = ents[ek];
    ecards.innerHTML = '<div class="cards">' + LV.map(l => {const rows = (S.channels[l]||[]).filter(r => (r.entrance_key||r.entrance) === ek);
      const no = rows.filter(r => r.class === 'open').length;
      return card(l + ': entrance at ' + (e.E[l] == null ? '–' : f1(e.E[l]) + ' kcal/mol'), rows.length ? no : '–', rows.length ? 'open channels of ' + rows.length : 'entrance missing');}).join('') + '</div>';
    const keep = {open:['open'], low:['open','submerged','low'], all:['open','submerged','low','barrier']}[show];
    const rows = Object.values(T).filter(t => t.ek === ek && Object.values(t.lv).some(r => keep.includes(r.class)))
      .map(t => ({...t, best: Math.min(...Object.values(t.lv).map(bkey))})).sort((a, b) => a.best - b.best);
    tp.innerHTML = ''; tp.appendChild(panelHead('Channels from ' + esc(e.name)));
    tp.appendChild(table([{k:'name',label:'target',fmt:r=>esc(r.name)+(r.kind==='asym'?'':' <span class="muted">(min.)</span>')}].concat(
      LV.map(l => ({k:l, label:l, cls:'n', sort:r => r.lv[l] ? bkey(r.lv[l]) : 1e9, fmt:r => cell(r.lv[l])}))), rows, {onclick: drawPath, selected: r => r === rows[0]}));
    pp.innerHTML = '<h3>Path</h3><div class="muted">Click a channel to see its best path at each level.</div>';
    if (rows.length) drawPath(rows[0]);
  }
  function drawPath(t){
    pp.innerHTML = '';
    const svgs = [];
    pp.appendChild(panelHead(esc(ents[t.ek].name) + ' → ' + esc(t.name), dlSvg(() => svgs.length ? svgs[0] : null, () => 'profile_' + slug(ents[t.ek].name) + '_to_' + slug(t.name) + '_' + slug(LV[0]))));
    LV.forEach((l, i) => {const r = t.lv[l];
      const head = el('div', {class:'ph'});
      head.appendChild(el('div', {}, `<b style="color:var(${LEVCOL[i%5]})">${esc(l)}</b> ` + (r ? pill(CLS, r.class) + ` <span class="muted">barrier ${r.barrier===''?'no TS':f1(r.barrier)}, ΔE ${f1(r.dE)}, ${r.n_ts} TS</span>` : '<span class="muted">not connected</span>')));
      pp.appendChild(head);
      if (r){pp.appendChild(el('div', {class:'path'}, esc(r.path)));
        const s = profile(r.path, css(LEVCOL[i%5]), num(r.dE), l + ': ' + ents[t.ek].name + ' → ' + t.name); svgs.push(s);
        if (i > 0) head.appendChild(dlSvg(() => s, () => 'profile_' + slug(ents[t.ek].name) + '_to_' + slug(t.name) + '_' + slug(l)));
        pp.appendChild(s);}});
  }
  // energy profile from the path text "A -> [TSn +12.3] B -> [BL1 no barrier] C" (TS energies are
  // relative to the entrance; intermediate minima have no energy in the text and are only labelled)
  function profile(path, color, dE, title){
    const parts = path.split(' -> '); const pts = [{lab: parts[0], e: 0, ts: false}];
    for (let i = 1; i < parts.length; i++){const m = parts[i].match(/^\[(\S+) ([^\]]+)\]\s*(.*)$/); if (!m) continue;
      pts.push({lab: m[1], e: /no /.test(m[2]) ? null : parseFloat(m[2]), ts: true}); pts.push({lab: m[3], e: null, ts: false});}
    if (pts.length > 1 && dE != null) pts[pts.length - 1].e = dE;
    const W = 540, H = 180, L = 40, R = 40, T = 34, B = 30, es = pts.map(p => p.e).filter(v => v != null);
    const y0 = Math.min(...es) - 8, y1 = Math.max(...es) + 8, n = pts.length;
    const X = i => L + i * (W - L - R) / Math.max(n - 1, 1), Y = v => H - B - (v - y0) / (y1 - y0) * (H - T - B);
    const s = sv('svg', {viewBox:`0 0 ${W} ${H}`, role:'img', 'aria-label':'energy profile'});
    s.appendChild(sv('rect', {x:0, y:0, width:W, height:H, fill:css('--panel')}));
    s.appendChild(txt(W/2, 16, title + ' (kcal/mol)', 'middle', {fill:css('--fg'), 'font-size':12, 'font-weight':600}));
    s.appendChild(sv('line', {x1:L, x2:W-R, y1:Y(0), y2:Y(0), stroke:css('--muted'), 'stroke-dasharray':'3 3'}));
    s.appendChild(txt(L-4, Y(0)+4, '0', 'end'));
    const known = pts.map((p, i) => [i, p]).filter(([i, p]) => p.e != null);
    for (let j = 1; j < known.length; j++){const [a, pa] = known[j-1], [b, pb] = known[j];
      s.appendChild(sv('line', {x1:X(a), y1:Y(pa.e), x2:X(b), y2:Y(pb.e), stroke:color, 'stroke-opacity':.55, 'stroke-width':1.5}));}
    known.forEach(([i, p]) => {const c = sv(p.ts ? 'circle' : 'rect', p.ts ? {cx:X(i), cy:Y(p.e), r:4.5, fill:color} : {x:X(i)-8, y:Y(p.e)-1.5, width:16, height:3, fill:color});
      c.addEventListener('mousemove', ev => showTip(ev, p.lab + ': ' + f1(p.e) + ' kcal/mol')); c.addEventListener('mouseleave', hideTip); s.appendChild(c);
      s.appendChild(txt(X(i), Y(p.e) - 8, (p.ts ? p.lab + ' ' : '') + f1(p.e), 'middle'));});
    pts.forEach((p, i) => {if (!p.ts || p.e == null) s.appendChild(txt(X(i), H - 8, (p.ts ? p.lab : p.lab.replace(/\s*\(.*\)$/, '').replace(/\s*\[.*\]$/, '')).slice(0, 16), 'middle'));});
    return s;
  }
  sel.onchange = drawS; drawS();
}

// ── 4. networks ──
if (D.networks.length){
  nav.push(['net', 'Networks (RXVisualizer)']);
  const sec = el('section', {class:'tool', id:'net'}); app.appendChild(sec);
  sec.appendChild(el('h2', {}, 'Networks with an analysis layer (RXVisualizer)'));
  sec.appendChild(el('p', {class:'lead'}, 'Interactive network views (Bokeh). They open in a new tab.'));
  sec.appendChild(el('div', {class:'netlist'}, D.networks.map(n => `<a href="${esc(n.href)}" target="_blank" rel="noopener">${esc(n.name)}<span>${esc(n.href)}</span></a>`).join('')));
}
if (!nav.length) app.appendChild(el('p', {class:'muted'}, 'No results to show.'));
navEl.innerHTML = nav.map(([id, t]) => `<a href="#${id}">${esc(t)}</a>`).join('');
app.appendChild(el('footer', {}, 'Generated by __VERSION__ (RXDashboard). ΔE = Δ(E+ZPE) in kcal/mol relative to the reference minimum of each level.'));
</script></body></html>
'''
