#!/usr/bin/env python3
"""Build viewer.html: an offline, interactive view of FoldMason results on BAliBASE.

Reads the files next to this script:
  foldmason_scores_all172.csv   per-family benchmark scores
  foldmason_scores_all172_standard_only.csv   (optional) adds dropped_residues
  msa/<FAM>_aa.fa, msa/<FAM>_3di.fa, msa/<FAM>.nw
  lddt/<FAM>.txt                FoldMason msa2lddt output (per-column scores)
  skipped_too_long.tsv          (optional) families not run

Writes viewer.html next to this script. Everything is embedded, so the page
opens straight from disk with no server and no internet.

Usage:  python3 build_viewer.py
"""
import csv
import datetime
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
SCORES = HERE / "foldmason_scores_all172.csv"
SCORES_STD = HERE / "foldmason_scores_all172_standard_only.csv"
MSA = HERE / "msa"
LDDT = HERE / "lddt"
OUT = HERE / "viewer.html"


def read_fasta(path):
    names, seqs = [], []
    if not path.exists():
        return names, seqs
    for line in path.read_text().splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            names.append(line[1:].split()[0])
            seqs.append([])
        elif seqs:
            seqs[-1].append(line)
    return names, ["".join(s) for s in seqs]


def read_lddt(path):
    avg, cols = None, []
    if not path.exists():
        return avg, cols
    for line in path.read_text().splitlines():
        if line.startswith("Average MSA LDDT:"):
            avg = float(line.split(":", 1)[1])
        elif line.startswith("Column scores:"):
            cols = [round(float(x), 3) for x in line.split(":", 1)[1].strip().split(",") if x.strip()]
    return avg, cols


def num(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return v


def main():
    with SCORES.open() as fh:
        rows = list(csv.DictReader(fh))
    dropped = {}
    if SCORES_STD.exists():
        with SCORES_STD.open() as fh:
            for r in csv.DictReader(fh):
                if "dropped_residues" in r:
                    dropped[r["family"]] = num(r["dropped_residues"])

    families, problems = [], []
    for r in rows:
        fam = r["family"]
        metrics = {k: num(v) for k, v in r.items() if k not in ("family", "rv")}
        if fam in dropped:
            metrics["dropped_residues"] = dropped[fam]
        names, aa = read_fasta(MSA / f"{fam}_aa.fa")
        dnames, di = read_fasta(MSA / f"{fam}_3di.fa")
        di_by_name = dict(zip(dnames, di))
        tree_path = MSA / f"{fam}.nw"
        tree = tree_path.read_text().strip() if tree_path.exists() else ""
        _, cols = read_lddt(LDDT / f"{fam}.txt")
        if not names:
            problems.append(f"{fam}: no alignment")
        L = len(aa[0]) if aa else 0
        if cols and L and len(cols) != L:
            problems.append(f"{fam}: {len(cols)} LDDT columns vs alignment length {L}")
        families.append({
            "id": fam,
            "rv": r.get("rv", ""),
            "m": metrics,
            "rows": [[n, s, di_by_name.get(n, "")] for n, s in zip(names, aa)],
            "tree": tree,
            "lddt": cols,
        })

    skipped = []
    sk = HERE / "skipped_too_long.tsv"
    if sk.exists():
        with sk.open() as fh:
            skipped = [r for r in csv.DictReader(fh, delimiter="\t")]

    data = {
        "families": families,
        "skipped": skipped,
        "built": datetime.datetime.now().strftime("%Y-%m-%d %H:%M"),
    }
    blob = json.dumps(data, separators=(",", ":")).replace("</", "<\\/")
    OUT.write_text(TEMPLATE.replace("__DATA__", blob))
    print(f"wrote {OUT} ({OUT.stat().st_size / 1e6:.1f} MB) with {len(families)} families")
    for p in problems:
        print("warning:", p)


TEMPLATE = r"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>FoldMason on BAliBASE</title>
<style>
:root{--ink:#1B2430;--muted:#4A5563;--line:#D5DAE1;--bg:#F4F6F8;--teal:#0F6E74;--tealbg:#E8F3F3}
*{box-sizing:border-box}
body{margin:0;font:14px/1.45 system-ui,-apple-system,"Segoe UI",Inter,sans-serif;color:var(--ink);background:var(--bg)}
header{padding:20px 24px 8px}
h1{margin:0;font-size:22px;letter-spacing:-.2px}
h2{margin:0 0 8px;font-size:15px}
.sub{color:var(--muted);margin-top:2px;font-size:13px}
main{display:grid;grid-template-columns:600px minmax(0,1fr);gap:16px;padding:8px 24px 24px;align-items:start}
@media (max-width:1150px){main{grid-template-columns:1fr}}
.panel{background:#fff;border:1px solid var(--line);border-radius:10px;padding:14px 16px;margin-bottom:16px}
.row{display:flex;gap:10px;align-items:center;flex-wrap:wrap}
label{font-size:13px;color:var(--muted)}
select,input{font:inherit;font-size:13px;padding:4px 8px;border:1px solid var(--line);border-radius:6px;background:#fff;color:var(--ink)}
table{border-collapse:collapse;width:100%;font-size:12.5px}
th,td{padding:4px 6px;text-align:right;white-space:nowrap}
th:first-child,td:first-child,th:nth-child(2),td:nth-child(2){text-align:left}
thead th{position:sticky;top:0;background:#fff;border-bottom:1px solid var(--line);cursor:pointer;user-select:none;color:var(--muted);font-weight:600}
thead th[aria-sort] {color:var(--ink)}
#famtable tbody tr{cursor:pointer;border-bottom:1px solid #EEF0F3}
#famtable tbody tr:hover{background:#F7FAFA}
#famtable tbody tr.sel{outline:2px solid var(--teal);outline-offset:-2px}
.tablewrap{max-height:560px;overflow:auto;border:1px solid var(--line);border-radius:8px}
.chips{display:flex;flex-wrap:wrap;gap:6px;margin:8px 0 10px}
.chip{border:1px solid var(--line);border-radius:999px;padding:2px 10px;font-size:12.5px}
.chip b{font-weight:600}
.seg{display:inline-flex;border:1px solid var(--line);border-radius:6px;overflow:hidden}
.seg button{font:inherit;font-size:13px;border:0;background:#fff;padding:4px 10px;color:var(--muted);cursor:pointer}
.seg button[aria-pressed="true"]{background:var(--teal);color:#fff}
#viewer{position:relative;display:flex;border:1px solid var(--line);border-radius:8px;overflow:hidden;background:#fff}
#leftcv{flex:none;border-right:1px solid var(--line)}
#scroll{overflow-x:auto;position:relative;flex:1}
#hilite{position:absolute;top:0;width:11px;background:rgba(15,110,116,.18);pointer-events:none;display:none}
#tip{position:fixed;pointer-events:none;background:#1B2430;color:#fff;font-size:12px;padding:6px 8px;border-radius:6px;display:none;z-index:9;white-space:nowrap}
.legend{display:flex;gap:12px;flex-wrap:wrap;font-size:12px;color:var(--muted);margin-top:8px}
.sw{display:inline-block;width:12px;height:12px;border-radius:3px;vertical-align:-2px;margin-right:4px;border:1px solid rgba(0,0,0,.08)}
.note{font-size:12.5px;color:var(--muted)}
.empty{color:var(--muted);padding:40px 0;text-align:center}
#scatter circle{cursor:pointer}
</style>
</head>
<body>
<header>
  <h1>FoldMason on BAliBASE</h1>
  <div class="sub" id="subtitle"></div>
</header>
<main>
  <section>
    <div class="panel">
      <h2>Mean scores by reference set</h2>
      <table id="summary"></table>
    </div>
    <div class="panel">
      <div class="row" style="justify-content:space-between">
        <h2 style="margin:0">Reference-free vs reference-based</h2>
        <label>y-axis <select id="ymetric"></select></label>
      </div>
      <svg id="scatter" width="566" height="300" role="img" aria-label="Scatter plot of LDDT against the chosen BAliBASE score, one dot per family"></svg>
      <div class="legend" id="rvlegend"></div>
    </div>
    <div class="panel">
      <div class="row" style="margin-bottom:8px">
        <h2 style="margin:0;flex:1">Families</h2>
        <label>Set <select id="rvfilter"></select></label>
        <input id="search" type="search" placeholder="Search family" aria-label="Search family">
      </div>
      <div class="tablewrap"><table id="famtable"><thead></thead><tbody></tbody></table></div>
      <p class="note" id="tablenote"></p>
    </div>
  </section>
  <section>
    <div class="panel" id="detail"><div class="empty">Pick a family from the table or the scatter plot.</div></div>
    <div class="panel note">
      <b style="color:var(--ink)">What the scores mean.</b>
      SP and TC compare FoldMason's alignment with the BAliBASE reference (fraction of reference residue pairs and whole columns recovered); "core" restricts them to BAliBASE core blocks. Precision, recall and F1 treat aligned residue pairs as predictions. LDDT is FoldMason's own reference-free score: how well aligned residues keep the same local 3D neighborhoods in the (ESMFold) structures. Column LDDT is 0 where fewer than two structures have a residue.
    </div>
  </section>
</main>
<div id="tip"></div>
<script id="data" type="application/json">__DATA__</script>
<script>
(function(){
"use strict";
const D = JSON.parse(document.getElementById("data").textContent);
const F = D.families;
const byId = Object.fromEntries(F.map(f => [f.id, f]));
const RVS = [...new Set(F.map(f => f.rv))].sort();
const RV_COLORS = ["#2563EB","#EA580C","#0F766E","#9333EA","#B45309","#DB2777","#475569"];
const rvColor = rv => RV_COLORS[RVS.indexOf(rv) % RV_COLORS.length];
const COLS = [
  ["id","Family"],["rv","Set"],["n_seqs","Seqs"],["aln_len","Len"],
  ["sp","SP"],["tc","TC"],["core_sp","Core SP"],["core_tc","Core TC"],["sp_f1","SP F1"],["lddt","LDDT"]];
const SCORE_KEYS = ["sp","tc","core_sp","core_tc","sp_f1","lddt"];
const LABEL = Object.fromEntries(COLS);
const Y_CHOICES = [["sp","SP"],["tc","TC"],["core_sp","Core SP"],["core_tc","Core TC"],["sp_f1","SP F1"],["sp_prec","SP precision"]];
const state = {sort:"id", dir:1, rv:"all", q:"", sel:null, color:"lddt", letters:"aa", order:"tree", y:"sp"};

const val = (f,k) => k==="id" ? f.id : k==="rv" ? f.rv : f.m[k];
const fmt = v => typeof v === "number" ? (Number.isInteger(v) ? String(v) : v.toFixed(3)) : (v ?? "");
const mean = a => a.length ? a.reduce((s,x)=>s+x,0)/a.length : NaN;
function shade(v){ // 0..1 -> light-to-teal background, always dark text
  if (typeof v !== "number" || isNaN(v)) return "transparent";
  const t = Math.max(0, Math.min(1, v));
  return `hsl(184, ${35 + 40*t}%, ${97 - 47*t}%)`;
}
const esc = s => String(s).replace(/[&<>"]/g, c => ({"&":"&amp;","<":"&lt;",">":"&gt;",'"':"&quot;"}[c]));

// ---------- header ----------
const sk = D.skipped || [];
document.getElementById("subtitle").textContent =
  `${F.length} families · built ${D.built} from msa/, lddt/ and foldmason_scores_all172.csv` +
  (sk.length ? ` · ${sk.length} families skipped as too long (see skipped_too_long.tsv)` : "") +
  " · 3D structures not included";

// ---------- summary ----------
function renderSummary(){
  const keys = ["sp","tc","core_sp","core_tc","lddt"];
  let h = "<thead><tr><th>Set</th><th>n</th>" + keys.map(k=>`<th>${LABEL[k]}</th>`).join("") + "</tr></thead><tbody>";
  const groups = RVS.map(rv => [rv, F.filter(f=>f.rv===rv)]).concat([["All", F]]);
  for (const [rv, fs] of groups){
    h += `<tr${rv==="All"?' style="font-weight:600;border-top:1px solid var(--line)"':""}><td>${rv==="All"?"All":`<span class="sw" style="background:${rvColor(rv)}"></span>${esc(rv)}`}</td><td>${fs.length}</td>`;
    for (const k of keys){
      const m = mean(fs.map(f=>f.m[k]).filter(x=>typeof x==="number"));
      h += `<td style="background:${shade(m)}">${isNaN(m)?"":m.toFixed(3)}</td>`;
    }
    h += "</tr>";
  }
  document.getElementById("summary").innerHTML = h + "</tbody>";
  document.querySelectorAll("#summary th").forEach(th => th.style.cursor = "default");
}

// ---------- scatter ----------
const ysel = document.getElementById("ymetric");
ysel.innerHTML = Y_CHOICES.map(([k,l])=>`<option value="${k}">${l}</option>`).join("");
ysel.onchange = () => { state.y = ysel.value; renderScatter(); };
document.getElementById("rvlegend").innerHTML = RVS.map(rv=>`<span><span class="sw" style="background:${rvColor(rv)}"></span>${esc(rv)}</span>`).join("");
function pearson(xs, ys){
  const mx = mean(xs), my = mean(ys); let a=0,b=0,c=0;
  for (let i=0;i<xs.length;i++){ const dx=xs[i]-mx, dy=ys[i]-my; a+=dx*dy; b+=dx*dx; c+=dy*dy; }
  return a/Math.sqrt(b*c);
}
function renderScatter(){
  const svg = document.getElementById("scatter");
  const W=566, H=300, L=44, R=12, T=12, B=36;
  const x = v => L + v*(W-L-R), y = v => H-B - v*(H-T-B);
  const pts = F.filter(f => typeof f.m.lddt==="number" && typeof f.m[state.y]==="number");
  let s = "";
  for (const t of [0,.25,.5,.75,1]){
    s += `<line x1="${x(t)}" x2="${x(t)}" y1="${T}" y2="${H-B}" stroke="#EEF0F3"/><line x1="${L}" x2="${W-R}" y1="${y(t)}" y2="${y(t)}" stroke="#EEF0F3"/>`;
    s += `<text x="${x(t)}" y="${H-B+16}" font-size="11" text-anchor="middle" fill="#4A5563">${t}</text><text x="${L-6}" y="${y(t)+4}" font-size="11" text-anchor="end" fill="#4A5563">${t}</text>`;
  }
  s += `<text x="${(L+W-R)/2}" y="${H-4}" font-size="12" text-anchor="middle" fill="#1B2430">FoldMason LDDT (no reference)</text>`;
  s += `<text transform="translate(12 ${(T+H-B)/2}) rotate(-90)" font-size="12" text-anchor="middle" fill="#1B2430">${esc(LABEL[state.y]||Y_CHOICES.find(c=>c[0]===state.y)[1])} vs BAliBASE</text>`;
  for (const f of pts){
    const sel = f.id===state.sel;
    s += `<circle data-id="${f.id}" cx="${x(f.m.lddt).toFixed(1)}" cy="${y(f.m[state.y]).toFixed(1)}" r="${sel?6:4}" fill="${rvColor(f.rv)}" fill-opacity="${sel?1:.7}" stroke="${sel?"#1B2430":"#fff"}" stroke-width="${sel?2:1}"><title>${f.id} · LDDT ${fmt(f.m.lddt)} · ${fmt(f.m[state.y])}</title></circle>`;
  }
  const r = pearson(pts.map(f=>f.m.lddt), pts.map(f=>f.m[state.y]));
  s += `<text x="${L+8}" y="${T+14}" font-size="12" fill="#1B2430">Pearson r = ${isNaN(r)?"–":r.toFixed(2)} (n = ${pts.length})</text>`;
  svg.innerHTML = s;
}
document.getElementById("scatter").addEventListener("click", e => {
  const id = e.target.getAttribute && e.target.getAttribute("data-id"); if (id) select(id);
});

// ---------- table ----------
const rvf = document.getElementById("rvfilter");
rvf.innerHTML = `<option value="all">All</option>` + RVS.map(rv=>`<option>${esc(rv)}</option>`).join("");
rvf.onchange = () => { state.rv = rvf.value; renderTable(); };
document.getElementById("search").oninput = e => { state.q = e.target.value.trim().toUpperCase(); renderTable(); };
function renderTable(){
  const thead = document.querySelector("#famtable thead");
  thead.innerHTML = "<tr>" + COLS.map(([k,l]) => `<th data-k="${k}"${state.sort===k?` aria-sort="${state.dir>0?"ascending":"descending"}"`:""}>${l}${state.sort===k?(state.dir>0?" ▲":" ▼"):""}</th>`).join("") + "</tr>";
  let fs = F.filter(f => (state.rv==="all" || f.rv===state.rv) && (!state.q || f.id.includes(state.q)));
  fs.sort((a,b) => { const va=val(a,state.sort), vb=val(b,state.sort); return (va>vb?1:va<vb?-1:0)*state.dir; });
  document.querySelector("#famtable tbody").innerHTML = fs.map(f =>
    `<tr data-id="${f.id}"${f.id===state.sel?' class="sel"':""}>` + COLS.map(([k]) => {
      const v = val(f,k);
      return `<td${SCORE_KEYS.includes(k)?` style="background:${shade(v)}"`:""}>${k==="rv"?`<span class="sw" style="background:${rvColor(f.rv)}"></span>`:""}${esc(fmt(v))}</td>`;
    }).join("") + "</tr>").join("");
  document.getElementById("tablenote").textContent = `${fs.length} of ${F.length} families shown. Click a header to sort.`;
}
document.querySelector("#famtable thead").addEventListener("click", e => {
  const th = e.target.closest("th"); if (!th) return;
  const k = th.dataset.k; state.dir = state.sort===k ? -state.dir : (SCORE_KEYS.includes(k)||k==="n_seqs"||k==="aln_len" ? -1 : 1); state.sort = k; renderTable();
});
document.querySelector("#famtable tbody").addEventListener("click", e => {
  const tr = e.target.closest("tr"); if (tr) select(tr.dataset.id);
});

// ---------- tree ----------
function parseNewick(s){
  s = s.trim().replace(/;\s*$/, ""); let i = 0;
  function node(){
    const n = {children:[], name:""};
    if (s[i] === "("){
      i++; n.children.push(node());
      while (s[i] === ","){ i++; n.children.push(node()); }
      i++; // ')'
    }
    const m = /^[^,():;]*/.exec(s.slice(i)); n.name = m[0].trim().replace(/^'(.*)'$/, "$1"); i += m[0].length;
    if (s[i] === ":"){ i++; const m2 = /^[^,();]*/.exec(s.slice(i)); i += m2[0].length; }
    return n;
  }
  try { return node(); } catch(e){ return null; }
}
function leaves(n, out=[]){ if (!n.children.length) out.push(n.name); else n.children.forEach(c=>leaves(c,out)); return out; }
function height(n){ return n.children.length ? 1 + Math.max(...n.children.map(height)) : 0; }

// ---------- residue colours ----------
const AA_COL = {};
for (const c of "AILMFWV") AA_COL[c] = "#BBD0F7";
for (const c of "KR") AA_COL[c] = "#F8B9B4";
for (const c of "DE") AA_COL[c] = "#E7C1EE";
for (const c of "NQST") AA_COL[c] = "#B9E8B9";
AA_COL.C = "#F6CACA"; AA_COL.G = "#F8D5B4"; AA_COL.P = "#EEEAA6"; AA_COL.H = "#B5E3E3"; AA_COL.Y = "#B5E3E3";
const DI_COL = {};
"ACDEFGHIKLMNPQRSTVWY".split("").forEach((c,i) => DI_COL[c] = `hsl(${Math.round(i*360/20)}, 60%, 84%)`);

// ---------- detail ----------
const CW = 11, RH = 16, CH = 64;
let cur = null; // {f, rows, cols}
function select(id){
  if (!byId[id]) return;
  state.sel = id;
  if (location.hash.slice(1) !== id) history.replaceState(null, "", "#" + id);
  renderTable(); renderScatter(); renderDetail();
  const tr = document.querySelector(`#famtable tbody tr[data-id="${id}"]`); if (tr) tr.scrollIntoView({block:"nearest"});
}
function seg(name, opts){
  return `<span class="seg" role="group" aria-label="${name}">` + opts.map(([v,l]) => `<button data-set="${name}" data-v="${v}" aria-pressed="${state[name]===v}">${l}</button>`).join("") + "</span>";
}
function renderDetail(){
  const f = byId[state.sel], el = document.getElementById("detail");
  if (!f){ el.innerHTML = '<div class="empty">Pick a family from the table or the scatter plot.</div>'; return; }
  const chipKeys = [["n_seqs","sequences"],["aln_len","columns"],["sp","SP"],["tc","TC"],["core_sp","core SP"],["core_tc","core TC"],["sp_prec","SP precision"],["sp_rec","SP recall"],["sp_f1","SP F1"],["lddt","LDDT"],["dropped_residues","dropped residues"]];
  const chips = chipKeys.filter(([k]) => f.m[k] !== undefined && f.m[k] !== "").map(([k,l]) =>
    `<span class="chip" style="background:${SCORE_KEYS.includes(k)||k==="sp_prec"||k==="sp_rec"?shade(f.m[k]):"#fff"}">${l} <b>${esc(fmt(f.m[k]))}</b></span>`).join("");
  el.innerHTML = `
    <div class="row" style="justify-content:space-between"><h2 style="margin:0;font-size:18px">${esc(f.id)} <span class="sw" style="background:${rvColor(f.rv)};margin-left:6px"></span><span style="font-weight:400;color:var(--muted);font-size:14px">${esc(f.rv)}</span></h2></div>
    <div class="chips">${chips}</div>
    <div class="row" style="margin-bottom:10px">
      <label>Colour</label>${seg("color",[["lddt","Column LDDT"],["res","Residue type"],["none","None"]])}
      <label>Letters</label>${seg("letters",[["aa","Amino acid"],["di","3Di"]])}
      <label>Rows</label>${seg("order",[["tree","Guide-tree order"],["file","File order"]])}
    </div>
    <div id="viewer"><canvas id="leftcv"></canvas><div id="scroll"><canvas id="alncv"></canvas><div id="hilite"></div></div></div>
    <div class="legend" id="alnlegend"></div>
    <p class="note" id="treenote"></p>`;
  el.querySelectorAll("button[data-set]").forEach(b => b.onclick = () => { state[b.dataset.set] = b.dataset.v; renderDetail(); });
  drawAlignment(f);
}
function drawAlignment(f){
  const tree = f.tree ? parseNewick(f.tree) : null;
  let rows = f.rows.slice(), note = "";
  if (state.order === "tree"){
    if (tree){
      const ord = leaves(tree), pos = new Map(ord.map((n,i)=>[n,i]));
      if (rows.every(r => pos.has(r[0]))) rows.sort((a,b) => pos.get(a[0]) - pos.get(b[0]));
      else note = "Guide-tree names don't match the alignment, so rows are in file order.";
    } else note = "No guide tree for this family.";
  }
  const n = rows.length, L = rows.length ? rows[0][1].length : 0, cols = f.lddt || [];
  const dpr = window.devicePixelRatio || 1;
  const H = CH + n*RH + 6;
  // left: tree + names
  const lcv = document.getElementById("leftcv"), lctx = lcv.getContext("2d");
  lctx.font = "12px ui-monospace, Menlo, monospace";
  const nameW = Math.ceil(Math.max(60, ...rows.map(r => lctx.measureText(r[0]).width))) + 14;
  const showTree = state.order === "tree" && tree && !note;
  const treeW = showTree ? 110 : 0, LW = treeW + nameW;
  lcv.width = LW*dpr; lcv.height = H*dpr; lcv.style.width = LW+"px"; lcv.style.height = H+"px";
  lctx.setTransform(dpr,0,0,dpr,0,0);
  lctx.fillStyle = "#fff"; lctx.fillRect(0,0,LW,H);
  lctx.fillStyle = "#4A5563"; lctx.font = "11px system-ui, sans-serif"; lctx.textAlign = "right";
  lctx.fillText("column LDDT 1", LW-8, 12); lctx.fillText("0", LW-8, CH-6);
  lctx.font = "12px ui-monospace, Menlo, monospace"; lctx.textAlign = "left"; lctx.fillStyle = "#1B2430";
  rows.forEach((r,i) => lctx.fillText(r[0], treeW+6, CH + i*RH + 12));
  if (showTree){
    const yOf = new Map(rows.map((r,i)=>[r[0], CH + i*RH + RH/2]));
    const hmax = Math.max(1, height(tree)), step = (treeW-8)/hmax;
    lctx.strokeStyle = "#4A5563"; lctx.lineWidth = 1.2;
    (function draw(nd){
      const x = 4 + (hmax - height(nd))*step;
      if (!nd.children.length) return {x, y:yOf.get(nd.name)};
      const kids = nd.children.map(draw);
      const y = (kids[0].y + kids[kids.length-1].y)/2;
      lctx.beginPath(); lctx.moveTo(x, kids[0].y); lctx.lineTo(x, kids[kids.length-1].y);
      for (const k of kids){ lctx.moveTo(x, k.y); lctx.lineTo(k.x, k.y); }
      lctx.stroke();
      return {x, y};
    })(tree);
    // stub from each leaf to its name
    lctx.beginPath(); rows.forEach((r,i)=>{ const y = CH + i*RH + RH/2; lctx.moveTo(treeW-4, y); lctx.lineTo(treeW+2, y); }); lctx.stroke();
  }
  // right: LDDT bars + alignment
  const acv = document.getElementById("alncv"), ctx = acv.getContext("2d");
  const W = Math.max(1, L*CW);
  acv.width = W*dpr; acv.height = H*dpr; acv.style.width = W+"px"; acv.style.height = H+"px";
  ctx.setTransform(dpr,0,0,dpr,0,0);
  ctx.fillStyle = "#fff"; ctx.fillRect(0,0,W,H);
  ctx.fillStyle = "#EEF0F3"; ctx.fillRect(0, CH-2, W, 1);
  for (let c=0;c<L;c++){
    const v = cols[c]; if (typeof v !== "number") continue;
    const h = v*(CH-18); ctx.fillStyle = shade(Math.max(.35, v)); ctx.fillRect(c*CW+1, CH-3-h, CW-2, h);
  }
  ctx.fillStyle = "#4A5563"; ctx.font = "10px system-ui, sans-serif"; ctx.textAlign = "left";
  for (let c=0;c<L;c+=10) ctx.fillText(String(c+1), c*CW+1, 10);
  ctx.font = "11px ui-monospace, Menlo, monospace"; ctx.textAlign = "center";
  const li = state.letters === "di" ? 2 : 1;
  for (let i=0;i<n;i++){
    const aa = rows[i][1], ls = rows[i][li] || "", y0 = CH + i*RH;
    for (let c=0;c<L;c++){
      const ch = aa[c];
      if (ch === "-" || ch === "."){ ctx.fillStyle = "#C3C9D1"; ctx.fillText("·", c*CW+CW/2, y0+12); continue; }
      let bg = null;
      if (state.color === "lddt") bg = shade(cols[c]);
      else if (state.color === "res") bg = state.letters === "di" ? DI_COL[(ls[c]||"").toUpperCase()] : AA_COL[ch.toUpperCase()];
      if (bg){ ctx.fillStyle = bg; ctx.fillRect(c*CW, y0+1, CW, RH-2); }
      ctx.fillStyle = "#1B2430"; ctx.fillText(ls[c] || ch, c*CW+CW/2, y0+12);
    }
  }
  const hl = document.getElementById("hilite"); hl.style.height = H+"px";
  cur = {f, rows, cols, n, L};
  const legend = state.color === "lddt"
    ? `<span>Column LDDT:</span>` + [0,.25,.5,.75,1].map(t=>`<span><span class="sw" style="background:${shade(t)}"></span>${t}</span>`).join("")
    : state.color === "res" && state.letters === "aa"
      ? [["AILMFWV","hydrophobic"],["KR","positive"],["DE","negative"],["NQST","polar"],["HY","aromatic"],["C","cysteine"],["G","glycine"],["P","proline"]].map(([c,l])=>`<span><span class="sw" style="background:${AA_COL[c[0]]}"></span>${l}</span>`).join("")
      : state.color === "res" ? "<span>3Di states, one colour per letter</span>" : "";
  document.getElementById("alnlegend").innerHTML = legend + "<span>· = gap. Hover a residue for details.</span>";
  document.getElementById("treenote").textContent = note;
}
// hover
const tip = document.getElementById("tip");
document.addEventListener("mousemove", e => {
  const acv = document.getElementById("alncv");
  if (!cur || !acv || e.target !== acv){ tip.style.display = "none"; const h=document.getElementById("hilite"); if (h) h.style.display="none"; return; }
  const r = acv.getBoundingClientRect(), x = e.clientX - r.left, y = e.clientY - r.top;
  const c = Math.floor(x / CW), i = Math.floor((y - CH) / RH);
  if (c < 0 || c >= cur.L){ tip.style.display = "none"; return; }
  const hl = document.getElementById("hilite"); hl.style.display = "block"; hl.style.left = (c*CW) + "px";
  const v = cur.cols[c];
  let txt = `column ${c+1} · LDDT ${typeof v === "number" ? v.toFixed(3) : "–"}`;
  if (i >= 0 && i < cur.n){
    const [name, aa, di] = cur.rows[i], ch = aa[c];
    if (ch === "-" || ch === ".") txt = `${name} · gap · ` + txt;
    else {
      let p = 0; for (let k=0;k<=c;k++) if (aa[k] !== "-" && aa[k] !== ".") p++;
      txt = `${name} · ${ch}${p}` + (di && di[c] ? ` · 3Di ${di[c]}` : "") + " · " + txt;
    }
  }
  tip.textContent = txt; tip.style.display = "block";
  tip.style.left = Math.min(e.clientX + 14, window.innerWidth - tip.offsetWidth - 8) + "px"; tip.style.top = (e.clientY + 16) + "px";
});

renderSummary(); renderScatter(); renderTable();
const start = location.hash.slice(1);
if (byId[start]) select(start);
window.addEventListener("hashchange", () => { const id = location.hash.slice(1); if (byId[id] && id !== state.sel) select(id); });
})();
</script>
</body>
</html>
"""

if __name__ == "__main__":
    main()
