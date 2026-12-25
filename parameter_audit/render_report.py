"""Render a standalone, searchable report from the audit data."""
from pathlib import Path
import csv, html
from collections import Counter
p=Path(__file__).resolve().parent
def rows(file):
    with (p/file).open(encoding='utf-8-sig',newline='') as f: return list(csv.DictReader(f))
def esc(t):return html.escape(str(t))
def num(v):return f'{float(v):.7g}'
data=rows('parameter_provenance.csv')
refs={r['ID']:r for r in rows('Sources.csv')}
stats=rows('Calibration_checks.csv')
screen={(r['Drug'],r['Parameter']):r for r in rows('PD_local_screen.csv')}
def link(key):
    return f'<a href="#{key}" title="{esc(refs[key]["title"])}">{key}</a>'
def links(keys):return ' '.join(link(k) for k in keys.split())
counts=Counter(r['Status'] for r in data if r['Role']=='Input')
assert counts==dict(Direct=16,Derived=17,Calibrated=13,Assumed=211)
assert len(refs)==59 and len(stats)==14 and len(screen)==145
assert sum(x['Outside_either']=='True' for x in screen.values())==82
assert sum(int(r['Tests_outside_1x_window']) for r in stats)==115
assert sum(r['Status']=='Assumed' and screen[r['Drug'],r['Parameter']]['Outside_either']=='True' for r in data if r['Group']=='PD')==73
assert max(float(x['DOP853_max_abs_diff']) for x in screen.values())<1e-6
parts=['''<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>Parameter provenance | Antibiotic QSP</title><style>
*{box-sizing:border-box}html{scroll-padding-top:14px}body{margin:0;background:#f6f7f5;color:#1b3540;font:16px/1.55 "Segoe UI",Arial,sans-serif}main,header>div,nav{max-width:1260px;margin:auto;padding:0 4vw}header{background:#113540;color:#fff;border-top:7px solid #5dc0a2;padding:36px 0 28px}
h1,h2{font-family:Georgia,serif;letter-spacing:-.025em;font-weight:normal;line-height:1.17;margin:.4em 0}h1{font-size:clamp(34px,4vw,53px)}h2{font-size:31px;color:#133848}h3{font-size:19px;margin:18px 0 5px}p{max-width:88ch;margin:.5em 0 1em}header p{color:#e0eeef;font-size:18px}
label,.cap{font-weight:700;letter-spacing:.1em;text-transform:uppercase;font-size:12px}.cap{color:#166858}header .cap{color:#92e4cd}
nav{display:flex;gap:8px 23px;flex-wrap:wrap;padding-top:17px;font-size:15px}a{color:#086759;text-underline-offset:.17em;font-weight:600}section{margin:33px 0;padding-top:9px}small,.muted{font-size:14px;color:#506673}small{display:block;margin:3px 0}strong{color:#133747}
.box,.note{padding:19px 24px;background:white;border:1px solid #d7e2df;border-radius:8px}.note{border-left:5px solid #138775;background:#eef8f5;margin:18px 0}
.split{display:grid;grid-template-columns:1fr 1fr;gap:22px;margin:20px 0}.split p{margin:5px 0 16px}.scroll{overflow-x:auto;background:white;border:1px solid #d4dfdf;border-radius:8px}
table{width:100%;border-collapse:collapse;font-size:14.5px;text-align:left}th,td{padding:11px 13px;vertical-align:top;border-bottom:1px solid #e4ebeb}th{background:#e7efee;color:#143944;font-size:13px}tr:last-child td{border:0}tr:hover td,tr:target td{background:#f3faf7}
tr:target td{outline:2px solid #8bc8b5}td{max-width:49em;overflow-wrap:anywhere}td.n,th.n{font-variant-numeric:tabular-nums;text-align:right}.summary tr:last-child{font-weight:bold;background:#eaf5f1}
.pill{font-size:13px;font-weight:600;border-radius:6px;display:inline-block;padding:3px 8px}.Assumed{background:#faebd6;color:#794412}.Derived{background:#e5edfa;color:#244a80}.Calibrated{background:#efe9fc;color:#613a85}.Direct{background:#d4f2e5;color:#085947}
.controls{display:flex;gap:12px;align-items:flex-end;flex-wrap:wrap;margin:14px 0}.controls label{flex:1}.controls label:first-child{flex:1.6}input,select,button{border:1px solid #b8cbca;border-radius:6px;background:white;color:#173746;font:15px "Segoe UI",Arial,sans-serif;padding:10px;width:100%;min-width:124px;display:block;margin:4px 0 0}button{background:#156857;color:white;cursor:pointer;width:auto;min-width:70px;font-weight:600}
#register{min-width:855px;table-layout:fixed}#register td{padding:15px 13px}#register th{position:sticky;top:0;z-index:1}#register td p{margin:.3em 0 .5em}#register .key{display:block;font-family:Consolas,monospace;font-weight:bold;color:#133c50;font-size:16px}
#results{max-height:78vh}summary{cursor:pointer;color:#126656;font-weight:600;font-size:14px}details{margin-top:7px}details div{border-left:2px solid #acd6ce;margin:6px 0;padding:3px 12px;font-size:14px}.plot{display:inline-block;width:98px;border-radius:4px;background:#e5efef;vertical-align:middle;overflow:hidden;height:10px;margin-right:10px}.plot i{display:block;height:100%;background:#148273}
#refs td:first-child{font-weight:700;white-space:nowrap}#refs td:nth-child(2){width:39%}li{margin-bottom:8px}footer{margin:24px 0 65px;border-top:1px solid #d4dfdf;padding-top:15px}code{overflow-wrap:anywhere;font-size:.94em}
@media(max-width:800px){.scroll table{min-width:645px}.scroll .summary{min-width:520px}#register{min-width:0}#register thead{display:none}#register tr:not([hidden]){display:grid;grid-template-columns:1fr 1fr;padding:10px 6px;border-bottom:2px solid #afccca}#register tbody,#register td{display:block}#register td{border:0;padding:6px 10px}#register td:nth-child(3),#register td:nth-child(4){grid-column:1/-1}#register td:nth-child(3) small{display:inline;margin-left:8px}.split{grid-template-columns:1fr}.box{padding:13px}.controls label{flex:1 1 45%}td,th{padding:8px}.plot{width:55px}}
@media print{@page{size:landscape;margin:12mm}body,header,header p{background:white;color:#173746}main,header>div{padding:0}nav,.controls,button{display:none}header{padding:0}h1{font-size:30px}h2{font-size:22px}.scroll,#results{max-height:none;overflow:visible}tr{break-inside:avoid}thead{display:table-header-group}#register th{position:static}#register,table{min-width:0;font-size:10pt}.box{break-inside:avoid}.split{display:block}.box{margin-bottom:10px}}
</style></head><body id="top">
<header><div><div class="cap">Antibiotic QSP &nbsp; / &nbsp; Evidence audit &nbsp; / &nbsp; 25 December 2026</div>
<h1>Parameter provenance</h1><p>Across 14 agents, 211 of 257 inputs are assumptions. Some fall within published ranges. Others represent model processes for which the cited evidence supplies no numerical estimate.</p></div></header>
<nav><a href="#overview">Findings</a><a href="#table">Parameter register</a><a href="#screen">Calibration check</a><a href="#design">Shared settings</a><a href="#refs">59 sources</a><a href="#scope">Methods</a></nav><main>
<section id="overview"><div class="cap">01 &nbsp; Findings</div><h2>What the evidence supports</h2>
<p>All 16 directly supported values concern a daily amount or infusion duration in a specific reference setting. Disposition, protein binding and pharmacodynamic rates require separate justification. The model inputs and the baseline simulations remain unchanged.</p>
<div class="scroll"><table class="summary"><thead><tr><th>Registry inputs</th>''']
out=parts.append
statuses=['Direct','Derived','Calibrated','Assumed']
out(''.join(f'<th class="n">{s}</th>' for s in statuses+['Total'])+'</tr></thead><tbody>')
for code,label in [('PK','Disposition and binding'),('Administration','Reference dose and infusion'),('MIC','Illustrative MIC'),('PD','Pharmacodynamics'),('Total','All inputs')]:
    c=counts if code=='Total' else Counter(r['Status'] for r in data if r['Group']==code)
    out(f'<tr><td>{label}</td>'+''.join(f'<td class="n">{v}</td>' for v in [*(c[k] for k in statuses),sum(c.values())])+'</tr>')
out('''</tbody></table></div><p class="muted">The 28 additional rows in the parameter register give calculated distribution volumes and terminal half-lives. Shared settings are listed separately. Repeated values count once per drug and parameter.</p>
<div class="split"><div class="box"><div class="cap">Disposition</div><h3>42 compartment inputs need justification</h3>
<p>All 14 central volumes, 14 peripheral volumes and 14 exchange clearances lack a matched numerical source or documented calculation. Even with clearance known, the sum of two volumes and one terminal half-life generally leave three distribution inputs underdetermined.</p>
<p>Retrieve the original parameter sets, including covariates and model structure. If these were chosen to match summary PK, record the selection rule and check peak and early distribution profiles.</p></div>
<div class="box"><div class="cap">Pharmacodynamics</div><h3>13 potency values have a reported target</h3>
<p>The project describes a target near stasis at 1× MIC and supplies tests of the final values. No archived fitting routine, objective trace or parameter uncertainty was located. The Hill fits use simulated responses and cannot establish the ODE rate constants.</p>
<p>Amikacin Kdm is the fourteenth potency value. The registry explicitly scales it and Csat fourfold with MIC. The arithmetic is reproducible, while the proportional transfer remains an assumption. The same ratio for EC50_ar lacks a documented rule.</p></div></div>
<h3>Evidence that changes the interpretation</h3><div class="scroll"><table><thead><tr><th style="width:20%">Item</th><th>What the audit found</th><th style="width:14%">Evidence</th></tr></thead><tbody>''')
for title,body,sids in [
('Adaptive resistance','The gentamicin paper estimated a concentration-proportional onset coefficient of 0.0426 L mg⁻¹ h⁻¹. The registry uses saturable onset with a ceiling of 0.55 h⁻¹. The paper fixed recovery at 0.0139 h⁻¹, compared with 0.09 h⁻¹ here. The two models apply adaptation to different processes.','P04'),
('Postantibiotic effect','A measured delay in regrowth combines several processes. A first-order time constant (1/k) or decay half-life (ln 2/k) describes one model state. Treating the delay as a dissociation rate would require a separate mapping.','P02 P06 P07 P11'),
('Clarithromycin','A plasma binding estimate of about 70% supports fu = 0.30 within its concentration range. The UK label implies about 0.20. The model terminal half-life of 7.38 h exceeds the New Zealand IV parent means of 3.8 h after a single 500 mg dose and 5.3 h after repeated doses.','B25 B02'),
('Clearance','Ciprofloxacin uses 26 L/h against about 35 L/h in the IV label. Clindamycin uses 15 L/h. Healthy IV plasma clearance of 0.27 ± 0.06 L/h/kg scales to 18.9 ± 4.2 L/h at 70 kg. Neither comparison determines a unique replacement.','B06 B24 B08'),
('Infusion times','The fixed 60 min for levofloxacin differs from the 90 min listed for 750 mg. At some simulated doses the fixed durations for clindamycin and vancomycin exceed the reviewed products’ recommended infusion rates. Use the schedules only as computational comparisons.','B04 B03 B07'),
('MIC context','Ceftazidime 1 mg/L falls in S for Enterobacterales and I for P. aeruginosa. Several systemic aminoglycoside entries have bracketed cutoffs. All 14 MICs serve as illustrative anchors without isolate-specific measurements.','M01'),
('External comparison','The vancomycin model gives 1.96 and 2.37 log₁₀ reduction at 4× and 16× MIC at 24 h. A cited study reported at least 3 log₁₀ for its tested strains. Differences in conditions preclude claiming a quantitative match.','P11')]:
    out(f'<tr><td><strong>{esc(title)}</strong></td><td>{esc(body)}</td><td>{links(sids)}</td></tr>')
out('''</tbody></table></div></section>''')

out('''<section id="table"><div class="cap">02 &nbsp; Parameter evidence</div><h2>Evidence for each value</h2>
<p>Choose a drug or search for a parameter, organism or source ID. Expand a row for its registry line, supporting evidence and any simulations used to assess sensitivity. The CSV uses 1 for dimensionless quantities.</p>
<div class="box"><strong>How to read the ratings</strong>
<p><span class="pill Direct">Direct</span> matches an explicit value in a relevant reference context, allowing equivalent units. <span class="pill Derived">Derived</span> follows from stated arithmetic or model equations. <span class="pill Calibrated">Calibrated</span> identifies a project-reported target with no retrievable fit history. <span class="pill Assumed">Assumed</span> covers nominal choices, transfers without a documented calculation and values supported only by context.</p>
<p class="muted">High confidence means clear support for the stated reference value or arithmetic. Moderate indicates approximate, conflicting or context-limited support. Low indicates weak traceability of the exact value. This judgment is separate from biological validity and statistical precision. A source found during review can corroborate a value without establishing its historical origin.</p></div>
<div class="controls"><label>Search<input id="search" type="search" placeholder="e.g. kar_on, Q, B25" autocomplete="off"></label>''')
for col,title in [('Drug','Drug'),('Group','Group'),('Status','Status'),('Confidence','Confidence')]:
    choices=sorted(set(r[col] for r in data))
    out(f'<label>{title}<select id="{col}"><option value="">All</option>'+''.join(f'<option>{esc(k)}</option>' for k in choices)+'</select></label>')
out('''<button type="button" id="reset">Reset</button></div>
<div class="controls"><label>Local screen<select id="flag"><option value="">All rows</option><option value="out">At least one change outside</option><option value="in">Both changes within</option></select></label><label>Order by<select id="order"><option value="base">Registry order</option><option value="drug">Drug A–Z</option><option value="parameter">Parameter A–Z</option><option value="impact">Largest change at 1× MIC</option></select></label>
<button id="detail" type="button">Expand rows</button></div>
<p class="muted"><span id="count" role="status">285 of 285 rows</span> &nbsp; · &nbsp; <a href="#scope">Review methods</a></p>
<div id="results" class="scroll" tabindex="0"><table id="register"><thead><tr><th style="width:19%">Drug and parameter</th><th style="width:15%">Value</th><th style="width:16%">Evidence</th><th>Comparison and rationale</th></tr></thead><tbody>''')
for i,r in enumerate(data):
    d,k=r['Drug'],r['Parameter']
    status=r['Status']
    flag='';impact=-1
    extra=''
    if (d,k) in screen:
        a=screen[d,k]
        flag='out' if a['Outside_either']=='True' else 'in'
        impact=a['Max_abs_change']
        text='At least one endpoint outside the window' if flag=='out' else 'Both endpoints inside the window'
        extra=f'<p><b>{text}.</b> At 1× MIC, E for −10%, baseline and +10% is {float(a["E_low"]):+.5f}, {float(a["E_base"]):+.5f} and {float(a["E_high"]):+.5f} log₁₀, respectively.</p>'
        extra+=f'<p>Within-template values across agents in model units — {esc(r["Within_template_PD_values"])}</p>'
    if r['Previous_sweep']:extra+=f'<p>Previous exploratory sweep — {esc(r["Previous_sweep"])}</p>'
    if r['Registry_line']:trace='Registry line '+r['Registry_line']
    else:trace='Calculated summary'
    ids=r['Source_IDs']
    sources=links(ids) or 'Model only'
    if ids:extra+='<p>'+ '<br>'.join(f'<a href="{esc(refs[x]["url"])}" target="_blank" rel="noopener">{x} · {esc(refs[x]["title"])}</a>' for x in ids.split())+'</p>'
    out(f'''<tr data-i="{i}" data-drug="{esc(d)}" data-parameter="{esc(k)}" data-group="{r['Group']}" data-status="{status}" data-confidence="{r['Confidence']}" data-flag="{flag}" data-impact="{impact}">
<td><strong>{esc(d)}</strong><span class="key">{esc(k)}</span><small>{r['Group']} · {r['Cohort']}</small></td><td><b>{num(r['Value'])}</b> {esc(r['Unit']) if r['Unit']!='1' else ''}<small>{esc(r['Meaning'])}</small></td>
<td><span class="pill {status}">{status}</span><small>{r['Confidence']} confidence</small><small>{sources}</small></td>
<td>{esc(r['Benchmark_or_range'])}<p class="muted">{esc(r['Basis'])}</p><details><summary>Trace and checks</summary><div><p>{trace} · {esc(r['Project_basis'])}</p><p>{esc(r['Code'])}</p><p>Organism context — {esc(r['Organism_context'])}</p>{extra}</div></details></td></tr>''')
out('''</tbody></table></div></section>
<section id="screen"><div class="cap">03 &nbsp; Independent checks</div><h2>How stable is the near-stasis target?</h2>
<p>All 14 agents met the project’s criteria at baseline. We repeated the 24-hour, constant 1× MIC calculation after changing each PD input individually by −10% and +10%. Each run held the MIC, all other inputs and the initial state fixed. The model was never recalibrated.</p>
<div class="note"><strong>82 of 145 PD inputs crossed the window in at least one direction.</strong> These included 73 of the 130 assumed inputs, eight of the 13 reported calibrations and one of two derived inputs. In total, 115 of 290 runs fell outside. These counts describe sensitivity at one endpoint. They do not estimate the probability of an error or a change in drug classification.</div>
<p class="muted">E = log₁₀ B(0) − log₁₀ B(24 h). Negative values indicate growth. The target requires E &lt; −0.5 at 0.5× MIC and −0.5 ≤ E ≤ 1.0 at 1× MIC. “Affected” counts inputs with at least one crossing. Select an agent to see those rows in the parameter register.</p>
<div class="scroll"><table id="sensitivity"><thead><tr><th>Agent</th><th class="n">E at 0.5×</th><th class="n">E at 1×</th><th class="n">E at 4×</th><th>Affected inputs</th><th class="n">Runs outside</th></tr></thead><tbody>''')
for r in stats:
    n=int(r['PD_inputs']);c=int(r['Inputs_crossing_1x_window']);d=r['Drug']
    out(f'<tr><td><a href="#table" data-select="{esc(d)}">{esc(d)}</a></td>'+''.join(f'<td class="n">{float(r[x]):+.3f}</td>' for x in ['E24_0.5x','E24_1x','E24_4x'])+
        f'<td><span class="plot"><i style="width:{100*c/n:.2f}%"></i></span>{c} / {n}</td><td class="n">{r["Tests_outside_1x_window"]} / {2*n}</td></tr>')
out('''</tbody></table></div>
<p>All 70 stored 24-hour reductions and 14 stored half-lives agree at the reported precision. The model’s RK45 solver and a tighter DOP853 integration of the same equations agreed on all 290 perturbation decisions. Their largest absolute difference across those runs was below 0.000001 log₁₀. A zero count only indicates stability under this particular screen.</p>
<p><strong>Where to focus first.</strong> Among the aminoglycosides, 40 of 51 PD inputs crossed at least once. The three agents share major assumptions. Prioritize the evidence for uptake, adaptation and damage parameters, including the shared onset and recovery terms. Joint changes, alternative model structures and effects on schedule classification remain untested by this screen.</p>
</section><section id="design"><div class="cap">04 &nbsp; Model and analysis choices</div><h2>Shared settings</h2>
<p>These choices define the simulations, numerical implementation and decision rules. They are outside the registry counts.</p>
<div class="scroll"><table><thead><tr><th>Setting</th><th>Value</th><th>Role</th><th>Location</th></tr></thead><tbody>''')
for r in rows('Shared_settings.csv'):
    out(f'<tr><td><strong>{esc(r["Setting"])}</strong><small>{esc(r["Group"])}</small></td><td>{esc(r["Value"])}</td><td>{esc(r["Interpretation"])}</td><td><small>{esc(r["File"])} · {esc(r["Location"])}</small></td></tr>')
out('''</tbody></table></div></section><section id="refs"><div class="cap">05 &nbsp; References</div><h2>Source register</h2>
<p>Each identifier links a row to an external comparator or mechanistic source. Study populations, routes, endpoints and model structures determine whether a comparison is transferable. Select a title to open the source online.</p>
<div class="scroll"><table><thead><tr><th>ID</th><th>Reference and location</th><th>Context</th></tr></thead><tbody>''')
for key,r in refs.items():
    out(f'<tr id="{key}"><td>{key}</td><td><a target="_blank" rel="noopener" href="{esc(r["url"])}">{esc(r["title"])}</a><small>{esc(r["locator"])}</small></td><td>{esc(r["context"])}</td></tr>')
out('''</tbody></table></div></section><section id="scope"><div class="cap">06 &nbsp; Methods and limits</div><h2>How the evidence was assessed</h2>
<p>This targeted review started with the registry, the project documentation and the model equations. It compared the declared sources and additional regulatory documents, studies and reviews where available. It was not a systematic literature review. A missing estimate means that a comparable value could not be traced in the material reviewed.</p>
<ul><li><b>Scope.</b> The registry is <code>antibiotic_mechanistic_refine_parameters.py</code>. Each input was matched to its literal value and line. PK denotes pharmacokinetics and PD denotes pharmacodynamics. The 10 primary and four additional agents use five shared templates.</li>
<li><b>Provenance.</b> Direct includes a reference amount explicitly stated per day or once daily and a documented reference infusion. Arithmetic over multiple administrations, per-kg scaling, binding complements and calculated summaries are derived. A point inside a range remains assumed unless a selection rule was documented. Amikacin scaling takes precedence over the broader calibration description. An assumption may be biologically plausible.</li>
<li><b>Ranges.</b> Benchmarks preserve the source’s units and statistical meaning. A mean ± SD, study-specific range, breakpoint and confidence interval answer different questions. No empirical bounds were invented. Within-template spans, the six previous sweeps and this audit’s ±10% screen describe model settings only.</li>
<li><b>PK calculations.</b> Vss = Vc + Vp. Define s = (CL + Q)/Vc + Q/Vp and β = (s − √(s² − 4 CL Q/(Vc Vp)))/2. The terminal half-life equals ln(2)/β. Both eigenvalues were checked against the disposition matrix. Calculated quantities inherit the uncertainty of their inputs.</li>
<li><b>Calibration.</b> The model was rerun at seven multiples of MIC. Five stored levels were checked for monotonicity using the project tests. The screen used unrounded results. It addresses local dependence of simulated stasis, without estimating parameter identifiability, prediction accuracy or clinical efficacy.</li>
<li><b>Boundaries.</b> Breakpoints use the EUCAST v16.1 human tables. No independent CLSI assessment was made. Reference amounts and schedules are simulation inputs. This audit provides no prescribing instructions or endorsement of any modeled regimen.</li></ul>
<p>Code, data, input hashes and regeneration instructions accompany the report. The baseline inputs were left unchanged.</p></section>
<footer><a href="#top">Back to findings</a> &nbsp; · &nbsp; <a href="#table">Parameter register</a></footer></main>''')

out('''<script>
const el=id=>document.getElementById(id);
const body=el('register').tBodies[0],all=Array.from(body.rows);
const fields=['Drug','Group','Status','Confidence','flag'];
const cache=new Map(all.map(row=>[row,row.textContent.toLowerCase()]));
const show=()=>{
  const query=el('search').value.trim().toLowerCase(),order=el('order').value;
  const sorted=all.slice().sort((a,b)=>{
    if(order==='base')return a.dataset.i-b.dataset.i;
    if(order==='impact')return b.dataset.impact-a.dataset.impact;
    return a.dataset[order].localeCompare(b.dataset[order]);
  });
  let n=0;
  const fragment=document.createDocumentFragment();
  for(const row of sorted){
    const match=query.length===1 ? row.dataset.parameter.toLowerCase()===query : cache.get(row).includes(query);
    row.hidden=!(match && fields.every(f=>!el(f).value || el(f).value===row.dataset[f.toLowerCase()]));
    if(!row.hidden)n++;
    fragment.append(row);
  }
  body.append(fragment);
  el('count').textContent=n+' of '+all.length+' rows'+(n?'':' — try a different filter');
  el('results').scrollTop=0;
};
function reset(){
  for(const f of fields)el(f).value='';
  el('order').value='base';
  el('search').value='';
}
for(const f of fields.concat(['order']))el(f).addEventListener('change',show);
el('search').addEventListener('input',show);
el('reset').onclick=()=>{reset();show()};
let opened=false;
el('detail').onclick=()=>{
  opened=!opened;
  for(const r of all)r.querySelector('details').open=opened;
  el('detail').textContent=opened?'Collapse rows':'Expand rows';
};
document.querySelectorAll('[data-select]').forEach(x=>x.onclick=()=>{
  reset();el('Drug').value=x.dataset.select;el('flag').value='out';show();
  if(!all.some(r=>!r.hidden)){el('flag').value='in';show()}
});
</script></body></html>''')
(p/'Audit.html').write_text(''.join(parts),encoding='utf-8')


