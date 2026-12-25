"""Build the parameter register from the registry snapshot and the curated evidence. Run check_values.py first."""
import ast, json, hashlib, re
from collections import Counter,defaultdict
from check_values import HERE,ROOT,ALL_DRUGS,derived,read,write
from pd_evidence import definitions,units,sources,locations,pd_record,potency
from design import settings,M,W,T,A,R

def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()
def lines():
    idx={}
    def unpack(node):
        return {ast.literal_eval(x):y for x,y in zip(node.keys,node.values)}
    for statement in ast.parse((ROOT/A).read_text(encoding='utf-8-sig')).body:
        if isinstance(statement,ast.AnnAssign) and statement.target.id in ('PRIMARY_DRUGS','EXTERNAL_VALIDATION_DRUGS'):
            for drug,node in unpack(statement.value).items():
                for param,v in unpack(node).items():
                    if param in ['PK','PD']:
                        for key,x in unpack(v).items(): idx[drug,key]=(x.lineno,ast.literal_eval(x))
                    if param in ['daily_dose','MIC']:idx[drug,param]=(v.lineno,ast.literal_eval(v))
    return idx
idx=lines()
external=defaultdict(dict)
for filename in ['PK1','PK2','MIC']:
    data=json.loads((HERE/'evidence'/f'{filename}.json').read_text(encoding='utf-8-sig'))
    assert not (set(sources)&set(data['sources']))
    sources.update(data['sources'])
    for name,d in data['drugs'].items():
        assert not set(external[name]).intersection(d)
        external[name].update(d)
assert set(external)==set(ALL_DRUGS)
assert all(re.match(r'https?://',s['url']) and all(s.values()) for s in sources.values())
screen={(r['Drug'],r['Parameter']):r for r in read(HERE/'PD_local_screen.csv')}
checks={r['Drug']:r for r in read(HERE/'Calibration_checks.csv')}
sweeps=defaultdict(list)
for r in read(ROOT/'sensitivity_analysis_results.csv'):
    sweeps[r['Drug'],r['Parameter']].append(float(r['Parameter_Value']))
def sweep(name,k):
    pair={('Ceftazidime','koff'):'kinact',('Azithromycin','koff_slow'):'kon'}
    for (n,x),vals in sweeps.items():
        y=pair.get((n,x))
        if name!=n or k not in (x,y):continue
        p=ALL_DRUGS[n]['PD']
        mult=p[k]/p[x]
        note=(' with '+(x if k==y else y)+' scaled proportionally') if y else ' alone'
        return f'{min(vals)*mult:.5g}–{max(vals)*mult:.5g} {units[k]}{note}'
    return ''
def given(drug,d):
    return {'CL':d['PK']['CL'],'Vc':d['PK']['Vc'],'Vp':d['PK']['Vp'],'Q':d['PK']['Q'],'fu':d['PK']['fu'],
            'infusion_duration':d['PK']['infusion_duration'],'daily_dose':d['daily_dose'],'MIC':d['MIC'],**d['PD']}
def span(d,k):
    values=[u['PD'][k] for u in ALL_DRUGS.values() if u['model_type']==d['model_type']]
    if len(values)==1: return 'One agent'
    if max(values)==min(values): return f'Shared at {values[0]:g}'
    return f'{min(values):g}–{max(values):g}'
def trace(d,k,category):
    if category=='Summary':return 'check_values.py, derived()'
    if category=='MIC':return 'Registry organism field and MIC comment'
    if category=='PD':
        if d=='Amikacin' and k in ('Csat','Kdm'):return 'Registry scaling comment'
        if k==potency[ALL_DRUGS[d]['model_type']]:return 'Reported potency target. Tests lines 127–155'
        if k in ('Bmax','gmax'):return 'Model definition and initial conditions'
        return 'Mechanistic class context only'
    return 'Registry and PK comparators in Sources.csv'
rows=[]
for name,d in ALL_DRUGS.items():
    vals=given(name,d)
    assert set(vals)==set(d['PK'])|set(d['PD'])|{'daily_dose','MIC'}
    assert set(external[name])==set(d['PK'])|{'daily_dose','MIC','Vss','t12_beta'}
    for k,v in {**vals,**derived(d)}.items():
        typ=d['model_type']
        group='PD' if k in d['PD'] else 'Summary' if k not in vals else 'MIC' if k=='MIC' else 'Administration' if k in ('infusion_duration','daily_dose') else 'PK'
        defn=definitions[k]
        if group=='PD':
            record=pd_record(name,d,k,float(checks[name]['E24_1x']))
            if typ=='vancomycin' and k=='n_lys':defn='Hill power for stress-mediated killing'
            if typ=='aminoglycoside' and k=='kkill':defn='Ribosomal damage-mediated killing rate coefficient'
        else:record=external[name][k]
        category,confidence,benchmark,why,ids=record
        if k=='Vss':why=f"{d['PK']['Vc']:g} + {d['PK']['Vp']:g} = {v:g} L. "+why
        if k=='t12_beta':why='ln(2) divided by the slow eigenvalue of the disposition rate matrix. '+why
        if k in vals:
            line,val=idx[name,k]
            assert val==v
        else:line=''
        assert category in ('Direct','Derived','Calibrated','Assumed') and confidence in ('High','Moderate','Low')
        assert all(x in sources for x in ids.split()) and v>0 and why and benchmark
        assert ids or k in ['Bmax','gmax']
        if k in ['fu','gamma_ar','Kcw','S50','D50','Kdna']: assert v<=1.
        code=M+' lines 65–77, 122–154' if k=='infusion_duration' else M+' lines '+locations[typ] if group=='PD' else M+' lines 53–100, 193–200' if group in ['PK','Summary'] else W+' lines 191–224, 353–371'
        rows.append(dict(Drug=name,Parameter=k,Value=round(v,6),Unit=units[k],Group=group,Status=category,Confidence=confidence,
            Meaning=defn,Benchmark_or_range=benchmark.strip().rstrip('.')+'.',Basis=why.strip(),Source_IDs=ids,
            Project_basis=trace(name,k,group),Registry_line=line,Code=code,Role='Input' if k in vals else 'Calculated output',
            Template=typ,Cohort='Primary' if d['cohort']=='primary' else 'Additional',Organism_context=d['target_pathogen'],
            Within_template_PD_values=span(d,k) if group=='PD' else '',Previous_sweep=sweep(name,k),
            Source_links=' | '.join(sources[x]['url'] for x in ids.split())))
assert len(rows)==285 and len(idx)==257 and len(screen)==145
assert set(idx)=={(r['Drug'],r['Parameter']) for r in rows if r['Role']=='Input'}
assert set(screen)=={(r['Drug'],r['Parameter']) for r in rows if r['Group']=='PD'}
assert len(set((r['Drug'],r['Parameter']) for r in rows))==285
assert all(r['Status']=='Assumed' for r in rows if r['Parameter'] in ('Vc','Vp','Q'))
assert all(r['Status']=='Derived' for r in rows if r['Group']=='Summary')
assert sum(bool(r['Previous_sweep']) for r in rows)==8
assert ALL_DRUGS['Amikacin']['MIC']==4*ALL_DRUGS['Gentamicin']['MIC']
for k in ('Csat','Kdm'):
    assert ALL_DRUGS['Amikacin']['PD'][k]==4*ALL_DRUGS['Gentamicin']['PD'][k]
claimed=set(x for r in rows for x in r['Source_IDs'].split())
print(len(claimed),'linked sources. Unused',set(sources)-claimed)
assert set(sources)==claimed
write('parameter_provenance.csv',rows)
write('Sources.csv',[{'ID':k,**s} for k,s in sorted(sources.items())])
write('Shared_settings.csv',[dict(Group=g,Setting=k,Value=v,Interpretation=why,File=f,Location=n) for g,k,v,why,f,n in settings])
write('Input_hashes.csv',[dict(File=f,SHA256=digest(ROOT/f)) for f in [A,M,W,R,T,'mechanistic_simulation_results.csv','sensitivity_analysis_results.csv']])
for group in ('PK','Administration','MIC','PD','Summary','All inputs'):
    item=[r for r in rows if (r['Role']=='Input' if group=='All inputs' else r['Group']==group)]
    print(group,len(item),Counter(r['Status'] for r in item),Counter(r['Confidence'] for r in item))


