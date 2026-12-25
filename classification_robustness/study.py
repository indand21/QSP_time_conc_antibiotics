"""Run the classification sensitivity study with the original fits, filters and classification rule."""
import sys, os, ctypes, math, csv, json, argparse, subprocess, tempfile, time
from pathlib import Path
from multiprocessing import get_context
for var in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']:
    os.environ[var]='1'
H=Path(__file__).resolve().parent
ROOT=H.parent
sys.path.insert(0,str(ROOT))
import numpy as np
from scipy.stats import qmc
import run_antibiotic_qsp_workflow as w
from pk_indices import indices
KEY={
 'betalactam':'kinact koff ksyn kdeg klysis Kcw n_lys',
 'aminoglycoside':'kup0 alpha Csat kefflux kdam Kdm n_d krep kar_on kar_off EC50_ar gamma_ar kkill D50 n_kill',
 'macrolide':'kon koff_slow kprot_inhib krep_prot kkill_slow',
 'fluoroquinolone':'kbind kunbind kdna_gen kdna_rep kkill H Kdna',
 'vancomycin':'kbind_cw koff_cw kstress kstress_rep kbact S50 n_growth n_lys'}
PKEY='CL Vc Q Vp fu infusion_duration'.split()
G=np.geomspace(.02,4.,12)
DRUGS=w.ALL_DRUGS
SC={'Joint10':(.10,128),'PK10':(.10,64),'PD10':(.10,64),'Joint20':(.20,64)}
BASE={x['Drug']:x for x in csv.DictReader((ROOT/'mechanistic_qsp_scores.csv').open(encoding='utf-8-sig'))}
lib=None
def init(path):
    global lib
    if not path:return
    lib=ctypes.CDLL(str(path)).endpoints
    arr=np.ctypeslib.ndpointer(dtype=np.float64,ndim=1,flags='C_CONTIGUOUS')
    lib.argtypes=[ctypes.c_int,arr,arr,arr,ctypes.c_double,ctypes.c_double,arr]
    lib.restype=ctypes.c_int

def inputs(name,sc,u):
    d=DRUGS[name];pk=d['PK'].copy();pd=d['PD'].copy()
    if sc!='Base':
        width=SC[sc][0]
        for key,x in zip([*PKEY[:5],*pd],u,strict=True):
            ispk=key in pk
            if (ispk and sc=='PD10') or (not ispk and sc=='PK10'):continue
            a=pk if ispk else pd
            lo=a[key]*(1-width);hi=a[key]*(1+width)
            if key in ('fu','gamma_ar','Kcw','D50','Kdna','S50'):hi=min(1.,hi)
            a[key]=lo+x*(hi-lo)
    return pk,pd
def gen():
    for n in DRUGS: yield n,'Base',0,0,[]
    for rep in (1,2):
        draws={n:qmc.Sobol(5+len(d['PD']),scramble=True,seed=260000+100*rep+i).random_base2(6)
               for i,(n,d) in enumerate(DRUGS.items())}
        for sc,(_,count) in SC.items():
            for j in range(count//2):
                for n in DRUGS:yield n,sc,rep,j+1,draws[n][j].tolist()
def full(d,pk,pd):
    typ=d['model_type'];mic=d['MIC'];daily=d['daily_dose']
    df,t,a,c,rb,n=w.evaluate_dose_fractionation(w.TwoCompartmentPK(**pk),typ,pd,mic,daily,G)
    model=w.create_pd_model(typ,pd)
    controls=[]
    for m in [0,.5,1.,4.,16.]:
        s=model.simulate(t_eval=np.linspace(0.,24.,121),Cfunc=lambda t:mic*m,B0=1e6,events=[0.,24.])
        controls.append(6.-float(s['log10_CFU'][-1]))
    return df.Log_Reduction_24h.to_numpy(),controls,[t,a,c],rb,n
def evaluate(task,reference=False):
    name,sc,rep,j,u=task
    d=DRUGS[name];typ=d['model_type'];mic=d['MIC'];daily=d['daily_dose']
    pk,pd=inputs(name,sc,u)
    if lib is None or reference:
        e,controls,fits,rb,n=full(d,pk,pd)
    else:
        keys=['gmax','Bmax']+KEY[typ].split()
        assert set(keys)==set(pd) and set(PKEY)==set(pk)
        pars=np.array([pd[x] for x in keys],float)
        out=np.empty(53)
        status=lib(list(KEY).index(typ),pars,np.array([pk[x] for x in PKEY],float),G,daily,mic,out)
        if status or not np.isfinite(out).all():raise ArithmeticError(task)
        e=out[:48];controls=out[48:]
        ix=indices(w.TwoCompartmentPK(**pk),mic,daily,G)
        fits=[w.fit_hill_model(x,e) for x in ix.T]
    x,y=e.reshape(12,4)[:,[1,3]].T
    use=(np.maximum(x,y)>-2.85)&(np.minimum(x,y)<5.75)
    strict=(np.minimum(x,y)>-2.85)&(np.maximum(x,y)<5.75)
    N=int(sum(use));delta=x-y
    mean=float(np.mean(delta[use])) if N else 0.
    if lib is None or reference: assert n==N and abs(rb-mean)<1e-10
    assert all(math.isfinite(f['MSE']) and math.isfinite(f['AICc']) for f in fits)
    score=w.compute_class_agnostic_scores(*fits,mean)
    b=BASE[name];label=score['Classification'];win=score['Dominant_Index']
    r2=[f['R2'] for f in fits]
    a,h,m,k,l=controls
    passed=h<-.5 and -.5<=m<=1 and a<=h<=m<=k<=l+1e-6
    st=float(np.mean(delta[strict])) if strict.any() else None
    stlabel=w.compute_class_agnostic_scores(*fits,st)['Classification'] if st is not None else ''
    row=dict(Drug=name,Design=sc,Scramble=rep,Point=j,Class=label,Index=win,
      Broad_same=int(w.check_concordance(label,b['Classification'])=='Full'),Label_same=int(label==b['Classification']),
      Index_same=int(win==b['Dominant_Index']),RB=mean,Pairs=N,Strict_pairs=int(sum(strict)),Strict_RB=st,Strict_class=stlabel,
      MIC_pass=int(passed),E0=a,Ehalf=h,E1=m,E4=k,E16=l,R2_T=r2[0],R2_A=r2[1],R2_C=r2[2],
      R2_margin=sorted(r2)[-1]-sorted(r2)[-2],RB_margin=abs(abs(mean)-.5),
      Slope_cap=''.join(key for key,f in zip('TAC',fits) if f['params'][3]>19.9999),
      Parameters=json.dumps({**pk,**pd},separators=(',',':')))
    return row,e
def runone(task):
    return evaluate(task)[0]
def check(task):
    r,e=evaluate(task);s,y=evaluate(task,True)
    out={k:r[k] for k in ('Drug','Design','Scramble','Point')}
    out.update(Max_E_error=max(abs(e-y)),Max_control_error=max(abs(r[k]-s[k]) for k in ['E0','Ehalf','E1','E4','E16']),
        Max_R2_error=max(abs(r['R2_'+k]-s['R2_'+k]) for k in 'TAC'),RB_error=abs(r['RB']-s['RB']),
        Decisions_match=int(all(r[k]==s[k] for k in ['Class','Index','MIC_pass','Pairs','Strict_class','Strict_pairs'])))
    if r['Design']=='Base':
        b=BASE[r['Drug']]
        assert s['Class']==b['Classification'] and s['Index']==b['Dominant_Index'] and s['MIC_pass']==1
        assert round(s['RB'],2)==float(b['Informative_RB_q6_q24'])
        for k,l in zip('TAC',['fT','fAUC','fCmax']):assert round(s['R2_'+k],4)==float(b['R2_'+l+'_MIC'])
    return out

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--workers',type=int,default=4)
    ap.add_argument('--reference',action='store_true',help='Use the original Python integration for every scenario')
    ap.add_argument('--check',action='store_true')
    ap.add_argument('--output',type=Path,default=H)
    opt=ap.parse_args()
    opt.output.mkdir(exist_ok=True,parents=True)
    path=opt.output/('Solver_checks.csv' if opt.check else 'Draws.csv')
    tasks=list(gen())
    if opt.check:
        tasks=[t for t in tasks if t[1]=='Base' or (t[1] in ('Joint10','Joint20') and t[2]==1 and t[3]==1)]
    with tempfile.TemporaryDirectory() as tmp:
        dll=None
        if not opt.reference:
            dll=Path(tmp)/('endpoints.dll' if os.name=='nt' else 'endpoints.so')
            cmd=['g++','-O3','-std=c++17','-shared']+(['-static-libgcc','-static-libstdc++'] if os.name=='nt' else ['-fPIC'])
            subprocess.run(cmd+[str(H/'endpoint.cpp'),'-o',str(dll)],check=True)
        t=time.perf_counter()
        with get_context('spawn').Pool(opt.workers,init,(dll,)) as pool,path.open('w',newline='',encoding='utf-8-sig') as stream:
            for i,r in enumerate(pool.imap(check if opt.check else runone,tasks,chunksize=1),1):
                if i==1:wri=csv.DictWriter(stream,fieldnames=list(r));wri.writeheader()
                wri.writerow(r)
                if i%100==0 or i==len(tasks) or i==14:
                    stream.flush();print(i,len(tasks),round(time.perf_counter()-t,2),flush=True)
if __name__=='__main__':main()
