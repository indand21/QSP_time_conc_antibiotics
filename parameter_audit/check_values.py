"""Recalculate derived PK summaries and screen the existing model at its MIC anchors."""
from pathlib import Path
import sys, math, csv
import numpy as np
from scipy.integrate import solve_ivp
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT))
from antibiotic_mechanistic_refine_parameters import ALL_DRUGS
from antibiotic_mechanistic_pd import create_pd_model

def write(name, rows):
    with (HERE/name).open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

def read(name):
    with name.open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f))

def derived(d):
    p=d['PK']
    vc,vp,cl,q=(p[k] for k in ('Vc','Vp','CL','Q'))
    fast,slow=sorted(np.linalg.eigvals([[ (cl+q)/vc, -q/vp],[-q/vc,q/vp]]),reverse=True)
    assert abs(slow.imag)<1e-11 and abs(fast.imag)<1e-11
    fast,slow=float(fast.real),float(slow.real)
    assert fast>slow>0
    s=(cl+q)/vc+q/vp
    assert abs(slow-(s-math.sqrt(s*s-4*cl*q/(vc*vp)))/2)<1e-10
    return dict(Vss=vc+vp,t12_beta=math.log(2)/slow)

def effect(d,mult,pars):
    m=create_pd_model(d['model_type'],pars)
    out=m.simulate(t_eval=np.linspace(0,24,121),Cfunc=lambda t: mult*d['MIC'],B0=1e6,events=[0.,24.])
    e=6-float(out['log10_CFU'][-1])
    assert math.isfinite(e) and e<=6.00001
    return e

def inside(e):return -.5<=e<=1.

def cross_check(d,pars):
    """Separate integration of the same right-hand side at 1x MIC."""
    typ=d['model_type']
    init={'betalactam':[0.,1.], 'aminoglycoside':[0.,0.,0.],
          'macrolide':[0.,1.], 'fluoroquinolone':[0.,0.], 'vancomycin':[0.,0.]}[typ]
    rhs=create_pd_model(typ,pars)._rhs(lambda t:d['MIC'])
    def floor(t,y): return y[-1]
    floor.terminal=True
    floor.direction=-1
    res=solve_ivp(rhs,(0,24),init+[math.log(1e6)],events=floor,
        method='DOP853',rtol=1e-10,atol=1e-12)
    assert res.success
    return 6.-res.y[-1,-1]/math.log(10.)

def main():
    reference={r['Drug']:r for r in read(ROOT/'mechanistic_simulation_results.csv')}
    checks=[]; screens=[]
    for name,d in ALL_DRUGS.items():
        base=reference[name]
        p=d['PD']
        a=derived(d)
        assert round(a['t12_beta'],2)==float(base['PK_t12_beta_h'])
        assert d['MIC']==float(base['MIC_mg_L']) and d['daily_dose']==float(base['Clinical_Daily_Dose_mg'])
        es={m:effect(d,m,p) for m in (0,.5,1,2,4,8,16)}
        for m in (0,.5,1,4,16):
            assert round(es[m],2)==float(base[f'LogRed_24h_{m:g}x']), (name,m,es[m])
        assert es[.5]<-.5 and inside(es[1])
        assert es[0]<=es[.5]<=es[1]<=es[4]<=es[16]+1e-6
        assert inside(cross_check(d,p))
        for k,v in p.items():
            lo,hi=[effect(d,1,{**p,k:v*f}) for f in (.9,1.1)]
            low2,high2=[cross_check(d,{**p,k:v*f}) for f in (.9,1.1)]
            assert (inside(low2),inside(high2))==(inside(lo),inside(hi))
            screens.append(dict(Drug=name,Parameter=k,Value=v,Value_low=round(.9*v,10),Value_high=round(1.1*v,10),
                E_low=round(lo,6),E_base=round(es[1],6),E_high=round(hi,6),Low_pass=inside(lo),High_pass=inside(hi),
                Outside_either=not(inside(lo) and inside(hi)),Max_abs_change=round(max(abs(lo-es[1]),abs(hi-es[1])),6),
                DOP853_max_abs_diff=round(max(abs(lo-low2),abs(hi-high2)),10)))
        ss=[r for r in screens if r['Drug']==name]
        checks.append(dict(Drug=name,Vss_L=a['Vss'],t12_beta_h=round(a['t12_beta'],6),
            **{f'E24_{k:g}x':round(v,6) for k,v in es.items()},Growth_0_5x='Pass',Near_stasis_1x='Pass',
            Monotone_test_5_points='Pass',PD_inputs=len(ss),Inputs_crossing_1x_window=sum(r['Outside_either'] for r in ss),
            Tests_outside_1x_window=sum((not r['Low_pass'])+(not r['High_pass']) for r in ss)))
    assert len(checks)==14 and len(screens)==145
    print('Maximum solver difference over the 290 perturbations',max(r['DOP853_max_abs_diff'] for r in screens))
    write('Calibration_checks.csv',checks)
    write('PD_local_screen.csv',screens)
    print(len(checks),'agents,',len(screens),'PD inputs,',sum(r['Outside_either'] for r in screens),'with at least one endpoint outside,',
        sum(r['Tests_outside_1x_window'] for r in checks),'out of',2*len(screens),'perturbations outside')
if __name__=='__main__':
    main()


