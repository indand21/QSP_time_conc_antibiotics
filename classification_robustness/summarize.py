"""Produce retention counts and frequency tables from the complete Sobol screen."""
from pathlib import Path
import sys
import pandas as pd
import numpy as np
H=Path(__file__).resolve().parent
if __name__=='__main__':
    p=Path(sys.argv[1]) if len(sys.argv)>1 else H
    t=pd.read_csv(p/'Draws.csv')
    checks=pd.read_csv(p/'Solver_checks.csv')
    assert len(checks)==42 and checks.Decisions_match.eq(1).all()
    base=t[t.Design=='Base'].set_index('Drug')
    assert len(base)==14 and base.Broad_same.sum()==base.Label_same.sum()==base.Index_same.sum()==base.MIC_pass.sum()==14
    t=t[t.Design!='Base'].copy()
    assert len(t)==4480 and not t.duplicated(['Drug','Design','Scramble','Point']).any()
    assert set(t.Drug)==set(base.index)
    assert t[t.Design=='PK10'].MIC_pass.min()==1
    for a in ['PK10','PD10','Joint20','Joint10']:
        counts=t[t.Design==a].groupby(['Drug','Scramble']).size()
        assert len(counts)==28 and counts.eq(64 if a=='Joint10' else 32).all()
    pair=t.pivot(index=['Drug','Scramble','Point'],columns='Design',values='MIC_pass').dropna()
    assert len(pair)==896 and pair.Joint10.eq(pair.PD10).all()
    for col in ['Class','Strict_class']:
        t[col+'_broad']=t[col].str.split(' \\(',regex=True).str[0]
    t['Strict_same']=t['Strict_class_broad']==t.Drug.map(base.Class.str.split(' \\(',regex=True).str[0])
    t['Both_same']=t.Index_same*t.Broad_same
    summary=[]
    for design,g in t.groupby('Design',sort=False):
        for drug,s in list(g.groupby('Drug',sort=False))+[('All',g)]:
            b=s[s.MIC_pass==1];valid=s[s.Pairs>0];strict=s[s.Strict_pairs>0]
            c=s.groupby('Scramble').Broad_same.sum()
            summary.append(dict(Design=design,Drug=drug,Base_class=base.at[drug,'Class'] if drug!='All' else '',
              Base_index=base.at[drug,'Index'] if drug!='All' else '',N=len(s),Broad_same=s.Broad_same.sum(),
              Broad_pct=round(100*s.Broad_same.mean(),2),Index_same=s.Index_same.sum(),Both_same=s.Both_same.sum(),Label_same=s.Label_same.sum(),
              Pass_N=len(b),Pass_broad_same=b.Broad_same.sum(),Pass_broad_pct=round(100*b.Broad_same.mean(),2),Pass_index_same=b.Index_same.sum(),
              Two_or_fewer=s.Pairs.le(2).sum(),No_pairs=s.Pairs.eq(0).sum(),Valid_broad_same=valid.Broad_same.sum(),
              Strict_N=len(strict),Strict_broad_same=strict.Strict_same.sum(),T_wins=s.Index.eq('%fT>MIC').sum(),
              AUC_wins=s.Index.eq('fAUC/MIC').sum(),Peak_wins=s.Index.eq('fCmax/MIC').sum(),
              RB_p05=s.RB.quantile(.05),RB_median=s.RB.median(),RB_p95=s.RB.quantile(.95),
              Min_index_gap=s.R2_margin.min(),Min_RB_margin=s.RB_margin.min(),AUC_slope_cap=s.Slope_cap.str.contains('A',na=False).sum(),
              Rep1_same=c[1],Rep2_same=c[2],Rep_N=len(s)//2))
    f=pd.DataFrame(summary)
    f.to_csv(p/'classification_summary.csv',encoding='utf-8-sig',index=False,float_format='%.7g')
    t.groupby(['Design','Drug','Class','Index','MIC_pass'],sort=False).size().reset_index(name='Count').to_csv(p/'Transitions.csv',index=False,encoding='utf-8-sig')
    print(f[(f.Drug=='All') | (f.Design=='Joint10')][['Design','Drug','N','Broad_same','Index_same','Label_same','Pass_N','Pass_broad_same','Two_or_fewer','No_pairs','Strict_N','Strict_broad_same','Peak_wins','Rep1_same','Rep2_same']].to_string(index=False))
    print('All affected drugs')
    print(f[(f.Drug!='All') & (f.N!=f.Broad_same)][['Design','Drug','Broad_same','N','Pass_broad_same','Pass_N']].to_string(index=False))
