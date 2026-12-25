"""Use the unmodified Python study to verify every broad switch and near-boundary case."""
from study import H, gen, check, get_context, init
import csv,sys
from pathlib import Path

def main():
    target=Path(sys.argv[1]) if len(sys.argv)>1 else H
    rows=list(csv.DictReader((target/'Draws.csv').open(encoding='utf-8-sig')))
    tasks=[];prior=[]
    for t,r in zip(gen(),rows,strict=True):
        assert t[:4]==(r['Drug'],r['Design'],int(r['Scramble']),int(r['Point']))
        if t[1]=='Base': continue
        if (not int(r['Broad_same']) or float(r['R2_margin'])<0.0002 or float(r['RB_margin'])<0.002 or
            min(abs(float(r['E1'])+.5),abs(float(r['E1'])-1),abs(float(r['Ehalf'])+.5))<0.002 or
            abs(float(r['R2_C'])-.9)<.0002 or abs(float(r['RB'])+2.)<.002 or int(r['Pairs'])==0):
            tasks.append(t);prior.append(r)
    print(len(tasks),'original-workflow repeats',flush=True)
    with get_context('spawn').Pool(int(sys.argv[2]) if len(sys.argv)>2 else 4,init,(None,)) as pool,(target/'Decision_checks.csv').open('w',encoding='utf-8-sig',newline='') as stream:
        from study import runone
        for i,(old,fresh) in enumerate(zip(prior,pool.imap(runone,tasks),strict=True)):
            r={k:fresh[k] for k in ['Drug','Design','Scramble','Point','Class','Index','Pairs','MIC_pass','Broad_same']}
            r.update(RB_difference=abs(fresh['RB']-float(old['RB'])),Max_R2_difference=max(abs(fresh['R2_'+k]-float(old['R2_'+k])) for k in 'TAC'),
                       Agreement=int(all(old[k]==str(fresh[k]) for k in ['Class','Index','Pairs','MIC_pass','Strict_class','Strict_pairs'])))
            if i==0:w=csv.DictWriter(stream,fieldnames=list(r));w.writeheader()
            w.writerow(r)
if __name__=='__main__':main()
