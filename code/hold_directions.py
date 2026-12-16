"""Leave two entire current directions out at 10 K. No shape fit is used
for nominal predictions. The field-box sensitivity uses a common shape only
to translate uncertainty in the endpoint field to 14 T.
"""
from itertools import product
from fractions import Fraction as Q
from math import sqrt
from pathlib import Path
import csv,sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from direction import read, need, emit, HERE, M, OUT

ROOTS=Q('0.7071067811865475'),Q('0.7071067811865476')
need(ROOTS[0]**2<Q(1,2)<ROOTS[1]**2,'sqrt(1/2)')

def weights(a,w):
    v=[Q(1,2),w,Q(1,2)-w]
    return v if a=='B' else v[::-1]

def pred(a,x,m,w):
    v=[r*t for r,t in zip(x,weights(a,w),strict=True)]
    d=sum(v)
    need(d>0,'positive angular interpolation')
    return d,sum(t*r for t,r in zip(v,m,strict=True))/d

def range14(a,x,m,rho,field,eps):
    # Positive denominators. Each coordinate separately gives a linear
    # fractional function or a linear function. Corners suffice.
    def mr(y,d):
        return (y+d*eps)*(14/(14-d*field))**2
    out=[]
    for w in ROOTS:
        for s in product((-1,1),repeat=3):
            base=[y*(1+d*rho) for y,d in zip(x,s)]
            for t in product((-1,1),repeat=3):
                mm=[mr(y,d) for y,d in zip(m[:3],t)]
                out.append(pred(a,base,mm,w)[1])
    return min(out),max(out),mr(m[-1],-1),mr(m[-1],1)

def main():
    OUT.mkdir(exist_ok=True)
    data=read()
    with (HERE/'oxide_baseline.csv').open(encoding='utf8',newline='') as f:
        base=list(csv.DictReader(f))
    need(len(base)==10 and all(row['T_K']=='10' for row in base),'baseline count')
    xx={(r['interface'],r['bridge']):Q(r['R0_kohm']) for r in base}
    for r in base:
        for side in ('left','right'):
            need(abs(Q(r[side+'_tick_side'])/Q(r['R0_kohm'])-1)<Q('.01'),'tick interpolation')
    rows,scenarios=[],[]
    for u in ['001','110']:
        x=[xx[u,b] for b in 'ACE']
        for a in 'BD':
            errs=[]
            for j in range(1,15):
                m=[Q(data[u,10,b,j],M) for b in 'ACE'+a]
                xhat,yhat=pred(a,x,m[:3],sum(ROOTS)/2)
                err=yhat-m[-1]
                errs.append(err)
                rows.append([u,a,j,*[f'{float(v):.7f}' for v in
                            (xhat,xx[u,a],yhat,m[-1],err)]])
            for rho in [Q('.02'),Q('.05'),Q('.10')]:
                low,high,left,right=range14(a,x,m,rho,Q('.05'),Q('.12'))
                separated=low>right or high<left
                if u=='001':
                    need(separated,'001 held-out check')
                if u=='110':
                    need(separated==(a=='D' and rho==Q('.02')),'110 held-out check')
                rmse=sqrt(float(sum(e**2 for e in errs)/len(errs)))
                scenarios.append([u,a,float(rho),f'{rmse:.7f}',
                   *[f'{float(v):.7f}' for v in (low,high,left,right)],int(separated)])
    emit('oxide_heldout','interface bridge B_T R0_pred_kohm R0_read_kohm MR_pred_pp MR_read_pp error_pp',rows)
    emit('oxide_14T','interface bridge relative_R0_box rmse_all14_pp pred_low_pp pred_high_pp read_low_pp read_high_pp disjoint',scenarios)
    print("Angular interpolation checked on 56 held-out values across four traces.")

if __name__=='__main__':
    main()
