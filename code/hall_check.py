"""Apply the paper's short Hall-bar tests to paired positive field magnitudes.

CSV columns B_T,X_ohm,Y_ohm. Use sheet ohms and a positive hole Hall sign
for density tests. Select one T_K if the table contains more than one trace.
Use --triple for a three-field shape test allowing both signs. This option
also works on raw resistance axes with constant scale factors. The scripts
do not convert sample geometry. No test here confirms a mechanism.
"""
import argparse,csv,json
from fractions import Fraction as Q
from itertools import product,combinations
from pathlib import Path
from density import E,DENS,need
from record_check import tensor_bound
from bar_direction import round_bound

def table(path,temp):
    with path.open(encoding='utf-8-sig',newline='') as f:
        tab=csv.DictReader(f)
        need({'B_T','X_ohm','Y_ohm'}<=set(tab.fieldnames or []),'need B_T,X_ohm,Y_ohm')
        if temp is not None:need('T_K' in tab.fieldnames,'no T_K column')
        rows=[r for r in tab if temp is None or Q(r['T_K'])==temp]
    need(len(rows)>1,'need at least two rows from one trace')
    if 'T_K' in tab.fieldnames:
        need(len(set(Q(r['T_K']) for r in rows))==1,'select one trace with --temp')
    cols=('B_T','X_ohm','Y_ohm')
    values=sorted(tuple(Q(r[k]) for k in cols)for r in rows)
    return tuple(list(x) for x in zip(*values))

def validate(data,db,ex,ey,dg,ds):
    B,X,Y=data
    need(len(B)==len(set(B))==len(X)==len(Y) and len(B)>1,'need distinct pairs')
    need(min(db,ex,ey,ds,dg)>=0 and max(ds,dg)<1,'check tolerances and gains')
    need(min(B)>db and all(v-u>2*db for u,v in zip(B,B[1:])),
         'use ordered, positive, disjoint field intervals')

def shape(data,trip,db,ex,ey,dg,ds):
    validate(data,db,ex,ey,dg,ds)
    B,X,Y=data
    need(len(trip)==3 and len(set(trip))==3 and set(trip)<=set(B),
         'select three distinct measured fields')
    xs=[];vs=[]
    # Common positive gains can be divided out, expanding absolute errors.
    for t in trip:
        i=B.index(t)
        xs.append([X[i]-ex/(1-ds),X[i]+ex/(1-ds)])
        u=[(Y[i]+a*ey/(1-dg))/(t+b*db)for a,b in product([-1,1],repeat=2)]
        vs.append([min(u),max(u)])
    det=[]
    for x in product(*xs):
        for v in product(*vs):
            det.append(x[0]*(v[1]-v[2])+x[1]*(v[2]-v[0])+x[2]*(v[0]-v[1]))
    return min(det),max(det)

def density(data,db,ex,ey,dg,ds):
    validate(data,db,ex,ey,dg,ds)
    B,X,Y=data
    need(min(X)*(1-ds)>ex and min(Y)*(1-dg)>ey,
         'positive sheet-resistance and hole Hall intervals required for density')
    unit=1/(E*10**17)
    choices=[]
    for i,p in enumerate(B):
        yp=(1+dg)*Y[i]+ey
        choices.append((yp/(p-db),'Hall only',[p]))
    # Eq. (11), using p+db <= t <= c-db. Under field uncertainty the
    # upper numerator remains quadratic in t. Include its interior minimum.
    for i,j in combinations(range(len(B)),2):
        p,c=B[i],B[j]
        D=(1-ds)*(X[j]-X[i])-2*ex
        if D<=0:continue
        pl,pu,cl,cu=p-db,p+db,c-db,c+db
        yp,yc=(1+dg)*Y[i]+ey,(1+dg)*Y[j]+ey
        choices.append((yp/pl-2*cu*D/(cu*cu-pl*pl),'two fields at t=c',[p,c]))
        choices.append((yc/cl-2*pl*D/(cu*cu-pl*pl),'two fields at t=p',[p,c]))
        A=yp/pl-yc/cu
        if A>0 and pu<=D/A<=cl:
            t=D/A
            v=(cu-t*t/cu)*yc+(t*t/pl-pl)*yp-2*t*D
            choices.append((v/(cl*cl-pu*pu),'two fields with optimized t',[p,c]))
    # The four-reading formula needs exact field ratios.
    four=[]
    if not db:
        for p in B:
            u=p/7
            if any(a*u not in B for a in (9,11,15)):continue
            i,j,k,l=(B.index(a*u) for a in (7,9,11,15))
            delta=X[l]-X[i]
            rhs=(1+dg)*(5*Y[j]+Y[k])-8*(delta-ds*abs(delta))+16*ex+6*ey
            four.append((rhs/(56*u),'four readings',[p,9*u,11*u,15*u]))
    def item(candidates):
        if not candidates:return None
        v,key,fields=min(candidates)
        return {'method':key,'B_T':[float(q) for q in fields],
                'density_lower_1e13_cm-2':round_bound(unit/v,8) if v>0 else None,
                'nonpositive_slope_cap_excludes_finite_density':v<=0}
    tensor=None
    if len(B)>=3 and (1-ds)*(X[-1]-X[0])>2*ex:
        cap,m,p,z=tensor_bound(data,db,ex,ey,dg,ds)
        if cap>0:
            tensor={'density_lower_1e13_cm-2':round_bound(cap*DENS,8),
                    'l_m_p_c_T':[float(b)for b in (B[0],m,p,B[-1])]}
    return {'isotropic_short_tests':item(choices+four),'four_readings_only':item(four),
            'two_anisotropic_currents':tensor,
            'scope':'Constant symmetric dissipation, unit Hall factors, holes only. '
                    'Short lower bounds, not full spectrum optimization. A missing bound is inconclusive.'}

def main():
    a=argparse.ArgumentParser(description=__doc__,formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument('file',type=Path)
    a.add_argument('--temp',type=Q,help='select this T_K')
    a.add_argument('--ex',type=Q,required=True,help='absolute tolerance in X, ohms')
    a.add_argument('--ey',type=Q,required=True,help='absolute tolerance in Y, ohms')
    a.add_argument('--db',type=Q,default=Q(0),help='absolute tolerance in field, tesla')
    a.add_argument('--dg',type=Q,default=Q(0),help='fractional Hall gain allowance')
    a.add_argument('--ds',type=Q,default=Q(0),help='fractional longitudinal gain allowance')
    a.add_argument('--triple',type=Q,nargs=3,help='three measured field magnitudes, shape test only')
    arg=a.parse_args()
    try:
        data=table(arg.file,arg.temp)
        opts=arg.db,arg.ex,arg.ey,arg.dg,arg.ds
        if arg.triple:
            lo,hi=shape(data,arg.triple,*opts)
            test={'determinant_interval':[round_bound(lo,9),round_bound(hi,9,True)],
                  'excludes_two_constant_channels':bool(lo>0 or hi<0),
                  'scope':'Either carrier sign. A determinant interval containing zero is inconclusive.'}
        else:test=density(data,*opts)
    except (ValueError,TypeError,OSError,ZeroDivisionError) as err:
        a.error(str(err))
    print(json.dumps(test,indent=2))
if __name__=='__main__':main()
