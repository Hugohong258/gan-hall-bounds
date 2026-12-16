"""Exact interval tests of the directional MR shape on 280 published values.
The null model relaxes the tensor constraint on the five amplitudes. A pass
is necessary, not sufficient, for a homogeneous parallel pair of sheets.
"""
from pathlib import Path
from fractions import Fraction as Q
import csv

HERE=Path(__file__).resolve().parent
OUT=HERE/'checked'
LETTERS='ABCDE'
M=10**6  # MR resolution of the search in percentage points
TEST=120000  # 0.12 percentage point reference slice
L=100    # field unit in inverse tesla for computing integer-scaled bounds

def need(ok,detail):
    if not ok:
        raise ValueError(detail)

def read():
    with (HERE/'oxide.csv').open(encoding='utf8',newline='') as f:
        rr=list(csv.DictReader(f))
    need(len(rr)==280 and sum(int(r['paths']) for r in rr)==1082,'symbol count')
    data={}
    for r in rr:
        key=(r['interface'],int(r['T_K']),r['bridge'],int(r['abs_B_T']))
        need(key not in data and Q(r['max_offset_T'])<Q('.033') and
             Q(r['range_pp'])<Q('.055'),'rounding or duplicate')
        y=M*Q(r['MR_pp'])
        need(y>0 and y.denominator==1,"input resolution")
        data[key]=int(y)
    return data

def interval(series,E,db):
    """Intersection over all pairs of lower and upper limits on amplitude.
    db is an integer in units of 0.01 T. E is an integer in units of 1e-6 pp.
    Ratios are compared by cross multiplication, avoiding binary arithmetic.
    """
    lo,hi=Q(0),None
    limiting_low=limiting_high=''
    for a,readings in series.items():
        for j,u in readings.items():
            if u<=E:
                continue
            x=(j*L+db)**2
            for k,v in readings.items():
                y=(k*L-db)**2
                # (u-E)(L^2/x+z) <= (v+E)(L^2/y+z)
                p=L*L*((v+E)*x-(u-E)*y)
                q=x*y*(u-v-2*E)
                if q==0 and p<0:
                    return None
                if q<0 and p*lo.denominator<q*lo.numerator:
                    lo=Q(p,q)
                    limiting_low=f'{a}:{j}/{k}'
                if q>0 and (hi is None or p*hi.denominator<q*hi.numerator):
                    hi=Q(p,q)
                    limiting_high=f'{a}:{j}/{k}'
                if hi is not None and lo>hi:
                    return None
    return lo,hi,limiting_low,limiting_high

def confirm(series,E,db,res):
    # Direct interval evaluation at a single z, independent of pair reduction.
    z=(res[0]+res[1])/2 if res[1] is not None else res[0]+1
    for a,s in series.items():
        l=max([Q(0)]+[(v-E)*(Q(L**2,(j*L+db)**2)+z) for j,v in s.items()])
        u=min((v+E)*(Q(L**2,(j*L-db)**2)+z) for j,v in s.items())
        need(u>=l,(a,l,u))
    return z

def threshold(s,db):
    l,u=-1,2*M
    need(interval(s,u,db) is not None,'initial bracket')
    while l+1<u:
        m=(l+u)//2
        if interval(s,m,db) is None:
            l=m
        else:
            u=m
    feasible=interval(s,u,db)
    need(l<0 or interval(s,l,db) is None,'lower check')
    z=confirm(s,u,db,feasible)
    return u,z

def emit(name,labels,rows):
    with (OUT/(name+'.csv')).open("w",encoding='utf8',newline="") as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(labels.split())
        w.writerows(rows)

def decimal(x):
    return 'inf' if x is None else f'{float(x):.10f}'

def main():
    OUT.mkdir(exist_ok=True)
    data=read()
    table=[];detail=[]
    for u in ['001','110']:
        for t in [10,2]:
            for first,last in [(1,14),(1,13),(8,14)]:
                s={a:{j:data[u,t,a,j] for j in range(first,last+1)} for a in LETTERS}
                for db in [0,5]:
                    joint,z=threshold(s,db)
                    single=[]
                    for a in LETTERS:
                        own={a:s[a]}
                        m,w=threshold(own,db)
                        single.append(m)
                        test=interval(own,TEST,db)
                        if test:
                            confirm(own,TEST,db,test)
                            extra=[decimal(test[0]),decimal(test[1]),test[2],test[3]]
                        else:
                            extra=['empty','empty','','']
                        detail.append([u,t,first,last,db/L,a,m/M,decimal(w)]+extra)
                    test=interval(s,TEST,db)
                    need((test is not None)==(joint<=TEST) and max(single)<=joint,'nested models')
                    if test:
                        confirm(s,TEST,db,test)
                    extra=[decimal(test[0]),decimal(test[1])] if test else ['empty','empty']
                    table.append([u,t,first,last,db/L,max(single)/M,joint/M,decimal(z)]+extra)
                    if (first,last,db)==(1,14,5):
                        if t==10:
                            need(max(single)<TEST and (joint<TEST)==(u=='110'),'10 K check')
                        else:
                            need(min(single)>4*M//10,'2 K check')
    emit('oxide_common','interface T_K first_T last_T field_box_T separate_upper_pp common_upper_pp witness_z_T-2 lo_at_0.12_T-2 hi_at_0.12_T-2',table)
    emit('oxide_individual','interface T_K first_T last_T field_box_T bridge upper_pp witness_z_T-2 lo_at_0.12_T-2 hi_at_0.12_T-2 lo_pair hi_pair',detail)
    print("Directional shape tests passed. Each positive upper threshold is tight to 1e-6 pp.")

if __name__=='__main__':
    main()
