"""Exact re-scoring of the main cross-temperature comparison.
Rebuild the complex determinant at the archived target parameters with
rational arithmetic. No floating-point fit or transfer code is imported.
Checks the restrictions and rounded scores, not training optimality.
"""
import csv
from fractions import Fraction as Q
from math import isqrt
from density import ROOT, CONV, rows, need, save
from record_check import bar, pretest

BENCH = {(3,20):[277,1594,507,686],(20,3):[542,1740,798,1142],
         (3,17):[2190,3032,2441,2689],(20,2):[3378,3750,2817,4318],
         (3,2):[3216,3062,3225,3744],(20,17):[2226,2085,2273,3185]}
RULES=['absolute','fractional','fixed_ratio','free_counts']
MARGIN=Q(1,10**9)

def source(T,rule):
    coupled=rule=='fixed_ratio'
    name='coupled_sources' if coupled else 'transfer_source'
    kind='friction' if coupled else 'free4' if rule=='free_counts' else 'scalar4'
    f=('0','0') if rule=='free_counts' else ('166','795')
    with (ROOT.parent/'pretest'/'checked'/(name+'.csv')).open(newline='',encoding='utf8') as fp:
        row,=[d for d in csv.DictReader(fp) if int(d['source_K'])==T and d['extraction']=='0'
              and d['model']==kind and (d['f1_T'],d['f2_T'])==f]
    return row

def determinant(B,h,k,a,b,c,d,friction):
    x=(B/9)**2
    off=Q(0)
    if friction:
        t=k/(h+k)
        q=(1-x)*c+x*d
        need(q>=0,'negative friction')
        a,b,off=a+q*(1-t)**2,b+q*t*t,-q*t*(1-t)
    else:
        a,b=a+x*c,b+x*d
    need(a>0 and a*b>off**2,'positive dissipation')
    # Z=det(M)/(M11+M22-2*M12), M=A+i B diag(h,k).
    r,s=a*b-h*k*B**2-off**2,(a*k+b*h)*B
    v,w=a+b-2*off,(h+k)*B
    return (r*v+s*w)/(v*v+w*w),(s*v-r*w)/(v*v+w*w)

def floor8(squared):
    k=isqrt(int(squared*10**16))
    return '%d.%08d'%divmod(k,10**8)

def check(record):
    T,U=int(record['source_K']),int(record['target_K'])
    rule=record['rule']
    origin=source(T,rule)
    a,b,c,d=(Q(record[x]) for x in 'a1 a2 c1_or_u c2_or_v'.split())
    need(min(a,b)>0,'target baselines')
    h,k=CONV/166,CONV/795
    if rule=='free_counts':
        h,k=Q(origin['h1']),Q(origin['h2'])
        need(c==d==0,'unchanged mobility')
    elif rule=='fixed_ratio':
        need(abs(a/b-Q(origin['a1'])/Q(origin['a2']))<MARGIN,'bare ratio')
        need(abs(d-c-Q(origin['v'])+Q(origin['u']))<MARGIN,'friction transfer')
    else:
        actual,keys=((c,d),('c1','c2')) if rule=='absolute' else ((c/a,d/b),('frac1','frac2'))
        need(all(abs(r-Q(origin[key]))<MARGIN for r,key in zip(actual,keys)),'scalar transfer')
    dx=[];dy=[]
    for B,X,Y in zip(*bar(U)):
        u,v=determinant(B,h,k,a,b,c,d,rule=='fixed_ratio')
        dx.append(u-X)
        dy.append(v-Y)
    def mse(r):
        return sum(v*v for v in r)/len(r)
    cal=mse(dx[:2]+dy[:2])
    x,y=dx[2:],dy[2:]
    pred=mse(x+y)
    expected=BENCH[T,U][RULES.index(rule)]
    need(len(x)==len(y)==6 and Q(2*expected-1,2000)**2<pred<Q(2*expected+1,2000)**2,
         'printed prediction '+str((T,U,rule)))
    peak=max(map(abs,x+y))
    return [T,U,rule,*map(floor8,[cal,pred,mse(x),mse(y),peak*peak])]

def run():
    pretest()
    out=[check(d) for d in rows('forecast_examples')]
    need(len(out)==24 and len({tuple(t[:3]) for t in out})==24,'transfer table coverage')
    save('score_check','source_K target_K rule calibration_floor rms_floor rms_X_floor rms_Y_floor peak_floor',out)
    print('PASS. Rational re-evaluation of 24 forecasts, 288 test entries, all listed restrictions.')

if __name__=='__main__':
    run()
