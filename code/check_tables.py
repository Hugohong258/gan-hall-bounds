"""Regression tests for the command line and signed decimal enclosures."""
import csv
from itertools import product
from random import Random
from fractions import Fraction as Q
from density import ROOT,OUT,E,need,numbers,save
from bar_direction import round_bound
from certify import outward
from hall_check import table,density,shape

def signed():
    for x in [Q(i,97) for i in range(-213,214)]+numbers('-100.01 -.33333333333 -.000000001'):
        for digit in (2,7,9):
            unit=Q(1,10**digit)
            for lo,hi in [(round_bound(x,digit),round_bound(x,digit,True)),
                          (outward(x,False,digit),outward(x,True,digit))]:
                need(x-unit<Q(lo)<=x<=Q(hi)<x+unit,'incorrect rounding')

def enclose(row,tag,lo,hi,n):
    e=Q(1,10**n)
    need(lo-e<Q(row[tag+'lo'])<=lo<=hi<=Q(row[tag+'hi'])<hi+e,tag+' interval')

def ratios(row,tag,vectors):
    use=[(r-q)/(s-q)for q,r,s in product(*vectors) if q!=s]
    q,s=vectors[0],vectors[2]
    if min(s)<=max(q) and max(s)>=min(q):
        need(row[tag+'lo']==row[tag+'hi']=='','ambiguous denominator')
    else:
        enclose(row,tag,min(use),max(use),9)

def raw_tables():
    # Read the signed rows from scratch. Do not import the integer pairing.
    with (ROOT/'sample_c.csv').open(newline='',encoding='utf-8') as f:
        raw={(t['scan'],int(t['step'])):t for t in csv.DictReader(f)}
    with (OUT/'sample_c_three.csv').open(newline='',encoding='utf-8') as f:
        results=list(csv.DictReader(f))
    need(len(results)==704,'three-field results')
    for r in results:
        key=r['channel']
        x,y,b=[],[],[]
        for name in ('low','mid','high'):
            k=int(r[name]);scan=r['scan']
            p,q=raw[scan,k],raw[scan,-k]
            x.append((Q(p['Rx'+key])+Q(q['Rx'+key]))/2)
            y.append((Q(p['Ry'+key])-Q(q['Ry'+key]))/2)
            b.append(Q(9*k,1000))
        e=Q(r['error']);d=Q(r['dB'])
        lo,hi=shape((b,x,y),b,d,e,e,Q(0),Q(0))
        enclose(r,'det',lo,hi,7)
        need(bool(int(r['separated']))==(hi<0 or lo>0),'determinant decision')
        ratios(r,'x',[(v-e,v+e) for v in x])
        ratios(r,'y',[[(v+u)/(w+z) for u,z in product((-e,e),(-d,d))] for v,w in zip(y,b)])
    return len(results)

def demo():
    vals=[]
    data=table(ROOT/'published_bar.csv',Q(2))
    unit='density_lower_1e13_cm-2'
    for label,args,i,j in [('nominal','0 1 1 0 0','5.62327200','5.34467669'),
                           ('calibrated','.02 1.1 1.2 .02 .05','5.26724047','5.08423597')]:
        d=density(data,*numbers(args))
        short,t=d['isotropic_short_tests'],d['two_anisotropic_currents']
        need(short[unit]==i and t[unit]==j,'GaN case')
        if label=='nominal':
            need(d['four_readings_only'][unit]=='5.60809479','four readings')
        else:need(d['four_readings_only'] is None,'field shifts')
        vals.append([label,short['method'],*short['B_T'],i,j])
    save('short_tests','case isotropic_method p_T c_T isotropic_1e13 tensor_1e13',vals)
    try:table(ROOT/'published_bar.csv',None)
    except ValueError:pass
    else:raise RuntimeError('pooled temperatures')
    for wrong in ['.6 1 1 0 0','0 -1 1 0 0','0 0 0 0 1']:
        try:density(data,*numbers(wrong))
        except ValueError:continue
        raise RuntimeError('invalid settings accepted')

def witnesses():
    # Generate fixed carrier populations, invert the full conductivity sum,
    # shift the abscissae and put measured coordinates at box corners.
    random=Random(41503)
    fields=numbers('1 1.8 3 4.2 5.4 6.6 7.8 9')
    counts=[0,0]
    for j in range(120):
        iso=j%3!=0
        count=(2 if j%3!=2 else 3+j%4)
        layers=[]
        for i in range(count):
            n=Q(random.randrange(10,100),50)
            mu=Q(random.randrange(1,8)*10+6*i,400)
            ratio=Q(1) if iso else Q(random.randrange(6,21),10)
            layers.append((n,mu,ratio))
        true=sum(n for n,_,_ in layers)
        opts=numbers('.02 .1 .1 .02 .05' if j%2 else '0 0 0 0 0')
        d,ex,ey,dg,ds=opts
        sx=1+ds*random.choice([-1,1]);g=1+dg*random.choice([-1,1])
        X,Y=[],[]
        for B in fields:
            v=B+d*random.choice([-1,1])
            a=c=h=Q(0)
            for n,mu,k in layers:
                w=E*10**17*n*mu/(1+(mu*v)**2)
                a+=w*k;c+=w/k;h+=w*mu*v
            X.append((c/(a*c+h*h)+ex*random.choice([-1,1]))/sx)
            Y.append((h/(a*c+h*h)+ey*random.choice([-1,1]))/g)
        data=fields,X,Y
        res=density(data,*opts)
        if iso:
            for label in ('isotropic_short_tests','four_readings_only'):
                q=res[label]
                if q is not None:
                    need(Q(q['density_lower_1e13_cm-2'])<=true,'false isotropic exclusion')
                    counts[0]+=1
        if count==2:
            q=res['two_anisotropic_currents']
            if q is not None:
                need(Q(q['density_lower_1e13_cm-2'])<=true,'false tensor exclusion')
                counts[1]+=1
            lo,hi=shape(data,[fields[0],fields[3],fields[-1]],*opts)
            need(lo<=0<=hi,'false collinearity exclusion')
    need(min(counts)>25,'too few informative checks')
    return counts

if __name__=='__main__':
    signed()
    demo()
    print('PASS. Signed and outward enclosures on',raw_tables(),'three-field rows.')
    print('PASS. Independent synthetic curves 120, checked density limits',witnesses())
