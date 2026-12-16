"""Compare the two independent CSV intercepts to joint plot symbols.

A nearest neighbor is not a sample assignment. There is no assumption about
the number of unpublished sweeps. RMS residuals are a separate diagnostic.
"""
from certify import base,check,save
from compare_protocols import staged
import csv
import numpy as np
from scipy.optimize import least_squares

def fit(cut):
    b,x,y=np.loadtxt(base/'data.csv',delimiter=',',skiprows=1).T
    x=(x+x[::-1])/2
    y=(y-y[::-1])/2
    mask=abs(b)>=cut
    b,x,y=b[mask],x[mask],y[mask]
    # Independent fits with three free coefficients per parity, as in Table I.
    def ex(p):
        r,c,q=p
        return r+c*b*b/(1+(q*b)**2)-x
    def ey(p):
        h,d,q=p
        return h*b-d*b**3/(1+(q*b)**2)-y
    def opt(fun,initial):
        sols=[least_squares(fun,[*initial,q],gtol=1.e-13,ftol=1.e-13,xtol=1.e-13)
              for q in [.035,.10,.2]]
        best=min(sols,key=lambda v:v.cost)
        check(best.success and best.cost>0,'least-squares fit')
        check(all(abs(t.cost-best.cost)<1.e-9 for t in sols),'multi-start cross-check')
        return best.x,np.linalg.norm(best.fun)/np.sqrt(len(b)-3)
    (r,c,qx),rx=opt(ex,[339,1.2])
    (h,d,qy),ry=opt(ey,[26,.09])
    check(len(b)==(58 if cut else 109),'retained signed points')
    return [cut,len(b),r,h,c,d,abs(qx),abs(qy),rx,ry]

def run():
    folder=base/'checked';folder.mkdir(exist_ok=True)
    rows=list(csv.DictReader((base/'plot_coefficients.csv').read_text(encoding='utf8').splitlines()))
    check([sum(r['panel']==v for r in rows) for v in ['2c_sheet','S1c_bar']]==[26,16],
          'the two sets of joint markers')
    vals=np.array([[float(r['c0_ohm']),float(r['c1_ohm_per_T'])] for r in rows])
    fits=[fit(0),fit(.5)]
    check(np.max(abs(np.array(fits[0][2:4])-staged()[:2]))<1.e-5,'archived intercepts')
    save(folder,'source_fits',['min_abs_B_T','signed_n','c0_ohm','c1_ohm_per_T','c2_XX',
                              'c3_XY','q_XX','q_XY','rms_XX_ohm','rms_XY_ohm'],fits)
    scores=[]
    for z in fits:
        logdiff=np.abs(np.log(vals/np.array(z[2:4])))
        d=np.max(logdiff,axis=1)
        order=np.argsort(d)
        i,j=order[:2]
        check((rows[i]['panel'],rows[i]['T_K'])==('2c_sheet','10'),'nearest marker')
        check(np.all(np.argmin(logdiff,axis=0)==i),'two separate nearest coordinates')
        check(d[i]<.0005 and d[j]-d[i]>.008,'separation')
        # The following margin permits independent +/-0.002 changes to each
        # log coordinate of both the target and every candidate point.
        check(d[i]+.004<d[j]-.004,'geometric ranking sensitivity')
        print('cutoff',z[0],'nearest two (K, log-distance)',
              [(rows[k]['T_K'],round(d[k],7)) for k in order[:2]],
              'nearest bar',min((round(d[k],7),rows[k]['T_K']) for k in order
                                  if rows[k]['panel']=='S1c_bar'))
        for rank,k in enumerate(order,1):
            scores.append([z[0],rank,rows[k]['panel'],rows[k]['T_K'],*vals[k],
                          *logdiff[k],d[k]])
    save(folder,'series_match',['cutoff_T','rank','panel','T_K','c0_ohm','c1_ohm_per_T',
                                'abs_log_c0_ratio','abs_log_c1_ratio','max_abs_log_ratio'],scores)
    shared=list(csv.DictReader((base/'plot_shared.csv').read_text(encoding='utf8').splitlines()))
    check([int(t['B_T']) for t in shared]==[-1,-2,-3,-5,-7,-9],'common negative fields')
    for row in shared:
        t,m,y,x,w,r,h=map(float,row.values())
        check(abs(x/(1+m/100)-r)<.001 and abs((y-w)/t-h)<.001,'cross-panel identities')
        check(abs(r-332.53)<.01 and abs(h-26.79)<.02,'cross-panel consistency')
if __name__=='__main__':run()
