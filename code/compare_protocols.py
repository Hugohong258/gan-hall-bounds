"""Compare three fitting objectives, using identical paired fields for scoring.

The staged estimates follow the separate fits and fixed-intercept update in
Dill et al., Zenodo v1, 10.5281/zenodo.17673936 (2carrier.py). The reference
file reports rounded parameters, not the paired-field scores computed here.
This implementation does not import or run third-party analysis scripts.
"""
import csv,json
import numpy as np
from scipy.optimize import curve_fit
from certify import B, X, Y, base, save, check

def even(t,r,c,d):
    return r+c*t**2/(1+(t*d/c)**2)

def odd(t,h,c,d):
    return h*t-d*t**3/(1+(t*d/c)**2)

def staged():
    b,x,y=np.loadtxt(base/'data.csv',delimiter=',',skiprows=1).T
    x=(x+x[::-1])/2
    y=(y-y[::-1])/2
    check(len(b)==109,'source length')
    c0,_,r0=np.polyfit(b,x,4)[2:]
    minus_d,_,h0,_=np.polyfit(b,y,3)
    r,cx,dx=curve_fit(even,b,x,p0=[r0,c0,-minus_d])[0]
    h,cy,dy=curve_fit(odd,b,y,p0=[h0,c0,-minus_d])[0]
    def both(t,c,d):
        return np.concatenate([even(t,r,c,d),odd(t,h,c,d)])
    c,d=curve_fit(both,b,np.r_[x,y],p0=[c0,-minus_d])[0]
    # The six displayed estimates in the public file data_fit_results.txt.
    rounded=[format(v,'.2e') for v in (cx,dx,cy,dy,c,d)]
    check(rounded==['1.17e+00','1.21e-01','8.74e-01','9.08e-02','9.81e-01','7.69e-02'],
          'staged parameter comparison')
    return r,h,c,d

def main():
    fields=np.array(B,float)
    with (base/'checked/least_squares.csv').open() as f:
        ls=next(csv.DictReader(f))
    mm=json.loads((base/'certificates.json').read_text(encoding='utf-8'))['two']
    rows=[]
    for tag,source in [('staged_109',None),('profiled_55',ls),('minimax_55',mm)]:
        if source is None:
            r,h,c,d=staged()
        else:
            r,h,c,q=[float(source[k]) for k in ('r','h','c','q')]
            d=c*q
        check(min(r,h,c,d,h*d-c*c)>0,'two positive channels')
        x=even(fields,r,c,d)-np.array(X,float)
        y=odd(fields,h,c,d)-np.array(Y,float)
        rms=np.sqrt(np.mean(np.r_[x,y]**2))
        peak=max(abs(np.r_[x,y]))
        rows.append([tag,r,h,c,d,rms,max(abs(x)),max(abs(y)),peak])
    check(2.0593<rows[0][-1]<2.0595 and .6561<rows[0][5]<.6562,'staged score')
    check(2.1334<rows[1][-1]<2.1335 and .5802<rows[1][5]<.5803,'profiled score')
    check(1.16264172<rows[2][-1]<1.16264173,'minimax score')
    save(base/'checked','protocols',
         ['fit','c0','c1','c2','c3','rms_110_ohm','peak_X_ohm','peak_Y_ohm','peak_ohm'],rows)
    print('Three protocols, evaluated on the same 110 components:',[row[-1] for row in rows])
if __name__=='__main__':main()
