"""All specified cross-version predictions, including failures.
Read the pre-test source coefficients from the local snapshot. The
published target calibration only receives the low-field prefix.
"""
import csv
import numpy as np
from density import ROOT,save,need
from transfer import curve,target_fit,source_fit,versions,fit
from predict_bar import starts,predict
from extrapolate import metrics
import coupling
from record_check import published

def snapshot(kind,T,f,model,cols):
    with (ROOT.parent/'pretest'/'checked'/(kind+'.csv')).open(encoding='utf-8',newline='') as h:
        found=[r for r in csv.DictReader(h) if r['extraction']=='0' and int(r['source_K'])==T
                and r['model']==model and (int(r['f1_T']),int(r['f2_T']))==f]
    need(len(found)==1,'source record')
    return np.array([float(found[0][k]) for k in cols.split()])

def get_sources(T,f):
    data=versions()[0,T]
    spec='free4' if f==(0,0) else 'scalar4'
    s=snapshot('transfer_source',T,f,spec,'h1 h2 A10 A20 frac1 frac2')
    h,a,d=s.reshape(3,2)
    h0,a0,d0,*_=source_fit(data,f,spec)
    need(np.max(np.abs(curve(data[0],h0,a0,a0*d0)-curve(data[0],h,a,a*d)))<.001,'source drift')
    p=fixed=None
    if spec=='scalar4':
        p=snapshot('coupled_sources',T,f,'friction','a1 a2 u v')
        p0=coupling.source(data,f,'friction')[0]
        need(np.max(abs(coupling.curve(data[0],p,f,'friction')-
                        coupling.curve(data[0],p0,f,'friction')))<.001,'coupled drift')
        # Direct, uncalibrated constant scalar reference at the specified counts.
        lo,hi,ini=starts('fixed2')
        pars=fit(lambda r:(predict(data[0],r,f,'fixed2')-data[1:]).ravel(),ini,lo,hi)[0]
        fixed=h/(.1*pars[:2])
    return h,a,d,p,fixed

def main():
    scores=[];byrow=[];direct=[];overlap=[]
    for T in (3,20):
        src=versions()[0,T]
        for U in (2,17):
            target=np.array(published(U),float)
            need(np.array_equal(src[0],target[0]),'common fields')
            ex,ey=np.max(abs(target[1:]-src[1:]),axis=1)
            overlap.append([T,U,ex,ey,int(ex<=.25 and ey<=.50)])
        for f in [(166,795),(168,819),(0,0)]:
            h,a,d,p,fixed=get_sources(T,f)
            methods=['free_counts'] if p is None else ['absolute','fractional','fixed','fixed_ratio']
            for U in (2,17):
                for var in range(5):
                    obs=np.array(published(U,var),float)
                    pref=obs[:,:2].copy()
                    test=obs[:,2:].copy()
                    need(max(pref[0])<=2 and min(test[0])>2,'target split')
                    for key in methods:
                        if key=='fixed_ratio':
                            uncal=coupling.curve(obs[0],p,f,'friction')
                            val,g,e,c,pr=coupling.assess(pref,test,p,f,'friction',key)
                        else:
                            uncal=curve(obs[0],h,(fixed if key=='fixed' else a),
                                       (np.zeros(2) if key=='fixed' else a*d))
                            base=np.array([460.,320.]) if key=='fixed' else a
                            a1,coef,g,e,c=target_fit(pref,h,base,d,key)
                            pr=curve(test[0],h,a1,coef)
                            val=np.r_[a1,coef]
                        lab=[var,T,U,*f,key]
                        if key!='fractional': # uncalibrated identical to absolute
                            direct.append([*lab,*metrics(uncal-obs[1:]),*metrics(uncal[:,2:]-test[1:])])
                        err=pr-test[1:]
                        scores.append([*lab,g,e,*val,c,*metrics(err)])
                        for i,B in enumerate(test[0]):
                            byrow.append([*lab,B,*test[1:,i],*pr[:,i],*err[:,i]])
    fields='variant source_K target_K f1_T f2_T rule '
    stats='rms peak rms_X rms_Y max_X max_Y'
    save('published_overlap','source_K target_K max_X max_Y overlaps',overlap)
    save('published_direct',fields+stats+' '+' '.join('suffix_'+s for s in stats.split()),direct)
    save('published',fields+'converged active a1 a2 c1_or_u c2_or_v cal_rms '+stats,scores)
    save('published_rows',fields+'B_T X Y X_pred Y_pred err_X err_Y',byrow)
    print('Cross-version. Calibrated',len(scores),'fits,',sum(r[6] for r in scores),
          'of',3*len(scores),'starts converged,',sum(r[7]>0 for r in scores),'on a bound.',
          len(direct),'direct transfers.')

if __name__=='__main__':main()
