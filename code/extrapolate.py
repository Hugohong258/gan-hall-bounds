"""Out-of-grid tests at 3 K and sensitivity to the warm S3 panels.
No plotted warm-temperature slope is treated as a blind measurement.
"""
import numpy as np
from density import rows, read, save, need
from bar_grid import withheld
from predict_bar import starts, predict, physical
from transfer import fit, versions, source_fit, target_fit, curve

def metrics(err):
    return [np.sqrt(np.mean(err**2)),np.max(abs(err)),
            *np.sqrt(np.mean(err**2,axis=1)),*np.max(abs(err),axis=1)]

def extra():
    grids=versions()
    target=np.array(withheld(),float)
    out=[];tests=[]
    for j in range(5):
        src=grids[j,3]
        for f in ([(166,795),(168,819)] if j==0 else [(166,795)]):
            for key in ['fixed2','tensor4','scalar3','scalar4','free4']:
                lo,hi,ini=starts(key)
                def fun(p):
                    return (predict(src[0],p,f,key)-src[1:]).ravel()
                p,cv,edge,rms=fit(fun,ini,lo,hi)
                if key=='tensor4':
                    need(physical(p,f),'nonphysical tensor')
                test=predict(target[0],p,f,key)
                e=test-target[1:]
                # Repeat scaling from the training graph alone.
                alt=target[1:].copy()
                alt[0]*=src[1,0]/float(rows('plot_3K')[0]['X_ohm'])
                lab=[j,*f,key]
                out.append([*lab,cv,edge,rms,*metrics(e),metrics(test-alt)[0],
                            *p,*(['']*(4-len(p)))])
                for i,B in enumerate(target[0]):
                    tests.append([*lab,B,*target[1:,i],*test[:,i],*e[:,i]])
    labels='extraction f1_T f2_T model '
    save('additional',labels+'converged active fit_rms rms peak rms_X rms_Y max_X max_Y '
         'rms_training_scale p1 p2 p3 p4',out)
    save('additional_rows',labels+'B_T X Y X_pred Y_pred err_X err_Y',tests)
    print(len(out),'additional-grid fits,',len(tests),'test pairs,',sum(t[4] for t in out),
          'of',len(out)*3,'starts converged,',sum(t[5] for t in out),'active bounds.')

def warm(T,offset):
    data=[v for v in rows('plot_warm') if int(v['T_K'])==T]
    a=next(v for v in rows('plot_coefficients') if v['panel']=='S1c_bar' and int(v['T_K'])==T)
    gamma=float(a['c1_ohm_per_T'])+offset
    b,x,w=np.array([[float(v[k]) for v in data] for k in ['B_grid_T','X_ohm','W_ohm']])
    need(np.array_equal(b,np.array(read(3)[0],float)),'warm S3 grid')
    return np.array([b,x,w+gamma*b]),gamma

def explore():
    out=[];tests=[];fits=[]
    for T1 in (3,20):
        src=np.array(read(T1),float)
        for model,f in [('scalar4',(166,795)),('free4',(0,0))]:
            h,a,d,n,k,r=source_fit(src,f,model)
            fits.append((n,k))
            for rule in (['free_counts'] if model=='free4' else ['absolute','fractional','fixed']):
                for T in (3,50,130):
                    if T1==T: continue
                    for off in ([-.02,0.,.02] if T!=3 else [0.]):
                        if T==3:
                            train=np.array(read(3),float)[:,:2]
                            test=np.array(withheld(),float)
                            gamma=''
                        else:
                            target,gamma=warm(T,off)
                            train=target[:,:2].copy()
                            test=target[:,2:].copy()
                        x=a if rule!='fixed' else np.array([460.,320.])
                        base,c,good,active,rms=target_fit(train,h,x,d,rule)
                        pred=curve(test[0],h,base,c)
                        e=pred-test[1:]
                        labels=[T1,T,rule,off,gamma]
                        out.append([*labels,*h,*base,*c,good,active,rms,*metrics(e)])
                        for j,B in enumerate(test[0]):
                            tests.append([*labels,B,*test[1:,j],*pred[:,j],*e[:,j]])
    labels='source_K target_K rule slope_offset slope_restored '
    save('warm_transfer',labels+'h1 h2 a1 a2 c1 c2 converged active fit_rms rms peak '
         'rms_X rms_Y max_X max_Y',out)
    save('warm_rows',labels+'B_T X Y X_pred Y_pred err_X err_Y',tests)
    print(len(out),'warm or extra-grid transfer tests,',len(tests),'pairs,',
          sum(t[11] for t in out)+sum(t[0] for t in fits),'of',3*(len(fits)+len(out)),
          'starts converged,',sum(t[12] for t in out)+sum(t[1] for t in fits),'active bounds.')

if __name__=='__main__':
    extra()
    explore()
