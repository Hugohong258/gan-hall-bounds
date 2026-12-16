"""Isotropic currents with field-dependent interband friction.
Each source model has four parameters. The simpler decompositions are
reported as sensitivity checks, never as additional observations.
"""
import numpy as np
from density import CONV,need,save
from transfer import versions,fit
from bar_grid import withheld
from extrapolate import metrics,warm

def curve(B,p,f,model):
    h,k=float(CONV)/np.array(f)
    H=h+k
    t=k/H
    x=(B/9)**2
    a,b,u,v=p
    # A = diag(a,b) + Q outer([1-t,-t],[1-t,-t])
    Q=u+(v-u)*x if model=='friction' else np.zeros_like(B)
    need(min(a,b)>0 and min(Q)>=-1.e-7,'nonpositive input')
    z=a*t*t+b*(1-t)**2+1j*(h*k/H)*B-(a*t-b*(1-t))**2/(a+b+Q+1j*H*B)
    if model=='series':
        z+=u*x/(1+v*x)
    return np.array([z.real,z.imag])

def invert(B,p,f,model):
    h,k=float(CONV)/np.array(f)
    t=k/(h+k)
    a,b,u,v=p
    w=np.array([1-t,-t])
    values=[]
    for field in B:
        x=(field/9)**2
        g=np.diag([a+1j*h*field,b+1j*k*field])
        if model=='friction':
            g+=(u+(v-u)*x)*np.outer(w,w)
        y=1/np.linalg.solve(g,np.ones(2)).sum()
        if model=='series':
            y+=u*x/(1+v*x)
        values.append([y.real,y.imag])
    return np.array(values).T

def source(data,f,model):
    if model=='friction':
        lo,hi=[10,10,0,0],[1.e4]*4
        ini=[[470,340,1,600],[600,380,10,850],[1400,450,250,50],[1800,180,400,850]]
    else:
        lo,hi=[10,10,0,0],[5000,5000,5000,50]
        ini=[[500,300,120,0],[700,400,350,.5],[350,500,60,4],[2000,200,20,0]]
    return fit(lambda p:(curve(data[0],p,f,model)-data[1:]).ravel(),ini,lo,hi)

def carried(p,rule):
    # Offset and scaling rules are reported separately. Parameter count
    # at the target is two except for the explicitly marked three-base fit.
    a,b,u,v=p
    m=max(0.,u-v)
    if rule in ['fixed_Q','series']:
        return lambda q:np.r_[q,p[2:]],[[400,280],[500,400],[1800,220]], [10,10],[1.e4,1.e4]
    if rule=='fixed_ratio':
        fun=lambda q:np.r_[p[:2]*q[0],q[1],q[1]+v-u]
        lo=[.01,m];hi=[20,1.e4]
        init=[[1,m+400],[1.3,m+600],[.6,m+100]]
    if rule=='equal_shift':
        fun=lambda q:np.r_[p[:2]+q[0],q[1],q[1]+v-u]
        lo=[10.-min(a,b),m];hi=[1.e4,1.e4]
        init=[[0,m+400],[20,m+600],[100,m+100]]
    if rule=='scaled_Q':
        need(u>0,'zero denominator')
        fun=lambda q:np.r_[p[:2]*q[0],q[1],v*q[1]/u]
        lo=[.01,0];hi=[20,1.e4]
        init=[[1,400],[1.3,600],[.6,100]]
    if rule=='three_base':
        fun=lambda q:np.r_[q,q[2]+v-u]
        lo=[10,10,m];hi=[1.e4]*3
        init=[[200,390,m+400],[330,320,m+300],[1700,200,m+200]]
    return fun,init,lo,hi

def assess(train,test,p,f,model,rule):
    convert,ini,lo,hi=carried(p,rule)
    def fun(q):
        return (curve(train[0],convert(q),f,model)-train[1:]).ravel()
    q,good,edge,score=fit(fun,ini,lo,hi)
    value=convert(q)
    pred=curve(test[0],value,f,model)
    need(np.max(abs(pred-invert(test[0],value,f,model)))<1.e-8,'direct target inversion')
    return value,good,edge,score,pred

def main():
    all_data=versions()
    dense=np.array(withheld(),float)
    base=[];results=[];predictions=[];cv=[];folds=[];grid=[]
    for j in range(5):
        for T in (3,20):
            data=all_data[j,T]
            for f in ([(166,795),(168,819)] if j else [(166,795),(168,819),(164,771),(164,819),(168,771)]):
                for model in (['friction','series'] if j==0 and f in [(166,795),(168,819)] else ['friction']):
                    limited=(j!=0 or f not in [(166,795),(168,819)])
                    key=[j,T,*f,model]
                    p,good,edge,score=source(data,f,model)
                    estimate=curve(data[0],p,f,model)
                    need(abs(estimate-invert(data[0],p,f,model)).max()<1.e-8,'direct source inversion')
                    base.append([*key,good,edge,*p,*metrics(estimate-data[1:])])
                    if T==3:
                        u=curve(dense[0],p,f,model)
                        grid.append([*key,*metrics(u-dense[1:])])
                    if not limited:
                        for method,masks in [('pairs',np.eye(8,dtype=bool)),
                                         ('blocks',np.repeat(np.eye(4,dtype=bool),2,axis=1))]:
                            test_err=[]
                            for fold,keep in enumerate(masks,1):
                                q,k,active,rms=source(data[:,~keep],f,model)
                                o=data[:,keep]
                                predicted=curve(o[0],q,f,model)
                                test_err.append(predicted-o[1:])
                                folds.append([*key,method,fold,k,active,rms,*q,*metrics(test_err[-1])])
                            cv.append([*key,method,*metrics(np.concatenate(test_err,axis=1))])
                    if model=='series':
                        cases=['series']
                    elif limited:
                        cases=['fixed_ratio','fixed_Q']
                    else:
                        cases=['fixed_ratio','fixed_Q','equal_shift','scaled_Q','three_base']
                    for rule in cases:
                        targets=[23-T]
                        if not limited and rule in ['fixed_ratio','fixed_Q','series']:
                            targets.extend([50,130])
                        for dest in targets:
                            target=all_data[j,dest] if dest in (3,20) else warm(dest,0.)[0]
                            pars,g,e,cal,pred=assess(target[:,:2].copy(),target[:,2:].copy(),p,f,model,rule)
                            err=pred-target[1:,2:]
                            tags=[*key,rule,dest]
                            results.append([*tags,g,e,*pars,cal,*metrics(err)])
                            for i,b in enumerate(target[0,2:]):
                                predictions.append([*tags,b,*target[1:,i+2],*pred[:,i],*err[:,i]])
    keys='extraction source_K f1_T f2_T model '
    cols='rms peak rms_X rms_Y max_X max_Y'
    save('coupled_sources',keys+'converged active a1 a2 u v '+cols,base)
    save('coupled_grid',keys+cols,grid)
    save('coupled_cv',keys+'split '+cols,cv)
    save('coupled_folds',keys+'split fold converged active train_rms a1 a2 u v '+cols,folds)
    save('coupled_transfer',keys+'rule target_K converged active a1 a2 u v cal_rms '+cols,results)
    save('coupled_rows',keys+'rule target_K B_T X Y X_pred Y_pred err_X err_Y',predictions)
    for tag,t,i,count in [('source',base,5,4),('folds',folds,7,4),('target',results,7,3)]:
        print(tag,len(t),'fits,',sum(r[i] for r in t),'of',count*len(t),'starts converged,',
              sum(r[i+1]>0 for r in t),'on a bound.')

if __name__=='__main__':
    main()
