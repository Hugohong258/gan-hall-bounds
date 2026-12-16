"""Unweighted isotropic two-sheet least-squares comparator on the 55 paired fields.
This is the best *found* sum of squares after profiling three linear parameters.
It is not used to certify the minimax result.
"""
from tensor import B,X,Y,base,save,check,np
from scipy.optimize import minimize_scalar
def profile(q,full=False):
    f=B**2/(1+q*q*B**2)
    H=np.column_stack((np.r_[np.ones_like(B),np.zeros_like(B)],np.r_[np.zeros_like(B),B],np.r_[f,-q*B*f]))
    par=np.linalg.lstsq(H,np.r_[X,Y],rcond=None)[0]
    err=H@par-np.r_[X,Y]
    if full:return par,err
    return err@err
def run():
    qgrid=np.geomspace(1.e-5,1.e2,2401)
    val=np.array([profile(q) for q in qgrid]);i=np.argmin(val)
    fit=minimize_scalar(profile,bounds=(qgrid[i-1],qgrid[i+1]),method='bounded',options={'xatol':2.e-15})
    q=fit.x
    (r,h,c),e=profile(q,True)
    check(min(r,c,h-c/q)>0,'not hole-like')
    summary=[r,h,c,q,h-c/q,np.sqrt((e@e)/len(e)),max(abs(e))]
    print('Profiled fit',summary)
    save(base/'checked','least_squares',['r','h','c','q','b','RMS_110','max_resid'],[summary])
    save(base/'checked','least_residuals',['B','res_X','res_Y'],zip(B,*np.split(e,2)))
    import csv
    for file,model in [('curves','two'),('simple','three_holes')]:
        with (base/'checked'/(file+'.csv')).open() as fh:
            z=[(float(x['res_X']),float(x['res_Y'])) for x in csv.DictReader(fh) if x.get('model',x.get('case'))==model]
        print(model,np.sqrt(np.mean(np.square(z))))
if __name__=='__main__':run()
