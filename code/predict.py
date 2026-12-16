"""Exploratory within-trace prediction with paired X,Y holdouts.
Run python code/predict.py. Requires NumPy and SciPy. See the Supplement.
"""
import numpy as np
import scipy
from scipy.optimize import least_squares
from alternatives import table, need, D
import csv

OUT=D/'checked'


def observations():
    all_rows = np.array([list(map(float, row.values())) for row in table("data.csv")])
    b, x, y = all_rows.T
    full = np.array([(b[54:]-b[54::-1])/2, (x[54:]+x[54::-1])/2, (y[54:]-y[54::-1])/2])
    high = np.minimum(b[54:], -b[54::-1]) >= .5
    plot = np.array([[float(row[k]) for k in ("B_grid_T", "X_ohm", "W_ohm")]
                     for row in table("plot_2K.csv")]).T
    plot[2] += 26.79*plot[0]
    return {"CSV55": full, "CSV29": full[:,high], "2K28": plot}


def predict(model, params, B):
    if model in ("tensor5","series5"):
        # h = b + D/q, C = D+excess. Positive holes and C >= D guaranteed.
        r, q, D, excess, b = params
        F = B**2/(1+(q*B)**2)
        X = np.sqrt(r*r+2*r*(D+excess)*F+(D*F)**2)
        if model == "series5":
            X = r+(D+excess)*F
        Y = B*(b+D/q-q*D*F)
        return np.array([X, Y])
    if model=="poles6":
        # Alternative parameterization of three positive channels, with
        # essentially no upper limit on the total density (b may approach 0).
        r,b,v,w,q,s=params
        value=r+b*1j*B+v*1j*B/(1+1j*q*B)+w*1j*B/(1+1j*s*B)
        return np.array([value.real,value.imag])
    p = params
    k = 3 if model == "iso6" else 2
    n = 1e17*p[:k,None]
    mu = .1*p[k:2*k,None]
    if model == "field5":
        mu = mu*(1-p[-1]*(B/9)**2)
    if model in ("inverse5","inverse6"):
        x=(B/9)**2
        c=p[5] if model=="inverse6" else 0.
        mu=np.array([mu[0]/(1+p[4]*x),mu[1]/(1+c*x)])
    if model in ("field6","wide6"):
        mu = mu*(1-p[-2:,None]*(B/9)**2)
    R = 1/(1.602176634e-19*(n*mu/(1+1j*mu*B)).sum(axis=0))
    return np.array([R.real, R.imag])


def specifications(model):
    if model in ("tensor5","series5"):
        return [100,.01,.01,0,.01], [600,.5,5.,5.,60.], [
            [350,.10,1.,.25,15.], [300,.07,.8,.05,20.], [400,.14,1.1,.6,12.]]
    if model=="poles6":
        return [100,1e-6,1e-6,1e-6,1e-6,1e-6], [600,60,80,80,1.,1.], [
            [340,12,8,6,.03,.14],[350,5,16,5,.01,.2],[330,16,9,1,.09,.40]]
    if model == "iso6":
        return [.001]*3+[.01]*3, [20.]*3+[8.]*3, [
            [3.,1.,.15,.2,1.,2.], [2.,.5,.2,.3,.7,3.], [3.,1.,.4,.1,.6,1.5]]
    lo, hi = [.001,.001,.01,.01], [20,20,8,8]
    start = [[.5,3.,1.5,.3], [1.,4.,1.,.2], [.3,2.5,1.8,.5]]
    if model == "field5":
        lo, hi = lo+[-.25], hi+[.25]
        start = [s+[v] for s,v in zip(start, [.0,-.05,.06])]
    if model in ("inverse5","inverse6"):
        lo,hi=lo+[-.6],hi+[2.]
        start=[s+[v] for s,v in zip(start,[.0,.3,-.08])]
        start+=[[s[1],s[0],s[3],s[2],s[4]] for s in start]
        if model=="inverse6":
            lo,hi=lo+[-.6],hi+[2.]
            start=[s+[v] for s,v in zip(start,[.0,.04,-.04]*2)]
    if model in ("field6","wide6"):
        limit=.25 if model=="field6" else .65
        lo, hi = lo+[-limit,-limit], hi+[limit,limit]
        start = [s+v for s,v in zip(start, [[.0,.0],[-.05,.05],[.06,-.06]])]
    return lo, hi, start


def fit(model, data, train):
    lo, hi, start = specifications(model)
    B, X, Y = data[:,train]
    def residual(p):
        return (predict(model, p, B)-np.array([X, Y])).ravel()
    results = [least_squares(residual, s, bounds=(lo,hi), x_scale="jac",
                ftol=1e-11, gtol=1e-11, xtol=1e-11, max_nfev=1600) for s in start]
    valid = [z for z in results if z.success]
    need(len(valid)>0, "no successful fit")
    best=min(valid, key=lambda z:z.cost)
    return best,results


def compare():
    print("numpy", np.__version__, "scipy", scipy.__version__)
    OUT.mkdir(exist_ok=True)
    summary=[];folds=[];readings=[];starts=[]
    for name, data in observations().items():
        B = data[0]
        for model in ("iso4", "field5", "tensor5", "iso6", "series5", "field6",
                      "poles6", "wide6", "inverse5", "inverse6"):
            # Every field held out exactly once. Both X and Y stay together.
            # One further fit trains on <=7 T and tests on >7 T.
            for method in ("mod4", "blocks", "high"):
                if method == "mod4":
                    masks = [(np.arange(len(B))%4 == i) for i in range(4)]
                elif method == "blocks":
                    masks = [np.isin(np.arange(len(B)), ii)
                             for ii in np.array_split(np.arange(len(B)), 4)]
                else:
                    masks = [B > 7.001]  # keep small jitter around 7 T in training
                if method != "high":
                    need(np.all(np.sum(masks,axis=0)==1), "test partition")
                residuals = []
                for fold,mask in enumerate(masks,1):
                    best,results=fit(model, data, ~mask)
                    p=best.x
                    key=[name,model,method,fold]
                    pred=predict(model, p, B[mask])
                    err=pred-data[1:,mask]
                    residuals.append(err)
                    train=best.fun.reshape(2,-1)
                    finish=[np.sqrt(np.mean(e*e)) for e in (train,err)]
                    folds.append(key+[train.shape[1],err.shape[1],*finish,abs(err).max(),
                                   (best.active_mask!=0).sum(),*p,*(['']*(6-len(p)))])
                    for s,r in enumerate(results,1):
                        starts.append(key+[s,int(r is best),r.status,r.nfev,r.cost,r.optimality,
                                      (r.active_mask!=0).sum()])
                    for j,idx in enumerate(np.nonzero(mask)[0]):
                        readings.append(key+[idx,B[idx],*data[1:,idx],*pred[:,j],*err[:,j]])
                E = np.concatenate(residuals, axis=1)
                need(np.isfinite(E).all(), "invalid prediction")
                summary.append([name,model,method,E.shape[1],
                            np.sqrt(np.mean(E*E)),abs(E).max(),
                            *np.sqrt(np.mean(E**2,axis=1))])
    need(len(folds)==270 and len(summary)==90 and len(starts)==972,"prediction grid")
    for name,titles,records in [
        ('prediction','source model split fields rmse_ohm max_abs_ohm rmse_X_ohm rmse_Y_ohm',summary),
        ('prediction_folds','source model split fold train_fields test_fields train_rmse test_rmse test_max active_bounds p1 p2 p3 p4 p5 p6',folds),
        ('prediction_starts','source model split fold start selected status evaluations half_sse optimality active_bounds',starts),
        ('prediction_rows','source model split fold row_0_based field_T X Y X_pred Y_pred err_X err_Y',readings)]:
        with (OUT/(name+'.csv')).open('w',encoding='utf8',newline='') as file:
            w=csv.writer(file,lineterminator='\n')
            w.writerow(titles.split());w.writerows(records)
    print(f"{len(folds)} splits, {sum(r[6]<=0 for r in starts)}/{len(starts)} unsuccessful starts.")
    print("Selected solutions with active bounds:",sum(r[9]>0 for r in folds))


if __name__ == "__main__":
    compare()
