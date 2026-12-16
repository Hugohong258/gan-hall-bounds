"""Independent reading of the denser *plot*, not an independent run.
N.B. The carrier counts are a cross-report hypothesis. The S1 9 T Hall
endpoint is represented by -9 T only. Test the conclusion without it too.
"""
from density import Q, read, rows, z_limit, hall_limit, CONV, dec, need, save

def get():
    d=rows('plot_s1_3K')
    B,X,W=tuple([Q(x[k]) for x in rows('plot_3K')]
                for k in ['B_grid_T','X_ohm','W_ohm'])
    need(B==read(3)[0] and len(d)==18,'S3 and S1')
    u,m,y=tuple([Q(x[k]) for x in d] for k in ['B_T','MR_percent','Y_ohm'])
    need(u==[Q(j,2) for j in range(1,19)] and d[-1]['signs']=='negative' and
         all(v['signs']=='both' for v in d[:-1]),'polarity')
    need(all(abs(Q(r['B_read_T'])-Q(r['B_T']))<Q('.00001') for r in d),'S1 coordinates')
    # Use exactly one common point for longitudinal scaling. Do not assume
    # the plotted MR vanishes at the origin.
    r=X[0]/(1+m[1]/100)
    x=[r*(1+v/100) for v in m]
    for b in (1,3,9):
        i,j=u.index(b),B.index(b)
        need(abs(x[i]-X[j])<Q('.002'),'S3 normalization')
        need(abs((y[i]-W[j])/b-Q('18.62'))<Q('.003'),'Hall shape')
    return (B,X,W),(u,x,y),r

def withheld():
    (B,X,W),(u,x,y),r=get()
    k=[i for i,b in enumerate(u) if b>Q(1,2) and b not in B]
    need(len(k)==14 and u[k[0]]==Q('1.5') and u[k[-1]]==Q('8.5'),'14 extra fields')
    return tuple([column[i] for i in k] for column in [u,x,y])

def separate():
    (B,X,W),(u,x,y),r=get()
    check=[]
    for b in (1,3,9):
        i,j=u.index(b),B.index(b)
        check.append([b,dec(r,7),dec(x[i]-X[j],7),dec((y[i]-W[j])/b,7)])
    save('s1_scale','B_T factor_ohm restored_X_minus_S3 slope_to_restore_S3',check)
    save('s1_additional','B_T X_ohm Y_ohm',
         [[dec(t,1),dec(a,9),dec(h,5)] for t,a,h in zip(*withheld())])
    # This second test uses X *only* from S3, Y *only* from S1.
    # In particular, no MR normalization or Hall slope restoration enters.
    out=[]
    for name,ex,ey,db in [('nominal','1','1','0'),('vector','1.1','1.1','.002'),
                          ('wider_Y','1.1','1.2','.002'),('raster','1.1','1.2','.02')]:
        ex,ey,db=map(Q,(ex,ey,db))
        l,m,c=B[0]+db,B[3]-db,B[-1]+db
        t=(X[3]-X[0]+2*ex)/(X[-1]-X[0])
        need(min(X[-1]-X[3],X[3]-X[0])>2*ex,'longitudinal order')
        z=z_limit(l,m,c,t)
        for index in (-1,-2):
            k=u[index]-db
            V=(y[index]+ey)/k
            caps=[]
            for j in [u.index(Q('5')),u.index(Q('5.5'))]:
                p=u[j]+db
                U=(y[j]-ey)/p
                b=hall_limit(p,k,U,V,z)
                # The comparison excludes b_actual>b. h(y,B) decreases
                # in B for both endpoints for every such b_actual.
                need(min(b,2*b*(p-2*db)-y[j]-ey,2*b*k-y[index]-ey)>0,
                     'independent Hall intervals')
                caps.append((b,u[j]))
            cap,j=min(caps)
            out.append([name,dec(ex,2),dec(ey,2),dec(db,3),dec(j,1),dec(u[index],1),
                        dec(z),dec(cap),dec(CONV/cap,6)])
    save('s1_floor','case ex ey db p_T last_Hall_T z_max b_max sum_bound_T',out)
    print('S1+S3 direct count checks. Scale used only for predictions:',dec(r,7))
if __name__=='__main__':
    separate()
