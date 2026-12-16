"""Two-field carrier-count and dissipation tests with exact rational inputs.
Checks against direct, coupled, isotropic Lorentz-force equations are in
check_currents.py. No fitted mobilities are used in the two-field test.
"""
from density import Q, E, CONV, DENS, rows, read, need, dec, numbers, save
from math import isqrt
from itertools import product

def downroot(x,n=10**10):
    need(x>=0,'negative square')
    y=Q(isqrt(x.numerator*n*n//x.denominator),n)
    need(y*y<=x<(y+Q(1,n))**2,'floor square root')
    return y

def bound(data,p,c,t,db,dx,dy,dg=Q(0),ds=Q(0),b0=Q(0)):
    B,X,Y=data
    i,j=B.index(p),B.index(c)
    pl,pu,cl,cu=p-db,p+db,c-db,c+db
    need(0<pl<=pu<t<cl<=cu and min(Y[i],Y[j])*(1-dg)>dy,'test domain')
    D=(X[j]-X[i])*(1-ds)-2*dx
    need(D>0,'increasing lower increment')
    yp,yc=(1+dg)*Y[i]+dy,(1+dg)*Y[j]+dy
    # Upper numerator, lower denominator. Field errors can be correlated.
    V=(cu-t*t/cu)*yc+(t*t/pl-pl)*yp-2*t*D
    need(V>0,'negative upper bound')
    bcap=V/(cl*cl-pu*pu)
    # t set to p or c in the exact (unshifted) inequality.
    b_single=min(yp/pl,yc/cl)
    b_end=min(yp/pl-2*cu*D/(cu*cu-pl*pl),yc/cl-2*pl*D/(cu*cu-pl*pl))
    # If constant dissipation fails, quantify the change required at fixed D.
    pref=(b0*(cl*cl-pu*pu)-V)*(cl-pu)
    scale2=4*(pu*pu+t*t)*(cu*cu+t*t)*((1+ds)*X[i]+dx)*((1+ds)*X[j]+dx)
    gap=downroot(pref**2/scale2) if pref>0 else Q(0)
    return b_single,b_end,bcap,gap

def gan():
    out=[]
    for T in (3,20):
        for tag,config in [('nominal','0 1 1 0 0'),('expanded','.02 1.10 1.20 0 0'),
                ('calibration','.02 1.10 1.20 .02 .05'),('wide','.03 2 2 0 0'),
                ('wide_calibration','.03 2 2 .02 .05')]:
            settings=numbers(config)
            single,ends,bmax,eta=bound(read(T),Q(3),Q(9),Q(7),*settings,CONV/987)
            total=CONV/bmax
            if T==3 and tag=='expanded':
                need(total>Q('1075.88') and CONV/single<883 and eta>Q('.01236'),'GaN pair')
                need((total-987)*DENS>Q('.429'),'minimum density deficit')
            if T==3 and tag=='calibration':
                need(total>Q('1025.68') and eta>Q('.00537'),'calibration check')
            out.append([T,tag,*[dec(x,3) for x in settings],dec(CONV/single,6),dec(CONV/ends,6),
                        dec(bmax),dec(total,6),dec(total*DENS),dec((total-987)*DENS),dec(eta,10)])
    save('all_holes','T_K case dB_T ex_ohm ey_ohm dY_scale dX_scale Hall_T endpoints_T '
         'b_max_ohm_per_T required_T n_min_1e13_per_cm2 gap_to_987_1e13_per_cm2 eta_lower',out)

def well():
    # Figure 3(a-d) of van der Burgt et al., 4.2 K. Densities in 10^16/m^2.
    # Table I for a,c,d. Page 7, Sec. IV B for b. Lowest subband only.
    ns=numbers('1.66 1.76 1.88 2.01')
    den=1/(E*10**16)
    data=rows('well')
    need(len(data)==36,'well sample count')
    need(all(Q(v['repeat_X'])<Q('.42') and Q(v['repeat_Y'])<Q('2.75')
             and Q(v['X_span_T'])<Q('.014') and Q(v['Y_span_T'])<Q('.042') for v in data),
          'extraction sensitivity')
    values=[]
    controls=[]
    for panel,n in zip('abcd',ns):
        a={Q(v['B_T']):(Q(v['X_ohm']),Q(v['Y_ohm'])) for v in data if v['panel']==panel}
        need(sorted(a)==[Q(i,10) for i in range(5,14)],'well field grid')
        # Frozen dark-state single-band prediction from Table I, not a fit.
        if panel=='a':
            dark_x=den/(n*Q('3.31'))
            for B,(x,y) in sorted(a.items()):
                u,v=dark_x-x,den*B/n-y
                need(abs(u)<Q('1.01') and abs(v)<Q('7.27'),'dark single band')
                controls.append([dec(B,1),dec(x,5),dec(y,5),dec(dark_x),dec(den*B/n),dec(u),dec(v)])
        for test,config in [('primary','.01 3 10'),('twice','.02 6 20')]:
            db,dx,dy=numbers(config)
            for p,c in product(numbers('.5 .6 .7'),numbers('1.1 1.2 1.3')):
                x1,y1=a[p];x2,y2=a[c]
                diff=x2-x1-2*dx
                pl,cl,cu=p-db,c-db,c+db
                ylo,yhi=(y1+dy)/pl,(y2+dy)/cl
                # Always include the single-field bound. With a positive
                # increment also include both t=p and t=c in the certificate.
                one=min(ylo,yhi)
                lim=one if diff<=0 else min(ylo-2*cu*diff/(cu**2-pl**2),
                                             yhi-2*pl*diff/(cu**2-pl**2))
                need(0<lim<=one,'positive Hall bound')
                if test=='primary':
                    need((den/lim>n)==(panel in 'cd'),'well panel ordering')
                values.append([panel,test,dec(p,1),dec(c,1),dec(n,2),dec(den/one,7),
                               dec(den/lim,7),dec(den/lim-n,7),dec(diff,5)])
    save('well_count','panel case p_T c_T n1_SdH Hall_min two_field_min excess_over_n1 dX_min',values)
    save('well_dark','B_T X Y pred_X pred_Y err_X err_Y',controls)

if __name__=='__main__':
    gan()
    well()
    print('PASS. Two-field tests at 3 and 20 K. Four independent-source settings and dark check.')
