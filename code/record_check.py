"""Data loading and independent element-by-element checks of ED Fig. 1a,b."""
from density import Q,numbers,read,rows,need,save,dec,CONV,DENS,E,HP
from functools import lru_cache
from oracle import profile,lower_bound,upper_example
from current_bound import bound,downroot

@lru_cache(None)
def published(T,variant=0):
    block=[a for a in rows('published_variants') if int(a['T_K'])==T and int(a['variant'])==variant]
    B,X,Y=tuple([Q(a[k]) for a in block] for k in ('B_T','X_ohm','Y_ohm'))
    need(B==read(3)[0],'published shared grid')
    if variant==0:
        tab=[a for a in rows('published_bar') if int(a['T_K'])==T]
        need((B,X,Y)==tuple([Q(a[k]) for a in tab] for k in ('B_T','X_ohm','Y_ohm')),'primary observations')
    return B,X,Y

from density import z_limit,hall_limit,nominal,errors,diagonal,direct,ROOT
from bar_direction import round_bound,parallel
from hashlib import sha256
import csv

def bar(T):
    return published(T) if T in (2,17) else read(T)

def pretest():
    lock=ROOT.parent/'lock_pretest.sha256'
    digest=sha256(lock.read_bytes()).hexdigest()
    need(digest=='b6b62b5aa7c067adb095b2cf3dc28d8e919e5794786dac870e70d7ee1eed2666','lock file')
    for line in lock.read_text(encoding='utf8').splitlines()[1:]:
        expect,name=line.split()
        directory=ROOT.parent if name.endswith('.md') else (
            ROOT.parent/'pretest' if '/' in name else ROOT)
        need(sha256((directory/name).read_bytes()).hexdigest()==expect,'changed locked input '+name)
    print('Verified local lock and pre-test source coefficients.')

def plots():
    table=rows('published_variants')
    raw=rows('published_points')
    need(len(table)==80 and len(raw)==160,'published row count')
    out=[]
    for T in (2,17):
        A=published(T)
        for j in range(5):
            a=published(T,j)
            tab=[v for v in table if int(v['T_K'])==T and int(v['variant'])==j]
            for k,(B,X,Y) in enumerate(zip(*a)):
                entry=tab[k]
                pair=[v for v in raw if int(v['T_K'])==T and int(v['variant'])==j and abs(Q(v['B_T']))==B]
                need(len(pair)==2 and Q(pair[0]['B_T'])==-B and Q(pair[1]['B_T'])==B,'both polarities')
                for key,w,unit in [('Bx_T',-1,'Bx_read_T'),('By_T',-1,'By_read_T'),
                                   ('X_ohm',1,'X_ohm'),('Y_ohm',-1,'Y_ohm')]:
                    need(abs((w*Q(pair[0][key])+Q(pair[1][key]))/2-Q(entry[unit]))<Q('.000502'),
                         'pair reconstruction')
                delta=abs((Q(entry['Bx_read_T'])+Q(entry['By_read_T']))/2-B)
                need(delta<=Q('.03'),'nominal joint grid')
                out.append([T,j,dec(B,2),dec(delta),dec(abs(X-A[1][k]),5),dec(abs(Y-A[2][k]),5),
                            entry['halfdiff_X_ohm'],entry['halfdiff_Y_ohm']])
        for t in (3,20):
            x=read(t)
            dif=[max(abs(i-j) for i,j in zip(a,b)) for a,b in zip(A[1:],x[1:])]
            need(dif[0]>Q('.25') and dif[1]>Q('.50'),'overlap screen')
    save('published_audit','T_K variant field_T abs_dB_T delta_X delta_Y half_asym_X half_asym_Y',out)

def tensor_bound(data,db,ex,ey,dg,ds):
    # Allow independent extremizing fields for the two tests. This is
    # conservative when the two endpoints refer to one measurement.
    B,X,Y=data
    tries=[]
    need(X[-1]-X[0]>2*ex/(1-ds),'longitudinal increase')
    for j in range(1,len(B)-1):
        l,m,c=B[0]+db,B[j]-db,B[-1]+db
        t=(X[j]-X[0]+2*ex/(1-ds))/(X[-1]-X[0])
        if not 0<t<1:continue
        a0=(m*m-l*l)/(c*c-l*l)
        if a0>=t or a0*c*c<=t*m*m:continue
        z=z_limit(l,m,c,t)
        for a in range(len(B)-1):
            p,d=B[a]+db,B[-1]-db
            if min((g*Y[a]-ey)/p-(g*Y[-1]+ey)/d for g in [1-dg,1+dg])<=0:continue
            cap=max(hall_limit(p,d,(g*Y[a]-ey)/p,(g*Y[-1]+ey)/d,z) for g in [1-dg,1+dg])
            # Suppose b exceeds this positive cap. Then the Hall endpoint
            # functions are decreasing in field. The resulting cap is
            # affine in the single gain g, so check both endpoints.
            if cap>0 and (1+dg)*Y[a]+ey<2*cap*(B[a]-db) and (1+dg)*Y[-1]+ey<2*cap*d:
                tries.append((CONV/cap,B[j],B[a],z))
    # A zero records no positive certificate for this subset and tolerance.
    return max(tries,default=(Q(0),)*4)

STRESS=[
 ('nominal','0 1 1 0 0'),('expanded','.02 1.1 1.2 0 0'),
 ('calibration','.02 1.1 1.2 .02 .05'),('reading','.03 1.2 1.4 0 0'),
 ('reading_cal','.03 1.2 1.4 .02 .05'),('wide','.03 2 2 0 0'),
 ('wide_cal','.03 2 2 .02 .05'),('odd','.03 1.1 3 0 0'),
 ('odd_cal','.03 1.1 3 .02 .05'),('very_wide','.04 1.1 4 0 0'),
 ('very_wide_cal','.04 1.1 4 .02 .05')]

def tests():
    out=[];omissions=[];var=[]
    for T in (2,17,3,20):
        data=bar(T)
        for tag,cfg in STRESS:
            settings=numbers(cfg)
            s,ends,b,eta=bound(data,Q(3),Q(9),Q(7),*settings,CONV/987)
            total=CONV/b
            mn,m,a,z=tensor_bound(data,*settings)
            skips=[]
            for i,B in enumerate(data[0]):
                sample=tuple(x[:i]+x[i+1:] for x in data)
                n,_,_,_=tensor_bound(sample,*settings)
                skips.append(n)
                omissions.append([T,tag,dec(B,2),round_bound(n)])
            if T==2 and tag=='calibration':
                need(mn>Q('1051.33') and min(skips)>Q('1019.93'),'journal robust tensor')
            if T==2 and tag=='reading_cal':
                need(mn>Q('1032.32') and min(skips)>Q('997.26'),'journal enlarged errors')
            out.append([T,tag,*cfg.split(),dec(CONV/s,6),dec(CONV/ends,6),
                        round_bound(total),round_bound(total*DENS),round_bound(eta,10),
                        dec(m,2),dec(a,2),round_bound(z,12,True),round_bound(mn),
                        round_bound(mn*DENS),round_bound(min(skips))])
            if T in (2,17):
                for j in range(5):
                    inp=published(T,j)
                    floor=tensor_bound(inp,*settings)[0]
                    iso=CONV/bound(inp,Q(3),Q(9),Q(7),*settings,CONV/987)[2]
                    var.append([T,tag,j,round_bound(iso),round_bound(floor)])
    save('record_limits','T_K case dB_T ex_ohm ey_ohm dg ds Hall_T endpoints_T isotropic_T '
         'iso_min_1e13 eta_lower m_T p_T z_upper tensor_T tensor_min_1e13 omit_T',out)
    save('record_omissions','T_K case omitted_T tensor_T',omissions)
    save('record_variants','T_K case variant isotropic_T tensor_T',var)

def joint_thresholds():
    # At 1 ohm match the five-point lower bound by an explicit split.
    minima=[];trials=[]
    for T,j,a in [(2,3,1),(17,4,2),(3,3,4),(20,3,3)]:
        data=bar(T)
        model=nominal(data,Q(1),j=j,a=a)
        total=CONV/model[-1]
        ph=diagonal(model,Q(166),total-166)
        need(max(errors(data,model))==1 and max(direct(data,ph))<Q('1.000000001'),
              'count boundary construction')
        minima.append([T,dec(data[0][j],2),dec(data[0][a],2),round_bound(total),
                       round_bound(total,8,True),dec(total*DENS),*[dec(k,12) for k in ph]])
        if T not in (2,17):continue
        for num,(f1,f2,label) in enumerate([
            (Q(166),Q(795),'central'),(Q(168),Q(819),'upper'),
            (Q('.8')/DENS,Q('3.8')/DENS,'table3_SdH'),
            (Q('.81')/DENS,Q('3.9')/DENS,'table1_upper'),
            (Q('176.4'),Q('859.95'),'upper_5pct')]):
            m,k=([(3,3),(3,2),(3,3),(3,3),(3,2)] if T==2 else
                 [(3,3),(3,3),(3,3),(3,3),(4,2)])[num]
            lo,hi=8000000,41000000
            target=CONV/(f1+f2)
            while hi-lo>1:
                mid=(hi+lo)//2
                if nominal(data,Q(mid,10**7),j=m,a=k)[-1]<target:lo=mid
                else:hi=mid
            L,U=Q(lo,10**7),Q(hi+1,10**7)
            R,C,h,z,cap=nominal(data,Q(hi,10**7),j=m,a=k)
            need(nominal(data,L,j=m,a=k)[-1]<target<=cap,'lower error bracket')
            B,X,Y=data
            p,c=B[k],B[-1]
            u,v=(Y[k]-U)/p,(Y[-1]+U)/c
            h=(u+(u-target)*z*p*p+v+(v-target)*z*c*c)/2
            curve=(R,C,h,z,target)
            w=diagonal(curve,f1,f2)
            need(max(direct(data,w))<U,'upper error witness')
            x,off,y,_=parallel((w[0],0,w[1]),(w[3],0,w[4]),w[2],w[5],c)
            trials.append([T,label,dec(f1,8),dec(f2,8),dec(f1+f2,8),dec(B[m],2),dec(p,2),
                  dec(L,7),dec(U,7),*[dec(t,11) for t in w],dec(x,6),dec(y,6)])
    save('record_minima','T_K m_T p_T lower_T upper_T n_1e13 A1x A1y h1 A2x A2y h2',minima)
    save('record_thresholds','T_K count f1_T f2_T total_T m_T p_T lower_ohm upper_ohm '
         'A1x A1y h1 A2x A2y h2 X9 Yaxis9',trials)

def test_floor():
    result=[]
    for T,items in [
           (2,['1.940713 .0679088113','1.525957 .0543795096','1.192251 .0444506081',
               '.948364 .0378300182','.263930 .0189405783']),
           (17,['1.217998 .0416339066','.910767 .0338266094','.670639 .0281585298',
                '.500165 .0243583571','.181658 .0157945570'])]:
        data=tuple(x[2:] for x in published(T))
        poly=profile(data)
        for cap,params in zip(numbers('961 987 1013 1036.35 0'),items):
            b0=CONV/cap if cap else Q(0)
            limit,z=numbers(params)
            upper=limit+Q('0.000001')
            cells,depth=lower_bound(poly,b0,limit,6)
            vals=upper_example(data,z,b0,upper,cap)
            p,c,t=Q(3),Q(9),Q(7)
            _,X,Y=data
            weights=[2*t,-2*t,t*t/p-p,c-t*t/c]
            diff=(c*c-p*p)*b0-sum(k*v for k,v in zip(weights,[X[0],X[-1],Y[0],Y[-1]]))
            iso=downroot(max(Q(0),diff)**2/(12*sum(v*v for v in weights)))
            result.append([T,dec(cap,2) if cap else 'free',dec(limit,6),dec(upper,6),
                           cells,depth,dec(iso,10),*vals])
    save('record_oracle','T_K cap_T lower_ohm upper_ohm leaves depth isotropic_lower '
         'f1 f2 R C h z b A1x A1y h1 A2x A2y h2',result)

def table_inputs():
    # Supplementary Table 3 contains illustrative parameters, not the raw
    # results of simultaneous fits. Table 1 reports three background choices.
    scaling=[]
    for order,n1,n2 in [(4,'.80','3.7'),(5,'.80','3.8'),(6,'.78','3.8')]:
        a,b=Q(n1),Q(n2)
        scaling.append([order,n1,n2,*[dec(v/DENS,6) for v in
                        (a+b,a+b-Q('.11'),a+b+Q('.11'))]])
    save('record_counts','order LH_1e13 HH_1e13 sum_T minus_widths_T plus_widths_T',scaling)
    out=[]
    for T,m1,m2 in [(2,2050,405),(17,1730,370)]:
        for n1,n2,kind in [('.8','3.8','oscillations'),('.5','5','transport_rounded')]:
            h,k=[CONV*DENS/Q(n) for n in (n1,n2)]
            a,b=h*10000/m1,k*10000/m2
            dx,dy=direct(published(T),(a,a,h,b,b,k))
            out.append([T,kind,n1,n2,m1,m2,dec(a*b/(a+b)),dec(dx),dec(dy)])
    save('record_table3','T_K convention n1_1e13 n2_1e13 mu1 mu2 X0 max_X max_Y',out)

if __name__=='__main__':
    pretest()
    plots()
    tests()
    joint_thresholds()
    test_floor()
    table_inputs()
    print('PASS. Four Hall-bar traces by source and temperature, including the published holdback.')
