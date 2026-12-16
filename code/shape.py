"""Rational branch proof of the mobility-tensor condition-number bound.
A box [q0,q1] x [r0,r1] is kept only after a strict inequality for the
entire box. Decimal CSV values are explanatory, not part of the proof.
"""
from geometry import R,interval,Problem,base,X,Y,save,check,outward
def upper(p):
    gamma,z,d,h,_=p.vdp()
    q=z.sqrt(); v=p.r*q
    delta=d/z; k=(gamma.sqrt()+1/gamma.sqrt())/2
    M=delta*(k-1); A=(h-v)**2/(2*v)
    s=(M*(A+M+2*delta)/((M+2*delta)*(A+2*h+M))).sqrt()
    return (1+s)/(1-s)
def lower(p,target):
    a,b=p.a,p.b
    r1=p.r;r0=X[0]-p.dx
    start=interval(p.z(p.A/p.C)).sqrt().lo
    end=interval(p.zmax).sqrt().hi
    check(0<start<end<1/a,'domain')
    lowB=p.gain*Y[p.mid]/a-p.dy/a-((1/start**2+b*b)/(b*b-a*a))*p.D
    check(lowB>0,'opposite signs not excluded')
    limit=((target-1)/(target+1))**2
    def deltamax(q):
        return p.D*(1+a*a*q*q)*(1+b*b*q*q)/(q*q*(b*b-a*a))
    stack=[(start,end,r0,r1,0)];leaves=[]
    while stack:
        lo,hi,u,v,dep=stack.pop()
        check(dep<145,'increase proof resolution')
        if p.R(lo*lo)>(X[p.mid]+p.dx-u)/(X[p.last]-p.dx-u):
            leaves.append((lo,hi,u,v,dep,'excluded_by_concavity'))
            continue
        S=p.S(hi*hi);R1=p.R(hi*hi)
        H=p.gain*Y[p.mid]/a+p.dy/a+p.D*S
        D=max(deltamax(lo),deltamax(hi))
        check(H>D,'positive external bound required')
        P=min(max(p.S(lo**2)*p.D/lo,S*p.D/hi),
              interval(max(R(0),S*(R1*p.C-p.A))).sqrt().hi)
        M=((X[p.mid]-p.dx)**2-(v+P)**2)*(1+a*a*hi*hi)/(2*v*hi*a*a)
        A=max(R(0),u*lo-H)**2/(2*u*lo)
        left=M*(A+M+2*D); right=(M+2*D)*(A+2*H+M)
        if M>0 and left>limit*right:
            leaves.append((lo,hi,u,v,dep,float(left/right-limit)))
            continue
        if (hi-lo)/(end-start)>(v-u)/(r1-r0):
            mid=(lo+hi)/2
            stack.extend([(lo,mid,u,v,dep+1),(mid,hi,u,v,dep+1)])
        else:
            mid=(u+v)/2
            stack.extend([(lo,hi,u,mid,dep+1),(lo,hi,mid,v,dep+1)])
    check(sum((hi-lo)*(v-u) for lo,hi,u,v,*_ in leaves)==(end-start)*(r1-r0),'box area')
    return leaves,lowB
def run():
    folder=base/'checked';folder.mkdir(exist_ok=True)
    results=[]
    for dx,dy,g in [('1','1','1'),('.4','.4','1'),('.6','.6','1'),('.8','.8','1'),('.95','.95','1'),('1.05','1.05','1'),('1','1','.98'),('1','1','1.02'),('1','1','1.04')]:
        p=Problem(*map(R,[dx,dy,g]))
        v=upper(p)
        target=R(outward(v.lo,False,8))
        rows,lb=lower(p,target)
        print(dx,g,float(target),float(v.hi),len(rows))
        results.append([dx,dy,g,str(outward(target,False,8)),outward(v.hi,True,8),len(rows),max(a[-2] for a in rows),float(lb)])
        if dx==dy==g=='1':
            save(folder,'shape_cover',['q0','q1','r0','r1','depth','squared_slack'],rows)
    save(folder,'shape',['eps_X','eps_Y','gain_Y','lower','upper','boxes','depth','b_lower'],results)
if __name__=='__main__':run()
