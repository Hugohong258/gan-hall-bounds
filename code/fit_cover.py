"""Build scale cover and all interval witnesses. mpmath only.
Run as python fit_cover.py; never overwrites the reference certificate."""
from find_edges import *
from mobility import run,segment,R,rational_list
from fractions import Fraction
# Five reported components suffice in a neighborhood of the sharp ratio.
# At either end of the interval use two other sets for numerical stability.
groups=[([0,45,54,98,109],[1,-1,1,1,-1]),
        ([0,45,46,98,109],[1,-1,-1,1,-1]),
        ([0,46,97,98,109],[1,-1,1,1,-1])]
support=sorted(set().union(*(set(g[0]) for g in groups)))
@lru_cache(None)
def dual(a):
    z=M(a.numerator)/a.denominator
    l=z/10000
    u=M('6.25125804')*l
    k=0 if a<250 else 1 if a<=255 else 2
    idx,sgn=groups[k]
    guess=(.062+.001*(z-236),.117+.0016*(z-236),149+4*(z-236),190-4*(z-236),1) if k==0 else (.07,.135,149,190,1)
    q,p,w,t,e,la=roots_fixed(idx,sgn,l,u,guess)
    margin=-sum(d[i]*h+abs(h) for i,h in zip(idx,la))
    if not margin>0:raise ValueError('failed for '+str(z))
    la[0]+=margin*M('.72')/(X[0]+1)
    return dict(zip(idx,numbers(la)))
def cover(x,y,depth=0):
    ax=dual(x);ay=dual(y)
    idx=sorted(set(ax)|set(ay))
    def node(z,az):
        return [str(z)]+[az.get(i,'0') for i in idx]
    na=node(x,ax);nb=node(y,ay)
    try:
        segment(x/10000,y/10000,idx,rational_list(na[1:]),rational_list(nb[1:]))
        return [dict(i=idx,nodes=[na,nb])]
    except ArithmeticError:
        if depth>25: raise ValueError((x,y))
        m=(x+y)/2
        return cover(x,m,depth+1)+cover(m,y,depth+1)
def build():
    t=M('1e-12')
    c={'fast_exclusion':fast(1+t),'fast':fast(1-t),
       'slow_exclusion':slow(1+t),'slow':slow(1-t),'ratio':ratiofit(1-t),
       'paired_ratio':ratiofit(M('.9999999996'))}
    parts=[]
    knots=[220,230,240,245,250,255,258,269]
    for x,y in zip(knots,knots[1:]):
        seg=cover(R(x),R(y))
        print('cover',x,y,len(seg))
        for v in seg:
            if parts and parts[-1]['i']==v['i']:
                assert parts[-1]['nodes'][-1]==v['nodes'][0]
                parts[-1]['nodes'].append(v['nodes'][1])
            else: parts.append(v)
    c['regions']=parts
    return c
if __name__=='__main__':
    c=build()
    (base/'proposed_mobility.json').write_text(json.dumps(c,indent=1),encoding='utf-8')
    run(c,base/'checked')
