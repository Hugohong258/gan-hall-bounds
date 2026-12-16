"""Optional vector audit of Wolff et al., two perpendicular-field measurements.
Run python code/read_oxide.py path/to/1705.10159.pdf path/to/1803.02646.pdf
Default: compare with the distributed rounded values. --save creates the inputs.
Tested with the PyMuPDF and NumPy versions in requirements-plots.txt.
"""
from pathlib import Path
import argparse, csv, hashlib, io
import numpy as np
import pymupdf

HERE=Path(__file__).resolve().parent
DATA={
    "001":(12,"7268910dcf6b7e597ede669f907a8f9aa8de39345cd764ef8c3d264c3b44016f"),
    "110":(3,"6dae451ec4edeffa975eac596be469957dc026348d613eac75673f98ac92a186")
}

def convert(p,u,t):
    # First symbol path, exclusive stop, and major x/y tick paths (zero based).
    # The long stroked fits are excluded. Calibrate each panel separately.
    ranges={('110',10):(184,1357,5,16),('110',2):(1363,2576,70,81),
            ('001',10):(2212,3022,97,108),('001',2):(3029,3897,141,152)}
    start,stop,k,j=ranges[u,t]
    def cen(v):
        r=v['rect']
        return (r.x0+r.x1)/2,(r.y0+r.y1)/2
    xs=[cen(p[idx])[0] for idx in range(k,k+9,2)]
    step,n=(2,5) if u=='001' else (5,3)
    ys=[cen(p[idx])[1] for idx in range(j,j+step*n,step)]
    X=np.polyfit(np.arange(-10,11,5),xs,1)
    Y=np.polyfit(np.arange(n)*5,ys,1)
    res=[[] for i in range(5)]
    for i in range(start,stop):
        v=p[i]
        # Use filled symbols and the unclipped square outlines in (110).
        if u=='001' and v['type'] not in ('f','fs'):continue
        if u=='110' and v['type']!='f' and not (v['type']=='s' and len(v['items'])==1):continue
        col=tuple(round(c) for c in (v['color'] or v['fill']))
        a=[(0,0,0),(1,0,0),(0,1,0),(0,0,1),(1,0,1)].index(col)
        if u=='110' and a==0 and v['type']!='s':continue
        x,y=cen(v)
        if a in [2,3]:
            q,r=v['items']
            x,y=np.mean([list(q[1]),list(q[2]),list(r[2])],axis=0)
        res[a].append(((x-X[1])/X[0],(y-Y[1])/Y[0]))
    return [np.array(z) for z in res]

def zero(p,u):
    # Figure 2(c), sample I of (001), and Fig. 2(a) of (110).
    if u=='001':
        edges=[1440,1441,1510,1610,1701,1844]
        k,lo,hi=160,175,185
    else:
        edges=[230,231,320,441,522,654]
        k,lo,hi=16,31,41
    x=p[k]['rect'].x0
    def val(y):
        a=p[lo]['rect'].y0
        b=p[hi]['rect'].y0
        s=(y-a)/(b-a)
        return 1+s if u=='001' else 10**s
    rows=[]
    for letter,k,j in zip("ABCDE",edges,edges[1:]):
        # For dashed curves interpolate in the small gap if necessary.
        pts=np.array([list(t) for v in p[k:j] for pr in v['items'] if pr[0]=='l' for t in pr[1:]])
        left=pts[pts[:,0]<=x]
        right=pts[pts[:,0]>=x]
        x1,y1=left[np.argmax(left[:,0])]
        x2,y2=right[np.argmin(right[:,0])]
        y=y1 if x1==x2 else y1+(y2-y1)*(x-x1)/(x2-x1)
        rows.append([u,10,letter,f'{val(y):.5f}',f'{val(y1):.5f}',f'{val(y2):.5f}'])
    return rows

def read(paths):
    rows=[['interface','T_K','bridge','abs_B_T','MR_pp','paths','max_offset_T','range_pp']]
    base=[['interface','T_K','bridge','R0_kohm','left_tick_side','right_tick_side']]
    for u,path in zip(DATA,paths,strict=True):
        page,digest=DATA[u]
        if hashlib.sha256(path.read_bytes()).hexdigest()!=digest:
            raise ValueError(f'Unexpected PDF for {u}. See SOURCE.md for the exact edition.')
        with pymupdf.open(path) as doc:
            p=doc[page].get_drawings()
            base.extend(zero(doc[4 if u=="001" else 2].get_drawings(),u))
        for t in [10,2]:
            data=convert(p,u,t)
            for letter,a in zip("ABCDE",data,strict=True):
                for b in range(1,15):
                    # Include signs and any retraced sweep. These are not replicates.
                    pts=a[abs(abs(a[:,0])-b)<0.05]
                    n=4 if b<14 or (u,t,letter)==('001',2,'C') else 2
                    if len(pts)!=n or np.count_nonzero(pts[:,0]>0)!=n//2:
                        raise ValueError((u,t,letter,b,pts))
                    avg=pts[:,1].mean()
                    delta=abs(abs(pts[:,0])-b).max()
                    span=np.ptp(pts[:,1])
                    rows.append([u,t,letter,b,f'{avg:.5f}',n,f'{delta:.5f}',f'{span:.5f}'])
    return rows,base

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("paths",nargs=2,type=Path)
    ap.add_argument("--save",action="store_true")
    args=ap.parse_args()
    rows,base=read(args.paths)
    for fname,rr in [('oxide.csv',rows),('oxide_baseline.csv',base)]:
        raw=io.StringIO()
        csv.writer(raw,lineterminator="\n").writerows(rr)
        out=HERE/fname
        if args.save:
            out.write_text(raw.getvalue(),encoding="utf-8",newline="")
        if out.read_text(encoding="utf-8")!=raw.getvalue():
            raise ValueError("Vector audit mismatch. Check the pinned renderer and sources.")
    print("Reconstructed",len(rows)-1,"directional readings from",sum(q[5] for q in rows[1:]),
          "drawn paths and",len(base)-1,"zero-field resistances.")
if __name__=="__main__":
    main()
