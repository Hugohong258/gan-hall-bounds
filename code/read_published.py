"""Extract solid symbols of Chang et al. Nature Electronics 2026 ED Fig. 1a,b.
No digitization of their fitted dashes or black near-zero slopes.
Verify the three supplied CSVs by default. For another encoding at the same
resolution use --alternate --write NEW_DIRECTORY and inspect differences.
"""
import argparse
import hashlib
from pathlib import Path
import csv
from PIL import Image
import numpy as np
from scipy.optimize import least_squares
from density import need

SHA='fc6571053f3ca3697be5a2473724a265b8c17e5a27a7808c8c1c9555f3d8d7be'
GRID=[1.,1.8,3.,4.2,5.4,6.6,7.8,9.]
# Channel, edge width in pixels, radius (zero = fit), robust loss scale, ticks
READS=[('grey',1.3,0.,.14,'all'), ('chroma',2.9,0.,.14,'all'),
       ('grey',1.45,8.60,.24,'ends'), ('grey',1.2,9.05,.12,'inner'),
       ('grey',2.,0.,.25,'all')]

def ticks(profile,bins,values,kind):
    peaks=[]
    for k in bins:
        x=np.arange(k-3,k+4)
        need(profile[x].sum()>1.,'tick missing')
        peaks.append(x@profile[x]/profile[x].sum())
    sl={'ends':[0,-1],'inner':slice(1,-1),'all':slice(None)}[kind]
    a,b=np.polyfit(np.array(peaks)[sl],np.array(values)[sl],1)
    err=np.max(np.abs((a*np.array(peaks)+b-values)/a))
    need(err<.45,'tick calibration')
    return np.poly1d([a,b])

def frames(dk,j,kind):
    left=137+761*j
    horizontal=(dk[31:35].mean(0)+dk[667:671].mean(0))/2
    def vertical(i):
        # Suppress colored curve crossings by using only neutral ink.
        return dk[:,left+i:left+i+4].mean(axis=1)
    fx=ticks(horizontal,[left+round(85.8*i) for i in range(7)],np.arange(-15,16,5),kind)
    # Omit the y=134 tick on both axes. A green fit dash crosses it.
    ymarks=[26,242,351,459,567,675]
    xf=ticks(vertical(5),ymarks,np.array([300,200,150,100,50,0]),kind)
    yf=ticks(vertical(505),ymarks,np.array([300,100,0,-100,-200,-300]),kind)
    return fx,xf,yf

def disk(chroma,grey,x0,mode,width,radius,robust):
    x=round(x0)
    # Count colored pixels inside a 17 x 15 rectangle. Only the x grid
    # is seeded. At the origin a black disk and a line mask two symbols.
    v=chroma[53:530,x-7:x+8].sum(axis=1)
    y=53+np.argmax(np.convolve(v,np.ones(17),'valid'))+8
    sl=np.s_[y-14:y+15,x-13:x+14]
    r=chroma[sl]
    obs={'grey':grey[sl],'chroma':r}[mode]
    yy,xx=np.indices(obs.shape)
    xx=xx+x-13
    yy=yy+y-14
    # Mask neutral occlusion and the opposite ink. White is retained.
    keep=((r>.12)|(grey[sl]<.20))&(grey[sl]<1.13)
    def resid(p):
        rad=radius or p[2]
        kernel=np.clip(.5+(rad-np.hypot(xx-p[0],yy-p[1]))/width,0,1)
        return (np.clip(obs,0,1)-kernel)[keep]
    s=least_squares(resid,[x0,y]+([] if radius else [8.82]),loss='cauchy',
        f_scale=robust,xtol=1e-10,ftol=1e-10,max_nfev=140)
    rad=radius or s.x[2]
    count=((np.hypot(xx-s.x[0],yy-s.x[1])<=rad)&(r>.4)).sum()
    need(s.success and abs(s.x[0]-x0)<1.4 and abs(s.x[1]-y)<4 and
        7.9<rad<9.8 and count>100,('unresolved',x0,y,s.x,rad,count))
    return *s.x[:2],rad,count

def read(rgb):
    r,g,b=rgb.transpose(2,0,1)
    neutral=np.clip((255.-np.max(rgb,axis=2))/255.,0,1)
    grey=255.-rgb.mean(axis=2)
    green=((g-r)/88,grey/180)
    orange=((r-b)/201,grey/116)
    for j,T in enumerate((2,17)):
        for i,(mode,width,radius,robust,kind) in enumerate(READS):
            fx,xf,yf=frames(neutral,j,kind)
            for B in GRID:
                sides=[]
                for sign in (-1,1):
                    x0=(sign*B-fx[0])/fx[1]
                    a,u,rx,nx=disk(*green,x0,mode,width,radius,robust)
                    c,v,ry,ny=disk(*orange,x0,mode,width,radius,robust)
                    sides.append([sign*fx(a),sign*fx(c),xf(u),sign*yf(v),a,u,c,v,rx,ry,nx,ny])
                stat=np.mean(sides,axis=0)[:4]
                half=abs(np.subtract(*sides))[:4]/2
                yield i,T,B,stat,half,sides

def write(name,header,body,dest):
    def fields():
        for row in body:
            yield [v if isinstance(v,(int,str)) else '%.6f'%v for v in row]
    if dest:
        dest.mkdir(exist_ok=True,parents=True)
        with (dest/(name+'.csv')).open('w',encoding='utf8',newline='') as f:
            wr=csv.writer(f,lineterminator='\n')
            wr.writerow(header.split())
            wr.writerows(fields())
    else:
        with Path(__file__).with_name(name+'.csv').open(encoding='utf8',newline='') as f:
            given=list(csv.reader(f))
        need([header.split()]+[list(map(str,t)) for t in fields()]==given,'re-extraction '+name)
        print('PASS',name,len(given)-1)

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('image',type=Path)
    parser.add_argument('--write',type=Path)
    parser.add_argument('--alternate',action='store_true')
    arg=parser.parse_args()
    digest=hashlib.sha256(arg.image.read_bytes()).hexdigest()
    print('SHA-256',digest)
    need(arg.alternate or digest==SHA,'different image SHA-256')
    rgb=np.array(Image.open(arg.image).convert('RGB'),dtype=float)
    need(rgb.shape==(1308,1536,3),'input shape')
    if arg.alternate and not arg.write:
        parser.error('Use --write NEW_DIRECTORY to inspect alternate encodings.')
    if arg.write:arg.write.mkdir(exist_ok=False,parents=True)
    base=[];variants=[];pixels=[]
    for i,T,B,s,h,d in read(rgb):
        if i==0:
            nominal=B if abs(np.mean(s[:2])-B)<=.03 else np.round(np.mean(s[:2]),2)
            base.append([T,nominal,'%.3f'%s[2],'%.3f'%s[3],*s[:2],*h])
        variants.append([i,T,B,'%.3f'%s[2],'%.3f'%s[3],*s[:2],*h])
        for v,sign in zip(d,(-1,1)):
            pixels.append([i,T,sign*B,*v[4:],sign*v[0],sign*v[1],v[2],sign*v[3]])
    keys='T_K B_T X_ohm Y_ohm Bx_read_T By_read_T halfdiff_Bx_T halfdiff_By_T halfdiff_X_ohm halfdiff_Y_ohm'
    write('published_bar',keys,base,arg.write)
    write('published_variants','variant '+keys,variants,arg.write)
    write('published_points','variant T_K B_T x_X y_X x_Y y_Y radius_X radius_Y ink_X ink_Y Bx_T By_T X_ohm Y_ohm',pixels,arg.write)

if __name__=='__main__':main()
