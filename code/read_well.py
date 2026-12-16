"""Extract only the measured traces from van der Burgt et al.,
arXiv:cond-mat/9508147v2, Fig. 3, p. 26. Electron Hall magnitudes.
Usage: python read_well.py /path/to/9508147.pdf [--write NEW_DIRECTORY]
"""
from pathlib import Path
from hashlib import sha256
import argparse
import csv
import io
import numpy as np
import pymupdf
HERE=Path(__file__).resolve().parent
SHA='61e76f4689803ec7b89bebf2c632fee46ecbb288f0cda76cee98c273b7900e13'
GRID=np.arange(5,14)/10

def require(test,why):
    if not test:
        raise ValueError(why)

def ticks(paths,indices,component,delta,variant):
    vals=np.arange(len(indices))*delta
    coords=[]
    for k in indices:
        v=paths[k]
        require(abs(v['width']-.96)<.03 and len(v['items'])==1,'tick stroke')
        coords.append(v['rect'][component])
    z=np.array(coords)
    use=[0,len(z)-1] if variant==1 else slice(None)
    f=np.poly1d(np.polyfit(z[use],vals[use],1))
    require(abs((f(z)-vals)/f[1]).max()<.25,'tick residual')
    return f

def resample(B,V):
    u=np.unique(B)
    v=np.array([np.mean(V[B==q]) for q in u])
    require(u[0]<min(GRID)<max(GRID)<u[-1],'no extrapolation')
    k=np.searchsorted(u,GRID)
    width=u[k]-u[k-1]
    require(max(width)<.11,'long interpolation gap')
    return np.interp(GRID,u,v),width

def extract(p,j,variant):
    # Unrotated page coordinates. Solid rho_xx and dotted measured rho_xy.
    # Thin dashed 1/(e n_H) lines are excluded.
    ix,ib,ixx,iy,right,step=[
        ([633],[634,636,638,640,642,644],range(647,653),667,791,50),
        ([401,402],[403,405,407,409,411,413],range(416,421),482,628,50),
        ([195],[196,198,200,202,204,206],range(209,214),275,396,100),
        ([0],[1,2,3,4,5,6],range(8,13),68,190,100)][j]
    bf=ticks(p,ib,0,1,variant)
    xf=ticks(p,ixx,1,step,variant)
    yf=ticks(p,range(right,right+4+(j==0)),1,500,variant)
    require(all(abs(p[k]['width']-1.44)<.03 and len(p[k]['items'])>300 for k in ix),'solid')
    require(all(abs(v['width']-1.44)<.03 and v['rect'].width<1.1 and len(v['items'])==1
                for v in p[iy:right]),'measured dots')
    x=np.array([list(item[n]) for k in ix for item in p[k]['items'] for n in (1,2)])
    if variant==2:
        # Include both ends of each dot, instead of only the central position.
        y=np.array([list(v['items'][0][n]) for v in p[iy:right] for n in (1,2)])
    else:
        y=np.array([[(v['rect'].x0+v['rect'].x1)/2,(v['rect'].y0+v['rect'].y1)/2]
                    for v in p[iy:right]])
    X,wx=resample(bf(x[:,0]),xf(x[:,1]))
    Y,wy=resample(bf(y[:,0]),yf(y[:,1]))
    return X,Y,wx,wy

def run():
    arg=argparse.ArgumentParser(description=__doc__)
    arg.add_argument('pdf',type=Path)
    arg.add_argument('--write',type=Path)
    args=arg.parse_args()
    data=args.pdf.read_bytes()
    require(sha256(data).hexdigest()==SHA,'PDF version')
    d=pymupdf.open(stream=data,filetype='pdf')
    require('1.67' in d[19].get_text() and '1.66' in d[21].get_text(),'caption and table')
    page=d[25]
    p=page.get_drawings()
    require(page.rotation==90 and len(p)==843,'vector plot version')
    stream=io.StringIO()
    wr=csv.writer(stream,lineterminator='\n')
    wr.writerow(['panel','B_T','X_ohm','Y_ohm','X_span_T','Y_span_T','repeat_X','repeat_Y'])
    for j in range(4):
        reads=np.array([extract(p,j,v) for v in range(3)])
        spread=np.max(abs(reads-reads[0]),axis=0)
        print('abcd'[j],'max interpolation spans and changes',
              *np.max(reads[0,2:],1).round(5),*np.max(spread[:2],1).round(4))
        for tab in zip(GRID,*reads[0],*spread[:2]):
            wr.writerow(['abcd'[j],format(tab[0],'.1f'),*[format(i,'.5f') for i in tab[1:]]])
    name='well.csv'
    if args.write:
        args.write.mkdir(parents=True,exist_ok=False)
        (args.write/name).write_bytes(stream.getvalue().encode('utf8'))
    else:
        require(stream.getvalue()==(HERE/name).read_text(encoding='utf8'),'well.csv changed')
    print('PASS well.csv, four panels, nine readings of each variable per panel')

if __name__=='__main__':
    run()
