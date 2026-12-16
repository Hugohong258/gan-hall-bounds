"""Re-read numerical marks from three documents supplied by the reader.

Usage: python source_plots.py --arxiv FILE --supplement FILE --journal FILE
The default is to compare against the six numeric input tables in this directory.
--write DIR puts fresh tables in a new directory. Source PDFs are never copied.
See SOURCE.md for URLs, the sample definitions and the limits of this extraction.
"""
from pathlib import Path
from hashlib import sha256
import argparse
import csv
import io
import numpy as np
import pymupdf
from PIL import Image

HERE=Path(__file__).resolve().parent
HASH={
    'arxiv':'f393f9d1b729524e5f6259d81ac08d5014b0db3c0662f91713f817205c72551e',
    'supplement':'ed53a0a70a879ac67ba2ace2f076e4d75403d7789ebb80f3ba6ba7908cdacb66',
    'journal':'f52482a0d30601523c979b45b5d1b772a8a540a7aba84d9f5319f1b3d16fa8d0',
}
def require(ok,why):
    if not ok: raise ValueError(why)

def read(file,kind):
    data=file.read_bytes()
    require(sha256(data).hexdigest()==HASH[kind],kind+' PDF has changed. Check it manually.')
    return pymupdf.open(stream=data,filetype='pdf')

def center(shape):
    r=shape['rect']
    return np.array([(r.x0+r.x1)/2,(r.y0+r.y1)/2])

def axis(ticks,values):
    # Least-squares affine tick calibration. The two temperature axes and
    # the two coefficient axes use log10 values. Fig. 4 uses linear axes.
    fit=np.poly1d(np.polyfit(ticks,values,1))
    require(max(abs(fit(ticks)-values))<.01,'inconsistent tick calibration')
    return fit

def ticks(paths,indices,component):
    out=[]
    for i in indices:
        p=paths[i]
        require(p['type']=='s' and len(p['items'])==1 and p['color']==(0,0,0),'expected tick')
        out.append(center(p)[component])
    return out

def coefficients(page,supp):
    p=page.get_drawings()
    ix=[1168,1173,1179,1186] if supp else [1412,1415,1419,1424]
    iy=[1275,1283,1291,1299,1306,1313] if supp else [1477,1483,1489,1495,1500]
    log_t=axis(ticks(p,ix,0),np.log10([2,20,100,300]))
    log_y=axis(ticks(p,iy,1),[-6,-4,-2,0,2,4] if supp else [-5,-3,-1,1,3])
    series=[]
    for i,a in enumerate(p):
        if a['type']!='fs' or len(a['items'])!=8 or a['rect'].x0<350: continue
        disk,square=a,p[i+1]
        t=10**log_t(center(disk)[0])
        require(abs(t-round(t))<0.03 and disk['fill'][2]>.6 and square['fill'][0]>.9,
                'temperature, blue disk or red square')
        require(len(square['items'])==1 and abs(center(square)[0]-center(disk)[0])<.01,
                'unmatched c0/c1 pair')
        c0=10**log_y(center(disk)[1])
        c1=10**log_y(center(square)[1])/9
        series.append(['S1c_bar' if supp else '2c_sheet',round(t),format(c0,'.3f'),format(c1,'.4f')])
    require(len(series)==(16 if supp else 26),'count of joint c0,c1 markers')
    require(np.all(np.diff([r[1] for r in series])>0),'temperature order')
    if not supp:
        # These two continuous traces also include temperatures without
        # both symbols. Keep their RMS readings separate from the scores.
        for i in [952,953]:
            coords=np.array([list(item[-1]) for item in p[i]['items']])
            hit=coords[abs(10**log_t(coords[:,0])-10)<.01]
            require(len(hit)==1,'RMS trace at 10 K')
            print('Fig. 2c 10 K RMS check (ohm)',round(10**log_y(hit[0,1]),5))
    return series

def fig4(page):
    p=page.get_drawings()
    bf=axis(ticks(p,[731,733,735],0),[-10,0,10])
    xf=axis(ticks(p,[737,742,747],1),[350,375,400])
    yf=axis(ticks(p,[1484,1489,1492],1),[-50,0,50])
    disks=np.array([center(a) for a in p if a['type']=='f' and len(a['items'])==8
                    and a['fill']==(0,0,0) and a['rect'].x0<210 and 3.1<a['rect'].width<3.2])
    require(disks.shape==(218,2),'black marker count')
    top,bot=disks.reshape(2,109,2)
    require(np.max(abs(top[:,0]-bot[:,0]))<.0001,'mismatched panels')
    b,x,z=bf(top[:,0]),xf(top[:,1]),yf(bot[:,1])
    require(np.all(np.diff(b)>0),'field order')
    rows=[]
    for j in range(27,55):
        neg,pos=54-j,54+j
        u=(b[pos]-b[neg])/2
        grid=round(20*u)/20
        a=(x[pos]+x[neg])/2
        w=(z[pos]-z[neg])/2
        require(max(abs(grid-b[pos]),abs(grid+b[neg]))<.001,'field grid')
        require(max(abs(x[pos]-a),abs(z[pos]-w))<.01,'pairing')
        rows.append([j,format(grid,'.2f'),format(u,'.5f'),format(a,'.3f'),format(w,'.3f')])
    require(len(rows)==28 and rows[0][1]=='0.55' and rows[-1][1]=='9.00','conservative cutoff')
    return rows,(b,x,z)

def fig_s3(page,T=3):
    """The publisher explicitly labels this second specimen a Hall bar."""
    p=page.get_drawings()
    ic,ix,iw,xval,wval,xmin,xmax={
        3:([679,681,683],[685,690],[1044,1049,1052],[200,220],[-50,0,50],100,211),
        50:([732,734,736],[738,743],[1103,1108,1111],[360,370],[-10,0,10],235,350),
        130:([779,781,783],[785,791],[1152,1156,1159],[1075,1080],[-1,0,1],378,490)
    }[T]
    bf=axis(ticks(p,ic,0),[-10,0,10])
    xf=axis(ticks(p,ix,1),xval)
    yf=axis(ticks(p,iw,1),wval)
    disks=np.array([center(a) for a in p if a['type']=='f' and len(a['items'])==8
                    and a['fill']==(0,0,0) and xmin<a['rect'].x0<xmax
                    and 310<a['rect'].y0<510 and 2.8<a['rect'].width<3.0])
    require(disks.shape==(38,2),'Fig. S3 marker count')
    top,bot=disks.reshape(2,19,2)
    require(np.max(abs(top[:,0]-bot[:,0]))<.002,'unmatched S3 panels')
    b,x,z=bf(top[:,0]),xf(top[:,1]),yf(bot[:,1])
    require(np.all(np.diff(b)>0) and b[10]<.5<b[11],'S3 order and cutoff')
    rows=[]
    for j in range(2,10):
        neg,pos=9-j,9+j
        u=(b[pos]-b[neg])/2
        grid=round(u,1)
        a=(x[pos]+x[neg])/2
        w=(z[pos]-z[neg])/2
        require(max(abs(grid-b[pos]),abs(grid+b[neg]))<.001,'S3 field grid')
        require(max(abs(x[pos]-a),abs(z[pos]-w))<.01,'S3 pairing')
        rows.append([j,format(grid,'.2f'),format(u,'.5f'),format(a,'.3f'),format(w,'.3f')])
    return rows

def fig_s1(page):
    """Only the two outer traces labelled 3 K in S1a,b, p. 2.
    Unmarked intermediate temperatures are not assigned. Only the negative
    copy of the 9 T endpoint is marked. Do not invent a second observation.
    """
    p=page.get_drawings()
    bf=axis(ticks(p,[334,338,342,346,350],0),[-10,-5,0,5,10])
    mf=axis(ticks(p,[354,359,365],1),[0,10,20])
    yf=axis(ticks(p,[712,720,725],1),[-100,0,100])
    def read_disks(paths,n):
        require(all(v['type']=='f' and v['fill']==(0,0,0) and len(v['items'])==8
                    and 1.8<v['rect'].width<1.9 for v in paths),'S1 symbols')
        xy=np.array([center(v) for v in paths]).reshape(n,36,2)
        b=bf(xy[:,:,0])
        require(np.max(abs(b-np.arange(-9,9,.5)))<.0001,'S1 field grid')
        return b,xy[:,:,1]
    b,u=read_disks(p[9:333],9)
    d,v=read_disks(p[414:666],7)
    require(abs(b[0]-d[0]).max()<.0001,'S1 matching fields')
    m,y=mf(u),yf(v)
    require(m[0,0]==max(m[:,0]) and y[0,0]==min(y[:,0]),'S1 labels')
    require(np.max(abs(m[:,1:18]-m[:,:18:-1]))<.0001,'S1 MR parity')
    require(np.max(abs(y[:,1:18]+y[:,:18:-1]))<.002,'S1 Hall parity')
    rows=[]
    for j in range(1,19):
        neg,pos=18-j,18+j
        if j==18:
            f,mr,hall=-b[0,neg],m[0,neg],-y[0,neg]
        else:
            f=(b[0,pos]-b[0,neg])/2
            mr=(m[0,pos]+m[0,neg])/2
            hall=(y[0,pos]-y[0,neg])/2
        rows.append([format(j/2,'.1f'),format(f,'.6f'),format(mr,'.6f'),format(hall,'.5f'),
                     'negative' if j==18 else 'both'])
    return rows

def cross_panel(page,data):
    """Check the two labels against the outermost measured 2 K curves.
    Use only common nominal fields, never interpolate the curves."""
    p=page.get_drawings()
    bf=axis(ticks(p,[370,372,374,376,378],0),[-10,-5,0,5,10])
    mf=axis(ticks(p,[380,383,386,390,394],1),[0,5,10,15,20])
    hf=axis(ticks(p,[914,920,926,929,934],1),[-200,-100,0,100,200])
    disks=np.array([center(s) for s in p if s['type']=='f' and s['fill']==(0,0,0)
                    and len(s['items'])==8 and s['rect'].x0<330 and 1.95<s['rect'].width<2.05])
    require(disks.shape==(792,2),'Fig. 2a,b marker counts')
    tracks=disks.reshape(22,36,2)
    ref=np.arange(-9.,9.,.5)
    require(np.max(abs(bf(tracks[:,:,0])-ref))<.002,'nominal field grid in Fig. 2')
    m=mf(tracks[0,:,1])
    y=hf(tracks[10,:,1])
    print('Two largest absolute Fig. 2b marks at -9 T:',np.round(-hf(tracks[10:12,0,1]),3))
    b,x,z=data
    readings=[]
    for field in [1,2,3,5,7,9]:
        j=np.argmin(abs(b+field))
        i=np.argmin(abs(ref+field))
        require(abs(b[j]+field)<.001 and ref[i]==-field,'common field')
        scale=x[j]/(1+m[i]/100)
        slope=(z[j]-y[i])/field
        require(abs(scale-332.53)<.04 and abs(slope-26.79)<.02,'Fig. 2 to Fig. 4 cross-check')
        readings.append([-field,format(m[i],'.4f'),format(y[i],'.4f'),
                         format(x[j],'.4f'),format(z[j],'.4f'),
                         format(scale,'.4f'),format(slope,'.4f')])
    print('Fig. 2 to Fig. 4 common fields, recovered scale and removed slope',
          [(t[0],t[-2],t[-1]) for t in readings])
    return readings

def raster_crosscheck(journal,data):
    # An alignment test only. Colored fits partly cover the black disks.
    # Use the journal's embedded raster and its own tick centers (pixels).
    # The bounds on the plot readings below are not inferred from this test.
    def raster(page,shape):
        ids=[v[0] for v in page.get_images() if (v[3],v[2])==shape]
        require(len(ids)==1,'journal image dimensions')
        return np.asarray(Image.open(io.BytesIO(journal.extract_image(ids[0])['image'])).convert('RGB'))
    pix=raster(journal[6],(2248,2058))
    dark=pix.max(axis=2)<80
    b,x,z=data
    u=np.polyval(np.polyfit([-10,0,10],[145,379,613],1),b)
    for title,raw,t,y in [('Aiv',x,[350,375,400],[1303,1194,1086]),
                          ('Avi',z,[-50,0,50],[1890,1778,1665])]:
        v=np.polyval(np.polyfit(t,y,1),raw)
        dist=[]
        for i,j in zip(u,v):
            x0,y0=int(i)-9,int(j)-9
            dy,dx=np.where(dark[y0:y0+19,x0:x0+19])
            dist.append(min(np.hypot(dx+x0-i,dy+y0-j),default=np.inf))
        require(max(dist)<5,'Fig. 4 coarse raster consistency')
        print(title,'max distance to dark ink (pixels)',round(max(dist),3))
    # Check approximate position and the two different colors at 10 K.
    pix=raster(journal[4],(1055,2100)).astype(int)
    xx=np.polyval(np.polyfit(np.log10([2,20,100,300]),[1222,1585.5,1839,2012.5],1),1.)
    for value,color in [(339.,(56,83,164)),(26.20*9,(237,34,37))]:
        yy=np.polyval(np.polyfit([4,2,0,-2,-4,-6],[34,215.5,396,577.5,758.5,940],1),np.log10(value))
        sl=pix[round(yy)-4:round(yy)+5,round(xx)-4:round(xx)+5]
        require(np.sum(np.linalg.norm(sl-color,axis=2)<65)>35,'Fig. 2c color at 10 K')

def run():
    parser=argparse.ArgumentParser(description=__doc__)
    for tag in HASH: parser.add_argument('--'+tag,type=Path,required=True)
    parser.add_argument('--write',type=Path)
    args=parser.parse_args()
    pre=read(args.arxiv,'arxiv')
    sup=read(args.supplement,'supplement')
    journal=read(args.journal,'journal')
    points=coefficients(pre[3],False)+coefficients(sup[1],True)
    rows,markers=fig4(pre[6])
    shared=cross_panel(pre[3],markers)
    bar=fig_s3(sup[3])
    warm=[[T]+row for T in (50,130) for row in fig_s3(sup[3],T)]
    dense=fig_s1(sup[1])
    raster_crosscheck(journal,markers)
    if args.write:args.write.mkdir(parents=True,exist_ok=False)
    for name,head,body in [
        ('plot_coefficients.csv',['panel','T_K','c0_ohm','c1_ohm_per_T'],points),
        ('plot_shared.csv',['B_T','MR_percent','Y_ohm','X_ohm','W_ohm','scale_ohm','slope_ohm_per_T'],shared),
        ('plot_s1_3K.csv',['B_T','B_read_T','MR_percent','Y_ohm','signs'],dense),
        ('plot_warm.csv',['T_K','pair','B_grid_T','B_read_T','X_ohm','W_ohm'],warm),
        ('plot_3K.csv',['pair','B_grid_T','B_read_T','X_ohm','W_ohm'],bar),
        ('plot_2K.csv',['pair','B_grid_T','B_read_T','X_ohm','W_ohm'],rows)]:
        stream=io.StringIO()
        writer=csv.writer(stream,lineterminator='\n')
        writer.writerow(head)
        writer.writerows(body)
        content=stream.getvalue()
        if args.write: (args.write/name).write_bytes(content.encode('utf8'))
        else: require(content==(HERE/name).read_text(encoding='utf8'),name+' differs')
        print('PASS',name,len(body))
if __name__=='__main__':run()
