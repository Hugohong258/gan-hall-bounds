"""Recover color centrelines for frequency checks, Chang et al.,
arXiv:2501.16213v1, p. 16, Fig. 2(a,c). These are processed curves.
No ticks or marker frequencies from the FFT panels enter this extraction.
"""
from pathlib import Path
from hashlib import sha256
import argparse
import numpy as np
import pymupdf
from read_chang import HASH, pixels, calibrate, need, emit

TEMPS=(1.8,2.1,2.5,2.7,4.0,4.6,6.0)
COLORS=np.array([(0,68,255),(0,123,255),(0,174,255),(0,228,248),
                 (38,255,205),(81,255,163),(255,209,0)])

def digitize(doc):
    rgb,op=pixels(doc,15,(1677,2498))
    dark=op*(1-np.max(rgb,axis=-1)/255)
    out=[]
    for tag,yline,region,end in [('a',710,(205,667),791),('c',1541,(1120,1465),390)]:
        axes=[calibrate(dark[yline-7:yline-1].sum(axis=0),[269,412,555,698],
                        [.015,.020,.025,.030],k) for k in range(3)]
        cols=np.arange(233,end+1)
        y0,y1=region
        patch=rgb[y0:y1,cols,:]
        for T,color in zip(TEMPS,COLORS):
            dist=np.sqrt(((patch-color)**2).sum(axis=-1))
            readings=[]
            for threshold in (43,31,50):
                weight=np.maximum(1.-dist/threshold,0.)
                hit=weight.sum(axis=0)>.05
                need(cols[hit][0]<=235 and cols[hit][-1]>=end-1 and
                     max(np.diff(cols[hit]))<=5,'gaps in color trace')
                y=(weight.T@np.arange(y0,y1))/np.maximum(1.e-12,weight.sum(axis=0))
                # Vertical axis points down in the raster. Centered positive
                # displacement is in pixels. A constant scale cannot shift a
                # Fourier maximum. The last usable column is restricted below.
                v=-np.interp(cols,cols[hit],y[hit])
                readings.append(v-np.mean(v))
            y=np.array(readings)
            t=np.array([a(cols) for a in axes])
            need(np.max(abs(t-t[0]))<.00002,'inverse-field ticks')
            for i,x in enumerate(cols):
                out.append([tag,f'{T:.1f}',int(x),*[f'{u:.12f}' for u in t[:,i]],
                            *[f'{u:.5f}' for u in y[:,i]]])
    return out

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('source',type=Path)
    ap.add_argument('--write',type=Path)
    args=ap.parse_args()
    data=args.source.read_bytes()
    need(sha256(data).hexdigest()==HASH,'wrong Chang source')
    with pymupdf.open(stream=data,filetype='pdf') as doc:
        tab=digitize(doc)
    if args.write:
        args.write.mkdir(parents=True,exist_ok=False)
    emit(args.write,'chang_wave.csv','panel T_K column u_all u_outer u_inner '
         'signal_43 signal_31 signal_50',tab)

if __name__=='__main__':
    main()
