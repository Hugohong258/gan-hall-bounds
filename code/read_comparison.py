"""Re-read an external digitization of the same plotted oscillations.
Source is Mahim, Mohsin and Rahman, Zenodo 23743716, v9. This is
an agreement check on a graph, not another oscillation measurement.
No code is run from the external archive.
"""
from pathlib import Path
import numpy as np
from scipy.signal.windows import tukey
import argparse,csv,io,hashlib,json,zipfile
from density import ROOT,need,rows
SHA='8383e447537b8452706222243541532004603c6373f41e5a530c82c4daf78979'
INNER='e3f7788d234a7f3dee999ba0551a73e781850a061c62b6b418af34338e09ae92'

def calc(u,y):
    du=(u[-1]-u[0])/(len(u)-1)
    need(max(abs(np.diff(u)-du))<1.e-11,'spacing')
    f=np.fft.rfftfreq(131072,du)
    ix=np.where((f>=(1/(u[-1]-u[0])))&(f<=1500.))[0]
    result=[]
    for width in [1.,.6,.4,.2]:
        s=abs(np.fft.rfft((y-np.mean(y))*tukey(len(y),width),131072))
        j=ix[np.argmax(s[ix])]
        need(ix[0]<j<ix[-1],'peak at limit')
        shift=(s[j-1]-s[j+1])/(2*(s[j-1]-2*s[j]+s[j+1]))
        result.append((j+shift)*f[1])
    return result

def audit(file):
    need(hashlib.sha256(file.read_bytes()).hexdigest()==SHA,'need v9')
    with zipfile.ZipFile(file) as z:
        member=z.read('data/chang2026_fig2_digitized.json')
    need(hashlib.sha256(member).hexdigest()==INNER,'archived readings')
    q=json.loads(member)
    data=rows('chang_wave')
    buf=io.StringIO()
    wr=csv.writer(buf,lineterminator='\n')
    wr.writerow('panel T_K N correlation centered_rms_ohm tukey matched_ours_T external_T'.split())
    for tag,qk in [('a','light_fig2a'),('c','heavy_fig2c')]:
        r=q[qk]
        for t in q['heavy_fig2c']['curves']:
            rec=[v for v in data if v['panel']==tag and float(v['T_K'])==float(t)]
            x=np.array([float(i['u_all']) for i in rec])
            # Pixel spacing from the external calibration, 83.25 px per 20 ohms.
            y=np.array([float(i['signal_43']) for i in rec])/4.1625
            y1=np.array(r['curves'][t])
            u=r['inv_B_start']+np.arange(len(y1))*r['inv_B_step']
            ind=(u>=max(x[0],1/72))&(u<=min(x[-1],1/(30 if tag=='a' else 52)))
            w=u[ind];v=y1[ind]
            o=np.interp(w,x,y)
            corr=np.corrcoef(v,o)[0,1]
            rms=np.std(v-o)
            need(corr>.996 and rms<.32,'readout difference')
            for width,f,g in zip([1.,.6,.4,.2],calc(w,o),calc(w,v)):
                wr.writerow([tag,t,len(w),'%.7f'%corr,'%.6f'%rms,width,
                             '%.4f'%f,'%.4f'%g])
    return buf.getvalue().encode('ascii')

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('file',type=Path)
    ap.add_argument('--write',type=Path)
    args=ap.parse_args()
    result=audit(args.file)
    if args.write:
        args.write.mkdir(parents=True,exist_ok=False)
        (args.write/'oscillation_audit.csv').write_bytes(result)
    else:
        need(result==(ROOT/'oscillation_audit.csv').read_bytes(),'difference from archived summary')
    print('PASS. Seven temperatures, two components, four matched tapers.')
