"""Re-estimate frequencies from displayed *processed* SdH waveforms.
The four windows resample the same traces. They are not independent data.
Only the nominal result for each temperature/window pair is transferred.
"""
import numpy as np
from scipy.signal.windows import tukey
from density import rows,need,save
from transfer import versions,source_fit,target_fit,curve
from coupling import source,assess
from extrapolate import metrics

# Tukey fractions and nominal intervals, Extended Data Fig. 3.
WINDOWS=[1.,.6,.4,.2]
RANGES={'a':(30.,72.),'c':(52.,72.)}
VARIANTS=[
    ('primary','u_all','signal_43',0,0.),
    ('narrow','u_outer','signal_31',0,0.),
    ('wide','u_inner','signal_50',0,0.),
    ('linear','u_all','signal_43',1,0.),
    ('short','u_all','signal_43',0,-.5),
    ('long','u_all','signal_43',0,.5)]

def compute(data,tag,T,spec):
    name,axis,signal,degree,delta=spec
    rec=[r for r in data if r['panel']==tag and float(r['T_K'])==T]
    low,high=RANGES[tag]
    u,y=np.array([[float(r[k]) for r in rec] for k in [axis,signal]])
    ind=(u>=1/(high+delta))&(u<=1/low)
    u,y=u[ind],y[ind]
    du=(u[-1]-u[0])/(len(u)-1)
    need(len(u)>145 and max(abs(np.diff(u)-du))<2.e-12,'inverse field grid')
    sig=y-np.polyval(np.polyfit(u,y,degree),u)
    freq=np.fft.rfftfreq(131072,du)
    # First Rayleigh interval is omitted to exclude DC. Do not use either
    # reported peak to locate a maximum, or to select a local search band.
    band=(freq>=1/(u[-1]-u[0])) & (freq<=1500.)
    out=[]
    for window in WINDOWS:
        spectrum=np.abs(np.fft.rfft(sig*tukey(len(y),window),131072))
        i=np.where(band)[0][np.argmax(spectrum[band])]
        need(band[i-1] and band[i+1],'peak on search boundary')
        a,b,c=spectrum[i-1:i+2]
        step=.5*(a-c)/(a-2*b+c)
        need(abs(step)<=.501,'local Fourier peak')
        # This interpolates a display-based spectrum, not its physical
        # resolving power. Values are rounded to 0.1 T for calculations.
        out.append(round((i+step)*freq[1],1))
    return out,len(u),1/(u[-1]-u[0])

def peaks():
    data=rows('chang_wave')
    freq=[];raw=[]
    for marker in rows('chang_fft'):
        T=float(marker['T_K'])
        for spec in VARIANTS:
            p,n,da=compute(data,'a',T,spec)
            q,k,dc=compute(data,'c',T,spec)
            for j,w in enumerate(WINDOWS):
                label=[spec[0],T,w]
                s=[p[j],q[j],round(p[j]+q[j],1)]
                raw.append([*label,*s,n,k,da,dc,marker['f2_T'] if w==1. else ''])
                if spec[0]=='primary':freq.append([T,w,*s])
    save('wave_fft','variant T_K tukey f1_T f2_T total_T n1 n2 resolution1_T resolution2_T '
         'marker_if_Hann',raw)
    need(len(freq)==28 and len(raw)==168,'number of paired spectral scenarios')
    return freq

def transfer(freq):
    data=versions()
    summary=[];forecasts=[]
    for T,w,f1,f2,total in freq:
        f=(f1,f2)
        for T1,T2 in [(3,20),(20,3)]:
            v=data[0,T1]
            u=data[0,T2]
            h,a,d,n,k,r=source_fit(v,f,'scalar4')
            base,c,g,b,train=target_fit(u[:,:2],h,a,d,'absolute')
            pred=curve(u[0,2:],h,base,c)
            p,n2,k2,r2=source(v,f,'friction')
            q,g2,b2,train2,pred2=assess(u[:,:2],u[:,2:],p,f,'friction','fixed_ratio')
            lab=[T,w,f1,f2,total,T1,T2]
            for key,t,s,na,nb,edge,rms,cal,result in [
                   ('diagonal',np.r_[a,a*d],np.r_[base,c],n,g,k+b,r,train,pred),
                   ('friction',p,q,n2,g2,k2+b2,r2,train2,pred2)]:
                err=result-u[1:,2:]
                summary.append([*lab,key,na,nb,edge,rms,cal,*metrics(err),*t,*s])
                for i,B in enumerate(u[0,2:]):
                    forecasts.append([*lab,key,B,*u[1:,i+2],*result[:,i],*err[:,i]])
    keys='spectrum_K tukey f1_T f2_T total_T source_K target_K rule '
    save('wave_transfer',keys+'source_starts target_starts active fit_rms cal_rms '
         'rms peak rms_X rms_Y max_X max_Y src1 src2 src3 src4 dest1 dest2 dest3 dest4',summary)
    save('wave_transfer_rows',keys+'B_T X Y pred_X pred_Y err_X err_Y',forecasts)
    print('Spectral cases:',len(freq),len(summary),'transfers,',
          sum(r[8]+r[9] for r in summary),'of',len(summary)*13//2,
          'starts converged,',sum(r[10]>0 for r in summary),'with active bounds.')

if __name__=='__main__':
    transfer(peaks())
