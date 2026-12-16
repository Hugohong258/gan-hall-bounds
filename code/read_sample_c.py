"""Rebuild the low-field subset from Kazakov et al., Zenodo 20155927.
Run on the unmodified Low-T Magnetoresistance.zip. No network calls.
Only the Sample C text table and 44 specified data files are read.
"""
from pathlib import Path
import argparse,csv,hashlib,io,zipfile
from decimal import Decimal as D
from density import need,ROOT

BASE='Low-T Magnetoresistance/Sample C/HelioxVT_He3_MR/'
SHA='d6c9bc0f893111eab6200a24d866bb155172ccd4e667e6b12c213c03fae494cd'
def extract(z):
    def text(name):
        raw=z.read(BASE+name)
        return raw.decode('cp1252').replace('\r','').splitlines()
    summary=text('python graphs/n_vs_t(SdH).csv')
    times=[(r[0],D(r[3]),D(r[4])) for r in csv.reader(summary[3:]) if r and r[0]]
    need(len(times)==len(set((x,y) for t,x,y in times))==44,'unique zero-field fingerprints')
    table=io.StringIO()
    wr=csv.writer(table,lineterminator='\n')
    wr.writerow('scan minute step Tpot_K Rx1 Ry1 Rx2 Ry2'.split())
    for n,(t,x,y) in enumerate(times):
        scan=15+2*n
        a=text('meas_%03d.DAT'%scan)
        need(a[0]=='B,Tpot,Rx1,Ry1,Rx2,Ry2,I_LED,' and a[1]=='T,K,Ohm,Ohm,Ohm,Ohm,uA,','header')
        data=list(csv.reader(a[2:]))
        need(len(data)==2001,'full sweep')
        if D(data[0][0])>0:data.reverse()
        need(all(D(q[0])==(i-1000)*D('.009') and D(q[6])==0
                 for i,q in enumerate(data)),'field step or illumination')
        need((D(data[1000][2]),D(data[1000][4]))==(x,y),'zero-field channel match')
        for k in range(-112,113):
            wr.writerow([scan,t,k]+[format(D(v).normalize(),'f') for v in data[1000+k][1:6]])
    return table.getvalue().encode('ascii')

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('archive',type=Path)
    ap.add_argument('--write',type=Path,help='optional new directory')
    args=ap.parse_args()
    with args.archive.open('rb') as f:
        need(hashlib.file_digest(f,'sha256').hexdigest()==SHA,'Zenodo archive version')
    with zipfile.ZipFile(args.archive) as z:
        data=extract(z)
    if args.write:
        args.write.mkdir(parents=True,exist_ok=False)
        (args.write/'sample_c.csv').write_bytes(data)
    else:
        need((ROOT/'sample_c.csv').read_bytes()==data,'changed low-field table')
    print('PASS. 44 double matches, 9900 signed-field rows including zero, SHA-256',
          hashlib.sha256(data).hexdigest())
if __name__=='__main__':
    main()
