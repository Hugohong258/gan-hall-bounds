"""Re-read Chang et al., arXiv:2501.16213v1, Extended Data Fig. 2 and Fig. 2d.

Usage: python read_chang.py /path/to/2501.16213.pdf [--write NEW_DIR]
No network access. A public input PDF is required for this optional audit only.
"""
from pathlib import Path
from hashlib import sha256
import argparse
import csv
import io
import numpy as np
import pymupdf
from scipy.optimize import minimize

HERE = Path(__file__).resolve().parent
HASH = "d740e66b560f05c6f6f9ba13cd56f68dbf6c09759a2f348e3323558a123075cd"
GRID = [1., 1.8, 3., 4.2, 5.4, 6.6, 7.8, 9.]


def need(ok, why):
    if not ok:
        raise ValueError(why)


def pixels(doc, index, shape):
    images = doc[index].get_images()
    need(len(images) == 1, 'expected a single embedded plot')
    ref, mask = images[0][:2]
    pix = pymupdf.Pixmap(doc, ref)
    need((pix.height, pix.width) == shape and pix.n == 3, 'image shape')
    rgb = np.asarray(pix.samples_mv).reshape(*shape, 3).astype(int)
    if mask:
        a = pymupdf.Pixmap(doc, mask)
        alpha = np.asarray(a.samples_mv).reshape(shape)/255
    else:
        alpha = np.ones(shape)
    return rgb, alpha


def center_tick(profile, xi, half=3):
    x = np.arange(xi-half, xi+half+1)
    need(profile[x].sum() > 5, 'missing tick')
    return (profile[x]@x)/profile[x].sum()


def calibrate(profile, ticks, values, kind=0):
    x = np.array([center_tick(profile, v) for v in ticks])
    ids = slice(None) if kind == 0 else [0, len(x)-1] if kind == 1 else slice(1,-1)
    fit = np.poly1d(np.polyfit(x[ids], np.array(values)[ids], 1))
    need(np.max(abs((fit(x)-values)/fit[1])) < .75, 'tick calibration')
    return fit


def locate(ch, x0, rad, th):
    # The ordinate seed is the densest three-column slice, without a
    # resistance prediction. A fit dash alone cannot fill the disk.
    x = int(round(x0))
    f = np.argmax(ch[60:525, x-1:x+2].sum(axis=1))+60
    y1, y2, x1, x2 = f-14, f+15, x-9, x+10
    win = ch[y1:y2, x1:x2]
    yy, xx = np.indices(win.shape)
    w = np.clip((win-th)/(1-th), 0., 1.)
    def loss(coordinate):
        u, v = coordinate
        kernel = np.clip(.5+(rad-np.hypot(xx+x1-u, yy+y1-v))/1.45, 0, 1)
        return -((2*w-1)*kernel).sum()
    init = np.array([[x0, f], [x0+1, f], [x0, f+1]])
    sol = minimize(loss, [x0,f], method='Nelder-Mead',
                   options={'initial_simplex':init, 'maxiter':95, 'xatol':1.e-4})
    need(sol.success and -sol.fun > 23 and abs(sol.x[0]-x0) < 1.5, 'disk center')
    return sol.x


def low_field(channels, j, rad=4., th=0., kind=0):
    red, blue, dark = channels
    fx = calibrate(dark[556:563,:].sum(axis=0),
                   [122,224,325,427,529] if not j else [812,913,1015,1116,1218],
                   [-10,-5,0,5,10], kind)
    xf = calibrate((red[:,113:121] if not j else red[:,803:811]).sum(axis=1),
                   [33,138,243,347,452] if not j else [123,228,332,437,542],
                   [260,240,220,200,180], kind)
    yf = calibrate((blue[:,532:540] if not j else blue[:,1222:1230]).sum(axis=1),
                   [29,94,160,225,291,357,422,488,553], np.arange(200,-201,-50), kind)
    pts = []
    for B in GRID:
        v = []
        for sign in (-1,1):
            x0 = (B*sign-fx[0])/fx[1]
            a, b = locate(red, x0, rad, th)
            c, d = locate(blue, x0, rad, th)
            v.append((sign*fx(a), sign*fx(c), xf(b), sign*yf(d)))
        pts.append(np.r_[B, np.mean(v,axis=0), np.abs(v[0]-np.array(v[1]))*.5])
    return np.array(pts)


def read_transport(doc):
    rgb, op = pixels(doc, 25, (656,1357))
    red = (rgb[:,:,0]-np.maximum(rgb[:,:,1],rgb[:,:,2]))/255*op
    blue = (rgb[:,:,2]-np.maximum(rgb[:,:,1],rgb[:,:,0]))/255*op
    dark = op*(1-np.max(rgb,axis=-1)/255)
    ch = (red, blue, dark)
    result = []
    variants = []
    for j, temp in enumerate((3,20)):
        base = low_field(ch, j)
        repeat = [low_field(ch, j, *spec) for spec in
                  [(3.8,.05,0), (4.15,.1,1), (4.,.3,2), (3.7,.2,0)]]
        for var,vals in enumerate([base]+repeat):
            for point in vals:
                # Paired nominal field for direct comparability. Column-specific
                # readback fields are retained separately to audit registration.
                variants.append([var,temp,f'{point[0]:.2f}',f'{point[3]:.3f}',f'{point[4]:.3f}',
                                 f'{point[1]:.5f}',f'{point[2]:.5f}'])
        delta = np.abs(repeat-base).max(axis=0)
        need(max(abs(base[:,1]-base[:,0])) < .012 and
             max(abs(base[:,2]-base[:,0])) < .012, 'paired nominal fields')
        for a, d in zip(base, delta):
            result.append([temp,f'{a[0]:.2f}',f'{a[3]:.3f}',f'{a[4]:.3f}']+
                          [f'{v:.5f}' for v in (*a[1:3],*a[5:9],*d[1:5])])
        print(temp, 'K max shifts in paired Bx, By, X, Y', delta[:,1:5].max(axis=0).round(6))
    return result,variants


def read_fft(doc):
    # Only Fig. 2d, the broad second peak. Never convert the apparent
    # maximum at each temperature to an independent measurement of n.
    rgb, op = pixels(doc, 15, (1677,2498))
    dark = op*(1-np.max(rgb,axis=-1)/255)
    fx = calibrate(dark[1529:1533,:].sum(axis=0),
                   [1001,1107,1213,1319,1425,1531,1637],np.arange(0,1501,250))
    roi = rgb[1000:1430,1250:1400,:].astype(float)
    colors = [(0,68,255),(0,123,255),(0,174,255),(0,228,248),
              (38,255,205),(81,255,163),(255,209,0)]
    out = []
    for T, color in zip((1.8,2.1,2.5,2.7,4.0,4.6,6.0), colors):
        distance = np.linalg.norm(roi-color,axis=2)
        positions = []
        for threshold, height in [(28,8),(23,8),(32,8),(28,7)]:
            mask = distance <= threshold
            # Solid peak symbols are thicker than the spectrum line.
            columns = np.flatnonzero(mask.sum(axis=0)>height)
            runs = np.split(columns, np.flatnonzero(np.diff(columns)>1)+1)
            cols = [r for r in runs if len(r)>2]
            need(len(cols)==1 and np.ptp(cols[0])<=12, 'FFT peak symbol')
            columns = cols[0]
            positions.append(1250+np.average(columns,weights=mask[:,columns].sum(axis=0)))
        values = fx(positions)
        out.append([f'{T:.1f}',f'{positions[0]:.3f}',f'{values[0]:.2f}',
                    f'{np.max(abs(values-values[0])):.2f}'])
    return out


def emit(out, name, header, rows):
    s = io.StringIO()
    writer = csv.writer(s, lineterminator='\n')
    writer.writerow(header.split())
    writer.writerows(rows)
    if out is None:
        need((HERE/name).read_text(encoding='utf8') == s.getvalue(), name+' changed')
    else:
        (out/name).write_bytes(s.getvalue().encode())
    print('PASS',name,len(rows))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('source',type=Path)
    ap.add_argument('--write',type=Path)
    args = ap.parse_args()
    data = args.source.read_bytes()
    need(sha256(data).hexdigest()==HASH, 'expected arXiv:2501.16213v1')
    with pymupdf.open(stream=data, filetype='pdf') as doc:
        transport,variants = read_transport(doc)
        spectrum = read_fft(doc)
    if args.write:
        args.write.mkdir(parents=True,exist_ok=False)
    emit(args.write,'chang_bar.csv',
         'T_K B_T X_ohm Y_ohm Bx_read_T By_read_T halfdiff_Bx_T halfdiff_By_T '
         'halfdiff_X_ohm halfdiff_Y_ohm repeat_Bx_T repeat_By_T repeat_X_ohm repeat_Y_ohm',transport)
    emit(args.write,'chang_variants.csv','variant T_K B_T X_ohm Y_ohm Bx_read_T By_read_T',variants)
    emit(args.write,'chang_fft.csv','T_K x_pixel f2_T repeat_T',spectrum)


if __name__ == '__main__':
    main()
