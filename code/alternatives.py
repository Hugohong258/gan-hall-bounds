"""Two families of competing descriptions on the GaN determinant records.
All decision tests use exact arithmetic. Floating point is for reporting only.
"""
import csv
import hashlib
import io
from fractions import Fraction as Q
from pathlib import Path

D = Path(__file__).resolve().parent
INPUT = {
    "data.csv": "64fc3e418f49d544f6a0f89d9dad6428fc4e213b102022e9df9ecd8053732875",
    "plot_2K.csv": "391cd81cf58736e0cfea108349081d2b18ba4ced6b59889bfae63a22b78ca516",
}


def need(test, detail):
    if not test:
        raise ValueError(detail)


def table(name):
    blob = (D / name).read_bytes()
    need(hashlib.sha256(blob).hexdigest() == INPUT[name], name + " checksum")
    return list(csv.DictReader(io.StringIO(blob.decode("utf-8-sig"))))


def qs(fields):
    return tuple(map(Q, fields.split()))


def fmt(x):
    return f"{float(x):.8f}"


def hall_case(fields):
    # beta, n1, n2 (10^13 /cm^2), mu1(0), mu2(0) (cm^2/Vs)
    beta, a, b, m, n = qs(fields)
    return beta, (a*10**17, b*10**17), (m/10000, n/10000)


E = Q("1.602176634e-19")


def hall_direct(par, B):
    beta, nn, mu = par
    f = 1-beta*(B/9)**2
    need(f > 0, "nonpositive mobility")
    a = b = 0
    for n, u in zip(nn, mu):
        x = E*n*(u*f)/(1+(u*f*B)**2)
        a += x
        b += x*u*f*B
    return a/(a*a+b*b), b/(a*a+b*b)


def hall_box(par, L, H, alpha):
    # Reduced two-hole response for f(B) common to both mobilities.
    # All variables are rational. Enclose X and W=Y-alpha*B on [L,H].
    beta, nn, (m, n) = par
    w, v = E*nn[0]*m, E*nn[1]*n
    r, q = 1/(w+v), (w*n+v*m)/(w+v)
    h, c = (w*m+v*n)/(w+v)**2, w*v*(m-n)**2/(w+v)**3
    a, b = 1-beta*(H/9)**2, 1-beta*(L/9)**2
    need(0 < a <= b and 0 <= L <= H and q > 0 and c >= 0, "interval signs")
    d, e = 1+(q*a*L)**2, 1+(q*b*H)**2
    xl, xh = r/b+c*a*L*L/e, r/a+c*b*H*H/d
    linear = [(h-alpha)*L, (h-alpha)*H]
    yl, yh = min(linear)-q*c*b*b*H**3/d, max(linear)-q*c*a*a*L**3/e
    return xl, xh, yl, yh


def background_test(plot, pairs):
    """A phenomenological longitudinal term, outside independent Drude sheets.

    The underlying two-hole resistance is R(s)=r+b*s+(D/q)*s/(1+q*s)
    for s=iB. Its reciprocal is a sum of two positive Drude conductances:
    the polynomial r*m^2-(r*q+b+D/q)*m+b*q changes sign between 0 and q,
    then crosses again above q. Thus the two positive mobilities bracket q
    and the partial fraction weights are positive.
    """
    tests = [
        ("CSV", pairs, "338.94092 .10333569 .873273 .298164 17.737902", "0", "0", "0"),
        ("2K", [(Q(v["B_grid_T"]), Q(v["X_ohm"]), Q(v["W_ohm"])) for v in plot],
         "332.518145 .106856365 .92184569 .38652797 18.16724555", "26.79", ".002", ".10")
    ]
    for label, pts, spec, alpha, db, dv in tests:
        r, q, D0, add, b = qs(spec)
        alpha, db, dv = map(Q, (alpha, db, dv))
        need(min(r, q, D0, add, b) > 0 and
             r*q*q-(r*q+b+D0/q)*q+b*q < 0, "two positive holes")
        def f(B):
            return B*B/(1+(q*B)**2)
        h = b+D0/q-alpha
        peak = center = 0
        for B, x, w in pts:
            X, W = r+(D0+add)*f(B), B*(h-q*D0*f(B))
            center = max(center, abs(X-x), abs(W-w))
            l, u = B-db, B+db
            need(l >= 0, "nonnegative field")
            xl, xh = r+(D0+add)*f(l), r+(D0+add)*f(u)
            wh = [s*(h-q*D0*f(t)) for s in (l,u) for t in (l,u)]
            peak = max(peak, max(abs(xl-x),abs(xh-x),max(abs(z-w) for z in wh))+dv)
        need(peak < 1, "series background")
        print(label, "added longitudinal term, nominal peak / adverse bound / added at 9T",
              fmt(center), fmt(peak), fmt(add*f(Q(9))))


def hall_tests():
    raw = [tuple(map(Q, row.values())) for row in table("data.csv")]
    need(len(raw) == 109, "sample size")
    pairs, upper = [], []
    for i in range(55):
        b, x, y = raw[54+i]
        t, u, v = raw[54-i]
        point = ((b-t)/2, (x+u)/2, (y-v)/2)
        pairs.append(point)
        if min(b, -t) >= Q(".5"):
            upper.append(point)
    need(len(upper) == 29, "paired high fields")
    for label, pts, desc, limit in [
        ("55 fields", pairs, ".01 .587636 3.418753 1380.831 299.913", ".964"),
        ("55 fields", pairs, ".0085 .597633 3.448783 1374.043 294.429", ".994"),
        ("29 fields", upper, ".0075 .605727 3.463004 1366.371 291.065", ".970"),
    ]:
        p = hall_case(desc)
        dx, dy = [], []
        for B, x, y in pts:
            X, Y = hall_direct(p, B)
            need(hall_box(p, B, B, 0) == (X, X, Y, Y), "forward identity")
            dx.append(abs(X-x))
            dy.append(abs(Y-y))
        need(max(dx+dy) < Q(limit), label)
        print(label, "beta", fmt(p[0]), "max |dX|, |dY|", fmt(max(dx)), fmt(max(dy)))
    plot = table("plot_2K.csv")
    need(len(plot) == 28, "2 K data length")
    background_test(plot, pairs)
    p = hall_case(".035 .454723 3.089369 1544.202 378.648")
    alpha, db, dv = qs("26.79 .002 .10")
    center = peak = 0
    cells = 16
    for row in plot:
        B, x, w = [Q(row[k]) for k in ("B_grid_T", "X_ohm", "W_ohm")]
        X, Y = hall_direct(p, B)
        W = Y-alpha*B
        need(hall_box(p, B, B, alpha) == (X, X, W, W), "2K forward identity")
        center = max(center, abs(X-x), abs(W-w))
        for i in range(cells):
            a = B-db+2*i*db/cells
            xl, xh, wl, wh = hall_box(p, a, a+2*db/cells, alpha)
            peak = max(peak, max(abs(xl-x), abs(xh-x), abs(wl-w), abs(wh-w))+dv)
    need(center < Q(".835") and peak < Q(".954"), "2K robustness")
    print("2 K, 28 fields, beta .035, nominal max and adverse upper bound", fmt(center), fmt(peak))

    three=Q(3)/(Q("1.5")+3)*Q("10.13")-2*Q(".2")
    need(three>Q('6.35'),"2 K threshold")
    print("2 K observed three-direction threshold above",fmt(three),"percentage points")


if __name__=="__main__":
    hall_tests()
