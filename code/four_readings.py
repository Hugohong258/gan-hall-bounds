"""A four-reading, integer-coefficient test on the 2 K journal panel."""
from record_check import published
from density import Q,CONV,DENS,dec,save,need
from oracle import add,times

def main():
    # Fields are 7u, 9u, 11u, 15u. Check coefficient by coefficient.
    poly=times([56,0,6336],times([1,0,49],[1,0,225]))
    poly=add(poly,[0]+times([1,0,81],[1,0,121]),-1408)
    residual=poly[:]
    for j,A in enumerate([55,12500,700000]):
        D=-Q(poly[2*j+1],2)
        residual=add(residual,[0]*(2*j)+[Q(A),-2*D,D*D/A],-1)
    need(all(x==0 for x in residual[1::2]) and min(residual[::2])>0,'sum of squares')
    B,X,Y=published(2)
    u=Q(3,5)
    need(B[3:6]+[B[-1]]==[i*u for i in (7,9,11,15)],'field selection')
    rhs=5*Y[4]+Y[5]-8*(X[7]-X[3])
    out=[]
    for eps in [0,1,2,3]:
        cap=(rhs+22*eps)/(56*u)
        out.append([eps,dec(rhs,6),dec(cap,10),dec(CONV/cap,9),dec(CONV*DENS/cap,9)])
    save('four_readings','tolerance observed_ohm b_max sum_min_T density_min_1e13',out)
    save('squares','degree coefficient residual',[[i,v,str(t)] for i,(v,t) in enumerate(zip(poly,residual))])
    print('PASS. Cubic in squared field after three nonnegative squares removed.')

if __name__=='__main__':main()
