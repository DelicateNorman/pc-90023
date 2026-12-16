"""PC-90023: rigorous radial sums and the restricted near-Jung buckets.
Requires python-flint. Decimal strings and fractions enclose exact inputs.
"""
from flint import arb as A, ctx
import sys

ctx.prec = 128
PI = A.pi()
GOAL = A("0.41465")
BREAKS = ("0.597 0.6 0.6015 0.6022 0.60242 0.6025 0.605 0.607 "
          "0.608 0.6084 0.60855 0.60861 0.60864 0.608656 0.608666").split()
SHARES = [10]*17+[9,9,8,7,7,6,5]  # in twentieths
N = 2048

def check(ok, message):
    if not ok:
        raise ArithmeticError(message)

def grid(end):
    old = A(1)
    for j in range(1,N+1):
        angle = end*j/N
        c = angle.cos()
        check(old>c,"ring area")
        yield c, angle.sin(), old-c
        old = c

def tangent(m, z):
    a = 2*(z*z+3*m)/(3*(z*z+m)**2)
    b = 2*z**3/(z*z+m)-a*z**3
    check(3*a>2,"denominator")
    def gap(x):
        return a*x**3+b-2*x**3/(x*x+m)
    return gap, lambda delta: PI*(A(2)/3-4*b+2*delta)/(3*a-2)

def radial():
    small=tangent(1-A("0.597")**2,A("0.464"))[1](A(0))
    check(small>A("0.4205"),"small radii")
    print("small",small)
    z=A("0.482")
    check(len(SHARES)==24 and all(0<=k<=10 for k in SHARES),"shares")
    positive = list(grid(A("0.60")))
    for i,(lower,upper) in enumerate(zip(BREAKS,BREAKS[1:])):
        lo,hi=A(lower),A(upper)
        m=1-hi**2
        alpha=1/(2*lo)-lo
        eta=alpha/lo
        gamma=(1-1/(4*hi**2)).sqrt()
        T=4*eta**2/(1-eta)-1
        end=A("0.70" if i==0 else "0.78" if i<=5 else "0.85")
        check((2*end).cos()>T,"negative caps")
        G,bound=tangent(m,z)
        neg=A(0)
        for c,s,area in grid(end):
            y=(1-lo**2*s*s).sqrt()-lo*c
            if y<z:
                neg+=area*G(y)
        def sector(k,cosphi):
            p=A(k)/20
            h=(1+p*p-2*p*cosphi).sqrt()+p*eta/(1-eta)
            total=A(0)
            for c,s,area in positive:
                v=alpha*c+gamma*h*s
                x=(m+v*v).sqrt()-v
                if x>z:
                    total+=area*G(x)
            return total
        pos=A(0)
        if i:
            check(T<0 and (2*A("0.60")).cos()>T,"positive caps")
            pos=sector(0,1)/4
            for j,k in enumerate(SHARES,1):
                pos+=sector(k,(PI*j/96).cos())/32
        val=bound(4*(neg+pos))
        print(lower,upper,val,flush=True)
        check(val>(A("0.42") if i<=4 else GOAL),"radial target")


def hull(R,e):
    """H_0 or one edge f, using the separable formulas, not derivatives."""
    k=(1-1/(4*R*R)).sqrt()
    gamma=(1/(2*R)).acos()
    if e is None:
        BD=8*PI/3-3*PI/R-4*PI*k*gamma
        BC=8*PI/3-PI/R
        return (47*BD-BC)/46+6*hull(R,A(0))
    x=1-e
    s=x.sqrt()
    r=(1-x/4).sqrt()
    m=(R*R-x/4).sqrt()
    phi=2*((1-x/2)/(2*r*m)).acos()
    P=((1-2*R*R)*s/(4*R*k*m)).acos()
    U=(s/(4*R*r*k)).acos()
    V=(1-x/(2*k*k)).acos()
    T=s*(R*R*(4-x)-1).sqrt()
    F=s/2-s**3/24-r*(s/2).asin()
    z=R*R-R-R**3/3
    b=A(1)/2-3/(8*R)-k*gamma/2-z
    inner=4*U/3-2*z*V+phi*F-T/6-4*b*P
    outer=(-4*U-2*R**3*V+(-3*s/2+s**3/8)*phi+T/2+(4*R**3+3/(2*R))*P)/3
    return (47*inner-outer)/46

def near():
    z0=A("0.60849")**2
    Z=A(3)/8
    step=(Z-z0)/512
    cut=(z0+23*step).sqrt()
    check(cut<A(BREAKS[-1]),"gap at split")
    rows=[]
    for j in range(23,512):
        R=(z0+j*step).sqrt()
        S=(z0+(j+1)*step).sqrt()
        d=(512-j)*step
        E=16*d/(1-8*d)
        check(0<E and E<A("2/25"),"deficit")
        slope=(hull(S,E)-hull(S,A(0)))/E
        check(slope>0,"slope")
        budget=16*(511-j)*step
        val=hull(R,None)+budget*slope+8*(459+2569*budget)/2300000
        check(val>GOAL,"bucket "+str(j))
        rows.append(val)
    check(all(v>rows[0] for v in rows[1:]),"minimum")
    print("near",len(rows),"buckets from",cut,"minimum",rows[0])

if __name__=="__main__":
    if len(sys.argv)==2 and sys.argv[1]=="--control":
        SHARES=[0]*24
    elif len(sys.argv)!=1:
        raise SystemExit("usage: bound.py [--control]")
    radial()
    near()
    meissner=PI*(A(2)/3-A(3).sqrt()*(A(1)/3).acos()/4)
    check(meissner<A("0.41987"),"Meissner comparison")
    print("Meissner",meissner)
    print("PASS")
