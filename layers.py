"""Independent radial check, integrating by levels of the radius.
Only integer and Fraction comparisons; no floating point geometry.
"""
from fractions import Fraction as Q
from math import isqrt, comb, factorial

assert __debug__
radii = [Q(k,10**6) for k in
         (597000,600000,601500,602200,602420,602500,605000,607000,
          608000,608400,608550,608610,608640,608656,608666)]
pi = 6*sum(Q(comb(2*k,k), (2*k+1)*2**(4*k+1)) for k in range(25))
D=10**10

def up(q):
    return Q(1+isqrt((q.numerator*D*D)//q.denominator),D)

def azimuth(j):
    # pi < 22/7, cosine decreasing on [0,1].
    t=Q(22*j,7*96)
    return sum((-1)**k*t**(2*k)/factorial(2*k) for k in range(6))

def check(lo,hi):
    m=1-hi*hi
    alpha=Q(1,2)/lo-lo
    eta=alpha/lo
    gamma=up(1-1/(4*hi*hi))
    z=Q(241,500)
    a=2*(z*z+3*m)/(3*(z*z+m)**2)
    b=2*z**3/(z*z+m)-a*z**3
    def G(t):
        return a*t**3+b-2*t**3/(t*t+m)
    assert 3*a>2 and G(z)==0
    cmin=Q(77 if hi<=Q(3,5) else 72 if hi<=Q(121,200) else 66,100)
    assert 2*cmin*cmin-1 > 4*eta**2/(1-eta)-1
    if lo>=Q(3,5):assert 4*eta**2<1-eta
    # rho <= t on these negative caps. For decreasing t use
    # the area at the lower level times the increase in G.
    old=neg=0
    for i in range(1,1001):
        t=z-Q(i,10000)
        val=G(t)
        c=max(cmin,(1-lo*lo-t*t)/(2*lo*t))
        if c>=1:break
        assert val>=old
        neg+=(1-c)*(val-old)
        old=val
    assert c>=1
    levels=[]
    old=0
    for i in range(1,1401):
        t=z+Q(i,10000)
        p=(m-t*t)/(2*t)
        if p<=alpha:break
        val=G(t)
        assert val>=old
        levels.append((p,val-old))
        old=val
    assert p<=alpha
    def sector(k,j):
        B=gamma*(up(1+k*k-2*k*azimuth(j))+k*eta/(1-eta))
        w=alpha**2+B**2
        assert alpha**2 < w*Q(83,100)**2
        out=0
        for p,dg in levels:
            # Solve alpha*c + B*sqrt(1-c^2) <= p on c>=.83.
            if p*p>=w:c=Q(83,100)
            else:c=max(Q(83,100),(p*alpha+B*up(w-p*p))/w)
            # Independently verify the actual inequality at the endpoint.
            if c<1:
                assert p>=alpha*c and (p-alpha*c)**2>=B**2*(1-c*c)
                out+=((1-c)*dg*10**16).__floor__()
        return Q(out,10**16)
    pos=0
    if lo>=Q(3,5):
        pos=sector(Q(0),0)/4
        for j,k in enumerate([10]*17+[9,9,8,7,7,6,5],1):
            pos+=sector(Q(k,20),j)/32
    bound=pi*(Q(2,3)-4*b+8*(pos+neg))/(3*a-2)
    print(lo,hi,"floor(10^9 * bound)",int(bound*10**9),flush=True)
    assert bound>(Q(21,50) if hi<=Q(241,400) else Q(8293,20000))

m=1-radii[0]**2
x=Q(58,125)
a=2*(x*x+3*m)/(3*(x*x+m)**2)
b=2*x**3/(x*x+m)-a*x**3
assert 3*a>2 and pi*(Q(2,3)-4*b)/(3*a-2)>Q(21,50)
for lo,hi in zip(radii,radii[1:]):
    check(lo,hi)
print("PASS")
