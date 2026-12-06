"""Integer certificate for the 64151,64153 race in OEIS A380494.
Pass the path to the library built from a380494-64151.cpp. Python 3.10+.
All printed decimals are for inspection only. All tests use integers.
"""
from bisect import bisect_left
import ctypes as ct
import math
import sys

D, N, K = 32077, 2400, 7128
F = range(D-N, D+N+1)
G = [math.gcd(f,9) for f in F]
Q, R, B = 10**12, 10**18, 10**8
ERR = Q//10**7
Vec = ct.c_int64 * len(F)
Ptr = ct.POINTER(ct.c_int64)
lib = ct.CDLL(sys.argv[1])
for name,args in [('prepare',[]), ('reset_edges',[]), ('restrict_edges',[Ptr,Ptr,Ptr]),
                  ('tighten',[Ptr,Ptr,ct.c_int64,ct.c_int]), ('overlaps',[Ptr,Ptr])]:
    fun = getattr(lib,name)
    fun.argtypes,fun.restype = args,None

def ceil(a,b):
    return (a+b-1)//b

def digitsum(x):
    return sum(map(int,str(x)))

def constants():
    assert sys.flags.optimize==0
    ps=[p for p in range(2,65001) if all(p%k for k in range(2,math.isqrt(p)+1))]
    assert 64151 in ps and 64153 in ps
    assert 9*K==64152 and pow(10,K,D)==1
    assert len(ps)<6500 and 20*math.prod(p-1 for p in ps)>math.prod(ps)
    assert sum(ceil(Q,p-1) for p in ps if 7<=p<=35000)<164*Q//100
    for n in range(K-6,K+2):
        v=sum(26**i*25**(9-i) for i in range(10))
        r=min(34476,9*n-29676)
        assert 20*v**n*25**r*10**19 < (10*25**9)**n*26**r
    assert 35000**25<10**114 and (7094-230)//116==59
    assert 328**25*10**13 < 6*100**25*math.factorial(25)
    assert 328**33*10**19 < 100**33*math.factorial(33)
    # The two possible leading digits 0,1 and all 34 remaining
    # boundary digits. This dominates the sharp-range union.
    poly=[1]
    for i in range(34):
        poly=[sum(poly[max(0,j-9):j+1]) for j in range(len(poly)+9)]
    tail=sum(v*(j+r-153)**2 for j,v in enumerate(poly)
             for r in (0,1) if abs(j+r-153)>72)
    assert 530*tail<63*10**34
    # An explicit later-existence bound for 64151.
    h=7140
    c=9*h+1
    assert c*c*9*10**7127<10**h
    print('Verified primes, wheel, exponential tails, mixing parameters and moments.',flush=True)

def coeff():
    n=7094
    a=[0]*11
    a[0]=1
    save=[]
    for j in range(1,9*n//2+N+164):
        s=(n+j-1)*a[(j-1)%11]+(j-10-10*n)*a[(j-10)%11]+(9*n-j+11)*a[j%11]
        a[j%11],rem=divmod(s,j)
        assert rem==0
        if j>=9*n//2:save.append(a[j%11])
    mid=save[0]
    assert 528*10**n<10*D*mid<529*10**n
    w=[x*R//mid for x in save]
    assert w[162]>79*R//100 and all(x>=y for x,y in zip(w,w[1:]))
    curvature=max(ceil(R-w[i],i*i) for i in range(1,163))
    res=[]
    for j in range(N+1):
        a=(w[j+1]-w[abs(j-1)])//2
        b=small=0
        for u in range(-162,163):
            if u:
                diff=w[abs(j+u)]-w[j]*w[abs(u)]//R-a*u
                b=max(b,ceil(abs(diff)+4,u*u))
                if abs(u)<=72:small=max(small,ceil(abs(diff)+4,u*u))
        res.append((w[j],a,b,small))
    return w,curvature,res

def suffix(f):
    x=f
    a=b=0
    while x%2==0:x//=2;a+=1
    while x%5==0:x//=5;b+=1
    j=max(a,b)
    assert j<=15
    twice=sum((math.gcd(f,10**i)-math.gcd(f,10**(i-1)))*10**(16-i) for i in range(1,16))
    return twice,33*(15-j)+81*j*j
SUF=[suffix(f) for f in F]

def lead_grid(penalty=0):
    # Widths in 10^-19 T units. Integral of twice the lead deficit,
    # its running upper envelope, and the integral of its square.
    xs=[0];hi=[0];second=[0];l=0
    for h in range(17):
        step=10**h
        start=0 if h==0 else 100
        stop=1050 if h==16 else 1000
        for k in range(start,stop):
            assert xs[-1]==k*step
            c=171-9*h-2*digitsum(k)
            xs.append((k+1)*step)
            l+=step*(c-penalty)
            hi.append(max(hi[-1],l+(3 if h else 0)*step,
                          l-(c-penalty)*step+(3 if h else 0)*step))
            second.append(second[-1]+step*(c*c+33*h))
    assert xs[-1]==105*10**17 and (penalty or l>=0)
    return xs,hi,second

XS,J,V=lead_grid()
JP=lead_grid(3)[1]
W,CURV,DATA=coeff()

def moments(U,t0,step=115):
    # For each possible time bin, bound the two raw moments in the
    # conditional union, divided by the full mass C in residue class 0.
    tail=sum(ceil(u*g*s[0],f) for f,g,s,u in zip(F,G,SUF,U))
    m1=m2=0
    sharp=t0>=9*B//10
    l=t0
    while True:
        r=min(B,ceil(l*step,100))
        p=q=p2=0
        for f,g,(z,v),u in zip(F,G,SUF,U):
            x=min(XS[-1],ceil(u*r*10**19,Q*B))
            i=bisect_left(XS,x)
            p+=ceil(g*J[i],f)
            if sharp:p2+=ceil(g*JP[i],f)
            q+=ceil(g*((V[i]+XS[i]*v)*10**15+2*z*J[i]),f)
        bound=ceil(53*Q*p*B,2*l*10**19)
        if sharp:bound=min(bound,3*Q//2+ceil(53*Q*p2*B,2*l*10**19))
        m1=max(m1,bound)
        m2=max(m2,ceil(53*Q*q*B,4*l*10**34))
        if r==B:break
        l=r
    return m1+ceil(53*tail,2*10**15),m2

def cross(U):
    out=(ct.c_int64*3)()
    lib.overlaps(U,out)
    x,y,z=[53*v for v in out]
    # A/C and B/C are bounded by the two inequalities in the proof.
    alpha=min(Q,ceil(3*(Q+x+y+z),8)+ERR)
    beta=min(Q,ceil(5*alpha+z,3)+ERR,ceil(5*(Q+y)+6*z,8)+ERR)
    return alpha,beta

def rates(alpha,beta,m1,m2,sharp=False):
    den=max(79*R//100,R-ceil(m2*CURV,Q))
    upper=Vec()
    lower=Vec()
    for i,f in enumerate(F):
        j=abs(f-D)
        w,a,b,small=DATA[j]
        rem=small*m2+b*7*Q if sharp else b*m2
        if f<D:a=-a
        mass=Q if f%9==1 else beta if f%3==1 else alpha
        z=ceil((W[max(0,j-162)]+1)*mass,den)
        if mass==Q and f%9==1:
            h=ceil((w+1)*Q,R)+ceil(max(a,0)*m1+rem,den)
            lo=(w*Q//R)-(ceil(max(-a,0)*m1+rem,den))
            lower[i]=max(0,lo*f//D-ERR)
        else:
            h=ceil((w+1)*mass+max(a,0)*m1+rem,den)
        upper[i]=ceil(min(h,z)*f,D)+ERR
    upper[N]=Q+1000
    lower[N]=Q
    return upper,lower

def info(label,U,alpha,beta,m1,m2):
    print(label,'max',round(max(U)/Q,7),'A B',round(alpha/Q,6),round(beta/Q,6),
          'moments',round(m1/Q,6),round(m2/Q,3),'e',round(U[N-18]/Q,9),flush=True)

def run():
    lib.prepare()
    H,L=rates(Q,Q,162*Q,162**2*Q)
    U=Vec(*(min(40*Q,21*h) for h in H))
    lib.tighten(U,H,100,14)
    assert max(U)<3*Q
    for i in range(4):
        A,Beta=cross(U)
        m1,m2=moments(U,100,150)
        info('initial '+str(i),U,A,Beta,m1,m2)
        H,L=rates(A,Beta,m1,m2)
        lib.tighten(U,H,100,6)
    assert max(U)<2*Q
    lib.reset_edges()
    last=Vec(*(3*Q//10**6 for i in F))
    absolute=Vec(*last)
    stages=[100,10000,100000,1000000,10000000,50000000,90000000,98000000,99900000,B]
    for t,next_t in zip(stages,stages[1:]):
        A,Beta=cross(U)
        m1,m2=moments(U,t,120 if t<B//10 else 106)
        H,L=rates(A,Beta,m1,m2,t>=9*B//10)
        lib.tighten(U,H,t,4)
        info(str(t),U,A,Beta,m1,m2)
        print('  calls/extra',H[N-18]/Q,(U[N-18]-H[N-18])/Q,'eligible for e',
              [f for f,u in zip(F,U) if u>=L[N-18]][:30],flush=True)
        lib.restrict_edges(U,L,last)
        last=Vec(*(max(v,ceil(u*next_t,B)) for u,v in zip(U,last)))
        absolute=last
    return absolute

def finish(U):
    T=10**K
    assert (T-1)%D==0
    assert max(U)*100<104*Q
    races=[]
    pows=[10**i for i in range(K)]
    print('drivers with bound at least 0.79',sum(100*u>=79*Q for u in U))
    for d,u in zip(F,U):
        if 100*u<79*Q:continue
        top=(pow(10,K,d)-1)%d
        powers=[]
        z=1
        for i in range(K):
            powers.append(z)
            z=10*z%d
        high={x:i for i,x in enumerate(powers)}
        for i in range(K-1,-1,-1):
            j=high.get((top-powers[i])%d)
            if j is not None:
                y=T-1-pows[i]-pows[j]
                assert y%d==0
                races.append((y*Q//T-u,d,K-i,K-j,u))
                break
    print('comparisons',len(races),'max cap',max(U))
    for gap,d,i,j,u in sorted(races)[:10]:
        print('  margin',gap,'f',d,'deficits',i,j,'bound',u)
    assert min(races)[0]>Q//10000
    print('Verified the counterexample. 64153 precedes 64151.',flush=True)

if __name__=='__main__':
    if not __debug__:raise RuntimeError("Run Python without -O")
    constants()
    res=run()
    finish(res)
