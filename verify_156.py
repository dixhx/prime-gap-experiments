"""Finite check accompanying liuxiv:2612.0029v6. Python 3.10+. Pass the ancillary zip as argument."""
import sys, json, zipfile, hashlib, time
from functools import lru_cache
from itertools import combinations
from math import prod, factorial, comb, lcm
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
def setup(path):
    global mix,units,marked,L,S,st
    st=time.monotonic()
    assert hashlib.sha256(Path(path).read_bytes()).hexdigest()=='356e3b1e6a5bc5b8177694fff1e8a786735658d92a7b67b98186470122a3fbcc'
    with zipfile.ZipFile(path) as z:
        mix,rows=[json.loads(z.read('verify156/main/full/'+key+'.json')) for key in ('mixture','smaller')]
    units=(999,2199,2760)
    S=sum(v for _,v in mix)
    assert S==999999999998
    marked={}
    for p,v in mix[3:]:
        t=min(999,2760-25*(sum(p)+len(p)))
        assert t>0 and min(p)>=20 and tuple(p) not in marked
        # Convex trapezoid majorizes log(1+1/g); round the gain down.
        gain=prod(2*(g+1) for g in p)*10**9//prod(2*g+1 for g in p)
        marked[tuple(p)]=(t,prod(p)*mult(p)*v,gain)
    L=lcm(*units,*(a for a,_,_ in marked.values()))
    return rows['rows']
def mult(b):
    return prod(factorial(t) for t in Counter(b).values())
def bins(n,A):
    # Each bit 16*s+j represents a subset of size j and sum s.
    m=200-2*A
    bad=sum(((1<<(min(n,200-A-s)+1))-1)<<(16*s) for s in range(A,201-A))
    def visit(b,s,k,mask):
        if k==0:
            h=200-s
            assert 1<=h<n
            i,j=sorted((A,s-A+1))
            if not ((mask>>(16*i))&((1<<(16*(j-i)))-1)):
                yield b,h,mask
            return
        start=b[-1] if b else m
        if k==1:start=max(start,201-n-s)
        for t in range(start,(199-s)//k+1):
            r=mask<<(16*t+1)
            if r&bad:continue
            yield from visit(b+(t,),s+t,k-1,r|mask)
    yield from visit((),0,n,1)
@lru_cache(None)
def E(n,h):
    return sum((-1)**j*comb(n,j)*(h-j)**(n-1) for j in range(h))
@lru_cache(None)
def removed(n,h,k,r):
    # (n-1)! times slice volume with sum of the first k entries >= r.
    if h<=r or k<=r:return 0
    ans=0
    for i in range(k+1):
        for j in range(n-k+1):
            v=h-i-j
            if v<=0:continue
            a=max(0,r-i)
            if a>=v:continue
            ans+=(-1)**(i+j)*comb(k,i)*comb(n-k,j)*sum(comb(n-1,l)*a**l*(v-a)**(n-1-l) for l in range(k))
    assert 0<=ans<=E(n,h)
    return ans
def measures(b,h,A,mask):
    if not b:return 1,1,1
    n=len(b)
    # Original and sharpened (common denominator) by the second Bonferroni inequality.
    F=E(n,h)
    R=prod(x+1 for x in b)
    s=[R//(x+1) for x in b]
    d=n*2*R*(b[0]+1)
    c=F*(d-h*(2*(b[0]+1)-h)*sum(s))
    a=(n-h)*E(n-1,h-1) if mask>>(16*(A-1)+2)&1 else 0
    old=(c*b[0]-a*d*(b[0]-h))*n*R
    omit=a
    for r in range(1,min(h,7)):
        p=(mask>>(16*(A-r)))&65535
        if p:omit=max(omit,removed(n,h,p.bit_length()-1,r))
    new=F*(2*n*n*R*R-2*h*n*R*sum(s)+h*h*(sum(s)**2-sum(y*y for y in s)))*(b[0]+1)*b[0]-omit*(b[0]-h)*d*n*R
    assert 0<=new<=old
    return 200*old,200*new,n*R*d*b[0]*factorial(n-1)*prod(b)*mult(b)
def kernels(b,h):
    # Units: denominator = 36 * 125 * 10000 * sum(weights) * L.
    n=len(b)
    common=699*S*L*36
    prior=fresh=common
    for ix,t in enumerate(units):
        low=high=t
        a=c=6*t
        u=[0]*n;v=[0]*n
        sites=[i for i,x in enumerate(b) if 50*x<t]
        for m in (1,2,3):
            for J in combinations(sites,m):
                y=t-50*sum(b[j] for j in J)
                if y<=0:continue
                last=max(0,y-50*m)
                # Hinge on [0,m] bounded above by secant, below by a supporting line.
                slope=6*(y-last)//m
                active= y*n>=50*h*m
                if m==2:
                    low+=last;high+=y
                    c+=6*y
                    if active:a+=6*y
                    for j in J:
                        v[j]-=slope
                        if active:u[j]-=300
                else:
                    low-=y;high-=last
                    a-=6*y
                    if active:c-=6*y
                    for j in J:
                        u[j]+=slope
                        if active:v[j]+=300
        if ix==2 and b: low+=50*max(0,h-sum(x>=55 for x in b))
        base=6*max(low,-high,0)
        lo=a+sum(sorted(u)[:h])
        hi=c+sum(sorted(v,reverse=True)[:h])
        assert not b or lo<=hi
        w=124*mix[ix][1]*(L//t)
        prior+=w*base**2
        fresh+=w*max(base,lo,-hi)**2
    big=[x for x in b if x>=20]
    for m in range(1,min(4,len(big))+1):
        for J in combinations(big,m):
            if J in marked:
                t,w,gain=marked[J]
                f=t-sum(max(t-50*x,0) for x in b)
                g=f+sum(sorted(min(50,max(0,t-50*x)) for x in b)[:h])
                w*=36*124*(L//t)
                prior+=w*max(f,0)**2
                fresh+=w*max(g,0)**2*gain//10**9
    return prior,fresh
def audit(row):
    a,z,r,e=map(row.get,('a','z','r','step'))
    assert row['extra']==0 and r==2*(200-2*a)
    marks={tuple(map(int,key.split(','))) if key else ():v for key,v in row['marks'].items() if '>' not in key}
    large={int(k[1:]):v for k,v in row['marks'].items() if '>' in k}
    short={int(k):v for k,v in row['short'].items()}
    def square(b):
        if not b:return (10**12-marks[()])**2
        # Count eligible subsets by increasing cardinality.
        value=0
        for k in range(len(b)+1):
            if sum(b[:max(0,k-1)])>=a:break
            for J in combinations(b,k):
                if sum(J)-max((x for x in J if x<z),default=0)<a:
                    value+=marks.get(tuple(x//e for x in J),0) if k<=4 else large.get(k,0)
        for i,x in enumerate(b):
            if x>=r:break
            rest=b[:i]+b[i+1:]
            if sum(rest)>2*a-2:continue
            # Fix one element in the first block so unordered partitions are counted once.
            sub=[rest[0]]
            for y in rest[1:]:sub += [s+y for s in sub]
            lo=sum(rest)-a
            value+=short.get(x,0)*sum(lo<s<a for s in sub)
        return value**2
    sums=[0]*4
    ct=0
    for n in [0]+list(range(2,200//(200-2*a)+1)):
        for b,h,mask in (bins(n,a) if n else [((),0,0)]):
            ct+=1
            num=square(b)*36*125*10000*S*L*10**14
            if not num:continue
            v0,v1,w=measures(b,h,a,mask)
            k0,k1=kernels(b,h)
            for i,(v,k) in enumerate(((v0,k0),(v1,k0),(v0,k1),(v1,k1))):
                sums[i]+=-((-v*num)//(w*k))
    upper=[-(-x//10**20) for x in sums]
    print('A',a,'cells',ct,'old / volume / kernel / both (1e-18)',upper,'seconds',round(time.monotonic()-st,1),flush=True)
    assert (ct,upper[0])=={90:(21963,1039061422299779527),93:(168233,1338579640035673761)}[a]
    return upper[-1]

# Part II. Certificates used in the last implication.
T=10**18
def ceil(x):
    return -(-x.numerator//x.denominator)
def sqrt_bound(x):
    from math import isqrt
    m=10**26
    return Q(1+isqrt(x.numerator*m*m//x.denominator),m)

def patterns():
    primes=[2,3,5,7,11,13,17,19,23,29,31]
    H=(0,2,6,8,12,18,20,26,30,32,36,42,48,50,56,62,68,72,78,86,90,96,98,102,110,116,120,128,132,138,140,146,152,156)
    assert len(H)==len(set(H))==34 and max(H)-min(H)==156
    for p,r in zip(primes,[1,1,4,3,5,1,7,9,11,5,7]):
        assert all(y%p!=r for y in H)
    # Normalize the smallest position to zero and rule out smaller widths.
    for width,count in [(156,35),(154,34)]:
        states=[set(range(0,width+1,2))]
        for p in primes[1:6]:
            states=[s for a in states for r in range(1,p)
                    if len(s:={x for x in a if x%p!=r})>=count]
        assert not states
    print('Admissibility and width obstructions verified.',flush=True)

def positive(mat):
    # Symmetric fraction-free elimination, testing each leading principal minor.
    assert list(map(list,zip(*mat)))==mat
    old=1
    for i in range(len(mat)):
        a=mat[i][i]
        assert a>0
        h=mat[i]
        for j in range(i+1,len(mat)):
            row=mat[j]
            for k in range(j,len(mat)):
                row[k],rem=divmod(a*row[k]-h[j]*h[k],old)
                assert rem==0
        old=a

def matrices(w):
    P=w['P']
    X=w['X']
    R=w['matrix_den']
    assert (len(P),len(X),R)==(98,48,10**14)
    assert w['exponents'][0]==0 and len(w['exponents'])==48
    V=[row[:] for row in P]
    for i in range(48):
        for j in range(48):
            assert X[i][j]==-X[j][i]
            V[i][48+j]-=X[i][j]
            V[48+j][i]-=X[i][j]
    for i,j,x in [(0,96,R),(48,97,-R)]:
        V[i][i]-=x
        V[j][j]-=x
        V[i][j]+=x
        V[j][i]+=x
    assert all(P[i][-2:]==[0,0] for i in range(96) if i not in (0,48))
    positive([r[:] for r in P])
    positive(V)
    print('Both matrices positive definite. 196 principal minors checked.',flush=True)
    ab=P[96][97]+P[0][97]+P[48][96]
    c=[P[96][96]+2*P[0][96]+ab, -ab, P[97][97]+2*P[48][97]+ab]
    assert c==[4741397767397687,6392829712585109,4867273075863209]
    return [Q(x,R) for x in c]

def recombine(path):
    z=zipfile.ZipFile(path)
    def data(f):return z.read('verify156/'+f)
    def rec(f):return data('recorded/'+f)
    pins=data('SHA256SUMS').decode().splitlines()
    assert len(pins)==612
    for pin in pins:
        digest,file=pin.split('  ',1)
        assert hashlib.sha256(data(file)).hexdigest()==digest
    coeff=matrices(json.loads(data('main/full/witness.json')))
    b,c,bc,sf,su=[Q(int(x),10**11) for x in rec('mask-report.log').split()[-5:]]
    assert (b,c,bc,sf,su)==tuple(Q(x,10**11) for x in (273207,97232,228444,110175,8331))
    Y=Q('0.2866')
    h=Y/3477
    X=3189*h
    prices=json.loads(data('main/full/prices.json'))
    p,q=prices['p'],prices['q']
    assert len(q)==len(p)==3477 and prices['den']==T
    assert min(p[:3189])>=T and max(map(abs,p[3189:]))==0
    assert min(q)==0 and q==sorted(q) and q[3189]==0
    assert max(34*(Y-h*i)*Q(y,T) for i,y in enumerate(q))<Q('1.211')
    assert max(34*(X-h*i)*(Q(y,T)-1) for i,y in enumerate(p[:3189]))<Q('.659')
    assert sum(Q('3.527')**i/factorial(i) for i in range(21))>34
    assert 34*Y*Q('3.527')/33<Q('1.042')
    # Reconstruct max in (16.4). The raw first summand (16.3) is assumed.
    fees=[0]*3189
    weights=json.loads(data('main/full/shares.json'))
    assert q==[0]*3190+[v for v,w in weights]
    for j,(v,w) in enumerate(weights,3191):
        factor=(Q(T,v)-(Q(T,q[j]) if j<3477 else 0))*Q(sum(w),w[-1])
        assert factor>=0
        for start,end,gap in [(6492,6520,618),(6520,6566,1088)]:
            cost=ceil(factor*gap*T/10000)
            for i in range(max(0,start-j),min(3189,end-j)): fees[i]+=cost
    op=ceil(max(34*(X-h*i)*y for i,y in enumerate(fees)))
    assert op==12167617920776337
    if '--quad' in sys.argv:
        w=json.loads(data('main/full/witness.json'))
        for trial in [(12,15,2048),(16,17,2560),(20,20,3072)]:
            quadrature(w,fees,*trial)
    price=ceil(T*(sqrt_bound(Q(133000692806734,T))+sqrt_bound(Q(op,T)*c))**2)
    assert price==135521313791279
    linear=2*(sqrt_bound(34*Y*b*sf)+sqrt_bound(34*X*c*su))
    delta=ceil(T*(linear+Q('1.216')*b+Q('1.466')*c+Q('1.05')*bc))
    sharpen=ceil(T*(linear+Q('1.211')*b+Q('.659')*c+Q('1.042')*bc))
    ordinary=ceil(T*sum(a*x for a,x in zip(coeff,(b,c,bc))))
    assert delta==19679649802718 and ordinary==302887000899400
    print('Restriction loss ceilings (1e-18)',delta,sharpen,flush=True)
    cert=json.loads(rec('certified.json'))
    assert cert['den']==T
    f=cert['intervals']
    base=f['cross'][0]-f['qcost'][1]-f['pinv_cost'][1]
    assert base==955507995706169844
    tails={}
    raw=rec('short.log').decode().splitlines()
    total=int(raw[1].split()[2])
    for line in raw[2:]:
        s=line.split(' ppm')[0].split()
        total+=int(s[-2])
        assert total==int(s[-1])
        tails[int(s[0])]=total
    center=err=Q(0)
    for i in range(256):
        for sub,n in [('low',5),('high',8)]:
            terms=rec(f'result{sub}/h{i}.txt').split()
            assert int(terms[0])==i*2
            vals=[Q.from_float(float(a))*(2 if i else 1) for a in terms[1:n+1]]
            assert min(vals[1:])>=0
            center+=vals[0]
            err+=sum(vals[1:])
        N=i+1
        if N not in (192,256):continue
        d0=f['norm'][1]+ceil(T*(center+Q('1.00001')*err+Q('1e-10')))+tails[N]*10**6
        assert d0==json.loads(rec('combined%d.json'%N))['D0_upper']
        old=base-d0-ordinary-delta-price
        assert old=={192:71394337692673,256:74599018353536}[N]
        print('Frequency count',N,'D0 ceiling',d0,'old margin',old,'all in units 1e-18',flush=True)
        if N==192: main=old
    z.close()
    return main,price,delta-sharpen

# Optional numerical cross-check of (16.3) via Section 12.1.
# These floating-point numbers are NOT rigorous and never enter the proof.
def quadrature(w,fees,order,tilt,cut):
    import numpy as np
    from scipy.fft import fft
    R=np.longdouble
    # Use extended precision where the platform supports it.
    pi=np.arccos(R(-1))
    Y=R(".2866")
    h=Y/3477
    tau=R(".0599995")+R(".0021581")*np.arange(95)
    U=np.reshape(w['u'],(13,95)).T.astype(R)/10**15
    C=np.reshape(w['c'],(13,4)).T.astype(R)/10**15
    def functions(y):
        r=(y-R(".01"))/(y+R(".01"))
        g=R("23.680632001327476")*np.exp(-R("12.950966720631120")*y/2)*(R(".982")/(1+164*y/Y)+R(".018")/(1+R(".1")*y/Y))
        return np.stack([g,g*r,g*(3*r*r-1)/2,g*r*(5*r*r-3)/2],axis=-1)@C
    # One-site transforms with period 2.048. Split at rho and near 0.
    period=R("2.048")
    j,k=np.triu_indices(13)
    def gauss(n):
        x=np.cos(pi*(4*np.arange(n)+3)/(4*n+2))
        for _ in range(8):
            p,q=np.ones_like(x),x
            for i in range(2,n+1):
                p,q=q,((2*i-1)*x*q-(i-1)*p)/i
            g=n*(p-x*q)/(1-x*x)
            x=x-q/g
        return (x+1)/2,1/((1-x*x)*g*g)
    dx=R(".00025")
    freq=np.clongdouble(-2j)*pi*np.arange(cut+1)/period
    beta=np.zeros((len(freq),len(j)),np.clongdouble)
    for x,weight in zip(*gauss(order)):
        u=np.arange(1146)*dx+x*dx
        y=np.r_[u,1146*dx+x*R(".0001")]
        L=functions(y)
        V=L[:,j]*L[:,k]*(weight*(1-np.log(np.maximum(1,y/R(".14825"))))*np.exp(-tilt*y))[:,None]
        beta+=fft(V[:-1],8192,axis=0)[:cut+1]*(dx*np.exp(freq*x*dx))[:,None]
        beta+=np.exp(freq*y[-1])[:,None]*R(".0001")*V[-1]
    spectrum=beta**33
    spectrum[1:]*=2
    # d vanishes outside the last group of shells. Split also at every knot.
    start=next(i for i,v in enumerate(fees) if v)
    edges=np.unique(np.r_[h*np.arange(start,3189),tau[tau>start*h]])
    assert edges[0]>tau[-1]-.14825 and edges[-1]==tau[-1]
    nodes,weights=gauss(order)
    s=(edges[:-1,None]+np.diff(edges)[:,None]*nodes).ravel()
    mass=(np.diff(edges)[:,None]*weights).ravel()
    D=np.asarray(fees,dtype=R)[np.floor(s/h).astype(int)]/T
    V=np.zeros((len(s),13),dtype=R)
    for l in range(94):
        if tau[l+1]<=s[0]:continue
        left=np.maximum(0,tau[l]-s)
        width=np.maximum(0,tau[l+1]-s-left)
        for x,wgt in zip(nodes,weights):
            y=left+width*x
            J=U[l]+((s+y-tau[l])/R(".0021581"))[:,None]*(U[l+1]-U[l])
            V+=functions(y)*J*(width*wgt)[:,None]
    total=0.
    for m in range(0,len(s),256):
        sl=slice(m,m+256)
        y=s[sl]
        W=(np.exp(-y[:,None]*freq)@spectrum).real*(np.exp(tilt*y)/period)[:,None]
        total+=34*np.dot((W*V[sl][:,j]*V[sl][:,k])@np.where(j==k,1,2),mass[sl]*D[sl])
    print('Numerical diagnostic only. GL order / tilt / cutoff',order,tilt,cut,'sum d_l I_l',np.format_float_scientific(total,precision=18),flush=True)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use Python without -O')
    if len(sys.argv)<2:
        raise SystemExit('Usage: python verify_156.py <ancillary-zip> [--quad]')
    rows=setup(sys.argv[1])
    patterns()
    main,price,saved=recombine(sys.argv[1])
    ceilings=list(map(audit,rows))
    assert ceilings==[1035448791442150546,1319381376825145155]
    for y,ref,gap in zip(ceilings,[9782,12307],[618,1088]):
        assert y*10000*1000 <= T*(1000*ref+927*gap)
    print('Improved margin before extra restriction saving (1e-18)',main+price*73//1000)
    print('Final 192-frequency margin floor (1e-18)',main+price*73//1000+saved)
    print('Conditional on the paper’s analytic and other numerical inputs. No new gap record.')
