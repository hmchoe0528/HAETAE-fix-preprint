# Norm of the fixed-point FFT error of ref/src/fft.c and the resulting bound Delta of Lemma 9 (Sec. 6.1).
import numpy as np, math
n=256
w=np.exp(-1j*np.pi*np.arange(256)/256)
rqi=[(int(round(65536*z.real)),int(round(65536*z.imag))) for z in w]
rq=np.array([complex(a,b)/65536 for a,b in rqi])
brv=[int(f"{t:08b}"[::-1],2) for t in range(256)]
# rounding-error propagation: count, per output, sum over butterflies of (max |rounding error| of t) * |gain to output|
# t = mulrnd(a.re,x.re)-mulrnd(a.im,x.im) etc.; a product with an exactly-representable factor (0 or +-65536) is exact.
def terr(k):
    a,b=rqi[k]
    re = (0 if a in (0,65536,-65536) else .5) + (0 if b in (0,65536,-65536) else .5)
    im = (0 if b in (0,65536,-65536) else .5) + (0 if a in (0,65536,-65536) else .5)
    return math.hypot(re,im)*2**-16
# propagate error "weights" (upper bounds on modulus) forward through remaining layers; twiddle modulus <= 1+2^-16.5
G=1+2**-16.5
bound=np.zeros(n)
for r in range(1,9):
    m=1<<r; md2=m>>1
    # error injected at layer r into both outputs of each butterfly, then carried through layers r+1..8
    inj=np.zeros(n)
    for s0 in range(0,n,m):
        for k in range(md2):
            e=s0+k; o=e+md2; te=terr(k<<(8-r+1)); inj[e]+=te; inj[o]+=te
    cur=inj.copy()
    for r2 in range(r+1,9):
        m2=1<<r2; h=m2>>1; nxt=np.zeros(n)
        for s0 in range(0,n,m2):
            for k in range(h):
                e=s0+k; o=e+h; nxt[e]=cur[e]+G*cur[o]; nxt[o]=cur[e]+G*cur[o]
        cur=nxt
    bound+=cur
rho=bound.max()
def fft(x,roots):
    d=np.zeros(n,dtype=complex)
    for i in range(n): d[brv[i]]=x[i]*roots[i]
    for r in range(1,9):
        m=1<<r; md2=m>>1
        for s0 in range(0,n,m):
            for k in range(md2):
                e=s0+k; o=e+md2; t=roots[k<<(8-r+1)]*d[o]; u=d[e]; d[e]=u+t; d[o]=u-t
    return d
L=np.zeros((n,n),dtype=complex)
for i in range(n):
    e=np.zeros(n); e[i]=1; L[:,i]=fft(e,rq)-fft(e,w)
Linf=np.abs(L).sum(axis=1).max()
print(f"||L||_inf = 2^{math.log2(Linf):.2f};  rounding per output (exact count) = {rho:.5f} = 2^{math.log2(rho):.2f}")
P={'II':(58,48.858,3,2,2),'III':(80,57.707,5,3,2),'V':(128,55.13,6,4,1)}
for m,(tau,g,M,K,c2) in P.items():
    E1=Linf*1+rho; E2=Linf*c2+rho
    Es2=M*E1**2+K*E2**2; Es=math.sqrt(Es2)
    thr=g*g*n
    # Delta res <= sum_j fac_j*Delta a_j, sum fac = n;  Delta a_j <= 2 sqrt(a_j) Es + Es2 + (M+K) 2^-16
    # sum fac sqrt(a_j) <= sqrt(n) sqrt(sum fac a_j) <= sqrt(n*(thr+Delta))   (fixed point iterate)
    D=0
    for _ in range(50): D=2*Es*math.sqrt(n*(thr+D)) + n*(Es2+(M+K)*2**-16) + n*2**-7 + 0.5
    print(f"{m}: Es={Es:.4f}  |Delta res| <= {D:.1f}")
