# Analytic bound for the rescaled Newton inverse square root, and the resulting margins.
# Primitive error P = (1/2 + 2^-29) ULP is derived from fixpoint_mul / fixpoint_square_rnd:
#   round(x0*y0/2^48) (<= 1/2 in units of 2^-28 ULP), exact cross terms, one rounding at 2^28, exact high term.
import math
L2=math.log2
P=0.5+2**-29
def conv(e0,it=6):
    e=e0
    for _ in range(it): e=-(1.5*e*e+0.5*e**3)
    return e
worst6=max(abs(conv(math.sqrt(r)-1)) for r in [0.25+i*0.0001 for i in range(17501)])   # x'/xbar in [1/4,2]
modes={'II':(1536,1.5020,9846.02),'III':(2304,0.5630,18314.98),'V':(2816,0.6880,22343.66)}
N=8192; a=511
ETA_N=2**-73.5      # bound used for all parameter sets
Z=1-4.1e-4         # acceptance probability of a hyperball trial, at least
def run(M,label):
    thr=1/(4*M*(1+2**-20)*2**64)
    print(f"[{label}] |e6|<=2^{L2(worst6):.2f}; threshold 2^{L2(thr):.2f}")
    for m,(d,Xm,B0) in modes.items():
        Xmax=2*Xm; Xmin=Xm/4
        ulps=(1+2**-38)*(P+P*Xmax/2) + P*math.sqrt(Xmax) + 0.5/Xmin + 1.5*(worst6*1.05)**2*2**76
        assert ulps*2**-76<=ETA_N
        K=math.floor(N*B0+math.sqrt(d)/2); S=K/math.sqrt((d+2)/4)   # r'' and r''/||g||, ||g||^2 >= (d+2)/4
        t=2**-77*S+2**-62
        eta=ETA_N+2**-75+2**-76+2**-83                        # Newton, truncated squares, rounded input, constant and halving
        ep=eta/(1-eta)
        c0=2*d*t+2*ep*(d+d*t); c1=2*ep                        # s <= c0 + c1 ||v||_1
        E1sq=K**2*(d/(d+2)+2*d*(d-1)/(math.pi*(d+2)))         # E ||v||_1^2
        smax=c0+c1*math.sqrt(d)*K; dmax=math.expm1(smax)
        Ed2=(1+smax)**2*(c0**2+2*c0*c1*math.sqrt(E1sq)+c1**2*E1sq)/Z
        R1=(a/2)*Ed2*(1+2*dmax)**a/(1-dmax)**2
        print(f"  {m:3s}: Newton bound {ulps:.2f} ULP = 2^{L2(ulps)-76:.2f} <= eta_N = 2^{L2(ETA_N):.1f};  delta_max = 2^{L2(dmax):.1f};  R-1 = 2^{L2(R1):.2f}, margin {L2(thr)-L2(R1):+.2f} bits")
run(6.05,"M=6.05")
