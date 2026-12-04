"""Independent high-precision cylindrical flux-divergence reference.

Second-order Decimal jets differentiate the prescribed primitives. The reference
forms full conservative fluxes/stresses and radius-weighted divergences, unlike
the production MMS evaluator's expanded material/viscous-divergence identities.
No production numerical kernel is called.
"""
from decimal import Decimal,localcontext

PI=Decimal('3.141592653589793238462643383279502884197169399375105820974944592307816406286208998628034825342117')
D=lambda value:value if isinstance(value,Decimal) else Decimal(str(value))


def sincos(value):
    value=D(value)
    while value>PI:value-=2*PI
    while value<-PI:value+=2*PI
    sine=value;cosine=Decimal(1);st=value;ct=Decimal(1)
    for n in range(1,160):
        st*=-value*value/D((2*n)*(2*n+1));ct*=-value*value/D((2*n-1)*(2*n))
        sine+=st;cosine+=ct
        if abs(st)+abs(ct)<Decimal('1e-100'):break
    return sine,cosine


class Jet:
    def __init__(self,value,gradient=None,hessian=None):
        self.v=D(value);self.g=list(map(D,gradient)) if gradient is not None else [D(0),D(0)]
        self.h=[[D(x) for x in row] for row in hessian] if hessian is not None else [[D(0),D(0)],[D(0),D(0)]]
    @staticmethod
    def cast(value):return value if isinstance(value,Jet) else Jet(value)
    def __add__(self,other):
        b=self.cast(other)
        return Jet(self.v+b.v,[self.g[i]+b.g[i] for i in range(2)],[[self.h[i][j]+b.h[i][j] for j in range(2)] for i in range(2)])
    __radd__=__add__
    def __neg__(self):return self*-1
    def __sub__(self,other):return self+-self.cast(other)
    def __rsub__(self,other):return self.cast(other)+-self
    def __mul__(self,other):
        b=self.cast(other)
        return Jet(self.v*b.v,[self.g[i]*b.v+self.v*b.g[i] for i in range(2)],[[self.h[i][j]*b.v+self.g[i]*b.g[j]+self.g[j]*b.g[i]+self.v*b.h[i][j] for j in range(2)] for i in range(2)])
    __rmul__=__mul__
    def inverse(self):
        return Jet(1/self.v,[-g/self.v**2 for g in self.g],[[2*self.g[i]*self.g[j]/self.v**3-self.h[i][j]/self.v**2 for j in range(2)] for i in range(2)])
    def __truediv__(self,other):return self*self.cast(other).inverse()
    def __rtruediv__(self,other):return self.cast(other)*self.inverse()
    def derivative(self,i):return Jet(self.g[i],self.h[i])
    def sin(self):
        s,c=sincos(self.v)
        return Jet(s,[c*g for g in self.g],[[c*self.h[i][j]-s*self.g[i]*self.g[j] for j in range(2)] for i in range(2)])
    def cos(self):
        s,c=sincos(self.v)
        return Jet(c,[-s*g for g in self.g],[[ -s*self.h[i][j]-c*self.g[i]*self.g[j] for j in range(2)] for i in range(2)])


def reference(z_value,r_value,mu_value='.01',Pr_value='.72'):
    with localcontext() as context:
        context.prec=90
        z=Jet(z_value,[1,0]);r=Jet(r_value,[0,1]);mu=D(mu_value);kappa=mu*D('3.5')/D(Pr_value)
        C=(PI*r).cos();c=(2*PI*z).cos();s=(2*PI*z).sin()
        rho=1+D('.1')*C*c
        u=D('.3')*(1+D('.2')*C*c)
        v=D('.07')*r*C*s
        p=1/D('1.4')+D('.05')*C*s
        T=p/rho;E=p/D('.4')+rho*(u*u+v*v)/2
        beta=v/r if r.v!=0 else Jet(v.g[1],[v.h[1][0],0])
        divergence=u.derivative(0)+v.derivative(1)+beta
        zz=mu*(2*u.derivative(0)-D(2)/3*divergence)
        rr=mu*(2*v.derivative(1)-D(2)/3*divergence)
        tt=mu*(2*beta-D(2)/3*divergence)
        zr=mu*(u.derivative(1)+v.derivative(0))
        flux_z=[rho*u,rho*u*u+p-zz,rho*u*v-zr,(E+p)*u-u*zz-v*zr-kappa*T.derivative(0)]
        flux_r=[rho*v,rho*u*v-zr,rho*v*v+p-rr,(E+p)*v-u*zr-v*rr-kappa*T.derivative(1)]
        forcing=[]
        for equation in range(4):
            if r.v==0:
                value=D(0) if equation==2 else flux_z[equation].g[0]+2*flux_r[equation].g[1]
            else:
                value=flux_z[equation].g[0]+(r*flux_r[equation]).g[1]/r.v
                if equation==2:value-=(p-tt).v/r.v
            forcing.append(value)
        return {'state':[float(q.v) for q in [rho,rho*u,rho*v,E]],'forcing':[float(q) for q in forcing],
                'inviscid_geometric_mass':float(-rho.v*beta.v),'hoop_stress':float(tt.v)}
