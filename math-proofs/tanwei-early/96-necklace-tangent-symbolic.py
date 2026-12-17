# Polynomial identity audit (optional), 探微.
import sympy as s
l,r=s.symbols('lambda r')
S=1+r
L=r/2
o=s.Matrix([1,1]);e=s.Matrix([1,0]);F=s.Matrix([[0,1],[1,0]])
T=s.Matrix([25,3])/16
N=(S*e-T/2)/r
A=S**2*(2-r)/4
B=S**2*r/4
AB=s.Matrix([A,B])
Tm=S*(l*T+(1-l)*o)
Tn=S*r*(2*l*N+(1-l)*o)
d=Tm+Tn-2*AB-L*S*o
a=((1-L)*s.eye(2)+L*F).inv()*(Tm-AB-L*d)
b=d-a
def check(x):
  for y in s.Matrix(x):
    assert s.simplify(y)==0,y
check([a[0]+a[1]+b[0]+b[1]-S])
check(a+L*(b+F*a)+AB-Tm)
check(b+L*(a+F*b)+AB-Tn)
check([2*A+2*L*(A+B)-S*S,2*B+2*L*(A+B)-r*S*S])
check([A.subs(r,s.Rational(1,4))-s.Rational(175,256),B.subs(r,s.Rational(1,4))-s.Rational(25,256)])
old={r:s.Rational(1,4),l:1}
print('a,b,N at lambda=1:',[*a.subs(old),*b.subs(old),*N.subs(old)])
check(a.subs(old)-(s.Matrix([551,25])/768+s.Matrix([1,0])/2))
check(b.subs(old)-(s.Matrix([-89,-295])/768+s.Matrix([1,0])/2))
check(N.subs(old)-s.Matrix([15,-3])/8)
h,k=s.symbols('h k')
p=s.Matrix([h,k])
mu=s.symbols('mu')
f=A+a.dot(p)
g=B+b.dot(p)
def reverse(f):
    return f.subs({h:k,k:h},simultaneous=True)
X=[1,L+h,0,L+k]
U=[f,g,reverse(g),reverse(f)]
for j,(t,vec) in enumerate([(S*S,Tm),(r*S*S,Tn)]):
   x=[X[(j+(-1)**j*i)%4] for i in range(4)]
   u=[U[((-1)**j*i)%4] for i in range(4)]
   z={h:0,k:0}
   ans=sum(x[i]*s.sympify(u[-i]).subs(z)+s.sympify(x[-i]).subs(z)*u[i] for i in range(4))
   check([ans-t-vec.dot(p)])
print('Exact checks passed.')
