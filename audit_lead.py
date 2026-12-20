"""Independent direct event calculation in physical elapsed time units."""
import numpy as np
from scipy.optimize import brentq
from scipy.integrate import solve_ivp
def q(x,s):
    return 16.2*(.12*(4.049-1.926*s)+.79*(x+.573))/(1+16.2*.12*.22)
def f(s,z,a=0):
    x,y=z
    I=(-.2932919-.3683*x-.5418*y)/1.486
    H=.34-.24*s
    r=q(x,s)
    adv=(r*(y-x),r*(.36*(-.573)+.64*I-y)) if r>0 else (-r*(-.462-x),-r*(x-y))
    return np.array([.315/.3683*(1.762*(y-x)-35*(.486+.1311*H+a)+adv[0]),
                     .315/.5418*(1.762*(x-y)+1.872*(-.573-y)-35*(-.997+.6961*H)+adv[1])])
def steady(s,l,r):
    def y(x):
        return -f(s,(x,0))[0]/(f(s,(x,1))[0]-f(s,(x,0))[0])
    x=brentq(lambda a:f(s,(a,y(a)))[1], l,r,xtol=1e-14)
    return np.array([x,y(x)])
def run(ff,d,x):
    return solve_ivp(ff,[0,d],x,method='DOP853',rtol=1e-13,atol=2e-15).y[:,-1]
e=steady(1,.1,.5);b=steady(1,-.88,-.5);n=steady(1,-2.3,-1.5)
print('cold + saddle -',e,b,n,[q(x,1) for x,y in [e,b,n]])
hot=run(lambda t,z:f(0,z),.39,run(lambda t,z:f(1-t/.2,z),.2,e))
print('warm plateau',hot,q(hot[0],0))
def endpoint(d,xi=0,dx=0,dy=0):
    return run(lambda t,z:f(t/d,z,4*(t/d)*(1-t/d)*xi),d,hot+[dx,dy])
def graph(y,z):
    g,h=f(1,(z[0],y))
    return [g/h]
sep=solve_ivp(graph,[7,1.5],[-.847],method='DOP853',rtol=1e-13,atol=3e-15,dense_output=True)
def critical(xi=0,dx=0,dy=0):
    def fun(d):
        x,y=endpoint(d,xi,dx,dy)
        return x-sep.sol(y)[0]
    return brentq(fun,.16,.30,xtol=1e-14)
v=[critical(j/1000) for j in range(-5,6)]
print('deciles',v)
assert .2238818119<v[5]<.2238818121
eps=1e-6
for z in np.eye(3):
    print('threshold sensitivity in xi x y order',(critical(*(z*eps))-critical(*(-z*eps)))/(2*eps))
for d in [.2,.22388,.22389,.25]:
    z=run(lambda t,z:f(1,z),10,endpoint(d))
    print('endpoint after 10k years',d,q(z[0],1))
    assert np.linalg.norm((e if d>v[5] else n)-z)<1e-6
