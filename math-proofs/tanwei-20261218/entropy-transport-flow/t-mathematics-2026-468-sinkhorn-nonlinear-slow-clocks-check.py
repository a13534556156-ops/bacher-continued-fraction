#!/usr/bin/env python3
"""Author replay #468: direct full Sinkhorn steps, independent explicit macroscopic ODEs."""
from math import atanh, exp, fsum, log, tanh


def matrix_flow(X, z0, wants):
    a=list(map(fsum,X))
    b=[fsum(row[j] for row in X) for j in range(len(X[0]))]
    Q=[[row[j]/b[j] for row in X] for j in range(len(b))]
    P=[[v/a[i] for v in row] for i,row in enumerate(X)]
    expz=list(map(exp,z0))
    obs={}
    for step in range(1,max(wants)+1):
        inv=[1/fsum(x*y for x,y in zip(row,expz)) for row in P]
        expz=[1/fsum(x*y for x,y in zip(col,inv)) for col in Q]
        if step in wants:
            obs[step]=list(map(log,expz))
    return obs


def expand(v,m,d):
    return [v+m[1]*d/sum(m),v-m[0]*d/sum(m)]


def balanced_mode(d0,c,t):
    return 2*atanh(tanh(d0/2)*exp(-c*t))


def directed_mode(d0,A,B,M,t):
    y0=exp(d0)
    p=exp(-M*(A+B)*t)*(y0-1)/(A+B*y0)
    return log((1+A*p)/(1-B*p))


def norm(v,w):
    return max(abs(x-y) for x,y in zip(v,w))


def cases_two():
    tests=0
    for directed in (False,True):
        z0=[-1.,2.] if directed else [2.,-1.]
        errors=[]
        for theta in (.035,.018,.009,.0045,.0022,.0011):
            if directed:
                X=[[1-2*theta,2*theta],[theta/3,2-theta/3]]
                m=(1.,2.)
            else:
                X=[[1-theta,theta],[theta,1-theta]]
                m=(1.,1.)
            u=fsum(x*y for x,y in zip(z0,m))/sum(m)
            d0=z0[0]-z0[1]
            wants={round(t/theta):t for t in (.13,.4,.9,1.7)}
            see=matrix_flow(X,z0,wants)
            pair=[]
            for k,path in see.items():
                t=k*theta
                d=directed_mode(d0,2,1/3,1.5,t) if directed else balanced_mode(d0,4,t)
                pair.append(norm(path,expand(u,m,d)))
                tests+=1
            errors.append(max(pair))
        assert errors[-1]<errors[0]/20 and errors[-1]<.009,(directed,errors)
        # Distinguish genuine bounded-amplitude dynamics from its linearization.
        t=.13
        d=directed_mode(d0,2,1/3,1.5,t) if directed else balanced_mode(d0,4,t)
        lin=d0*exp(-3.5*t) if directed else d0*exp(-4*t)
        assert abs(d-lin)>.12
        print("two-block directed =",directed,"last bounded-window error",round(errors[-1],9))
    print("one-scale solution comparisons:",tests)


def multiscale(theta):
    X=[[.5,.5,0,0],[.5,.5,0,0],[0,0,1,0],[0,0,0,1]]
    for i,j,w in ((0,2,theta),(1,2,theta),(0,3,theta**2),(2,3,2*theta**2)):
        X[i][i]-=w
        X[j][j]-=w
        X[i][j]+=w
        X[j][i]+=w
    return X


def cases_four():
    z0=[2.,-1.,-.4,.9]
    a=log((exp(2)+exp(-1))/2)
    b=z0[2]; c=z0[3]
    average=(2*a+b)/3
    absolute_mean=(3*average+c)/4
    assert a-((z0[0]+z0[1])/2)>.8
    tests=0
    errs=[]
    for theta in (.027,.014,.008,.005,.0032):
        first=[round(t/theta) for t in (.2,.45,.83,1.4)]
        mid=round(theta**(-1.5))
        last=[round(t/(theta*theta)) for t in (.12,.32,.6)]
        see=matrix_flow(multiscale(theta),z0,set(first+[mid]+last))
        ee,el=[],[]
        for k in first:
            d=balanced_mode(a-b,6,k*theta)
            u,v=expand(average,(2,1),d)
            ee.append(norm(see[k],[u,u,v,c]))
            tests+=1
        me=norm(see[mid],[average,average,average,c]);tests+=1
        for k in last:
            d=balanced_mode(average-c,8,k*theta*theta)
            u,v=expand(absolute_mean,(3,1),d)
            el.append(norm(see[k],[u,u,u,v]))
            tests+=1
        errs.append((max(ee),me,max(el)))
    assert all(errs[-1][i]<errs[0][i]*.43 for i in (0,2)),errs
    assert errs[-1][1] < .70*errs[0][1],errs
    assert max(errs[-1])<.11,errs
    print("two-scale plateau exact limit:",[round(average,9)]*3+[c])
    print("two-scale final-window errors first/plateau/final:",[round(x,9) for x in errs[-1]])
    print("two-scale full-iteration comparisons:",tests)


def entropy_ledger():
    X=multiscale(.01)
    a=[fsum(x) for x in X]
    b=[fsum(row[j] for row in X) for j in range(4)]
    z=[1.2,1.2,-.6,.8]
    Phi0=fsum(u*log(fsum(x*exp(p) for x,p in zip(row,z))/u) for row,u in zip(X,a)) - fsum(x*y for x,y in zip(b,z))
    maxerr=0.
    total=0.
    for _ in range(800):
        A=[fsum(x*exp(p) for x,p in zip(row,z))/u for row,u in zip(X,a)]
        B=[fsum(X[i][j]*exp(z[j])/A[i] for i in range(4)) for j in range(4)]
        step=[log(x/y) for x,y in zip(b,B)]
        credit=fsum(x*y+y2-x for x,y,y2 in zip(b,step,B))
        actual=fsum(x*(w+y) for x,w,y in zip(b,z,step))-fsum(x*y for x,y in zip(b,z))
        maxerr=max(maxerr,abs(actual-credit))
        assert credit>-1e-13
        total+=credit
        z=[x+y for x,y in zip(z,step)]
    assert total<=Phi0+1e-12 and maxerr<3e-14
    print("800 one-step entropy identities and cumulative bound checked")


if __name__=="__main__":
    cases_two()
    cases_four()
    entropy_ledger()
    print("OK: author replay only, not a formal or independent verification.")
