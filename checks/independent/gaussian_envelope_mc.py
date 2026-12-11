import numpy as np
rng=np.random.default_rng(20261211)
for m in (2,8,32):
    tot=0.0;tot2=0.0;N=0
    for _ in range(20):
        G=rng.standard_normal((200000,m))
        S=np.cumsum(G,axis=1)/np.arange(1,m+1)
        M=S.max(axis=1); tot+=M.sum(); tot2+=(M*M).sum(); N+=M.size
    mu=tot/N; sd=np.sqrt(tot2/N-mu*mu)
    print(m, round(mu,4), "+-", round(2*sd/np.sqrt(N),4))
print("exact m=2:", 1/(2*np.sqrt(np.pi)))
