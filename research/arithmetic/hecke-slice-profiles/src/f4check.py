import json,itertools,subprocess,collections
D={r['Level']:r for r in json.load(open('/home/claude/kw/decoded_gf2_lexdesc.json'))}
MUL=[[0,0,0,0],[0,1,2,3],[0,2,3,1],[0,3,1,2]]; INV=[0,1,3,2]
def rank4(G):
    n=len(G); G=[r[:] for r in G]; rk=0
    for c in range(n):
        p=next((i for i in range(rk,n) if G[i][c]),None)
        if p is None: continue
        G[rk],G[p]=G[p],G[rk]; iv=INV[G[rk][c]]; G[rk]=[MUL[iv][x] for x in G[rk]]
        for i in range(n):
            if i!=rk and G[i][c]:
                f=G[i][c]; G[i]=[a^MUL[f][b] for a,b in zip(G[i],G[rk])]
        rk+=1
    return rk
def prof4(M):
    n=len(M); cnt=[0]*(n+1)
    sl=[[[ (M[i][j]>>k)&1 for j in range(n)] for i in range(n)] for k in range(n)]
    for lam in itertools.product(range(4),repeat=n):
        G=[[0]*n for _ in range(n)]
        for k,l in enumerate(lam):
            if l:
                S=sl[k]
                for i in range(n):
                    Gi=G[i];Si=S[i]
                    for j in range(n):
                        if Si[j]: Gi[j]^=l
        cnt[rank4(G)]+=1
    return cnt
def prof2(M):
    n=len(M); s=str(n)+'\n'+'\n'.join(' '.join('%x'%x for x in row) for row in M)+'\n'
    return list(map(int,subprocess.run(['./prof'],input=s,capture_output=True,text=True,check=True).stdout.split()))
# tensor product test: (F2[x,y,z]/m^2) (x) F2[e]/e^2
def tensor(A,B):
    na,nb=len(A),len(B); n=na*nb
    M=[[0]*n for _ in range(n)]
    for i in range(na):
        for a in range(nb):
            for j in range(na):
                for b in range(nb):
                    v=0
                    for k in range(na):
                        if A[i][j]>>k&1:
                            for c in range(nb):
                                if B[a][b]>>c&1: v^=1<<(k*nb+c)
                    M[i*nb+a][j*nb+b]=v
    return M
def sq0(n):
    m=[[0]*n for _ in range(n)]
    for i in range(n): m[0][i]=1<<i; m[i][0]=1<<i
    return m
T=tensor(sq0(4),sq0(2))
print('tensor (431-type) x F2[e]/e^2 over F2:',prof2(T))
for name,lv in (('A',4481),('A2',27673),('B',11321),('C',25409)):
    print(name,lv,'F2',prof2(D[lv]['M']),'F4',prof4(D[lv]['M']))
print('tensor over F4:',prof4(T))
