import json,itertools
exec(open('dim8.py').read().split("names={")[0])   # reuse helpers (rank, table, bil, span, tensor_test, forms)
def gl(n):
    return [rows for rows in itertools.product(range(1,1<<n),repeat=n) if rank(rows,n)==n]
GL4=gl(4)
def canon(T):
    # canonical key: over all V-bases, the W-subspace-independent normal form:
    # encode table as 10 vectors in W; apply the W change that makes the list lexicographically minimal (row-reduce the 10x3 matrix)
    best=None
    for g in GL4:
        raw=[bil(T,g[i],g[j]) for i in range(4) for j in range(i,4)]
        # canonical W coordinates: reduced column echelon of the 10x3 bit matrix = invariant of the column space
        cols=[sum(((raw[r]>>k)&1)<<r for r in range(10)) for k in range(3)]
        # reduced echelon basis of span(cols) in F_2^10
        basis=[]
        for c in cols:
            for b in basis: c=min(c,c^b)
            if c: basis.append(c); basis.sort(reverse=True)
        # fully reduce
        for i in range(len(basis)):
            for j in range(len(basis)):
                if i!=j and basis[j]^basis[i]<basis[j]: basis[j]^=basis[i]
        key=tuple(sorted(basis))
        if best is None or key<best: best=key
    return best
C={lv:canon(table(lv)) for lv in (4481,27673,11321,25409,2071,4087,4415)}
cls={}
for lv,k in C.items(): cls.setdefault(k,[]).append(lv)
print('isomorphism classes in the dimension-8 group:',list(cls.values()))
