def support(width, depth, boundary, preceding_pair):
    d, q = 0, width-1
    while q:
        q //= 3
        d += q
    modulus = 3**(d+depth)
    full = (1 << modulus)-1
    bits, weight = 1, 1
    for offset in range(width-2):
        if offset:
            weight = weight*(boundary-width+offset) % modulus
        if weight:
            bits |= ((bits<<weight)|(bits>>(modulus-weight)))&full
    if preceding_pair:
        shift = pow(boundary-width-1,-1,modulus)
        bits |= ((bits<<shift)|(bits>>(modulus-shift)))&full
    return modulus - bits.bit_count()

for N,r,expected in [(90,2,[5,2,6]),
                      (189,3,[23,51,67,891,440,62,23535,8,2])]:
    no_pair = [support(w,r,N,False) for w in range(3,3**r+1)]
    assert all(no_pair)
    defects = [support(w,r,N,True) for w in range(3,3**r+1,3)]
    assert defects == expected
    print(N,"depth",r,"every terminal-pair reservation fails",defects)
