"""Finite witnesses for KEMPE_PARITY.md. CPython 3.12.3, run without -O."""
from collections import Counter
from itertools import combinations, product

import check_kempe_cuts as cuts
import check_kempe_span as span


def connected(adj, mask):
    return len(list(cuts.components(adj, mask))) == 1


def trials(adj, orbit):
    """First bit, other end of the bad edge, third vertex of the chosen face."""
    assert adj[0] == 62
    for m in sorted(span.generators(orbit)):
        for x in (m, m+1):
            same = (x if x & 1 else ~x) & adj[0]
            if any(adj[v] & same for v in cuts.vertices(same)):
                continue
            assert same.bit_count() == 2 and next(cuts.complete(adj, x), None) is None
            for v in cuts.vertices(same):
                # Deleting just this edge makes the equal-bit graph bipartite.
                tmp = adj.copy()
                tmp[0] ^= 1 << v
                tmp[v] ^= 1
                assert next(cuts.complete(tmp, x), None) is not None
                for t in cuts.vertices(adj[v] & adj[0]):
                    yield x, v, t


def check_repairs(n, pairs):
    if n in (237, 307):
        adj, orbit, _ = span.modified_disk(n == 307)
    else:
        adj, seed = span.fixture(n)
        orbit = cuts.kempe(adj, seed)
    all_bits = (1 << n)-1
    targets = set()
    for x, y in pairs:
        assert 0 < x <= all_bits and 0 < y <= all_bits
        assert all(((x >> i ^ x >> j) | (y >> i ^ y >> j)) & 1
                   for i in range(n) for j in cuts.vertices(adj[i]))
        if n == 81:
            # The entire palette on the old disk has Righi's prescribed pattern.
            word = [(x >> i & 1) + 2*(y >> i & 1) for i in range(n)]
            p, q, v, h, u = (word[i] for i in (10, 9, 31, 17, 15))
            assert len({p, q, v, h}) == 4 and u in (v, h)
            assert [word[i] for i in (18, 20, 24, 35, 37)] == [v, q, p, p, v]
        for z in (x, y, x ^ y):
            if n == 307 and len({z >> i & 1 for i in (302, 301, 305)}) == 1:
                continue
            targets.add(z)
    total = 0
    for x, v, t in trials(adj, orbit):
        found = set()
        for z in targets:
            d = x ^ z
            if (d ^ (d >> v)) & 1 and connected(adj, d) and connected(adj, d ^ all_bits):
                found.add((d ^ (d >> t)) & 1)
            if len(found) == 2:
                break
        assert found == {0, 1}
        total += 2
    assert total == (616 if n == 99 else 160)
    print(n, len(pairs), 'full colourings certify', total, 'prescribed turns')


def check_contacts():
    # Difference of two bits obeying the disk rules at 81+6k. Include
    # differences that are constant on a face or on the whole disk.
    for arc, names in [('VQP', 'ijk'), ('Q', 'i')]:
        sites = 'up' + names + 'wmnq'
        outer = 'P' + arc + 'VPVQ'
        rim = list(zip(sites, sites[1:] + 'u'))
        old = rim + [('p', 'q')] + [('h', a) for a in sites[1:]]
        new = rim + list(zip('qABCD', 'ABCDp')) + list(map(tuple, ['uA', 'uD', 'wB', 'wC']))
        for centre, fan in [('T', 'uABCD'), ('L', 'qABwmn'),
                            ('R', sites[1:sites.index('w')+1] + 'CD')]:
            new += [(centre, a) for a in fan]

        def contacts(edges, labels):
            ids = {v: i for i, v in enumerate(labels)}
            adj = cuts.graph(len(ids), [sorted((ids[a], ids[b])) for a, b in edges])
            out = set()
            for bit in (0, 1):
                mask = sum(1 << ids[v] for v in labels if labels[v] == bit)
                for comp in cuts.components(adj, mask):
                    touch = ''.join(v for v in sites if comp >> ids[v] & 1)
                    assert touch
                    out.add(touch)
            return out

        for p, q, v, u in product(range(2), repeat=4):
            h = p ^ q ^ v
            labels = dict(zip('PQV', (p, q, v)))
            word = dict(zip(sites, [u] + [labels[t] for t in outer], strict=True))
            assert contacts(old, dict(word, h=h)) == contacts(
                new, dict(word, A=p, B=q, C=p, D=q, T=u ^ p ^ q, L=h, R=h))


def check_tilley():
    # Tilley's Figure 2 with the horizontal edge 01 restored. Entries 0
    # and 1 are the dual endpoints of that edge.
    faces = [(0, 1, 2), (0, 1, 3), (0, 2, 4), (2, 4, 5), (1, 2, 5),
             (0, 4, 6), (4, 6, 10), (4, 5, 10), (5, 7, 10), (1, 5, 7),
             (6, 10, 11), (7, 10, 11), (6, 8, 11), (8, 9, 11), (7, 9, 11),
             (0, 6, 8), (1, 7, 9), (0, 3, 8), (3, 8, 9), (1, 3, 9)]
    edges = {(i, j) for i, j in combinations(range(20), 2)
             if len(set(faces[i]) & set(faces[j])) == 2}
    assert len(edges) == 30 and (0, 1) in edges
    adj = cuts.graph(20, edges)
    assert all(m.bit_count() == 3 for m in adj)

    def matchings(rem):
        if not rem:
            yield set()
            return
        i = next(cuts.vertices(rem))
        for j in cuts.vertices(adj[i] & rem):
            for m in matchings(rem ^ (1 << i) ^ (1 << j)):
                yield m | {(i, j)}

    top = (1 << 20)-1
    good, starts = [], []
    for m in matchings(top):
        f = cuts.graph(20, edges - m)
        odd = [part for part in cuts.components(f, top) if part.bit_count() % 2]
        if not odd:
            good.append(m)
        elif (0, 1) in m and len(odd) == 2 and all((c & 3).bit_count() == 1 for c in odd):
            starts.append(m)
    assert len(starts) == 4

    def phases(edges_to_alternate):
        a = cuts.graph(20, edges_to_alternate)
        # Dummy first bit zero. complete fixes the sign at vertex 1.
        return set(cuts.complete(a, 0))

    valid = set().union(*(phases(edges - m) for m in good))
    assert len(valid) == 24
    for m in starts:
        f = edges - m
        signs = phases({(i, j) for i, j in f if i > 1} | {(0, 1)})
        assert len(signs) == 4 and signs.isdisjoint(valid)
        assert min(min(d, 20-d) for x in signs for y in valid
                   for d in [(x ^ y).bit_count()]) == 4
        for end in (0, 1):
            for j in cuts.vertices(adj[end] & ~3):
                assert any((end, j) in q and connected(
                    cuts.graph(20, m ^ q), sum(1 << v for v in {i for e in m ^ q for i in e}))
                    for q in good)
    print('Tilley', len(starts), 'starts, no alternating sign choice, both turns repairable')


# Bit i is vertex i. Any of the three projections of a verified pair can
# be used. The four-colourings are data, with no solver needed for replay.
WITNESSES = {
    67: [
        (0x6335ad91932d54ae5,
         0x4a8d3644b64b25dac),
        (0x564566449e49b2e95,
         0x7335ad951b2d544e1),
        (0x2570cad1a5666ab55,
         0x7335ac95330d585e1),
        (0x6335ad91932d46ae5,
         0x4a8d3644b64b34dac),
        (0x5a8f352e532d45ea9,
         0x5645664add49aaa95),
        (0x72656644b64b34da5,
         0x5715aa95256672751),
    ],
    81: [
        (0x1294e4daa68b2d8d46a74,
         0x159acab63a61b13b126d1),
        (0x706354c8cee9cb645d2c,
         0x1594e4daa69a4ec5d0b85),
        (0x1295358aa31d4363b4aac,
         0x159b19666674d65991709),
        (0x1592d1548ce6b8b655569,
         0x1606358e2a6d953b07e3c),
        (0x129b1b262a74d273956a9,
         0x158e2eaab3194749b2a95),
        (0x1294e4daa68b2d8d52a74,
         0x159acab63a61b13b146d1),
        (0x70e2e6c8cea9cb645da5,
         0x159b35662a74d6d391709),
    ],
    87: [
        (0x1a94a726d534596c6a6a74,
         0x1538717364e754e5b34ca5),
        (0x153831aa646774e5b25d2c,
         0x1aaca726d534d2762f0b85),
        (0x7a94a9ac5518ea1b1d4aac,
         0x75387167662b4ca9d05da5),
        (0x15ac968aa46735c5b35569,
         0x1a1ca726d534596c6b2b55),
        (0xf94d8d93153a6939d56a9,
         0x7aac71755598ca3a4d2a95),
        (0x1a94a726d534596c6b2a74,
         0x1538717364e754e5b26ca5),
        (0x15387173646754e5b25da5,
         0x1a94a8d85534f2532f4aac),
    ],
    99: [
        (0x3a16c706354c8cee9cb645d2c,
         0x39635594e4daa69a4ec5d0b85),
        (0x39635294e4daa68b2d8d46a74,
         0x3a16c70e2e6c9cea9cb654ca5),
        (0x3a939592d1548ce6b8b655569,
         0x39634394e4daa68b2ac5d0bc5),
        (0x3f0d29b1b262a74d27385ea9,
         0x469ca715358c996d953a2f43c),
        (0x45e13594e4daa68b2d8d4ab55,
         0x4694b29aca760e63b13b185e1),
        (0x46939592d1548ce6b8b64d569,
         0x45634394e4daa68b2d8d4ab55),
        (0x39635294e4daa68b2ac5d4ae5,
         0x3a17870e2eac9cea9e5986cb4),
        (0x39635294e4daa68b2d8d52a74,
         0x3a92c70e2e6c9cea9cb646ca5),
        (0x3a1ec70e2eac9969953a34cb4,
         0x396b5594e4dab3192d8c66a55),
        (0x396b5295358aa31d4363b4aac,
         0x3a1ed59b1964c574d53a25d29),
        (0x39635294e4daa68b2d8d52a74,
         0x3a17959aca749ce2b8b6544e1),
        (0x39635294e4daa68b2ac5d4ae5,
         0x3a93870e2eac9cea9e5986cb4),
        (0x396c7295358aa31d4363b4aac,
         0x3a9cb59b1964c574d53a25d29),
        (0x3a1ea70e2eac9969953a34cb4,
         0x396a7594e4dab3192d8c66a55),
    ],
    137: [
        (0x1a2ab456d74a2cb4dd1649b35364d3e22d5,
         0x10fbc1706183bed866477d01ba3ef8037bc),
        (0xaaad552d14bae94557649f15324d3e22f4,
         0x1e007f0fb8f9820f33f104fcc9920bf9461),
        (0xd915b2b69a5925b66c9345da8ba2be1569,
         0x1a936564a68bb2e8aa5575a2aa5ae80f5ac),
        (0x16926d45aeaaa2abaa9545ae8ad2cbe84e5,
         0x1d117a2f6ba51078eec8307da0f823e7149),
        (0x14b2e95528baae8b22b74d2c9a96d81b6b4,
         0x1e0cbc17b7d20c1c7f2608bad17413f3251),
        (0x1a517526b6c9926cbb5134b2e95a2be1569,
         0x12eb6454ebc12cb4d7c249a59374d3e22d5),
        (0x1a517526b6c9926cbb41b682ed5b2c1dd29,
         0x13e3e648e3e322b7574c06d945e107fc845),
        (0x1a2ab456d74a2cb4dd1649b35364d3e22d5,
         0x14bac95169a2ae9b66874d0d9ab6d81b6b4),
        (0x16926d45aeaaa2abaa9545ae8ad2cbe84e5,
         0x1d177a2f0bbd1078e8f8307c20f823e7149),
        (0x16926d45aeaaa2abaa917526aadae80f5a5,
         0x1d177a2e0bbd10f8c8fc11fa207823e7149),
    ],
    142: [
        (0x2a5568bd928be49645d5745915b5d15455ac,
         0x3b23265d4d86ea2e2b4d1cb8ae9452eab569),
        (0x2955aaa4d2ea26d75555155d54b455575569,
         0x365648bb934dc4d876927961d929a59762d5),
        (0x12bb5168ad964d2eaba268baad0db2e0b695,
         0x1153eaa8d16666cb32d34d2cc9e9a49f22f4),
        (0xadd49a1b69b05b6cd9164db35259374d4e5,
         0x9b36760eb868f1e27cc14789f9041fe7149),
        (0x1a99592fa493752689b36c9a256db26496b4,
         0x1f48aa8f557132e99a5167a668a5969ba4e5),
        (0x1b2a2e4f4d15ba28aa5d74a2aab5d28aa5ac,
         0x327f10688f9e0d3eaf8060fbbd0183fcf0c5),
        (0x1742ea9b5165e2c932d36d24c9adb49326b4,
         0x1d9b870265f60b6dbb2209beec4826efb251),
        (0x1556caa2d36d06d976926965d929a59762d5,
         0x1a9b0b23e597032fab836cbaad0db2e0b6b4),
    ],
    237: [
        (0xab6aa4cccf50d5499d89ead3622b25ec964fa49326e9b24c9e9a49f22de,
         0x673339aa5ac946732cb2f29e174faec9a09fc9044fcf241137be9044b8b),
        (0x19a536919cccab3729d59f451f0f8245552f4a2d6a4d6834ae9459745d3c,
         0x1528ad4536592564ad1856464995db26a64e7d707f26faafaa4bab344aa9),
        (0xc8d34d4cc8aaa4d2ab0d2b6f64f04d91d991b65d98b0fc69e56455607b6,
         0x164a999da2931b6a8624662c35a2fc5d02e825d7d7b6519b914afd037553),
        (0x136d4d6994a48c67a6db914d3e0d809c9b3e08a2ee506cf91cd1c1ddf0fc,
         0x15b82bab2569a7353bf4be2ad51a8baaf152f86034303fd17442af555a55),
        (0x13324c3663324a9ad3496ecb23675c192e9dadf48606773479682e2ef169,
         0x1945669b3556efaca9e2b67611745fe1d7c9553744aee854975c19783595),
        (0xad632d1b4998b2522df5149df90787f05fd4023ff7802637e7161f45b11,
         0x137a56bd662b11925b4b2f4b3936ca2ea64ee32607c52f36692934bb2a4b),
        (0x9a726d26ded256ca2dbad34fe0583f4f8c0eafc227a5001fe1e0be81d1e,
         0x1b6db444a699b0cac612d27d123b253c5d1660e7cfe6c06c933bb8982b95),
        (0xc9826cb6e350d98daebad0c19d93f27c5c1f3965ef950d1c8456f64cd21,
         0x92d955135536acb58b0824ade1c49a6f242fc2a1ff82aff26d22e96ca95),
        (0x198d9a9cccad50d35b0bbd4276441e9355599bd90391bb81b6d206da86b6,
         0xcb52cca5549a44929d82cbaf5a2d5522bf0bb4c99489ec55e67432e8d93),
        (0x192c4b3269f24ea562c962c2f65d1024d0da9f927097743e27d23c1bf455,
         0xc85669cdb696469a5244e762fc41fa326d8a1e6b3e244be8b0dba5572e1),
        (0x1678b29a63334f6a87624cb6d9934f2a2744c1cf95e25117515a6c8aa5b4,
         0x132d26cb3665944da5149d4bf6564c9b113ed0405d60bbed06527362d4d5),
        (0x12c66661955ab33276933cb693e2f83a097dc1c5dca08e2ce6b6541b8ea1,
         0x1b4acc2b34d659a6a467967d2ee07ff127c0c1ce6aecd858f54785554b0b),
        (0xa56652d4a5b324b282fd2b6df48ba0f456447fe492d5a58478678b1ba65,
         0xccc33966b0d6a9375247dd2fd268264c8fd82d83e95536cab322d974b0b),
        (0x538cc56cb199953962cd11d303f81b0f917aeb4d623f3d9c10ebe03a69e,
         0x166a9965aa54ad36acb44254de1961ecd1e2c41e7c7cd0eeae968ad894d5),
        (0x16534aacd4ed10598766db62fe007abf83cad043c3f013f07d008ddd716e,
         0x1a86d33eb1a4b4ccddb252b92c6ca2c1cba72613f3bb855653b45c9ba4cb),
        (0x1333656cae958ed3854b752ae49b258bb5123d7a0db0c249555b744ac59a,
         0x1549b3553266db98a613534da564ba8bc1fa508f0c966d7f0011f9d1f0cb),
        (0x1b2cdb55920d65a6655d6342e8c9a4cd9c9a4c6fb71348ab6ca1f2aaa6aa,
         0xd756dcb496b316ca36b2ed429349a6ce8c8ffe026d2ed20c0bf5c288d29),
        (0x1a6752bab1d31932c2eb9f4d8bb269762274b24b83cd02382e9432769689,
         0x1332cb2e6a9973599ae0d2bb49ddb826c8999fdc02873716418e1ee89d25),
        (0x1987ad4b59735498769b2602c7f83f8365e25fea00739a2f46fa640fcd15,
         0x12aa36d6cb258ecb2c104949f1f2aec89dd80aedd5db019f64c65f2bb461),
        (0x166869a934aa53488d0dadd68b45e0ba592ad5165504fea8b2bb1ab82aac,
         0x1b4da4c5aa26a6d25615d943c2fb68b8b9549afa4d05136d28b5d15835a5),
        (0x137269aecb0d736599cb6d862c1d3436e056b71aa78c3337f01a3e8ae0de,
         0xad7cd64aea4e6cd32d042c3513f9268ecc85d7e0ccd86f626507162f595),
        (0x1367a6436b34d556969ad1d544cf8680fc1e8aba6e03f22ec38f38b13a76,
         0x5b534d6d95970cc5ab49ebcbe8a0d1726373a29bb792184aaa49a1bb4d3),
        (0x133a56332b0971668d34ba557e70555d049e29332f2dcfe0a1869c1ba4c5,
         0xa9664ad4a6da4d25ae4d303fe8829f78354a66e9fac0b67492936abaa53),
        (0x65a6dac9caad39272c96f43c03e4de0f64d0cb6448daf4571628f9be85e,
         0xa9624c24d59994929edbd397e2a055f6456b822df389a9176865ea89d0b),
        (0x19ac33c29da4cdaa67d59184be1e0ba2f6423a7c9b571547dcf445564595,
         0x15299653330d6a995d3043493f01478f060fdca8a7d721b7aab41a3ab4e9),
        (0x1965563e634a71947be09d8be9178e1e645eda03e2c766a50ba9b0d172e9,
         0xa5732aab1e6e4b352ebcaa2d7164fc37665621329f894aafcc382fa8695),
        (0x192556b2b58a6acd5be09d9a8915fa26e6c2eb1f39d124d53f25917d157c,
         0xa56642b23135b6b290bd1463236587aaa7d831e9f89507fc70e3fe01f15),
        (0x12d236cb2166d55a841391d6964934f95d99c1c54dcccf6ec8b55d346b36,
         0x1668939994cca79656e7b76b83ebe1a83f3624c1f0a27a785929c1ed5965),
        (0x125325c2d1f24ba469ebd2a2c991eba6f262b612aabc7460bef083def0e9,
         0x4d9b6966364a497557680d9169b602d960fe681f6d2e6aaa8a7c2aaa595),
        (0xcd39a6d34e664ac7a9436b80be4fa464ee97f33201e8dc49b60c9adf961,
         0xaa633ac9aad5534d6895365127d13e0dd9949ec3e04d87ed36933644b95),
        (0x9354b365149b549226f9cd9c5e4fe8327a372a89153fe2867b611327583,
         0xdad99633324a46d551b4d54ef04c0de2a3e3841ef51158bae1e2f920ea9),
        (0x65acd516649a4cd34f4d2b2fa783be8c9c1fc32063e4ee8882df226e2c5,
         0xccc563daaad719aa6247f04236736693c91a3dd16b0c1edd9226db7c869),
    ],
    307: [
        (0x2baa4d455b2baa49f199d454b4b50f8f8383e3b4ade99512fa493752689b36c9a26d65a689d15,
         0x34b39b4b39b4b39d455b60e661f1da56d2b695e0e09d167e0f981cf0c23ee38308f9df0c037a1),
        (0x1f19d4b4c2abb251f199e0e42d44d5d92d23e3abb2e88355f2c92f926896d969a25e5927c94fa,
         0x4b4c660e6634abccb4d2aba9460e25a951557660e15aa9f03657613eb9b030fbeec4826efb253),
        (0x34b3d544dae0e661f1bd60e62d44da5b838a89abb02ff5160ae9a1d36cd2c92db3435d344d585,
         0x5456b60e4634b2d5456bb4b39b4af2695133e39f1f6aa81f83d7050ebd8798386606fbe018e93),
        (0x3a269516569b2dc34a6968adae5b0bae6cd57634a9117cb24fa6536f81d11af60ce7a648b0f34,
         0x534a565b352f9b564ca3bc3692e9e1e5495695d5403efb2417db13307c9bfac16975b815e45a1),
        (0x1b5b6e8b36544ab696652b569e0e0ba8aafa89af93a49ab8c9bf018efca35c999303d93444ba5,
         0x344dbbc29c9f13d2cb56bc1bab4ade170f496a1b3f9378364ce8d0c7c0e091bd1444ee6478689),
        (0x2bac45066ad1656169a3cb59334574565a4c9a458ba60d91f093dc0c17cd16c4fcdf74526c965,
         0x34b5964d4365b355356564cd650e29614d6a49d35a3751f916592a8f45fb4495d7925917d1d09),
        (0x6969c34b29544daae9993a29c34b5e125a4c97d0662669a5968adc9dd1d46f706f8d64d170eaa,
         0x2ab291f16d4b593cb2cc534c51b2d5bb4d4a0d9b50fc47e0746e937b7920b64d1ce844eed9a61),
        (0x6964552cc29b49634b294b4a2c3d8ba8aab8b41b3de0aa05fd935b641f6ad0f852fec826e957c,
         0x45d23b6569af1bd5069ad459b548aa54f09d25b6949b8e9a6ec45e6aa22df4c1e1f1d117075a9),
        (0x68abacb5a296963b4b2d64cc2abaa5972d2695b4bf911ef8e8f05f89140eaa7224fac36266b29,
         0x43cd3abb643c33ad456b369a91f1e8b19345f21b2d1f05df207d818716e3e4a761f59606ccd83),
        (0x64d92d44caae96d5499b64d431f1f2d52d0781e0eb645541f160afd1601eb94c3df6922ec8ab6,
         0x2db54b4a9c65b3468ab2af9954b4a8b15152ea54542ff4920b65c0df45c0bde8f865e674607a5),
        (0x60e6664b2c969969b6555493babb964a6de8b22bb226f80597c3f21059ea4bf7502f07e06e2ea,
         0x544caaf169acadab656968b52b4acb60b4b594e0e0b9f6c837742bf1f11a98885aef4c15716a9),
        (0x5459b1f139d49962ba653a33caf934b6d13c1c43d02fc3ae0ebc0aa7ea75d951372583a64f2e5,
         0x1f129b4a6d3c32ae0ec6acaaab4add1ebc7a89e8aecf0abb683f6800aee783bd174065f22f54b),
        (0x1f199e4a69af9b52bb655454b34bd6574d456e68ad57c1c83c59a9f3ec113b1644da4d557c4c5,
         0x544dad0ed29b29cb4acce0e662f922c0e9b785c3f3b303e6c4d856f3c3189edd42324bbb236a9),
        (0x5449ae0e661a5abd2cd3969bab4be1e8be487b2aacb6553f16aa2e10f98e023f464c07e65da6c,
         0x1f139544cad16969b6652cb261b2ea46d2fa9161f02fa7d720f95a304b9a9bc1566d60376d4c5),
        (0x34adce0ec6536b4ba3394b54934ae5a8aec785aca31361f726d915b2d091fad448df4c557725a,
         0x1b369d45aae9329acaaa9e19bd44cf8e7c756f968dd92cb26c74dd0c1c0da0e28cd8fa0f51b11),
        (0x344daabb64ba35945c961753534a15b9a5cd17d37191f864cfc5c89f47e08c5d8136c9b2a35b4,
         0x1b5b3cb5a2e966c6964cc59a6d549e16e8b78296d1ec8d17e8a1eb803e6e94259e30739b13b25),
        (0x64d639b4d6c5db6ba2691b2cc174b4bf5289351e16ee46c97022f36328b59864bced64d170e8b,
         0x5064ab459bd34d516933b4b593c255570faa5a55403f36ba1746177dd1199c4f9a6537362c4d1),
        (0x64b299f199549a39b32952da6ba3da5f2d23e3d44fe0141fd13ea9412e2723522e987aab08e9e,
         0x2f9952bad443cc6b4a4c45933e96f07583896a4b529370e0d64ae6ef22a07d667c93175b26b0b),
        (0x64acc52d63c3e64cb5a2c5db6e92e4b14d55f22b7899b6d05b6552cb5f42e21740950edd55a69,
         0x34ca6c9b36e8b299f1396969c45a3269174365bc2f49b930ab07a5987c964b7ee1e1a6caa0f13),
        (0x534c534b2c6969c1b32d43cd564c1d1ad2d6889741e0f81d17931bb974c3dd9d9b025d36c9d1e,
         0x16da69f1692ab295254b549b6adaa9ad5155e2ab557ba7d4517f0056fe62a09b23a183ae8b695),
        (0x4b5a6cb4c664b391a4ca96d33496a9ae6d4a902baa3f175740fd4a2cbaab348db1668f3665591,
         0x60ec2e0e62cb25c34d633a4a99b2dd16bc787a1f17a603afb09b9d20a7ed81a705f4141edf165),
        (0x4b569d499ab4b2c53525554b2bc2ea51a5d69a4b2e0e8b8f89958d9eacc1cdae5132bb2a2e2ea,
         0x554d343ca3e4d96e964c34ad62b71e070f65d3d1639319f1c44daa9c5c7e4d364eb243d37e84b),
        (0x4b4d6ba33c1f1bd174d54b4c3968da2b2cda59548c1fc9f82edd019ed883dc84db273b312e4c9,
         0x2f9b5696552bad4ab6495069ad35cda46d49343c2cac9e1a68b16be320bbf0e674d4ba2e895a5),
        (0x459962f13d4b5b39f12d1b329e1f8ba98382d1d4a806f9341eba62d72f0269783b2b65d134d2e,
         0x52cd34bb645449ab4a694b5632aae960aeca6be8afe26827ee81db8702f9e0c644fb450aab54b),
        (0x43cd51754364cd3cb4b2cb4a3c3db0752d4745c9aa9b706702e9e2b7128060706bbf80c9f2a89,
         0x68a9c43cd534a492ba64af9356975a5f838d2e1b78bd16aa9372766bc16027f7251493e65ca65),
        (0x34a6d2c96b1b329175652d2bcba2f4bb92d3e3e972067a6d8995dc8e4ca25abd03053fb40d5ae,
         0x2bb4469339c9692ad329c59965351652be6575535de49a28dd1e26ae671749d6455d24d9b3565),
        (0x169baaba645352564adc4b5a3e1eb4b66dc696c5825f4be5412f8bbd2aa139570c43c7682aa91,
         0x534d9e0ec2c5cb6b4c96e4cc6b4a22e12685f352d3a7c1db24d998dc5e9ac8d6e83f268aab5a5),
        (0x61e649b2bcd44abcb3395459acb54f8a7c7d141f1c9fcaaa2cb6dc2c0f1d39d8108edc64f84c9,
         0x2ab29d24dacb5929b5a3e0eb6d541a5eaeaa91abb25e2a7513b3533a2c868d35951e05d2ff153),
        (0x5453bb4b2d2da65549abbc2aae92f2566955e3b4ac955e2ecddc8dcd360bbde82227faa04caac,
         0x34b5960e46369593c369169963a765d9458689e0e3261f9989931bdd45d22d3c3d92d87972a65),
        (0x5349d3c33ab4b62b6599e0e52b4b69a95528b2168040e924ff02a5960cd74b3a3a0ebb22ae4de,
         0x1692be8aacd55a6e492b5456b1b2dd1f87a5a6aaac1fc7c8746ea3617c11db4600e3d73647155),
        (0x4b4c664da3d3529cbb254b4d3c9a8b40d2bc3f5493641579d1f8bc88dd2d420fc9f29b28ba4f6,
         0x2f9955249ac5cb2af1b95069ad2d1656be496abc24bc1e9921b319bc88955bf6ce9a5a0f5b265),
        (0x4b4a6e966c545abaab2c43e542ca4f03523d2fcb5d7b26c7c155dc8aecbcc601e3e1c17426595,
         0x1b2cc3a3291f139696692b56d6936aa8f0b5559e0c9bb2d81e5972ca9b436e9a4b892cd8bf14b),
        (0x43d452bb3534b5d2e92d45d23cb48d2b2d496a34caf4526cd54ab6c36741ed46f9a3bc18a0da9,
         0x174d39f1691f139b4db6acb4a9f1da606cdc9950645cc97c2fc19993449aca8c5b6526366d4d3),
        (0x1f1a92c96bd492bbc1aa9f1b95481a23a2bd25e5bac4da2e4df45ee83e0ec6e7c7e30459f716e,
         0x2ba9416cd6bc26d17563b4adc43d0da90fc591b4d117dd488d98bcdb45526abd5965a6aa83b25),
        (0x1b29cd06cae4cc39b6c42cb3acb5d7ccd2aa0dd455f0166fd550ec22efbc1a083a58f92e89574,
         0x2db2564b6c34a5949a56c599661f0da878536a60e05f83fc155f043ef1f430f97f4c2cf8dd851),
        (0x17563c3ec4e96d41693b2b52d34cb2610f4a8ad48c9f06df26c45fe59269f44cd9e1f41e40b83,
         0x3c1baab5a9ba2493a26d17496d161a57a5b3e2bc2dd9ac92ab55465e124a0efe8702377a2e955),
    ],
}


def edge(u, v):
    return tuple(sorted((u, v)))


def face(*vs):
    return tuple(sorted(vs))


def cap():
    a, b, c = range(3), range(3, 6), range(6, 9)
    X, C = (9, 11, 13), (14, 10, 12)
    rim = list(range(9, 15))
    signs = {}
    for s in (-1, 1):
        H = {face(*a): s}
        for i in range(3):
            j = (i+1) % 3
            H[face(a[i], a[j], b[i])] = -s
            H[face(a[i], b[i], c[i])] = -1
            H[face(a[j], b[i], c[j])] = 1
            H[face(X[i], b[i], c[j])] = -1
            H[face(X[i], b[i], c[i])] = 1
            H[face(C[i], X[i], c[i])] = -1
            H[face(C[i], X[i-1], c[i])] = 1
        signs[s] = H
    assert signs[1].keys() == signs[-1].keys() and len(signs[1]) == 22
    triangles = sorted(signs[1])
    links = {}
    for tri in triangles:
        for e in combinations(tri, 2):
            links.setdefault(e, []).append(tri)
    assert {e for e in links if len(links[e]) == 1} == {edge(rim[i-1], rim[i]) for i in range(6)}
    assert all(len(ts) in (1, 2) for ts in links.values())
    assert [sum(v in e for e in links) for v in range(15)] == [5]*6 + [6]*3 + [5, 3]*3
    for s, H in signs.items():
        assert sum(H.values()) == -2*s
        same = {e for e in links if len(links[e]) == 2 and len({H[t] for t in links[e]}) == 1}
        assert same == {edge(a[(i+(s < 0)) % 3], b[i]) for i in range(3)}
        assert [H[links[edge(rim[i], rim[(i+1) % 6])][0]] for i in range(6)] == [1, -1]*3

    colours = [3, 0, 2, 1, 1, 1, 2, 2, 3] + [0, 1]*3
    assert all(colours[u] != colours[v] for u, v in links)
    D = {(0, 3), (1, 2), (4, 8), (5, 8)}
    assert all((u, v) in links and (colours[u] ^ colours[v]) & 1 == 0 for u, v in D)
    masses = Counter()
    for sign, r in product([-1, 1], range(3)):
        def transform(v):
            m, i = divmod(v, 3)
            return 3*m + (sign*i + r - (m == 1 and sign < 0)) % 3
        for J in ({(0, 3), (1, 4), (2, 5)}, D):
            R = {edge(transform(u), transform(v)) for u, v in J}
            assert R <= set(links)
            assert {v for v in range(15) if sum(v in e for e in R) % 2} == set(range(6))
            masses.update(R)
    assert Counter(masses.values()) == {4: 6, 2: 9} and sum(masses.values()) == 42
    print('cap', len(triangles), 'twelfths', Counter(masses.values()))
    return triangles, colours, D


def two_caps():
    F, colour, J = cap()
    def embed(x):
        return 9+x if x < 9 else 18+(x-8) % 6
    def first(x):
        return x if x < 9 else x+9
    triangles = [face(*map(p, t)) for p in (first, embed) for t in F]
    links = {}
    for i, t in enumerate(triangles):
        for e in combinations(t, 2):
            links.setdefault(e, []).append(i)
    assert len(links) == 66 and len(triangles) == 44
    assert all(len(t) == 2 for t in links.values())
    assert [sum(v in e for e in links) for v in range(24)] == ([5]*6+[6]*3)*2+[6]*6
    colours = {first(i): c for i, c in enumerate(colour)}
    colours.update({embed(i): c ^ 1 for i, c in enumerate(colour)})
    assert all(colours[first(i)] == c for i, c in enumerate(colour))
    assert all(colours[u] != colours[v] for u, v in links)
    M = {e for e in links if (colours[e[0]] ^ colours[e[1]]) & 1 == 0}
    assert sorted(i for e in M for i in links[e]) == list(range(44))
    assert {edge(p(i), p(j)) for p in (first, embed) for i, j in J} <= M
    degrees = Counter()
    for k in (3, 4, 5):
        for U in combinations(range(24), k):
            inside = [e for e in combinations(U, 2) if e in links]
            if len(inside) == k and all(sum(v in e for e in inside) == 2 for v in U):
                degrees[k] += 1
                if k == 5:
                    assert any(all(edge(v, w) in links for w in U) for v in range(24))
    assert degrees == {3: 44, 5: 12}
    print('sphere induced cycles', degrees)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    check_contacts()
    check_tilley()
    two_caps()
    assert set(WITNESSES) == set(cuts.DATA) | {237, 307}
    for size, data in WITNESSES.items():
        check_repairs(size, data)
