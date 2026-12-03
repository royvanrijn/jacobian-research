"""Audit ordinary-layer doubled differences under arbitrary deleted sites."""

from collections import Counter

P = 257
MODULUS = P**2
DELETION_LEVELS = (0, 4, 8, 12, 16, 20, 24, 32, 40, 48, 51)
EXPECTED_LIFTS = (23, 21, 18, 15, 12, 9, 6, 4, 3, 2, 2)


def main():
    # w_j = P_j(0) mod p^2 and slope_j = P'_j(0) mod p,
    # for P_j(X)=(X+1)...(X+j). Include the empty choice as
    # a separate vertex whose weight and slope are both zero.
    weights, slopes = [1], [0]
    for j in range(1, P):
        slopes.append((weights[-1] + j * slopes[-1]) % P)
        weights.append(j * weights[-1] % MODULUS)
    weights.append(0)
    slopes.append(0)
    multiplicities = Counter(value % P for value in weights)

    edges = [[] for _ in range(P)]
    for i, wi in enumerate(weights):
        for j, wj in enumerate(weights):
            difference = (wi - wj) % MODULUS
            d = difference % P
            if d:
                edges[d].append((difference // P, (slopes[i] - slopes[j]) % P))

    min_matching = P
    min_uncolored_matching = P
    min_lifts = [P] * len(DELETION_LEVELS)
    tested = 0
    for d in range(1, P):
        # The coarse classes form a p-cycle with step d.
        # Pair consecutive classes in alternating disjoint
        # pairs and take a maximum matching within each
        # complete bipartite pair of classes.
        matching = max(
            sum(min(multiplicities[(x + 2 * t * d) % P],
                    multiplicities[(x + (2 * t + 1) * d) % P])
                for t in range((P - 1) // 2))
            for x in range(P)
        )
        min_matching = min(min_matching, matching)
        degree = max(
            multiplicities[(x - d) % P] + multiplicities[(x + d) % P]
            for x in multiplicities
        )
        assert degree <= 10
        for u in range(P):
            colors = Counter((c + u * slope) % P for c, slope in edges[d])
            dominant = max(colors.values())
            min_uncolored_matching = min(min_uncolored_matching, matching - dominant)
            for i, deletions in enumerate(DELETION_LEVELS):
                survivors = max(matching - deletions, len(edges[d]) - degree * deletions)
                min_lifts[i] = min(min_lifts[i], (survivors + dominant - 1) // dominant)
            tested += 1

    assert tested == P * (P - 1)
    assert min_matching == 60
    assert min_uncolored_matching == 52
    assert tuple(min_lifts) == EXPECTED_LIFTS
    print(f"Checked {tested:,} nonzero differences and boundary-parameter pairs.")
    print("The minimum matching size is 60.")
    print("After removing any one high color, at least 52 matching edges survive.")
    print(list(zip(DELETION_LEVELS, min_lifts)))


if __name__ == "__main__":
    main()
