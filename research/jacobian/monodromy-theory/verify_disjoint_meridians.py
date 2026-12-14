"""Finite controls for M1 to M4. Run with SageMath 10.9 and GAP 4.15.1."""

from sage.all import libgap


def eligible_subgroup(group):
    """Elements admitting a disjoint partner must generate the whole group."""
    generators = []
    for cls in libgap.ConjugacyClasses(group):
        x = libgap.Representative(cls)
        support = libgap.MovedPoints(x)
        if not len(support):
            continue
        # The tuple stabilizer fixes each moved point, not just their set.
        fixed = libgap.Stabilizer(group, support, libgap.OnTuples)
        if int(libgap.Size(fixed)) > 1:
            generators.append(x)
    if not generators:
        return libgap.TrivialSubgroup(group)
    return libgap.NormalClosure(group, libgap.Group(generators))


def main():
    if str(libgap.eval("GAPInfo.Version")) != "4.15.1":
        raise RuntimeError("The catalogue indices below use GAP 4.15.1")
    primitive = []
    tested = 0
    for degree in range(2, 17):
        for index in range(1, int(libgap.NrPrimitiveGroups(degree)) + 1):
            group = libgap.PrimitiveGroup(degree, index)
            # M2 already allows full symmetric and alternating images in
            # these degrees. Include S4, S5 and A5 as small controls.
            if degree >= 6 and 2 * int(group.Size()) >= int(libgap.Factorial(degree)):
                continue
            tested += 1
            if eligible_subgroup(group) == group:
                primitive.append((degree, index, int(group.Size())))
    expected = [(4, 2, 24), (5, 5, 120), (8, 3, 1344),
                (16, 11, 322560), (16, 16, 11520), (16, 18, 1920)]
    if primitive != expected:
        raise AssertionError(primitive)
    print("Primitive actions tested", tested, "survivors", primitive)

    # In the degree 12 and 14 sign refinements disjoint pairs exist.
    # Dropping the generation condition would incorrectly retain both.
    partial = []
    tested = 0
    for degree in range(2, 16):
        for index in range(1, int(libgap.NrTransitiveGroups(degree)) + 1):
            group = libgap.TransitiveGroup(degree, index)
            if not libgap.IsAlmostSimpleGroup(group):
                continue
            if 2 * int(group.Size()) >= int(libgap.Factorial(degree)):
                continue
            tested += 1
            subgroup = eligible_subgroup(group)
            if subgroup == group:
                raise AssertionError((degree, index, "unexpected generation"))
            if int(subgroup.Size()) > 1:
                partial.append((degree, index, int(group.Size()), int(subgroup.Size())))
    if tested != 39 or partial != [(12, 183, 720, 360), (14, 46, 5040, 2520)]:
        raise AssertionError((tested, partial))
    print("Proper almost simple actions tested", tested, "nontrivial subgroups", partial)


if __name__ == "__main__":
    main()
