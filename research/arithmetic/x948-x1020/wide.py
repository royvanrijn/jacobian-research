"""Use GMP throughout the upstream plane sieve, including its input coefficients."""

from pathlib import Path

src = Path("src/k3pts.c").read_text()


def patch(a, b):
    global src
    assert src.count(a) == 1, a
    src = src.replace(a, b)


patch("static int64_t S[28];", "static mpz_t S[28];")
for p in ("p", "q"):
    patch(f"modp(S[n], {p})", f"mpz_fdiv_ui(S[n], {p})")
patch("(i128)S[n]", "(i128)mpz_get_si(S[n])")
patch("mpz_mul_si(tmp, tmp, S[n])", "mpz_mul(tmp, tmp, S[n])")
row = next(l for l in src.splitlines() if "S[n++] = v;" in l)
patch(
    row,
    row[: row.index("char *end")] + "mpz_init(S[n]); if(mpz_set_str(S[n],tok,10))return 1; ++n; }",
)
patch("S[n] != 0", "mpz_sgn(S[n]) != 0")
patch("fabsl((long double)S[n])", "fabsl(mpz_get_d(S[n]))")
patch("int use128 = bound < ldexpl(1.0L, 125) && H < (1 << 21);", "int use128 = 0;")
Path("wide.c").write_text(src)
