"""Verify the affirmative statement and definitions, without importing a placeholder."""
from hashlib import sha256
from pathlib import Path
import re
from urllib.request import urlopen

HERE = Path(__file__).resolve().parent
REV = "dafc97c41c5b3807281840878d096534769e7876"


def source(rev, path, digest):
    url = f"https://raw.githubusercontent.com/google-deepmind/formal-conjectures/{rev}/{path}"
    with urlopen(url, timeout=60) as response:
        data = response.read()
    if sha256(data).hexdigest() != digest:
        raise ValueError(f"Unexpected digest of {url}")
    return data.decode()


def compact(text):
    return "".join(text.split())


def statement(text):
    pred = text.split("def IsCoprimePowerfulAP4", 1)[1].split("\n\n", 1)[0]
    prop = text.split("theorem erdos_937 :", 1)[1].split(":= by", 1)[0].strip()
    return compact(pred), compact(prop.removeprefix("answer(True) ↔"))


def check():
    path = "FormalConjectures/ErdosProblems/937.lean"
    newer = source(REV, path, "3b623ec6b13fc2f1a37196580c043f2b699db0a599c29a5d136a73296d03ae28")
    older = source("v4.33.1", path, "572bf7c996439a7d5d61f446e8604440fbc6c20bc3430935806716dfbeb23c4a")
    full = source("v4.33.1", "FormalConjecturesForMathlib/Data/Nat/Full.lean",
                  "b91b72a3ebd38b686a0b695acd87799fa40053fc447a161e20a12de7f3b43e3f")
    challenge = (HERE / "Erdos937Challenge.lean").read_text()
    if not statement(challenge) == statement(newer) == statement(older):
        raise ValueError("Progression definition or question changed")
    for line in ("def Full (k : ℕ) (n : ℕ) : Prop := ∀ p ∈ n.primeFactors, p^k ∣ n",
                 "abbrev Powerful : ℕ → Prop := (2).Full"):
        if compact(line) not in compact(full):
            raise ValueError(line)
        normalized = line.replace("(k : ℕ) (n : ℕ)", "(k n : ℕ)").replace("(2).Full", "Full 2")
        if compact(normalized) not in compact(challenge):
            raise ValueError(normalized)
    for term in ("a.Coprime (a + 3 * d) ∧", "(a + 2 * d).Powerful ∧"):
        if statement(challenge.replace(term, "")) == statement(newer):
            raise ValueError(f"Missed deletion of {term}")
    for name in ("Erdos937Solution", "Elliptic937"):
        proof = (HERE / (name + ".lean")).read_text()
        if re.search(r"\b(sorry|sorryAx|admit|axiom|Erdos937Challenge)\b", proof):
            raise ValueError(f"Unexpected assumption or import in {name}")
    print("Both statement revisions, definitions and two deletion controls passed.")


if __name__ == "__main__":
    check()
