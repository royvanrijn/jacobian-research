"""Check the tagged benchmark, the later signatures and two deletion controls."""
import os
from pathlib import Path
import re
import subprocess
import tempfile

from pins import BENCH, BENCH_REV, DEFS_REV, FC, SPEC_REV, git

PROBLEM = 'FormalConjectures/ErdosProblems/943.lean'
PROOF = Path('SquareFull/Erdos943.lean')
TARGET = 'Erdos943.erdos_943'


def source(rev, path):
    return git(FC, 'show', f'{rev}:{path}')


def check_definitions():
    # Compare the defining lines, including the convolution and indicator,
    # between the benchmark and the release used to compile the definitions.
    for module, names in [
        ('Data/Nat/Full', ['def Full ', 'abbrev Powerful ']),
        ('Combinatorics/Additive/Convolution', ['def sumConv ', 'noncomputable def sumRep ']),
        ('Algebra/Group/Indicator', ['noncomputable def indicatorOne ']),
    ]:
        path = f'FormalConjecturesForMathlib/{module}.lean'
        compiled = (FC / path).read_text().rstrip()
        if compiled != source(DEFS_REV, path) or compiled != source(SPEC_REV, path):
            raise ValueError(f'Incorrect definition source for {module}')
        for name in names:
            def definition(text):
                return [line for line in text.splitlines() if line.startswith(name)]
            lines = definition(compiled)
            if len(lines) != 1 or lines != definition(source(BENCH_REV, path)):
                raise ValueError(f'Benchmark definition differs for {name}')


def specification():
    question = source(BENCH_REV, PROBLEM)
    match = re.search(r'^theorem erdos_943 : answer\(sorry\) ↔\n(.*?) := by', question, re.M | re.S)
    later = re.findall(r'^theorem (erdos_943[.\w]*) :\n(.*?) := by',
                       source(SPEC_REV, PROBLEM), re.M | re.S)
    if not match or [name for name, _ in later] != [
            'erdos_943', 'erdos_943.variants.upper_bound_seven_eighteenths']:
        raise ValueError('Unexpected problem file')
    if match[1] != later[0][1]:
        raise ValueError('The benchmark proposition differs from the later one')
    spec = ['import FormalConjecturesForMathlib.Data.Nat.Full',
            'import FormalConjecturesForMathlib.Combinatorics.Additive.Convolution',
            'import Mathlib.Analysis.SpecialFunctions.Pow.Asymptotics',
            'open AdditiveCombinatorics Nat Filter']
    checks = ['import PinnedSpec', 'import SquareFull.Erdos943']
    for name, goal in later:
        if f'theorem {name} :\n{goal} := by' not in PROOF.read_text():
            raise ValueError(f'Local signature differs for {name}')
        spec.append(f'def PinnedSpec.{name} : Prop :=\n{goal}')
        checks.append(f'example : PinnedSpec.{name} := Erdos943.{name}')
    # Supply the affirmative answer explicitly. Do not elaborate an answer placeholder.
    spec.append(f'def PinnedSpec.affirmative : Prop := True ↔ (\n{match[1]})')
    checks.append('example : PinnedSpec.affirmative := ⟨fun _ => Erdos943.erdos_943, fun _ => trivial⟩')
    return spec, checks


def check(directory):
    def lean(file, text, *args, missing=None):
        path = directory / file
        path.write_text(text + '\n')
        proc = subprocess.run(['lean', '-R', str(directory), *args, str(path)], text=True,
                              stdout=subprocess.PIPE, stderr=subprocess.STDOUT, env=env)
        if missing is None:
            if proc.returncode:
                raise RuntimeError(proc.stdout)
        elif proc.returncode == 0 or f'Unknown identifier `{missing}`' not in proc.stdout:
            raise RuntimeError(f'Expected an unknown identifier for {missing}\n{proc.stdout}')
        else:
            print(f'Deletion test passed. Lean rejected missing {missing}')

    env = dict(os.environ, LEAN_PATH=str(directory) + os.pathsep + os.environ['LEAN_PATH'])
    spec, checks = specification()
    lean('PinnedSpec.lean', '\n'.join(spec), '-o', str(directory / 'PinnedSpec.olean'))
    lean('CheckErdos943.lean', '\n'.join(checks))
    print(f'Checked {BENCH} with answer True and both later Formal Conjectures signatures')
    # Compile controlled edits under new module names. Neither file imports
    # its original compiled module. Require the precise missing declaration.
    product = Path('SquareFull/Product.lean').read_text()
    without_import = product.replace('import OAI.NumberTheory.Vojta.Unbounded.LinearForms.Bounds\n', '')
    lean('NoBounds.lean', without_import,
         missing='OAI.NumberTheory.Vojta.Unbounded.LinearForms.jointRadicalBound')
    proof = PROOF.read_text()
    start, end = proof.index('theorem erdos_943 :'), proof.index('theorem erdos_943.variants.')
    lean('NoProof.lean', 'import PinnedSpec\n' + proof[:start] + proof[end:] +
         f'\nexample : PinnedSpec.erdos_943 := {TARGET}', missing=TARGET)


if __name__ == '__main__':
    check_definitions()
    with tempfile.TemporaryDirectory(dir='.lake') as tmp:
        check(Path(tmp).resolve())
