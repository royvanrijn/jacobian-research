
"""Authenticate the exact stage180 state, using the existing proved gains as premises."""

from hashlib import sha256
import json
import lzma

from flint import ctx
import check_three_cell_stage180_terminal_786 as terminal

prefix=terminal.prefix
compiler=terminal.compiler
record_block="""                if stage_index==26:
                    hybrid(state,tape,pool,workers)
                else:
                    cap,priced,analytic,_=high.singleton.check_parallel(pool,workers,ex(RATE),state,tape)
                    if not (cap<2.25 and (priced,analytic)==SCOPES[len(consumed)][2:]):
                        raise ValueError("Unverified exact ordinary stage")
                    print("Fixed .786 stage",stage_index,"gain",tape["gain"],"upper",cap,flush=True)"""

verify=compiler(prefix.early.verify,"<exact stage180 provenance with checked gain premises>",{
    "        stage_index+=1":
        "        stage_index+=1\n"
        "        if stage_index==INDEX:\n"
        "            state={key:stage[key] for key in interval.STATE_FIELDS}\n"
        "            state.update(bank=captured['bank'], spectrum=captured['spectrum'])\n"
        "            if state!=TERMINAL['stage']:\n"
        "                raise ValueError('The recomputed stage180 state differs from the terminal fixture')\n"
        "            print('Matched actual stage180 input', digest_state(state), flush=True)\n"
        "            raise CheckpointReached",
    'if stage_index==26:\n                state["spectrum"]':
        'if stage_index>=26:\n                state["spectrum"]',
    record_block:
        "                print('Matched proved gain premise',stage_index,tape['gain'],digest_state(state),flush=True)",
    "        if stage_index==26:\n            raise CheckpointReached": "",
    "high.singleton.stage_limit(28)": "high.singleton.stage_limit(INDEX+2)",
    "if consumed!=[record[0] for record in SCOPES]:": "if tuple(consumed)!=STAGES:",
    "Complete directed .786 prefix through stage26": "Complete exact recurrence with verified gain premises",
})


def digest_state(state):
    return sha256(json.dumps(state,sort_keys=True,separators=(",",":")).encode()).hexdigest()


def main():
    ctx.prec=128
    tape=json.loads(lzma.decompress(terminal.RECEIPT.read_bytes()))
    if tape["source_sha256"]!=terminal.proof_pins() or tape["scope"]!=terminal.SCOPE:
        raise ValueError("Terminal fixture proof pins or scope differ")
    checkers=(prefix.early,prefix.later,prefix.stage47,prefix.stage57,prefix.stage64,prefix.stage72,
              prefix.stage80,prefix.stage88,prefix.stage100,prefix.stage112,prefix.stage125,prefix.stage150)
    checked=[prefix.read_receipt(checker) for checker in checkers]
    for checker,verified in zip(checkers,checked,strict=True):
        print("Exact gain receipt",checker.RECEIPT.name,sha256(checker.RECEIPT.read_bytes()).hexdigest(),
              "pinned sources",len(verified["source_sha256"]),flush=True)
    records=checked[0]["records"]+checked[1]["records"]+[d["record"] for d in checked[2:]]
    if tuple((row["stage_index"],row["gain"]) for row in records)!=tuple(zip(prefix.STAGES,prefix.EXPECTED_GAINS)):
        raise ValueError("The predecessor gain sequence changed")
    verify.__globals__.update(STAGES=prefix.STAGES,INDEX=terminal.INDEX,TERMINAL=tape,digest_state=digest_state)
    verify(records,1)


if __name__=="__main__":
    main()
