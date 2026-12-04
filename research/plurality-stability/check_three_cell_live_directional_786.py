"""Authenticate and replay every live radial gain through stage 150, including the small-amplitude terminal tests."""

from argparse import ArgumentParser
import json
import lzma

from flint import ctx

import check_three_cell_early_hybrid_786 as early
import check_three_cell_later_hybrid_786 as later
import check_three_cell_stage47_hybrid_786 as stage47
import check_three_cell_stage57_directional_786 as stage57
import check_three_cell_stage64_directional_786 as stage64
import check_three_cell_stage72_directional_786 as stage72
import check_three_cell_stage80_directional_786 as stage80
import check_three_cell_stage88_directional_786 as stage88
import check_three_cell_stage100_directional_786 as stage100
import check_three_cell_stage112_directional_786 as stage112
import check_three_cell_stage125_directional_786 as stage125
import check_three_cell_stage150_raw_conditional_terminal as terminal150
import check_three_cell_stage112_shaped_terminal as terminal112


STAGES = (6, 11, 15, 20, 26, 31, 41, 47, 57, 64, 72, 80, 88, 100, 112, 125)
EXPECTED_GAINS = ("3/2", "9/5", "2", "11/5", "12/5", "13/5", "14/5",
                  "59/20", "31/10", "16/5", "33/10", "67/20", "169/50", "17/5", "171/50", "69/20")


def dispatch(state, tape, pool, workers):
    index = tape["stage_index"]
    if index == 26:
        early.hybrid(state, tape, pool, workers)
    elif index in (31, 41):
        later.replay(tape, index, pool, workers)
    elif index == 112:
        terminal112.matched_replay(state)
        stage112.replay(tape, pool, workers)
    elif index == 125:
        stage125.replay(tape, pool, workers)
    else:
        scope = {47: stage47, 57: stage57, 64: stage64, 72: stage72, 80: stage80, 88: stage88, 100: stage100}
        scope[index].replay(tape, pool, workers)


verify = early.proof.phase.base.rescale(early.verify, "<live .786 directional prefix>", {
    'if stage_index==26:\n                state["spectrum"]':
        'if stage_index>=26:\n                state["spectrum"]',
    "if stage_index==26:\n                    hybrid(state,tape,pool,workers)":
        "if stage_index>=26:\n                    dispatch(state,tape,pool,workers)",
    "if stage_index==26:\n            raise CheckpointReached":
        ("if stage_index==STOP_STAGE:\n"
         "            if stage_index==150:\n"
         "                state={key:stage[key] for key in interval.STATE_FIELDS}\n"
         "                state.update(bank=captured['bank'], spectrum=captured['spectrum'])\n"
         "                terminal150.matched_replay(state,workers=workers)\n"
         "            raise CheckpointReached"),
    "high.singleton.stage_limit(28)": "high.singleton.stage_limit(STOP_STAGE+2)",
    "if consumed!=[record[0] for record in SCOPES]:": "if tuple(consumed)!=STAGES:",
    "Complete directed .786 prefix through stage26": "Complete directed .786 prefix through stage",
})
verify.__globals__.update(dispatch=dispatch, terminal150=terminal150)


def read_receipt(checker):
    tape = json.loads(lzma.decompress(checker.RECEIPT.read_bytes()))
    if tape["source_sha256"] != checker.proof_pins():
        raise ValueError(f"Changed exact proof sources for {checker.__name__}")
    return tape


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=3)
    parser.add_argument("--through", type=int, choices=(64,72,80,88,100,112,125,150), default=100)
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("Choose at least one support worker")
    records = read_receipt(early)["records"] + read_receipt(later)["records"]
    sources = (stage47, stage57, stage64, stage72, stage80, stage88, stage100, stage112, stage125)
    sources = sources[:(64, 72, 80, 88, 100, 112, 125).index(min(args.through,112))+3]
    records.extend(read_receipt(source)["record"] for source in sources)
    count = len(records)
    expected = tuple(zip(STAGES[:count], EXPECTED_GAINS[:count]))
    if tuple((row["stage_index"], row["gain"]) for row in records) != expected:
        raise ValueError("Changed exact stage sequence")
    ctx.prec = 128
    verify.__globals__.update(STAGES=STAGES[:count], STOP_STAGE=args.through)
    verify(records, args.workers)
    print("Authenticated exact live stage", args.through, flush=True)


if __name__ == "__main__":
    main()
