"""Run A0, A1 or A2 on one eligible THPACK9 case (Python standard library only).

Uses the selected parameters from the original completed benchmark; writes to a
new output folder and never overwrites archived study results.
"""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
from time import perf_counter

from group_solver_tuned import solve
from packing3d_tuned import decode, default_order, load_thpack9, pack_to_rows, validate
from run_extended import check

ROOT = Path(__file__).resolve().parent
ARCHIVE = (ROOT / 'results_extended').resolve()


def write_csv(path: Path, rows: list[dict]) -> None:
    if not rows:
        return
    with path.open('w', newline='', encoding='utf-8-sig') as handle:
        columns = list(dict.fromkeys(key for row in rows for key in row))
        writer = csv.DictWriter(handle, fieldnames=columns)
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--case', type=int, default=11, help='THPACK9 case number (1–47, except 18–20)')
    parser.add_argument('--method', choices=['A0', 'A1', 'A2'], default='A2')
    parser.add_argument('--seed', type=int, default=109, help='Random seed for A1 and A2')
    parser.add_argument('--out', type=Path, default=ROOT / 'single_runs', help='New output directory')
    args = parser.parse_args()

    cases = {inst.number: inst for inst in load_thpack9(ROOT / 'thpack9.txt') if not inst.repairs}
    if args.case not in cases:
        parser.error('Case is invalid or excluded (cases 18–20 have missing rotation flags).')
    inst = cases[args.case]
    output = args.out.resolve()
    if output == ARCHIVE or ARCHIVE in output.parents:
        parser.error('Archived results_extended/ must not be overwritten. Choose another --out path.')

    selected = json.loads((ARCHIVE / 'selected_parameters.json').read_text(encoding='utf-8'))
    cfg = dict(selected['A1' if args.method == 'A1' else 'A2'])
    if args.method == 'A0':
        cfg = dict(selected['A0'])
    else:
        check(cfg)

    started = perf_counter()
    baseline = decode(inst, default_order(inst), objective_lambda=cfg['objective_lambda'])
    validate(inst, baseline)
    if args.method == 'A0':
        best, trace, schedule, counters, stop = baseline, [], {}, {}, 'construction'
    else:
        params = dict(cfg)
        params['mu'] = max(1, round(len(inst.items) * params.pop('mu_factor')))
        result = solve(inst, args.seed, 'A3' if args.method == 'A2' else 'A1', params, baseline)
        best, trace, schedule, counters, stop = (result[k] for k in
            ('best', 'trace', 'schedule', 'counters', 'stop_reason'))
    validate(inst, best)
    if not inst.lower_bound <= best.bin_count <= baseline.bin_count:
        raise AssertionError('Unexpected bin count; result validation failed')

    summary = dict(case=inst.number, method=args.method,
                   seed=None if args.method == 'A0' else args.seed,
                   n_items=len(inst.items), bin_dimensions=inst.dims,
                   volume_lower_bound=inst.lower_bound,
                   ffd_bins=baseline.bin_count, bins=best.bin_count,
                   objective=best.value, elapsed_seconds=perf_counter()-started,
                   stop_reason=stop, valid=True, selected_parameters=cfg,
                   schedule=schedule, counters=counters)
    output.mkdir(parents=True, exist_ok=True)
    name = f'case_{inst.number:02d}_{args.method}_seed_{-1 if args.method == "A0" else args.seed}'
    write_csv(output / f'{name}_placements.csv', pack_to_rows(inst, best))
    write_csv(output / f'{name}_trace.csv', trace)
    (output / f'{name}_summary.json').write_text(
        json.dumps(summary, indent=2, ensure_ascii=False), encoding='utf-8')
    print(json.dumps(summary, indent=2, ensure_ascii=False))
    print(f'\nOutputs: {output}')


if __name__ == '__main__':
    main()
