"""THPACK9 geometry: parser, extreme-point-inspired first-fit decoder and validator.
Axis-aligned free rotations; no weight or stability model. Standard library only.
"""
from __future__ import annotations
from dataclasses import dataclass, field
from itertools import permutations
from pathlib import Path
from math import ceil
from functools import lru_cache
from typing import List, Tuple

Vec3 = Tuple[int, int, int]


# ---------------------------------------------------------------------------
# Data model
# ---------------------------------------------------------------------------

@dataclass(frozen=True)
class Item:
    uid: int
    type_id: int
    dims: Vec3

    @property
    def volume(self) -> int:
        a, b, c = self.dims
        return a * b * c

    @lru_cache(maxsize=32768)
    def rotations(self) -> tuple[Vec3, ...]:
        return tuple(dict.fromkeys(permutations(self.dims, 3)))


@dataclass(frozen=True)
class Instance:
    number: int
    dims: Vec3
    items: tuple[Item, ...]
    repairs: tuple[str, ...] = ()

    @property
    def volume(self) -> int:
        a, b, c = self.dims
        return a * b * c

    @property
    def lower_bound(self) -> int:
        return ceil(sum(i.volume for i in self.items) / self.volume)


@dataclass(frozen=True)
class Placement:
    uid: int
    type_id: int
    bin_id: int
    xyz: Vec3
    dims: Vec3


@dataclass
class Packing:
    bins: List[List[Placement]]
    value: float

    @property
    def bin_count(self) -> int:
        return len(self.bins)


# ---------------------------------------------------------------------------
# THPACK9 file parser
# ---------------------------------------------------------------------------

def load_thpack9(path: str | Path) -> list[Instance]:
    """Parse all cases from a THPACK9-formatted file.

    Data anomaly: cases 18, 19, 20 type-3 rows have 7 fields instead of 8
    (missing rotation flag between W and H).  We repair only these known rows
    and record each repair in Instance.repairs.
    """
    raw = [
        line.strip()
        for line in Path(path).read_text(encoding='utf-8-sig').splitlines()
        if line.strip()
    ]
    cursor = 0

    def next_row():
        nonlocal cursor
        if cursor >= len(raw):
            raise ValueError('Premature end of THPACK file')
        line = raw[cursor]
        cursor += 1
        try:
            return [int(x) for x in line.split()]
        except ValueError as e:
            raise ValueError(f'Non-integer data at record {cursor}: {line}') from e

    count = next_row()
    if len(count) != 1 or count[0] <= 0:
        raise ValueError('Invalid instance count')

    out = []
    for _ in range(count[0]):
        num = next_row()
        if len(num) != 1:
            raise ValueError('Expected instance id')
        size = next_row()
        if len(size) != 3 or min(size) <= 0:
            raise ValueError(f'Invalid container dimensions for case {num}')
        t = next_row()
        if len(t) != 1 or t[0] <= 0:
            raise ValueError(f'Invalid type count for case {num}')

        items = []
        repairs = []
        seen = set()
        for _type in range(t[0]):
            row = next_row()
            # Known anomaly: cases 18-20, type 3 row is missing one rotation flag
            if (len(row) == 7 and row[0] == 3
                    and row[2] == 1 and row[5] == 1
                    and num[0] in {18, 19, 20}):
                row.insert(4, 1)
                repairs.append(
                    f'case={num[0]} type=3: inserted missing rotation flag after width'
                )
            if len(row) != 8:
                raise ValueError(
                    f'case={num[0]}: item type must have 8 fields, got {row}'
                )
            tid, L, fL, W, fW, H, fH, qty = row
            if (tid in seen or min(L, W, H, qty) <= 0
                    or (fL, fW, fH) != (1, 1, 1)):
                raise ValueError(f'case={num[0]}: invalid type row {row}')
            seen.add(tid)
            for _j in range(qty):
                items.append(Item(len(items), tid, (L, W, H)))

        inst = Instance(num[0], tuple(size), tuple(items), tuple(repairs))
        for item in inst.items:
            if not any(
                all(r[k] <= inst.dims[k] for k in range(3))
                for r in item.rotations()
            ):
                raise ValueError(
                    f'case={num[0]} item={item.uid} cannot fit into an '
                    f'empty container in any orientation'
                )
        out.append(inst)

    if cursor != len(raw):
        raise ValueError(f'{len(raw) - cursor} unconsumed rows')
    if len({x.number for x in out}) != len(out):
        raise ValueError('Duplicated instance number')
    return out


# ---------------------------------------------------------------------------
# Geometric helpers
# ---------------------------------------------------------------------------

def overlaps(a: Placement, b: Placement) -> bool:
    return all(
        a.xyz[k] < b.xyz[k] + b.dims[k] and b.xyz[k] < a.xyz[k] + a.dims[k]
        for k in range(3)
    )


def validate(instance: Instance, packing: Packing) -> None:
    seen = set()
    for bin_id, group in enumerate(packing.bins):
        if not group:
            raise AssertionError(f'Empty bin {bin_id}')
        for p in group:
            if p.bin_id != bin_id:
                raise AssertionError(f'Wrong bin id for box {p.uid}')
            if p.uid in seen:
                raise AssertionError(f'Duplicate box {p.uid}')
            if not 0 <= p.uid < len(instance.items):
                raise AssertionError(f'Unknown box uid {p.uid}')
            src = instance.items[p.uid]
            if p.type_id != src.type_id or p.dims not in src.rotations():
                raise AssertionError(f'Bad type or rotation for box {p.uid}')
            if any(
                p.xyz[k] < 0 or p.xyz[k] + p.dims[k] > instance.dims[k]
                for k in range(3)
            ):
                raise AssertionError(f'Box {p.uid} outside container')
            seen.add(p.uid)
        for j, a in enumerate(group):
            for b in group[j + 1:]:
                if overlaps(a, b):
                    raise AssertionError(
                        f'Overlapping boxes {a.uid} and {b.uid}'
                    )
    if seen != set(range(len(instance.items))):
        raise AssertionError(
            f'Missing boxes {set(range(len(instance.items))) - seen}'
        )


# ---------------------------------------------------------------------------
# Internal bin state
# ---------------------------------------------------------------------------

@dataclass
class _Bin:
    placed: list[Placement] = field(default_factory=list)
    points: set[Vec3] = field(default_factory=lambda: {(0, 0, 0)})
    used_vol: int = 0


# ---------------------------------------------------------------------------
# Full-projection extreme-point generation
# ---------------------------------------------------------------------------

def _generate_ep_points(pos: Vec3, dims: Vec3,
                        placed: list[Placement],
                        H: Vec3) -> list[Vec3]:
    """Generate new extreme points after placing a box at `pos` with `dims`.

    Original approach: 3 axis-aligned offsets from the box corner.
    Extended (Crainic 2008 style): for each face of the new box, project
    that face coordinate along the remaining two axes to find candidate
    points that sit flush against the new box.  This finds placements like
    'slide a box along the wall until it touches the new box from the side'.

    Concretely:
      - From each of the 3 faces (x+dx, y+dy, z+dz) we generate 1 direct
        corner point (the original scheme).
      - Additionally, for each existing placed box Q and each face F of the
        new box P, we emit the point (F_coord, Q.y, Q.z) etc. that sits on
        F and aligns with Q's near face.  We only keep those inside [0,H).

    Returns a list of candidate Vec3 points (may contain duplicates; caller
    deduplicates via set union).
    """
    px, py, pz = pos
    dx, dy, dz = dims
    candidates = []

    # --- original 3 direct corner offsets ---
    for k in range(3):
        pt = tuple(pos[j] + (dims[j] if j == k else 0) for j in range(3))
        if all(pt[j] < H[j] for j in range(3)):
            candidates.append(pt)

    # --- projection onto faces of the new box ---
    # For each axis k the new box exposes a face at coordinate pos[k]+dims[k].
    # Slide that face coordinate across the other two axes using existing boxes.
    for k in range(3):
        face_coord = pos[k] + dims[k]
        if face_coord >= H[k]:
            continue
        for q in placed:
            # project using q's near face on axis j and axis m
            j, m = (k + 1) % 3, (k + 2) % 3
            for qj in (q.xyz[j], q.xyz[j] + q.dims[j]):
                for qm in (q.xyz[m], q.xyz[m] + q.dims[m]):
                    pt = [0, 0, 0]
                    pt[k] = face_coord
                    pt[j] = qj
                    pt[m] = qm
                    pt = tuple(pt)
                    if all(0 <= pt[i] < H[i] for i in range(3)):
                        candidates.append(pt)

    return candidates


# ---------------------------------------------------------------------------
# Rotation scoring  (ORIGINAL CONTRIBUTION)
# ---------------------------------------------------------------------------

def _rotation_key(d: Vec3, H: Vec3, placed: list[Placement]) -> tuple:
    """Score a rotation for greedy placement quality.

    Two-level key (lower = preferred):

    Level 1 — wasted-corner balance:
        sum of squared residuals along each axis: Σ_k (H[k] % d[k])^2
        A rotation that tiles more evenly into the container wastes less
        corner space in the long run.  Lower is better.

    Level 2 — capacity count (original scheme, as tie-breaker):
        -(H[0]//d[0]) * (H[1]//d[1]) * (H[2]//d[2])
        More copies fit → better, so negate.

    Level 3 — prefer tall/flat boxes upright (z minor, then y, then x):
        (d[2], d[1], d[0])  — lower z-extent preferred to keep coordinate low.
    """
    wasted = sum((H[k] % d[k]) ** 2 for k in range(3))
    capacity = -((H[0] // d[0]) * (H[1] // d[1]) * (H[2] // d[2]))
    return (wasted, capacity, d[2], d[1], d[0])


# ---------------------------------------------------------------------------
# Decoder
# ---------------------------------------------------------------------------

def decode(instance: Instance, order: list[int],
           hints: list[int] | None = None,
           deadline: float | None = None,
           check_period: int = 8, objective_lambda: float = 0.2) -> Packing:
    """Full-projection extreme-point First-Fit decoder.

    For each item (processed in `order`):
      1. Build the sorted rotation list using the wasted-corner score.
      2. If a rotation hint is given, move that rotation to the front.
      3. For each open bin, iterate candidate extreme points sorted by
         (z, y, x) — lowest and deepest first.
      4. At each point try every rotation; place at the first feasible one.
      5. After placement, generate new EP candidates using the full-projection
         scheme and merge into the bin's point set.
      6. If no open bin can accommodate the item, open a new bin.

    Validity is maintained by construction: a new bin always provides a
    fallback.
    """
    from time import perf_counter

    if (len(order) != len(instance.items)
            or set(order) != set(range(len(instance.items)))):
        raise ValueError('order must be a permutation of all item IDs')

    bins: list[_Bin] = []
    H = instance.dims

    for nth, uid in enumerate(order):
        if (deadline is not None
                and nth % check_period == 0
                and perf_counter() >= deadline):
            raise TimeoutError('Decoder interrupted by time limit')

        item = instance.items[uid]
        rotations = tuple(sorted(
            item.rotations(),
            key=lambda d: _rotation_key(d, H, [])
        ))
        if hints:
            k = hints[uid] % len(rotations)
            rotations = (rotations[k],) + rotations[:k] + rotations[k + 1:]

        chosen = None
        for ib, b in enumerate(bins):
            if b.used_vol + item.volume > instance.volume:
                continue
            # sort candidate points: lowest z first, then y, then x
            for pos in sorted(b.points, key=lambda x: (x[2], x[1], x[0])):
                if deadline is not None and perf_counter() >= deadline:
                    raise TimeoutError("Decoder interrupted by time limit")
                x,y,z = pos
                for d in rotations:
                    # bounds check
                    dx,dy,dz = d
                    if x+dx > H[0] or y+dy > H[1] or z+dz > H[2]:
                        continue
                    # overlap check against ALL placed items (bug fix)
                    if any(x < p.xyz[0]+p.dims[0] and p.xyz[0] < x+dx
                           and y < p.xyz[1]+p.dims[1] and p.xyz[1] < y+dy
                           and z < p.xyz[2]+p.dims[2] and p.xyz[2] < z+dz
                           for p in b.placed):
                        continue
                    chosen = (ib, pos, d)
                    break
                if chosen:
                    break
            if chosen:
                break

        if chosen is None:
            # open a new bin; pick best-fitting rotation for first placement
            d = next(
                (r for r in rotations if all(r[k] <= H[k] for k in range(3))),
                None
            )
            if d is None:
                raise AssertionError('Input infeasible: single item cannot fit')
            bins.append(_Bin())
            chosen = (len(bins) - 1, (0, 0, 0), d)

        ib, pos, d = chosen
        b = bins[ib]
        p = Placement(uid, item.type_id, ib, pos, d)
        b.placed.append(p)
        b.used_vol += item.volume

        # Update extreme-point set: remove used point, add new projections
        b.points.discard(pos)
        new_pts = _generate_ep_points(pos, d, b.placed[:-1], H)
        # Deduplicate projections and discard occupied points (cannot fit any positive box).
        b.points.update(new_pts)
        b.points = {(x,y,z) for x,y,z in b.points if not any(
            q.xyz[0] <= x < q.xyz[0]+q.dims[0] and
            q.xyz[1] <= y < q.xyz[1]+q.dims[1] and
            q.xyz[2] <= z < q.xyz[2]+q.dims[2] for q in b.placed)}

    K = len(bins)
    util_square = sum((b.used_vol / instance.volume) ** 2 for b in bins)
    score = K - objective_lambda * (util_square / K) if K else 0.0
    return Packing([b.placed for b in bins], score)


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def default_order(inst: Instance) -> list[int]:
    """Decreasing volume, tie-broken by longest edge then uid."""
    return sorted(
        range(len(inst.items)),
        key=lambda i: (-inst.items[i].volume, -max(inst.items[i].dims), i)
    )


def pack_to_rows(inst: Instance, p: Packing) -> list[dict]:
    result = []
    for group in p.bins:
        for item in group:
            result.append(dict(
                instance=inst.number,
                item_uid=item.uid,
                item_type=item.type_id,
                container=item.bin_id + 1,
                x=item.xyz[0], y=item.xyz[1], z=item.xyz[2],
                length=item.dims[0], width=item.dims[1], height=item.dims[2]
            ))
    return sorted(result, key=lambda r: r['item_uid'])
