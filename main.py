"""Optimal 15-puzzle solver: A* with two additive 5-5-5 pattern databases.

Input : whitespace-separated integers, boards of 16 numbers (0 = blank),
        goal is 1 2 ... 15 0 in row-major order.
Output: one line per board, the minimum number of moves.

Heuristic: h = Manhattan total + max(residual sum of partition A,
residual sum of partition D), where each group table in table.txt stores
PDB value minus the group's Manhattan sum (an even residual). The six
tables are concatenated, lzma-compressed and base85-encoded in table.txt.
Tables are indexed by the permutation rank of the group's tiles in
reversed order followed by the blank.
"""
import base64
import heapq
import lzma
import os
import sys

PARTS = [[[1, 2, 3, 5, 6], [4, 7, 8, 11, 12], [9, 10, 13, 14, 15]],
         [[1, 2, 3, 4, 7], [5, 6, 9, 10, 13], [8, 11, 12, 14, 15]]]
GROUPS = [g for part in PARTS for g in part]
SEG = 5765760  # 16P6 = 16*15*14*13*12*11 entries per group

_here = os.path.dirname(os.path.abspath(__file__))
with open(os.path.join(_here, "table.txt"), "rb") as _f:
    _raw = lzma.decompress(base64.b85decode(_f.read().strip()))
TAB = [_raw[i * SEG:(i + 1) * SEG] for i in range(6)]
del _raw

# TG[t] = (group index in partition A, group index in partition D)
TG = [None] * 16
for _gi, _g in enumerate(GROUPS):
    for _t in _g:
        if TG[_t] is None:
            TG[_t] = [_gi]
        else:
            TG[_t].append(_gi)
TG = [tuple(x) if x else (0, 0) for x in TG]
# bit shifts of each tile's position inside pos_packed, reversed group order
GSH = [tuple(4 * t for t in reversed(g)) for g in GROUPS]

ADJ = []
for _p in range(16):
    _r, _c = divmod(_p, 4)
    _a = []
    if _r > 0:
        _a.append(_p - 4)
    if _r < 3:
        _a.append(_p + 4)
    if _c > 0:
        _a.append(_p - 1)
    if _c < 3:
        _a.append(_p + 1)
    ADJ.append(tuple(_a))

# BETWEEN[b][nb]: bitmask of cells strictly between b and nb (for rank fix-up
# of groups whose tiles did not move: only the blank's rank digit changes).
BETWEEN = []
for _b in range(16):
    _row = []
    for _nb in range(16):
        _lo, _hi = (_b, _nb) if _b < _nb else (_nb, _b)
        _m = 0
        for _p in range(_lo + 1, _hi):
            _m |= 1 << _p
        _row.append(_m)
    BETWEEN.append(tuple(_row))

MD = [[0] * 16 for _ in range(16)]
for _t in range(1, 16):
    for _p in range(16):
        MD[_t][_p] = abs(_p // 4 - (_t - 1) // 4) + abs(_p % 4 - (_t - 1) % 4)

GOAL = sum(t << (4 * (t - 1)) for t in range(1, 16))
MASK23 = 8388607
# OTHERW[t]: sum of 1<<(23*gi) over the four groups not containing tile t.
# On a horizontal blank move (diff = +-1) the between-mask is empty, so every
# untouched group's rank changes by exactly diff; one packed add of
# diff * OTHERW[t] fixes all four ranks at once (no field can carry, since
# each resulting rank stays inside [0, SEG)).
OTHERW = [0] * 16
for _t in range(1, 16):
    _ga, _gb = TG[_t]
    OTHERW[_t] = sum(1 << (23 * gi) for gi in range(6)
                     if gi != _ga and gi != _gb)
# TINFO[t]: everything the expansion loop needs for tile t in one tuple:
# (ga, gb, 23*ga, 23*gb, 16*ga, 16*gb, GSH[ga], GSH[gb], OTHERW[t],
#  TAB[ga], TAB[gb], MD[t])
TINFO = [None] * 16
for _t in range(1, 16):
    _ga, _gb = TG[_t]
    TINFO[_t] = (_ga, _gb, 23 * _ga, 23 * _gb, 16 * _ga, 16 * _gb,
                 GSH[_ga], GSH[_gb], OTHERW[_t], TAB[_ga], TAB[_gb], MD[_t])


def rank_from(pos_packed, sh, blank):
    """Permutation rank of 5 group tiles (reversed order) + blank."""
    p = (pos_packed >> sh[0]) & 15
    rank = p * 360360
    mask = 1 << p
    p = (pos_packed >> sh[1]) & 15
    rank += (p - (mask & ((1 << p) - 1)).bit_count()) * 24024
    mask |= 1 << p
    p = (pos_packed >> sh[2]) & 15
    rank += (p - (mask & ((1 << p) - 1)).bit_count()) * 1716
    mask |= 1 << p
    p = (pos_packed >> sh[3]) & 15
    rank += (p - (mask & ((1 << p) - 1)).bit_count()) * 132
    mask |= 1 << p
    p = (pos_packed >> sh[4]) & 15
    rank += (p - (mask & ((1 << p) - 1)).bit_count()) * 11
    mask |= 1 << p
    return rank + blank - (mask & ((1 << blank) - 1)).bit_count()


def solve(board):
    pos = [0] * 16
    state = 0
    pos_packed = 0
    manh = 0
    for i, t in enumerate(board):
        pos[t] = i
        state |= t << (4 * i)
        pos_packed |= i << (4 * t)
        if t:
            manh += MD[t][i]
    blank = pos[0]
    rp = 0   # six group ranks, 23 bits each
    mp = 0   # six group occupancy masks, 16 bits each
    s = [0, 0]
    for gi, g in enumerate(GROUPS):
        rank = rank_from(pos_packed, GSH[gi], blank)
        rp |= rank << (23 * gi)
        m = 0
        for t in g:
            m |= 1 << pos[t]
        mp |= m << (16 * gi)
        s[gi // 3] += TAB[gi][rank]
    h = manh + (s[0] if s[0] > s[1] else s[1])
    # heap item: (f, -g, state, blank, prev_blank, ranks, masks, pos, packed)
    # packed = manh | s0<<7 | s1<<14
    pq = [(h, 0, state, blank, -1, rp, mp, pos_packed,
           manh | (s[0] << 7) | (s[1] << 14))]
    seen = {state: 0}
    push = heapq.heappush
    pop = heapq.heappop
    sg = seen.get
    adj = ADJ
    between_tab = BETWEEN
    tinfo = TINFO
    rankf = rank_from
    goal = GOAL
    mask23 = MASK23
    while pq:
        f, neg, state, blank, prev, rp, mp, pos_packed, packed = pop(pq)
        g = -neg
        if sg(state, 999) < g:
            continue
        if state == goal:
            return g
        ng = g + 1
        manh = packed & 127
        s0 = (packed >> 7) & 127
        s1 = packed >> 14
        for nb in adj[blank]:
            if nb == prev:
                continue
            t = (state >> (4 * nb)) & 15
            ns = state ^ (t << (4 * blank)) ^ (t << (4 * nb))
            if sg(ns, 999) <= ng:
                continue
            seen[ns] = ng
            npos = pos_packed ^ (nb << (4 * t)) ^ (blank << (4 * t))
            (ga, gb, sha, shb, msha, mshb, gsha, gshb,
             otherw, taba, tabb, mdt) = tinfo[t]
            nmanh = manh + mdt[blank] - mdt[nb]
            ra = rankf(npos, gsha, nb)
            rb = rankf(npos, gshb, nb)
            ns0 = s0 - taba[(rp >> sha) & mask23] + taba[ra]
            ns1 = s1 - tabb[(rp >> shb) & mask23] + tabb[rb]
            diff = nb - blank
            nrp = rp
            nrp = (nrp & ~(mask23 << sha)) | (ra << sha)
            nrp = (nrp & ~(mask23 << shb)) | (rb << shb)
            if diff == 1 or diff == -1:
                nrp += diff * otherw
            else:
                between = between_tab[blank][nb]
                for gi in range(6):
                    if gi == ga or gi == gb:
                        continue
                    cnt = (((mp >> (16 * gi)) & 65535) & between).bit_count()
                    nrp += (diff - (cnt if diff > 0 else -cnt)) << (23 * gi)
            swap = (1 << nb) | (1 << blank)
            nmp = mp ^ (swap << msha) ^ (swap << mshb)
            nh = nmanh + (ns0 if ns0 > ns1 else ns1)
            push(pq, (ng + nh, -ng, ns, nb, blank, nrp, nmp, npos,
                      nmanh | (ns0 << 7) | (ns1 << 14)))
    return -1


def main():
    data = list(map(int, sys.stdin.buffer.read().split()))
    out = []
    for i in range(0, len(data) - 15, 16):
        out.append(str(solve(data[i:i + 16])))
    sys.stdout.write("\n".join(out) + ("\n" if out else ""))


if __name__ == "__main__":
    main()
