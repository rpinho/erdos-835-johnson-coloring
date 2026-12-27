#!/usr/bin/env python3
"""
Standalone zero-shared-code verifier for Erdős Problem #835 Johnson graph colorings:
  - chi(J(14, 7)) <= 13  (improves Brouwer table bound 14 -> 13)
  - chi(J(15, 7)) <= 14  (improves Brouwer table bound 15 -> 14)
  - chi(J(16, 8)) <= 14  (improves Brouwer table bound 15 -> 14)

Safe under `python3 -O VERIFY.py` (contains zero `assert` statements).
"""

import ast
import hashlib
import math
import pathlib
import sys


def fail(msg: str) -> None:
    print(f"FAIL: {msg}", file=sys.stderr)
    sys.exit(1)


def check_no_asserts(script_path: pathlib.Path) -> None:
    tree = ast.parse(script_path.read_text(encoding="utf-8"))
    asserts = [node for node in ast.walk(tree) if isinstance(node, ast.Assert)]
    if asserts:
        fail(f"{script_path.name} contains {len(asserts)} ast.Assert statements (must be 0)")


def load_coloring(path: pathlib.Path, n: int, w: int, k: int) -> dict[int, int]:
    if not path.exists():
        fail(f"Missing witness file: {path}")
    coloring: dict[int, int] = {}
    limit = 1 << n
    with path.open("r", encoding="utf-8") as fh:
        for lineno, raw in enumerate(fh, start=1):
            line = raw.strip()
            if not line:
                continue
            parts = line.split()
            if len(parts) != 2:
                fail(f"{path.name}:{lineno}: expected 2 integers, got {parts!r}")
            mask = int(parts[0])
            color = int(parts[1])
            if mask < 0 or mask >= limit:
                fail(f"{path.name}:{lineno}: mask {mask} out of range [0, {limit})")
            if mask.bit_count() != w:
                fail(f"{path.name}:{lineno}: mask {mask} has weight {mask.bit_count()} != {w}")
            if color < 0 or color >= k:
                fail(f"{path.name}:{lineno}: color {color} out of range [0, {k})")
            if mask in coloring:
                fail(f"{path.name}:{lineno}: duplicate vertex mask {mask}")
            coloring[mask] = color

    expected_v = math.comb(n, w)
    if len(coloring) != expected_v:
        fail(f"{path.name}: expected {expected_v} vertices, got {len(coloring)}")
    return coloring


def count_conflicts(coloring: dict[int, int], n: int, w: int) -> tuple[int, int]:
    """
    Exhaustively check every undirected edge of J(n, w).
    Two w-subsets are adjacent iff their symmetric difference has size 2
    (equivalently, Hamming distance 2).
    Returns (undirected_edges_checked, monochromatic_edge_conflicts).
    """
    directed_edges = 0
    directed_conflicts = 0
    for mask, col in coloring.items():
        # Enumerate all 1-bits i and all 0-bits j in [0, n)
        ones = [i for i in range(n) if (mask >> i) & 1]
        zeros = [j for j in range(n) if not ((mask >> j) & 1)]
        for i in ones:
            base = mask ^ (1 << i)
            for j in zeros:
                nbr = base | (1 << j)
                directed_edges += 1
                if coloring[nbr] == col:
                    directed_conflicts += 1
    expected_directed = math.comb(n, w) * w * (n - w)
    if directed_edges != expected_directed:
        fail(f"J({n},{w}): checked {directed_edges} directed edges, expected {expected_directed}")
    if directed_conflicts % 2 != 0:
        fail(f"J({n},{w}): odd directed conflict count {directed_conflicts}")
    return directed_edges // 2, directed_conflicts // 2


def verify_group_invariance_c7(coloring: dict[int, int], n: int) -> int:
    """Verify invariance under Z_7 acting as two disjoint 7-cycles on {0..6} and {7..13}."""
    def apply_c7(m: int) -> int:
        out = 0
        for i in range(n):
            if (m >> i) & 1:
                block = i // 7
                nxt = block * 7 + ((i % 7) + 1) % 7
                out |= (1 << nxt)
        return out

    seen: set[int] = set()
    orbits = 0
    for m, col in coloring.items():
        nxt = apply_c7(m)
        if coloring[nxt] != col:
            fail(f"J(14,7): Z_7 invariance violated at mask {m} -> {nxt}")
        if m not in seen:
            orbits += 1
            cur = m
            while cur not in seen:
                seen.add(cur)
                cur = apply_c7(cur)
    return orbits


def verify_group_invariance_e4(coloring: dict[int, int], n: int) -> int:
    """Verify invariance under Z_2^4 XOR translations on {0..15}."""
    gens = [1, 2, 4, 8]

    def apply_xor(m: int, shift: int) -> int:
        out = 0
        for i in range(n):
            if (m >> i) & 1:
                out |= (1 << (i ^ shift))
        return out

    for m, col in coloring.items():
        for g in gens:
            nxt = apply_xor(m, g)
            if coloring[nxt] != col:
                fail(f"J(16,8): Z_2^4 invariance violated at mask {m} with xor {g}")

    seen: set[int] = set()
    orbits = 0
    for m in coloring:
        if m not in seen:
            orbits += 1
            stack = [m]
            seen.add(m)
            while stack:
                cur = stack.pop()
                for g in gens:
                    nxt = apply_xor(cur, g)
                    if nxt not in seen:
                        seen.add(nxt)
                        stack.append(nxt)
    return orbits


def verify_restriction_16_8_to_15_7(c16: dict[int, int], c15: dict[int, int]) -> None:
    """Verify J(15,7) coloring equals J(16,8) restricted to 8-subsets containing element 15."""
    bit15 = 1 << 15
    for m15, col15 in c15.items():
        m16 = m15 | bit15
        if m16 not in c16 or c16[m16] != col15:
            fail(f"J(15,7) restriction mismatch at mask {m15} (m16={m16})")


def sha256_file(path: pathlib.Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    root = pathlib.Path(__file__).resolve().parent
    check_no_asserts(pathlib.Path(__file__).resolve())
    data_dir = root / "data"

    specs = [
        (14, 7, 13, 14, data_dir / "J_14_7_13.txt"),
        (15, 7, 14, 15, data_dir / "J_15_7_14.txt"),
        (16, 8, 14, 15, data_dir / "J_16_8_14.txt"),
    ]

    loaded: dict[tuple[int, int], dict[int, int]] = {}
    for n, w, k, prev_ub, path in specs:
        coloring = load_coloring(path, n, w, k)
        edges, conflicts = count_conflicts(coloring, n, w)
        if conflicts != 0:
            fail(f"J({n},{w}) has {conflicts} monochromatic edges")

        # Verify color class sizes (constant-weight codes A(n, 4, w))
        hist = [0] * k
        for c in coloring.values():
            hist[c] += 1
        if sum(hist) != math.comb(n, w):
            fail(f"J({n},{w}): color histogram sum mismatch")

        loaded[(n, w)] = coloring
        print(
            f"PASS J({n},{w}): V={len(coloring)} E={edges} K={k} (prev Brouwer UB={prev_ub}) "
            f"conflicts=0 sizes={sorted(hist)} sha256={sha256_file(path)[:16]}..."
        )

    # Symmetry and structural checks
    orbits_14 = verify_group_invariance_c7(loaded[(14, 7)], 14)
    orbits_16 = verify_group_invariance_e4(loaded[(16, 8)], 16)
    verify_restriction_16_8_to_15_7(loaded[(16, 8)], loaded[(15, 7)])
    print(f"PASS SYMMETRY: J(14,7) Z_7-invariant ({orbits_14} orbits); J(16,8) Z_2^4-invariant ({orbits_16} orbits); J(15,7) exact point-15 restriction.")

    # Negative-control tamper test: corrupt 1 vertex in J(14,7) to match a neighbor's color
    tampered = dict(loaded[(14, 7)])
    v0 = next(iter(tampered))
    i0 = next(i for i in range(14) if (v0 >> i) & 1)
    j0 = next(j for j in range(14) if not ((v0 >> j) & 1))
    nbr0 = v0 ^ (1 << i0) ^ (1 << j0)
    tampered[v0] = tampered[nbr0]
    _, tamper_conflicts = count_conflicts(tampered, 14, 7)
    if tamper_conflicts < 1:
        fail("Negative-control tamper test failed to detect injected conflict")
    print(f"PASS NEGATIVE CONTROL: injected 1-vertex tamper detected ({tamper_conflicts} conflict(s)).")
    print("ALL VERIFICATION CHECKS PASSED.")


if __name__ == "__main__":
    main()
