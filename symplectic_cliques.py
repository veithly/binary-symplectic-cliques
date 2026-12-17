"""Exact clique search for the binary symplectic form."""
from functools import cache
from typing import Iterable


def _base(d: int) -> int:
    if type(d) is not int or d < 0:
        raise ValueError("dimension parameter must be a nonnegative integer")
    return 1 << d


def _check(v: int, base: int) -> None:
    if type(v) is not int or not 0 <= v < base * base:
        raise ValueError("vector must be an integer in [0, 2**(2*d))")


def _pair(a: int, b: int, d: int, lo: int) -> int:
    return (((a & lo) & (b >> d)) ^ ((a >> d) & (b & lo))).bit_count() & 1


def pairing(d: int, a: int, b: int) -> int:
    """Return the binary symplectic pairing of two packed vectors."""
    base = _base(d)
    _check(a, base)
    _check(b, base)
    return _pair(a, b, d, base - 1)


def transvection(d: int, pivot: int, vector: int) -> int:
    """Apply the involutive isometry v ↦ v + <v,pivot> pivot."""
    return vector ^ (pivot if pairing(d, pivot, vector) else 0)


def reference_clique(d: int) -> tuple[int, ...]:
    """Construct a dimension-optimal clique in the full space."""
    base = _base(d)
    out = []
    for i in range(d):
        v = (1 << i) | (((1 << i) - 1) << d)
        out.extend((v, v | (1 << (i + d))))
    out.append((base - 1) << d)
    return tuple(out)


def find_maximal(d: int, available: Iterable[int]) -> tuple[int, ...] | None:
    """Return a size-(2*d+1) clique or None if no such clique exists.

    This searches for a dimension-optimal clique, not just for an
    inclusion-maximal clique. It prunes by common-neighbor counts and
    uses the forced XOR of the final vertex. Worst-case work is
    exponential in the allowed set size.
    """
    base = _base(d)
    seen = set()
    for v in available:
        _check(v, base)
        seen.add(v)
    if not d:
        return (0,) if 0 in seen else None
    seen.discard(0)
    labels = tuple(sorted(seen))
    size = 2 * d + 1
    if len(labels) < size:
        return None
    index = {v: i for i, v in enumerate(labels)}

    @cache
    def later_neighbors(i: int) -> int:
        mask = 0
        for j in range(i + 1, len(labels)):
            if _pair(labels[i], labels[j], d, base - 1):
                mask |= 1 << j
        return mask

    def visit(todo: int, prefix: tuple[int, ...], total: int) -> tuple[int, ...] | None:
        need = size - len(prefix)
        if need == 1:
            i = index.get(total)
            return prefix + (total,) if i is not None and (todo >> i) & 1 else None
        while todo.bit_count() >= need:
            bit = todo & -todo
            todo ^= bit
            i = bit.bit_length() - 1
            v = labels[i]
            result = visit(todo & later_neighbors(i), prefix + (v,), total ^ v)
            if result is not None:
                return result
        return None

    return visit((1 << len(labels)) - 1, (), 0)
