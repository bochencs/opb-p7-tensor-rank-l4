"""Verify the seven rational tensor identities using only the standard library."""

import hashlib
import json
import math
import re
import sys
from collections import defaultdict
from fractions import Fraction
from itertools import combinations, product
from pathlib import Path


ROOT = Path(__file__).resolve().parent
FILES = {'README.md', 'check_output.txt', 'submission/decomp.json',
         'trace/verification.jsonl', 'verify.py'}
RANKS = {'octonion': 24, 'su3': 21, 'sl3': 19, 'm2c': 20,
         'm2h': 56, 'm4r': 48, 'm3c': 69}
MATRICES = {'m2c': (2, 2), 'm2h': (2, 4), 'm4r': (4, 1), 'm3c': (3, 2)}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def check_manifest():
    paths = [p for p in ROOT.rglob('*') if '.git' not in p.relative_to(ROOT).parts]
    require(not any(path.is_symlink() for path in paths), 'unexpected symbolic link')
    present = {path.relative_to(ROOT).as_posix() for path in paths if path.is_file()}
    require(present == FILES | {'SHA256SUMS'}, 'unexpected package contents')
    pending = FILES.copy()
    for line in (ROOT / 'SHA256SUMS').read_text(encoding='ascii').splitlines():
        digest, separator, name = line.partition('  ')
        name = name.removeprefix('./')
        require(separator and name in pending, 'invalid or duplicate manifest entry')
        pending.remove(name)
        actual = hashlib.sha256((ROOT / name).read_bytes()).hexdigest()
        require(actual == digest, f'SHA-256 mismatch: {name}')
    require(not pending, 'incomplete SHA-256 manifest')


def unique_object(pairs):
    result = dict(pairs)
    require(len(result) == len(pairs), 'duplicate JSON key')
    return result


def rational(value):
    if type(value) is int:
        require(len(str(abs(value))) <= 60, 'oversized integer')
    else:
        require(isinstance(value, str) and len(value) <= 60 and
                re.fullmatch(r'-?(?:0|[1-9][0-9]*)(?:/[1-9][0-9]*)?', value),
                'invalid rational entry')
    return Fraction(value)


def octonion_product(left, right):
    if not left or not right:
        return {left + right: 1}
    if left == right:
        return {0: -1}
    for triple in ('124', '235', '346', '457', '561', '672', '713'):
        cycle = list(map(int, triple))
        if left in cycle and right in cycle:
            sign = 1 if cycle[(cycle.index(left) + 1) % 3] == right else -1
            return {sum(cycle) - left - right: sign}
    raise ValueError('missing octonion product')


def matrix_product(size, width, left, right):
    first, unit_left = divmod(left, width)
    second, unit_right = divmod(right, width)
    row, inner = divmod(first, size)
    other, column = divmod(second, size)
    if inner != other:
        return {}
    unit = unit_left ^ unit_right
    negative = unit_left and unit_right and (unit_left == unit_right or
                                            (unit_right - unit_left) % 3 == 2)
    return {width * (size * row + column) + unit: -1 if negative else 1}


def lie_basis(compact):
    """Sparse Gaussian integer matrices keyed by (row, column, power of i)."""
    phase = int(compact)
    diagonal = [{(row, row, phase): 1, (row + 1, row + 1, phase): -1}
                for row in range(2)]
    if not compact:
        return [{(row, col, 0): 1} for row, col in product(range(3), repeat=2)
                if row != col] + diagonal
    for row, col in combinations(range(3), 2):
        diagonal.append({(row, col, 0): 1, (col, row, 0): -1})
        diagonal.append({(row, col, 1): 1, (col, row, 1): 1})
    return diagonal


def bracket(left, right, compact):
    entries = defaultdict(int)
    for (row, inner, first), coeff in left.items():
        for (other, col, second), factor in right.items():
            phase = first ^ second
            value = coeff * factor * (-1 if first and second else 1)
            if inner == other:
                entries[row, col, phase] += value
            if col == row:
                entries[other, inner, phase] -= value
    phase = int(compact)
    diagonal = [entries[0, 0, phase], -entries[2, 2, phase]]
    if compact:
        coords = diagonal + [entries[row, col, part]
                             for row, col in combinations(range(3), 2) for part in (0, 1)]
    else:
        coords = [entries[row, col, 0] for row, col in product(range(3), repeat=2)
                  if row != col] + diagonal
    return dict(enumerate(coords))


def verify_track(name, terms):
    require(isinstance(terms, list) and len(terms) == RANKS[name], f'{name}: wrong rank')
    dimension = 8
    if name in MATRICES:
        size, width = MATRICES[name]
        dimension = size * size * width
    elif name != 'octonion':
        basis = lie_basis(name == 'su3')

    sums = defaultdict(Fraction)
    largest = common = 1
    for index, term in enumerate(terms):
        label = f'{name} term {index}'
        require(isinstance(term, list) and len(term) == 3, f'{label}: expected three factors')
        factors = []
        denominator = 1
        for vector in term:
            require(isinstance(vector, list) and len(vector) == dimension, f'{label}: wrong dimension')
            values = list(map(rational, vector))
            scale = math.lcm(*(value.denominator for value in values))
            require(scale <= 10**12, f'{label}: vector denominator exceeds bound')
            largest = max(largest, scale)
            denominator *= scale
            factors.append([(pos, value) for pos, value in enumerate(values) if value])
            require(factors[-1], f'{label}: zero factor')
        common = math.lcm(common, denominator)
        require(common.bit_length() < 1024, f'{label}: track LCM exceeds bound')
        for (row, first), (col, second), (out, third) in product(*factors):
            sums[row, col, out] += first * second * third

    checked = 0
    for row, col in product(range(dimension), repeat=2):
        if name in MATRICES:
            expected = matrix_product(size, width, row, col)
        elif name == 'octonion':
            expected = octonion_product(row, col)
        else:
            expected = bracket(basis[row], basis[col], name == 'su3')
        for out in range(dimension):
            actual = sums.get((row, col, out), 0)
            wanted = expected.get(out, 0)
            require(actual == wanted, f'{name} ({row},{col},{out}): {actual} != {wanted}')
            checked += 1
    print(f'{name:8} rank={len(terms):2} equations={checked:4} '
          f'max_den={largest:10} lcm_bits={common.bit_length():2}')
    return checked


def main():
    check_manifest()
    raw = (ROOT / 'submission/decomp.json').read_bytes()
    require(len(raw) <= 8 * 1024**2, 'submission exceeds size limit')
    tracks = json.loads(raw.decode('utf-8'), object_pairs_hook=unique_object)
    require(isinstance(tracks, dict) and tracks.keys() == RANKS.keys(), 'wrong track set')
    count = sum(verify_track(name, tracks[name]) for name in RANKS)
    require(count == 16072, 'wrong equation count')
    print(f'PASS: SHA-256 manifest, 7 tracks, {sum(RANKS.values())} terms, {count:,} exact equations')


if __name__ == '__main__':
    try:
        main()
    except (OSError, ValueError, RecursionError) as error:
        sys.exit(f'FAIL: {error}')
