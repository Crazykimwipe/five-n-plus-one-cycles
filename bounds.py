"""Compute the reciprocal-block threshold with exact integer arithmetic."""
import sys


def threshold(k_max):
    power = 1
    largest = 0
    witness = 0
    for k in range(1, k_max + 1):
        power *= 5
        upper = 1 << power.bit_length()
        ratio = k * upper // (5 * (upper - power))
        if ratio > largest:
            largest, witness = ratio, k
    return largest + 1, witness


if __name__ == "__main__":
    limit = int(sys.argv[1])
    if limit < 1:
        raise SystemExit("the odd-period bound must be positive")
    m, witness = threshold(limit)
    if limit == 21305:
        assert (m, witness) == (48821971, 17302)
        assert (5 ** (limit + 1)).bit_length() == 49471
    print(m)
