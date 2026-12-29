"""Check the word transformations for the repeated disk, including the degrees.

Each letter is a tuple (curve, degree). Each rewrite tests incidence, and
each pair slide also tests the twists on arbitrary numerical input.  This is
a combinatorial check, not a test of the Floer-theoretic identifications.
"""
from collections import Counter
from itertools import chain

from fibres import intersections, STAR_ARMS


def concat(parts):
    return list(chain.from_iterable(parts))


def twist_action(word, q):
    """Formal changes in divisor and ch_2 for rank and all intersections."""
    n = len(q)
    result = []
    for source in range(n + 1):
        rank = int(source == n)
        h = [int(j == source) for j in range(n)]
        divisor = [0] * n
        delta = 0
        for c, e in reversed(word):
            chi = rank * (e + 1) - h[c]
            divisor[c] -= chi
            delta -= (e + 1) * chi
            h = [h[j] - chi * q[c][j] for j in range(n)]
        result.append((divisor, delta))
    return result


def check_partial_disks(block, q, central, arms, m, total):
    """Solve the upper triangular Euler system before any mutations."""
    word = block * m
    gram = [[int(j == i) if j <= i else -q[a][b]
             for j, (b, _) in enumerate(word)]
            for i, (a, _) in enumerate(word)]
    coeff = []
    multiplicities = [0] * len(q)
    prefixes = []
    for j, (c, e) in enumerate(word):
        k = e + 1 - sum(x * gram[i][j] for i, x in enumerate(coeff))
        coeff.append(k)
        assert sum(x * gram[i][j] for i, x in enumerate(coeff)) == e + 1
        multiplicities[c] += k
        if (j + 1) % len(block):
            continue
        ell = (j + 1) // len(block)
        prefixes.append(multiplicities.copy())
        assert all(multiplicities[c] == ell for c in central)
        pos = len(central)
        for size in arms:
            p = size + 1
            a, r = divmod(ell, p)
            for depth in range(1, p):
                weight = multiplicities[pos]
                assert weight == a * (p - depth) + min(r, p - depth)
                assert 0 <= weight <= total[pos]
                assert (m * weight == ell * total[pos]) == (r == 0)
                pos += 1
        assert pos == len(q)
    assert prefixes[-1] == total
    return prefixes


class Moves:
    def __init__(self, q):
        self.q = q
        self.counts = Counter()

    def rewrite(self, word, pos, size, new, method):
        before = word[pos:pos+size]
        assert len(before) == len(new) == size
        assert twist_action(before, self.q) == twist_action(new, self.q)
        word[pos:pos+size] = new
        self.counts[method] += 1

    def commute(self, word, pos):
        a, b = word[pos:pos+2]
        assert self.q[a[0]][b[0]] == 0
        self.rewrite(word, pos, 2, [b, a], "commute")

    def braid(self, word, pos):
        a, b, c = word[pos:pos+3]
        assert a == c and self.q[a[0]][b[0]] == 1
        self.rewrite(word, pos, 3, [b, a, b], "braid")

    @staticmethod
    def pair_curve(word, pos):
        (c, e), b = word[pos:pos+2]
        assert b == (c, e+1)
        return c

    def left(self, word, pos):
        """A single pair with first letter at pos crosses its predecessor."""
        c = self.pair_curve(word, pos)
        k, e = word[pos-1]
        new = word[pos:pos+2] + [(k, e-self.q[c][k])]
        self.rewrite(word, pos-1, 3, new, "pair left")

    def right(self, word, pos):
        c = self.pair_curve(word, pos)
        k, e = word[pos+2]
        new = [(k, e+self.q[c][k])] + word[pos:pos+2]
        self.rewrite(word, pos, 3, new, "pair right")

    def gather(self, word, key):
        """Stable sort by adjacent orthogonal commutations."""
        for i in range(1, len(word)):
            while i and key(word[i]) < key(word[i-1]):
                self.commute(word, i-1)
                i -= 1

    def triangular(self, word, n):
        """Move the second triangular word to (1)(21)...(n...1)."""
        if n <= 1:
            return
        t = n*(n-1)//2
        simple = word[t:]
        assert len(simple) == n
        prefix = word[:t]
        self.triangular(prefix, n-1)
        word[:t] = prefix
        # j (1 ... n) -> (1 ... n) (j-1)
        for i in reversed(range(t)):
            j = simple.index(word[i]) + 1
            assert 2 <= j <= n and word[i+1:i+n+1] == simple
            for k in range(j-2):
                self.commute(word, i+k)
            self.braid(word, i+j-2)
            for k in range(j, n):
                self.commute(word, i+k)
        # (1 ... n) R_{n-1} -> R_n
        for k in range(n, 1, -1):
            for j in range((k-1)*(k-2)//2):
                self.commute(word, k-1+j)
        assert word == concat(simple[i::-1] for i in range(n))

    def arm(self, word, p):
        n = p-1
        assert len(word) == p*n
        rows = [word[i*n:i*n+n] for i in range(p)]
        assert all(row[1:] == rows[0][1:] for row in rows)
        expected = [rows[0][0][1]+i for i in range(p)]
        assert [row[0][1] for row in rows] == expected
        # Partition by triangular region, preserving each internal order.
        tags = [int(i+j >= n) for i in range(p) for j in range(n)]
        for k in range(1, len(tags)):
            while k and tags[k] < tags[k-1]:
                self.commute(word, k-1)
                tags[k-1], tags[k] = 0, 1
                k -= 1
        t = n*(n+1)//2
        tri = word[t:]
        self.triangular(tri, n)
        word[t:] = tri
        for r in range(1, n):
            mid = t-r*(r+1)//2
            h = r*(r+1)//2
            for j in range(h):
                for k in range(r):
                    self.left(word, mid+2*j-k)
            start = mid-r+2*h  # next 2r letters form the new tail
            for j in range(1, r):
                for k in reversed(range(j)):
                    self.right(word, start+r-j+2*k)
            for k in reversed(range(h+r)):
                self.right(word, mid-r+2*k)
            self.pair_curve(word, mid-r-1)
        occ = Counter(self.pair_curve(word, k) for k in range(0, p*n, 2))
        assert occ == {curve: n-j for j, (curve, _) in enumerate(rows[0])}

    def disk(self, d):
        central = [0] if d <= 3 else [0, 1]
        arms = STAR_ARMS[d] if d <= 3 else (1,)*4
        m = 1+max(arms)
        block = [(0, -1), (0, 0)] + [(j+1, -1) for j in range(sum(arms))]
        if d == 4:
            block = [(0,-2), (0,-1), (2,-1), (3,-1),
                     (1,-2), (1,-1), (4,-1), (5,-1)]
        original = block * m
        word = original.copy()
        offset = 0
        for ix in range(0, len(word), len(block)):
            for part in range(len(central)):
                pos = ix+4*part
                while pos > offset:
                    self.left(word, pos)
                    pos -= 1
                offset += 2
        tail = word[offset:]
        arm_ids = concat([i]*n for i, n in enumerate(arms))
        self.gather(tail, lambda letter: arm_ids[letter[0]-len(central)])
        pos = 0
        for n in arms:
            size = n*(n+1)
            for _ in range(m//(n+1)):
                part = tail[pos:pos+size]
                self.arm(part, n+1)
                tail[pos:pos+size] = part
                pos += size
        assert pos == len(tail)
        result = word[:offset]+tail
        occ = Counter(self.pair_curve(result, j) for j in range(0, len(word), 2))
        b = [occ[c] for c in range(len(self.q))]
        assert twist_action(original, self.q) == twist_action(result, self.q)
        # Check the original product against tensoring by the full divisor.
        assert all(sum(x*y for x, y in zip(row, b)) == 0 for row in self.q)
        assert twist_action(original, self.q) == [([0]*len(b), d) for d in b] + [(b, 0)]
        prefixes = check_partial_disks(block, self.q, central, arms, m, b)
        if d == 2:
            # The chart with two elementary transformations meets E_{1,2}.
            assert prefixes[1][2] == b[2] == 2 and m == 4
        print("d =", d, "partial multiplicities =", prefixes)
        return b


def main():
    for d in range(1, 5):
        q = [[int(c) for c in row] for row in intersections(d, 1)[0].tolist()]
        moves = Moves(q)
        mult = moves.disk(d)
        print("d =", d, "pairs =", mult, "rules =", dict(moves.counts))
    for p in range(2, 11):
        q = [[-2 if i == j else int(abs(i-j) == 1)
              for j in range(p-1)] for i in range(p-1)]
        word = concat([(0, 7+i)] + [(j, 3*j-8) for j in range(1, p-1)]
                      for i in range(p))
        Moves(q).arm(word, p)
    print("All local relations and tensor products verified. Chain tests 2 <= p <= 10.")


if __name__ == "__main__":
    main()
