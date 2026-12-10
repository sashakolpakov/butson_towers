"""Verify the partial row-set inventory and count intersections of order-16 Hadamard bases."""
from argparse import ArgumentParser
from array import array
from collections import Counter, defaultdict
from itertools import combinations
import json
from math import comb, factorial
from pathlib import Path
import subprocess


DATA = Path(__file__).resolve().parents[1] / "data"
INVENTORY = DATA / "hadamard-sixteen-subset-orbits.json"
SEEDS = DATA / "mckay-hadamard-order16.txt"
WIDTH = 16
FULL = (1 << WIDTH) - 1
GROUP = (1 << WIDTH) * factorial(WIDTH)


def subset(rows, mask):
    return [x for i, x in enumerate(rows) if mask & (1 << i)]


def generator_images(rows, generator):
    """Check both signed permutations, then tabulate their action on the row masks."""
    r, c = generator[:WIDTH], generator[WIDTH:]
    for perm in (r, c):
        if sorted(map(abs, perm)) != list(range(1, WIDTH+1)):
            raise ValueError("invalid signed permutation")
    for i, image_row in enumerate(r):
        for j, image_column in enumerate(c):
            source_bit = (rows[i] >> j) & 1
            image_bit = (rows[abs(image_row)-1] >> (abs(image_column)-1)) & 1
            if source_bit ^ (image_row < 0) ^ (image_column < 0) != image_bit:
                raise ValueError("generator does not preserve its seed matrix")
    image = array("H", [0]) * (1 << WIDTH)
    point = [1 << (abs(v)-1) for v in r]
    for m in range(1, 1 << WIDTH):
        lowest = m & -m
        image[m] = image[m ^ lowest] | point[lowest.bit_length()-1]
    return image


def check_incidence(seeds, data):
    classes = data["classes"]
    recorded = {}
    for c, partial in enumerate(classes):
        for i, mask in partial["representatives"]:
            if mask.bit_count() != partial["size"] or (i, mask) in recorded:
                raise ValueError("invalid subset representative")
            recorded[i, mask] = c
    counts = [[0] * len(seeds) for _ in classes]
    if len(data["full_generators"]) != len(seeds):
        raise ValueError("wrong number of generator lists")
    for i, (rows, generators) in enumerate(zip(seeds, data["full_generators"])):
        maps = [generator_images(rows, gen) for gen in generators]
        seen = bytearray(1 << WIDTH)
        for mask in range(1, 1 << WIDTH):
            if seen[mask]:
                continue
            c = recorded.pop((i, mask))
            orbit = [mask]
            seen[mask] = 1
            for current in orbit:
                for transform in maps:
                    image = transform[current]
                    if not seen[image]:
                        seen[image] = 1
                        orbit.append(image)
            counts[c][i] += len(orbit)
    if recorded or counts != [c["incidence"] for c in classes]:
        raise ValueError("the listed subset orbits do not partition the masks with their stated incidence")


def fingerprint(rows):
    """Even row products have invariant absolute sum under signed row and coordinate permutations."""
    products = [0] * (1 << len(rows))
    profile = Counter()
    for m in range(1, 1 << len(rows)):
        bit = m & -m
        products[m] = products[m ^ bit] ^ rows[bit.bit_length()-1]
        size = m.bit_count()
        if size % 2 == 0:
            weight = products[m].bit_count()
            profile[size, min(weight, WIDTH-weight)] += 1
    return len(rows), tuple(sorted(profile.items()))


def check_isomorphisms(seeds, classes, executable):
    """Test all stabilizer sizes, positive identifications, and possible fingerprint collisions."""
    tests, expected = [], []

    def add(a, b, one, result):
        values = " ".join(format(x, "x") for x in a+b)
        tests.append(f"{len(a)} {int(one)} {values}")
        expected.append((one, result))

    groups = defaultdict(list)
    for partial in classes:
        sets = [subset(seeds[i], mask) for i, mask in partial["representatives"]]
        first = sets[0]
        add(first, first, False, partial["stabilizer"])
        for other in sets[1:]:
            add(first, other, True, True)
        profile = fingerprint(first)
        for other in groups[profile]:
            add(first, other, True, False)
        groups[profile].append(first)
    result = subprocess.run([executable], input="\n".join(tests)+"\n", text=True,
                            capture_output=True, check=True)
    values = [int(x) for x in result.stdout.split()]
    if len(values) != len(expected):
        raise ValueError("missing isomorphism checks")
    for index, (value, (one, target)) in enumerate(zip(values, expected)):
        if (bool(value) if one else value) != target:
            raise ValueError(f"incorrect class or stabilizer on replay query {index}")


def verify_inventory(inventory=INVENTORY, *, isomorphisms=None):
    data = json.loads(Path(inventory).read_text())
    seeds = [[int(x, 16) for x in line.split()] for line in SEEDS.read_text().splitlines()]
    if data["schema"] != "order-sixteen-subset-orbits-v1" or len(seeds) != 5:
        raise ValueError("incorrect inventory or seed list")
    for rows in seeds:
        if len(rows) != WIDTH or any((a^b).bit_count() != 8 for a, b in combinations(rows, 2)):
            raise ValueError("incorrect Hadamard representative")
    check_incidence(seeds, data)
    classes = data["classes"]
    if isomorphisms is not None:
        check_isomorphisms(seeds, classes, isomorphisms)
    sizes = [0] * len(seeds)
    for c in classes:
        if c["size"] == WIDTH:
            sizes[c["incidence"].index(1)] = GROUP // c["stabilizer"]
    if not all(sizes):
        raise ValueError("missing full-matrix class")
    total = sum(sizes)
    moments = [total * total] + [0] * WIDTH
    for c in classes:
        count, mod = divmod(GROUP, c["stabilizer"])
        if mod:
            raise ValueError("nonintegral orbit size")
        completions, mod = divmod(sum(n*a for n, a in zip(sizes, c["incidence"])), count)
        if mod:
            raise ValueError("nonintegral extension multiplicity")
        moments[c["size"]] += count * completions**2
    pairs = [0] * (WIDTH+1)
    for t in range(WIDTH, -1, -1):
        pairs[t] = moments[t] - sum(comb(j,t)*pairs[j] for j in range(t+1, WIDTH+1))
    if min(pairs) < 0 or sum(pairs) != total**2 or pairs[-1] != total:
        raise ValueError("invalid overlap counts")
    if (1 << (WIDTH-1))*moments[1] != (WIDTH*total)**2:
        raise ValueError("singleton incidence check failed")
    return total, pairs


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--inventory", type=Path, default=INVENTORY, help="subset-orbit certificate")
    parser.add_argument("--isomorphisms", type=Path, help="compiled check_sixteen_row_subset_isomorphisms")
    args = parser.parse_args()
    total, counts = verify_inventory(args.inventory, isomorphisms=args.isomorphisms.resolve() if args.isomorphisms else None)
    print(f"{total} order-sixteen bases; ordered pair counts by intersection size, zero through sixteen:")
    print(counts)
