"""Apply complete optical mask scans from the retained order-7572 sign matrix.

Masks act on real pixel intensities. A signed row s in [-1, 1] uses two
complementary transmissions (1+s)/2 and (1-s)/2. Their rate difference is
s @ image. The binary mode keeps the first n columns of all h donor rows.
At n=h-1 the two-level mode uses n orthogonal rows with fractional transmission.
The binary core replay also uses n rows and retains both photon counts per row.
For 0 < h-n < sqrt(h), grayscale mode gives n peak-normalized orthogonal masks.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
from operator import index
from pathlib import Path

import numpy as np


ARCHIVE = Path(__file__).resolve().parents[2] / "artifacts/hadamard-7572/h7572.npz"
ARCHIVE_SHA256 = "cb0541a9019643d1e76698405c260731458627c01c8516bcb6d4d13c626d6364"
PACKED_SHA256 = "bc3cb6fca9243a6ef01c82de2a446080c8866e0f30d76c0f23ef0508ae5e2e9b"


def load_7572():
    """Return the hash-verified little-endian bit rows, where bit one means -1."""
    if hashlib.sha256(ARCHIVE.read_bytes()).hexdigest() != ARCHIVE_SHA256:
        raise ValueError("the order-7572 archive SHA-256 differs from the certificate")
    with np.load(ARCHIVE, allow_pickle=False) as archive:
        if archive["order"].item() != 7572 or archive["bitorder"].item() != "little":
            raise ValueError("unexpected packed-matrix metadata")
        bits = archive["negative_entry_bits"]
    if bits.shape != (7572, 947) or bits.dtype != np.uint8:
        raise ValueError("unexpected packed-matrix layout")
    if hashlib.sha256(bits).hexdigest() != PACKED_SHA256:
        raise ValueError("the packed sign SHA-256 differs from the certificate")
    bits.setflags(write=False)
    return bits


def _packed_square(packed):
    bits = np.asarray(packed)
    if bits.ndim != 2 or bits.dtype != np.uint8:
        raise ValueError("supply a two-dimensional uint8 array of sign bits")
    order = bits.shape[0]
    if order < 1 or bits.shape[1] != (order + 7) // 8:
        raise ValueError("packed rows must represent a square donor")
    return bits


def _row_slices(rows, batch_rows):
    batch_rows = index(batch_rows)
    if batch_rows < 1:
        raise ValueError("batch_rows must be positive")
    for start in range(0, rows, batch_rows):
        yield slice(start, min(rows, start + batch_rows))


def _core_batches(packed, batch_rows):
    """Dephase the first row and column, then remove them."""
    order = len(packed)
    first = np.unpackbits(packed[0], count=order, bitorder="little")
    column_gauge = 1.0 - 2.0 * (first[1:] ^ first[0])
    for active in _row_slices(order - 1, batch_rows):
        donor = packed[active.start + 1:active.stop + 1]
        bits = np.unpackbits(donor, axis=1, count=order, bitorder="little")
        block = 1.0 - 2.0 * bits[:, 1:]
        block *= column_gauge
        block *= 1.0 - 2.0 * bits[:, :1]
        yield active, block


class FullScan:
    """A tight mask matrix from a supplied bit-packed, already verified Hadamard donor."""

    def __init__(self, packed, pixels, mode="binary", *, batch_rows=64):
        self._bits = _packed_square(packed)
        self.order = len(self._bits)
        self.pixels = index(pixels)
        if not 1 <= self.pixels <= self.order:
            raise ValueError("pixel count must lie between one and the donor order")
        self.mode = mode
        if mode == "binary":
            self.rows = self.order
            self.gram_scale = self.order
            self.signed_levels = (-1.0, 1.0)
        elif mode == "two-level" and self.pixels == self.order - 1:
            self.rows = self.pixels
            self._shift = 1.0 / (math.sqrt(self.order) + 1.0)
            self.gram_scale = self.order / (1.0 + self._shift) ** 2
            self.signed_levels = (-1.0, (1.0 - self._shift) / (1.0 + self._shift))
        elif mode == "grayscale":
            self.rows = self.pixels
            self._cut = self.order - self.pixels
            if not 0 < self._cut**2 < self.order:
                raise ValueError("grayscale requires 0 < order - pixels < sqrt(order)")
            self._prepare_grayscale(batch_rows)
        else:
            raise ValueError("choose binary, grayscale, or two-level with exactly order-1 pixels")

    def _prepare_grayscale(self, batch_rows):
        # The four blocks here are the raw donor signs, before division by sqrt(h).
        d = self._cut
        top = 1.0 - 2.0 * np.unpackbits(self._bits[:d], axis=1, count=self.order,
                                       bitorder="little")
        left = np.unpackbits(self._bits[d:, :(d + 7) // 8], axis=1, count=d, bitorder="little")
        self._left = 1.0 - 2.0 * left
        self._feedback = np.linalg.solve(math.sqrt(self.order) * np.eye(d) - top[:, :d], top[:, d:])
        low, high = math.inf, -math.inf
        for _, block in self._repaired_batches(batch_rows):
            low = min(low, float(block.min()))
            high = max(high, float(block.max()))
        self._peak = max(-low, high)
        self.gram_scale = self.order / self._peak**2
        self.signed_range = (low / self._peak, high / self._peak)
        self.signed_levels = None

    def _cropped_batches(self, batch_rows):
        for active in _row_slices(self.rows, batch_rows):
            bits = np.unpackbits(self._bits[self._cut + active.start:self._cut + active.stop],
                                 axis=1, count=self.order, bitorder="little")
            yield active, 1.0 - 2.0 * bits[:, self._cut:]

    def _repaired_batches(self, batch_rows):
        for active, block in self._cropped_batches(batch_rows):
            block += np.einsum("ik,kj->ij", self._left[active], self._feedback)
            yield active, block

    def batches(self, batch_rows=64):
        """Yield successive (row slice, signed mask block) pairs in physical order."""
        if self.mode == "binary":
            for active in _row_slices(self.rows, batch_rows):
                bits = np.unpackbits(self._bits[active], axis=1, count=self.pixels,
                                     bitorder="little")
                yield active, 1.0 - 2.0 * bits
        elif self.mode == "grayscale":
            for active, block in self._repaired_batches(batch_rows):
                block /= self._peak
                yield active, block
        else:
            for active, block in _core_batches(self._bits, batch_rows):
                # C.T C=hI-J. Subtracting shift*J gives Gram hI.
                block -= self._shift
                block /= 1.0 + self._shift
                yield active, block

    def forward(self, image, batch_rows=64):
        """Return the expected vector of complementary measurement differences."""
        image = np.asarray(image, dtype=np.float64)
        if image.shape != (self.pixels,):
            raise ValueError("image length must equal the number of pixels")
        rates = np.empty(self.rows)
        if self.mode == "grayscale":
            # Apply (D+C Y)x in factored form after the one-time peak search.
            feedback = self._feedback @ image
            for active, crop in self._cropped_batches(batch_rows):
                rates[active] = np.einsum("ij,j->i", crop, image) + self._left[active] @ feedback
            return rates / self._peak
        for active, masks in self.batches(batch_rows):
            rates[active] = np.einsum("ij,j->i", masks, image)
        return rates

    def reconstruct(self, differences, batch_rows=64):
        """Backproject differences and divide by the exact column Gram scale."""
        differences = np.asarray(differences, dtype=np.float64)
        if differences.shape != (self.rows,):
            raise ValueError("supply one difference per mask row")
        result = np.zeros(self.pixels)
        if self.mode == "grayscale":
            for active, crop in self._cropped_batches(batch_rows):
                result += np.einsum("i,ij->j", differences[active], crop)
            result += self._feedback.T @ (self._left.T @ differences)
            return result / (self._peak * self.gram_scale)
        for active, masks in self.batches(batch_rows):
            result += np.einsum("i,ij->j", differences[active], masks)
        return result / self.gram_scale

    def variance_factors(self):
        """Ratios against an ideal n-mask sign scan at the same total exposure.

        With independent shot and additive read noise, exposure per polarity is
        n/rows times that of the reference. Photon variance of a rate difference
        scales as 1/t, and equal independent read variances scale as 1/t**2.
        """
        exposure_ratio = self.rows / self.pixels  # reference time / actual time
        shot = self.rows / self.gram_scale
        return {"shot": shot, "read": shot * exposure_ratio}


class BinaryCoreScan:
    """Photon counts on both polarities of each row of an order-(h-1) binary core."""

    def __init__(self, packed):
        self._bits = _packed_square(packed)
        self.order = len(self._bits)
        self.pixels = self.order - 1
        if not self.pixels:
            raise ValueError("the donor must contain at least two rows")

    def expected_counts(self, image, exposure=1.0, batch_rows=64):
        """Return the mean counts for a static scene, without background or read noise."""
        image = np.asarray(image, dtype=np.float64)
        if image.shape != (self.pixels,) or not np.isfinite(image).all() or np.any(image < 0):
            raise ValueError("supply one finite nonnegative photon rate per pixel")
        if not np.isfinite(exposure) or exposure <= 0:
            raise ValueError("exposure must be positive and finite")
        difference = np.empty(self.pixels)
        for active, masks in _core_batches(self._bits, batch_rows):
            difference[active] = np.einsum("ij,j->i", masks, image)
        total = image.sum()
        # Clip only a possible roundoff excursion when a polarity sees a dark field.
        difference = np.clip(difference, -total, total)
        return (total + difference) * (exposure / 2), (total - difference) * (exposure / 2)

    def reconstruct_counts(self, positive, negative, exposure=1.0, batch_rows=64):
        """Recover contrasts from differences and the total intensity from pair sums."""
        positive = np.asarray(positive, dtype=np.float64)
        negative = np.asarray(negative, dtype=np.float64)
        for counts in (positive, negative):
            if counts.shape != (self.pixels,) or not np.isfinite(counts).all() or np.any(counts < 0):
                raise ValueError("supply one finite nonnegative count per polarity per row")
        if not np.isfinite(exposure) or exposure <= 0:
            raise ValueError("exposure must be positive and finite")
        difference = (positive - negative) / exposure
        estimate = np.zeros(self.pixels)
        for active, masks in _core_batches(self._bits, batch_rows):
            estimate += np.einsum("i,ij->j", difference[active], masks)
        estimate /= self.order
        estimate -= estimate.mean()
        estimate += (positive + negative).mean() / (exposure * self.pixels)
        return estimate


def synthesize_padded_counts(positive, negative, rng):
    """Turn h-1 binary pairs into h pairs at (h-1)/h of the original exposure.

    The omitted all-open/all-dark pair is placed first. Its all-open count is the
    sum of every discarded photon. Independent Poisson splitting gives exactly
    the padded scan law for static illumination, zero background and no read noise.
    """
    positive = np.asarray(positive)
    negative = np.asarray(negative)
    if positive.ndim != 1 or not positive.size or positive.shape != negative.shape:
        raise ValueError("supply two equal nonempty vectors of photon counts")
    for counts in (positive, negative):
        if not np.issubdtype(counts.dtype, np.integer) or np.any(counts < 0):
            raise ValueError("observed photon counts must be nonnegative integers")
        if np.any(counts > np.iinfo(np.int64).max):
            raise ValueError("photon counts must fit in a signed 64-bit integer")
    positive = positive.astype(np.int64, copy=False)
    negative = negative.astype(np.int64, copy=False)
    probability = len(positive) / (len(positive) + 1)
    kept_positive = rng.binomial(positive, probability)
    kept_negative = rng.binomial(negative, probability)
    all_open = sum(map(int, positive - kept_positive)) + sum(map(int, negative - kept_negative))
    if all_open > np.iinfo(np.int64).max:
        raise ValueError("the synthesized all-open count exceeds the signed 64-bit range")
    return np.r_[all_open, kept_positive], np.r_[0, kept_negative]


def _poisson_core_replay(packed, image, batch_rows):
    scan = BinaryCoreScan(packed)
    exposure = 100.0
    seed = 7571
    rng = np.random.default_rng(seed)
    means = scan.expected_counts(image, exposure, batch_rows)
    noiseless = scan.reconstruct_counts(*means, exposure, batch_rows)
    positive, negative = (rng.poisson(mean) for mean in means)
    reconstructed = scan.reconstruct_counts(positive, negative, exposure, batch_rows)
    padded_plus, padded_minus = synthesize_padded_counts(positive, negative, rng)
    n = scan.pixels
    model_mse = (image.sum() / exposure) * ((1 - 1 / n) / scan.order + 1 / n**3)
    return {
        "complementary_exposures": 2 * n,
        "signed_levels": [-1, 1],
        "noise_model": "independent Poisson counts, static scene, zero background and read noise",
        "exposure_per_polarity": exposure,
        "noise_seed": seed,
        "max_abs_noiseless_reconstruction_error": float(np.max(np.abs(noiseless - image))),
        "observed_noisy_rms_error": float(np.sqrt(np.mean((reconstructed - image) ** 2))),
        "predicted_rms_error": math.sqrt(model_mse),
        "synthetic_padded_rows": len(padded_plus),
        "synthetic_padded_exposure_per_polarity": exposure * n / scan.order,
        "synthetic_all_open_count": int(padded_plus[0]),
        "expected_all_open_count": float(exposure * n / scan.order * image.sum()),
        "synthetic_all_dark_count": int(padded_minus[0]),
    }


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pixels", type=int, default=7571, metavar="1..7572")
    parser.add_argument("--batch-rows", type=int, default=64)
    parser.add_argument("--grayscale", action="store_true",
                        help="also run the square grayscale crop for 0 < 7572-pixels < sqrt(7572)")
    args = parser.parse_args(argv)
    if not 1 <= args.pixels <= 7572:
        parser.error("--pixels must lie between one and 7572")
    if args.batch_rows < 1:
        parser.error("--batch-rows must be positive")
    if args.grayscale and not 0 < (7572 - args.pixels)**2 < 7572:
        parser.error("--grayscale requires 0 < 7572 - pixels < sqrt(7572)")
    packed = load_7572()
    image = np.random.default_rng(7572).uniform(0.1, 1.0, args.pixels)
    report = {"donor_order": 7572, "pixels": args.pixels,
              "packed_sha256": PACKED_SHA256, "scans": {}}
    modes = ("binary", "two-level") if args.pixels == 7571 else ("binary",)
    if args.grayscale:
        modes += ("grayscale",)
    for mode in modes:
        scan = FullScan(packed, args.pixels, mode, batch_rows=args.batch_rows)
        rates = scan.forward(image, args.batch_rows)
        error = scan.reconstruct(rates, args.batch_rows) - image
        report["scans"][mode] = {
            "complementary_exposures": 2 * scan.rows,
            "column_gram_scale": scan.gram_scale,
            "max_abs_reconstruction_error": float(np.max(np.abs(error))),
            "relative_l2_reconstruction_error": float(np.linalg.norm(error) / np.linalg.norm(image)),
            "variance_factors_at_equal_total_exposure": scan.variance_factors(),
        }
        if mode == "grayscale":
            report["scans"][mode]["signed_range"] = scan.signed_range
        else:
            report["scans"][mode]["signed_levels"] = scan.signed_levels
    if args.pixels == 7571:
        report["scans"]["binary-core-both-counts"] = _poisson_core_replay(packed, image, args.batch_rows)
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
