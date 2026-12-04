# Three real sign matrices modulo 128

Each file in this directory contains all the rows of a square sign matrix. The verification requires Python 3.10 or later with its standard library. Copy this directory to run it independently of the construction code.

From this directory, check the order-5756 matrix with

```sh
python3 verify.py 5756
```

Run `python3 verify.py` to check all three matrices. Each line of the output gives the two Gram checks, the largest absolute off-diagonal entry on each side, and the digest of the uncompressed signed matrix.

| Order | XZ bytes | Unordered row pairs | Unordered column pairs | Largest absolute inner product on either side |
|---:|---:|---:|---:|---:|
| 2876 | 36,840 | 4,134,250 | 4,134,250 | 2816 |
| 5756 | 87,600 | 16,562,890 | 16,562,890 | 5632 |
| 6268 | 126,280 | 19,640,778 | 19,640,778 | 6144 |

## Encoding and verification

XZ decompression yields exactly $n\lceil n/8\rceil$ bytes. Row $i$, indexed from zero, occupies bytes $i\lceil n/8\rceil$ through $(i+1)\lceil n/8\rceil-1$. Within a row, column $j$ occupies bit $j\bmod8$ of byte $\lfloor j/8\rfloor$, counting from the least significant bit. A set bit means $+1$, a clear bit means $-1$, and the unused high bits in the last byte of each row are zero.

The manifest records three SHA-256 digests for each order. They cover the XZ file, the decompressed packed rows, and the full row-major matrix with one signed byte per entry. In the last encoding $+1$ is byte `01` and $-1$ is byte `ff`.

The verifier reconstructs every column from the stored rows. For two lines whose bit patterns differ in $d$ positions, the ordinary inner product is $n-2d$. The script checks divisibility by 128 for every unordered pair of distinct rows and every unordered pair of distinct columns. Diagonal products equal $n$ because each line consists of $n$ signs.

The repository generates the rows of order 5756 in [final_mod128.py](../../code/final_mod128.py) and the rows of orders 2876 and 6268 in [modular_goethals_seidel.py](../../code/modular_goethals_seidel.py).
