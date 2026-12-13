# New Upper Bounds on the Smallest Complete Caps $t_2(4, q)$ ($q \in \{37, 41\}$) and $t_2(3, q)$ ($q \in \{109, 113, 127, 131, 137\}$) in Finite Projective Spaces

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25146071.svg)](https://doi.org/10.5281/zenodo.25146071)

Explicit, machine-verified complete $n$-caps in finite projective spaces $\mathrm{PG}(N, q)$ that tighten seven published upper bounds on the minimum complete-cap size $t_2(N, q)$ for $(N, q) \in \{(4, 37), (4, 41), (3, 109), (3, 113), (3, 127), (3, 131), (3, 137)\}$.

## Main Results

A **$k$-cap** in $\mathrm{PG}(N, q)$ is a set $K$ of $k$ projective points, no three of which are collinear. A cap $K$ is **complete** if it is not properly contained in any $(k+1)$-cap, equivalently if every external point $x \in \mathrm{PG}(N, q) \setminus K$ lies on at least one secant line spanned by two distinct points of $K$. The minimum size of a complete cap in $\mathrm{PG}(N, q)$ is denoted $t_2(N, q)$.

Every explicit point set below establishes a strict improvement over the corresponding smallest-known published upper bounds in Tables 2 and 4 of Bartoli, Davydov, Kreshchuk, Marcugini, and Pambianco (`arXiv:1610.09656`, Section 1; companion journal article *Ars Combinatoria* **147** (2019), 87–96). Specifically, every $\mathrm{PG}(3, q)$ entry below tightens a bold-font record in Table 2 (surpassing earlier bounds in Davydov–Faina–Marcugini–Pambianco, *J. Geometry* **94**, 2009, and Platoni, *J. Algebra Appl.* **13**, 2014), while both $\mathrm{PG}(4, q)$ entries tighten the smallest-known bounds in Table 4 (within the range $17 \le q \in L_4$ surpassing earlier constructions such as Faina–Pasticci–Schmidt, *Ars Combinatoria* **105**, 2012):

| Space | $|\mathrm{PG}(N, q)|$ | Prior Upper Bound | **New Upper Bound** | **Delta** | Prior Record Source | Explicit Witness |
|---|---:|---:|---:|---:|---|---|
| `PG(4, 37)` | 1,926,221 | 935 | **922** | **-13** | BDKMP 2016 Table 4 (arXiv:1610.09656) | [`caps/pg4_q37_k922.txt`](caps/pg4_q37_k922.txt) |
| `PG(4, 41)` | 2,896,405 | 1106 | **1101** | **-5** | BDKMP 2016 Table 4 (arXiv:1610.09656) | [`caps/pg4_q41_k1101.txt`](caps/pg4_q41_k1101.txt) |
| `PG(3, 109)` | 1,307,020 | 447 | **444** | **-3** | BDKMP 2016 Table 2 (arXiv:1610.09656) | [`caps/pg3_q109_k444.txt`](caps/pg3_q109_k444.txt) |
| `PG(3, 113)` | 1,455,780 | 466 | **465** | **-1** | BDKMP 2016 Table 2 (arXiv:1610.09656) | [`caps/pg3_q113_k465.txt`](caps/pg3_q113_k465.txt) |
| `PG(3, 127)` | 2,064,640 | 536 | **529** | **-7** | BDKMP 2016 Table 2 (arXiv:1610.09656) | [`caps/pg3_q127_k529.txt`](caps/pg3_q127_k529.txt) |
| `PG(3, 131)` | 2,265,384 | 560 | **547** | **-13** | BDKMP 2016 Table 2 (arXiv:1610.09656) | [`caps/pg3_q131_k547.txt`](caps/pg3_q131_k547.txt) |
| `PG(3, 137)` | 2,590,260 | 583 | **578** | **-5** | BDKMP 2016 Table 2 (arXiv:1610.09656) | [`caps/pg3_q137_k578.txt`](caps/pg3_q137_k578.txt) |

### Theorem (New Constructive Upper Bounds on $t_2(4, q)$ and $t_2(3, q)$)

Explicit coordinate sets in [`caps/`](caps/) establish:

$$t_2(4, 37) \le 922, \qquad t_2(4, 41) \le 1101, \qquad t_2(3, 109) \le 444, \qquad t_2(3, 113) \le 465, \qquad t_2(3, 127) \le 529, \qquad t_2(3, 131) \le 547, \qquad t_2(3, 137) \le 578.$$

Each bound is constructive and verified exhaustively over the entire projective space $\mathrm{PG}(N, q)$. These seven spaces are disjoint from the fourteen earlier improvements in VerifyHash Release `135` (`(4, 17), (4, 19), (4, 23), (3, 61), (3, 71)`, `10.5281/zenodo.25141804`), VerifyHash Release `136` (`(4, 29), (3, 79), (3, 83), (3, 97), (3, 101)`, `10.5281/zenodo.25142426`), and VerifyHash Release `143` (`(4, 31), (3, 73), (3, 103), (3, 107)`).

## Coding-Theoretic Corollaries (Quasi-Perfect Linear Codes with $d = 4$, $r = 2$)

Viewing the $n$ normalized projective representatives of a complete $n$-cap $K \subset \mathrm{PG}(N, q)$ as the columns of an $(N+1) \times n$ parity-check matrix $H$ over $\mathbb{F}_q$:

1. **Full redundancy:** Completeness implies $\langle K \rangle = \mathrm{PG}(N, q)$, so $\operatorname{rank}_{\mathbb{F}_q}(H) = N + 1$ and $\mathcal{C} = \ker(H)$ is a $q$-ary linear $[n, n - N - 1, d]_q$ code (Almost MDS for $N = 3$).
2. **Minimum distance $d(\mathcal{C}) = 4$:** No three columns of $H$ are linearly dependent ($d \ge 4$), and every witness contains an explicit pair of intersecting secant lines yielding a weight-4 codeword in $\ker(H)$ ($d = 4$).
3. **Covering radius $r(\mathcal{C}) = 2$ (quasi-perfect):** Every nonzero syndrome in $\mathbb{F}_q^{N+1}$ is either a scalar multiple of a column of $H$ (weight 1) or a linear combination of two columns of $H$ (weight 2), attaining the sphere-packing lower bound $r(\mathcal{C}) = \lfloor (d-1)/2 \rfloor + 1 = 2$ (see Cohen–Karpovsky–Mattson–Schatz, *IEEE Trans. Inform. Theory* **31**, 1985).
4. **Covering density $\mu(\mathcal{C})$:** Following Cohen, Lobstein, and Sloane (*IEEE Trans. Inform. Theory* **32**, 1986), the covering density is

$$\mu(\mathcal{C}) = \frac{1}{q^{N+1}} \sum_{i=0}^{2} (q-1)^i \binom{n}{i} = \frac{1 + n(q-1) + \binom{n}{2}(q-1)^2}{q^{N+1}}.$$

All seven complete caps reduce the covering density $\mu(\mathcal{C})$ relative to the corresponding prior record cap sizes:

| Space | Linear Code $[n, k, d]_q$ | Covering Radius $r$ | Prior $\mu(\mathcal{C})$* | **New $\mu(\mathcal{C})$** | Min Secant Mult. | Max Secant Mult. | Mean Secant Mult. |
|---|---|---:|---:|---:|---:|---:|---:|
| `PG(4, 37)` | `[922, 917, 4]_37` | `2` | `8.161138` | **`7.935661`** | `1` | `24` | `7.939` |
| `PG(4, 41)` | `[1101, 1096, 4]_41` | `2` | `8.439326` | **`8.363161`** | `1` | `26` | `8.366` |
| `PG(3, 109)` | `[444, 440, 4]_109` | `2` | `8.237054` | **`8.126740`** | `1` | `25` | `8.129` |
| `PG(3, 113)` | `[465, 461, 4]_113` | `2` | `8.335810` | **`8.300035`** | `1` | `24` | `8.302` |
| `PG(3, 127)` | `[529, 525, 4]_127` | `2` | `8.750395` | **`8.523125`** | `1` | `26` | `8.525` |
| `PG(3, 131)` | `[547, 543, 4]_131` | `2` | `8.982212` | **`8.569663`** | `1` | `27` | `8.571` |
| `PG(3, 137)` | `[578, 574, 4]_137` | `2` | `8.907751` | **`8.755486`** | `1` | `26` | `8.757` |

*Note: `Prior μ(C)` is computed directly from the corresponding prior upper-bound cap size $n$ via the covering-density formula above.*

## Witness Format

Each file in [`caps/`](caps/) stores one canonical projective representative per line as $N+1$ space-separated integers in $\{0, 1, \dots, q-1\}$, normalized so that the first nonzero coordinate equals $1$, sorted in lexicographic order. Metadata, exact algebraic invariants, and SHA-256 digests are indexed in [`caps/index.json`](caps/index.json).

## Independent Verification

Run the standalone zero-dependency Python 3 verifier:

```bash
sha256sum -c SHA256SUMS
python3 verify_caps.py
```

For every witness in `caps/index.json`, `verify_caps.py` independently checks:
- File SHA-256 integrity, cardinality $n$, and canonical projective normalization over $\mathbb{F}_q$.
- Full projective span $\operatorname{rank}_{\mathbb{F}_q}(H) = N + 1$ by exact Gaussian elimination over $\mathbb{F}_q$.
- Exact cap property (no 3 collinear points) by enumerating all $\binom{n}{2}(q-1)$ non-endpoint points on all secant lines of $K$.
- Exact completeness over all $|\mathrm{PG}(N, q)| - n$ external points and exact secant-multiplicity / covering-density invariants.
- Exact minimum distance $d = 4$ via an explicit weight-4 codeword in $\ker(H)$.
- Two fail-closed mutation controls: deleting the last point must violate completeness, and substituting a collinear point on a secant must violate the cap property.

## References

1. D. Bartoli, A. A. Davydov, A. A. Kreshchuk, S. Marcugini, F. Pambianco, *"Tables, bounds and graphics of the smallest known sizes of complete caps in the spaces $\mathrm{PG}(3,q)$ and $\mathrm{PG}(4,q)$"*, `arXiv:1610.09656` [math.CO] (2016); companion journal article *"New upper bounds on the smallest size of a complete cap in the spaces $\mathrm{PG}(3,q)$ and $\mathrm{PG}(4,q)$"*, *Ars Combinatoria* **147** (2019), 87–96.
2. A. A. Davydov, G. Faina, S. Marcugini, F. Pambianco, *"On sizes of complete caps in projective spaces $\mathrm{PG}(n,q)$ and arcs in planes $\mathrm{PG}(2,q)$"*, *Journal of Geometry* **94** (2009), 31–58.
3. G. Faina, F. Pasticci, L. Schmidt, *"Small complete caps in Galois spaces"*, *Ars Combinatoria* **105** (2012), 299–303.
4. I. Platoni, *"Complete caps in $\mathrm{AG}(3,q)$ from elliptic curves"*, *Journal of Algebra and Its Applications* **13** (2014), 1450050.
5. G. D. Cohen, M. G. Karpovsky, H. F. Mattson Jr., J. R. Schatz, *"Covering radius — survey and recent results"*, *IEEE Transactions on Information Theory* **31** (1985), 328–343.
6. G. D. Cohen, A. C. Lobstein, N. J. A. Sloane, *"Further results on the covering radius of codes"*, *IEEE Transactions on Information Theory* **32** (1986), 680–694.
