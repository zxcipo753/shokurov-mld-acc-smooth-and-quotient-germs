# Minimal log discrepancies on smooth and finite quotient germs in fixed dimension

Qian Peng and Peiwei Wu  
Version 1.0.0 · December 28, 2026

Correspondence may be addressed to Qian Peng at qianpeng@student.unimelb.edu.au.

## Reading the paper

Open `main.pdf` for the preprint. The self-contained LaTeX source is `main.tex`.
Theorem A gives the geometric result. Theorem B bounds the jet codimension
needed to satisfy a weak or strict inequality on simultaneous orders.
Sections 6 and 7 compare the contact loci with divisorial valuations and
handle varying group orders. Section 8 treats further singularities.

Fix a dimension d ≥ 2 and a set of positive real coefficients satisfying the
descending chain condition (DCC). The ascending chain condition (ACC) concerns
minimal log discrepancies at closed points. A bound on ambient log discrepancy
applies to some prime attaining the minimum, including zero, or to some prime
of negative log discrepancy in the non-log-canonical case.

| Germ | Scope of ACC | Discrepancy bound |
| --- | --- | --- |
| Smooth complex germ or finite quotient | DCC boundaries and ideal products | Uniform in d and the coefficient set, measured on the quotient without any bound on group order |
| Base of a proper small birational morphism from a variety with quotient singularities, including the toric case | DCC boundaries and ideal products with K_X + B real Cartier on the base | Uniform when K_X is also Q-Cartier |
| Normal local complete intersection | DCC ideal products and sums of effective Cartier divisors | Intrinsic on each fixed klt germ, with possible dependence on the germ |

The toric statement allows noninvariant boundaries and ideals. The real-Cartier
condition on K_X + B applies also to Q-Gorenstein toric germs. An isolated
normal local complete intersection of dimension at least four allows arbitrary
effective DCC boundaries. The ideal-adic constancy assertions are uniform for
smooth germs, finite quotients, the indicated Q-Gorenstein small-model cases
and the local complete intersection ideal products.

The argument leaves open the general case of singular Kawamata log terminal
(klt) germs outside these classes and the general questions in positive
characteristic.

## Reproducing the finite checks

Run the following command in the directory containing this file, using
Python 3.9 or later with assertions enabled.

```sh
python3 -I -B verify.py
```

The program uses the standard library, exact arithmetic and fixed sampling
seeds. It needs no network access or input files. A successful run prints a
final PASS line and exits with status zero. The checks illustrate particular
identities and examples. The general results rely on the proofs in the paper.

| Calculation | Coverage in the supplied run |
| --- | --- |
| Projection and specialization | 649 projections and 3,024 joint specializations |
| Prefixes and residues | 372 first cases, 280 second cases and 1,250 preserved root configurations |
| Weights and least-cost induction | 20,160 weight comparisons and 404 projections through six variables |
| Semilinear periods | 4,464 nonpositive pairs and 5,256 positive directions |
| Deletion from successful points | 4,932 weak and 4,884 strict comparisons, including 48 weak equalities |
| Quotient contacts | 4,050 binomial profiles and 12,150 determinant rank checks |
| Sector comparison | 756 transfers, 12,348 row terms and 4,064 truncation comparisons |
| Limiting examples | 80 escaping components, 8,275 sectors for 62 prime orders and 1,156 primitive weight checks |
| Toric boundary | Two small resolutions with respective log discrepancies 1 and 2 for the same valuation |

For the deletion check the program varies the starting threshold for each
nonpositive pair and counts a comparison only when the full point satisfies
the chosen inequality. It recomputes both gains from the threshold and cost
coordinates.

## Building and checking the files

The paper uses the standard article class, Latin Modern, AMS packages,
geometry and hyperref. The bibliography is included in the source. With
Tectonic 0.17.0 and the required TeX resources available, rebuild separately
from the distributed PDF.

```sh
mkdir -p .build
SOURCE_DATE_EPOCH=1798459200 tectonic --keep-logs --outdir .build main.tex
```

Check the distributed files before replacing any of them.

```sh
shasum -a 256 -c SHA256SUMS.txt
```

The manifest covers the five visible files other than itself.
`CITATION.cff` provides the software citation and `.zenodo.json` contains
the preprint metadata. The hidden metadata file is outside the manifest.
