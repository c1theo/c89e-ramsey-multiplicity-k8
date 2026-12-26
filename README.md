# Exact Upper Bound on the Ramsey Multiplicity Constant of $K_8$ ($C_{89e}$)

This repository contains a self-contained, zero-float exact rational certificate and two
algorithmically independent Python 3 standard-library verifiers proving:

$$
C_{89e} \le 0.630579272482605 \cdot 2^{-27}
$$

via a 4,096-block step graphon $W$ on $(u_{\mathrm{low}}, u_3, z_{\mathrm{low}}, h, t) \in \mathbb{F}_2^3 \times \mathbb{F}_2 \times \mathbb{F}_2^3 \times \mathbb{F}_2 \times \mathcal{E}$, where $\mathcal{E} \subset \mathbb{F}_2^5$ denotes the 16 even-weight binary words of length 5.

## Summary of Result

- **Prior upper bound (`[Sha2026-89e]`):** $0.630994008288546 \cdot 2^{-27}$ (8,192 equal blocks).
- **New upper bound (`[Col2026-89e]`):** $0.630579272482605 \cdot 2^{-27}$ (**4,096 equal blocks**, half as many blocks).
- **Exact rational value:** $F_8(W) \cdot 2^{27} = 0.630579272482604799105600960266\ldots$ (exact 173-digit reduced numerator and denominator stored in `cert_c89e_col2026.json`).
- **Improvement over `[Sha2026-89e]`:** $-0.000414735805941 \cdot 2^{-27}$.
- **Polynomial compactness:** Exact integer polynomial in four rational parameters $(p_0, p_2, r_0, r_1)$ with 803 red terms and 425 blue terms over exact denominator $2^{37}$.

## Graphon Definition

Label the 4,096 equal-measure blocks by $(u, z, t) \in \mathbb{F}_2^4 \times \mathbb{F}_2^4 \times \mathcal{E}$, writing $u = (u_{\mathrm{low}}, u_3)$ and $z = (z_{\mathrm{low}}, h)$ with $u_{\mathrm{low}}, z_{\mathrm{low}} \in \mathbb{F}_2^3$ and $u_3, h \in \mathbb{F}_2$. For a pair of blocks with differences $(du_{\mathrm{low}}, du_3, dz_{\mathrm{low}}, dh, dt)$, let

$$
f = (du_{\mathrm{low}} \cdot dz_{\mathrm{low}}) + (du_3 \cdot dh) + [|dt| = 2] + [dz \ne 0] \pmod{2}.
$$

The base colouring assigns red density $1$ when $f = 0$ (including inside blocks, where $du = dz = dt = 0$) and red density $0$ (pure blue) when $f = 1$.

- **Cross-fiber pairs ($dz_{\mathrm{low}} \ne 0$):** Unmodified hard base colouring $f$ (zero fractional cross-fiber edges).
- **In-fiber pairs ($dz_{\mathrm{low}} = 0$):** Exactly four active classes are recoloured with exact rational densities:
  1. $dh = 1$, $du_3 = 0$, $|dt| = 0$ (base blue, $f = 1$): red density $p_0 = 1763727 / 5000000 = 0.3527454$.
  2. $dh = 1$, $du_3 = 1$, $|dt| = 2$ (base blue, $f = 1$): red density $p_2 = 735703 / 5000000 = 0.1471406$.
  3. $dh = 0$, $du_3 = 0$, $|dt| = 4$ (base red, $f = 0$): blue density $r_0 = 1197963 / 10000000 = 0.1197963$.
  4. $dh = 0$, $du_3 = 1$, $|dt| = 4$ (base red, $f = 0$): blue density $r_1 = 65251 / 10000000 = 0.0065251$.

All other in-fiber pairs keep their hard base colouring ($0$ or $1$). See `PROOF.md` for the full mathematical proof of the graphon upper bound, exact symmetry reductions, and independent verification architecture.

## Reproduction and Verification

Both verifiers use pure Python 3 standard library only, zero floating-point literals, zero `/` division operators, zero `assert` statements, strict JSON float/constant rejection, and independently recompute all 803 red and 425 blue exact integer polynomial coefficients from scratch:

```bash
python -B -O -I -S audit_verifiers_ast.py
python -B -O -I -S verify_c89e_v1.py
python -B -O -I -S verify_c89e_v2.py
python crosscheck_mpmath_80.py
python test_negative_controls.py
```

### Files

- `cert_c89e_col2026.json`: Exact integer polynomial, rational rates, exact rational evaluations, and positive controls ($W_0$ base graphon matching `[Sha2026-89e]` bit-for-bit, and unreduced 128-block $K_4$ calibration).
- `verify_c89e_v1.py`: Verifier V1 (`fractions.Fraction`, head-anchored $z_0 = 0$ same-shift orbits, GF(2) edge-space column projection, $S_5$ bit-block DFS with incremental 128-bit $u_3$ pruning).
- `verify_c89e_v2.py`: Verifier V2 (raw exact integer arithmetic with no `fractions` import, tail-anchored $z_7 = 0$ orbits, explicit vertex-variable $[A \mid I]$ left-nullspace row reduction, explicit $S_5$ permutation-subgroup stabilizer orbits, explicit 64-state fiber adjacency enumeration, and built-in unreduced 128-block $K_4$ brute force).
- `audit_verifiers_ast.py`: Static AST audit verifying zero floats, zero `ast.Div`, zero `assert`, pure stdlib imports, strict JSON hooks, and zero shared helper names outside `main`.
- `crosscheck_mpmath_80.py`: Independent 80-digit `mpmath` numerical cross-check.
- `test_negative_controls.py`: 22 adversarial negative controls (including consistent forged $K_8$ red and blue polynomials) verified rejected by both V1 and V2 under `-B -O -I -S`.
- `PROOF.md`: Complete mathematical proof of the bound and symmetry reductions.
