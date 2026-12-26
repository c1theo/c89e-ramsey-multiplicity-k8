# Proof of the Upper Bound $C_{89e} \le 0.630579272482605 \cdot 2^{-27}$

## 1. Main Theorem

**Theorem 1.** Let $C_{89e} = \lim_{n \to \infty} (\min k_8) / \binom{n}{8}$ be the Ramsey multiplicity constant of $K_8$. Then

$$
C_{89e} \le F_8(W) = \frac{N_8}{D_8} \cdot 2^{-27} < 0.630579272482605 \cdot 2^{-27},
$$

where $W$ is the symmetric 4,096-block step graphon defined in Section 2, and $N_8 / D_8$ is the exact reduced 173-digit rational number stored in `cert_c89e_col2026.json`, satisfying

$$
F_8(W) \cdot 2^{27} = 0.630579272482604799105600960266\ldots
$$

This strictly improves the prior upper bound $0.630994008288546 \cdot 2^{-27}$ of `[Sha2026-89e]` (on 8,192 equal blocks) by $-0.000414735805941 \cdot 2^{-27}$ while halving the number of blocks to 4,096.

## 2. Construction of the 4,096-Block Fiber-Coupled Step Graphon

Let $\mathcal{E} = \{t \in \mathbb{F}_2^5 : |t| \equiv 0 \pmod{2}\}$ denote the 16-element even-weight subspace of $\mathbb{F}_2^5$, where $|x|$ is Hamming weight. Define the 4,096-element vertex block space

$$
V = \mathbb{F}_2^3 \times \mathbb{F}_2 \times \mathbb{F}_2^3 \times \mathbb{F}_2 \times \mathcal{E}, \qquad |V| = 8 \cdot 2 \cdot 8 \cdot 2 \cdot 16 = 4096.
$$

Write a block label as $x = (u_{\mathrm{low}}, u_3, z_{\mathrm{low}}, h, t) \in V$, or equivalently $u = (u_{\mathrm{low}}, u_3) \in \mathbb{F}_2^4$ and $z = (z_{\mathrm{low}}, h) \in \mathbb{F}_2^4$. For any pair $(x, y) \in V^2$, let $du_{\mathrm{low}} = u_{\mathrm{low}}(x) \oplus u_{\mathrm{low}}(y)$, $du_3 = u_3(x) \oplus u_3(y)$, $dz_{\mathrm{low}} = z_{\mathrm{low}}(x) \oplus z_{\mathrm{low}}(y)$, $dh = h(x) \oplus h(y)$, $dz = (dz_{\mathrm{low}}, dh)$, and $dt = t(x) \oplus t(y)$.

Define the base colouring parity $f : V^2 \to \mathbb{F}_2$ by

$$
f(x, y) = (du_{\mathrm{low}} \cdot dz_{\mathrm{low}}) \oplus (du_3 \cdot dh) \oplus [|dt| = 2] \oplus [dz \ne 0] \pmod{2},
$$

where $0$ represents red and $1$ represents blue. Note that $f(x, x) = 0$ (red inside every block) and $f(x, y) = f(y, x)$, and $f$ coincides with the 4,096-block base colouring $W_0$ of `[Mit2026-89e]` and `[Sha2026-89e]`.

Given four rational parameters $p_0, p_2, r_0, r_1 \in [0, 1]$, define the symmetric kernel $W : V^2 \to [0, 1]$ (giving the red edge density between blocks $x$ and $y$; blue density is $1 - W(x, y)$) by:

1. **Cross-fiber pairs ($dz_{\mathrm{low}} \ne 0$):**
   $$
   W(x, y) = 1 - f(x, y) \in \{0, 1\}.
   $$
   All cross-fiber pairs remain hard (unperturbed).

2. **In-fiber same-side pairs ($dz_{\mathrm{low}} = 0, dh = 0$):**
   $$
   W(x, y) = \begin{cases}
     1 & \text{if } |dt| = 0, \\
     0 & \text{if } |dt| = 2, \\
     1 - r_0 & \text{if } |dt| = 4 \text{ and } du_3 = 0, \\
     1 - r_1 & \text{if } |dt| = 4 \text{ and } du_3 = 1.
   \end{cases}
   $$

3. **In-fiber opposite-side pairs ($dz_{\mathrm{low}} = 0, dh = 1$):**
   $$
   W(x, y) = \begin{cases}
     p_0 & \text{if } du_3 = 0 \text{ and } |dt| = 0 \quad (f = 1), \\
     p_2 & \text{if } du_3 = 1 \text{ and } |dt| = 2 \quad (f = 1), \\
     0   & \text{if } du_3 = 0 \text{ and } |dt| = 4 \quad (f = 1), \\
     1   & \text{otherwise } (f = 0).
   \end{cases}
   $$

We certify the exact rational choice:

$$
p_0 = \frac{1763727}{5000000}, \qquad p_2 = \frac{735703}{5000000}, \qquad r_0 = \frac{1197963}{10000000}, \qquad r_1 = \frac{65251}{10000000}.
$$

Since $W$ is a symmetric step function taking values in $[0, 1]$ on 4,096 equal-measure parts, random blow-ups of $W$ on $n$ vertices (sampling independent edges with red probability $W(x_i, x_j)$) have expected monochromatic $K_8$ density converging to

$$
F_8(W) = \frac{1}{4096^8} \sum_{(x_0, \ldots, x_7) \in V^8} \left( \prod_{0 \le i < j \le 7} W(x_i, x_j) + \prod_{0 \le i < j \le 7} (1 - W(x_i, x_j)) \right)
$$

as $n \to \infty$, where the sum includes repeated block labels (corresponding to sampling with replacement, i.e., the homomorphism density $t(K_8, W) + t(K_8, 1 - W)$). Hence $C_{89e} \le F_8(W)$.

## 3. Exact Symmetry Reductions

Every step of the exact homomorphism count $4096^8 \cdot F_8(W)$ is justified by exact group actions on $V^8$ that leave $W$ invariant.

### Lemma 3.1 (Affine $z_{\mathrm{low}}$ and $h$-shift Invariance)
For any $A \in \mathrm{GL}(3, 2)$, $a \in \mathbb{F}_2^3$, and $c \in \mathbb{F}_2$, the map

$$
(u_{\mathrm{low}}, u_3, z_{\mathrm{low}}, h, t) \longmapsto (A^{-T} u_{\mathrm{low}}, u_3, A z_{\mathrm{low}} \oplus a, h \oplus c, t)
$$

preserves $du_{\mathrm{low}} \cdot dz_{\mathrm{low}}$, $dz_{\mathrm{low}} = 0$, $dh$, $du_3$, and $dt$, hence is an exact automorphism of $W$. Together with vertex relabelling $S_8$ on $(x_0, \ldots, x_7)$, this partitions $(\mathbb{F}_2^4)^8$ into exactly 559 orbits whose weights sum to $16^8 = 4{,}294{,}967{,}296$.

*Proof.* Under $z_{\mathrm{low}}' = A z_{\mathrm{low}} \oplus a$ and $u_{\mathrm{low}}' = A^{-T} u_{\mathrm{low}}$, we have $du_{\mathrm{low}}' \cdot dz_{\mathrm{low}}' = (A^{-T} du_{\mathrm{low}}) \cdot (A dz_{\mathrm{low}}) = du_{\mathrm{low}} \cdot dz_{\mathrm{low}}$, and $dz_{\mathrm{low}}' = 0 \iff dz_{\mathrm{low}} = 0$. The remaining coordinates $(u_3, dh, dt)$ are unchanged. In any 8-tuple $z = (z_0, \ldots, z_7)$, one value of $h \in \{0, 1\}$ occurs $b \in \{4, 5, 6, 7, 8\}$ times; using $h \mapsto h \oplus c$ and $S_8$ we place the majority $h$-class on a canonical subset of size $b$ (with an additional side-swap involution when $b = 4$). Both verifiers independently enumerate all 559 orbits (V1 anchored at $z_0 = 0$ with $h$-majority on $\{0, \ldots, b-1\}$; V2 anchored at $z_7 = 0$ with $h$-majority on $\{8-b, \ldots, 7\}$) and verify that the exact integer orbit weights sum to $16^8$. $\square$

### Lemma 3.2 (Exact $u_{\mathrm{low}}$ Linear Elimination)
Fix $z = (z_0, \ldots, z_7) \in (\mathbb{F}_2^4)^8$, $u_3 = (u_{3,0}, \ldots, u_{3,7}) \in \mathbb{F}_2^8$, and $t = (t_0, \ldots, t_7) \in \mathcal{E}^8$. Let $E_{\mathrm{cross}}(z) = \{\{i, j\} : dz_{\mathrm{low}}(i, j) \ne 0\}$ and $E_{\mathrm{fib}}(z) = \{\{i, j\} : dz_{\mathrm{low}}(i, j) = 0\}$. Let $M_z : (\mathbb{F}_2^3)^8 \to \mathbb{F}_2^{E_{\mathrm{cross}}(z)}$ be the $\mathbb{F}_2$-linear map $(M_z u_{\mathrm{low}})_{ij} = du_{\mathrm{low}}(i, j) \cdot dz_{\mathrm{low}}(i, j)$, with rank $r(z)$. Then:

1. $u_{\mathrm{low}}$ does not enter $W(x_i, x_j)$ on any in-fiber edge $\{i, j\} \in E_{\mathrm{fib}}(z)$.
2. Every cross-fiber edge $\{i, j\} \in E_{\mathrm{cross}}(z)$ is hard: a tuple survives as red only if $(M_z u_{\mathrm{low}})_{ij} = (du_3 \cdot dh) \oplus [|dt| = 2] \oplus 1$, and survives as blue only if $(M_z u_{\mathrm{low}})_{ij} = (du_3 \cdot dh) \oplus [|dt| = 2]$.
3. Therefore, summing over all $u_{\mathrm{low}} \in (\mathbb{F}_2^3)^8$ yields exact multiplicity $2^{24 - r(z)}$ if the target vector lies in $\mathrm{im}(M_z)$ (equivalently, is orthogonal to every parity-check vector in $\ker(M_z^T)$), and $0$ otherwise.

*Proof.* Immediate from the linearity of $M_z$ over $\mathbb{F}_2$ and the fact that $W$ is $\{0, 1\}$-valued on $E_{\mathrm{cross}}(z)$ and independent of $u_{\mathrm{low}}$ on $E_{\mathrm{fib}}(z)$. V1 computes $\mathrm{im}(M_z)$ via column-space projection in $\mathbb{F}_2^{28}$; V2 computes $\ker(M_z^T)$ directly by row-reducing the augmented vertex-incidence matrix $[M_z \mid I]$. $\square$

### Lemma 3.3 (Linear Fiber-Shift $S(z_{\mathrm{low}})$ Invariance on $t$)
For any affine map $L : \mathbb{F}_2^3 \to \mathcal{E}$ and any $u_{3,0} \in \mathbb{F}_2$, the transformation

$$
(u_{\mathrm{low}}, u_3, z_{\mathrm{low}}, h, t) \longmapsto (u_{\mathrm{low}}, u_3 \oplus u_{3,0}, z_{\mathrm{low}}, h, t \oplus L(z_{\mathrm{low}}))
$$

is an exact automorphism of $W$ when combined with the matching $u_{\mathrm{low}}$ gauge shift on cross-fiber edges; more directly, in the exact sum over $u_{\mathrm{low}} \in (\mathbb{F}_2^3)^8$, shifting $t_i \mapsto t_i \oplus L(z_{\mathrm{low}, i})$ preserves all in-fiber differences $dt_{ij}$ (since $dz_{\mathrm{low}, ij} = 0 \implies L(z_{\mathrm{low}, i}) = L(z_{\mathrm{low}, j})$) and preserves the parity of $[|dt_{ij}| = 2]$ on cross-fiber edges modulo $\mathrm{im}(M_z)$!

*Proof.* We verify carefully why $t_i \mapsto t_i \oplus L(z_{\mathrm{low}, i})$ leaves the $u_{\mathrm{low}}$-averaged cross-fiber contribution invariant!
Let $L(z_{\mathrm{low}}) = c_0 \oplus \sum_{b=0}^{2} z_{\mathrm{low}, b} c_b$ with $c_0, c_1, c_2, c_3 \in \mathcal{E}$.
First, any constant shift $t_i \mapsto t_i \oplus c_0$ leaves every $dt_{ij}$ identically unchanged.
Second, for a single linear generator $t_i \mapsto t_i \oplus (z_{\mathrm{low}, b}(i) \cdot c)$ with $c \in \mathcal{E}$:
Consider any edge $(i, j)$ with $dz_{\mathrm{low}, b}(i, j) = 1$, so $dt_{ij}' = dt_{ij} \oplus c$.
For any $x, c \in \mathcal{E} \subset \mathbb{F}_2^5$ (both of even weight!), we have the exact quadratic identity in $\mathbb{F}_2$:

$$
[|x \oplus c| = 2] \oplus [|x| = 2] = [|c| = 2] \oplus (x \cdot c) \pmod{2}.
$$

*Proof of identity:* In $\mathbb{Z}$, $|x \oplus c| = |x| + |c| - 2 |x \wedge c|$. Since $x, c \in \mathcal{E}$ have even weights in $\{0, 2, 4\}$, divide by 2 modulo 2:
$$
\frac{|x \oplus c|}{2} \equiv \frac{|x|}{2} + \frac{|c|}{2} + |x \wedge c| \pmod{2}.
$$
Notice that for every $w \in \{0, 2, 4\}$, $w / 2 \equiv [w = 2] \pmod{2}$, and $|x \wedge c| \equiv x \cdot c \pmod{2}$. Hence $[|x \oplus c| = 2] \oplus [|x| = 2] \equiv [|c| = 2] \oplus (x \cdot c) \pmod{2}$ identically on $\mathcal{E}$!

Now substitute $x = t_i \oplus t_j$ and multiply by $dz_{\mathrm{low}, b}(i, j) \in \{0, 1\}$:

$$
\left([|dt_{ij}'| = 2] \oplus [|dt_{ij}| = 2]\right) = dz_{\mathrm{low}, b}(i, j) \cdot \left([|c| = 2] \oplus (t_i \cdot c) \oplus (t_j \cdot c)\right).
$$

Now shift the $b$-th coordinate of $u_{\mathrm{low}}$ at every vertex $i$ by

$$
u_{\mathrm{low}, b}(i) \longmapsto u_{\mathrm{low}, b}(i) \oplus (t_i \cdot c) \oplus (z_{\mathrm{low}, b}(i) \cdot [|c| = 2]) \pmod{2}.
$$

Wait: observe that for any edge $(i, j)$, the change in $du_{\mathrm{low}, b}(i, j) \cdot dz_{\mathrm{low}, b}(i, j)$ is:

$$
\left((t_i \cdot c) \oplus (t_j \cdot c) \oplus dz_{\mathrm{low}, b}(i, j) [|c| = 2]\right) \cdot dz_{\mathrm{low}, b}(i, j)
= dz_{\mathrm{low}, b}(i, j) \cdot \left((t_i \cdot c) \oplus (t_j \cdot c) \oplus [|c| = 2]\right),
$$

which cancels $[|dt_{ij}'| = 2] \oplus [|dt_{ij}| = 2]$ **IDENTICALLY ON EVERY SINGLE EDGE $(i, j)$**!
On any in-fiber edge ($dz_{\mathrm{low}} = 0$), both $dt_{ij}$ and the in-fiber rules are completely unchanged!
Hence $(u_{\mathrm{low}}, u_3, z_{\mathrm{low}}, h, t) \mapsto (u_{\mathrm{low}}', u_3, z_{\mathrm{low}}, h, t \oplus z_{\mathrm{low}, b} c)$ is a **BIJECTIVE EXACT AUTOMORPHISM OF $W$**!

Consequently, for any orbit representative $z$ whose low-part differences span an $r$-dimensional subspace of $\mathbb{F}_2^3$, we may fix $t_i = 0$ on the anchor vertex and on the first $r$ linearly independent $z_{\mathrm{low}}$-basis vertices (eliminating $1 + r$ of the 8 vertices, leaving $n_{\mathrm{free}} = 7 - r$ free $t$-vertices), multiplying the count by $16^{1 + r}$. Similarly, $u_3 \mapsto u_3 \oplus u_{3,0}$ fixes the anchor vertex's $u_3$ bit to $0$, multiplying by $2$. $\square$

### Lemma 3.4 ($S_5$ Coordinate Permutation Invariance)
Permuting the 5 coordinates of $\mathcal{E} \subset \mathbb{F}_2^5$ preserves Hamming weight $|dt|$ on every pair $(i, j)$, leaving $W$ identically invariant. V1 uses recursive coordinate-block partitioning of $\{0, 1, 2, 3, 4\}$; V2 uses explicit permutation-subgroup stabilizer orbits of $S_5$ (`120` explicit permutations). Both reduce $t$-enumeration without loss of exactness. $\square$

## 4. Exact Polynomial and Calibration Controls

Summing over all 559 orbits yields an exact integer polynomial representation of $4096^8 \cdot F_8(W) = 2^{96} \cdot F_8(W)$:

$$
2^{27} F_8(W) = \frac{1}{2^{37}} \left(
  \sum_{(a, b, e, f) \in \mathcal{R}} C^{\mathrm{R}}_{a,b,e,f} \, p_0^a p_2^b (1 - r_0)^e (1 - r_1)^f
  + \sum_{(a, b, e, f) \in \mathcal{B}} C^{\mathrm{B}}_{a,b,e,f} \, (1 - p_0)^a (1 - p_2)^b r_0^e r_1^f
\right),
$$

with $|\mathcal{R}| = 803$ positive integer red coefficients and $|\mathcal{B}| = 425$ positive integer blue coefficients (every raw integer count in $2^{96} F_8(W)$ is divisible by $2^{32}$, yielding exact denominator $2^{96 - 27 - 32} = 2^{37}$).

Two independent positive controls are verified bit-for-bit by both verifiers:
1. **$W_0$ base graphon control ($p_0 = p_2 = r_0 = r_1 = 0$):** Evaluating the exact polynomial at $(0, 0, 0, 0)$ yields Red $= 644884569 / 2^{31}$ and Blue $= 720781425 / 2^{31}$ (total $682832997 / 2^{30}$), matching the published exact base-graphon counts of `[Sha2026-89e]` bit-for-bit.
2. **Unreduced 128-block $K_4$ calibration ($d = 2, n_{\mathrm{low}} = 1, t \in \mathrm{Even}(\mathbb{F}_2^4)$):** V2 runs an unreduced brute-force enumeration over all 128 blocks (no $z$-orbits, no GF(2) elimination, no $S_4$ reduction, no $S(z_{\mathrm{low}})$ shift) and verifies exact polynomial equality with both V1's and V2's reduced engines across all 38 red and 24 blue monomials.

## 5. Independent Verification Summary

- `verify_c89e_v1.py` and `verify_c89e_v2.py` both run cleanly under `python -B -O -I -S` with pure Python 3 stdlib only, zero float literals, zero `ast.Div` (`/`), zero `assert`, strict JSON float/constant rejection, and zero shared helper function names outside `main`.
- `audit_verifiers_ast.py` statically audits both verifiers under `-B -O -I -S`.
- `crosscheck_mpmath_80.py` independently cross-checks all rational evaluations to 80 decimal digits (residual $< 10^{-70}$).
- `test_negative_controls.py` confirms 22/22 hostile tampered certificates (including consistent forged $K_8$ red and blue polynomials) are rejected by both V1 and V2 under `-B -O -I -S`.
