# Whole-Line Rigorous Computer-Assisted Proofs of the 1D Hou-Luo Backward Self-Similar Blow-Up Hierarchy B4 to B8 and a Complex-Conjugate Unstable Eigenpair Around True W*_8

This repository contains the certificates, compressed raw high-precision panel polynomials, unified mathematical proof, independent verification scripts, and reproducible figures for:

1. **Theorem 1 (Backward self-similar blow-up profiles `B3` to `B8` on `R`):** Six distinct positive $C^\infty(\mathbb R)$ backward self-similar blow-up solutions $(W_j^*, \Theta_j^*, c_j)$ of the 1D Hou-Luo model on the whole real line, certified using physical-coordinate cubic Legendre panel projections, second-primitive adjoint smoothing, and FLINT Arb ball arithmetic (`B3` as a control matching our prior hat-projection hierarchy, plus five newly certified higher branches `B4`, `B5`, `B6`, `B7`, and `B8`).
2. **Theorem 2 (Complex-conjugate unstable eigenpair around true `W*_8`):** An algebraically simple complex-conjugate unstable eigenpair $(\lambda_8, \overline{\lambda_8})$ of the linearization $\mathcal L_{W_8^*}$ around the **true certified profile** $W_8^* \in B(\bar W_8, 6.8755 \times 10^{-27})$, strictly separated from all five real symmetry modes and establishing $\operatorname{ind}(B_8) \ge 2$. To our knowledge, this is the first rigorous computer-assisted proof of a complex-conjugate unstable eigenpair around a **smooth backward (blow-up) 1D Hou-Luo self-similar profile**.
3. **Proposition 3 (2D half-plane IPM conditional non-compactness obstruction, honest null result):** No 2D Incompressible Porous Media (IPM) computer-assisted proof is claimed. We establish a conditional non-compactness obstruction for the standard linearized fixed-point operator $T_0 = (V\cdot\nabla - \lambda)^{-1}(-u[\cdot]\cdot\nabla H)$ via **the source-operator symbol restricted to the characteristic set**, $m_0 = \lambda H V_2 / |V|^2$, accompanied by an interior-window numerical diagnostic for the conjectural symbol-absorbed operator $\widetilde T$ (Claim 6.2, unproved).

Full mathematical statements, derivations, and scope boundaries are in [paper/unified_theorems_and_proof.md](paper/unified_theorems_and_proof.md).

---

## Main Certified Enclosures (Strict Outward Rounding)

### Theorem 1: 1D Hou-Luo Backward Self-Similar Profiles (`B3` to `B8`)

All six profiles satisfy $W_j^* > 0$ on $(0, \infty)$ (each with one maximum of $W_j^*$ and one trough of $V_j^*$), belong to $C^\infty(\mathbb R)$, and have pairwise disjoint scaling-exponent intervals $c_8 < c_7 < c_6 < c_5 < c_4 < c_3$ separated by at least `0.011705`. Each `r*` below is a **certified uniqueness radius** around the explicit panel center $\bar W_j$.

| Branch | Dim `N` | Outward Enclosure of `c_j` | `Y_0` upper | `Z_1` upper | `r_0` | Certified Uniqueness Radius `r*` | `inf V >=` |
|---|---:|---|---:|---:|---:|---:|---:|
| `B3` | 3355 | `[2.210916421908815563966598146394, 2.210916421908815563966598147413]` | `1.3177e-28` | `0.04160935` | `1.7187e-28` | `4.7169e-9` | `0.059120` |
| `B4` | 3355 | `[2.166680593355177773503481161095, 2.166680593355177773503481161800]` | `9.0297e-29` | `0.05073738` | `1.1891e-28` | `7.1197e-10` | `0.042691` |
| `B5` | 3355 | `[2.137726784278592424500937445939, 2.137726784278592424500937447457]` | `1.8558e-28` | `0.09369094` | `2.5595e-28` | `6.9104e-11` | `0.032801` |
| `B6` | 3556 | `[2.117310210613045143812573853609, 2.117310210613045143812573858434]` | `5.2547e-28` | `0.19311550` | `8.1404e-28` | `6.9160e-12` | `0.026283` |
| `B7` | 4198 | `[2.102145569057539603092745305274, 2.102145569057539603092745322794]` | `1.7103e-27` | `0.27682882` | `2.9563e-27` | `8.1104e-13` | `0.021719` |
| `B8` | 4609 | `[2.090440447569840228881208624459, 2.090440447569840228881208665205]` | `3.7654e-27` | `0.31544151` | `6.8755e-27` | `1.7653e-13` | `0.018385` |

### Theorem 2: Complex-Conjugate Unstable Eigenpair at `B8`

Certified in `flint.acb` around the **true** profile $W_8^*$ (`r_0(B8) = 6.875460312892766e-27 < 6.8755e-27 = profile_r0`, bound to `certificates/b8_cap.json` by exact SHA-256 hash):

- **Projection dimension:** `2989` (complex)
- **Radii-Polynomial bounds:** `Y_0 <= 2.1720e-16`, `Z_0 = 0`, `Z_1 <= 0.49313182`, `Z_2 <= 8.81320e9`, `r_0 = 5.3564e-16`, certified uniqueness radius `r* = 5.0000e-13`
- **Outward real enclosure (16 digits):** `Re(lambda_8) in [0.5871924599921775, 0.5871924599921808]`
  - Full 30-digit certificate interval: `[0.587192459992177593352339481195, 0.587192459992180767603971469160]`
- **Outward imaginary enclosure (16 digits):** `Im(lambda_8) in [0.0222821035804152, 0.0222821035804184]` (`> 0.02228210358 > 0`)
  - Full 30-digit certificate interval: `[0.022282103580415215419549665834, 0.022282103580418389671181653799]`
- **Strict separation from all five real symmetry modes (`0`, `c_8/2 - 1`, `c_8 - 2`, `1`, `c_8`):** minimum distance `> 0.41340846`, certifying algebraic simplicity in $\mathcal E$ and $\operatorname{ind}(B_8) \ge 2$.

---

## Diagnostic Figures

![Hou-Luo backward self-similar blow-up profiles B3 to B8](figures/fig1_hou_luo_hierarchy_b3_b8.png)

![Complex-conjugate unstable eigenpair around true W*_8](figures/fig2_b8_complex_eigenpair.png)

![2D half-plane IPM non-compactness obstruction diagnostics](figures/fig3_2d_ipm_obstruction.png)

---

## Prior Art and Companion Repositories

- **Companion 1D Hou-Luo CAP repositories:**
  - First unstable branch `B1`: [waydelyle/hou-luo-b1-rigorous-cap](https://github.com/waydelyle/hou-luo-b1-rigorous-cap)
  - Unstable hierarchy `B1` to `B3` and real unstable eigenpairs (hat projection): [waydelyle/hou-luo-unstable-hierarchy-cap](https://github.com/waydelyle/hou-luo-unstable-hierarchy-cap) (Zenodo DOI: `10.5281/zenodo.25765631`)
- **Related literature:**
  - Chen, Hou, and Huang (`arXiv:2308.01528`): Rigorous CAP of the stable ground-state 1D Hou-Luo blow-up profile (`B0`).
  - Huang and Li (`arXiv:2611.37084`): Analytic finite-codimension stability proof of asymptotically self-similar blow-up for gCLM and 1D Hou-Luo from compactly supported smooth data.
  - Chen, Huang, and Li (`arXiv:2604.01868`): Numerical study of singular self-similar blow-up profiles in 1D Hou-Luo and 2D Boussinesq.
  - Xu (`arXiv:2607.19762`): Spectral analysis of self-similar collapse in the Constantin-Lax-Majda equation.
  - Dahne and Figueras (`arXiv:2410.05480`): Computer-assisted existence of radial self-similar singular profiles for NLS and complex Ginzburg-Landau.
  - Dahne and Sverak (`arXiv:2609.08985`): Computer-assisted proof of an unstable eigenvalue around a forward self-similar complex Ginzburg-Landau profile yielding non-uniqueness after blow-up.
  - Hou, Wang, and Yang (`arXiv:2509.25116`) and Cadiot, Ionescu, Jia, and Palasek (`arXiv:2611.27984`): Computer-assisted proofs of non-uniqueness via unstable self-similar Navier-Stokes profiles.
  - Wang et al. (`arXiv:2509.14185`) and Wang, Leger, Lai, and Buckmaster (`arXiv:2511.22819`): Numerical discovery and machine-precision refinement of unstable self-similar singularities in 1D CCF, 2D IPM, and 2D Boussinesq / 3D Euler.

---

## Independent Verification

Install dependencies (`python-flint`, `numpy`, `matplotlib`, `Pillow`):

```bash
pip install -r requirements.txt
```

### 1. Exact-Rational and 80-Digit Arb/Acb Radii-Polynomial Verification (7/7 Certificates + 12/12 Controls)

```bash
python3 verification/verify_chebyshev_cap.py
python3 verification/verify_chebyshev_cap.py --self-test
```

### 2. 420-Bit Arb/Acb Raw-Panel ODE/Hilbert Residual Verification + Hostile Negative Controls

```bash
python3 verification/verify_raw_residuals.py
```

This independently recomputes global moments (`c_3..c_8`, `lambda_8`) and physical-space ODE and Hilbert transform residuals directly from the compressed high-precision panel polynomials in `certificates/panels/`, confirming residuals `<= 1.6e-39` vorticity, `<= 1.8e-35` density, and `<= 7.8e-36` eigenfunction on the default 20-point stratified check (`<= 4.1e-42` vorticity, `<= 4.9e-41` density, and `<= 5.5e-36` eigenfunction on the 40-point benchmark), while strictly rejecting corrupted panel coefficients.

### 3. Reproducing Figures and Verifying File Checksums

```bash
python3 figures/make_figures.py
shasum -a 256 -c SHA256SUMS
```

### Explicit Verification Caveat

Running `verification/verify_chebyshev_cap.py` alone checks all exact-rational and 80-digit Arb/Acb Radii-Polynomial inequalities, domain invariants, pairwise branch disjointness, symmetry-mode separation, single-panel ODE witnesses, and SHA-256 profile linking. It does **not** by itself recompute the full global operator bounds $Y_0, Z_1, Z_2$ from scratch; those bounds are established through the accompanying mathematical proof in [paper/unified_theorems_and_proof.md](paper/unified_theorems_and_proof.md) together with the full operator construction and the 420-bit Arb/Acb raw-panel ODE/Hilbert residual verification in `verification/verify_raw_residuals.py` (`<= 4.1e-42` vorticity, `<= 4.9e-41` theta, `<= 5.5e-36` eigenfunction).

---

## Repository Layout and Cryptographic Digests

Large raw panel polynomial files (`> 10 MB` uncompressed) are stored deterministically with `gzip -9 -n` so every tracked file stays well below GitHub's 50 MB limit while preserving exact byte-for-byte round-trip SHA-256 identity with the internal certificate links.

| Artifact | Path | Uncompressed SHA-256 | Stored (`.gz`) SHA-256 |
|---|---|---|---|
| B3 CAP | `certificates/b3_cap.json` | `dcf48483fd21451bc4aafd13a6bd2ea7dfc080e3c0b6e7ed862d2003bee1921a` | (uncompressed) |
| B4 CAP | `certificates/b4_cap.json` | `c5e7a71a6c5792c2aea6c72e52a4443ffb324708c4664ab655970524c75c6a0b` | (uncompressed) |
| B5 CAP | `certificates/b5_cap.json` | `322c8cb19b436a13d6d38743e7fe6629d54831c2e971d4a9d59e568ef4fb9e60` | (uncompressed) |
| B6 CAP | `certificates/b6_cap.json` | `8852c1086cd4e860a85d13ad027f6f9189f9e516a5c9cb05834a9ae6d324ea07` | (uncompressed) |
| B7 CAP | `certificates/b7_cap.json` | `3b4436de0c4ec3b1a2cf43da855a410b1f3d004e293decd400f6de213b9038a5` | (uncompressed) |
| B8 CAP | `certificates/b8_cap.json` | `943726b1a013c895dffb55456bdc9a839de2f95200c298d71722e25c28877345` | (uncompressed) |
| B8 Eigenpair CAP | `certificates/b8_complex_eigen_cap.json` | `05ddec6770af70511ba0ee550e4930bd83abcbff8fe20bb85589ec22d16ca117` | (uncompressed) |
| B3 Panels | `certificates/panels/b3_panels.json.gz` | `16b923d1f1c6e9d4956ba4a26b1615d6a454d15309ba60fcdc906904a5748b47` | `faecde7d8391807b50201f55a97115fc668b27672df61042378d5ef06aa213ae` |
| B4 Panels | `certificates/panels/b4_panels.json.gz` | `842e4e7c9509de3e9e9fbab81df246d3cc9f0db523d851492cc2a01ff13cdbbc` | `b24e2197c81d2a529920eb6c9ed189d61636bc263ae4ce4756f2d28808a0ed85` |
| B5 Panels | `certificates/panels/b5_panels.json.gz` | `b6252d1e65f76267fd73287d0a35b1faa3e8e463883f935fb91bea6ff256ee6b` | `b85be374bf126dbe29546341efccb6f3b3a0607e20583bf5e1c049ef12a754c0` |
| B6 Panels | `certificates/panels/b6_panels.json.gz` | `e2261e73c2efa4f140b763005432e9cd646eb3ac4516731720642167dbcfb8ee` | `a211c57cff5dedc1f0a592c69b06a8a0249a8bf381d47404927dfd33d8d08d29` |
| B7 Panels | `certificates/panels/b7_panels.json.gz` | `6f38ff09a6612a91d4e71e788c2a4c472652911e041e6d8a174c0e204eea885b` | `bc44256f3c03cbe241a4e3129d378df556a05ca895c7e698a4b9e2e09cf8e843` |
| B8 Panels | `certificates/panels/b8_panels.json.gz` | `3edcf72bd163c3a46911fda32bab944531a8643a4550dce37d0de4aa5a36e7aa` | `9ba9a4dba02ac3e6289392882d5080ff12861701b6a63e03c566c22addbf4bd1` |
| B8 Eigen Pair | `certificates/panels/b8_complex_eigen_pair.json.gz` | `353c99c757ffef4d35f93ff816602aacfac95992404ea8a447d344b2ad91ee12` | `cc4d648c96c8313ebb3d73174d1c3fbc65413e513fc205ad2f30a49078ccb6eb` |

---

## License

MIT License (see [LICENSE](LICENSE)).
