# Whole-Line Rigorous Computer-Assisted Proofs of the 1D Hou-Luo Backward Self-Similar Blow-Up Hierarchy B4 to B8 and a Complex-Conjugate Unstable Eigenpair Around True W*_8

This repository contains the production sources, seeds, intermediate bounds, IPM diagnostics, certificates, compressed raw high-precision panel polynomials, unified mathematical proof, independent verification scripts, and reproducible figures for:

1. **Theorem 1 (Backward self-similar blow-up profiles `B3` to `B8` on `R`):** Six distinct positive $C^\infty(\mathbb R)$ backward self-similar blow-up solutions $(W_j^*, \Theta_j^*, c_j)$ of the 1D Hou-Luo model on the whole real line, certified using physical-coordinate cubic Legendre panel projections, second-primitive adjoint smoothing, and FLINT Arb ball arithmetic (`B3` as a control matching our prior hat-projection hierarchy, plus five newly certified higher branches `B4`, `B5`, `B6`, `B7`, and `B8`).
2. **Theorem 2 (Complex-conjugate unstable eigenpair around true `W*_8`):** An algebraically simple complex-conjugate unstable eigenpair $(\lambda_8, \overline{\lambda_8})$ of the linearization $\mathcal L_{W_8^*}$ around the **true certified profile** $W_8^* \in B(\bar W_8, 6.8755 \times 10^{-27})$, strictly separated from five real comparison values and establishing $\operatorname{ind}(B_8) \ge 2$. To our knowledge, this is the first rigorous computer-assisted proof of a complex-conjugate unstable eigenpair around a **smooth backward (blow-up) 1D Hou-Luo self-similar profile**.
3. **Proposition 3 (2D half-plane IPM conditional non-compactness obstruction, honest null result):** No 2D Incompressible Porous Media (IPM) computer-assisted proof is claimed. We establish a conditional non-compactness obstruction for the standard linearized fixed-point operator $T_0 = (V\cdot\nabla - \lambda)^{-1}(-u[\cdot]\cdot\nabla H)$ via **the source-operator symbol restricted to the characteristic set**, $m_0 = \lambda H V_2 / |V|^2$, accompanied by an interior-window numerical diagnostic for the conjectural symbol-absorbed operator $\widetilde T$ (Claim 6.2, unproved).

Full mathematical statements, derivations, and scope boundaries are in [paper/unified_theorems_and_proof.md](paper/unified_theorems_and_proof.md).

---

## Main Certified Enclosures (Strict Outward Rounding)

### Theorem 1: 1D Hou-Luo Backward Self-Similar Profiles (`B3` to `B8`)

All six profiles satisfy $W_j^* > 0$ on $(0, \infty)$, belong to $C^\infty(\mathbb R)$, and have pairwise disjoint scaling-exponent intervals $c_8 < c_7 < c_6 < c_5 < c_4 < c_3$ separated by at least `0.011705`. Each `r*` below is a **certified uniqueness radius** around the explicit panel center $\bar W_j$.

The numerical centers each show one maximum of $W$ and one trough of $V$ on the positive half-line. The weighted sup-norm balls do not certify these counts of extrema.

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
- **Strict separation from five real comparison values (`0`, `c_8/2 - 1`, `c_8 - 2`, `1`, `c_8`):** minimum distance `> 0.41340846`, supporting the lower bound $\operatorname{ind}(B_8) \ge 2$.

With $U_f(0)=0$, the normalized operator has spatial translation eigenvalue $c/2-1$. The unnormalized translation mode has value $c$. Checking separation from $c$ as well is a conservative extra test.

---

## Diagnostic Figures

![Hou-Luo backward self-similar blow-up profiles B3 to B8](figures/fig1_hou_luo_hierarchy_b3_b8.png)

![Complex-conjugate unstable eigenpair around true W*_8](figures/fig2_b8_complex_eigenpair.png)

![2D half-plane IPM non-compactness obstruction diagnostics](figures/fig3_2d_ipm_obstruction.png)

---

## Prior Art and Companion Repositories

- The author's [numerical study](https://github.com/waydelyle/hou-luo-unstable-blowup-hierarchy) ([doi:10.5281/zenodo.25756826](https://doi.org/10.5281/zenodo.25756826)) identified the B1 to B8 hierarchy and the B8 complex pair numerically. This work rigorously certifies B3 through B8 and the pair around the true B8 profile.
- **Companion 1D Hou-Luo CAP repositories:**
  - First unstable branch `B1`: [waydelyle/hou-luo-b1-rigorous-cap](https://github.com/waydelyle/hou-luo-b1-rigorous-cap)
  - Unstable hierarchy `B1` to `B3` and real unstable eigenpairs (hat projection): [waydelyle/hou-luo-unstable-hierarchy-cap](https://github.com/waydelyle/hou-luo-unstable-hierarchy-cap) (Zenodo DOI: `10.5281/zenodo.25765631`)
- **Related literature:**
  - Chen, Hou, and Huang (Ann. PDE, 2022, [arXiv:2106.05422](https://arxiv.org/abs/2106.05422)) proved stable ground-state blow-up for the 1D Hou-Luo model by computer-assisted analysis.
  - Huang, Qin, Wang, and Wei ([arXiv:2308.01528](https://arxiv.org/abs/2308.01528)) gave an analytic proof of exact self-similar finite-time blowup of the Hou-Luo model with smooth profiles.
  - Huang and Li (`arXiv:2611.37084`): Analytic finite-codimension stability proof of asymptotically self-similar blow-up for gCLM and 1D Hou-Luo from compactly supported smooth data.
  - Chen, Huang, and Li (`arXiv:2604.01868`): Numerical study of singular self-similar blow-up profiles in 1D Hou-Luo and 2D Boussinesq.
  - Xu (`arXiv:2607.19762`): Spectral analysis of self-similar collapse in the Constantin-Lax-Majda equation.
  - Dahne and Figueras (`arXiv:2410.05480`): Computer-assisted existence of radial self-similar singular profiles for NLS and complex Ginzburg-Landau.
  - Dahne and Sverak (`arXiv:2609.08985`): Computer-assisted proof of an unstable eigenvalue around a forward self-similar complex Ginzburg-Landau profile yielding non-uniqueness after blow-up.
  - Hou, Wang, and Yang (`arXiv:2509.25116`) and Cadiot, Ionescu, Jia, and Palasek (`arXiv:2611.27984`): Computer-assisted proofs of non-uniqueness via unstable self-similar Navier-Stokes profiles.
  - Wang et al. (`arXiv:2509.14185`) and Wang, Leger, Lai, and Buckmaster (`arXiv:2511.22819`): Numerical discovery and machine-precision refinement of unstable self-similar singularities in 1D CCF, 2D IPM, and 2D Boussinesq / 3D Euler.

---

## Independent Verification

Use Python 3.11 or newer with assertions enabled. The reference environment used Python 3.14.8, python-flint 0.9.0, NumPy 2.6.0, SciPy 1.18.1 and SymPy 1.14.0. Install the dependencies from the repository root.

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

This verifier recomputes the global moments and evaluates the ODE and Hilbert transform residuals from the compressed polynomials. It also tests two deliberate coefficient corruptions. The default 20 stratified points per target (seed `20261229`) give displayed maxima (three significant digits) of vorticity `<= 1.53e-39`, density `<= 1.76e-35`, and eigenfunction `<= 7.72e-36`. These sampled residuals are point diagnostics. They do not bound $Y_0$ globally.

### 3. Replaying the bounds

```bash
cap/replay_bounds.sh
```

The script checks all 25 source hashes across the seven certificates, all seven high-precision seeds, and the intermediate JSON files, manifests and receipts in `cap/`. The files in `certificates/panels/*.json.gz` decompress to the exact six `panels.json` files and one `pair.json` in a temporary directory. The replay runs `adaptive/second.py --replay` and both exporters. It compares the complete output certificates byte for byte, including `Y0`, `Z0`, `Z1_total`, `Z2`, `r0`, `r_star` and every enclosure.

For a single certificate, append `--target b3` (or `b4` through `b8`, or `hopf`). The standalone `hopf` check reads the published B8 certificate. The default run uses the freshly replayed B8 certificate.

Scalar replay starts from the stored row estimates. It uses the recorded digests of the omitted inverses to check consistency across stages. Only a full rebuild computes the inverses and verifies their bytes and the estimates derived from them.

### 4. Full production rebuild

```bash
cd cap && ./prove_all.sh
```

The seven `inv.npy` approximate inverses (about 787 MiB total) are excluded from Git. A clean rebuild from the 25 sources and seven seeds takes about 20 to 30 minutes on the reference machine. It runs the audit, fault tests and public verifier and prints the directory containing the rebuilt proof. The scripts use `python3` unless `PYTHON` selects another interpreter.

From `cap/`, `./replay.sh` runs the scalar replay. Both `./replay.sh full` and `./prove_all.sh compare` rebuild in temporary storage and discard the results. B3 through B8 must match byte for byte. BLAS runs can differ by about `1e-10` in the floating-point proposal `hopf/inv.npy`, changing dependent hashes. The complex certificate must pass both verifiers and the provenance audit and reproduce the certified speed and eigenvalue enclosures exactly.

### 5. IPM diagnostics, figures and checksums

From the repository root, run the two floating-point diagnostics in a fresh directory to preserve the reference outputs in `diagnostics/`. The probe records elapsed times, which vary by run.

```bash
shasum -a 256 -c SHA256SUMS
root=$PWD
out=$(mktemp -d)
(cd "$out" && python3 "$root/diagnostics/ipm_gate2.py" && python3 "$root/diagnostics/ipm_probe.py")
python3 figures/make_figures.py
```

### Verification scope and provenance

`verification/verify_chebyshev_cap.py` checks the radii inequalities, domain invariants, branch disjointness, symmetry separation, center witnesses and profile link. The global estimates require the analysis in [Sections 3 to 8](paper/unified_theorems_and_proof.md), [profile derivation](cap/derivation.md), [eigenpair derivation](cap/hopf/derivation_hopf.md) and production calculations.

The seven `certificates/*.json` files are unchanged from v1.0.0 (`9a08e09`). Their `verifier_sha256` identifies the original production verifier in `cap/frozen/verify_chebyshev_cap.py` (`3c6175d076b5f9dc38b75ed1b6e6ff6718120f1b1029f147c97b3ceacd195a1d`). The separate public verifier at that commit had SHA-256 `f11d05da3dea345c2763705b3ed7a2695b9abb634ab38356c0d487394d57753d`. Version 1.0.1 tightens its two center-witness tests (lines 229 and 235) to compare the residual balls' upper endpoints with the claimed bounds using `.upper()`.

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
