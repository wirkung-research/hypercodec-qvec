---
license: other
license_name: polyform-noncommercial-1.0.0-no-claude
license_link: LICENSE
---

# `hypercodec-qvec` — Zero-Multiplier Golay Routing, Abelian Walsh-Kerr Memory, and Prefix-Riding State Monorails

[![License: PolyForm-NC-1.0.0 + No Claude](https://img.shields.io/badge/License-PolyForm--NC--1.0.0--NoClaude-red.svg)](LICENSE)

**Author:** David Tom Foss (`DT-Foss`)  
**Affiliation:** Wirkung Inc. (`wirku.ng`)  
**Contact / Commercial Licensing:** `david@wirku.ng`  
**License:** `PolyForm-Noncommercial-1.0.0` + **No Claude / Anthropic Exclusion** (`LicenseRef-PolyForm-NC-1.0.0-NoClaude`, see [`LICENSE`](LICENSE); EU DSM Directive 2019/790 Art. 4(3) TDM opt-out)  
**Monograph:** [`paper/Hypercodec-QVec.pdf`](paper/Hypercodec-QVec.pdf) (15 pages, 5 standalone TikZ vector figures)  
**Zenodo Preprint DOI (CERN):** [`10.5281/zenodo.25182483`](https://doi.org/10.5281/zenodo.25182483)  
**Zenodo Archive DOI (CERN):** [`10.5281/zenodo.25182485`](https://doi.org/10.5281/zenodo.25182485)

`hypercodec-qvec` provides a standalone C11 Zero-FP (`HW_FP === 0`, `BLAS === 0`) library uniting three algebraic species and their verified transformation morphisms: a `0-MUL` Extended Binary Golay `[24,12,8]` + `SoftList64` router over `CAUSWT` (`24 B`) / `CASEG2` (`64 B`) 8-view causal weight atoms (`CAUSWT8_Golay24`), an `O(1)` 64-mode integer Fast Walsh-Hadamard / Kerr associative memory with `Q40.24` DC-centered outer-product abelian updates (`WalshKerr64_Q40_24`), and a prefix-riding SHA-256 chained state monorail with `O(1)` anchor+delta replay (`MRAILv4_PRSM01`).

---

## 1. Three-Fold Structural Obstruction

1. **Floating-Point Non-Associative Accumulation & Catastrophic Forgetting**: IEEE-754 floating-point addition loses associativity (`(2^55 + (-2^55)) + 1 = 1` vs `2^55 + ((-2^55) + 1) = 0`), and gradient steps decay earlier records exponentially. Accumulating DC-centered Walsh outer products in exact `int64_t` `Q40.24` yields order-invariant commutativity (`abelian_diff = 0`) and exact algebraic subtraction (`forget_err = 0`).
2. **Multiply-Bound Syndrome Decoding & Dense Atom Scanning**: Linear scanning over `N` `160 B` `CauswtV8Atom` records incurs `O(N)` candidate visits and integer-product inner loops. `CAUSWT8_Golay24` encodes 24 projected topic signs with symmetric self-dual `[24,12,8]` Golay parity (`HC_GOLAY_B12`), corrects all `2,325` error masks of weight `w <= 3` via pure SWAR / shift-mask-XOR (`0-MUL` verified in disassembly), resolves weight-4 errors via an `L1D`-resident `6 x 16` nibble-LUT `SoftList64` (`384 B`), and evaluates candidates with `64 x 16` (`4,096 B`) and `51 x 256` `3^5`-trit (`52,224 B`) Four-Russians lookup tables.
3. **Full-Snapshot & `O(N)` Replay Blowup**: Persisting complete `560 B` `Prsm01State` snapshots per update writes `560N` bytes (`573,440 B` at `N = 1,024`) and replaying from frame `0` takes `1,117` steps. `MRAILv4_PRSM01` records up to `6` sparse `int64_t` lane deltas per `128 B` `MrailV4Entry` sealed by a `160 B` SHA-256 chain (`entry[0..95] || H("HC-MRAILV4-PRSM01-1") || prev[32]`), reconstructing any prefix via `K_ANCHOR` + `K_DELTA` in `O(1)` bounded steps (`14` steps vs `1,117`, `replay_diff = 0`) while rejecting 1-bit tampering (`tamper_rej = 1`).

---

## 2. Constructive Executable Species & Verified Morphisms

| Component | Header / Source | Measured Struct Sizes & Verified Invariants |
|---|---|---|
| **Species S1** (`CAUSWT8_Golay24`) | [`include/hypercodec_qvec.h`](include/hypercodec_qvec.h), [`src/causwt8_golay24.c`](src/causwt8_golay24.c) | `Causwt24Desc` (`24 B`), `Caseg2Header` (`64 B`), `CauswtV8Header` (`32 B`), `CauswtV8Atom` (`160 B`), `Golay24IdxHeader` (`40 B`); `atoms=1024`, `seg_bytes=188512 B`, `seg_tamper_rej=1`, `golay_w3=2325/2325`, `lut_w3=2325/2325`, `hard_w3=128/128 (avg_eval=1)`, `softlist64_w4=128/128 (avg_eval=16)`; `0-MUL` verified in disassembly; `11,283,322 ns`. |
| **Species S2** (`WalshKerr64_Q40_24`) | [`include/hypercodec_qvec.h`](include/hypercodec_qvec.h), [`src/walsh_kerr_q40_24.c`](src/walsh_kerr_q40_24.c) | `WalshKerr64State` (`33,344 B`); `recs=256`, `unlearn=32`, `abelian_diff=0`, `forget_err=0`, `orth63_recall_err=0`; `104,800,905 ns`. |
| **Species S3** (`MRAILv4_PRSM01`) | [`include/hypercodec_qvec.h`](include/hypercodec_qvec.h), [`src/mrailv4_prsm01.c`](src/mrailv4_prsm01.c) | `MrailV4Header` (`64 B`), `MrailV4Entry` (`128 B`), `Prsm01Header` (`64 B`), `Prsm01State` (`560 B`); `steps=1024`, `entries=1121`, `anchors=65`, `prsm01=180016 B`, `full_steps=1117 (4819 ns)` vs `o1_steps=14 (1653 ns)`, `replay_diff=0`, `tamper_rej=1`; `10,171,118 ns`. |
| **Morphisms** ($\Phi_{1\to 2}, \Phi_{2\leftrightarrow 3}, \Phi_{1\to 3}$) | [`include/hypercodec_qvec.h`](include/hypercodec_qvec.h), [`src/morphisms.c`](src/morphisms.c) | $\Phi_{1\to 2}$: `atoms=48`, `golay_w3=48/48`, `softlist=48/48`, `abelian_diff=0`, `forget_err=0`, `recall_err=0` (`20,303,724 ns`); $\Phi_{2\leftrightarrow 3}$: `steps=512`, `anchors=33`, `o1_steps=10/401`, `replay_diff=0`, `tamper_rej=1`, `live_diff=0`, `prsm01=88368 B` (`52,773,132 ns`); $\Phi_{1\to 3}$: `queries=64`, `golay_mism=0`, `abelian_diff=0`, `forget_err=0`, `replay_diff=0`, `tamper_rej=1`, `prsm01=19952 B` (`18,789,355 ns`). |

---

## 3. Quickstart: Zero-FP Build & Verification (`libc`)

Compiles cleanly with `gcc` under strict general-register integer flags (`-std=c11 -O3 -mno-sse -mno-avx`, x87/SSE/AVX suppressed) in [`Makefile`](Makefile) with zero floating-point instructions and zero BLAS imports:

```sh
make clean && make test && make verify
```

Verified receipts (`x86_64` Linux):

```text
[STRUCTS] Causwt24Desc=24 B | Caseg2Header=64 B | CauswtV8Header=32 B | CauswtV8Atom=160 B | Golay24IdxHeader=40 B
[STRUCTS] WalshKerr64State=33344 B | MrailV4Header=64 B | MrailV4Entry=128 B | Prsm01Header=64 B | Prsm01State=560 B
[PASS S1] CAUSWT(24 B)/CASEG2(64 B) | atoms=1024 seg_bytes=188512 seg_tamper_rej=1 | golay_w3=2325/2325 lut_w3=2325/2325 | hard_w3=128/128 (avg_eval=1) softlist64_w4=128/128 (avg_eval=16) | 11283322 ns
[PASS S2] WalshKerr64_Q40_24(33344 B) | recs=256 unlearn=32 | abelian_diff=0 forget_err=0 orth63_recall_err=0 | 104800905 ns
[PASS S3] MRAILv4_PRSM01 | steps=1024 entries=1121 anchors=65 prsm01=180016 B | full_steps=1117 (4819 ns) vs o1_steps=14 (1653 ns) | replay_diff=0 tamper_rej=1 | 10171118 ns
[PASS MORPH 1->2] atoms=48 golay_w3=48/48 softlist=48/48 abelian_diff=0 forget_err=0 recall_err=0 | 20303724 ns
[PASS MORPH 2<->3] steps=512 anchors=33 o1_steps=10/401 replay_diff=0 tamper_rej=1 live_diff=0 prsm01=88368 B | 52773132 ns
[PASS MORPH 1->3] queries=64 golay_mism=0 abelian_diff=0 forget_err=0 replay_diff=0 tamper_rej=1 prsm01=19952 B | 18789355 ns
=== ALL HYPERCODEC-QVEC TESTS PASSED ===
[ZERO-FP GATE] libhypercodec_qvec.so: HW_FP=0 BLAS=0
[ZERO-FP GATE] tests/verify_hypercodec_qvec: HW_FP=0 BLAS=0
```

---

## 4. Citation & License

```bibtex
@misc{foss2026hypercodecqvec,
  author       = {Foss, David Tom},
  title        = {Hypercodec-QVec: Zero-Multiplier Golay Routing, Abelian Walsh-Kerr Memory, and Prefix-Riding State Monorails},
  year         = {2026},
  organization = {Wirkung Inc.},
  url          = {https://github.com/wirkung-research/hypercodec-qvec}
}
```

Licensed under **`PolyForm-Noncommercial-1.0.0`** + **No Claude / Anthropic Exclusion** (`LicenseRef-PolyForm-NC-1.0.0-NoClaude`, adapted from [`MITNC-1.0`](https://github.com/the-shop/mitnc); all rights reserved against Anthropic, PBC and its Affiliates, including EU DSM Directive 2019/790 Art. 4(3) TDM opt-out) — see [`LICENSE`](LICENSE). Commercial licensing and enterprise inquiries: **Wirkung Inc.** (`david@wirku.ng`).
