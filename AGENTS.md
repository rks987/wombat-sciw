# Scientific Wombat (`wombat-sciw`) — Agent Handoff & Context

This repository (`/home/rks/sw/wombat-sciw`) contains the **pure-Wombat4 scientific computing libraries (`wlib/sciw/`)**, **algebraic & theoretical physics specifications (`wlib/spec/`)**, and **6 live-verified Literate Wombat physics papers (`examples/`)**, split cleanly out of the core Wombat4 compiler repository (`/home/rks/sw/wombat`).

---

## How `wombat-sciw` Connects to Core `wombat`

- Requires a built core Wombat4 compiler at `../wombat/build/wombat_c` (override via `WOMBAT_DIR=/path/to/wombat`).
- Uses `wombat_c`'s repeatable `-I <dir>` include/import search path (`-I wlib`) so all `%/include` and `%^import wombat.sciw.*` directives resolve cleanly against this repo while core `wombat.wh` / `std/*` resolve against `../wombat/wlib`.
- Core `compiler_w/lit.wh` automatically detects `wlib/sciw/latex.wh` via `-I wlib` and renders live LaTeX math for `@eval` / `@verify` / `@table` tags.

### Commands (Zero Python)
```bash
# Quick static check + native GA/Tensor/Units executable (~5s, skips PDFs)
make test-quick

# Full parallelized suite: runs all 6 live-verified physics PDFs concurrently (~70s wall time, 8/8 checks)
make test

# Rebuild and overwrite checked-in examples/*.pdf files
make pdfs

# Compile any single paper manually
../wombat/build/wombat_c -I wlib literate ../wombat/wlib ../wombat/runtime \
  examples/lasenby_sta_octonions.w /tmp/lasenby.pdf /tmp/lasenby.tex
```

---

## Repository Contents

### Pure-Wombat4 Scientific Engines (`wlib/sciw/`)
- `rat.wh` — Exact Gaussian rationals $\mathbb{Q}[i]$ (`CFrac`).
- `linalg.wh` — Vectors, Matrices, variance-tracked rank-$(p,q)$ Tensors, `A \ b`, `det`, `inv`.
- `ga.wh` — Real Geometric / Clifford Algebras `Cl(p,q,r)` (`VGA3`, `PGA3`, `STA`) and exact $\mathbb{Q}[i]$ `ClC(p,q,r)` (`Cl11_1`, `STAC`, Witt spinors, bivector commutators).
- `torsor.wh` — Affine `Torsor`s (`Point`/`Disp`, `TempC`/`Epoch`) and multiplicative SI dimensional `Quantity` (`m`, `kg`, `s`, `N`, `J`, `Hz`).
- `sym.wh` — Exact 26D `BosonicString` oscillator normal ordering, `Virasoro(c)` PBW/Verma modules, $A_n$ root systems.
- `oct_e7.wh` — Lasenby STA-Octonions ($G_2 = \mathrm{Aut}(\mathbb{O})$, $\mathrm{SU}(3)_c$ via exact RREF nullspace) and Baez $E_7$ 3-generation structure (126 roots, $37 \oplus 3 \times \Lambda\mathbb{C}^5$, 21 chiral anomaly cancellations).
- `dispatch.wh`, `latex.wh`, `all.wh` — Polymorphic `sciw.wh` operators (`+`, `-`, `*`, `/`, `^`, `A \ b`) and live value → LaTeX renderer.

### Specifications (`wlib/spec/`)
- `linalg.wh`, `ga.wh`, `torsor.wh`, `units.wh` (general scientific specs)
- `lie.wh`, `sm.wh`, `symbolic.wh`, `octonion.wh`, `e7.wh` (physics specs)

### Documentation & Live-Verified Literate Physics Papers
- `docs/sciw.{typ,pdf}` — Scientific Wombat guide (recompile via `typst compile docs/sciw.typ docs/sciw.pdf`).
- `examples/sciw_ga_tensor_units.w` — Showcase of linear algebra, tensors, GA, torsors, and SI units.
- `examples/clifford11_1_witt_demo.{w,pdf}` — Witt basis & $\mathrm{Cl}(11,1)$ spinor charges.
- `examples/clifford11_1_geometry.{w,pdf}` — Hamilton–McMaken Paper I: $\mathbb{C} \otimes \mathrm{Cl}(11,1)$, commuting $\mathfrak{spin}(3,1) \oplus \mathfrak{spin}(10)$, anomaly cancellation, electroweak Higgs doublet.
- `examples/clifford11_1_strings.{w,pdf}` — Hamilton–McMaken Paper II: 26D bosonic oscillators, Virasoro criticality, $\mathrm{SU}(8)_R \times \mathrm{SU}(8)_L$, $G^2(10) = \mathfrak{u}(16)$.
- `examples/lasenby_sta_octonions.{w,pdf}` — Lasenby STA–Octonion embedding, Dirac current norm, $G_2$, $\mathrm{SU}(3)_c$ in $\mathrm{Cl}(1,3)$.
- `examples/baez_e7_three_generations.{w,pdf}` — Baez *Three Generations in $E_7$*: 126 roots & 21 anomaly cancellations.
- `examples/unified_sta_e7_clifford11_1.{w,pdf}` — Algebraic synthesis bridging Lasenby ($\mathrm{STA} \cong \mathbb{O}$), Baez ($3 \times \Lambda\mathbb{C}^5 \subset \mathfrak{e}_7$), and Hamilton ($\mathrm{Cl}(11,1)$).

---

## Important Implementation Notes & Next Directions

- **Agent Skill:** `.agents/skills/wombat4/SKILL.md` (plus `references/sciw_and_physics.md`) is installed in this repo — read it before editing `.w`/`.wh` files.
- **Wombat4 `w_div` gotcha:** `a / b` returns `W_INT` only when `b | a`; otherwise `W_FLOAT`. Always use `bitShr(n, 1)` for integer halving in exponentiation loops and `(a - intMod(a, b)) / b` for integer floor division.
- **New core Wombat4 features ready to leverage in `sciw`:**
  - `parMap` / `parFold` / `parRangeMap` (Stage B5 structured binary fork-join) for accelerating large Clifford/Lie/root-system/RREF computations across CPU cores (and future GPU kernels).
  - `verify-laws` (`LAWS.wh` / `PROOF.w`) for formal algebraic law contracts alongside live `@verify` checks.
  - Mechanical `=>>` totality and Perceus `*_uniq` in-place reuse on confined `local` list/map accumulators.
- **Open scientific directions:** pushing the Lasenby + Baez + Hamilton synthesis further (e.g., 3-generation + gravity embeddings, $E_8$ / triality calculations, symbolic simplification, GPU-accelerated tensor/GA kernels).
