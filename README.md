# Scientific Wombat (`wombat-sciw`)

Pure-Wombat4 scientific computing libraries and live-verified Literate Wombat physics papers, cleanly separated from the core [Wombat4](../wombat) compiler repository.

## Contents

- `wlib/sciw.wh` + `wlib/sciw/*.wh` — Pure-Wombat4 engines for exact Gaussian rationals (`rat.wh`), tensors & linear algebra (`linalg.wh`), Geometric / Clifford Algebras `Cl(p,q,r)` & exact `ClC` (`ga.wh`), affine torsors & SI units (`torsor.wh`), symbolic bosonic string oscillators & Virasoro algebra (`sym.wh`), octonions & $E_7$ (`oct_e7.wh`), operator dispatch (`dispatch.wh`), and LaTeX formatting (`latex.wh`).
- `wlib/spec/{linalg,ga,torsor,units,lie,sm,symbolic,octonion,e7}.wh` — Algebraic and physics specifications.
- `docs/sciw.{typ,pdf}` — Scientific Wombat specification and user-defined environment guide.
- `examples/` — `sciw_ga_tensor_units.w` plus 6 live-verified Literate Wombat physics papers (`clifford11_1_witt_demo`, `clifford11_1_geometry`, `clifford11_1_strings`, `lasenby_sta_octonions`, `baez_e7_three_generations`, `unified_sta_e7_clifford11_1`).

## Usage

Requires a built core Wombat4 compiler (default `../wombat/build/wombat_c`; override with `WOMBAT_DIR=/path/to/wombat`):

```bash
# Quick check + native sciw binary (~5 seconds, skips PDFs)
make test-quick

# Full suite: runs all 6 live-verified literate physics PDFs in parallel (~35 seconds)
make test

# Run any individual paper with -I wlib
../wombat/build/wombat_c -I wlib literate ../wombat/wlib ../wombat/runtime \
  examples/lasenby_sta_octonions.w /tmp/lasenby.pdf
```
